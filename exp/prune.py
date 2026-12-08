"""Rule-pruning proof of concept on one config (default Simmons81, k=17).

Compares the full 128-rule TSK grid against compact rule bases found by
Differential Evolution under increasing size penalties.
usage: python prune.py [dataset] [k] [--budget 4000] [--seeds 2]
"""
import argparse, json, os, sys, time, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from core import (Graph, fastmap, State, louvain, eval_pairs, definitive,
                  pair_features, metrics, refine_embedding, FEATURE_NAMES)
from fuzzy_tsk import TSK, make_fitness as tsk_fitness
from fuzzy_compact import CompactFIS, make_fitness
from metaheuristics import ALGOS

ap = argparse.ArgumentParser()
ap.add_argument("dataset", nargs="?", default="socfb-Simmons81.txt")
ap.add_argument("k", nargs="?", type=int, default=17)
ap.add_argument("--budget", type=int, default=4000)
ap.add_argument("--seeds", type=int, default=2)
args = ap.parse_args()
T0 = time.time()
log = lambda *a: print(f"[{time.time()-T0:5.0f}s]", *a, flush=True)

g = Graph(args.dataset)
k = args.k
cache = os.path.join(HERE, "cache", f"{g.name}_k{k}_refined.npz")
comm = louvain(g)
if os.path.exists(cache):
    z = np.load(cache); Xr, b = z["X"], z["b"]
else:
    Xr, b = refine_embedding(g, fastmap(g.apsp(), k))
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    np.savez(cache, X=Xr, b=b)
st = State(g, Xr, comm, b)
u, v, _ = eval_pairs(g.n)
y = g.A[u, v]
dfn = definitive(st, u, v)
amb = np.where(dfn == 0)[0]
names = ["logit"] + FEATURE_NAMES[:6]
rng = np.random.default_rng(0)
tune = rng.choice(amb, min(20000, len(amb)), replace=False)
Ft, yt = pair_features(st, u[tune], v[tune], names), y[tune]
Fa = pair_features(st, u[amb], v[amb], names)

def full(pa):
    pred = (dfn == 1).copy(); pred[amb] = pa
    return metrics(y, pred)

res = dict(dataset=g.name, k=k, trivial_acc=float(1 - y.mean()), rows=[])
def put(name, m, rules, conds, extra=None):
    row = dict(name=name, acc=float(m["acc"]), mcc=float(m["mcc"]), f1=float(m["f1"]),
               rules=rules, conditions=conds)
    if extra: row.update(extra)
    res["rows"].append(row)
    log(f"{name:34s} acc={m['acc']:.4f} mcc={m['mcc']:.3f} rules={rules} conds={conds}")

# reference points
put("Refined alone (logit > 0.5)", full(Fa[:, 0] > 0.5), 1, 1)
tsk = TSK(len(names))
bx, _, _ = ALGOS["DE"](tsk_fitness(tsk, Ft, yt), tsk.dim, args.budget, np.random.default_rng(100))
put("Full grid TSK-DE", full(tsk.predict(Fa, bx)), tsk.R, tsk.R * tsk.p)

# compact rule bases under increasing size penalty
model = CompactFIS(len(names), r_max=8)
for lam_rule, lam_cond in [(0, 0), (2e-4, 5e-5), (1e-3, 2.5e-4), (3e-3, 1e-3)]:
    best = None
    for seed in range(args.seeds):
        f = make_fitness(model, Ft, yt, lam_rule, lam_cond)
        gx, fx, _ = ALGOS["DE"](f, model.dim, args.budget, np.random.default_rng(200 + seed))
        if best is None or fx < best[1]:
            best = (gx, fx)
    gx = best[0]
    nr, nc = model.size(gx)
    lines, mfs = model.rules_text(gx, names)
    put(f"Compact DE (lam_rule={lam_rule:g})", full(model.predict(Fa, gx)), nr, nc,
        dict(rule_text=lines, mfs=mfs, lam_rule=lam_rule, lam_cond=lam_cond))
    for ln in lines + mfs:
        print("      ", ln)

os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
with open(os.path.join(HERE, "results", f"prune_{g.name}_k{k}.json"), "w") as fh:
    json.dump(res, fh, indent=1)
log("done")
