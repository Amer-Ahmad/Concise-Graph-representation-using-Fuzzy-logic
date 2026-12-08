"""Run one (dataset, k) job and write results/<dataset>_k<k>.json.

usage: python run.py <dataset.txt> <k> [--budget 3000] [--seeds 3]
"""
import argparse, json, os, sys, time, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from core import (Graph, fastmap, State, louvain, eval_pairs, definitive,
                  pair_features, metrics, refine_embedding, pairwise_dist, FEATURE_NAMES)
from baselines import original_fis, SvmRepo
from fuzzy_tsk import TSK, make_fitness
from metaheuristics import ALGOS

ap = argparse.ArgumentParser()
ap.add_argument("dataset"); ap.add_argument("k", type=int)
ap.add_argument("--budget", type=int, default=3000)
ap.add_argument("--seeds", type=int, default=3)
ap.add_argument("--tune", type=int, default=20000)
ap.add_argument("--svm_eval", type=int, default=200000)
ap.add_argument("--refine_iters", type=int, default=3000)
args = ap.parse_args()

T0 = time.time()
def log(*a):
    print(f"[{args.dataset} k={args.k} {time.time()-T0:6.0f}s]", *a, flush=True)

g = Graph(args.dataset)
k = args.k
D = g.apsp()
comm = louvain(g)
u, v, full = eval_pairs(g.n)
y = g.A[u, v]
out = dict(dataset=g.name, n=g.n, m=g.m, k=k, eval_pairs=len(u), full_eval=full,
           pos_rate=float(y.mean()), trivial_acc=float(1 - y.mean()),
           n_comm=int(comm.max() + 1), methods={}, curves={})
M = out["methods"]

def put(name, m, scalars_per_node, model_params=0, **extra):
    m = {kk: float(vv) for kk, vv in m.items()}
    m.update(scalars_per_node=scalars_per_node, model_params=model_params, **extra)
    M[name] = m
    log(f"{name:28s} acc={m['acc']:.4f} mcc={m['mcc']:.3f} f1={m['f1']:.3f}")

# ------------------------------------------------------------ FastMap state
X = fastmap(D, k)
st = State(g, X, comm)
dfn = definitive(st, u, v)
amb = np.where(dfn == 0)[0]
out["definitive_fastmap"] = float(np.mean(dfn != 0))

def combine(dfn, amb, pa):
    pred = dfn == 1
    pred = pred.copy()
    pred[amb] = pa
    return pred

# A. original FIS
put("Original FIS", original_fis(st, u, v, y), k + 2)

# B. SVM from the repo (own embedding), evaluated on a random subset
rng = np.random.default_rng(7)
sub = rng.choice(len(u), min(args.svm_eval, len(u)), replace=False)
for jac in (True, False):
    s = SvmRepo(g, k, use_jaccard=jac)
    nsv = int(s.clf.support_vectors_.shape[0])
    put("SVM (repo)" + ("" if jac else " no-Jaccard"),
        metrics(y[sub], s.predict(u[sub], v[sub])), k + 3, nsv * 7,
        leaks_adjacency=jac)

# C. metaheuristic-tuned TSK on FastMap state
names6 = FEATURE_NAMES[:6]
rng = np.random.default_rng(0)
tune = rng.choice(amb, min(args.tune, len(amb)), replace=False)
Ft = pair_features(st, u[tune], v[tune], names6)
Fa = pair_features(st, u[amb], v[amb], names6)
model = TSK(len(names6))
fit = make_fitness(model, Ft, y[tune], "err")
best_g, best_tune = None, np.inf
for algo in ["GA", "PSO", "DE", "SA", "GWO", "Random"]:
    runs, curves = [], []
    for seed in range(args.seeds):
        bx, bf, c = ALGOS[algo](fit, model.dim, args.budget, np.random.default_rng(100 + seed))
        mm = metrics(y, combine(dfn, amb, model.predict(Fa, bx)))
        mm["tune_err"] = bf
        runs.append(mm); curves.append(c[np.linspace(0, len(c) - 1, 100).astype(int)])
        if bf < best_tune:
            best_tune, best_g = bf, bx
    agg = {kk: float(np.mean([r[kk] for r in runs])) for kk in runs[0]}
    agg.update({kk + "_std": float(np.std([r[kk] for r in runs])) for kk in ("acc", "mcc")})
    put(f"TSK-{algo} (FastMap)", agg, k + 7, model.dim)
    out["curves"][algo] = np.mean(curves, axis=0).tolist()
out["tsk_rules_fastmap"] = model.rules_text(best_g, names6)

# C'. ablation: metaheuristic only, original single variable
m1 = TSK(1)
F1t = pair_features(st, u[tune], v[tune], ["est_min"])
F1a = pair_features(st, u[amb], v[amb], ["est_min"])
bx, _, _ = ALGOS["DE"](make_fitness(m1, F1t, y[tune]), m1.dim, args.budget, np.random.default_rng(100))
put("TSK-DE est_min only", metrics(y, combine(dfn, amb, m1.predict(F1a, bx))), k + 2, m1.dim)

# F. non-fuzzy reference on the same 6 features
h = HistGradientBoostingClassifier(max_iter=300, random_state=0).fit(Ft, y[tune])
put("GBDT ref (FastMap)", metrics(y, combine(dfn, amb, h.predict(Fa))), k + 7, 0)

# ------------------------------------------------------------ refined embedding
t = time.time()
Xr, b = refine_embedding(g, X, iters=args.refine_iters)
out["refine_seconds"] = time.time() - t
str_ = State(g, Xr, comm, b)
dr = str_.Dm[u, v]
put("Refined embedding", metrics(y, b[u] + b[v] - dr > 0), k + 1)
# float16 storage check
X16, b16 = Xr.astype(np.float16).astype(np.float64), b.astype(np.float16).astype(np.float64)
d16 = np.sqrt(((X16[u] - X16[v]) ** 2).sum(1))
put("Refined embedding fp16", metrics(y, b16[u] + b16[v] - d16 > 0), k + 1, bits=16)

dfr = definitive(str_, u, v)
ambr = np.where(dfr == 0)[0]
out["definitive_refined"] = float(np.mean(dfr != 0))
names7 = ["logit"] + names6
rng = np.random.default_rng(0)
tuner = rng.choice(ambr, min(args.tune, len(ambr)), replace=False)
Ftr = pair_features(str_, u[tuner], v[tuner], names7)
Far = pair_features(str_, u[ambr], v[ambr], names7)
m7 = TSK(len(names7))
fit7 = make_fitness(m7, Ftr, y[tuner], "err")
runs = []
bestr, bestrf = None, np.inf
for seed in range(args.seeds):
    bx, bf, _ = ALGOS["DE"](fit7, m7.dim, args.budget, np.random.default_rng(100 + seed))
    runs.append(metrics(y, combine(dfr, ambr, m7.predict(Far, bx))))
    if bf < bestrf:
        bestrf, bestr = bf, bx
agg = {kk: float(np.mean([r[kk] for r in runs])) for kk in runs[0]}
agg.update({kk + "_std": float(np.std([r[kk] for r in runs])) for kk in ("acc", "mcc")})
put("Refined + TSK-DE", agg, k + 8, m7.dim)
out["tsk_rules_refined"] = m7.rules_text(bestr, names7)
h = HistGradientBoostingClassifier(max_iter=300, random_state=0).fit(Ftr, y[tuner])
put("GBDT ref (Refined)", metrics(y, combine(dfr, ambr, h.predict(Far))), k + 8, 0)

out["seconds"] = time.time() - T0
os.makedirs(os.path.join(os.path.dirname(__file__), "results"), exist_ok=True)
with open(os.path.join(os.path.dirname(__file__), "results", f"{g.name}_k{k}.json"), "w") as fh:
    json.dump(out, fh, indent=1)
log("done")
