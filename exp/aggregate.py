"""Collect results/*.json into markdown tables (printed to stdout)."""
import glob, json, math, os

R = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(os.path.dirname(__file__), "results", "*.json")))]
DS = ["socfb-Caltech36", "socfb-Simmons81", "socfb-Haverford76", "socfb-Colgate88"]
KS = sorted({r["k"] for r in R})
idx = {(r["dataset"], r["k"]): r for r in R}

MAIN = ["Original FIS", "SVM (repo)", "SVM (repo) no-Jaccard", "TSK-DE est_min only",
        "TSK-DE (FastMap)", "GBDT ref (FastMap)", "Refined embedding", "Refined + TSK-DE",
        "GBDT ref (Refined)"]
ALG = ["GA", "PSO", "DE", "SA", "GWO", "Random"]


def table(metric, methods, title, pct=True):
    print(f"\n### {title}\n")
    for ds in DS:
        rows = [r for r in R if r["dataset"] == ds]
        if not rows:
            continue
        r0 = rows[0]
        print(f"**{ds}** (n={r0['n']}, m={r0['m']}, always-no accuracy = {100*r0['trivial_acc']:.2f}%)\n")
        print("| method | " + " | ".join(f"k={k}" for k in KS) + " |")
        print("|---|" + "---|" * len(KS))
        for meth in methods:
            cells = []
            for k in KS:
                r = idx.get((ds, k))
                if not r or meth not in r["methods"]:
                    cells.append("-"); continue
                val = r["methods"][meth][metric]
                cells.append(f"{100*val:.2f}" if pct else f"{val:.3f}")
            print(f"| {meth} | " + " | ".join(cells) + " |")
        print()


def algo_table():
    print("\n### Metaheuristic comparison (TSK on FastMap state, mean of 3 seeds, equal budget)\n")
    print("Accuracy % / MCC, averaged over the 4 graphs, per k.\n")
    print("| optimiser | " + " | ".join(f"k={k}" for k in KS) + " | mean rank |")
    print("|---|" + "---|" * (len(KS) + 1))
    ranks = {a: [] for a in ALG}
    for ds in DS:
        for k in KS:
            r = idx.get((ds, k))
            if not r:
                continue
            accs = sorted(ALG, key=lambda a: -r["methods"][f"TSK-{a} (FastMap)"]["acc"])
            for i, a in enumerate(accs):
                ranks[a].append(i + 1)
    for a in ALG:
        cells = []
        for k in KS:
            vals = [idx[(ds, k)]["methods"][f"TSK-{a} (FastMap)"] for ds in DS if (ds, k) in idx]
            if not vals:
                cells.append("-"); continue
            acc = sum(v["acc"] for v in vals) / len(vals)
            mcc = sum(v["mcc"] for v in vals) / len(vals)
            cells.append(f"{100*acc:.2f} / {mcc:.3f}")
        mr = sum(ranks[a]) / max(1, len(ranks[a]))
        print(f"| {a} | " + " | ".join(cells) + f" | {mr:.2f} |")


def storage():
    print("\n### Storage vs. a plain edge list\n")
    print("bits(method) = n * scalars_per_node * b, edge list = m * 2 * ceil(log2 n). "
          "Ratio < 1 means the representation is smaller than the edge list.\n")
    print("| graph | avg deg | k | Refined (k+1 scalars) fp32 | fp16 | acc fp16 % |")
    print("|---|---|---|---|---|---|")
    for ds in DS:
        for k in KS:
            r = idx.get((ds, k))
            if not r:
                continue
            n, m = r["n"], r["m"]
            el = m * 2 * math.ceil(math.log2(n))
            s = k + 1
            print(f"| {ds} | {2*m/n:.0f} | {k} | {n*s*32/el:.2f} | {n*s*16/el:.2f} | "
                  f"{100*r['methods']['Refined embedding fp16']['acc']:.2f} |")


table("acc", MAIN, "Overall accuracy (%) over all node pairs")
table("mcc", MAIN, "Matthews correlation coefficient", pct=False)
algo_table()
storage()
