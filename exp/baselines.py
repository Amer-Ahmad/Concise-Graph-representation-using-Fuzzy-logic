"""The two existing approaches from the repo, re-implemented for comparison.

1. original_fis  : SrcCode.java  (FastMap on shortest paths, exact r/R,
                   single-variable Mamdani FIS from Rules.fcl, COG).
2. svm_repo      : SrcCode_SVMHeuristics.java (FastMap on 1/2 adjacency
                   distances, heuristic r/R, 6 features, RBF kernel SVM).
                   Trained with a proper SVM solver (sklearn SVC) using the
                   same C and gamma, which is at least as strong as the
                   perceptron-style loop in the Java file.
"""
import numpy as np
from sklearn.svm import SVC
from core import fastmap, pairwise_dist, metrics, definitive, pair_features


# ---------------------------------------------------------------- original FIS
def _trian(x, a, b, c):
    x = np.asarray(x, dtype=float)
    left = np.where(b > a, (x - a) / (b - a + 1e-12), (x >= a).astype(float))
    right = np.where(c > b, (c - x) / (c - b + 1e-12), (x <= c).astype(float))
    return np.clip(np.minimum(left, right), 0, 1)


def build_rules_fcl_lut(res=2001):
    """Mamdani MIN/MAX/COG of Rules.fcl as a lookup table x -> NeighborStatus."""
    xs = np.linspace(0, 1, res)
    ys = np.linspace(0, 1, 1001)
    big = _trian(xs, 0, 0, 0.6)       # Closetobigr
    small = _trian(xs, 0.4, 1, 1)     # Closetosmallr
    r_yes = np.minimum(small, 1 - big)
    r_no = np.minimum(big, 1 - small)
    mf_no = _trian(ys, 0, 0, 0.5)
    mf_yes = _trian(ys, 0.5, 1, 1)
    agg = np.maximum(np.minimum(r_yes[:, None], mf_yes[None, :]),
                     np.minimum(r_no[:, None], mf_no[None, :]))
    s = agg.sum(1)
    out = np.where(s > 0, (agg * ys).sum(1) / np.maximum(s, 1e-12), 0.5)
    return xs, out


_LUT = build_rules_fcl_lut()


def original_fis(st, u, v, y):
    dfn = definitive(st, u, v)
    est = pair_features(st, u, v, names=["est_min"])[:, 0]
    # min over endpoints of the FIS output == FIS at the min input (monotone)
    status = np.interp(est, *_LUT)
    pred = np.where(dfn == 1, True, np.where(dfn == -1, False, status > 0.5))
    m = metrics(y, pred)
    m["definitive"] = float(np.mean(dfn != 0))
    amb = dfn == 0
    m["amb_acc"] = float(np.mean(pred[amb] == y[amb])) if amb.any() else 1.0
    return m


# ---------------------------------------------------------------- SVM repo
class SvmRepo:
    def __init__(self, g, k, use_jaccard=True, seed=42, n_train=12000):
        self.g, self.k = g, k
        n = g.n
        D = np.where(g.A, 1.0, 2.0)
        np.fill_diagonal(D, 0.0)
        X = fastmap(D, k, seed=seed, pivot_iters=1)
        self.X = X
        Dm = pairwise_dist(X)
        self.Dm = Dm
        A = g.A
        deg = g.deg
        r = np.full(n, 0.01)
        R = np.full(n, 2.5)
        has = deg > 0
        mind = np.where(A, Dm, np.inf).min(1)
        mean = np.where(A, Dm, 0).sum(1) / np.maximum(deg, 1)
        r[has] = np.maximum(0.01, mind[has] * 0.15)
        R[has] = mean[has] + 1.25 * (mean[has] - r[has])
        bad = has & (r >= R)
        R[bad] = r[bad] + 0.2
        self.r, self.R = r, R
        self.ird = np.minimum(0.95, deg / (max(1, n) * 0.15))
        self.density = g.m / (n * (n - 1) / 2)
        self.norm = np.linalg.norm(X, axis=1)
        self.use_jaccard = use_jaccard
        if use_jaccard:
            Af = A.astype(np.float32)
            self.inter = Af @ Af
        # training set: balanced edges / non-edges
        rng = np.random.default_rng(seed)
        half = n_train // 2
        e = g.edges[rng.permutation(g.m)[:half]]
        nu, nv = [], []
        while len(nu) < half:
            a, b = rng.integers(0, n, 2)
            if a != b and not A[a, b]:
                nu.append(min(a, b)); nv.append(max(a, b))
        tu = np.concatenate([e[:, 0], nu]); tv = np.concatenate([e[:, 1], nv])
        ty = np.concatenate([np.ones(len(e)), -np.ones(half)])
        self.clf = SVC(C=50.0, gamma=5.5, kernel="rbf", cache_size=2000)
        self.clf.fit(self.features(tu, tv), ty)

    def features(self, u, v):
        d = self.Dm[u, v]
        ru, Ru, rv, Rv = self.r[u], self.R[u], self.r[v], self.R[v]
        e1 = np.where(Ru - ru > 0, (Ru - d) / (Ru - ru), 0.5)
        e2 = np.where(Rv - rv > 0, (Rv - d) / (Rv - rv), 0.5)
        f0 = np.clip(np.minimum(e1, e2), 0, 1)
        f1 = np.clip((self.ird[u] + self.ird[v]) / 2, 0, 1)
        nn = self.norm[u] * self.norm[v]
        dot = (self.X[u] * self.X[v]).sum(1)
        cos = np.where(nn > 0, dot / np.maximum(nn, 1e-12), 0.0)
        f2 = (cos + 1) / 2
        if self.use_jaccard:
            inter = self.inter[u, v]
            union = self.g.deg[u] + self.g.deg[v] - inter
            f3 = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
        else:
            f3 = np.zeros(len(u))
        f4 = np.full(len(u), self.density)
        f5 = np.arccos(np.clip(cos, -1, 1)) / np.pi
        return np.column_stack([f0, f1, f2, f3, f4, f5])

    def predict(self, u, v, chunk=200_000):
        out = np.empty(len(u), dtype=bool)
        for s in range(0, len(u), chunk):
            sl = slice(s, s + chunk)
            out[sl] = self.clf.decision_function(self.features(u[sl], v[sl])) >= 0
        return out
