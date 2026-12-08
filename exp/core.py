"""Shared pipeline: graph loading, FastMap embedding, exact r/R thresholds,
compressed-state node statistics, pair features and metrics.

Everything a classifier sees at query time is derived ONLY from the
compressed per-node state (coordinates + a handful of scalars per node),
never from the adjacency matrix. That is what makes the representation
"compressed". Ground truth is used only to build the state and to score.
"""
import os
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

DATA_DIR = os.path.join(os.path.dirname(__file__), "..")


# --------------------------------------------------------------------------
# Graph
# --------------------------------------------------------------------------
class Graph:
    def __init__(self, name):
        path = os.path.join(DATA_DIR, name)
        with open(path) as fh:
            n_hdr, _ = map(int, fh.readline().split())
            e = np.loadtxt(fh, dtype=np.int64, usecols=(0, 1))
        e = e - 1  # files are 1-indexed
        n = max(n_hdr, int(e.max()) + 1)
        e = e[e[:, 0] != e[:, 1]]
        e = np.sort(e, axis=1)
        e = np.unique(e, axis=0)
        self.name = name.replace(".txt", "")
        self.n = n
        self.edges = e
        self.m = len(e)
        A = np.zeros((n, n), dtype=bool)
        A[e[:, 0], e[:, 1]] = True
        A[e[:, 1], e[:, 0]] = True
        self.A = A
        self.deg = A.sum(1)

    def apsp(self):
        """Unweighted all-pairs shortest paths; unreachable = n (as in SrcCode.java)."""
        S = csr_matrix(self.A.astype(np.float64))
        D = shortest_path(S, method="D", unweighted=True, directed=False)
        D[np.isinf(D)] = self.n
        return D


# --------------------------------------------------------------------------
# FastMap (same algorithm as SrcCode.java, vectorised)
# --------------------------------------------------------------------------
def fastmap(D, k, seed=0, pivot_iters=5):
    rng = np.random.default_rng(seed)
    n = D.shape[0]
    Dsq = D.astype(np.float64) ** 2
    X = np.zeros((n, k))
    for c in range(k):
        b = int(rng.integers(n))
        a = b
        for _ in range(pivot_iters):
            a = int(np.argmax(Dsq[b]))
            b = int(np.argmax(Dsq[a]))
        dab = Dsq[a, b]
        if dab <= 1e-12:
            break
        x = (Dsq[a] + dab - Dsq[b]) / (2.0 * np.sqrt(dab))
        X[:, c] = x
        diff = x[:, None] - x[None, :]
        Dsq -= diff * diff
        np.maximum(Dsq, 0.0, out=Dsq)
    return X


def pairwise_dist(X):
    sq = (X * X).sum(1)
    G = sq[:, None] + sq[None, :] - 2.0 * X @ X.T
    np.maximum(G, 0.0, out=G)
    return np.sqrt(G)


# --------------------------------------------------------------------------
# Compressed state per node
# --------------------------------------------------------------------------
class State:
    """Per-node compressed state built once at compression time.

    Stored per node (beyond the k coordinates):
      lo   : distance of nearest NON-neighbour  (d < lo  => surely neighbour)
      hi   : distance of farthest neighbour     (d > hi  => surely not)
      deg  : degree
      mu, sd : mean / std of embedded distance to true neighbours
      rho  : embedded distance to the deg-th nearest node (kNN radius)
      comm : community id (Louvain on the true graph)
    """

    def __init__(self, g, X, comm=None, b=None):
        self.g, self.X, self.k = g, X, X.shape[1]
        self.b = b  # learned per-node radius (refined embedding only)
        n = g.n
        Dm = pairwise_dist(X)
        self.Dm = Dm  # cache for evaluation only (not part of the state)
        A = g.A
        big = np.inf
        eye = np.eye(n, dtype=bool)
        nonnbr = ~A & ~eye
        self.lo = np.where(nonnbr, Dm, big).min(1)
        self.hi = np.where(A, Dm, -big).max(1)
        deg = g.deg.astype(np.float64)
        self.deg = deg
        sums = np.where(A, Dm, 0).sum(1)
        self.mu = np.divide(sums, deg, out=np.zeros(n), where=deg > 0)
        sq = np.where(A, (Dm - self.mu[:, None]) ** 2, 0).sum(1)
        self.sd = np.sqrt(np.divide(sq, deg, out=np.zeros(n), where=deg > 0)) + 1e-6
        Ds = np.sort(np.where(eye, np.inf, Dm), axis=1)
        idx = np.clip(g.deg - 1, 0, n - 2)
        self.rho = Ds[np.arange(n), idx] + 1e-9
        # rank of every node in every row (eval-time convenience for the
        # optional rank feature; at query time it costs O(n k) per pair)
        order = np.argsort(np.where(eye, -1, Dm), axis=1, kind="stable")
        rank = np.empty_like(order)
        rank[np.arange(n)[:, None], order] = np.arange(n)[None, :]
        self.rank = rank  # 1 = nearest other node
        self.comm = comm if comm is not None else np.zeros(n, dtype=int)

    def stored_scalars_per_node(self, extras=True):
        return self.k + (7 if extras else 2)


def louvain(g, seed=0):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(g.n))
    G.add_edges_from(map(tuple, g.edges))
    comms = nx.community.louvain_communities(G, seed=seed)
    c = np.zeros(g.n, dtype=int)
    for i, s in enumerate(comms):
        c[list(s)] = i
    return c


# --------------------------------------------------------------------------
# Pairs
# --------------------------------------------------------------------------
def eval_pairs(n, max_pairs=1_500_000, seed=123):
    """All i<j pairs if small enough, else a uniform random sample."""
    total = n * (n - 1) // 2
    if total <= max_pairs:
        iu = np.triu_indices(n, 1)
        return iu[0], iu[1], True
    rng = np.random.default_rng(seed)
    u = rng.integers(0, n, max_pairs * 2)
    v = rng.integers(0, n, max_pairs * 2)
    keep = u != v
    u, v = u[keep][:max_pairs], v[keep][:max_pairs]
    return np.minimum(u, v), np.maximum(u, v), False


def definitive(st, u, v):
    """+1 sure neighbour, -1 sure non-neighbour, 0 ambiguous. Always correct."""
    d = st.Dm[u, v]
    yes = (d < st.lo[u]) | (d < st.lo[v])
    no = (d > st.hi[u]) | (d > st.hi[v])
    out = np.zeros(len(u), dtype=np.int8)
    out[yes] = 1
    out[no & ~yes] = -1
    return out


FEATURE_NAMES = [
    "est_min", "est_max",  # original variable (R-d)/(R-r), both endpoints
    "z_min",               # standardised distance vs neighbour-distance profile
    "knn_ratio_max",       # d / kNN radius (how far outside the deg-ball)
    "deg_pa",              # log degree product (preferential attachment)
    "same_comm",           # same Louvain community
    "rank_min",            # min over endpoints of rank / degree  (optional, O(nk) per query)
    "logit",               # sigmoid(b_u + b_v - d), refined embedding only
]


def pair_features(st, u, v, names=FEATURE_NAMES):
    d = st.Dm[u, v]
    cols = {}
    rng_u = st.hi[u] - st.lo[u]
    rng_v = st.hi[v] - st.lo[v]
    with np.errstate(divide="ignore", invalid="ignore"):
        eu = np.where(rng_u > 0, (st.hi[u] - d) / rng_u, 0.5)
        ev = np.where(rng_v > 0, (st.hi[v] - d) / rng_v, 0.5)
    eu, ev = np.clip(eu, 0, 1), np.clip(ev, 0, 1)
    if "est_min" in names:
        cols["est_min"] = np.minimum(eu, ev)
    if "est_max" in names:
        cols["est_max"] = np.maximum(eu, ev)
    if "z_min" in names:
        z = np.minimum((d - st.mu[u]) / st.sd[u], (d - st.mu[v]) / st.sd[v])
        cols["z_min"] = np.clip((z + 3) / 6, 0, 1)
    if "knn_ratio_max" in names:
        q = np.maximum(d / st.rho[u], d / st.rho[v])
        cols["knn_ratio_max"] = np.clip(q / 3, 0, 1)
    if "deg_pa" in names:
        L = np.log1p(st.deg)
        cols["deg_pa"] = (L[u] + L[v]) / (2 * L.max())
    if "same_comm" in names:
        cols["same_comm"] = (st.comm[u] == st.comm[v]).astype(np.float64)
    if "rank_min" in names:
        ru = st.rank[u, v] / np.maximum(st.deg[u], 1)
        rv = st.rank[v, u] / np.maximum(st.deg[v], 1)
        cols["rank_min"] = np.clip(np.minimum(ru, rv) / 4, 0, 1)
    if "logit" in names:
        cols["logit"] = 1.0 / (1.0 + np.exp(-(st.b[u] + st.b[v] - d)))
    return np.column_stack([cols[c] for c in names])


# --------------------------------------------------------------------------
# Metrics
# --------------------------------------------------------------------------
def metrics(y, p):
    y = y.astype(bool)
    p = p.astype(bool)
    tp = float(np.sum(y & p))
    tn = float(np.sum(~y & ~p))
    fp = float(np.sum(~y & p))
    fn = float(np.sum(y & ~p))
    N = tp + tn + fp + fn
    acc = (tp + tn) / N
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = (tp * tn - fp * fn) / den if den else 0.0
    tnr = tn / (tn + fp) if tn + fp else 0.0
    return dict(acc=acc, prec=prec, rec=rec, f1=f1, mcc=mcc,
                bal_acc=(rec + tnr) / 2, err=fp + fn, fp=fp, fn=fn)


# --------------------------------------------------------------------------
# Embedding refinement: learn coordinates + a per-node radius b_u so that
#   mu(u~v) = sigmoid(b_u + b_v - ||x_u - x_v||)
# is a calibrated fuzzy "are neighbours" membership. Initialised from FastMap.
# Full-batch logistic loss over all pairs, Adam optimiser.
# --------------------------------------------------------------------------
def refine_embedding(g, X0, iters=3000, lr=0.1, b0=0.75):
    A = g.A.astype(np.float64)
    n = g.n
    X = X0.astype(np.float64).copy()
    s = np.median(pairwise_dist(X)[g.A]) if g.m else 1.0
    X /= max(s, 1e-9)
    b = np.full(n, b0)
    params = [X, b]
    m1 = [np.zeros_like(p) for p in params]
    m2 = [np.zeros_like(p) for p in params]
    eye = np.eye(n, dtype=bool)
    for t in range(1, iters + 1):
        D = pairwise_dist(X) + 1e-9
        S = b[:, None] + b[None, :] - D
        G = 1.0 / (1.0 + np.exp(-S)) - A
        G[eye] = 0.0
        gb = 2.0 * G.sum(1)
        W = -G / D
        W[eye] = 0.0
        gX = 2.0 * (W.sum(1)[:, None] * X - W @ X)
        for i, gr in enumerate((gX, gb)):
            m1[i] = 0.9 * m1[i] + 0.1 * gr
            m2[i] = 0.999 * m2[i] + 0.001 * gr * gr
            params[i] -= lr * (m1[i] / (1 - 0.9 ** t)) / (np.sqrt(m2[i] / (1 - 0.999 ** t)) + 1e-8)
    return X, b
