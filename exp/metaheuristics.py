"""Population / trajectory metaheuristics on the unit box [0,1]^D (minimise f).

All optimisers get the same evaluation budget so they can be compared fairly.
Each returns (best_x, best_f, curve) where curve[i] = best f after i+1 evals.
"""
import numpy as np


class _Tracker:
    def __init__(self, f, budget):
        self.f, self.budget, self.n = f, budget, 0
        self.best_x, self.best_f, self.curve = None, np.inf, []

    def __call__(self, x):
        if self.n >= self.budget:
            return np.inf
        val = self.f(x)
        self.n += 1
        if val < self.best_f:
            self.best_f, self.best_x = val, x.copy()
        self.curve.append(self.best_f)
        return val

    @property
    def done(self):
        return self.n >= self.budget

    def result(self):
        return self.best_x, self.best_f, np.array(self.curve)


def random_search(f, D, budget, rng, x0=None):
    t = _Tracker(f, budget)
    if x0 is not None:
        t(x0)
    while not t.done:
        t(rng.random(D))
    return t.result()


def ga(f, D, budget, rng, pop=40, pc=0.9, eta_c=15, eta_m=20, elite=2, x0=None):
    """Real-coded GA: tournament selection, SBX crossover, polynomial mutation."""
    t = _Tracker(f, budget)
    P = rng.random((pop, D))
    if x0 is not None:
        P[0] = x0
    F = np.array([t(x) for x in P])
    pm = 1.0 / D
    while not t.done:
        order = np.argsort(F)
        newP = [P[i].copy() for i in order[:elite]]
        newF = [F[i] for i in order[:elite]]
        while len(newP) < pop and not t.done:
            a = _tourn(F, rng); b = _tourn(F, rng)
            c1, c2 = P[a].copy(), P[b].copy()
            if rng.random() < pc:
                c1, c2 = _sbx(c1, c2, eta_c, rng)
            for c in (c1, c2):
                c[:] = _polymut(c, pm, eta_m, rng)
                if len(newP) < pop and not t.done:
                    newP.append(c); newF.append(t(c))
        P, F = np.array(newP), np.array(newF)
    return t.result()


def _tourn(F, rng, k=3):
    idx = rng.integers(0, len(F), k)
    return idx[np.argmin(F[idx])]


def _sbx(p1, p2, eta, rng):
    u = rng.random(len(p1))
    beta = np.where(u <= 0.5, (2 * u) ** (1 / (eta + 1)),
                    (1 / (2 * (1 - u))) ** (1 / (eta + 1)))
    c1 = 0.5 * ((1 + beta) * p1 + (1 - beta) * p2)
    c2 = 0.5 * ((1 - beta) * p1 + (1 + beta) * p2)
    swap = rng.random(len(p1)) < 0.5
    c1[swap], c2[swap] = c2[swap], c1[swap].copy()
    return np.clip(c1, 0, 1), np.clip(c2, 0, 1)


def _polymut(x, pm, eta, rng):
    x = x.copy()
    mask = rng.random(len(x)) < pm
    u = rng.random(len(x))
    delta = np.where(u < 0.5, (2 * u) ** (1 / (eta + 1)) - 1,
                     1 - (2 * (1 - u)) ** (1 / (eta + 1)))
    x[mask] += delta[mask]
    return np.clip(x, 0, 1)


def pso(f, D, budget, rng, pop=40, w=0.7298, c1=1.49618, c2=1.49618, vmax=0.2, x0=None):
    t = _Tracker(f, budget)
    X = rng.random((pop, D))
    if x0 is not None:
        X[0] = x0
    V = (rng.random((pop, D)) - 0.5) * 0.1
    F = np.array([t(x) for x in X])
    Pb, Pf = X.copy(), F.copy()
    while not t.done:
        g = Pb[np.argmin(Pf)]
        r1, r2 = rng.random((pop, D)), rng.random((pop, D))
        V = w * V + c1 * r1 * (Pb - X) + c2 * r2 * (g - X)
        V = np.clip(V, -vmax, vmax)
        X = np.clip(X + V, 0, 1)
        for i in range(pop):
            if t.done:
                break
            fi = t(X[i])
            if fi < Pf[i]:
                Pf[i], Pb[i] = fi, X[i].copy()
    return t.result()


def de(f, D, budget, rng, pop=40, Fw=0.5, CR=0.9, x0=None):
    """DE/rand/1/bin."""
    t = _Tracker(f, budget)
    P = rng.random((pop, D))
    if x0 is not None:
        P[0] = x0
    F = np.array([t(x) for x in P])
    while not t.done:
        for i in range(pop):
            if t.done:
                break
            a, b, c = rng.choice([j for j in range(pop) if j != i], 3, replace=False)
            mutant = np.clip(P[a] + Fw * (P[b] - P[c]), 0, 1)
            cross = rng.random(D) < CR
            cross[rng.integers(D)] = True
            trial = np.where(cross, mutant, P[i])
            ft = t(trial)
            if ft <= F[i]:
                P[i], F[i] = trial, ft
    return t.result()


def sa(f, D, budget, rng, T0=None, Tend_ratio=1e-3, step0=0.15, x0=None):
    """Simulated annealing with Gaussian moves on a random subset of coords
    and 1/5-rule step adaptation."""
    t = _Tracker(f, budget)
    x = rng.random(D) if x0 is None else x0.copy()
    fx = t(x)
    if T0 is None:  # estimate from a few random moves
        deltas = []
        for _ in range(10):
            y = np.clip(x + rng.normal(0, step0, D), 0, 1)
            deltas.append(abs(t(y) - fx))
        T0 = max(np.mean(deltas), 1e-6)
    T, step, acc_win = T0, step0, []
    alpha = Tend_ratio ** (1.0 / max(1, budget))
    while not t.done:
        y = x.copy()
        m = rng.random(D) < max(2.0 / D, 0.1)
        y[m] += rng.normal(0, step, m.sum())
        y = np.clip(y, 0, 1)
        fy = t(y)
        ok = fy <= fx or rng.random() < np.exp(-(fy - fx) / T)
        if ok:
            x, fx = y, fy
        acc_win.append(ok)
        if len(acc_win) == 50:
            rate = np.mean(acc_win); acc_win = []
            step = np.clip(step * (1.2 if rate > 0.2 else 0.8), 1e-3, 0.5)
        T *= alpha
    return t.result()


def gwo(f, D, budget, rng, pop=40, x0=None):
    """Grey Wolf Optimizer."""
    t = _Tracker(f, budget)
    X = rng.random((pop, D))
    if x0 is not None:
        X[0] = x0
    F = np.array([t(x) for x in X])
    max_iter = max(1, (budget - pop) // pop)
    it = 0
    while not t.done:
        idx = np.argsort(F)[:3]
        leaders = X[idx]
        a = 2 - 2 * it / max_iter
        for i in range(pop):
            if t.done:
                break
            new = np.zeros(D)
            for L in leaders:
                A = 2 * a * rng.random(D) - a
                C = 2 * rng.random(D)
                new += L - A * np.abs(C * L - X[i])
            X[i] = np.clip(new / 3, 0, 1)
            F[i] = t(X[i])
        it += 1
    return t.result()


ALGOS = {"GA": ga, "PSO": pso, "DE": de, "SA": sa, "GWO": gwo, "Random": random_search}
