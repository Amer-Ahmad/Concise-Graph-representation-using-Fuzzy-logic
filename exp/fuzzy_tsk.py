"""Zero-order Takagi-Sugeno-Kang fuzzy classifier whose membership functions
and rule consequents are tuned by a metaheuristic (a "genetic fuzzy system").

Each input x_i in [0,1] has two complementary sigmoid terms:
    HIGH_i(x) = 1 / (1 + exp(-s_i (x - c_i)))      LOW_i(x) = 1 - HIGH_i(x)
The rule base is the full grid (2^p rules, AND = product). Because LOW+HIGH=1
the firing strengths already sum to 1, so the output is simply
    y(x) = sum_r  w_r * prod_i  mu_{r,i}(x_i)
and the pair is declared "neighbours" when y > 0.5.

Genome (all genes in [0,1]):  [c_1..c_p, s_1..s_p, w_1..w_{2^p}]
"""
import numpy as np

S_MIN, S_MAX = 2.0, 60.0


class TSK:
    def __init__(self, p):
        self.p = p
        self.R = 2 ** p
        self.dim = 2 * p + self.R

    def decode(self, g):
        p = self.p
        c = g[:p]
        s = np.exp(np.log(S_MIN) + g[p:2 * p] * (np.log(S_MAX) - np.log(S_MIN)))
        w = g[2 * p:]
        return c, s, w

    def firing(self, Xf, g):
        c, s, _ = self.decode(g)
        H = 1.0 / (1.0 + np.exp(-s * (Xf - c)))
        F = np.ones((Xf.shape[0], 1))
        for i in range(self.p):
            M = np.stack([1.0 - H[:, i], H[:, i]], axis=1)   # LOW, HIGH
            F = (F[:, :, None] * M[:, None, :]).reshape(Xf.shape[0], -1)
        return F

    def output(self, Xf, g):
        return self.firing(Xf, g) @ self.decode(g)[2]

    def predict(self, Xf, g, chunk=500_000):
        out = np.empty(len(Xf), dtype=bool)
        for s in range(0, len(Xf), chunk):
            out[s:s + chunk] = self.output(Xf[s:s + chunk], g) > 0.5
        return out

    def rules_text(self, g, names, top=8):
        """Human-readable strongest YES rules."""
        c, s, w = self.decode(g)
        order = np.argsort(-w)[:top]
        lines = []
        for r in order:
            bits = [(r >> (self.p - 1 - i)) & 1 for i in range(self.p)]
            ante = " AND ".join(f"{n} IS {'HIGH' if b else 'LOW'}" for n, b in zip(names, bits))
            lines.append(f"IF {ante} THEN neighbour={w[r]:.2f}")
        return lines


def make_fitness(model, Xf, y, kind="err"):
    y = y.astype(bool)
    pos = y.mean()

    def f(g):
        p = model.output(Xf, g) > 0.5
        if kind == "err":
            return np.mean(p != y)
        tp = np.sum(p & y); tn = np.sum(~p & ~y); fp = np.sum(p & ~y); fn = np.sum(~p & y)
        den = np.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
        return -((tp * tn - fp * fn) / den if den else 0.0)
    return f
