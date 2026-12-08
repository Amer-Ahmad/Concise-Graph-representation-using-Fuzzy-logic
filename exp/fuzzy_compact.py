"""Compact (pruned) fuzzy rule base, Pittsburgh-style genetic fuzzy system.

Instead of the full 2^p grid, the genome holds at most R_MAX candidate rules.
For every rule the metaheuristic decides
  - whether the rule is active,
  - for each input: LOW, HIGH or "don't care" (condition dropped),
  - its consequent w_r in [0,1].
Membership functions are shared sigmoids per input (as in fuzzy_tsk.TSK).

Inference (weighted average with a default "not neighbours" rule):
    y = sum_r w_r f_r / (sum_r f_r + eps0)
eps0 is the firing of an implicit default rule with consequent 0, so pairs
that no rule covers fall back to "not neighbours". Decision: y > 0.5.

Fitness = error + lam_rule * #rules + lam_cond * #conditions, so the
optimiser trades accuracy against size. Genes are all in [0,1].
"""
import numpy as np

S_MIN, S_MAX = 2.0, 60.0


class CompactFIS:
    def __init__(self, p, r_max=8):
        self.p, self.r_max = p, r_max
        self.per_rule = p + 2  # p antecedent genes, active gene, weight gene
        self.dim = 2 * p + 1 + r_max * self.per_rule

    def decode(self, g):
        p = self.p
        c = g[:p]
        s = np.exp(np.log(S_MIN) + g[p:2 * p] * (np.log(S_MAX) - np.log(S_MIN)))
        eps0 = 10 ** (-3 + 3 * g[2 * p])  # 1e-3 .. 1
        rules = []
        base = 2 * p + 1
        for r in range(self.r_max):
            gr = g[base + r * self.per_rule: base + (r + 1) * self.per_rule]
            if gr[p] < 0.5:
                continue
            ante = np.where(gr[:p] < 1 / 3, 0, np.where(gr[:p] > 2 / 3, 1, -1))  # 0 LOW, 1 HIGH, -1 DC
            if np.all(ante == -1):
                continue
            rules.append((ante, gr[p + 1]))
        return c, s, eps0, rules

    def output(self, Xf, g):
        c, s, eps0, rules = self.decode(g)
        if not rules:
            return np.zeros(len(Xf))
        H = 1.0 / (1.0 + np.exp(-s * (Xf - c)))
        num = np.zeros(len(Xf))
        den = np.full(len(Xf), eps0)
        for ante, w in rules:
            f = np.ones(len(Xf))
            for i, a in enumerate(ante):
                if a == 1:
                    f *= H[:, i]
                elif a == 0:
                    f *= 1.0 - H[:, i]
            num += w * f
            den += f
        return num / den

    def predict(self, Xf, g, chunk=500_000):
        out = np.empty(len(Xf), dtype=bool)
        for st in range(0, len(Xf), chunk):
            out[st:st + chunk] = self.output(Xf[st:st + chunk], g) > 0.5
        return out

    def size(self, g):
        _, _, _, rules = self.decode(g)
        return len(rules), int(sum(np.sum(a != -1) for a, _ in rules))

    def rules_text(self, g, names):
        c, s, eps0, rules = self.decode(g)
        lines = []
        for ante, w in sorted(rules, key=lambda t: -t[1]):
            conds = [f"{n} IS {'HIGH' if a == 1 else 'LOW'}" for n, a in zip(names, ante) if a != -1]
            lines.append(f"IF {' AND '.join(conds)} THEN neighbour = {w:.2f}")
        lines.append(f"(default: not neighbours, weight {eps0:.3f})")
        used = sorted({i for ante, _ in rules for i, a in enumerate(ante) if a != -1})
        mfs = [f"{names[i]}: HIGH = sigmoid({s[i]:.1f} * (x - {c[i]:.2f}))" for i in used]
        return lines, mfs


def make_fitness(model, Xf, y, lam_rule, lam_cond):
    y = y.astype(bool)

    def f(g):
        err = np.mean((model.output(Xf, g) > 0.5) != y)
        nr, nc = model.size(g)
        return err + lam_rule * nr + lam_cond * nc
    return f
