# SPDX-License-Identifier: MIT
"""Exact parsing of MCCSVBPP instances (no floats)."""
import csv, os
from fractions import Fraction
from math import gcd


def lcm(a, b):
    return a * b // gcd(a, b)


class Instance:
    def __init__(self, folder):
        self.folder = folder
        with open(os.path.join(folder, "bin_types.csv"), newline="") as f:
            bt = [r for r in csv.DictReader(f)]
        with open(os.path.join(folder, "classes.csv"), newline="") as f:
            cl = [r for r in csv.DictReader(f)]
        with open(os.path.join(folder, "items.csv"), newline="") as f:
            it = [r for r in csv.DictReader(f)]
        self.Qf = [Fraction(r["volume_capacity"]) for r in bt]
        self.cnt = [int(r["count"]) for r in bt]
        self.cf = [Fraction(r["cost"]) for r in bt]
        self.classes = [r["class"] for r in cl]
        self.K = [int(r["capacity"]) for r in cl]
        self.vf = [Fraction(r["volume"]) for r in it]
        self.col = [[int(r["class_" + c]) for c in self.classes] for r in it]
        self.n = len(it)
        s = 1
        for x in self.Qf + self.vf:
            s = lcm(s, x.denominator)
        self.vscale = s
        self.v = [int(x * s) for x in self.vf]
        self.Q = [int(x * s) for x in self.Qf]
        # dense colour ids per class
        self.cid = []
        self.ncol = []
        for c in range(len(self.K)):
            ids = {k: j for j, k in enumerate(sorted({r[c] for r in self.col}))}
            self.cid.append([ids[r[c]] for r in self.col])
            self.ncol.append(len(ids))
        self.types = [t for t in range(len(self.Q)) if self.cnt[t] > 0]

    def check(self, bins):
        """bins: list of (type, [items]) -> (ok, reason, exact cost)."""
        seen = [0] * self.n
        used = [0] * len(self.Q)
        cost = Fraction(0)
        for t, items in bins:
            used[t] += 1
            cost += self.cf[t]
            if sum((self.vf[i] for i in items), Fraction(0)) > self.Qf[t]:
                return False, "volume", cost
            for c, k in enumerate(self.K):
                if len({self.col[i][c] for i in items}) > k:
                    return False, "colours", cost
            for i in items:
                seen[i] += 1
        if any(x != 1 for x in seen):
            return False, "coverage", cost
        if any(u > m for u, m in zip(used, self.cnt)):
            return False, "count", cost
        return True, "ok", cost
