# SPDX-License-Identifier: MIT
"""Count-vector driven exact solver.

 1. root column generation -> first cut  sum(pi) <= sum_t z_t n_t
 2. n* = cheapest integer count vector allowed by all cuts
 3. LP with type counts capped at n*: infeasible -> new cut, go to 2
 4. feasible -> look for a packing (diving with re-pricing, restricted MILP)
    found -> optimal; not found -> Ryan-Foster tree at n* (tree.py) or LB only
"""
import os, sys, time, json, random
import numpy as np
import highspy
from math import gcd
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from instance import Instance
from bp import Pricer, Master, colgen, make_cut, cg_single, SC


def int_costs(I):
    s = 1
    for t in I.types:
        d = I.cf[t].denominator
        s = s * d // gcd(s, d)
    return s, [int(c * s) for c in I.cf]


class Counts:
    """All count vectors cheaper than ub (exact ints), filtered by cuts."""

    def __init__(self, I, ub):
        self.I = I
        self.s, self.ic = int_costs(I)
        self.set_ub(ub)
        self.cuts = []

    def set_ub(self, ub):
        ubi = ub * self.s
        T = self.I.types
        rng = [range(0, min(self.I.cnt[t], int(ubi // self.ic[t])) + 1) for t in T]
        g = np.array(np.meshgrid(*[np.array(list(r), dtype=np.int64) for r in rng], indexing="ij")).reshape(len(T), -1).T
        # float prefilter with margin, exact on the survivors that matter
        cf = np.array([float(self.I.cf[t]) for t in T])
        c = g @ cf
        keep = c < float(ub) + 1e-6
        self.N = g[keep]
        self.c = c[keep]
        o = np.argsort(self.c, kind="stable")
        self.N, self.c = self.N[o], self.c[o]
        self.ub = ub

    def cost(self, n):
        return sum((self.I.cf[t] * int(k) for t, k in zip(self.I.types, n)), Fraction(0))

    def cut(self, pii, z):
        T = self.I.types
        lhs = int(np.sum(pii))
        zz = np.array([z[t] for t in T], dtype=np.int64)
        ok = self.N @ zz >= lhs
        k = int((~ok).sum())
        self.N, self.c = self.N[ok], self.c[ok]
        return k

    def first(self, skip=()):
        for n in self.N:
            n = tuple(int(x) for x in n)
            if n in skip:
                continue
            if self.cost(n) < self.ub:
                return n
        return None


def caps_of(I, n):
    c = [0] * len(I.Q)
    for t, k in zip(I.types, n):
        c[t] = k
    return c


class Residual:
    """Instance view restricted to a subset of the items."""

    def __init__(self, I, items):
        self.K, self.ncol, self.types, self.Q, self.cf, self.cnt = I.K, I.ncol, I.types, I.Q, I.cf, I.cnt
        self.items = items
        self.n = len(items)
        self.v = [I.v[i] for i in items]
        self.cid = [[row[i] for i in items] for row in I.cid]


def dive(I, caps, costs, cols, rng, deadline, first, pool, limit=None, heur=0, eps=1e-6):
    """One randomised dive at fixed counts. Returns bins or None."""
    items = list(range(I.n))
    caps = list(caps)
    bins = []
    cur = [(t, p) for t, p in cols]
    while items:
        if time.time() > deadline or sum(caps) == 0:
            return None
        R = Residual(I, items)
        pos = {i: j for j, i in enumerate(items)}
        init = {}
        for t, p in cur:
            if caps[t]:
                q = tuple(sorted(pos[i] for i in p if i in pos))
                if q:
                    init[(t, q)] = 1
        pr = Pricer(R)
        r = colgen(pr, caps, costs, init=list(init), tlimit=deadline - time.time(), heur=heur, eps=eps)
        if r["status"] == "time":
            return None
        x = r["x"]
        if x[:R.n].sum() > 1e-6:
            return None
        if limit is not None and sum(costs[t] for t, _ in bins) + r["lp"] > limit - 1e-6:
            return None
        cl = r["master"].cols
        xs = x[R.n:]
        cur = [(t, tuple(items[j] for j in p)) for (t, p), d in zip(cl, xs)]
        pool.update(dict.fromkeys(cur))
        order = np.argsort(-xs)
        chosen = [k for k in order if xs[k] > 1 - 1e-7]
        if not chosen:
            if first:
                chosen = [order[0]]
            else:
                cand = [k for k in order[:12] if xs[k] > 0.3 * xs[order[0]]]
                chosen = [rng.choices(cand, [xs[k] ** 2 for k in cand])[0]]
        gone = set()
        for k in chosen:
            t, p = cur[k]
            p = [i for i in p if i not in gone]
            if caps[t] == 0 or not p:
                continue
            caps[t] -= 1
            bins.append((t, p))
            gone.update(p)
        items = [i for i in items if i not in gone]
        first = first and True
    return bins


def restricted_milp(I, caps, pool, tlimit, costs=None):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(tlimit))
    inf = highspy.kHighsInf
    e = (np.array([], dtype=np.int32), np.array([]))
    for i in range(I.n):
        h.addRow(1.0, inf, 0, *e)
    for t in I.types:
        h.addRow(-inf, float(caps[t]), 0, *e)
    pool = [(t, p) for t, p in pool if caps[t]]
    for t, p in pool:
        idx = np.array(list(p) + [I.n + I.types.index(t)], dtype=np.int32)
        h.addCol(costs[t] if costs else 0.0, 0.0, 1.0, len(idx), idx, np.ones(len(idx)))
        h.changeColIntegrality(h.getNumCol() - 1, highspy.HighsVarType.kInteger)
    h.run()
    info = h.getInfo()
    if info.primal_solution_status != 2:
        return None
    x = h.getSolution().col_value
    seen = set()
    bins = []
    for (t, p), v in zip(pool, x):
        if v > 0.5:
            q = [i for i in p if i not in seen]
            seen.update(q)
            if q:
                bins.append((t, q))
    return bins if len(seen) == I.n else None


def solve(I, ub, tlimit=60, seed=0, ndive=6, log=None, milp=15):
    t0 = time.time()
    rng = random.Random(seed)
    dl = t0 + tlimit
    costs = [float(c) for c in I.cf]
    pr = Pricer(I)
    res = dict(status="open", lb=None, ub=None, bins=None, cuts=[], lp=None)
    eps = 1e-6 if len(I.types) == 1 else 2e-5
    r = colgen(pr, I.cnt, costs, tlimit=tlimit * 0.6, eps=eps)
    res["t_root"] = r["time"]
    if r["status"] != "optimal":
        res["status"] = "root-time"
        return res
    res["lp"] = r["lp"]
    C = Counts(I, ub)
    pii, z = make_cut(pr, r["pi"])
    C.cut(pii, z)
    res["cuts"].append(([int(x) for x in pii], z))
    pool = dict.fromkeys(r["master"].cols)
    skip = set()
    lb = None
    while True:
        n = C.first(skip)
        if n is None:
            break
        caps = caps_of(I, n)
        init = [c for c in pool if caps[c[0]]]
        r = colgen(pr, caps, costs, init=init, tlimit=max(1, dl - time.time()), eps=eps)
        if r["status"] != "optimal":
            lb = lb or n
            break
        pool.update(dict.fromkeys(r["master"].cols))
        if r["x"][:I.n].sum() > 1e-6:
            pii, z = make_cut(pr, r["pi"])
            if C.cut(pii, z) and sum(z[t] * k for t, k in zip(I.types, n)) < int(pii.sum()):
                res["cuts"].append(([int(x) for x in pii], z))
                continue
            skip.add(n)
            lb = lb or n
            continue
        lb = lb or n
        found = None
        for k in range(ndive):
            if time.time() > dl:
                break
            found = dive(I, caps, costs, r["master"].cols, rng, dl, k == 0, pool)
            if found:
                break
        if not found and milp and time.time() < dl:
            found = restricted_milp(I, caps, list(pool), min(milp, dl - time.time()))
        if found:
            ok, why, cost = I.check(found)
            if ok and cost < C.ub:
                res["bins"], res["ub"] = found, cost
                C.set_ub(cost)
                for a, b in res["cuts"]:
                    C.cut(np.array(a, dtype=np.int64), b)
                if n == lb:
                    break
                skip = {s for s in skip}
                break
            res["note"] = why
        skip.add(n)
        if time.time() > dl:
            break
    res["lb_n"] = lb
    res["lb"] = C.cost(lb) if lb is not None else None
    if lb is None:
        res["lb"] = ub      # everything cheaper than ub is cut off: ub optimal
        res["status"] = "ub-optimal"
    elif res["ub"] is not None and res["lb"] == res["ub"]:
        res["status"] = "optimal"
    res["ncol"] = len(pool)
    res["time"] = time.time() - t0
    return res
