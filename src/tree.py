# SPDX-License-Identifier: MIT
"""Ryan-Foster branch-and-price: prove that no packing costs less than L, or find one.

Each node loops over the cheapest surviving count vector n*:  LP capped at n*
infeasible -> new cut; feasible and integral -> packing; fractional -> branch on
the item pair whose "same bin" value is closest to 1/2."""
import os, sys, time, copy
import numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bp import Pricer, colgen, make_cut, cg_single, SC
from solve import Counts, caps_of


COLOUR_FIRST = os.environ.get("MCCSVBPP_COLOUR_FIRST", "1") == "1"


def expand(groups, n, pii):
    out = [0] * n
    for g, p in zip(groups, pii):
        out[g[0]] = int(p)
    return out


def minimal_cuts(I, L, cuts):
    """Greedy removal of superfluous cuts at a leaf."""
    base = Counts(I, L)
    zs = [(sum(p), z) for p, z in cuts]
    M = np.array([[z[t] for t in I.types] for _, z in zs], dtype=np.int64)
    lhs = np.array([a for a, _ in zs], dtype=np.int64)
    viol = (base.N @ M.T) < lhs          # vectors x cuts
    exact = np.array([base.cost(n) < L for n in base.N]) if len(base.N) < 20000 else np.ones(len(base.N), bool)
    viol = viol[exact]
    left = np.ones(len(viol), bool)
    keep = []
    while left.any():
        k = int(np.argmax(viol[left].sum(axis=0)))
        if not viol[left][:, k].any():
            return None
        keep.append(k)
        left &= ~viol[:, k]
    return [cuts[k] for k in keep] or cuts[:1]


def prove(I, L, cols, cuts, deadline, maxnodes=10 ** 6, log=None):
    """Returns ('proved', tree) | ('found', bins) | ('limit', nodes)"""
    costs = [float(c) for c in I.cf]
    eps = 1e-6 if len(I.types) == 1 else 2e-5
    single = len(I.types) == 1
    root = {}
    stack = [(root, [[i] for i in range(I.n)], [], list(cuts), [(t, frozenset(p)) for t, p in cols])]
    nn = 0
    while stack:
        node, groups, apart, mycuts, mycols = stack.pop()
        nn += 1
        if nn > maxnodes or time.time() > deadline:
            return "limit", nn
        where = {}
        for g, m in enumerate(groups):
            for i in m:
                where[i] = g
        ap = sorted({(min(where[i], where[j]), max(where[i], where[j])) for i, j in apart})
        pr = Pricer(I, groups, ap)
        aps = [(i, j) for i, j in apart]
        big = [g for g in groups if len(g) > 1]
        # inherited columns that respect the decisions
        init = []
        for t, p in mycols:
            if any(i in p and j in p for i, j in aps):
                continue
            if any(0 < sum(i in p for i in g) < len(g) for g in big):
                continue
            init.append((t, tuple(sorted({where[i] for i in p}))))
        init = list(dict.fromkeys(init))
        C = Counts(I, L)
        for p, z in mycuts:
            C.cut(np.array(p, dtype=np.int64), z)
        branch = None
        while True:
            n = C.first()
            if n is None:
                break
            caps = list(I.cnt) if single else caps_of(I, n)
            nv = [n[I.types.index(t)] if t in I.types else 0 for t in range(len(I.Q))]

            def stop(pii, z):
                return sum(z[t] * nv[t] for t in I.types) < int(pii.sum())
            if single:
                r = cg_single(pr, costs, n[0], init, deadline - time.time())
                r["status"] = {"refuted": "stopped", "feasible": "optimal", "time": "time"}[r["status"]]
            else:
                r = colgen(pr, caps, costs, init=init, tlimit=deadline - time.time(), eps=eps, stop=stop)
            if r["status"] == "time":
                return "limit", nn
            cl = r["master"].cols
            init = list(dict.fromkeys(init + cl))
            if r["status"] == "stopped":
                pii, z = r["pii"], r["z"]
                # z from exact pricing (threshold value when no better column exists)
                z = {t: int(z[t]) for t in I.types}
                mycuts = mycuts + [(expand(groups, I.n, pii), z)]
                C.cut(np.array(mycuts[-1][0], dtype=np.int64), z)
                continue
            x = r["x"][pr.n:]
            if r["x"][:pr.n].sum() > 1e-6:
                return "limit", nn       # numerically undecided
            f = {}
            for (t, p), v in zip(cl, x):
                if v > 1e-7:
                    for a in range(len(p)):
                        for b in range(a + 1, len(p)):
                            f[p[a], p[b]] = f.get((p[a], p[b]), 0) + v
            fr = [(k, v) for k, v in f.items() if 1e-5 < v < 1 - 1e-5]
            if not fr:
                seen, bins = set(), []
                used = {}
                for (t, p), v in sorted(zip(cl, x), key=lambda q: -q[1]):
                    if v > 1e-7:
                        q = [i for g in p if g not in seen for i in groups[g]]
                        seen.update(p)
                        if q:
                            bins.append((t, q))
                ok, why, cost = I.check(bins)
                if ok and cost < L:
                    return "found", bins
                # over-covered fractional columns: fall back to any covered pair
                fr = [(k, v) for k, v in f.items() if v < 1 - 1e-5]
                if not fr:
                    return "limit", nn
            # pairs that share a colour first: keeping them apart costs a colour slot,
            # which is what makes the LP bound move when class limits are tight
            wt = pr.v

            def shared(a, b):
                return sum(1 for c in range(pr.nc) if pr.masks[c][a] & pr.masks[c][b])
            branch = min(fr, key=lambda kv: (-shared(*kv[0]) if COLOUR_FIRST else 0, round(abs(kv[1] - 0.55), 2),
                                             -int(wt[kv[0][0]] + wt[kv[0][1]])))[0]
            break
        if branch is None:
            node["cuts"] = minimal_cuts(I, L, mycuts)
            if node["cuts"] is None:
                return "limit", nn
        else:
            a, b = branch
            i, j = groups[a][0], groups[b][0]
            node["pair"] = [i, j]
            node["together"], node["apart"] = {}, {}
            un = [(t, frozenset(i for g in p for i in groups[g])) for t, p in init]
            if len(un) > 6000:
                un = un[-6000:]
            merged = [g for k, g in enumerate(groups) if k not in (a, b)] + [groups[a] + groups[b]]
            stack.append((node["apart"], groups, apart + [(i, j)], mycuts, un))
            stack.append((node["together"], merged, apart, mycuts, un))
        if log and nn % log == 0:
            print("  nodes", nn, "open", len(stack), flush=True)
    return "proved", root


def branch_and_price(I, res, tlimit, log=None):
    """Improve a result of solve() (fields bins, ub, cuts, pool) until closed or out of time."""
    dl = time.time() + tlimit
    L = res["L"]
    cuts = [(c, z) for c, z in res["cuts"]]
    cols = res["cols"]
    nodes = 0
    while True:
        st, out = prove(I, L, cols, cuts, dl, log=log)
        if st == "found":
            _, _, cost = I.check(out)
            res["bins"], res["ub"], L = out, cost, cost
            cols = cols + [(t, tuple(p)) for t, p in out]
            continue
        if st == "proved":
            res["tree"], res["lb"], res["status"] = out, L, "optimal" if res["ub"] == L else "ub-optimal"
        return res
