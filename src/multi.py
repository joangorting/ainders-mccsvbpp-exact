# SPDX-License-Identifier: MIT
"""Several bin types (set1, set3): work upwards through the count vectors.

Start from the volume cut pi=v, z=Q.  For the cheapest surviving count vector n:
LP capped at n infeasible -> new cut; otherwise try capped dives.  Vectors that
stay undecided are skipped on the search side only (they limit the final bound),
and are finally attacked with the Ryan-Foster tree.
usage: multi.py UPSTREAM OUT.jsonl TLIMIT WORKERS NAMES_FILE"""
import json, os, random, sys, time
import numpy as np
from fractions import Fraction
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve import Instance, Pricer, colgen, make_cut, dive, restricted_milp, Counts, caps_of
from tree import prove
from batch import alns_exact, candidates
from check_upstream_semantics import find_folder
import deep as D


def multi(I, ub0, tl, seed=0, tree_frac=0.35):
    t0 = time.time()
    dl = t0 + tl
    rng = random.Random(seed)
    costs = [float(c) for c in I.cf]
    H = 40000
    pr = Pricer(I)
    vol = ([int(x) for x in I.v], {t: int(I.Q[t]) for t in I.types})
    cuts = [vol]
    out = dict(lp=None, ub=None, bins=None, lb=None, cuts=cuts, tree=None)
    best = ub0 + Fraction(1, 10 ** 6)
    C = Counts(I, best)
    C.cut(np.array(vol[0], dtype=np.int64), vol[1])
    # root LP: exact if it finishes quickly, heuristic otherwise
    r = colgen(pr, I.cnt, costs, tlimit=tl * 0.15, eps=1e-4)
    if r["status"] == "optimal":
        out["lp"] = r["lp"]
        pii, z = make_cut(pr, r["pi"])
        cuts.append(([int(x) for x in pii], {t: int(v) for t, v in z.items()}))
        C.cut(pii, z)
    else:
        r = colgen(pr, I.cnt, costs, init=r["master"].cols, tlimit=tl * 0.15, eps=1e-3, heur=H)
    out["t_root"] = round(time.time() - t0, 2)
    pool = dict.fromkeys(r["master"].cols)

    def accept(b):
        nonlocal best
        ok, why, cost = I.check(b)
        if ok and cost < best:
            best = cost
            out["ub"], out["bins"] = cost, b
            C.set_ub(cost)
            for p, zz in cuts:
                C.cut(np.array(p, dtype=np.int64), zz)

    t_end = t0 + tl * (1 - tree_frac)
    # a few cost-minimising dives for a first incumbent
    for k in range(4):
        if time.time() > t0 + tl * 0.35 or C.first() is None:
            break
        b = dive(I, I.cnt, costs, r["master"].cols, rng, t0 + tl * 0.4, k == 0, pool, float(best), heur=H, eps=1e-3)
        if b:
            accept(b)
    if C.first() is not None:
        b = restricted_milp(I, I.cnt, list(pool), min(10, tl * 0.1), costs)
        if b:
            accept(b)
    skip, dives = set(), 0
    while time.time() < t_end:
        n = C.first(skip)
        if n is None:
            if not skip:
                break
            skip = set()          # another round with fresh random dives
            n = C.first()
        caps = caps_of(I, n)
        nv = caps
        init = [c for c in pool if caps[c[0]]]
        stop = lambda pii, z: sum(z[t] * nv[t] for t in I.types) < int(pii.sum())
        r = colgen(pr, caps, costs, init=init[-6000:], tlimit=min(15, max(1, t_end - time.time())), eps=1e-4, stop=stop, heur=H if not cuts[1:] else 0)
        pool.update(dict.fromkeys(r["master"].cols))
        if r["status"] == "stopped":
            z = {t: int(v) for t, v in r["z"].items()}
            cuts.append(([int(x) for x in r["pii"]], z))
            C.cut(np.array(cuts[-1][0], dtype=np.int64), z)
            continue
        found = None
        if r["x"][:I.n].sum() < 1e-6 and r["status"] == "optimal":
            for k in range(3):
                if time.time() > t_end:
                    break
                found = dive(I, caps, costs, r["master"].cols, rng, t_end, k == 0, pool, heur=H, eps=1e-3)
                dives += 1
                if found:
                    break
            if not found and time.time() < t_end:
                found = restricted_milp(I, caps, list(pool), min(6, max(1, t_end - time.time())))
        if found:
            accept(found)
        else:
            skip.add(n)
    while time.time() < dl and C.first() is not None:
        # raise the bound one distinct cost value at a time
        n = C.first()
        c0 = C.cost(n)
        L = min([C.cost(m) for m in C.N[:2000] if C.cost(m) > c0] + [best])
        st, res = prove(I, L, list(pool)[-4000:], cuts, dl)
        if st == "found":
            accept(res)
        elif st == "proved":
            if L >= best and out["ub"] is not None:
                out["lb"], out["tree"] = best, res
                break
            out["lb"], out["tree"] = L, res
            # remember: everything below L is excluded; go on from L
            keep = np.array([C.cost(m) >= L for m in C.N])
            C.N, C.c = C.N[keep], C.c[keep]
            out["floor"] = str(L)
        else:
            break
    if C.first() is None:
        if out["tree"] is None or out["lb"] != best:
            if out["tree"] is None:
                out["lb"] = best
    elif out["tree"] is None:
        out["lb"] = C.cost(C.first())
    out["dives"] = dives
    out["status"] = "optimal" if out["ub"] is not None and out["lb"] == out["ub"] else "open"
    return out


if __name__ == "__main__":
    D.main(sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5], "multi")
