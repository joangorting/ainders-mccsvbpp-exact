# SPDX-License-Identifier: MIT
"""Instances with a class of capacity 1 and one bin type: solve colour by colour.
usage: split.py UPSTREAM OUT.jsonl WORKERS"""
import json, math, os, random, sys, time
from fractions import Fraction
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve import Instance, Residual, Pricer, colgen, make_cut, dive, restricted_milp
from batch import candidates, alns_exact
from check_upstream_semantics import find_folder


def work(a):
    up, name, cg = a
    t0 = time.time()
    I = Instance(find_folder(up, name))
    if 1 not in I.K or len(I.types) != 1:
        return None
    c, t = I.K.index(1), I.types[0]
    cost = [float(x) for x in I.cf]
    raw = [r[c] for r in I.col]
    lb, bins, parts, ok = 0, [], [], True
    for col in sorted(set(raw)):
        items = [i for i in range(I.n) if raw[i] == col]
        R = Residual(I, items)
        r = colgen(Pricer(R), I.cnt, cost)
        pii, z = make_cut(Pricer(R), r["pi"])
        k = -(-int(pii.sum()) // z[t])
        lb += k
        parts.append(dict(colour=col, pi=[int(x) for x in pii], z=int(z[t])))
        pool = dict.fromkeys(r["master"].cols)
        sol = None
        for m in range(k, k + 4):
            caps = [m if u == t else 0 for u in range(len(I.Q))]
            rng = random.Random(0)
            for q in range(4):
                sol = sol or dive(R, caps, cost, r["master"].cols, rng, time.time() + 5, q == 0, pool)
            sol = sol or restricted_milp(R, caps, list(pool), 5)
            if sol:
                break
        bins += [[u, sorted(int(items[j]) for j in p)] for u, p in sol]
    good, why, ub = I.check(bins)
    if not good:
        raise RuntimeError(name + why)
    return dict(name=name, alns=str(alns_exact(I, up, name)), colgen=cg, lb=str(lb * I.cf[t]), ub=str(ub), bins=bins,
                tree={"class": c, "parts": parts}, status="optimal" if ub == lb * I.cf[t] else "open",
                time=round(time.time() - t0, 2), method="split")


if __name__ == "__main__":
    up = sys.argv[1]
    with Pool(int(sys.argv[3])) as p, open(sys.argv[2], "w") as f:
        rs = [r for r in p.imap_unordered(work, [(up, n, cg) for n, cg, _ in candidates(up) if n.startswith("set2")]) if r]
        for r in rs:
            f.write(json.dumps(r) + "\n")
    print(len(rs), "split instances; optimal", sum(r["status"] == "optimal" for r in rs),
          "; equal to ALNS", sum(r["ub"] == r["alns"] for r in rs))
