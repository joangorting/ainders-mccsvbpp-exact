# SPDX-License-Identifier: MIT
"""Second stage: cost-minimising dives, restricted MILP, then the Ryan-Foster tree.
usage: deep.py UPSTREAM OUT.jsonl TLIMIT WORKERS NAMES_FILE"""
import json, os, random, sys, time
from fractions import Fraction
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve import (Instance, Pricer, colgen, make_cut, cg_single, dive, restricted_milp, Counts, caps_of)
from tree import prove, minimal_cuts
from batch import alns_exact, candidates
from check_upstream_semantics import find_folder


def deep(I, ub0, tl, seed=0):
    t0 = time.time()
    dl = t0 + tl
    rng = random.Random(seed)
    costs = [float(c) for c in I.cf]
    single = len(I.types) == 1
    eps = 1e-6 if single else 2e-5
    pr = Pricer(I)
    if single:
        r = cg_single(pr, costs, tlimit=tl * 0.6)
        if r["status"] == "refuted":
            r["status"] = "optimal"
    else:
        r = colgen(pr, I.cnt, costs, tlimit=tl * 0.6, eps=eps)
    out = dict(lp=r["lp"], ub=None, bins=None, lb=None, cuts=[], tree=None, t_root=round(r["time"], 2))
    if r["status"] != "optimal":
        out["status"] = "root-time"
        return out
    cols = r["master"].cols
    pool = dict.fromkeys(cols)
    pii, z = (r["pii"], r["z"]) if single else make_cut(pr, r["pi"])
    cuts = [([int(x) for x in pii], {t: int(v) for t, v in z.items()})]
    step = min(I.cf[t] for t in I.types) if single else 0
    # ub0 is the published value; "ub0 + step" lets us also find a solution of equal value
    best = ub0 + (step if single else Fraction(1, 10 ** 6))
    # exact LP-level bound over count vectors
    C = Counts(I, best)
    C.cut(pii, z)
    k = 0
    t_dive = t0 + min(tl * 0.5, r["time"] + 20)
    while time.time() < t_dive:
        n = C.first()
        if n is None:
            break
        lim = float(best) - (float(step) if single else 0)
        b = dive(I, I.cnt, costs, cols, rng, t_dive, k == 0, pool, lim + (1e-3 if single else 0),
                 heur=20000, eps=1e-4)
        k += 1
        if not b and k % 5 == 0:
            b = restricted_milp(I, I.cnt, list(pool), min(8, max(0.1, t_dive - time.time())), costs)
        if b:
            ok, why, cost = I.check(b)
            if ok and cost < best:
                best = cost
                out["ub"], out["bins"] = cost, b
                C.set_ub(cost)
                for p, zz in cuts:
                    C.cut(__import__("numpy").array(p), zz)
    # tree: raise the bound from below, L = next value above the current bound, up to best
    L = best
    seedcols = list(pool)[-4000:] + list(cols)
    while time.time() < dl:
        if C.first() is None and out["ub"] is not None:
            out["lb"] = best
            out["cuts"] = cuts
            break
        st, res = prove(I, L, seedcols, cuts, dl)
        if st == "found":
            best = L = I.check(res)[2]
            out["ub"], out["bins"] = best, res
            seedcols += [(t, tuple(p)) for t, p in res]
            C.set_ub(best)
            for p, zz in cuts:
                C.cut(__import__("numpy").array(p), zz)
            continue
        if st == "proved":
            out["lb"], out["tree"] = L, res
        else:
            out["treenodes"] = res
        break
    if out["lb"] is None:
        n = C.first()
        out["lb"] = C.cost(n) if n is not None else best
        out["cuts"] = cuts
    out["status"] = "optimal" if out["ub"] is not None and out["lb"] == out["ub"] else "open"
    out["dives"] = k
    return out


def work(a):
    up, name, cg, tl, mode = a
    t0 = time.time()
    try:
        I = Instance(find_folder(up, name))
        al = alns_exact(I, up, name)
        if mode == "multi":
            from multi import multi
            r = multi(I, al, tl)
        else:
            r = deep(I, al, tl)
    except Exception as e:
        import traceback
        return dict(name=name, status="error", note=traceback.format_exc()[-300:])
    r.update(name=name, alns=str(al), colgen=cg, time=round(time.time() - t0, 2), method=mode)
    r["lb"] = None if r["lb"] is None else str(r["lb"])
    r["ub"] = None if r["ub"] is None else str(r["ub"])
    r["bins"] = None if r["bins"] is None else [[int(t), sorted(int(i) for i in b)] for t, b in r["bins"]]
    conv = lambda cs: [[[int(x) for x in p], {str(k): int(v) for k, v in z.items()}] for p, z in cs]
    r["cuts"] = conv(r["cuts"])
    st = [r["tree"]] if r["tree"] else []
    while st:
        nd = st.pop()
        if "pair" in nd:
            nd["pair"] = [int(x) for x in nd["pair"]]
            st += [nd["together"], nd["apart"]]
        else:
            nd["cuts"] = conv(nd["cuts"])
    return r


def main(up, outp, tl, w, namesf, mode="deep"):
    names = open(namesf).read().split()
    done = {json.loads(l)["name"] for l in open(outp)} if os.path.exists(outp) else set()
    cg = {n: c for n, c, _ in candidates(up)}
    with Pool(min(w, 8)) as p, open(outp, "a") as f:
        for r in p.imap_unordered(work, [(up, n, cg.get(n), tl, mode) for n in names if n not in done]):
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(r["name"], r["status"], "lp", r.get("lp"), "lb", r.get("lb"), "ub", r.get("ub"), "alns", r.get("alns"),
                  "t", r.get("t_root"), r.get("time"), "dives", r.get("dives"), "nodes", r.get("treenodes"), r.get("note", ""), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
