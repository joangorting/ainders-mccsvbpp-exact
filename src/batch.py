# SPDX-License-Identifier: MIT
"""Run solve() over many instances with a process pool; append JSON lines.

usage: batch.py UPSTREAM OUT.jsonl TLIMIT WORKERS SELECTOR [MAXCOUNT]
SELECTOR: comma list of substrings (any may match), prefix with '=' for a file of names.
Only instances whose published 1-hour ALNS value exceeds the rounded colgen LP are run.
"""
import csv, json, math, os, sys, time
from fractions import Fraction
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("OMP_NUM_THREADS", "1")
from check_upstream_semantics import find_folder


def alns_exact(I, up, name):
    """exact cost of the published detail solution"""
    tid = [t for t, m in enumerate(I.cnt) for _ in range(m)]
    with open(f"{up}/results/heuristics/alns/detail/{name}.csv", newline="") as f:
        used = {int(d["bin"]) for d in csv.DictReader(f)}
    return sum((I.cf[tid[b]] for b in used), Fraction(0))


def work(a):
    from instance import Instance
    import solve as S
    up, name, tl, cg = a
    t0 = time.time()
    try:
        I = Instance(find_folder(up, name))
        ub = alns_exact(I, up, name)
        r = S.solve(I, ub, tlimit=tl)
    except Exception as e:
        return dict(name=name, status="error", note=repr(e))
    out = dict(name=name, alns=str(ub), colgen=cg, status=r["status"], lp=r["lp"],
               lb=None if r["lb"] is None else str(r["lb"]), ub=None if r["ub"] is None else str(r["ub"]),
               t_root=round(r["t_root"], 2), time=round(time.time() - t0, 2),
               bins=None if r["bins"] is None else [[t, sorted(int(i) for i in b)] for t, b in r["bins"]],
               cuts=[[c, {str(k): int(v) for k, v in z.items()}] for c, z in r["cuts"]], lb_n=r.get("lb_n"))
    return out


def candidates(up):
    out = []
    for s in "123":
        cg = {}
        with open(f"{up}/results/lower_bounds/colgen_set{s}.csv", newline="") as f:
            for r in csv.DictReader(f):
                cg[r["instance"] if s != "2" else (r["instance"].split("/")[1], r["n_classes"])] = r
        with open(f"{up}/results/heuristics/alns/alns_best_set{s}.csv", newline="") as f:
            for r in csv.DictReader(f):
                if r["solver"] != "alns_3600s":
                    continue
                k = r["instance"] if s != "2" else (r["instance"].split("/")[1], r["n_classes"])
                lb = float(cg[k]["best_bound"])
                step = {"1": 2, "2": 100, "3": 0.01}[s]
                if math.ceil((lb - 0.006) / step) * step < float(r["objective"]) - 1e-6:
                    out.append((r["instance"], cg[k]["best_bound"], cg[k]["termination_reason"]))
    return out


if __name__ == "__main__":
    up, outp, tl, w, sel = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    mx = int(sys.argv[6]) if len(sys.argv) > 6 else 10 ** 9
    done = set()
    if os.path.exists(outp):
        done = {json.loads(l)["name"] for l in open(outp)}
    c = candidates(up)
    if sel[0] == "=":
        want = set(open(sel[1:]).read().split())
        c = [x for x in c if x[0] in want]
    else:
        c = [x for x in c if any(s in x[0] for s in sel.split(","))]
    c = [x for x in c if x[0] not in done]
    if len(c) > mx:
        c = [c[int(k * len(c) / mx)] for k in range(mx)]
    with Pool(min(w, 8)) as p, open(outp, "a") as f:
        for r in p.imap_unordered(work, [(up, n, tl, cg) for n, cg, _ in c]):
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(r["name"], r["status"], "lp", r.get("lp"), "lb", r.get("lb"), "ub", r.get("ub"), "alns", r.get("alns"),
                  "cg", r.get("colgen"), "t", r.get("t_root"), r.get("time"), r.get("note", ""), flush=True)
