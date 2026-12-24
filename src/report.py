# SPDX-License-Identifier: MIT
"""Compare verified certificates with the published values.
usage: report.py UPSTREAM VERIFY.json OUT.csv [CCBPP_SOL_DIR]   (prints markdown tables)"""
import collections, csv, json, math, os, sys
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from instance import Instance
from batch import alns_exact


def _parse_ccbpp_sol(path):
    bins, cur, z, w = [], None, None, None
    for line in open(path):
        s = line.strip()
        if s.startswith("Z:"):
            z = int(s.split(":", 1)[1].strip())
        elif s.startswith("W:"):
            w = int(s.split(":", 1)[1].strip())
        elif s.startswith("Bin "):
            if cur is not None:
                bins.append(cur)
            cur = []
        elif s.startswith("Size:"):
            parts = s.split()
            cur.append((int(parts[1]), int(parts[3])))
    if cur is not None:
        bins.append(cur)
    if z is None or w is None or z != len(bins):
        raise ValueError(f"malformed CCBPP sol: {path}")
    return z, w, bins


def _ccbpp_sol_feasible_for(I, sol_path):
    z, w, bins = _parse_ccbpp_sol(sol_path)
    Q = I.Q[I.types[0]]
    if Q % w != 0:
        return None
    sc = Q // w
    c0_inst = sorted((I.v[i], I.col[i][0]) for i in range(I.n))
    c0_sol = sorted((sz * sc, col) for b in bins for sz, col in b)
    if c0_inst != c0_sol:
        return None
    pools = collections.defaultdict(collections.deque)
    for i in range(I.n):
        pools[(I.v[i], I.col[i][0])].append(i)
    for b in bins:
        idxs = [pools[(sz * sc, col)].popleft() for sz, col in b]
        if sum(I.v[i] for i in idxs) > Q:
            return None
        for c in range(len(I.K)):
            if len({I.col[i][c] for i in idxs}) > I.K[c]:
                return None
    return F(z) * I.cf[I.types[0]]


def main(up, vj, out, ccbpp_sol_dir=None):
    cg, al = {}, {}
    for s in "123":
        for r in csv.DictReader(open(f"{up}/results/lower_bounds/colgen_set{s}.csv", newline="")):
            cg[(r["instance"].split("/")[-1], r["n_classes"], "2") if s == "2" else r["instance"]] = r
        for r in csv.DictReader(open(f"{up}/results/heuristics/alns/alns_best_set{s}.csv", newline="")):
            if r["solver"] == "alns_3600s":
                al[r["instance"]] = r
    rows = []
    for v in json.load(open(vj)):
        if not v["ok"]:
            sys.exit("unverified certificate " + v["file"])
        p = v["instance"].split("/")
        name = "/".join(p[1:]) if p[0] in ("set2", "set3") else v["instance"]
        I = Instance(f"{up}/instances/{v['instance']}")
        a = alns_exact(I, up, name)
        c = cg[(p[-1], al[name]["n_classes"], "2") if p[0] == "set2" else name]
        lb, ub = F(v["lower_bound"]), None if v["upper_bound"] is None else F(v["upper_bound"])
        pub = F(c["best_bound"])
        g = I.cf[I.types[0]] if len(I.types) == 1 else None
        rounded = math.ceil((pub - F(6, 1000)) / g) * g if g else pub
        rows.append(dict(instance=name, classes=len(I.K), items=I.n, colgen_published=c["best_bound"],
                         colgen_status=c["termination_reason"], colgen_rounded=str(rounded), certified_lb=str(lb),
                         certified_ub="" if ub is None else str(ub), alns_1h=str(a), claim=v["claim"],
                         tree_nodes=v["tree_nodes"], cuts=v["cuts"], verify_ms=v["ms"],
                         _lb=lb, _ub=ub, _a=a, _r=rounded))
    rows.sort(key=lambda r: r["instance"])
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, [k for k in rows[0] if k[0] != "_"], extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    G = collections.defaultdict(collections.Counter)
    for r in rows:
        k = r["instance"].split("/")[0]
        for kk in (k, "total"):
            c = G[kk]
            c["n"] += 1
            opt = r["claim"] == "optimal"
            c["opt"] += opt
            c["opt_beats"] += opt and r["_ub"] < r["_a"]
            c["opt_ties"] += opt and r["_ub"] == r["_a"]
            c["alns_proved_by_lb"] += (not opt) and r["_lb"] == r["_a"]
            c["open_better_ub"] += (not opt) and r["_ub"] is not None and r["_ub"] < r["_a"]
            c["open_other"] += (not opt) and r["_lb"] != r["_a"] and not (r["_ub"] is not None and r["_ub"] < r["_a"])
            c["lb_up"] += r["_lb"] > r["_r"]
            c["tree"] += r["tree_nodes"] > 1
            if r["_lb"] > r["_a"] or (r["_ub"] is not None and r["_r"] > r["_ub"]):
                print("INCONSISTENT with published value:", r["instance"], r["_lb"], r["_ub"], r["_a"], r["_r"])
    cols = [("n", "certificates"), ("opt", "proven optimal"), ("opt_beats", "optimal, below 1h ALNS"), ("opt_ties", "optimal, equals 1h ALNS"),
            ("alns_proved_by_lb", "LB only, equals ALNS"), ("open_better_ub", "gap left, UB below ALNS"), ("open_other", "gap left, no better UB"),
            ("lb_up", "LB above rounded colgen"), ("tree", "pair-branching tree")]
    print("| subset | " + " | ".join(t for _, t in cols) + " |\n|" + "---|" * (len(cols) + 1))
    for k in sorted(G, key=lambda x: (x == "total", x)):
        print("| " + k + " | " + " | ".join(str(G[k][c]) for c, _ in cols) + " |")
    d = collections.Counter((r["_a"] - r["_ub"]) for r in rows if r["claim"] == "optimal" and r["_ub"] < r["_a"] and r["instance"].startswith("set2"))
    print("\nset2, proven optimal: cost below ALNS (100 = one bin):", dict(sorted((str(k), v) for k, v in d.items())))
    for sub in ("set2_1class", "set2_2classes", "set2_3classes"):
        ds = collections.Counter((r["_a"] - r["_ub"]) for r in rows if r["claim"] == "optimal" and r["_ub"] < r["_a"] and r["instance"].startswith(sub + "/"))
        print(f"  {sub}:", dict(sorted((str(k), v) for k, v in ds.items())))

    # Sibling-dominance check (Borges et al. 2020 / da Silva & Schouery 2025):
    # Every set2_2classes/set2_3classes instance adds classes to its set2_1class sibling (solved 1,080/1,080
    # by da Silva & Schouery 2025, INFORMSJoC/2023.0399), and every set2_3classes ALNS packing is feasible
    # for set2_2classes. When ccbpp_sol_dir is provided, published da Silva & Schouery 1-class packings
    # (.txt.sol) are also checked for direct multi-class feasibility (settling 81 additional W2 cases).
    # For set1, a smaller UB_k sibling packing is feasible for larger UB_k with the same ID/R.
    one_opt = {r["instance"].split("/", 1)[1]: r["_lb"] for r in rows if r["instance"].startswith("set2_1class/") and r["claim"] == "optimal"}
    for k, r in al.items():
        if k.startswith("set2_1class/"):
            stem = k.split("/", 1)[1]
            if stem not in one_opt:
                a_val = F(r["objective"])
                pub_lb = F(cg[(stem, "1", "2")]["best_bound"])
                rounded_1c = math.ceil((pub_lb - F(6, 1000)) / 100) * 100
                if rounded_1c == a_val:
                    one_opt[stem] = a_val
    set2_3_alns = {}
    for k, r in al.items():
        if k.startswith("set2_3classes/"):
            set2_3_alns[k.split("/", 1)[1]] = F(r["objective"])
    unsettled = collections.Counter()
    settled_by_sib = collections.Counter()
    unsettled_below_own = 0
    unsettled_below_best_pub = 0
    unsettled_delta = collections.defaultdict(collections.Counter)
    lb_eq_1c = 0
    lb_eq_1c_unsettled = 0
    for r in rows:
        if r["claim"] != "optimal":
            continue
        sub = r["instance"].split("/", 1)[0]
        if sub == "set2_1class":
            continue
        if sub in ("set2_2classes", "set2_3classes"):
            stem = r["instance"].split("/", 1)[1]
            c1 = one_opt.get(stem)
            pub_lb = max(r["_r"], c1) if c1 is not None else r["_r"]
            pub_ub = r["_a"]
            if sub == "set2_2classes" and stem in set2_3_alns:
                pub_ub = min(pub_ub, set2_3_alns[stem])
            if ccbpp_sol_dir is not None:
                sol_path = os.path.join(ccbpp_sol_dir, stem + ".txt.sol")
                if not os.path.exists(sol_path):
                    raise FileNotFoundError(
                        f"Missing required CCBPP solution file in {ccbpp_sol_dir}: {stem}.txt.sol"
                    )
                I_mc = Instance(f"{up}/instances/set2/{r['instance']}")
                sol_cost = _ccbpp_sol_feasible_for(I_mc, sol_path)
                if sol_cost is not None:
                    pub_ub = min(pub_ub, sol_cost)
            if c1 is not None and r["_lb"] == c1:
                lb_eq_1c += 1
            if pub_lb >= pub_ub:
                settled_by_sib[sub] += 1
                continue
            unsettled[sub] += 1
            if c1 is not None and r["_lb"] == c1:
                lb_eq_1c_unsettled += 1
            if r["_ub"] < r["_a"]:
                unsettled_below_own += 1
                unsettled_delta[sub][r["_a"] - r["_ub"]] += 1
            if r["_ub"] < pub_ub:
                unsettled_below_best_pub += 1
        elif sub == "set1":
            unsettled[sub] += 1
            if r["_ub"] < r["_a"]:
                unsettled_below_own += 1
            # Check tighter UB_k siblings in set1 (same prefix before _UB and same _R suffix)
            stem = r["instance"].split("/", 1)[1]
            pre, rest = stem.split("_UB", 1)
            ub_k, r_suf = rest.split("_R", 1)
            pub_ub = r["_a"]
            for ok, orow in al.items():
                if not ok.startswith("set1/"):
                    continue
                os_ = ok.split("/", 1)[1]
                if os_.startswith(pre + "_UB") and os_.endswith("_R" + r_suf):
                    ok_ub = int(os_.split("_UB", 1)[1].split("_R", 1)[0])
                    if ok_ub <= int(ub_k):
                        pub_ub = min(pub_ub, alns_exact(Instance(f"{up}/instances/{ok}"), up, ok))
            if r["_ub"] < pub_ub:
                unsettled_below_best_pub += 1
    mode = "incl. cited CCBPP archive" if ccbpp_sol_dir is not None else "upstream-only; pass CCBPP_SOL_DIR for full cited-archive check"
    print(f"\nSibling-dominance adjusted genuinely unsettled optima ({mode}): {sum(unsettled.values())} "
          f"(set1={unsettled['set1']}, set2_2classes={unsettled['set2_2classes']}, set2_3classes={unsettled['set2_3classes']}; "
          f"excluded sibling-settled: set2_2classes={settled_by_sib['set2_2classes']}, set2_3classes={settled_by_sib['set2_3classes']})")
    print(f"  unsettled below own 1h ALNS: {unsettled_below_own}; below best published packing (incl. siblings): {unsettled_below_best_pub}")
    print(f"  unsettled multi-class set2 below own ALNS by bins: "
          f"set2_2classes={dict(sorted((str(k), v) for k, v in unsettled_delta['set2_2classes'].items()))}, "
          f"set2_3classes={dict(sorted((str(k), v) for k, v in unsettled_delta['set2_3classes'].items()))}")
    print(f"  multi-class set2 optima with LB == set2_1class optimum: {lb_eq_1c} total ({lb_eq_1c_unsettled} unsettled)")


if __name__ == "__main__":
    main(*sys.argv[1:5])
