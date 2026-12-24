# SPDX-License-Identifier: MIT
"""Replay every upstream 1-hour ALNS detail solution exactly and compare its
cost with alns_best_*.csv (published rounded to 2 decimals)."""
import csv, os, sys, json, collections
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from instance import Instance


def find_folder(up, name):
    s = name.split("/")[0]
    if s == "set1":
        return os.path.join(up, "instances", name)
    return os.path.join(up, "instances", s.split("_")[0], name)


def main(up, out):
    stat = collections.defaultdict(collections.Counter)
    bad = []
    for s in "123":
        with open(f"{up}/results/heuristics/alns/alns_best_set{s}.csv", newline="") as f:
            rows = [r for r in csv.DictReader(f) if r["solver"] == "alns_3600s"]
        for r in rows:
            name = r["instance"]
            I = Instance(find_folder(up, name))
            tid = [t for t, m in enumerate(I.cnt) for _ in range(m)]
            bins = collections.defaultdict(list)
            with open(f"{up}/results/heuristics/alns/detail/{name}.csv", newline="") as f:
                for d in csv.DictReader(f):
                    bins[int(d["bin"])].append(int(d["item"]))
            ok, why, cost = I.check([(tid[b], v) for b, v in bins.items()])
            match = abs(cost - Fraction(r["objective"])) <= Fraction(1, 200)
            stat["set" + s][(why, "cost-match" if match else "cost-mismatch")] += 1
            if not ok or not match:
                bad.append([name, why, str(cost), r["objective"]])
    res = {k: {" / ".join(a): b for a, b in v.items()} for k, v in stat.items()}
    print(json.dumps(res, indent=1))
    print("exceptions:", len(bad), bad[:10])
    with open(out, "w") as f:
        json.dump({"summary": res, "exceptions": bad}, f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
