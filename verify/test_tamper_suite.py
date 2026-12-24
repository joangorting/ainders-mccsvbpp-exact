#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Negative and positive controls for verify_mccsvbpp.py (standard library only).

  python3 -I -O -B test_tamper_suite.py [--upstream DIR --manifest M --certs DIR]

Part A  small synthetic instances defined below (no upstream data needed)
Part B  the same kind of attacks on real certificates (needs the upstream files)
Part C  brute-force differential test of the pricing proof and the count enumeration
Every mutant must be rejected with the reason named next to it.
"""
import argparse
import copy
import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import combinations, product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_mccsvbpp as V

F3 = ("bin_types.csv", "classes.csv", "items.csv")
RES = {"pass": 0, "fail": 0, "neg": 0, "pos": 0}


def note(ok, kind, name, detail):
    RES["pass" if ok else "fail"] += 1
    RES[kind] += 1
    print(("ok   " if ok else "FAIL ") + kind + " " + name + " :: " + detail)


# ------------------------------------------------------------ synthetic data
def files(types, classes, items):
    b = "bin_type,volume_capacity,count,cost\n" + "".join("%d,%s,%d,%s\n" % (k + 1, *t) for k, t in enumerate(types))
    c = "class,colors,capacity\n" + "".join("%d,%d,%d\n" % (k + 1, *t) for k, t in enumerate(classes))
    i = "volume" + "".join(",class_%d" % (k + 1) for k in range(len(classes))) + "\n"
    i += "".join(",".join(str(x) for x in r) + "\n" for r in items)
    return {"bin_types.csv": b.encode(), "classes.csv": c.encode(), "items.csv": i.encode()}


class World:
    def __init__(self):
        self.blobs, self.man = {}, {}

    def add(self, name, fs):
        for f in F3:
            p = "instances/%s/%s" % (name, f)
            self.blobs[p] = fs[f]
            self.man[p] = hashlib.sha256(fs[f]).hexdigest()

    def hashes(self, name):
        return {f: self.man["instances/%s/%s" % (name, f)] for f in F3}

    def read(self, p):
        return self.blobs[p]


def toys():
    W = World()
    # two triangles of half-bin items in two colours, one colour per bin: LP 3 bins, optimum 4
    W.add("toy/tri", files([("10.0", 9, "7.5")], [(2, 1)], [("5", 0)] * 3 + [("5", 1)] * 3))
    tri = dict(format=V.FORMAT, instance="toy/tri", sha256=W.hashes("toy/tri"), claim="optimal",
               lower_bound="30", upper_bound="30", solution=[[0, [0, 1]], [0, [2]], [0, [3, 4]], [0, [5]]],
               tree={"pair": [0, 1],
                     "together": {"cuts": [{"pi": [2, 0, 2, 1, 1, 1], "z": [2]}]},
                     "apart": {"cuts": [{"pi": [2, 2, 0, 1, 1, 1], "z": [2]}]}})
    split = copy.deepcopy(tri)
    split["tree"] = {"class": 0, "parts": [{"colour": 0, "pi": [1, 1, 1], "z": 2}, {"colour": 1, "pi": [1, 1, 1], "z": 2}]}
    # two bin types, decimal volumes and a fractional cost, two classes
    W.add("toy/mix", files([("10.5", 2, "3.25"), ("20", 2, "6.5")], [(3, 2), (4, 2)],
                           [("6.25", 0, 0), ("4.25", 0, 1), ("7.5", 1, 1), ("8.75", 2, 2), ("3.5", 1, 3), ("5.125", 2, 0)]))
    I = V.Inst({f: W.blobs["instances/toy/mix/" + f] for f in F3})
    best = brute_opt(I)
    v = I.iv
    z = [brute_max(I, [[i] for i in range(I.n)], [0] * I.n, v, t) for t in range(2)]
    mix = dict(format=V.FORMAT, instance="toy/mix", sha256=W.hashes("toy/mix"), claim="bounds", lower_bound="1",
               upper_bound=str(best[0]), solution=best[1], tree={"cuts": [{"pi": v, "z": z}]})
    # largest bound this one cut proves
    for a in sorted({I.c[0] * x + I.c[1] * y for x in range(3) for y in range(3)}, reverse=True):
        if a > 0 and a <= best[0] and V.survivors(I, a, [(sum(v), z)]) is None:
            mix["lower_bound"] = str(a)
            break
    mix["claim"] = "optimal" if Fraction(mix["lower_bound"]) == best[0] else "bounds"
    return W, tri, split, mix


# ------------------------------------------------------------ brute force
def feasible(I, items, t):
    return sum(I.v[i] for i in items) <= I.Q[t] and all(
        len({I.col[i][c] for i in items}) <= k for c, k in enumerate(I.K))


def brute_max(I, groups, conf, pi, t):
    best = 0
    G = range(len(groups))
    for r in range(len(groups) + 1):
        for S in combinations(G, r):
            if any(conf[a] >> b & 1 for a, b in combinations(S, 2)):
                continue
            it = [i for g in S for i in groups[g]]
            if feasible(I, it, t):
                best = max(best, sum(pi[i] for i in it))
    return best


def brute_opt(I):
    best = [None, None]

    def go(i, bins, cost):
        if best[0] is not None and cost >= best[0]:
            return
        if i == I.n:
            best[:] = [cost, [[t, list(b)] for t, b in bins]]
            return
        for t, b in bins:
            if feasible(I, b + [i], t):
                b.append(i)
                go(i + 1, bins, cost)
                b.pop()
        for t in range(len(I.Q)):
            if sum(1 for u, _ in bins if u == t) < I.m[t] and feasible(I, [i], t):
                go(i + 1, bins + [(t, [i])], cost + I.c[t])
    go(0, [], Fraction(0))
    return best


# ------------------------------------------------------------ mutants
def attempt(W, cert, raw=None):
    """-> (accepted, reason)"""
    try:
        c = V.load_json(raw if raw is not None else json.dumps(cert).encode())
        r = V.verify(c, W.read, W.man)
        return True, r["claim"]
    except V.Reject as e:
        return False, str(e)


def put(c, path, val):
    x = c
    for k in path[:-1]:
        x = x[k]
    x[path[-1]] = val


def get(c, path):
    for k in path:
        c = c[k]
    return c


def neg(W, name, cert, why, raw=None):
    ok, r = attempt(W, cert, raw)
    note(not ok and why in r, "neg", name, ("ACCEPTED " if ok else "rejected: ") + r)


def edit(base, *pv):
    c = copy.deepcopy(base)
    for p, v in pv:
        put(c, p, v)
    return c


def common(W, tag, B, leaf):
    """Attacks valid for any optimal certificate. leaf = path to a leaf's first cut."""
    I = V.Inst({f: W.read("instances/%s/%s" % (B["instance"], f)) for f in F3})
    N = lambda n, c, why, raw=None: neg(W, tag + "/" + n, c, why, raw)
    sol = B["solution"]
    cut = leaf + ["cuts", 0]
    pi, z = get(B, cut + ["pi"]), get(B, cut + ["z"])
    T = [t for t in range(len(I.Q)) if I.m[t] > 0]
    U = Fraction(B["upper_bound"])
    # -- primal side
    c = copy.deepcopy(B); c["solution"][0][1].pop() if len(sol[0][1]) > 1 else c["solution"].pop(0)
    if len(sol[0][1]) == 1:
        c["upper_bound"] = str(U - I.c[sol[0][0]])
    N("item-uncovered", c, "not packed exactly once")
    d = next(k for k, b in enumerate(sol) if len(b[1]) > 1)
    N("item-duplicated-in-bin", edit(B, (["solution", d, 1], sol[d][1] + [sol[d][1][0]])), "")
    two = sorted(sol[d][1][:2], key=lambda i: I.v[i])       # heavier item replaced by a copy of the lighter
    N("item-swapped-for-copy", edit(B, (["solution", d, 1, sol[d][1].index(two[1])], two[0])), "not packed exactly once")
    N("item-index-out-of-range", edit(B, (["solution", d, 1, 0], I.n)), "bad item list")
    N("item-index-negative", edit(B, (["solution", d, 1, 0], -1)), "bad item list")
    N("item-bool-as-int", edit(B, (["solution", d, 1, 0], True)), "bad item list")
    N("item-string-as-int", edit(B, (["solution", d, 1, 0], "1")), "bad item list")
    N("empty-bin", edit(B, (["solution"], sol + [[T[0], []]])), "bad item list")
    N("bin-type-out-of-range", edit(B, (["solution", 0, 0], len(I.Q))), "bad bin type")
    N("bin-type-bool", edit(B, (["solution", 0, 0], False)), "bad bin type")
    N("solution-missing", edit(B, (["solution"], None)), "bad solution")
    N("solution-all-in-one-bin", edit(B, (["solution"], [[T[0], list(range(I.n))]])), "volume overflow")
    # -- claims
    N("upper-bound-understated", edit(B, (["upper_bound"], str(U - 1)), (["lower_bound"], str(U - 1))), "solution cost differs")
    N("upper-bound-overstated", edit(B, (["upper_bound"], str(U + 1))), "solution cost differs")
    N("lower-bound-above-upper", edit(B, (["lower_bound"], str(U + 1))), "lower bound above upper bound")
    N("lower-only-forged-cost-rounding", edit(B, (["claim"], "lower_bound"), (["solution"], None), (["upper_bound"], None),
                                              (["lower_bound"], str(U + max(I.c)))), "not cut off")
    N("lower-only-by-one-millionth", edit(B, (["claim"], "lower_bound"), (["solution"], None), (["upper_bound"], None),
                                          (["lower_bound"], str(U + Fraction(1, 10 ** 6)))), "not cut off")
    N("optimal-with-gap", edit(B, (["lower_bound"], "1")), "claim does not match")
    N("bounds-claim-when-equal", edit(B, (["claim"], "bounds")), "claim does not match")
    N("lower-claim-with-solution", edit(B, (["claim"], "lower_bound")), "carries a solution")
    N("unknown-claim", edit(B, (["claim"], "OPTIMAL")), "unknown claim")
    N("negative-lower-bound", edit(B, (["lower_bound"], "-5")), "bad rational")
    N("zero-lower-bound", edit(B, (["lower_bound"], "0")), "must be positive")
    N("lower-bound-as-number", edit(B, (["lower_bound"], 5)), "bad rational")
    N("lower-bound-decimal-string", edit(B, (["lower_bound"], "5.0")), "bad rational")
    N("lower-bound-zero-denominator", edit(B, (["lower_bound"], "5/0")), "bad rational")
    N("lower-bound-unicode-digit", edit(B, (["lower_bound"], "\u0665")), "bad rational")
    N("lower-bound-trailing-newline", edit(B, (["lower_bound"], B["lower_bound"] + "\n")), "bad rational")
    # -- dual side
    k = max(range(I.n), key=lambda i: pi[i])
    N("dual-negative", edit(B, (cut + ["pi", k], -1)), "bad dual vector")
    N("dual-bool", edit(B, (cut + ["pi", k], True)), "bad dual vector")
    N("dual-null", edit(B, (cut + ["pi", k], None)), "bad dual vector")
    N("dual-string", edit(B, (cut + ["pi", k], str(pi[k]))), "bad dual vector")
    N("dual-huge", edit(B, (cut + ["pi", k], 10 ** 19)), "bad dual vector")
    N("dual-short", edit(B, (cut + ["pi"], pi[:-1])), "bad dual vector")
    N("dual-long", edit(B, (cut + ["pi"], pi + [0])), "bad dual vector")
    N("dual-inflated-one-item", edit(B, (cut + ["pi", k], pi[k] + 2 * max(z))), "pricing violated")
    N("dual-doubled", edit(B, (cut + ["pi"], [2 * x for x in pi])), "pricing violated")
    N("dual-zero", edit(B, (cut + ["pi"], [0] * I.n)), "not cut off")
    N("dual-one-item-dropped-to-halves", edit(B, (cut + ["pi"], [x // 2 for x in pi])), "not cut off")
    N("z-halved-forged-pricing", edit(B, (cut + ["z"], [x // 2 for x in z])), "pricing violated")
    N("z-zero", edit(B, (cut + ["z"], [0] * len(z))), "pricing violated")
    N("z-doubled", edit(B, (cut + ["z"], [2 * x for x in z])), "not cut off")
    N("z-negative", edit(B, (cut + ["z", T[0]], -1)), "bad z vector")
    N("z-bool", edit(B, (cut + ["z", T[0]], True)), "bad z vector")
    N("z-short", edit(B, (cut + ["z"], z[:-1])), "bad z vector")
    c = copy.deepcopy(B); del get(c, cut)["z"]
    N("z-missing", c, "wrong keys")
    N("pricing-claim-injected", edit(B, (cut + ["pricing_ok"], 1)), "wrong keys")
    N("leaf-no-cuts", edit(B, (leaf + ["cuts"], [])), "leaf without cuts")
    N("leaf-extra-flag", edit(B, (leaf + ["fathomed"], 1)), "wrong keys")
    # -- tree
    N("tree-null", edit(B, (["tree"], None)), "tree must be an object")
    N("tree-empty-object", edit(B, (["tree"], {})), "wrong keys")
    N("branch-missing-child", edit(B, (["tree"], {"pair": [0, 1], "together": B["tree"]})), "wrong keys")
    N("branch-null-child", edit(B, (["tree"], {"pair": [0, 1], "together": B["tree"], "apart": None})), "tree node must be an object")
    N("branch-same-item", edit(B, (["tree"], {"pair": [1, 1], "together": B["tree"], "apart": B["tree"]})), "bad branching pair")
    N("branch-bool-item", edit(B, (["tree"], {"pair": [True, 0], "together": B["tree"], "apart": B["tree"]})), "bad branching pair")
    N("branch-item-range", edit(B, (["tree"], {"pair": [0, I.n], "together": B["tree"], "apart": B["tree"]})), "bad branching pair")
    # -- identity of the instance
    h = B["sha256"]["items.csv"]
    N("hash-flipped", edit(B, (["sha256", "items.csv"], ("0" if h[0] != "0" else "1") + h[1:])), "differs from manifest")
    c = copy.deepcopy(B); del c["sha256"]["classes.csv"]
    N("hash-missing", c, "wrong keys")
    N("instance-unknown", edit(B, (["instance"], "toy/none")), "not in the pinned manifest")
    N("instance-path-escape", edit(B, (["instance"], "toy/../../etc")), "bad instance name")
    N("format-changed", edit(B, (["format"], "v0")), "unknown format")
    N("extra-top-level-key", edit(B, (["trusted"], 1)), "wrong keys")
    W2 = World(); W2.man = W.man; W2.blobs = dict(W.blobs) if W.blobs else {}
    p = "instances/%s/items.csv" % B["instance"]
    data = W.read(p)
    class R:
        man = W.man
        read = staticmethod(lambda q: data[:-2] + bytes([data[-2] ^ 1]) + data[-1:] if q == p else W.read(q))
    neg(R, tag + "/instance-file-byte-flipped", B, "file hash mismatch")
    # -- JSON level
    raw = json.dumps(B)
    N("json-float-z", None, "float literal", raw.replace('"z": [', '"z": [1.0, ', 1).encode())
    N("json-exponent", None, "float literal", raw.replace('"z": [', '"z": [1e3, ', 1).encode())
    N("json-nan", None, "float literal", raw.replace('"z": [', '"z": [NaN, ', 1).encode())
    N("json-duplicate-key", None, "duplicate JSON key", (raw[:-1] + ', "claim": "optimal"}').encode())
    N("json-truncated", None, "bad JSON", raw[:-5].encode())
    N("json-not-an-object", None, "object expected", b"[]")


def part_a():
    W, tri, split, mix = toys()
    for n, c in (("tri-tree", tri), ("tri-split", split), ("mix", mix)):
        ok, r = attempt(W, c)
        note(ok, "pos", "toy/" + n, r)
    lo = edit(tri, (["claim"], "lower_bound"), (["solution"], None), (["upper_bound"], None))
    note(attempt(W, lo)[0], "pos", "toy/lower-bound-only", "accepted")
    common(W, "toy-tree", tri, ["tree", "together"])
    # tree logic that a flat proof does not have
    flat = {"cuts": [{"pi": [1] * 6, "z": [2]}]}
    neg(W, "toy-tree/root-cut-only", edit(tri, (["tree"], flat)), "not cut off")
    neg(W, "toy-tree/children-swapped", edit(tri, (["tree", "together"], tri["tree"]["apart"]),
                                             (["tree", "apart"], tri["tree"]["together"])), "pricing violated")
    neg(W, "toy-tree/child-unproved", edit(tri, (["tree", "apart"], flat)), "not cut off")
    neg(W, "toy-tree/branch-on-merged-pair", edit(tri, (["tree", "together"], tri["tree"])), "already together")
    neg(W, "toy-tree/contradictory-pair", edit(tri, (["tree", "apart"], {"pair": [0, 1], "together": flat, "apart": tri["tree"]["apart"]})),
        "both together and apart")
    neg(W, "toy-tree/together-leaf-forgets-merge", edit(tri, (["tree", "together", "cuts", 0, "pi"], [2, 2, 2, 1, 1, 1])), "pricing violated")
    # split rule
    neg(W, "toy-split/missing-colour", edit(split, (["tree", "parts"], split["tree"]["parts"][:1])), "every colour")
    neg(W, "toy-split/colour-twice", edit(split, (["tree", "parts", 1], split["tree"]["parts"][0])), "colour order")
    neg(W, "toy-split/colour-bool", edit(split, (["tree", "parts", 1, "colour"], True)), "colour order")
    neg(W, "toy-split/z-forged", edit(split, (["tree", "parts", 0, "z"], 1)), "pricing violated")
    neg(W, "toy-split/z-zero", edit(split, (["tree", "parts", 0, "z"], 0)), "bad z value")
    neg(W, "toy-split/dual-negative", edit(split, (["tree", "parts", 0, "pi", 0], -1)), "bad dual vector")
    neg(W, "toy-split/dual-too-small", edit(split, (["tree", "parts", 0, "pi"], [1, 1, 0])), "below the claimed bound")
    neg(W, "toy-split/bad-class", edit(split, (["tree", "class"], 1)), "capacity 1")
    neg(W, "toy-split/class-bool", edit(split, (["tree", "class"], False)), "capacity 1")
    # split where it is not allowed: class capacity 2, and two bin types
    neg(W, "toy-mix/split-not-allowed", edit(mix, (["tree"], split["tree"])), "capacity 1")
    # exact arithmetic at the edge: volumes one part in 10^6 over capacity
    for vol, good in (("5", True), ("5.000001", False), ("5.000000000000001", False)):
        X = World()
        X.add("toy/edge", files([("10", 9, "7.5")], [(2, 1)], [("5", 0), (vol, 0)]))
        c = dict(format=V.FORMAT, instance="toy/edge", sha256=X.hashes("toy/edge"), claim="optimal", lower_bound="15/2",
                 upper_bound="15/2", solution=[[0, [0, 1]]], tree={"cuts": [{"pi": [1, 1], "z": [2]}]})
        if good:
            ok, r = attempt(X, c)
            note(ok, "pos", "edge/exact-fit", r)
        else:
            neg(X, "edge/volume-over-by-" + vol[2:], c, "volume overflow")
    X = World()
    X.add("toy/col", files([("10", 1, "7.5"), ("4", 2, "1")], [(3, 2)], [("1", 0), ("1", 1), ("1", 2)]))
    base = dict(format=V.FORMAT, instance="toy/col", sha256=X.hashes("toy/col"), claim="bounds", lower_bound="1",
                upper_bound="2", solution=[[1, [0, 1]], [1, [2]]], tree={"cuts": [{"pi": [1, 1, 1], "z": [2, 2]}]})
    note(attempt(X, base)[0], "pos", "col/base", "accepted")
    neg(X, "col/colour-limit", edit(base, (["solution"], [[1, [0, 1, 2]]]), (["upper_bound"], "1")), "colour limit")
    neg(X, "col/bin-count-overflow", edit(base, (["solution"], [[1, [0]], [1, [1]], [1, [2]]]), (["upper_bound"], "3")), "too many bins")
    neg(X, "col/cost-forged-by-type", edit(base, (["solution", 1, 0], 0)), "solution cost differs")


def part_b(up, man, certs):
    files_ = V.load_manifest(man)

    class W:
        man = files_
        blobs = None

        @staticmethod
        def read(p):
            with open(os.path.join(up, p), "rb") as f:
                return f.read()
    names = [f for f in sorted(os.listdir(certs)) if f.endswith(".json.gz")]
    flat, tree = [], []
    for f in names:
        c = V.read_cert(os.path.join(certs, f))
        if c["claim"] == "optimal" and "cuts" in c["tree"] and len(c["tree"]["cuts"]) == 1 and max(c["tree"]["cuts"][0]["pi"]) > 0:
            flat.append((os.path.getsize(os.path.join(certs, f)), f, c))
        elif c["claim"] == "optimal" and "pair" in c["tree"]:
            tree.append((os.path.getsize(os.path.join(certs, f)), f, c))
    pick = [next((x for x in sorted(flat, key=lambda q: q[:2]) if x[1].startswith(s)), None) for s in ("set1", "set2_1class")]
    for x in pick:
        if x is None:
            continue
        ok, r = attempt(W, x[2])
        note(ok, "pos", x[1], r)
        real(W, x[1].split(".json")[0][:40], x[2])
    if tree:
        _, f, c = min(tree, key=lambda q: q[:2])
        ok, r = attempt(W, c)
        note(ok, "pos", f, r)
        tag = "realtree"
        x = copy.deepcopy(c); del x["tree"]["apart"]
        neg(W, tag + "/missing-child", x, "wrong keys")
        x = copy.deepcopy(c); x["tree"] = c["tree"]["together"]
        ok, r = attempt(W, x)
        note(not ok, "neg", tag + "/together-subtree-as-root", r)
        x = copy.deepcopy(c); x["tree"] = c["tree"]["apart"]
        ok, r = attempt(W, x)
        note(not ok, "neg", tag + "/apart-subtree-as-root", r)
    # command line exit codes
    v = [sys.executable, "-I", "-O", "-B", os.path.join(HERE, "verify_mccsvbpp.py"), "--upstream", up, "--manifest", man]
    good = min(flat, key=lambda q: q[:2])
    good_path = os.path.join(certs, good[1])
    a = subprocess.run(v + ["--expect", "1", good_path], capture_output=True, text=True).returncode
    note(a == 0, "pos", "cli-good-expect-1", "exit %d" % a)
    a = subprocess.run(v + ["--expect", "2", good_path], capture_output=True, text=True).returncode
    note(a == 1, "neg", "cli-expect-mismatch", "exit %d" % a)
    with tempfile.TemporaryDirectory() as d:
        bad = edit(good[2], (["tree", "cuts", 0, "z"], [0] * len(good[2]["tree"]["cuts"][0]["z"])))
        q = os.path.join(d, "bad.json")
        with open(q, "w") as f:
            json.dump(bad, f)
        a = subprocess.run(v + [q], capture_output=True, text=True).returncode
        note(a == 1, "neg", "cli-bad-certificate", "exit %d" % a)
        with open(q + ".gz", "wb") as f:
            f.write(b"not gzip")
        a = subprocess.run(v + [q + ".gz"], capture_output=True, text=True).returncode
        note(a == 1, "neg", "cli-corrupt-gzip", "exit %d" % a)
        # Valid gzip header with corrupt deflate payload under --jobs 2 must fail cleanly without traceback
        zbad = os.path.join(d, "bad_body.json.gz")
        with open(zbad, "wb") as f:
            f.write(b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03\xff\xff\xff\xff")
        p = subprocess.run(v + ["--jobs", "2", good_path, zbad], capture_output=True, text=True)
        note(p.returncode == 1 and "Traceback" not in p.stderr and "RESULT: FAIL" in p.stdout,
             "neg", "cli-corrupt-gzip-body-jobs2", "exit %d" % p.returncode)
        # Duplicate instance in one run must be rejected
        dup_dir = os.path.join(d, "dups")
        os.makedirs(dup_dir)
        raw_good = open(good_path, "rb").read()
        open(os.path.join(dup_dir, "a.json.gz"), "wb").write(raw_good)
        open(os.path.join(dup_dir, "b.json.gz"), "wb").write(raw_good)
        p = subprocess.run(v + [dup_dir], capture_output=True, text=True)
        note(p.returncode == 1 and "duplicate instance" in p.stdout,
             "neg", "cli-duplicate-instance", "exit %d" % p.returncode)
        # Non-certificate entry in directory must be reported as SKIPPED
        skip_dir = os.path.join(d, "skip")
        os.makedirs(skip_dir)
        open(os.path.join(skip_dir, "a.json.gz"), "wb").write(raw_good)
        open(os.path.join(skip_dir, "notes.txt"), "w").write("ignore")
        p = subprocess.run(v + ["--expect", "1", skip_dir], capture_output=True, text=True)
        note(p.returncode == 0 and "SKIPPED 1 non-certificate entries" in p.stdout,
             "pos", "cli-report-skipped", "exit %d" % p.returncode)


def real(W, tag, B):
    common(W, tag, B, ["tree"])


class ColourOnly(V.Pricer):
    """Forces the second search (colour branching + knapsack)."""

    def _items(self, *a):
        raise V.Budget()


def part_c(rounds):
    rng = random.Random(20261224)
    bad = tested = 0
    for _ in range(rounds):
        n = rng.randint(3, 9)
        nc = rng.randint(1, 3)
        items = [(rng.choice(["%d", "%d.5", "%d.25"]) % rng.randint(1, 9),) + tuple(rng.randint(0, 4) for _ in range(nc)) for _ in range(n)]
        fs = files([(str(rng.randint(5, 25)), 3, "2.5")], [(5, rng.randint(1, 3)) for _ in range(nc)], items)
        I = V.Inst(fs)
        groups = [[i] for i in range(n)]
        for _ in range(rng.randint(0, 2)):
            if len(groups) > 2:
                a = groups.pop(rng.randrange(len(groups)))
                groups[rng.randrange(len(groups))] += a
        conf = [0] * len(groups)
        for _ in range(rng.randint(0, 3)):
            a, b = rng.sample(range(len(groups)), 2)
            conf[a] |= 1 << b
            conf[b] |= 1 << a
        pi = [rng.choice([0, rng.randint(0, 30), int(I.v[i] * 4)]) for i in range(n)]
        m = brute_max(I, groups, conf, pi, 0)
        P = V.Pricer(I, groups, conf)
        Q = ColourOnly(I, groups, conf)
        for z in {m, m + 1, m - 1, m // 2, 0}:
            if z >= 0:
                tested += 2
                bad += P.exceeds(pi, 0, z) is not (m > z)
                bad += Q.exceeds(pi, 0, z) is not (m > z)
    note(bad == 0, "pos", "pricing-vs-brute-force", "%d comparisons, %d disagreements" % (tested, bad))
    bad = tested = 0
    for _ in range(rounds):
        k = rng.randint(1, 4)
        I = V.Inst(files([(str(rng.randint(5, 9)), rng.randint(0, 3), "%d.%d" % (rng.randint(1, 9), rng.randint(0, 9))) for _ in range(k)]
                         + [("7", 2, "3.3")], [(1, 1)], [("1", 0)]))
        cuts = [(rng.randint(0, 40), [rng.randint(0, 12) for _ in range(k + 1)]) for _ in range(rng.randint(1, 3))]
        L = Fraction(rng.randint(1, 300), 10)
        want = any(sum(c * x for c, x in zip(I.c, n)) < L and all(sum(a * x for a, x in zip(z, n)) >= lhs for lhs, z in cuts)
                   for n in product(*[range(m + 1) for m in I.m]))
        tested += 1
        bad += (V.survivors(I, L, cuts) is not None) is not want
    note(bad == 0, "pos", "count-enumeration-vs-brute-force", "%d comparisons, %d disagreements" % (tested, bad))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream")
    ap.add_argument("--manifest")
    ap.add_argument("--certs")
    ap.add_argument("--rounds", type=int, default=1500)
    a = ap.parse_args()
    part_a()
    if a.upstream and a.manifest and a.certs:
        part_b(a.upstream, a.manifest, a.certs)
    else:
        print("note: part B skipped (needs --upstream --manifest --certs)")
    part_c(a.rounds)
    print("NEGATIVE mutants: %d, POSITIVE controls: %d, passed %d, failed %d" % (RES["neg"], RES["pos"], RES["pass"], RES["fail"]))
    good = RES["fail"] == 0 and RES["neg"] >= 50
    print("RESULT: " + ("PASS" if good else "FAIL"))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
