#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anders Houlberg, Ainders Math Lab, Copenhagen (ORCID 0009-0001-5943-3957)
"""Solver-free exact verifier for MCCSVBPP certificates.

Python 3 standard library only.  No floats, no solver, no `assert` gates.
Run:  python3 -I -O -B verify_mccsvbpp.py --upstream DIR --manifest upstream_manifest.json [--expect N] [--jobs N] CERT...

What is proved
--------------
Instance: items i with volume v_i and one colour per class; bin types t with
capacity Q_t, cost c_t and count m_t.  A bin holds items of total volume <= Q_t
with at most K_c distinct colours in class c.  Every item is packed once, at
most m_t bins of type t are used, and the cost of the used bins is minimised.

Upper bound: the listed bins are checked directly with Fractions.

Lower bound L: the certificate holds a tree.  An inner node names two items
{i,j}; its children are "same bin" and "different bins", which covers every
packing.  A leaf holds cuts (pi, z), pi >= 0 integer per item, z_t >= 0 integer
per type.  The verifier proves by its own exhaustive search that no feasible
single bin of type t (respecting the pair decisions) has sum(pi) > z_t.  Summing
over the bins of any packing in the leaf gives
        sum_i pi_i <= sum_t z_t n_t        (n_t = number of type-t bins).
The verifier then enumerates ALL integer count vectors 0 <= n <= m with
c.n < L and checks that each one violates some cut.  So every packing in the
leaf costs >= L.  No rounding rule is trusted; integrality enters only through
the enumeration of integer vectors.

A second kind of root node ("split") covers classes with capacity 1; see check_split.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import zlib
from bisect import bisect_right
from fractions import Fraction
from math import gcd

FORMAT = "mccsvbpp-exact-cert-v1"
SH = 20
DEC = re.compile(r"(0|[1-9][0-9]*)(\.[0-9]+)?")
INT = re.compile(r"(0|[1-9][0-9]*)")
FRAC = re.compile(r"(0|[1-9][0-9]*)(/[1-9][0-9]*)?")
NAME = re.compile(r"[A-Za-z0-9_.]+(/[A-Za-z0-9_.]+)+")
MAXINT = 10 ** 18


class Reject(Exception):
    pass


class Budget(Exception):
    pass


def need(cond, msg):
    if cond is not True:
        raise Reject(msg)


# ---------------------------------------------------------------- strict JSON
def _no_float(s):
    raise Reject("float literal in certificate: " + s[:40])


def _pairs(p):
    d = {}
    for k, v in p:
        need(k not in d, "duplicate JSON key " + k)
        d[k] = v
    return d


def load_json(raw):
    try:
        return json.loads(raw.decode("ascii"), parse_float=_no_float, parse_constant=_no_float,
                          object_pairs_hook=_pairs)
    except (ValueError, RecursionError) as e:
        raise Reject("bad JSON: " + str(e)[:80])


def keys(d, req):
    need(type(d) is dict, "object expected")
    need(set(d) == set(req), "wrong keys %s" % sorted(d))


def is_int(x, lo, hi):
    return type(x) is int and lo <= x <= hi


def frac(s, what):
    need(type(s) is str and FRAC.fullmatch(s) is not None, "bad rational for " + what)
    return Fraction(s)


# ---------------------------------------------------------------- instance
def sha(b):
    return hashlib.sha256(b).hexdigest()


def table(raw, header):
    rows = [r for r in csv.reader(io.StringIO(raw.decode("ascii"), newline="")) if r]
    need(len(rows) >= 2 and rows[0] == header, "unexpected CSV header")
    for r in rows[1:]:
        need(len(r) == len(header), "ragged CSV")
    return rows[1:]


def dec(s):
    need(DEC.fullmatch(s) is not None, "bad decimal " + s[:30])
    return Fraction(s)


def cint(s):
    need(INT.fullmatch(s) is not None, "bad integer " + s[:30])
    return int(s)


class Inst:
    def __init__(self, blobs):
        bt = table(blobs["bin_types.csv"], ["bin_type", "volume_capacity", "count", "cost"])
        cl = table(blobs["classes.csv"], ["class", "colors", "capacity"])
        it = table(blobs["items.csv"], ["volume"] + ["class_" + r[0] for r in cl])
        need([cint(r[0]) for r in bt] == list(range(1, len(bt) + 1)), "bin type ids")
        need([cint(r[0]) for r in cl] == list(range(1, len(cl) + 1)), "class ids")
        self.Q = [dec(r[1]) for r in bt]
        self.m = [cint(r[2]) for r in bt]
        self.c = [dec(r[3]) for r in bt]
        self.K = [cint(r[2]) for r in cl]
        self.v = [dec(r[0]) for r in it]
        self.col = [[cint(x) for x in r[1:]] for r in it]
        self.n = len(it)
        need(all(q > 0 for q in self.Q) and all(c > 0 for c in self.c), "non-positive bin data")
        need(all(v > 0 for v in self.v), "non-positive volume")
        s = 1
        for x in self.Q + self.v:
            s = s * x.denominator // gcd(s, x.denominator)
        self.iv = [int(x * s) for x in self.v]      # exact: s is a common denominator
        self.iQ = [int(x * s) for x in self.Q]
        s = 1
        for x in self.c:
            s = s * x.denominator // gcd(s, x.denominator)
        self.cs = s
        self.ic = [int(x * s) for x in self.c]


# ---------------------------------------------------------------- pricing proof
class Pricer:
    """Exhaustive proof that no feasible bin has value > z."""

    def __init__(self, I, groups, conf):
        self.K = I.K
        self.iQ = I.iQ
        self.vol = [sum(I.iv[i] for i in g) for g in groups]
        self.mask = []
        for c in range(len(I.K)):
            row = []
            for g in groups:
                m = 0
                for i in g:
                    m |= 1 << I.col[i][c]
                row.append(m)
            self.mask.append(row)
        self.groups = groups
        self.conf = conf                    # conf[a] = bitmask of groups in conflict with a
        self.nodes = 0

    def exceeds(self, pi, t, z):
        """True iff some feasible bin of type t has pi-value > z."""
        Q = self.iQ[t]
        self.Q, self.z = Q, z
        self.p = [sum(pi[i] for i in g) for g in self.groups]
        p, vol = self.p, self.vol
        A = []
        for a in range(len(self.groups)):
            if p[a] > 0 and vol[a] <= Q and all(
                    self.mask[c][a].bit_count() <= k for c, k in enumerate(self.K)):
                A.append(a)
        if not A:
            return False
        A.sort(key=lambda a: (Fraction(-p[a], vol[a]), a))
        rem, lam = Q, 0
        for a in A:
            rem -= vol[a]
            if rem < 0:
                lam = (p[a] << SH) // vol[a]
                break
        self.anyconf = any(self.conf[a] for a in A)
        # Two complete searches exist; which one runs matters for speed only.
        # Item enumeration is tried first with a node budget.
        self._prefix(A)
        self.budget = 400000
        try:
            return self._items(0, Q, z, 0, tuple([0] * len(self.K)))
        except Budget:
            pass
        return self._rec(A, [0] * len(self.K), lam, max(1, lam >> 3))

    def _bound(self, A, inn, lam):
        """Valid upper bound (scaled by 2^SH) on any bin built from A that uses,
        in class c, the colours inn[c] plus at most K_c-|inn[c]| others."""
        p, vol = self.p, self.vol
        r = []
        tot = 0
        for a in A:
            x = (p[a] << SH) - lam * vol[a]
            if x > 0:
                r.append((a, x))
                tot += x
        best, bc, bg = tot, -1, None
        for c, k in enumerate(self.K):
            mk = self.mask[c]
            ic = inn[c]
            g = {}
            s = 0
            for a, x in r:
                u = mk[a] & ~ic
                if u:
                    u &= -u
                    g[u] = g.get(u, 0) + x
                else:
                    s += x
            k -= ic.bit_count()
            if k > 0:
                s += sum(g.values()) if len(g) <= k else sum(sorted(g.values(), reverse=True)[:k])
            if s < best:
                best, bc, bg = s, c, g
        return best + lam * self.Q, bc, bg

    def _rec(self, A, inn, lam, step0):
        self.nodes += 1
        if not A:
            return False
        K = self.K
        bind, ex = -1, 0
        for c, k in enumerate(K):
            m = inn[c]
            mk = self.mask[c]
            for a in A:
                m |= mk[a]
            e = m.bit_count() - k
            if e > ex:
                bind, ex = c, e
        if bind < 0:
            return self._knap_start(A)
        thr = ((self.z + 1) << SH) - 1       # bound <= thr  =>  integer value <= z
        b, bc, bg = self._bound(A, inn, lam)
        if b <= thr:
            return False
        step = step0
        for _ in range(8):
            imp = False
            for l in (lam + step, lam - step):
                if l < 0:
                    continue
                x = self._bound(A, inn, l)
                if x[0] < b:
                    b, bc, bg = x
                    lam = l
                    if b <= thr:
                        return False
                    imp = True
                    break
            if not imp:
                step >>= 1
                if step == 0:
                    break
        # choose class and colour (heuristic only; both children are explored)
        ok = False
        if bc >= 0:
            m = inn[bc]
            for a in A:
                m |= self.mask[bc][a]
            ok = m.bit_count() > K[bc]
        if not ok:
            bc = bind
            bg = {}
            for a in A:
                u = self.mask[bc][a] & ~inn[bc]
                u &= -u
                if u:
                    bg[u] = bg.get(u, 0) + self.p[a]
        mk = self.mask[bc]
        if bg:
            bit = max(bg, key=lambda u: (bg[u], u))
        else:
            m = 0
            for a in A:
                m |= mk[a] & ~inn[bc]
            bit = m & -m
        need(bit != 0 and bit & inn[bc] == 0, "internal: no branching colour")
        # child 1: colour `bit` counted as used -> drop items that no longer fit the class limit
        i2 = list(inn)
        i2[bc] |= bit
        ib, kb = i2[bc], K[bc]
        if self._rec([a for a in A if (mk[a] | ib).bit_count() <= kb], i2, lam, step0):
            return True
        # child 2: colour `bit` not used
        return self._rec([a for a in A if not mk[a] & bit], inn, lam, step0)

    def _items(self, s, rem, nd, blocked, use):
        """Is there a feasible extension from A[s:] with volume <= rem and value > nd?"""
        self.nodes += 1
        self.budget -= 1
        if self.budget < 0:
            raise Budget()
        PV, PP, kv, kp, A = self.PV, self.PP, self.kv, self.kp, self.kA
        k = len(A)
        for j in range(s, k):
            t = bisect_right(PV, PV[j] + rem) - 1
            b = PP[t] - PP[j]
            if t < k:
                b += kp[t] * (rem - (PV[t] - PV[j])) // kv[t]
            if b <= nd:
                return False
            a = A[j]
            if kv[j] > rem or blocked >> a & 1:
                continue
            u2 = tuple([u | m[a] for u, m in zip(use, self.mask)])
            if any(u.bit_count() > lim for u, lim in zip(u2, self.K)):
                continue
            if kp[j] > nd:
                return True
            if self._items(j + 1, rem - kv[j], nd - kp[j], blocked | self.conf[a], u2):
                return True
        return False

    def _prefix(self, A):
        self.kA = A
        self.kp = [self.p[a] for a in A]
        self.kv = [self.vol[a] for a in A]
        PV, PP = [0], [0]
        for x, y in zip(self.kv, self.kp):
            PV.append(PV[-1] + x)
            PP.append(PP[-1] + y)
        self.PV, self.PP = PV, PP

    def _knap_start(self, A):
        self._prefix(A)
        return self._knap(0, self.Q, self.z, 0)

    def _knap(self, s, rem, nd, blocked):
        """Is there a subset of A[s:] with volume <= rem and value > nd (nd >= 0)?"""
        self.nodes += 1
        PV, PP, kv, kp, A = self.PV, self.PP, self.kv, self.kp, self.kA
        k = len(A)
        base_v = -1
        for j in range(s, k):
            # Dantzig bound on A[j:]
            t = bisect_right(PV, PV[j] + rem) - 1
            b = PP[t] - PP[j]
            if t < k:
                b += kp[t] * (rem - (PV[t] - PV[j])) // kv[t]
            if b <= nd:
                return False
            if kv[j] > rem:
                continue
            if self.anyconf:
                if blocked >> A[j] & 1:
                    continue
                nb = blocked | self.conf[A[j]]
            else:
                # dominated by the item tried just before at this level: swapping
                # gives an already explored bin that is at least as good
                if base_v >= 0 and kv[base_v] <= kv[j] and kp[base_v] >= kp[j]:
                    continue
                base_v = j
                nb = 0
            if kp[j] > nd:
                return True
            if self._knap(j + 1, rem - kv[j], nd - kp[j], nb):
                return True
        return False


# ---------------------------------------------------------------- lower bound
def survivors(I, L, cuts):
    """Yield whether some integer count vector with cost < L obeys every cut."""
    T = [t for t in range(len(I.Q)) if I.m[t] > 0]
    limit = L * I.cs
    # cost.n < limit with integers  <=>  cost.n <= lim
    lim = -((-limit.numerator) // limit.denominator) - 1
    if lim < 0:
        return None
    # last type is solved in closed form
    last = T[-1]

    def go(k, left, cur):
        t = T[k]
        if t == last:
            hi = min(I.m[t], left // I.ic[t])
            for lhs, z in cuts:
                d = lhs - sum(z[u] * n for u, n in cur)
                if d > 0:
                    if z[t] * hi < d:
                        return None
            return cur + [(t, hi)]          # cuts are monotone in n_t (z>=0): hi is the best choice
        for n in range(min(I.m[t], left // I.ic[t]) + 1):
            r = go(k + 1, left - n * I.ic[t], cur + [(t, n)])
            if r is not None:
                return r
        return None

    return go(0, lim, [])


def check_leaf(I, groups, apart, cutsj, L, stats):
    where = {}
    for g, mem in enumerate(groups):
        for i in mem:
            where[i] = g
    conf = [0] * len(groups)
    for i, j in apart:
        a, b = where[i], where[j]
        need(a != b, "pair both together and apart")
        conf[a] |= 1 << b
        conf[b] |= 1 << a
    need(type(cutsj) is list and 1 <= len(cutsj) <= 100000, "leaf without cuts")
    pr = Pricer(I, groups, conf)
    cuts = []
    for cj in cutsj:
        keys(cj, ["pi", "z"])
        pi, z = cj["pi"], cj["z"]
        need(type(pi) is list and len(pi) == I.n and all(is_int(x, 0, MAXINT) for x in pi), "bad dual vector")
        need(type(z) is list and len(z) == len(I.Q) and all(is_int(x, 0, MAXINT) for x in z), "bad z vector")
        for t in range(len(I.Q)):
            if I.m[t] > 0:
                need(pr.exceeds(pi, t, z[t]) is False, "pricing violated for bin type %d" % (t + 1))
        cuts.append((sum(pi), z))
    r = survivors(I, L, cuts)
    need(r is None, "count vector %s below the claimed bound is not cut off" % (r,))
    stats["leaves"] += 1
    stats["cuts"] += len(cuts)
    stats["pricing_nodes"] += pr.nodes


def check_split(I, node, L, stats):
    """Root-only rule for a class c with K_c = 1 and a single usable bin type t.
    Every bin then holds one colour of class c, so the packing splits by colour:
    n = sum_k n_k  and  sum_{i of colour k} pi_i <= z_k n_k.  Since n_k is an
    integer, n >= sum_k ceil(sum pi / z_k)."""
    keys(node, ["class", "parts"])
    c, parts = node["class"], node["parts"]
    need(is_int(c, 0, len(I.K) - 1) and I.K[c] == 1, "split needs a class with capacity 1")
    T = [t for t in range(len(I.Q)) if I.m[t] > 0]
    need(len(T) == 1, "split needs a single usable bin type")
    t = T[0]
    colours = sorted({I.col[i][c] for i in range(I.n)})
    need(type(parts) is list and len(parts) == len(colours), "split does not cover every colour")
    total = 0
    for k, part in zip(colours, parts):
        keys(part, ["colour", "pi", "z"])
        need(type(part["colour"]) is int and part["colour"] == k, "split colour order")
        mine = [i for i in range(I.n) if I.col[i][c] == k]
        pi, z = part["pi"], part["z"]
        need(type(pi) is list and len(pi) == len(mine) and all(is_int(x, 0, MAXINT) for x in pi), "bad dual vector")
        need(is_int(z, 1, MAXINT), "bad z value")
        pr = Pricer(I, [[i] for i in mine], [0] * len(mine))
        need(pr.exceeds(dict(zip(mine, pi)), t, z) is False, "pricing violated for colour %d" % k)
        total += -(-sum(pi) // z)
        stats["cuts"] += 1
        stats["pricing_nodes"] += pr.nodes
    need(total * I.c[t] >= L, "split bound is below the claimed bound")
    stats["leaves"] += 1
    stats["tree_nodes"] += 1


def check_tree(I, tree, L, stats):
    need(type(tree) is dict, "tree must be an object")
    if "class" in tree:
        check_split(I, tree, L, stats)
        return
    stack = [(tree, [[i] for i in range(I.n)], [])]
    while stack:
        node, groups, apart = stack.pop()
        need(type(node) is dict, "tree node must be an object")
        stats["tree_nodes"] += 1
        if "pair" in node:
            keys(node, ["pair", "together", "apart"])
            pq = node["pair"]
            need(type(pq) is list and len(pq) == 2 and all(is_int(x, 0, I.n - 1) for x in pq)
                 and pq[0] != pq[1], "bad branching pair")
            i, j = pq
            gi = [g for g in groups if i in g][0]
            gj = [g for g in groups if j in g][0]
            need(gi is not gj, "branching pair already together")
            merged = [g for g in groups if g is not gi and g is not gj] + [gi + gj]
            stack.append((node["together"], merged, apart))
            stack.append((node["apart"], groups, apart + [(i, j)]))
        else:
            keys(node, ["cuts"])
            # pairs that are apart but were merged later contradict each other: such a
            # node holds no packing at all, yet we refuse it to keep the format simple
            check_leaf(I, groups, apart, node["cuts"], L, stats)


# ---------------------------------------------------------------- upper bound
def check_solution(I, bins):
    need(type(bins) is list and len(bins) > 0, "bad solution")
    seen = [0] * I.n
    used = [0] * len(I.Q)
    cost = Fraction(0)
    for b in bins:
        need(type(b) is list and len(b) == 2, "bad bin")
        t, items = b
        need(is_int(t, 0, len(I.Q) - 1), "bad bin type")
        need(type(items) is list and len(items) > 0 and all(is_int(i, 0, I.n - 1) for i in items), "bad item list")
        used[t] += 1
        cost += I.c[t]
        need(sum((I.v[i] for i in items), Fraction(0)) <= I.Q[t], "volume overflow")
        for c, k in enumerate(I.K):
            need(len({I.col[i][c] for i in items}) <= k, "colour limit violated")
        for i in items:
            seen[i] += 1
    need(all(s == 1 for s in seen), "an item is not packed exactly once")
    need(all(u <= m for u, m in zip(used, I.m)), "too many bins of a type")
    return cost


# ---------------------------------------------------------------- driver
def verify(cert, read_file, manifest):
    """Raises Reject, or returns a summary dict."""
    keys(cert, ["format", "instance", "sha256", "claim", "lower_bound", "upper_bound", "solution", "tree"])
    need(cert["format"] == FORMAT, "unknown format")
    name = cert["instance"]
    need(type(name) is str and NAME.fullmatch(name) is not None and ".." not in name, "bad instance name")
    files = ["bin_types.csv", "classes.csv", "items.csv"]
    keys(cert["sha256"], files)
    blobs = {}
    for f in files:
        path = "instances/" + name + "/" + f
        need(path in manifest, "instance file not in the pinned manifest")
        need(cert["sha256"][f] == manifest[path], "hash in certificate differs from manifest")
        blobs[f] = read_file(path)
        need(sha(blobs[f]) == manifest[path], "instance file hash mismatch: " + path)
    I = Inst(blobs)
    L = frac(cert["lower_bound"], "lower_bound")
    need(L > 0, "lower bound must be positive")
    stats = dict(leaves=0, cuts=0, pricing_nodes=0, tree_nodes=0)
    claim = cert["claim"]
    need(claim in ("optimal", "bounds", "lower_bound"), "unknown claim")
    U = None
    if claim == "lower_bound":
        need(cert["solution"] is None and cert["upper_bound"] is None, "lower_bound claim carries a solution")
    else:
        U = frac(cert["upper_bound"], "upper_bound")
        cost = check_solution(I, cert["solution"])
        need(cost == U, "solution cost differs from upper_bound")
        need(L <= U, "lower bound above upper bound")
        need((L == U) is (claim == "optimal"), "claim does not match the bounds")
    check_tree(I, cert["tree"], L, stats)
    return dict(instance=name, claim=claim, lower_bound=str(L), upper_bound=None if U is None else str(U), **stats)


def read_cert(path):
    with open(path, "rb") as f:
        raw = f.read()
    if path.endswith(".gz"):
        try:
            raw = gzip.decompress(raw)
        except (OSError, EOFError, ValueError, zlib.error) as e:
            raise Reject("bad gzip: " + str(e)[:60])
    return load_json(raw)


def load_manifest(path):
    with open(path, "rb") as f:
        m = load_json(f.read())
    keys(m, ["repository", "commit", "files"])
    need(m["commit"] == "144c40baf52cd2cd7b1b699f7cc796b28729c92c", "manifest pins another commit")
    return m["files"]


def run_one(a):
    path, up, man = a
    t0 = time.monotonic_ns()
    try:
        manifest = load_manifest(man)

        def rd(p):
            with open(os.path.join(up, p), "rb") as f:
                return f.read()
        r = verify(read_cert(path), rd, manifest)
        r["ok"] = True
    except Reject as e:
        r = dict(ok=False, reason=str(e))
    except (OSError, UnicodeError, RecursionError, KeyError, TypeError, ValueError, IndexError) as e:
        r = dict(ok=False, reason=type(e).__name__ + ": " + str(e)[:100])
    r["file"] = os.path.basename(path)
    r["ms"] = (time.monotonic_ns() - t0) // 10 ** 6
    return r


def show(r, quiet):
    if not r["ok"]:
        print("FAIL %s: %s" % (r["file"], r["reason"]), flush=True)
    elif not quiet:
        print("PASS %s %s LB=%s UB=%s nodes=%d leaves=%d cuts=%d pricing_nodes=%d %dms" % (
            r["claim"], r["instance"], r["lower_bound"], r["upper_bound"], r["tree_nodes"], r["leaves"],
            r["cuts"], r["pricing_nodes"], r["ms"]), flush=True)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--expect", type=int, default=None, help="require exactly N verified certificates")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--json", help="also write the per-certificate results here")
    ap.add_argument("certs", nargs="+")
    a = ap.parse_args()
    paths = []
    for c in a.certs:
        if os.path.isdir(c):
            skipped = []
            for f in sorted(os.listdir(c)):
                if f.endswith((".json", ".json.gz")):
                    paths.append(os.path.join(c, f))
                else:
                    skipped.append(f)
            if skipped:
                print("SKIPPED %d non-certificate entries in %s: %s" % (len(skipped), c, ", ".join(skipped)), flush=True)
        else:
            paths.append(c)
    if not paths:
        print("FAIL: no certificates")
        return 1
    work = [(p, a.upstream, a.manifest) for p in paths]
    work.reverse()              # the large set3 proofs come last by name; start them first
    if a.jobs > 1:
        from multiprocessing import Pool
        with Pool(min(a.jobs, 8)) as pool:
            res = [show(r, a.quiet) for r in pool.imap_unordered(run_one, work, chunksize=1)]
    else:
        res = [show(run_one(w), a.quiet) for w in work]
    res.sort(key=lambda r: r["file"])
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=0, sort_keys=True)
    tally = {}
    seen = {}
    dup_err = False
    for r in res:
        k = r["claim"] if r["ok"] else "REJECTED"
        tally[k] = tally.get(k, 0) + 1
        if r["ok"]:
            inst = r["instance"]
            if inst in seen:
                print("FAIL duplicate instance %s: %s and %s" % (inst, seen[inst], r["file"]), flush=True)
                dup_err = True
            else:
                seen[inst] = r["file"]
    bad = tally.get("REJECTED", 0)
    expect_err = False
    if a.expect is not None and len(res) != a.expect:
        print("FAIL expected %d certificates, got %d" % (a.expect, len(res)), flush=True)
        expect_err = True
    ok_all = (bad == 0) and (not dup_err) and (not expect_err)
    print("TOTAL %d certificates: %s" % (len(res), ", ".join("%s=%d" % kv for kv in sorted(tally.items()))))
    print("RESULT: " + ("PASS" if ok_all else "FAIL"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
