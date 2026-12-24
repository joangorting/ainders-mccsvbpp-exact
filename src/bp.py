# SPDX-License-Identifier: MIT
"""Column generation / branch-and-price for MCCSVBPP (search side, floats allowed;
everything that ends up in a certificate is re-proved by verify/verify_mccsvbpp.py).

A node is a set of Ryan-Foster decisions (together / apart).  For a dual vector
pi >= 0 let z_t = max pattern value for bin type t.  Every solution of the node
with n_t bins of type t obeys  sum(pi) <= sum_t z_t n_t.  Such a "cut" depends on
the bin counts only, so a node is fathomed when every count vector that is
cheaper than the incumbent violates a cut.
"""
import ctypes, os, time, random
import numpy as np
import highspy
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(os.path.join(HERE, "libprice.dylib"))
SC = 10 ** 6
P = ctypes.c_void_p
lib.price.argtypes = [ctypes.c_int, ctypes.c_int, P, P, P, P, P, P, ctypes.c_int,
                      ctypes.c_int64, ctypes.c_int64, ctypes.c_long, ctypes.c_int, P, P, P, P, P]


class Pricer:
    """Items may be groups of merged original items."""

    def __init__(self, I, groups=None, apart=()):
        self.I = I
        self.groups = groups if groups is not None else [[i] for i in range(I.n)]
        n = self.n = len(self.groups)
        self.v = np.array([sum(I.v[i] for i in g) for g in self.groups], dtype=np.int64)
        nc = self.nc = len(I.K)
        self.K = np.array(I.K, dtype=np.int32)
        self.ncol = np.array(I.ncol, dtype=np.int32)
        cm = np.zeros((nc * n, 2), dtype=np.uint64)
        self.masks = []
        for c in range(nc):
            row = []
            for j, g in enumerate(self.groups):
                m = 0
                for i in g:
                    m |= 1 << I.cid[c][i]
                row.append(m)
                cm[c * n + j, 0] = m & (2 ** 64 - 1)
                cm[c * n + j, 1] = m >> 64
            self.masks.append(row)
        # 16-byte alignment for unsigned __int128
        buf = np.zeros(2 * nc * n + 2, dtype=np.uint64)
        off = 0 if buf.ctypes.data % 16 == 0 else 1
        self._buf = buf
        self.cm = buf[off:off + 2 * nc * n]
        self.cm[:] = cm.reshape(-1)
        W = (n + 63) // 64
        self.conf = np.zeros((n, W), dtype=np.uint64)
        for a, b in apart:
            self.conf[a, b >> 6] |= np.uint64(1 << (b & 63))
            self.conf[b, a >> 6] |= np.uint64(1 << (a & 63))
        self.has = 1 if len(apart) else 0
        self.MM = 64
        self.oval = np.zeros(self.MM, dtype=np.int64)
        self.olen = np.zeros(self.MM, dtype=np.int32)
        self.oit = np.zeros((self.MM, n), dtype=np.int32)
        self.nodes = 0

    def price(self, pi_int, Q, target, M=16, maxnodes=10 ** 9):
        cnt = ctypes.c_int(0)
        nd = ctypes.c_long(0)
        pi_int = np.ascontiguousarray(pi_int, dtype=np.int64)
        ab = lib.price(self.n, self.nc, self.K.ctypes.data, self.ncol.ctypes.data,
                       self.v.ctypes.data, pi_int.ctypes.data, self.cm.ctypes.data,
                       self.conf.ctypes.data, self.has, int(Q), int(target), maxnodes, M,
                       ctypes.addressof(cnt), self.oval.ctypes.data, self.olen.ctypes.data,
                       self.oit.ctypes.data, ctypes.addressof(nd))
        self.nodes += nd.value
        # rows of oit are written with stride n
        o = self.oit.reshape(-1)
        out = [(int(self.oval[k]), tuple(sorted(int(x) for x in o[k * self.n:k * self.n + self.olen[k]])))
               for k in range(cnt.value)]
        out.sort(reverse=True)
        return ab, out


class Master:
    """Restricted master: cover rows (>=1), type count rows (<=cap)."""

    def __init__(self, pr, caps, costs, big=None):
        self.pr = pr
        self.types = pr.I.types
        self.costs = costs
        h = self.h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        inf = highspy.kHighsInf
        n = pr.n
        for i in range(n):
            h.addRow(1.0, inf, 0, np.array([], dtype=np.int32), np.array([]))
        for t in self.types:
            h.addRow(-inf, float(caps[t]), 0, np.array([], dtype=np.int32), np.array([]))
        self.cols = []
        self.set = set()
        self.big = big if big is not None else 10.0 * max(costs)
        for i in range(n):
            h.addCol(self.big if np.isscalar(self.big) else self.big[i], 0.0, inf, 1,
                     np.array([i], dtype=np.int32), np.array([1.0]))

    def add(self, t, pat):
        if (t, pat) in self.set:
            return False
        self.set.add((t, pat))
        self.cols.append((t, pat))
        idx = np.array(list(pat) + [self.pr.n + self.types.index(t)], dtype=np.int32)
        self.h.addCol(float(self.costs[t]), 0.0, highspy.kHighsInf, len(idx), idx, np.ones(len(idx)))
        return True

    def solve(self):
        self.h.run()
        s = self.h.getSolution()
        d = np.array(s.row_dual)
        x = np.array(s.col_value)
        return self.h.getInfo().objective_function_value, d[:self.pr.n], d[self.pr.n:], x


def make_cut(pr, pi, deadline=None):
    """Exact integer dual vector and claimed z_t (search side)."""
    pii = np.maximum(0, np.floor(np.asarray(pi) * SC + 1e-9)).astype(np.int64)
    z = {}
    for t in pr.I.types:
        ab, o = pr.price(pii, pr.I.Q[t], 0, M=1)
        z[t] = o[0][0] if o else 0
    return pii, z


def colgen(pr, caps, costs, init=(), stop=None, tlimit=1e9, eps=1e-6, big=None, M=16, heur=0):
    """Returns dict(status, lp, pi, mu, x, cols, master). stop(pi, z)->True to stop early."""
    t0 = time.time()
    m = Master(pr, caps, costs, big)
    for t, p in init:
        m.add(t, p)
    it = 0
    types = pr.I.types
    status = "optimal"
    while True:
        it += 1
        obj, pi, mu, x = m.solve()
        pii = np.maximum(0, np.floor(pi * SC + 1e-9)).astype(np.int64)
        new = 0
        z = {}
        exact = True
        for k, t in enumerate(types):
            thr = int((costs[t] - mu[k]) * SC * (1 + eps)) + 1
            ab, o = pr.price(pii, pr.I.Q[t], thr, M=M, maxnodes=20000)
            if ab and not o:
                ab, o = pr.price(pii, pr.I.Q[t], thr, M=M, maxnodes=heur or 600000)
            exact = exact and not ab
            if heur and ab and not o:
                continue             # heuristic mode: give up on this type
            if ab and not o:
                left = tlimit - (time.time() - t0)
                if left <= 0:
                    return dict(status="time", lp=obj, pi=pi, mu=mu, x=x, master=m, it=it, z=z, pii=pii,
                                time=time.time() - t0)
                ab, o = pr.price(pii, pr.I.Q[t], thr, M=M, maxnodes=max(10 ** 6, int(1.5e7 * left)))
                if ab and not o:
                    return dict(status="time", lp=obj, pi=pi, mu=mu, x=x, master=m, it=it, z=z, pii=pii,
                                time=time.time() - t0)
                exact = True
            z[t] = o[0][0] if o else thr
            for val, p in o:
                new += m.add(t, p)
        if stop is not None and exact and stop(pii, z):
            status = "stopped"
            break
        if new == 0:
            break
        if time.time() - t0 > tlimit:
            status = "time"
            break
    return dict(status=status, lp=obj, pi=pi, mu=mu, x=x, master=m, it=it, z=z, pii=pii, time=time.time() - t0, exact=exact)


def cg_single(pr, costs, N=None, init=(), tlimit=1e9, H=30000):
    """Column generation for one bin type with heuristic pricing only, then one exact
    check at the weakest threshold that still refutes N bins.

    status 'refuted' : sum(pi) > z*N with z proved by complete pricing -> cut (pii, z)
           'feasible': LP optimum over the generated columns is <= N bins
           'time'
    N=None: use N = ceil(LP)-1, i.e. prove the rounded-up LP bound."""
    t0 = time.time()
    t = pr.I.types[0]
    Q, c = pr.I.Q[t], costs[t]
    m = Master(pr, pr.I.cnt, costs)
    for a, p in init:
        m.add(a, p)
    it = 0
    ret = lambda s, z=None: dict(status=s, lp=obj, x=x, pii=pii, z={t: z}, master=m, it=it, time=time.time() - t0)
    while True:
        it += 1
        obj, pi, mu, x = m.solve()
        pii = np.maximum(0, np.floor(pi * SC + 1e-9)).astype(np.int64)
        thr = int((c - mu[0]) * SC * (1 + 1e-6)) + 1
        if time.time() - t0 > tlimit:
            return ret("time")
        ab, o = pr.price(pii, Q, thr, M=16, maxnodes=H)
        if ab and not o:
            ab, o = pr.price(pii, Q, thr, M=16, maxnodes=20 * H)
        if sum(m.add(t, p) for _, p in o):
            continue
        s = int(pii.sum())
        n = N if N is not None else int(np.ceil(obj / c - 1e-6)) - 1
        z = (s - 1) // n if n > 0 else 10 ** 15
        if z < thr:
            return ret("feasible")
        left = tlimit - (time.time() - t0)
        ab, o = pr.price(pii, Q, z, M=16, maxnodes=max(10 ** 6, int(1.5e7 * left)))
        if o:
            if not sum(m.add(t, p) for _, p in o):
                return ret("time")
            continue
        return ret("time") if ab else ret("refuted", z)
