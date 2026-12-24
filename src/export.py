# SPDX-License-Identifier: MIT
"""Turn batch JSONL results into certificates.
usage: export.py UPSTREAM OUTDIR RESULT.jsonl...   (best result per instance wins)"""
import gzip, json, os, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verify"))
import hashlib
import verify_mccsvbpp as V


def folder(name):
    s = name.split("/")[0]
    return name if s == "set1" else s.split("_")[0] + "/" + name


def fs(x):
    x = Fraction(x)
    return str(x)


def leaf(cuts, nt):
    return {"cuts": [{"pi": c, "z": [int(z.get(str(t), 0)) for t in range(nt)]} for c, z in cuts]}


def relax(I, node, L):
    """Raise the claimed z as far as the bound L still follows (cheaper pricing proofs)."""
    if "class" in node:
        return
    if "pair" in node:
        relax(I, node["together"], L)
        relax(I, node["apart"], L)
        return
    T = [t for t in range(len(I.Q)) if I.m[t] > 0]
    if len(T) > 1:
        # the volume cut is free to verify; then drop every cut that is not needed
        node["cuts"] = [{"pi": list(I.iv), "z": list(I.iQ)}] + node["cuts"]
        ok = lambda cs: V.survivors(I, L, [(sum(c["pi"]), c["z"]) for c in cs]) is None
        if ok(node["cuts"][:1]):
            node["cuts"] = node["cuts"][:1]
        k = len(node["cuts"]) - 1
        while k >= 0 and len(node["cuts"]) > 1:
            rest = node["cuts"][:k] + node["cuts"][k + 1:]
            if ok(rest):
                node["cuts"] = rest
            k -= 1
    cuts = node["cuts"]
    good = lambda zs: V.survivors(I, L, [(sum(c["pi"]), z) for c, z in zip(cuts, zs)]) is None
    lo, hi, D = 0, 1 << 20, 1 << 22          # z*(1 + k/D), k in [0, 1/4)
    f = lambda k: [[x + x * k // D for x in c["z"]] for c in cuts]
    if not good(f(0)):
        raise SystemExit("cuts do not prove the bound")
    if len(T) > 1:
        hi = 1 << 17                         # at most ~3 percent, enumeration is slower here
    while hi - lo > max(1, D >> (22 if len(T) == 1 else 15)):
        k = (lo + hi) // 2
        if good(f(k)):
            lo = k
        else:
            hi = k
    for c, z in zip(cuts, f(lo)):
        c["z"] = z


def tree(node, nt):
    if "class" in node:
        return node
    if "pair" in node:
        return {"pair": node["pair"], "together": tree(node["together"], nt), "apart": tree(node["apart"], nt)}
    return leaf(node["cuts"], nt)


def main():
    up, outd = sys.argv[1:3]
    lbs, ubs, meta = {}, {}, {}
    for p in sys.argv[3:]:
        for l in open(p):
            r = json.loads(l)
            if r.get("lb") is None or r.get("status") == "error":
                continue
            n = r["name"]
            meta[n] = r
            if n not in lbs or Fraction(r["lb"]) > Fraction(lbs[n]["lb"]):
                lbs[n] = r
            if r.get("ub") and (n not in ubs or Fraction(r["ub"]) < Fraction(ubs[n]["ub"])):
                ubs[n] = r
    # the bound proof and the packing may come from different runs
    best, dull = {}, 0
    for n, p in lbs.items():
        q = ubs.get(n)
        r = dict(p, ub=q["ub"] if q else None, bins=q["bins"] if q else None)
        L, A = Fraction(r["lb"]), Fraction(r["alns"])
        U = Fraction(r["ub"]) if q else None
        if U is not None and U > A:
            r["ub"] = r["bins"] = U = None       # worse than published: keep the bound only
        cg = Fraction(r["colgen"])
        if n.startswith("set2"):
            cg = -(-(cg - Fraction(6, 1000)) // 100) * 100
        informative = L == U or L == A or (U is not None and U < A) or L > cg + 1
        if informative:
            best[n] = (None, r)
        else:
            dull += 1
    print(dull, "instances without new information skipped")
    os.makedirs(outd, exist_ok=True)
    for name, (_, r) in sorted(best.items()):
        f = folder(name)
        d = os.path.join(up, "instances", f)
        h = {x: hashlib.sha256(open(os.path.join(d, x), "rb").read()).hexdigest()
             for x in ("bin_types.csv", "classes.csv", "items.csv")}
        nt = sum(1 for l in open(os.path.join(d, "bin_types.csv")) if l.strip()) - 1
        sol = r["ub"] is not None
        claim = "lower_bound" if not sol else ("optimal" if Fraction(r["lb"]) == Fraction(r["ub"]) else "bounds")
        c = dict(format="mccsvbpp-exact-cert-v1", instance=f, sha256=h, claim=claim, lower_bound=fs(r["lb"]),
                 upper_bound=fs(r["ub"]) if sol else None, solution=r["bins"] if sol else None,
                 tree=tree(r["tree"], nt) if r.get("tree") else leaf(r["cuts"], nt))
        I = V.Inst({x: open(os.path.join(d, x), "rb").read() for x in h})
        relax(I, c["tree"], Fraction(r["lb"]))
        raw = json.dumps(c, separators=(",", ":"), sort_keys=True).encode("ascii")
        with open(os.path.join(outd, name.replace("/", "__") + ".json.gz"), "wb") as g:
            with gzip.GzipFile(filename="", mode="wb", fileobj=g, mtime=0) as z:
                z.write(raw)
    print(len(best), "certificates written")


if __name__ == "__main__":
    main()
