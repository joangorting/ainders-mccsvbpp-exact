#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Fetch (or check) the upstream MCCSVBPP files our certificates refer to.

The benchmark is AGPL-3.0 and is NOT part of this package.  This script downloads
the needed CSV files from the pinned commit and checks every SHA-256.

  python3 -I fetch_upstream.py DEST            download what is missing, check all
  python3 -I fetch_upstream.py DEST --check    only check files already in DEST
"""
import argparse
import hashlib
import json
import os
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

COMMIT = "144c40baf52cd2cd7b1b699f7cc796b28729c92c"
BASE = "https://raw.githubusercontent.com/maritimelab/MCCSVBPP/" + COMMIT + "/"
MANIFEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify", "upstream_manifest.json")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dest")
    ap.add_argument("--check", action="store_true", help="never download")
    ap.add_argument("--manifest", default=MANIFEST)
    ap.add_argument("--only", default="", help="only paths containing this text")
    a = ap.parse_args()
    with open(a.manifest) as f:
        m = json.load(f)
    if m["commit"] != COMMIT:
        print("manifest pins another commit")
        return 1
    files = {p: h for p, h in m["files"].items() if a.only in p}

    def one(item):
        p, h = item
        if p.startswith("/") or ".." in p.split("/"):
            return p, "unsafe path"
        dst = os.path.join(a.dest, *p.split("/"))
        if os.path.exists(dst):
            with open(dst, "rb") as f:
                return p, "ok" if hashlib.sha256(f.read()).hexdigest() == h else "HASH MISMATCH"
        if a.check:
            return p, "missing"
        try:
            with urllib.request.urlopen(BASE + urllib.parse.quote(p), timeout=60) as r:
                data = r.read()
        except OSError as e:
            return p, "download failed: %s" % e
        if hashlib.sha256(data).hexdigest() != h:
            return p, "HASH MISMATCH (not written)"
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst + ".part", "wb") as f:
            f.write(data)
        os.replace(dst + ".part", dst)
        return p, "ok"

    with ThreadPoolExecutor(12) as ex:
        res = list(ex.map(one, sorted(files.items())))
    bad = [r for r in res if r[1] != "ok"]
    for p, s in bad[:20]:
        print(p, s)
    print("%d files, %d ok, %d bad (commit %s)" % (len(res), len(res) - len(bad), len(bad), COMMIT))
    return 0 if res and not bad else 1


if __name__ == "__main__":
    sys.exit(main())
