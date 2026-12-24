# SPDX-License-Identifier: MIT
"""Write verify/upstream_manifest.json: SHA-256 of the upstream files we refer to.
Only hashes and paths are stored, never upstream content.
usage: make_manifest.py UPSTREAM OUT NAMES_FILE"""
import hashlib, json, subprocess, sys

COMMIT = "144c40baf52cd2cd7b1b699f7cc796b28729c92c"
up, out, names = sys.argv[1:4]
head = subprocess.run(["git", "-C", up, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
if head != COMMIT:
    sys.exit("upstream checkout is at " + head)
if subprocess.run(["git", "-C", up, "status", "--porcelain"], capture_output=True, text=True).stdout.strip():
    sys.exit("upstream checkout is modified")
paths = [f"results/lower_bounds/colgen_set{s}.csv" for s in "123"] + \
        [f"results/heuristics/alns/alns_best_set{s}.csv" for s in "123"]
for n in sorted(set(open(names).read().split())):
    paths += [f"instances/{n}/{f}" for f in ("bin_types.csv", "classes.csv", "items.csv")]
files = {p: hashlib.sha256(open(f"{up}/{p}", "rb").read()).hexdigest() for p in paths}
with open(out, "w") as f:
    json.dump({"repository": "https://github.com/maritimelab/MCCSVBPP", "commit": COMMIT, "files": files}, f, indent=0, sort_keys=True)
    f.write("\n")
print(len(files), "files pinned")
