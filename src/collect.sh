#!/bin/sh
# SPDX-License-Identifier: MIT
# usage: collect.sh UPSTREAM PYTHON  -- rebuild certs/, the manifest and data/ from runs/*.jsonl
cd "$(dirname "$0")/.." || exit 1
rm -rf certs.new && "$2" -B src/export.py "$1" certs.new $(ls runs/*.jsonl) || exit 1
rm -rf certs && mv certs.new certs
"$2" -B - > runs/names_certs <<'P'
import gzip, json, os
for f in sorted(os.listdir("certs")):
    print(json.loads(gzip.open("certs/" + f).read())["instance"])
P
"$2" -B src/make_manifest.py "$1" verify/upstream_manifest.json runs/names_certs
