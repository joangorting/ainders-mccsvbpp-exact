#!/bin/sh
# SPDX-License-Identifier: MIT
# Hash every deliverable (no upstream data, no logs, no virtualenv, no run caches).
cd "$(dirname "$0")/.." || exit 1
find src verify certs data fetch_upstream.py LICENSE README.md CITATION.cff paper -type f \
  ! -name '*.dylib' ! -name '*.log' ! -name '*.pyc' ! -name '.DS_Store' | LC_ALL=C sort | xargs shasum -a 256 > MANIFEST.sha256
wc -l MANIFEST.sha256
