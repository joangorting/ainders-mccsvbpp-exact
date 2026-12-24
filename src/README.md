<!-- SPDX-License-Identifier: MIT -->
# MCCSVBPP Branch-and-Price Solver (Search Side)

Nothing in this folder has to be trusted: every claim is re-proved by
`verify/verify_mccsvbpp.py`, which imports none of it.

| file | role |
|---|---|
| `price.c` | pricing kernel (integers): item enumeration first, then colour branching with a Lagrangian bound |
| `instance.py` | exact CSV parsing with `Fraction` |
| `bp.py` | restricted master (HiGHS), column generation |
| `solve.py`, `batch.py` | root bound over count vectors, capped dives, restricted MILP |
| `tree.py` | Ryan-Foster tree; prefers fractional pairs that share a colour |
| `deep.py` | one bin type (set2): cost dives, MILP, tree |
| `multi.py` | several bin types (set1, set3): works upwards through the bin-count vectors |
| `split.py` | classes with capacity 1: solves colour by colour |
| `export.py`, `collect.sh`, `make_manifest.py` | write certificates and the hash manifest |
| `check_upstream_semantics.py` | replays all 2,780 published ALNS solutions exactly |
| `report.py`, `freeze.sh` | comparison table, SHA-256 list |

Build the kernel with `sh src/build.sh` (needs a C compiler). The search is time-limited,
so a rerun can close more or fewer instances; the certificates do not depend on it.
