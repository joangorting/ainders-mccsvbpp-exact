# Solver-Free Exact Rational Certificates for Multi-Class Constrained Variable Size Bin Packing (`MCCSVBPP`)

**Author:** Anders Houlberg, Ainders Math Lab, Copenhagen, Denmark ([ORCID 0009-0001-5943-3957](https://orcid.org/0009-0001-5943-3957))  
**Release:** `v1.0.0` (24 December 2026)  
**License:** `MIT` (strictly isolated from upstream `AGPL-3.0` benchmark data)  
**Target Benchmark:** DTU Maritime Lab `maritimelab/MCCSVBPP` (pinned commit `144c40baf52cd2cd7b1b699f7cc796b28729c92c`)

## Overview

This repository provides a standalone, solver-free exact rational ($\mathbb{Q}$) certificate verifier (`verify/verify_mccsvbpp.py`), a 249-case adversarial tamper and differential test suite (`verify/test_tamper_suite.py`), a branch-and-price search implementation (`src/`), and **783 exact-$\mathbb{Q}$ certificates** (`certs/*.json.gz`) for the Multi-Class Constrained Variable Size Bin Packing Problem (`MCCSVBPP`) assembled by Coutton, Pacino, Holst, Guericke, and Kidd (*Transportation Research Part E*, 197:104063, 2025, `doi:10.1016/j.tre.2025.104063`), building on Anand and Guericke (*ICCL 2020*, `doi:10.1007/978-3-030-59747-4_22`, source of `set1`) and Borges et al. (2020) / da Silva and Schouery (2025/2026, `set2_1class`).

Every certificate is verified using **Python 3 standard library only** (`python3 -I -O -B`), with zero floating-point arithmetic, zero external LP/MILP solvers, zero `assert` soundness gates, and SHA-256 verification of every upstream instance file.

## Strict AGPL-3.0 License Isolation

The upstream benchmark repository (`maritimelab/MCCSVBPP`) is licensed under `AGPL-3.0`. **Zero** upstream CSV instance files, **zero** upstream packings, and **zero** lines of upstream `AGPL-3.0` code are included in this MIT-licensed repository or its release archives (`data/results.csv` records numeric comparison columns—`colgen_published`, `colgen_status`, and `alns_1h`—derived from upstream summary tables for benchmarking only). Instead, `fetch_upstream.py` downloads the required upstream files directly from pinned commit `144c40baf52cd2cd7b1b699f7cc796b28729c92c` and checks all **2,355** SHA-256 hashes against `verify/upstream_manifest.json`.

## Headline Results (Strict Prior-Art & Sibling-Dominance Accounting)

All "unsettled" counts below are defined strictly **relative to the per-instance published values in the pinned `maritimelab/MCCSVBPP` and `INFORMSJoC/2023.0399` archives**:

- **783 exact-$\mathbb{Q}$ certificates verified (`719` optimal, `62` bounds, `2` lower-bound-only):** `2,381` proof-tree nodes (`149` capacity-1 colour-split roots, `605` single-leaf cut/enumeration roots, `29` Ryan-Foster pair-branching trees up to `223` nodes), `1,582` leaves, `5,883` exact integer dual cuts, and `27,959,405` exact pricing nodes.
- **303 genuinely unsettled multi-class or multi-type proven optima:**
  - `59` in `set1` (multi-type containerization originating from Anand & Guericke 2020, who reported 30-minute Gurobi aggregate averages over 65 instances without per-instance values; 20 of our 59 `set1` optima have one attribute class),
  - `100` in `set2_2classes`,
  - `144` in `set2_3classes`.
  - Of these `303` unsettled optima, **208** strictly improve upon the instance's own published 1-hour ALNS upper bound (`29` in `set1`; `126` one-bin and `53` two-bin improvements in multi-class `set2`), and **207** strictly improve over the best published packing including tighter sibling instances (`set1/ID2_I100_C120_ALPHA1.41_BETA6.6_U0.1_UB5_R2` has optimum `2416` already matched by its `UB4_R2` sibling ALNS packing vs. own `2426`, though no published lower bound reached `2416`).
- **9 `set3` improved exact-$\mathbb{Q}$ bounds** (`7` accompanied by improved feasible packings strictly below 1-hour ALNS, `2` lower-bound-only; `0` newly closed optima; `19` of `540` instances attempted).
- **Strict Prior-Art Exclusion (`set2_1class` Calibration Oracle):** The 1,080 single-class `set2_1class` instances are identical to the CCBPP benchmark of Borges, Miyazawa, Schouery, and Xavier (*Computers & Industrial Engineering*, 144:106455, 2020, `doi:10.1016/j.cie.2020.106455`), solved `1,080/1,080` to optimality by da Silva and Schouery (*INFORMS Journal on Computing*, 38(5):1558–1580, 2026 / online 2025, `doi:10.1287/ijoc.2023.0399`, `arXiv:2308.03595`). Our `318` `set2_1class` optimality certificates (`319` total `set2_1class` certificates including `1` bounds case; `0` disagreements with published optima) are held strictly as an independent calibration oracle and solver-free exact-$\mathbb{Q}$ certificates, with **zero novelty claims**.
- **Strict Sibling-Dominance Exclusion (`98` multi-class `set2` optima):** Because every `set2_2classes` and `set2_3classes` instance restricts its `set2_1class` sibling by adding attribute classes, the published `set2_1class` optimum (da Silva & Schouery, `INFORMSJoC/2023.0399` commit `46e9d0b9a74fae51ed9b30d958521898762750a2`) is a valid lower bound, any `set2_3classes` ALNS packing is feasible for `set2_2classes`, and any published optimal `set2_1class` `.txt.sol` packing satisfying the added class limits is directly feasible. This excludes `98` sibling-settled multi-class `set2` optima (`65` `set2_2classes`, `33` `set2_3classes`: `16` where 1-class optimum equals own ALNS, `1` where rounded `colgen` equals 3-class sibling ALNS, and `81` `W2` instances where every added class limit is `3` and every bin in the published `.txt.sol` packing holds at most `3` items). In `205` of `342` total multi-class `set2` optima (`107` of `244` unsettled ones: `56` `set2_2classes`, `51` `set2_3classes`), the certified lower bound equals the `set2_1class` sibling optimum, so the novel contribution on those `107` instances is the improved multi-class packing rather than a higher lower bound.
- **Ceiling-Rounded `colgen` Exclusions (`set2` only):** On `1,294/2,160` (`59.9%`) `set2` instances, ceiling-rounding the published LP bound to a multiple of `100` already matches the 1-hour ALNS value; those `1,294` instances are neither certified nor counted. In Table 1 below, `LB > Rnd. Colgen` uses the ceiling-rounded published bound for `set2` and the unrounded published `colgen` bound for `set1` and `set3` (for `set1`, `78/80` certified bounds also strictly exceed simple ceiling-rounding to an even integer cost, while `2/80` equal it).

| Subset | Certificates | Proven Optimal | Opt < 1h ALNS | Opt = 1h ALNS | Gap, UB < ALNS | Gap, No Better UB | LB > Rnd. Colgen | Branching Trees |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `set1` | 80 | 59 | 29 | 30 | 21 | 0 | 80 | 5 |
| `set2_1class` (calibration) | 319 | 318 | 233 | 85 | 1 | 0 | 86 | 12 |
| `set2_2classes` | 175 | 165 | 126 | 39 | 10 | 0 | 39 | 1 |
| `set2_3classes` | 200 | 177 | 135 | 42 | 23 | 0 | 46 | 9 |
| `set3_t1_noncorr` | 1 | 0 | 0 | 0 | 0 | 1 | 1 | 0 |
| `set3_t2_corr` | 2 | 0 | 0 | 0 | 1 | 1 | 2 | 0 |
| `set3_t3_corr` | 4 | 0 | 0 | 0 | 4 | 0 | 4 | 1 |
| `set3_t3_noncorr` | 2 | 0 | 0 | 0 | 2 | 0 | 2 | 1 |
| **Total (incl. calibration)** | **783** | **719** | **523** | **196** | **62** | **2** | **260** | **29** |

## Four-Step Verification Replay

Requires only **Python 3.10+** (standard library only; no third-party packages or solvers; Step 2 downloads upstream benchmark CSVs over HTTPS, while Steps 1, 3, and 4 run completely offline):

```sh
# 1. Verify repository integrity against MANIFEST.sha256
shasum -a 256 -c MANIFEST.sha256

# 2. Fetch upstream AGPL-3.0 benchmark CSVs directly from pinned commit and verify 2,355 SHA-256 hashes
python3 -I -B fetch_upstream.py _upstream_agpl_readonly

# 3. Verify all 783 exact-Q certificates (solver-free, no floats, no assert gates)
python3 -I -O -B verify/verify_mccsvbpp.py \
  --upstream _upstream_agpl_readonly \
  --manifest verify/upstream_manifest.json \
  --expect 783 --jobs 8 certs

# 4. Run 249-case adversarial tamper and differential test suite (236 negative mutants + 13 positive controls)
python3 -I -O -B verify/test_tamper_suite.py \
  --upstream _upstream_agpl_readonly \
  --manifest verify/upstream_manifest.json \
  --certs certs
```

Expected exit status is `0` on all four commands:
- `shasum -a 256 -c MANIFEST.sha256`: all manifest entries `: OK` (0 failures)
- `fetch_upstream.py`: `2355 files, 2355 ok, 0 bad (commit 144c40baf52cd2cd7b1b699f7cc796b28729c92c)`
- `verify_mccsvbpp.py`: `TOTAL 783 certificates: bounds=62, lower_bound=2, optimal=719` / `RESULT: PASS`
- `test_tamper_suite.py`: `NEGATIVE mutants: 236, POSITIVE controls: 13, passed 249, failed 0` / `RESULT: PASS`

## Repository Layout

- `verify/verify_mccsvbpp.py` — Standalone solver-free exact rational verifier (stdlib only, zero floats, zero `assert` gates).
- `verify/test_tamper_suite.py` — 249-case adversarial tamper suite (synthetic + real certificate attacks + brute-force differential tests).
- `verify/upstream_manifest.json` — Pinned commit (`144c40ba...`) and 2,355 SHA-256 hashes for `maritimelab/MCCSVBPP`.
- `fetch_upstream.py` — Clean upstream fetcher with strict path-traversal protection and SHA-256 verification.
- `certs/` — 783 deterministically gzipped JSON exact-$\mathbb{Q}$ certificates (`format: "mccsvbpp-exact-cert-v1"`).
- `data/results.csv` — Complete 783-row comparison table (includes numeric comparison columns `colgen_published`, `colgen_status`, and `alns_1h` derived from upstream summary tables).
- `data/semantics_check.json` — Exact replay summary confirming `2,780/2,780` published ALNS solutions match feasibility and cost.
- `src/` — Untrusted branch-and-price search implementation (C exact pricing kernel + Python/HiGHS restricted master; see `src/README.md`).
- `paper/` — Deterministic Tectonic LaTeX source (`mccsvbpp_exact_q_certs.tex`) and companion manuscript (`mccsvbpp_exact_q_certs.pdf`).
- `MANIFEST.sha256` — SHA-256 digest manifest of all repository deliverables.

## Citation

See `CITATION.cff`. Please also cite the upstream benchmark papers: Coutton et al. (2025), Anand & Guericke (2020), Borges et al. (2020), and da Silva & Schouery (2026, online 2025).

## AI-Assisted Research & Verification Disclosure

This work was conducted by **Anders Houlberg** (Research Lead, Ainders Math Lab, Copenhagen, Denmark) using Ainders Math Lab's AI-assisted mathematical research and formal-verification workflow, covering literature analysis, search-heuristic engineering, formalization, code synthesis, and independent multi-model adversarial review. Every mathematical claim and certificate in this repository is independently machine-checked by formal proof kernels and/or deterministic external verifiers, and the human author takes full responsibility for the release.
