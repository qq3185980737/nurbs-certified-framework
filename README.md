# NURBS Unified Numerical Framework

A unified **certified** numerical framework for NURBS / Bézier geometric interrogation. Curve **intersection**, **shortest distance**, **degeneracy recovery**, **genuine surface self-intersection**, and **coplanar patch overlap** are all solved from a single mathematical core built on strict interval arithmetic with conservative outward widening and the classical interval **Krawczyk** theorem.

Every root the framework reports is certified, and every box the test can neither reject nor certify is counted and reported as undecided instead of being dropped — the framework emits **zero false positives and zero false certificates** on its full regression suite.

## SSI-Cert (SoftwareX package)

The `softwarex/` directory contains **SSI-Cert**, a standalone exact-rational verifier for
surface–surface intersection output certificates:

```bash
cd softwarex
python -m pip install -e .
ssi-cert verify examples/certs/cert_demo.json
```

It is the software-paper package for the SSI-output certificate work; the C++ certificate
sources remain under `cpp/`. See `softwarex/README.md` for the certificate contract,
scope, and limitations.

## Highlights

- **One residual system, two outcomes.** Curve intersection and shortest distance collapse into a single square residual system whose solutions are certified by the interval Krawczyk test. A global enumeration with adaptive multi-start provably captures all intersections; a 14-DOP bounding-volume hierarchy accelerates pre-filtering.
- **Degenerate geometry handled explicitly.** Point / collinear / rational-weight degeneracies are classified by sound deterministic criteria, reduced to their embedded dimension, and recovered with certified point-inclusion evidence.
- **Genuine surface self-intersection.** Lemniscate-cylinder patches that truly self-intersect in their image reduce to a square 2×2 residual system proved by the classical Krawczyk theorem; regular patches are certified fold-free by interval pruning.
- **Coplanar patch overlap.** Convex-hull AABB intersection plus certified point-inclusion evidence of a common region.
- **Identical numerics everywhere.** The C++17 reference is bit-identical to the JavaScript reference (`/fp:precise`, no fast-math).

## Experimental coverage

| Regression | Result |
|---|---|
| 9,000 curve pairs (9 geometry types × 1,000) | 4,755 detections, **4,678 certified**, 0 false positives, 83 duplicate detections, 947,736 undecided terminal boxes (86,335 of them not adjacent to any proved box) |
| 4,000 degenerate curves + 3,000 degenerate surfaces | full recovery, **0 false certificates** |
| 500 self-intersecting + 500 regular patches | 500/500 certified, **0 false positives** |
| 500 overlapping + 500 separated patch pairs | 500/500 detected, **0 false certificates** |
| 4,950-pair SISL comparison (`bench_sisl --enum`) | ours 4,612 vs SISL 4,688 certified intersections; 198 SISL-only roots over 161 pairs, 124 ours-only over 119 pairs; the enumeration budget (2e6 boxes) is exhausted on 34 pairs, so the complete mode still leaves undecided pairs |

Ablation (BVH ≈36×, adaptive multi-start −55.6% iterations, 14-DOP −52.4% leaf pairs, batch parallelism 1.81× / 3.65× / 4.98×) and threshold-sensitivity results are detailed in `experiment_*.md`. The logged runs behind every row above are in `docs/experiments/` (`cover_audit_9000.txt`, `sisl_batch_4950_enum.txt`, `perf_20261219.txt`, …).

## Quick start

Interactive Web demo — **must be served over HTTP; do not open `index.html` directly as `file://`.** The math core is WebAssembly (`cpp/wasm/nurbs.wasm`) loaded via `fetch`, which browsers block under the `file://` protocol — the canvas and control-point inputs stay blank and you cannot type into them. Start a local server and open `index.html`:

```sh
# from the repository root
python -m http.server 8000
# then open in your browser
http://localhost:8000/index.html
```

On Windows, double-click `启动服务器.bat` to start the server and open the browser automatically (a browser window will open; keep the console window open while using the app). WASM rebuild / front-end build: see `cpp/wasm/README.md` and `build.mjs`.

### Web demo features

The demo exposes the certified machinery directly, matching the manuscript's claims:

- **All intersections, not just the closest** — the result panel lists every root inside the tolerance band (`u`, `v`, residual `|P1(u)−P2(v)|²`, point coordinates, iteration count).
- **Condition number κ** — the root Jacobian condition number is shown; tangency / singularity reports `+∞` (the paper's κ > 10⁴ transverse-vs-tangent classifier).
- **Certified proof summary** — a Krawczyk interval enumeration reports how many transverse roots are *proved* (`proven_count`), how many are suspected tangent / degenerate (`tangent_count`), how many boxes were evaluated, and whether the full parameter domain was covered (`complete`). Exposed in the C API as `nurbs_enumerate_intersections` and in the WASM frontend as `enumerateIntersections`.
- Eight preset scenarios (transverse, multiple, tangent, higher-order tangent, near/far separated, endpoint, circle-vs-curve) exercise all of these outputs.
- **Built-in stress test** — the "运行压力测试" button runs 100 random curve pairs with a **fixed seed** (fully reproducible) and reports success rate, average iterations, condition-number finite/singular counts, and a Krawczyk proof summary (proved / suspected-tangent / full-domain coverage) over a sampled subset.

C++ benchmark / test binaries live under `cpp/build` (MSVC `Release /O2 /fp:precise`):

```sh
cd cpp
build/test_equivalence.exe      # JS/C++ bit-identical equivalence (eval 302160, solve 4208, find 68 — all pass)
build/bench_cs.exe              # certified curve–surface intersection
build/bench_true_selfintersect_r4.exe  # genuine self-intersecting patches
```

### Reproducing the manuscript's tables

Every benchmark cited in the manuscript is a CMake target, so no target has to be compiled by hand:

```sh
cmake -S cpp -B cpp/build -DCMAKE_BUILD_TYPE=Release
cmake --build cpp/build --target bench_deflation bench_deflate_regress bench_cover_audit \
                                 bench_locus_squarefree bench_mult5 bench_ssi bench_enumerate bench_accel
```

| Target | Manuscript | Runtime |
|---|---|---|
| `bench_deflate_regress` | §3.5.1, §7 (deflation): 400 pairs, 113 assertions, order-two certificates and the order-≥3 classification | ≈4 min |
| `bench_deflation` | §3.5.1 fixtures: six hand-built contacts + 200 random + 200 by type, 26 assertions | ≈10 s |
| `bench_cover_audit` | Table 1: 9,000 pairs, certified / duplicate / false-positive / undecided counts and the six certified boxes reached by no detection; pairs are enumerated on all cores (`NURBS_THREADS=1` forces serial) | 52 s (8 threads) / 158 s (serial) |
| `bench_locus_squarefree` | §7.7: square-free reduction of the repeated-factor locus | ≈5 s |
| `bench_mult5` | §7: two contacts of order five (parameter corner and interior) — no certificate, order verdict, undecided counts | ≈10–15 min |
| `bench_ssi` | Table 7: cover-box counts per SSI fixture | <1 min |
| `bench_enumerate`, `bench_accel` | §7.2–§7.6: enumeration and ablation figures | <1 min |

The logged outputs behind the manuscript's numbers are in `docs/experiments/`. `docs/experiments/ibex_compare.txt` additionally records the Ibex 2.9.1 runs quoted in §7 (`cpp/tests/ibex_compare.cpp`, built against an installed Ibex; not a default target because it needs that library).

Near-tangent point witnesses (not a manuscript table, and not a coverage claim): `bench_point_witness` prints, for paraboloid-vs-plane at five gaps h, how many boxes the cover certifies at tau = 1e-3 next to how many existence witnesses can be certified around numerically located intersection points. At h = 1e-6 the cover certifies 0 boxes and 8 witnesses are found over the whole near-tangent circle; at exact tangency (h = 0) no witness exists, in line with the "no certificate at a contact root" position. `bench_cert_batch` emits these boxes in the certificate's `certified` array tagged `"origin":"point_witness"`, and only when the cover certified nothing (`CERT_POINT_WITNESS=1` forces it, `=0` disables it). Measurements and caveats: `docs/experiments/point_witness.txt`.


Python `ctypes` bindings to the C API are under `cpp/python`. WASM frontend test: `node cpp/wasm/wasm_test.mjs`.

## Directory layout

```
src/            JavaScript/Web source (NURBS core, solver, rendering)
cpp/            C++17 port, C API, WASM/OpenCL, benchmarks & tests
index.html      Interactive demo
*.mjs / *.py    Regression, benchmark and ground-truth scripts
experiment_*.md / *.json   Detailed experimental results
```

## Reproduce

- Build & run instructions: `README_LOCAL_RUN.txt`, `cpp/CMakeLists.txt`, `build.mjs`.
- Regression / ablation scripts: `*.mjs`, `*.py` at repository root.
- Frontend pressure regression: serve `stress_test.html` over HTTP (60 curated combos + 300 random pairs; captures any alert/exception and reports κ/proof stats).
- Ground-truth verification: `_true_selfint.py` — the lemniscate-cylinder patch self-intersects at the parameter pair (0.25, 0.75), and the script certifies that pair with the square Krawczyk box test of Section 5.

## License

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 The Authors.

## Related work

This repository is the open-source companion of a research manuscript on certified unified interrogation of NURBS/Bézier geometry (manuscript under review; journal not stated here).
