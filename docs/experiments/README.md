# docs/experiments — index of the experimental artefacts (updated 2026-12-19)

This directory holds the experimental and review artefacts behind the manuscript
"Certified Unified Interrogation of NURBS/Bézier Geometry". Every number in the paper comes from a
run on this code base; the scripts and the result files (CSV / TXT) are kept next to them so that each
figure can be regenerated.

## Layout

| Directory | Contents |
|---|---|
| `route_review/` | four-step route assessment (`route_assessment_2026-11-04.md`), certificate-level audit (`certificate_levels.md`), execution receipts for steps ①/②④ |
| `literature_2026/` | structured 2020–2026 literature search (Crossref/OpenAlex, every entry carries a DOI), the list of references added after the first review |
| `real_parts/` | SimJEB 381 STEP brackets → rational Bézier patches: bounded batch certification, OCCT cross-check, cover audit; main file `results/summary.md` |
| `baselines/` | SISL 4.7 / OCCT 8.0.1 / matrix-representation minimal reproductions on the same fixtures; main file `comparison.md` |
| `occt-comparison/` (§7.9) | OCCT 8.0.1 scripts behind Table 12 |
| `step_case/` | the 17-face / 71-edge bracket used for the end-to-end check (Fig. 7), with its Bézier extraction |
| `ibex_compare.txt`, `IBEX.md` | Ibex 2.9.1 comparison behind Table 10, and how to rebuild it |
| `cover_audit_9000.txt` | the 9,000-pair audit behind Table 1 and §7.1 |
| `mult5_contact.txt` | order-five contact fixtures behind §3.5.2 and §7.5 |
| `sisl_batch_4950_enum.txt` | the enumeration-protocol SISL run behind §7.1 |
| `perf_20261219.txt` | acceleration measurements (v1.1.10) and the MSVC verification (v1.1.11) |
| `closest_20261219.txt` | §7.1.1 shortest distance / closest point: 240 pairs, 401×401 dense reference, the 13 saddle failures and their 5e-15 agreement after multi-start |
| `degeneracy_sweep_20261219.txt` | §7.5.1 three-threshold perturbation sweep, 500 cases per class |
| `massive_20261219.txt` | nine curve types × 1,000 cross-type pairs, 4,678 located and proved (§7.1) |
| `point_witness.txt` | Route A near-tangent existence witnesses (not a manuscript table) |
| `formula_chain_check.py`, `branch_checks.py` | independent recomputation of the Table 7 counts and of the branch statistics |

## Quick reproduction

```sh
# core tables (no third-party dependency)
cmake -S cpp -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j --target bench_cover_audit bench_mult5 bench_locus_squarefree bench_massive \
                                bench_closest bench_degeneracy_sweep
./build/bench_cover_audit 1000 1e-4        # Table 1 counts; ~52 s on 8 threads, ~158 s with NURBS_THREADS=1
./build/bench_mult5                       # §7.5 order-five contacts
./build/bench_locus_squarefree            # Table 7 square-free reduction
./build/bench_closest                     # §7.1.1 closest-point validation (defaults: 60 per type, 401x401)
./build/bench_degeneracy_sweep            # §7.5.1 threshold sweep (default 500 per class)

# real parts (needs WSL + OCCT 8.0.1 pythonocc)
bash docs/experiments/real_parts/scripts/run_verify_extract.sh   # extraction provenance (bit-identical)
python3 docs/experiments/real_parts/scripts/gen_summary.py       # regenerate summary.md from the CSVs

# baselines
bash docs/experiments/baselines/scripts/build_run_sisl.sh        # SISL A–F main table
bash docs/experiments/baselines/scripts/run_sisl_failure.sh      # failure configurations
python3 docs/experiments/baselines/scripts/make_compare_csv.py   # assemble ssi_baselines_compare.csv

# Ibex comparison (Table 10)
cat docs/experiments/IBEX.md                                     # build + run recipe
```

## Notes

- **Large files not in the repository**: `real_parts/stp/` (931 MB), `real_parts/data/` (852 MB), `*.zip`
  and `baselines/sisl_build/` are in `.gitignore`; `data/` can be rebuilt bit-identically from the original
  SimJEB STEP files with `extract_simjeb.py`.
- **Code version**: the numbers in §7 correspond to tag `v1.1.12`; the numerical code is unchanged since
  `v1.1.11` (commit `d558cce`), later tags touch documentation and metadata only.
- **Historical artefacts**: `real_parts/logs/` was produced by the harness from before the AABB fix; its
  disjoint counts are optimistic and must not be quoted — see `real_parts/results/bbox_bug_counts.txt`.
- **Reproducibility boundary**: per-pair counts reproduce exactly; wall-clock times depend on machine load,
  and the paper reports same-machine, same-session measurements only.
