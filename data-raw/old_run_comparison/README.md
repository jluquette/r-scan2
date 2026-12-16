# Comparing scan2 with a pre-modernization SCAN2 run

These scripts check that the modernized package gives the same results as the
code it replaced, on a real SCAN2 pipeline run rather than the small test sets
in `inst/extdata`.

The reference is a run of the SCAN2 pipeline made with the pre-modernization
code (SCAN2 f0c8f3f, r-SCAN2 980f158 / version 1.2.13). Every pipeline step
that runs R is repeated with the modernized functions on that run's own
inputs, and each output is compared with the run's output. A step never takes
its inputs from an earlier step of the comparison, so a difference points at
one step.

| step | old pipeline script | compared output |
|---|---|---|
| `integrate` | `integrate_tables.R` | integrated table, germline resampling details |
| `pregenotype` | `pregenotyping.R` | CIGAR training data (`cigardata.tab.gz`) |
| `ab_ests` | `compute_ab_ests_and_models.R` | AB estimates and mutation models |
| `excess_cigar` | `compute_excess_cigar_scores.R` | excess CIGAR scores |
| `abmodel_covariates` | `snakemake/scripts/abmodel_covariates.R` | AB model sensitivity covariates |
| `depth` | `summarize_depth_gather.R` | depth tables |
| `genotype` | `call_mutations.R` | the full SCAN2 object |
| `summary` | `summarize_object.R` | the summary object |
| `abfits` (not run by default) | `abmodel_scatter_chrom_tiled_script.R` | AB model fits (about 1 CPU-hour per cell and chromosome) |

Results are `IDENTICAL` (byte for byte, or `identical()`), `EQUAL` (equal at
zero tolerance; only environments or pointers differ, as in glm fits),
`SAME VALUES` (tables whose text differs only in number formatting),
`WITHIN 1e-12` (tables whose numbers differ by at most 1e-12, below),
`EXPECTED` (an accepted change, below) or `DIFFERENT`. The report is written
to `out/comparison_report.tsv` as the comparison runs. Before comparing SCAN2
objects, the package version slot and the `call` recorded in glm fits (it
holds the expression passed as `data`, which renamed variables change) are
removed.

## Run settings that change results

- **BLAS threads.** With multithreaded BLAS (OpenBLAS, OpenMP), the AB
  estimates and AB model covariates change in the last bits from run to run
  (up to about 1e-14), in the old code as in the new. `run_comparison.sh`
  sets one BLAS/OpenMP thread. A pipeline run made with more threads cannot
  be reproduced exactly; its AB tables then show as `WITHIN 1e-12`. To check
  that such a difference is only this, rerun the old step with one BLAS
  thread: on brain 4643 the old and modernized AB estimates were then
  identical in every value, and each was identical across reruns.
- **Tiling.** Tiles for parallelization are sized for the number of
  workers, and AB estimates near tile edges depend on the tiling (the
  chunk-edge effect, on the bug list for Phase 12). On brain 4643, 8 workers
  instead of 1 changed `ab` by up to 7e-5 and `abc.pv` by up to 0.32. The
  pipeline gives these steps 1 thread, so the comparison tiles as for 1
  worker (`pipeline.tiling.cores` in `compare_with_old_run.R`) however many
  workers it computes with.

## Accepted differences

- Summary `binned.counts` segmentation (`seg.id`, `garvin.seg`, and the
  columns made from them). Until 35b9666 (Phase 5b), `segment_cbs()` always
  passed `undo.splits='sdundo'` to `DNAcopy::segment()`, ignoring the
  preset's value (`'none'` for the `garvin` preset the summary uses). Binned
  depth profiles are diagnostic outputs that no other step uses. Set
  `SCAN2_COMPARE_OLD_UNDO_SPLITS=true` to restore the old call and see that
  it is the only cause.

## Running it

```
run_comparison.sh OLD_RUN_DIR WORK_DIR N_CORES [ STEPS ]
```

`STEPS` is a comma-separated subset of the step names above. Requirements:

- `Rscript` with the modernized scan2 first on `.libPaths()` (for example
  installed into its own library and selected with `R_LIBS`). Comparing
  summaries needs the `qs` package, which reads the old summaries.
- bcftools built with the +mutsigs plugin (`BCFTOOLS`, `BCFTOOLS_PLUGINS`):
  the old pipeline's tables have no mutation signature column, which the
  modernized package reads, so `add_mutsig_column.sh` adds it first.
- bedtools, bgzip and tabix, to remake the covariate window BED files that
  the pipeline deletes after use.

The script reads the configuration (`scan.yaml`) and every input from the
old run directory, and writes only into `WORK_DIR`.

## Run on brain 4643 (Lodato et al. 2015), chr22

Old run: 4643 liver (bulk) and neurons 3, 5 and 31; chr22 in 1 Mb regions;
hs37d5 with Eagle2 phasing; R 4.3.3 on x86-64 (macOS, Rosetta). The
modernized package ran in the same R. Results: see the PR that added these
scripts.
