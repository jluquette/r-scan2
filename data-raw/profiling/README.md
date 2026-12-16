# Profiling the SCAN2 pipeline's R steps

Scripts used in Phase 11 to measure where the R steps of the SCAN2 pipeline
spend time and memory. They rerun one step for one cell on the inputs of an
existing pipeline run (as `data-raw/old_run_comparison` does) with the
installed scan2. Outputs are written but not compared.

| Script | What it does |
|---|---|
| `profile_step.R` | Runs one step (`noop`, `integrate`, `pregenotype`, `ab_ests`, `excess_cigar`, `abmodel_covariates`, `genotype`, `summary`) in a fresh R process and prints a `PROFILE` line: step time, CPU time and R's heap peak. Can cut the analysis regions to those starting before a position (to measure at two sizes) and write an Rprof profile. `SCAN2_THREADS` sets option `scan2.threads`. |
| `profile_steps.sh` | Runs every step at two sizes (half and all of the regions) and collects time and peak RSS (macOS `/usr/bin/time -l`) in `steps.tsv`. |
| `measure_tree.py` | Runs a command and samples the peak memory of its whole process tree, forked workers included, with macOS `footprint` (shared pages counted once) and summed RSS. |

Run with BLAS single-threaded (`OPENBLAS_NUM_THREADS=1`), so results are
reproducible and threads are only the ones scan2 starts. For example:

```bash
OPENBLAS_NUM_THREADS=1 SCAN2_THREADS=8 python3 measure_tree.py 1 peaks.tsv ab_ests.t8 -- \
    Rscript profile_step.R old_run prepared out ab_ests 4643_neuron3 1 Inf false
```

`prepared` is the directory `old_run_comparison/run_comparison.sh` makes
(mutsig columns and covariate windows). The results of the Phase 11 Step 1
profiling (brain 4643, chr22) are in the plan doc.
