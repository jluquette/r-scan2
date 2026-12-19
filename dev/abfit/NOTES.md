# AB-model fitting: gradient-based fit (prototype), 2026-12-18

## Data
- Lodato 2015 case 4643, chr22 (hs37d5), three MDA neurons: 4643_neuron3, 4643_neuron31, 4643_neuron5.
- Training hSNPs read from the old SCAN2 run `scan2orig/runs/b4643_full` (integrated table) with old scan2 1.2.13
  (`ab/extract.R`; `*.all.tsv`, and the 250 tiles of 100 the pipeline used, seed 1, `*.tiles.tsv`).
- The pipeline's grid fits (`ab_model/<cell>/fit_22.rda`): `*.gridfit.tsv`. Each used 80,000 evaluations
  (4 refinement steps x 20,000 random parameter sets).

## Prototype: `ab/abgp.c` (C, Accelerate LAPACK, single thread)
- Objective: SCAN2's Laplace approximation summed over tiles, ported from r-scan2 `src/laplace.c`. Matches the
  pipeline's logp at its grid fit exactly (-333090.516629 vs -333090.516628583).
- Gradient: Rasmussen & Williams Algorithm 5.1 in (a, log10 b, c, log10 d). Checked against central finite
  differences at four parameter sets (6-7 significant digits). The s2.s3 term enters with a minus sign in this
  parameterisation (found by the check).
- Optimizer: BFGS with Armijo backtracking, each tile's Newton iterations warm-started from its last mode
  (3.3 Newton steps per tile per evaluation instead of 5.7 from f = 0).
- Starts: 64 random points in SCAN2's initial box (canonicalised b <= d: the model is symmetric under
  (a, b) <-> (c, d)), BFGS from the best 3.

## Results (machine heavily loaded by other jobs during all timings: load average 20-30 on 12 cores)

| cell | grid logp | gradient logp | gradient params (a, b, c, d) | time, 3 seeds |
|---|---|---|---|---|
| neuron3 | -333090.5166 | -333090.5019 | -2.733, 569.2, 0.763, 20268 | 10.0-12.3 s |
| neuron31 | -325645.5880 | -325645.5720 | -2.489, 424.5, 0.649, 19381 | 10.5-12.2 s |
| neuron5 | -299501.5973 | -299501.5881 | -2.893, 442.8, 0.484, 21538 | 12.9-31.9 s |

- 9 of 9 runs (3 cells x 3 seeds) reach the same optimum, slightly better than the grid's best.
- With 10 single random starts (no screening): 7, 6 and 7 of 10 reached it; the rest stopped in local optima
  (logp 700-15,000 lower), so several starts are needed.
- Cost: one SCAN2 evaluation is 50 ms in this C code, so the grid is about 4,000 s single-thread per cell per
  chromosome; the gradient fit is about 10-13 s: ~300x (same code, same load). The R pipeline grid took 2,488 s
  wall with 8 threads for neuron3 (scan2orig/prof_abfit/full.log).
- Allele balance (posterior mode, logistic(f)) at all 25,000 training SNPs, grid vs gradient parameters:
  mean |difference| 1e-4, max 1.4e-3 (`cmp.txt`).
- Since SCAN2 uses 250 tiles on every chromosome, the old cost per cell is about 23 x 3.3 = 76 CPU-h for a whole
  genome, not 150-200 as estimated earlier; the gradient fit would be about 5 CPU-min per cell.

## GPU (PyTorch 2.15 from conda-forge, MPS, float32), `ab/gpu.py`
- Batched over 250 tiles x S parameter sets, 10 Newton steps from f = 0.
- float32 objective error: 0.0001 to 0.06 logp units (the best of a batch ranked the same as float64), no
  Cholesky failures.
- Speed: 31.5 ms per parameter set at S = 64 (72 ms at S = 1), against 50 ms on one CPU core in C (CPU loaded).
  float64 on the CPU in PyTorch: 270-340 ms per set.
- Verdict: the GPU gives about 1.6x one CPU core here, and float32 error (up to 0.06) is larger than the
  difference between the grid and gradient optima (0.01-0.02). Not worth it after the gradient fit, whose whole
  cost is ~10 s per chromosome.

## Not done yet
- Effect on mutation calls end to end: needs a working R environment (the scratchpad's R envs lost files in a
  cleanup on 2026-12-18 00:00; rebuilding offline from the package cache failed).
- Port into r-scan2 (C function returning objective + gradient; optim/L-BFGS or the C BFGS).

## The pipeline's old gradient method on the same cells (2026-12-18, `oldgrad.R`)

`scripts/abmodel_gradient_scatter.R` as written: optim L-BFGS-B, numerical derivatives, b and d on their natural
scale with parscale c(1, 1000, 1, 10000), 10 random starts. Every start reported convergence (code 0).

| cell | starts reaching the best optimum | other starts | evaluations per start | seconds per start |
|---|---|---|---|---|
| neuron3 | 4 of 10 (logp -333090.50) | 6 at logp -333556 to -333601 | 135-486 | 32-98 |
| neuron31 | 5 of 10 (logp -325645.57) | 5 at -326311 to -326318 | 117-504 | 28-99 |
| neuron5 | 3 of 10 (logp -299501.59) | 7 at -299852 to -299882 | 126-594 | 29-106 |

- The other starts all end in one second basin: b about 14-17 kb, d about 110-560 kb, logp 350-670 lower.
- With 10 starts the old method still found the best optimum on these three chromosomes; with only 3-7 of 10
  starts succeeding, a chromosome where all 10 fail would need P(fail) of 0.5-0.7 per start, to the 10th power
  (0.1-3%): not enough to explain ~10% failures, so the failing chromosomes likely have a different landscape
  (e.g. the second basin wins in the screen, or optima on a bound). That needs the server data.
- New method's random screen (64 points, BFGS from the best 3) avoided the second basin in 9 of 9 runs.

## Effect on calls (2026-12-18, `e2e/`)

AB estimates and models, AB-model sensitivity covariates and genotyping rerun on the 4643 run (chr22, three MDA
neurons) twice through the modernized package: once with the grid fit (baseline), once with the gradient fit
(`fit2`, 64 random + BFGS from best 3). Full table in `e2e/cmp2.txt`.

- Calls: identical (3, 3 and 6 passing SNVs; no indels). A weak test: chr22 has few calls.
- Training-site passes (the sensitivity numerator): differ by 0-2 of about 5,500 SNV sites and 0 indel sites.
- Burden: identical to two decimals.
- AB values: ab up to 1.1e-3, gp.mu up to 6.5e-3; lysis/mda p-values up to 0.36 at single sites, which moves
  FDRs by up to 0.25 at single sites without changing any call.
- Baseline check: the grid rerun reproduces the old run's ab/gp to 1e-8 (the old run used multithreaded BLAS);
  nt/na and the FDRs differ at 12-274 sites, as in the README's tiling note, with no call changes.
