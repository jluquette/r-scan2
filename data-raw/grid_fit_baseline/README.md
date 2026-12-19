# Grid-search AB fit baseline

`tests/testthat/baselines/grid_fit_legacy_tiny_v1.2.13.rds` is a small grid-search
fit of `legacy_tiny` cell h25, chromosome 22 (3 chunks of 7 samples, 3 refinement
steps, 4 tiles of 20 hSNPs, `set.seed(4)`), made by the original r-scan2 1.2.13
(parklab/r-scan2) on x86-64:

```
Rscript data-raw/grid_fit_baseline/record_grid_fit_baseline.R \
    tests/testthat/baselines/grid_fit_legacy_tiny_v1.2.13.rds
```

run from the package root with scan2 1.2.13 installed.

`grid_fit_legacy_tiny_v1.2.13_linux.rds` is the same fit made by 1.2.13 on Linux
x86-64 (GitHub Actions ubuntu-latest, R 4.3.3, Bioconductor 3.18, qs 0.26.3 with
stringfish 0.17.0). It has the same sampled parameters and final a, b, c, d, but
26 of the 63 log-likelihoods differ from the macOS ones in the last bit (at most
4.5e-13 on values near -1744): glibc's and macOS's `exp`/`log` round differently.
On Linux the test compares with this file. The script uses the old
dotted function names when it finds them and the new ones otherwise, so the same
script run with this package gives the object the test compares.

It records the final fit, every sampled log-likelihood of each refinement step
and the random number generator state afterward. `test-abmodel-grid-baseline.R`
requires the fit and the log-likelihoods to be identical on x86-64. The RNG
state is kept for reference only: with future.apply 1.20 (which recorded the
baseline) this package leaves it exactly where 1.2.13 did, but future.apply 1.21
leaves it elsewhere while drawing the same numbers. On arm64, where R sums in 64-bit
rather than 80-bit long double, the log-likelihoods differ by about 5e-13.
