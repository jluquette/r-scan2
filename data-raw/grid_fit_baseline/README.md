# Grid-search AB fit baseline

`tests/testthat/baselines/grid_fit_legacy_tiny_v1.2.13.rds` is a small grid-search
fit of `legacy_tiny` cell h25, chromosome 22 (3 chunks of 7 samples, 3 refinement
steps, 4 tiles of 20 hSNPs, `set.seed(4)`), made by the original r-scan2 1.2.13
(parklab/r-scan2) on x86-64:

```
Rscript data-raw/grid_fit_baseline/record_grid_fit_baseline.R \
    tests/testthat/baselines/grid_fit_legacy_tiny_v1.2.13.rds
```

run from the package root with scan2 1.2.13 installed. The script uses the old
dotted function names when it finds them and the new ones otherwise, so the same
script run with this package gives the object the test compares.

It records the final fit, every sampled log-likelihood of each refinement step
and the random number generator state afterward. `test-abmodel-grid-baseline.R`
requires the fit and the log-likelihoods to be identical on x86-64. The RNG
state is kept for reference only: with future.apply 1.20 (which recorded the
baseline) this package leaves it exactly where 1.2.13 did, but future.apply 1.21
leaves it elsewhere while drawing the same numbers. On arm64, where R sums in 64-bit
rather than 80-bit long double, the log-likelihoods differ by about 5e-13.
