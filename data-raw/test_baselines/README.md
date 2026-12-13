# Test baselines

`tests/testthat/test-baselines.R` compares the whole SCAN2 object produced by
`testpipe()` with a recorded baseline, exactly (`expect_equal(tolerance = 0)`).
This is an interim regression suite; it will be replaced by the new regression
framework (plan Phase 10).

| File | Test set | Mode |
|---|---|---|
| `tests/testthat/baselines/legacy_tiny_legacy.rds` | `legacy_tiny` | legacy (`mimic_legacy: true`) |
| `tests/testthat/baselines/legacy_tiny_production.rds` | `legacy_tiny` | production (`mimic_legacy: false`) |
| `tests/testthat/baselines/legacy_chr22_legacy.rds` | `legacy_chr22` | legacy (5.6 MB) |
| `tests/testthat/baselines/legacy_chr22_production.rds` | `legacy_chr22` | production (6.2 MB) |
| `tests/testthat/baselines/hg38_tiny_legacy.rds` | `hg38_tiny` | legacy |
| `tests/testthat/baselines/hg38_tiny_production.rds` | `hg38_tiny` | production |

`hg38_tiny` has no original SCAN-SNV calls, so its baselines are its only
check; see `data-raw/hg38_test_data/README.md`.

By default the tests run from the prebuilt integrated tables in `inst/extdata`:
`<test set>_integrated_table.tab.gz` (legacy mode) and
`<test set>_production_integrated_table.tab.gz` (production mode, built by
`data-raw/legacy_test_data/build_production_integrated_table.R`). With
`SCAN2_TEST_REBUILD=true`, the tables are also rebuilt from the raw test data
and must give the same result; this needs the hs37d5 and UCSC hg38 BSgenomes
and SigProfilerMatrixGenerator with its GRCh37 and GRCh38 references, so CI does not run it
yet (plan Phase 9). The `legacy_chr22` tests run only when
`SCAN2_TEST_CHR22=true`.

All baselines are kept in git, so each commit carries the baselines that match
its code. `.Rbuildignore` keeps the two `legacy_chr22` baselines out of the
built package, so they reach developers (through a git clone) but not users.

## Recording

From the package root, with the current code installed, on x86-64:

```
Rscript data-raw/test_baselines/record_test_baselines.R legacy_tiny
```

- Record on x86-64 only. The legacy statistics `lysis.fdr`, `mda.fdr` and
  `abc.pv` differ on arm64, because R accumulates sums in `long double`
  (80-bit on x86-64, 64-bit on arm64) and the legacy code compares such sums
  exactly. The baseline tests skip on other platforms.
- Baselines are recorded from rebuilt integrated tables, so they reflect the
  current table-building code. If table building changes results, rebuild
  the prebuilt tables too.
- Results do not depend on the number of workers: `testpipe()` pins the
  tiling to the one a single worker would use.
- Re-record only for an intended change to results, and say why in the commit
  message.
- `package.version` is replaced by `"baseline"` before saving and comparing.

## History

- 2026-12-13: first recording (Phase 3). The legacy-mode `legacy_tiny`
  baseline has no differences from the Phase 1 baseline.
