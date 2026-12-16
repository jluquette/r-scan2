# FDR prior tables from candidate and germline VAFs

Builds the tables of expected true mutations (`N_T`) and artifacts
(`N_A`) by VAF and depth that the FDR heuristic uses as priors. Used by
[`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md);
the tables are then looked up for each site by
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md).

## Usage

``` r
compute_fdr_prior_data_for_candidates(
  candidates,
  hsnps,
  bins = 20,
  random.seed = 0,
  quiet = FALSE,
  eps = 0.1,
  legacy = FALSE
)
```

## Arguments

- candidates, hsnps:

  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)s
  of somatic candidates and germline het SNPs with columns `af` and
  `dp`.

- bins:

  Number of VAF bins.

- random.seed:

  Random seed.

- quiet:

  If `FALSE`, report progress.

- eps:

  Minimum expected count (see
  [`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md)).

- legacy:

  If `TRUE`, reproduce the original SCAN2's random numbers.

## Value

A list with `bins`, `max.dp`, `fcs` (the
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md)
result of each depth class), `candidates.used`, `hsnps.used`, `burden`
(integer minimum and maximum), `eps`, `b.vec` (maximum burden per
class), `g.tab` and `s.tab` (germline and candidate counts, VAF bins by
depth class), `nt.tab` and `na.tab` (see
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md)),
`ghet.loo.nt.tab`, `ghet.loo.na.tab` and `mode` (`"legacy"` or `"new"`).
Stops if there are candidates but no germline SNPs.

## Details

Candidates and germline het SNPs are split by single cell depth: one
class per depth from 0 to the 80th percentile of germline depths
(`max.dp`), and one class for all higher depths. In each class,
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md)
bounds the number of true mutations and spreads them over VAF bins; the
maximum bound is used. `burden` sums the bounds over depth classes: an
estimate of the number of true mutations among the candidates.

The `ghet.loo` tables are for scoring germline het SNPs as if each were
a candidate (leave-one-out): they add 1 to every class's burden and
every candidate count, a shortcut that is right for any single site.

The simulations are random; `random.seed` makes them reproducible. In
legacy mode the depth classes run one after another with the
Mersenne-Twister generator, as in the original SCAN2; otherwise they run
in parallel with
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation models and fdr:
[`bin_afs()`](https://jluquette.github.io/r-scan2/reference/bin_afs.md),
[`compute_fdr_legacy()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_legacy.md),
[`compute_pvs_and_betas()`](https://jluquette.github.io/r-scan2/reference/compute_pvs_and_betas.md),
[`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md),
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md),
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv", .(af, dp)]
cands <- x@gatk[somatic.candidate == TRUE & muttype == "snv", .(af, dp)]
pd <- compute_fdr_prior_data_for_candidates(cands, hsnps, quiet=TRUE)
pd$burden
#> [1] 0 2
dim(pd$nt.tab)   # 20 VAF bins by depths 0 .. max.dp, and > max.dp
#> [1] 20 60
```
