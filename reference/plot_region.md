# Plot the allele balance model around a site

Plots, along a stretch of genome around one site, the allele balance
(AB) estimated by the Gaussian process model with its confidence band,
the germline training sites it was fit on, sequencing depth and the site
itself. Use it to check by eye whether a candidate mutation's VAF fits
the local allele balance.

## Usage

``` r
plot_region(
  object,
  site = NA,
  chrom = NA,
  position = NA,
  upstream = 50000,
  downstream = 50000,
  gp.extend = 1e+05,
  n.gp.points = 100,
  recompute = TRUE,
  show.all.candidates = FALSE
)

# S4 method for class 'SCAN2'
plot_region(
  object,
  site = NA,
  chrom = NA,
  position = NA,
  upstream = 50000,
  downstream = 50000,
  gp.extend = 1e+05,
  n.gp.points = 100,
  recompute = TRUE,
  show.all.candidates = FALSE
)

# S4 method for class 'summary.SCAN2'
plot_region(
  object,
  site = NA,
  chrom = NA,
  position = NA,
  upstream = 10000,
  downstream = 10000,
  gp.extend = 1e+05,
  n.gp.points = 100,
  recompute = TRUE,
  show.all.candidates = FALSE
)

helper_plot_region(
  gatk,
  ab.fits,
  site = NA,
  chrom = NA,
  position = NA,
  upstream = 50000,
  downstream = 50000,
  gp.extend = 1e+05,
  n.gp.points = 100,
  recompute = TRUE,
  show.all.candidates = FALSE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object.

- site:

  Row number of the site in the object's raw GATK table. Give either
  `site` or both `chrom` and `position`.

- chrom:

  Chromosome of the site.

- position:

  Position of the site.

- upstream, downstream:

  Width of the window shown on each side of the site, in bp. Sites are
  selected within `upstream` bp on both sides; `downstream` only sets
  where the recomputed curve ends.

- gp.extend:

  Flank, in bp, of training sites used when recomputing the AB model.

- n.gp.points:

  Number of points at which to recompute the AB model.

- recompute:

  If `TRUE`, recompute the AB model across the window; see Details.

- show.all.candidates:

  If `TRUE`, also plot the VAFs of the other somatic candidates in the
  window.

- gatk:

  A SCAN2 GATK table (data.table), as in the `gatk` slot.

- ab.fits:

  AB model parameters, one row per chromosome, as from
  [`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md).

## Value

Called to draw a plot; the return value is not meaningful.

## Details

Choose the site either by `site`, a row number of the object's raw GATK
table, or by `chrom` and `position`. Row numbers differ between a full
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object and its
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md),
so the same `site` is a different locus in each. The chosen site's row
is printed.

The plot shows:

- the AB estimate (black line) and a band of 2 standard deviations
  (grey), drawn by
  [`plot_gp_confidence()`](https://jluquette.github.io/r-scan2/reference/plot_gp_confidence.md);

- training germline sites at their phased haplotype-1 fraction: filled
  for SNVs (used to fit the AB model), open for indels;

- sequencing depth as vertical lines in the bottom fifth of the plot,
  with the maximum depth printed and a dotted line at depth 30;

- the lysis (pre-amplification) artifact model, one red line per
  haplotype, at AB/2 and (1-AB)/2;

- the target site's VAF as a green cross, and with
  `show.all.candidates=TRUE` all other somatic candidates in red.

Somatic candidates are shown by VAF and training sites by AB. AB and VAF
differ because genotyping assigns a mutation to the haplotype whose AB
is closest to its VAF.

With `recompute=TRUE` the AB model is evaluated again at `n.gp.points`
evenly spaced points plus every plotted site, using the training SNVs
within `gp.extend` bp (at most 150), giving smooth curves. This needs
the object's AB model fits and some CPU time. With `recompute=FALSE` the
AB stored at each site is used instead; each site is flipped on its own
to match its VAF, so the curve can look jagged.

The `summary.SCAN2` method uses 10 kb flanks by default, because a
summary keeps only sites near each candidate. `helper_plot_region()`
does the work on a GATK table and AB fits.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md),
[`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md),
[`plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md),
[`plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md),
[`plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md),
[`plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md),
[`plot_gp_confidence()`](https://jluquette.github.io/r-scan2/reference/plot_gp_confidence.md),
[`plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md),
[`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md),
[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
x <- example_scan2()
plot_region(x, site=1)
#> using site 1 
#>       chr      pos      dbsnp  refnt  altnt bulk.gt  bref  balt bulk.dp
#>    <char>    <int>     <char> <char> <char>  <char> <int> <int>   <int>
#> 1:     22 30001447 rs67884471      G      A     0/1    24    22      46
#>      bulk.af bulk.binom.prob  tref  talt tcells muttype  mutsig balt.lowmq
#>        <num>           <num> <int> <int>  <int>  <char>  <char>      <int>
#> 1: 0.4782609        0.441498    12    12      1     snv GCT:C>T         22
#>    phased.gt training.site nalleles unique.donors unique.cells unique.bulks
#>       <char>        <lgcl>    <int>         <int>        <int>        <int>
#> 1:       1|0          TRUE       NA            NA           NA           NA
#>    max.out sum.out sum.bulk somatic.candidate resampled.training.site    h25
#>      <int>   <int>    <int>            <lgcl>                  <lgcl> <char>
#> 1:      NA      NA       NA             FALSE                   FALSE    0/1
#>    scref scalt    dp    af phased.hap1 phased.hap2        ab      gp.mu
#>    <int> <int> <int> <num>       <int>       <int>     <num>      <num>
#> 1:    12    12    24   0.5          12          12 0.4297295 -0.2829549
#>        gp.sd   abc.pv   lysis.pv lysis.beta       mda.pv  mda.beta M.cigars
#>        <num>    <num>      <num>      <num>        <num>     <num>    <int>
#> 1: 0.4121213 0.662373 0.02501465  0.7363208 5.189247e-05 0.7363174       NA
#>    ID.cigars HS.cigars other.cigars dp.cigars M.cigars.bulk ID.cigars.bulk
#>        <int>     <int>        <int>     <int>         <int>          <int>
#> 1:        NA        NA           NA        NA            NA             NA
#>    HS.cigars.bulk other.cigars.bulk dp.cigars.bulk id.score.y id.score.x
#>             <int>             <int>          <int>      <num>      <num>
#> 1:             NA                NA             NA         NA         NA
#>    hs.score.y hs.score.x id.score hs.score cigar.id.test cigar.hs.test
#>         <num>      <num>    <num>    <num>        <lgcl>        <lgcl>
#> 1:         NA         NA      NaN      NaN            NA            NA
#>    lowmq.test dp.test abc.test min.sc.alt.test max.bulk.alt.test
#>        <lgcl>  <lgcl>   <lgcl>          <lgcl>            <lgcl>
#> 1:      FALSE    TRUE     TRUE            TRUE             FALSE
#>    max.bulk.af.test max.bulk.binom.prob.test dbsnp.test csf.test
#>              <lgcl>                   <lgcl>     <lgcl>   <lgcl>
#> 1:             TRUE                     TRUE      FALSE     TRUE
#>    mda.indel.artifact.test static.filter        nt        na  lysis.fdr
#>                     <lgcl>        <lgcl>     <num>     <num>      <num>
#> 1:                    TRUE         FALSE 0.3846154 0.6153846 0.05155372
#>         mda.fdr   pass training.pass rescue.candidate rweight rescue.fdr rescue
#>           <num> <lgcl>        <lgcl>           <lgcl>   <num>      <num> <lgcl>
#> 1: 0.0001127484  FALSE         FALSE            FALSE      NA         NA  FALSE
#> estimating AB in region with 1e+05  basepair flanks..
#> transforming to AF space...

plot_region(x, chrom="22", position=30008461, upstream=2e4, downstream=2e4)
#> estimating AB in region with 1e+05  basepair flanks..
#> transforming to AF space...


s <- example_scan2(summary=TRUE)
plot_region(s, site=1, recompute=FALSE)
#> using site 1 
#>       chr      pos     dbsnp  refnt  altnt bulk.gt  bref  balt bulk.dp
#>    <char>    <int>    <char> <char> <char>  <char> <int> <int>   <int>
#> 1:     22 30008461 rs2348684      G      A     0/1    17    22      39
#>      bulk.af bulk.binom.prob  tref  talt tcells muttype  mutsig balt.lowmq
#>        <num>           <num> <int> <int>  <int>  <char>  <char>      <int>
#> 1: 0.5641026       0.8316082    17    18      1     snv GCG:C>T         22
#>    phased.gt training.site nalleles unique.donors unique.cells unique.bulks
#>       <char>        <lgcl>    <int>         <int>        <int>        <int>
#> 1:       1|0          TRUE       NA            NA           NA           NA
#>    max.out sum.out sum.bulk somatic.candidate resampled.training.site    h25
#>      <int>   <int>    <int>            <lgcl>                  <lgcl> <char>
#> 1:      NA      NA       NA             FALSE                    TRUE    0/1
#>    scref scalt    dp        af phased.hap1 phased.hap2        ab     gp.mu
#>    <int> <int> <int>     <num>       <int>       <int>     <num>     <num>
#> 1:    17    18    35 0.5142857          18          17 0.5415223 0.1664726
#>        gp.sd    abc.pv    lysis.pv lysis.beta       mda.pv  mda.beta M.cigars
#>        <num>     <num>       <num>      <num>        <num>     <num>    <int>
#> 1: 0.2778942 0.7949735 0.004155364  0.6485242 2.248298e-07 0.6485241       NA
#>    ID.cigars HS.cigars other.cigars dp.cigars M.cigars.bulk ID.cigars.bulk
#>        <int>     <int>        <int>     <int>         <int>          <int>
#> 1:        NA        NA           NA        NA            NA             NA
#>    HS.cigars.bulk other.cigars.bulk dp.cigars.bulk id.score.y id.score.x
#>             <int>             <int>          <int>      <num>      <num>
#> 1:             NA                NA             NA         NA         NA
#>    hs.score.y hs.score.x id.score hs.score cigar.id.test cigar.hs.test
#>         <num>      <num>    <num>    <num>        <lgcl>        <lgcl>
#> 1:         NA         NA      NaN      NaN            NA            NA
#>    lowmq.test dp.test abc.test min.sc.alt.test max.bulk.alt.test
#>        <lgcl>  <lgcl>   <lgcl>          <lgcl>            <lgcl>
#> 1:      FALSE    TRUE     TRUE            TRUE             FALSE
#>    max.bulk.af.test max.bulk.binom.prob.test dbsnp.test csf.test
#>              <lgcl>                   <lgcl>     <lgcl>   <lgcl>
#> 1:             TRUE                     TRUE      FALSE     TRUE
#>    mda.indel.artifact.test static.filter    nt    na lysis.fdr      mda.fdr
#>                     <lgcl>        <lgcl> <num> <num>     <num>        <num>
#> 1:                    TRUE         FALSE   0.1   0.9 0.0545226 3.120103e-06
#>      pass training.pass rescue.candidate rweight rescue.fdr rescue
#>    <lgcl>        <lgcl>           <lgcl>   <num>      <num> <lgcl>
#> 1:  FALSE         FALSE            FALSE      NA         NA  FALSE
#> transforming to AF space...
```
