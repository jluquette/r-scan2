# Allele balance model modes

One switch for the allele balance model's fit and estimation options:

## Usage

``` r
abmodel_mode(
  mode = c("modern", "legacy-fast", "legacy"),
  method = NULL,
  likelihood = NULL,
  kernel = NULL,
  estimator = NULL
)
```

## Arguments

- mode:

  `"modern"`, `"legacy-fast"` or `"legacy"`.

- method:

  `"gradient_descent"` or `"grid_search"`; `NULL`: the mode's.

- likelihood:

  `"kalman"` or `"tiles"`; `NULL`: the mode's.

- kernel:

  One of
  [`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md);
  `NULL`: the mode's.

- estimator:

  `"kalman"` or `"per_site"`; `NULL`: the one the kernel implies
  (`"per_site"` for the Gaussian kernel, `"kalman"` for a Matern one),
  which for each mode's own kernel is the mode's estimator.

## Value

A list with elements `mode`, `method`, `likelihood`, `kernel` and
`estimator`.

## Details

|                 |                      |              |              |              |
|-----------------|----------------------|--------------|--------------|--------------|
| mode            | `method`             | `likelihood` | `kernel`     | `estimator`  |
| `"modern"`      | `"gradient_descent"` | `"kalman"`   | `"matern52"` | `"kalman"`   |
| `"legacy-fast"` | `"gradient_descent"` | `"tiles"`    | `"gaussian"` | `"per_site"` |
| `"legacy"`      | `"grid_search"`      | `"tiles"`    | `"gaussian"` | `"per_site"` |

`"legacy"` is SCAN2's original model and reproduces its output.
`"legacy-fast"` reaches the same or a higher likelihood than the grid
search in a fraction of the time. Any of the four options can be set
explicitly to override the mode. Invalid combinations are refused: the
Kalman likelihood and estimator need a Matern kernel, and the grid
search uses the tiles likelihood.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: gaussian process fitting:
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md),
[`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md),
[`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md),
[`abmodel_fit_gradient()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_gradient.md),
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md),
[`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md),
[`abmodel_logq()`](https://jluquette.github.io/r-scan2/reference/abmodel_logq.md),
[`abmodel_refine_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_refine_parameter_space.md),
[`abmodel_sample()`](https://jluquette.github.io/r-scan2/reference/abmodel_sample.md),
[`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md),
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md),
[`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md),
[`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)

## Examples

``` r
str(abmodel_mode("modern"))
#> List of 5
#>  $ mode      : chr "modern"
#>  $ method    : chr "gradient_descent"
#>  $ likelihood: chr "kalman"
#>  $ kernel    : chr "matern52"
#>  $ estimator : chr "kalman"
str(abmodel_mode("legacy", method="gradient_descent"))
#> List of 5
#>  $ mode      : chr "legacy"
#>  $ method    : chr "gradient_descent"
#>  $ likelihood: chr "tiles"
#>  $ kernel    : chr "gaussian"
#>  $ estimator : chr "per_site"
```
