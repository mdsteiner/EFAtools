# Bartlett's test of sphericity

This function tests whether a correlation matrix is significantly
different from an identity matrix (Bartlett, 1951). If the Bartlett's
test is not significant, the correlation matrix is not suitable for
factor analysis because the variables show too little covariance.

## Usage

``` r
efa_bartlett(
  x,
  n_obs = NA,
  use = c("pairwise.complete.obs", "all.obs", "complete.obs", "everything",
    "na.or.complete"),
  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
  ...
)
```

## Source

Bartlett, M. S. (1951). The effect of standardization on a Chi-square
approximation in factor analysis. Biometrika, 38, 337-344.

## Arguments

- x:

  data.frame or matrix. Raw data or a correlation matrix.

- n_obs:

  numeric. The number of observations. Give `n_obs` only if `x` is a
  correlation matrix. For raw data with missing values and pairwise
  deletion (see `use`), the number of rows is used. It is larger than
  the number of cases behind the correlations, so the test can be
  significant too often. A warning gives the numbers.

- use:

  character. The missing-data policy for raw data. Passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) for `"pearson"`,
  `"spearman"`, and `"kendall"`; for `"poly"` / `"tetra"` the same
  policies are applied to the raw data before the polychoric estimation,
  where `"all.obs"` and `"everything"` abort on a missing value instead
  of returning `NA` correlations. Default is `"pairwise.complete.obs"`.

- cor_method:

  character. Correlation computed from raw data: `"pearson"`,
  `"spearman"`, or `"kendall"` (passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html)), or `"poly"` /
  `"tetra"` for polychoric / tetrachoric correlations of ordinal /
  binary data (a two-step estimator). Default is `"pearson"`.

- ...:

  Only for the former argument name `N`, which still works. Any other
  argument is an error.

## Value

A list containing

- chisq:

  The chi square statistic, or `NA`, with a warning, if `n_obs` is too
  small for the Bartlett correction (i.e. \\N - 1 - (2p + 5)/6 \le 0\\).

- p_value:

  The p value of the chi square statistic, or `NA` when `chisq` is `NA`.

- df:

  The degrees of freedom for the chi square statistic.

- settings:

  A list of the settings used. `cor_method_used` is the correlation that
  the test used: `"pearson"` for polychoric and tetrachoric
  correlations, and `NA` if `x` is a correlation matrix.

## Details

Bartlett (1951) proposed this statistic to determine a correlation
matrix' suitability for factor analysis. The statistic is approximately
chi square distributed with \\df = \frac{p(p - 1)}{2}\\ and is given by

\$\$chi^2 = -log(det(R)) (N - 1 - (2 \* p + 5)/6)\$\$

where \\det(R)\\ is the determinant of the correlation matrix, \\N\\ is
the sample size, and \\p\\ is the number of variables.

This test requires multivariate normality. If this condition is not met,
the Kaiser-Meyer-Olkin criterion
([`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md))
can still be used.

With `cor_method = "poly"` or `"tetra"` and raw data, the test uses the
Pearson correlations of the data. The chi-square distribution is not
valid for polychoric correlations, because these vary more from sample
to sample. In a simulation with 10 independent items and 200 or 500
cases, the test of the polychoric correlations was significant in 21%
(five symmetric categories) to 100% (binary items) of the samples, but
the test of the Pearson correlations in 3 to 7%. The null hypothesis is
the same: under the normal model behind the polychoric correlations,
variables with a correlation of zero are independent, so their Pearson
correlation is also zero. If `x` is a matrix of polychoric correlations,
the function cannot know this. Do not use the test for such a matrix.

This function was heavily influenced by the
[`psych::cortest.bartlett()`](https://rdrr.io/pkg/psych/man/cortest.bartlett.html)
function from the psych package.

The `efa_bartlett` function can also be called together with the
([`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md))
function and with factor retention criteria in the
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
function.

## See also

[`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md)
for another measure to determine suitability for factor analysis.

[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
as a wrapper function for this function,
[`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md)
and several factor retention criteria.

Other factor analysis suitability:
[`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md),
[`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
[`print.efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_screen.md)

## Examples

``` r
# with raw data
efa_bartlett(DOSPERT_raw[, 1:12])
#> 
#> ✔ Bartlett's test of sphericity was significant at an alpha level of .05.
#> These data are probably suitable for factor analysis.
#> 
#> χ²(66) = 13171.26, p < .001

# with a correlation matrix (give `n_obs`)
efa_bartlett(test_models$baseline$cormat, n_obs = 500)
#> 
#> ✔ Bartlett's test of sphericity was significant at an alpha level of .05.
#> These data are probably suitable for factor analysis.
#> 
#> χ²(153) = 2173.28, p < .001
```
