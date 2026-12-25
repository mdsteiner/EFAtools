# Empirical Kaiser criterion

The empirical Kaiser criterion incorporates random sampling variations
of the eigenvalues from the Kaiser-Guttman criterion
([`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md);
see Auerswald & Moshagen, 2019; Braeken & van Assen, 2017). The
implementation follows Braeken and van Assen (2017).

## Usage

``` r
efa_ekc(
  x,
  n_obs = NA,
  use = c("pairwise.complete.obs", "all.obs", "complete.obs", "everything",
    "na.or.complete"),
  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
  type = lifecycle::deprecated(),
  ...
)
```

## Source

Auerswald, M., & Moshagen, M. (2019). How to determine the number of
factors to retain in exploratory factor analysis: A comparison of
extraction methods under realistic conditions. Psychological Methods,
24(4), 468–491. https://doi.org/10.1037/met0000200

Braeken, J., & van Assen, M. A. (2017). An empirical Kaiser criterion.
Psychological Methods, 22, 450 – 466. https://doi.org/10.1037/met0000074

Zwick, W. R., & Velicer, W. F. (1986). Comparison of five rules for
determining the number of components to retain. Psychological Bulletin,
99, 432–442. https://doi.org/10.1037/0033-2909.99.3.432

## Arguments

- x:

  data.frame or matrix. Raw data or a correlation matrix.

- n_obs:

  numeric. The number of observations. Only needed if `x` is a
  correlation matrix. Must be larger than the number of variables. For
  raw data, it is the number of rows, or of complete rows if `use`
  removes the incomplete ones. With missing values and pairwise deletion
  (see `use`), the number of rows is larger than the number of cases
  behind the correlations, so the function can suggest too many factors.
  A warning gives the numbers.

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
  binary data (a two-step estimator). Default is `"pearson"`. Note that
  the EKC reference values rest on the Marchenko-Pastur law for the
  eigenvalues of a sample correlation matrix of independent variables,
  which assumes the sampling behaviour of product-moment correlations.
  With `"poly"` / `"tetra"`, the EKC can suggest too many factors and
  gives a warning (see the details of `efa_ekc()`). With `"kendall"`,
  the EKC can suggest too few factors and gives a warning, because
  Kendall's tau is closer to 0 and varies less from sample to sample
  than a Pearson correlation.

- type:

  **\[deprecated\]** Accepted and ignored. The reference values always
  follow Braeken and van Assen (2017). The `"AM2019"` reference values
  do not depend on the observed eigenvalues, so they do not apply the
  empirical correction that defines the criterion.

- ...:

  Only for the former argument name `N`, which still works. Any other
  argument is an error.

## Value

An object of class `efa_retention` (see
[`print.efa_retention()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_retention.md)
and
[`plot.efa_retention()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_retention.md)
for the print and plot methods). Its main fields are:

- n_factors:

  A numeric vector of length one, named `"BvA2017"`, with the suggested
  number of factors. The factors up to the first observed eigenvalue
  that fails to exceed its reference value are retained.

- results:

  A list with one record, holding the eigenvalues, the reference
  eigenvalues, and the retained solution used for printing and plotting.

- settings:

  A list with the settings used.

## Details

The Kaiser-Guttman criterion was defined with the intention that a
factor should only be extracted if it explains at least as much variance
as a single variable (see
[`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md)).
However, this only applies to population-level correlation matrices. Due
to sampling variation, the KGC strongly overestimates the number of
factors to retrieve (e.g., Zwick & Velicer, 1986). To account for this
and to introduce a factor retention method that performs well with small
number of indicators and correlated factors (cases where the performance
of parallel analysis, see
[`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
is known to deteriorate) Braeken and van Assen (2017) introduced the
empirical Kaiser criterion in which a series of reference eigenvalues is
created as a function of the variables-to-sample-size ratio and the
observed eigenvalues.

Braeken and van Assen (2017) showed that "(a) EKC performs about as well
as parallel analysis for data arising from the null, 1-factor, or
orthogonal factors model; and (b) clearly outperforms parallel analysis
for the specific case of oblique factors, particularly whenever factor
intercorrelation is moderate to high and the number of variables per
factor is small, which is characteristic of many applications these
days" (p.463-464).

Polychoric and tetrachoric correlations vary more from sample to sample
than Pearson correlations. The reference values are therefore too low
for them, and the EKC can suggest too many factors. The effect is large
with few categories, and larger if the items are also skewed. Some
results from simulations:

- No common factor, 15 items, 500 cases: the EKC correctly suggested 0
  factors in 0% of the samples for binary items with 15% of the answers
  in one category (7 factors on average), and in 85% for five symmetric
  categories. With Pearson correlations, it did so in 88% and 93%.

- Three factors (correlations of .3) with five items each: for such
  binary items, skewed in opposite directions, with loadings of .6 and
  300 cases, the EKC suggested 5.3 factors on average. For four skewed
  categories, loadings of .7, and 500 cases, it was always correct.

Thus, compare the EKC with
[`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
and
[`efa_map()`](https://mdsteiner.github.io/EFAtools/reference/efa_map.md)
for the same `cor_method`, and with
[`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md),
which uses Pearson correlations. With polychoric or tetrachoric
correlations,
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
runs these three by default for raw data, but not the EKC. They can
suggest too few factors, for example with moderate loadings, small
samples, or highly correlated factors. For highly correlated factors
(.6) and items with four or five categories, the EKC was correct more
often than parallel analysis in a simulation (83% and 67% of the
samples). Comparison data always suggest at least one factor. The EKC
with Pearson correlations is not a general solution. It can also suggest
too many factors if some items are skewed in one direction and others in
the opposite direction.

There is no warning if `x` is a correlation matrix, because `cor_method`
applies only to raw data. For a matrix of polychoric or tetrachoric
correlations, the EKC has the same problem.

## See also

[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
as a wrapper function for this and the other factor retention criteria.

Other factor retention criteria:
[`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md),
[`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
[`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md),
[`efa_map()`](https://mdsteiner.github.io/EFAtools/reference/efa_map.md),
[`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
[`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
[`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md),
[`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md)

## Examples

``` r
# with raw data
efa_ekc(DOSPERT_raw[, 1:12])
#> ── Empirical Kaiser Criterion ──────────────────────────────────────────────────
#> 
#> • Braeken & van Assen (2017): 3

# with a correlation matrix (give `n_obs`)
efa_ekc(test_models$baseline$cormat, n_obs = 500)
#> ── Empirical Kaiser Criterion ──────────────────────────────────────────────────
#> 
#> • Braeken & van Assen (2017): 3
```
