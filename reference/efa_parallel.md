# Parallel analysis

Various methods for performing parallel analysis. This function uses
[future_lapply()](https://future.apply.futureverse.org/reference/future_lapply.html)
for which a parallel processing plan can be selected. To do so, register
a plan with
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
for example `future::plan(future::multisession, workers = 2)`; see
examples.

## Usage

``` r
efa_parallel(
  x = NULL,
  n_obs = NA,
  n_vars = NA,
  n_datasets = 1000,
  percent = 95,
  eigen_type = "PCA",
  use = c("pairwise.complete.obs", "all.obs", "complete.obs", "everything",
    "na.or.complete"),
  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
  decision_rule = c("crawford", "means", "percentile"),
  n_factors = 1,
  estimate_control = NULL,
  ...
)
```

## Source

Anderson, T. W. (2003). An introduction to multivariate statistical
analysis (3rd ed.). Wiley.

Braeken, J., & van Assen, M. A. (2017). An empirical Kaiser criterion.
Psychological Methods, 22, 450–466. https://doi.org/10.1037/met0000074

Crawford, A. V., Green, S. B., Levy, R., Lo, W. J., Scott, L., Svetina,
D., & Thompson, M. S. (2010). Evaluation of parallel analysis methods
for determining the number of factors. Educational and Psychological
Measurement, 70(6), 885-901.

Garrido, L. E., Abad, F. J., & Ponsoda, V. (2013). A new look at Horn's
parallel analysis with ordinal variables. Psychological Methods, 18(4),
454–474. https://doi.org/10.1037/a0030005

Glorfeld, L. W. (1995). An improvement on Horn's parallel analysis
methodology for selecting the correct number of factors to retain.
Educational and Psychological Measurement, 55(3), 377-393.

Horn, J. L. (1965). A rationale and test for the number of factors in
factor analysis. Psychometrika, 30(2), 179–185.
https://doi.org/10.1007/BF02289447

Timmerman, M. E., & Lorenzo-Seva, U. (2011). Dimensionality assessment
of ordered polytomous items with parallel analysis. Psychological
Methods, 16(2), 209–220. https://doi.org/10.1037/a0023353

## Arguments

- x:

  matrix or data.frame. The real data to compare the simulated
  eigenvalues against. Must not contain variables of classes other than
  numeric (or ordered factors with `"poly"` / `"tetra"`). Can be a
  correlation matrix or raw data.

- n_obs:

  numeric. The number of cases / observations to simulate. Only has to
  be specified if `x` is either a correlation matrix or `NULL`. If x
  contains raw data, `n_obs` is found from the dimensions of `x`. Must
  be larger than the number of variables. With missing values and
  pairwise deletion (see `use`), `n_obs` is larger than the number of
  cases behind the correlations, so the function can suggest too many
  factors. A warning gives the numbers. This does not apply to `"poly"`
  and `"tetra"` (see details).

- n_vars:

  numeric. The number of variables / indicators to simulate. Only has to
  be specified if `x` is left as `NULL` as otherwise the dimensions are
  taken from `x`.

- n_datasets:

  numeric. The number of reference correlation matrices to simulate.
  Must be at least 1. Default is 1000.

- percent:

  numeric. The percentile to take from the simulated eigenvalues for the
  rule `"percentile"` and for the plot. Default is 95. The rule
  `"crawford"` always uses the 95th percentile.

- eigen_type:

  character. On what the eigenvalues should be found: "SMC", "PCA", or
  "EFA". If using "SMC", the diagonal of the correlation matrix is
  replaced by the squared multiple correlations (SMCs) of the
  indicators. If using "PCA", the diagonal values of the correlation
  matrices are left to be 1. If using "EFA", eigenvalues are found on
  the correlation matrices with the final communalities of an EFA
  solution as diagonal. One or more of them; default is `"PCA"`. `"EFA"`
  fits an EFA to every simulated correlation matrix.

- use:

  character. Passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) for raw data.
  Default is `"pairwise.complete.obs"`.

- cor_method:

  character. Correlation computed from raw data: `"pearson"` (default),
  `"spearman"`, or `"kendall"` (passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html)), or `"poly"` /
  `"tetra"` for polychoric / tetrachoric correlations of ordinal /
  binary data. The reference data use the same correlation. `"poly"` and
  `"tetra"` need raw data, because their reference data are the observed
  data with permuted values (see details).

- decision_rule:

  character. Which rule to use to determine the number of factors to
  retain. `"crawford"` (default) uses the 95th percentile of the
  simulated eigenvalues for the first factor and their mean for the
  later factors (based on Crawford et al., 2010). `"means"` uses the
  mean, and `"percentile"` the percentile specified in `percent`, for
  all factors. All three rules retain the factors up to the first
  observed eigenvalue that fails to exceed its reference value; an
  eigenvalue further down the series that rises above its own reference
  again therefore adds no factor. See details for the differences.

- n_factors:

  numeric. Number of factors to extract if "EFA" is included in
  `eigen_type`. Default is 1.

- estimate_control:

  an
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  object with the estimation settings for the
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  fits (of both the real and the simulated data) when `"EFA"` is
  included in `eigen_type`. `NULL` (default) uses the
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  defaults. The fits are unrotated, so no rotation settings apply.

- ...:

  Additional arguments passed to
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).
  For example, `estimator`, to change the estimator (default is "PAF").
  PAF is more robust, but it will take longer compared to the other
  estimators available ("ML" and "ULS"). The estimation tuning knobs are
  not passed here; they live in `estimate_control`, and the
  standard-error arguments (`se`, `b_boot`, `ci`, `seed`) are not
  accepted because the fits are internal steps that keep only their
  eigenvalues. The former name `N` of `n_obs` still works.

## Value

An object of class `efa_retention` (see
[`print.efa_retention()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_retention.md)
and
[`plot.efa_retention()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_retention.md)
for the print and plot methods). Its main fields are:

- n_factors:

  A named numeric vector with the suggested number of factors for each
  requested eigenvalue type (`"PCA"`, `"SMC"`, and/or `"EFA"`). These
  are `NA` when no real data are supplied (i.e. only `n_obs` and
  `n_vars` are given). When every observed eigenvalue exceeds its
  reference value (no crossing is found), all `n_vars` components are
  retained and a warning is issued.

- results:

  A list with one record per eigenvalue type, each holding the observed
  eigenvalues (when real data were supplied) and the simulated reference
  values (means and percentiles) used for printing and plotting.

- settings:

  A list of the settings used.

## Details

Parallel analysis (Horn, 1965) compares the eigenvalues obtained from
the sample correlation matrix against those of null model correlation
matrices (i.e., with uncorrelated variables) of the same sample size.
This way, it accounts for the variation in eigenvalues introduced by
sampling error and thus eliminates the main problem inherent in the
Kaiser-Guttman criterion
([`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md)).

Parallel analysis is often argued to be one of the most accurate factor
retention criteria. However, for highly correlated factor structures it
has been shown to underestimate the correct number of factors. The
reason for this is that a null model (uncorrelated variables) is used as
reference. However, when factors are highly correlated, the first
eigenvalue will be much larger compared to the following ones, as later
eigenvalues are conditional on the earlier ones in the sequence and thus
the shared variance is already accounted in the first eigenvalue (e.g.,
Braeken & van Assen, 2017).

The mean is a lower reference value than the 95th percentile, so
`"means"` tends to retain more factors than the more conservative
`"percentile"` rule (Glorfeld, 1995). If the variables have no common
factor, `"means"` suggests one or more factors in about half of the
samples, but `"crawford"` in only about 5% (Crawford et al., 2010).
After the first factor, `"crawford"` is the same as `"means"`. The
disadvantage of `"crawford"` and `"percentile"` is that they can suggest
0 factors if the sample is small and the factors are weak, for example
with 100 cases and three variables with loadings of .3. `"means"` finds
such a factor more often.

For Pearson correlations, each simulated correlation matrix comes
directly from the sampling distribution of the correlations of `n_obs`
cases of uncorrelated normal variables (a Wishart matrix scaled to
correlations; Anderson, 2003, Sec. 7.2). Rank correlations
(`"spearman"`, `"kendall"`) need simulated raw data. With `"kendall"`
this is slow: 1000 datasets can take several minutes, and much longer
with many cases or variables. A smaller `n_datasets` helps.

For polychoric and tetrachoric correlations, the reference data are the
observed data with the values of each variable in a random order
(Garrido et al., 2013; Timmerman & Lorenzo-Seva, 2011). This removes the
associations but keeps the response distribution of each variable.
Missing values stay where they are, so with pairwise deletion each
reference correlation has as many cases as the observed one. The choice
between polychoric and Pearson correlations matters most for skewed
items. In a simulation with 2 to 5 categories and 200 to 1000 cases
(default settings), the suggested number of factors was correct in these
percentages of the samples, averaged over the numbers of cases and
categories, and loadings of .5 and .7:

- One factor, half of the items skewed in the opposite direction: 99%
  with polychoric and 78% with Pearson correlations, which often
  suggested too many factors.

- Three factors with correlations of .6, all items skewed in the same
  direction: 45% with polychoric and 63% with Pearson correlations. A
  wrong number was mostly too small.

- In the other conditions, these averages differed by 3 percentage
  points or less. For single combinations, mainly with very skewed
  binary items, the difference was much larger, in both directions.

With 500 cases and up to 5 categories, 1000 datasets take about 1 to 2
seconds with 12 variables and about 5 to 10 seconds with 40 variables.
It takes longer with more cases, more categories, missing values, or the
eigenvalue type `"EFA"`.

The reference eigenvalues are obtained by simulation, so the suggested
number of factors varies slightly from run to run. Call
[`base::set.seed()`](https://rdrr.io/r/base/Random.html) beforehand to
make a run reproducible; the result is then also independent of the
parallel plan set via
[`future::plan()`](https://future.futureverse.org/reference/plan.html).

`"PCA"` and `"SMC"` use the same simulated correlation matrices; `"EFA"`
draws its own. A draw without a result (for example, a singular matrix)
is replaced by a new one. If this fails repeatedly, the function stops
with an error. With polychoric or tetrachoric correlations and missing
values, a warning is given if more than 5% of the draws have no
correlation matrix, because the reference eigenvalues can then be wrong.

The `efa_parallel` function can also be called together with other
factor retention criteria in the
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
function.

## See also

[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
as a wrapper function for this and the other factor retention criteria.

Other factor retention criteria:
[`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md),
[`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md),
[`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
[`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md),
[`efa_map()`](https://mdsteiner.github.io/EFAtools/reference/efa_map.md),
[`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
[`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md),
[`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md)

## Examples

``` r
# \donttest{
# example with raw data with all eigen_types and PAF estimation
pa_paf <- efa_parallel(DOSPERT_raw[, 1:12], n_datasets = 100,
                       eigen_type = c("PCA", "SMC", "EFA"))

# example with correlation matrix with all eigen_types and ML estimation
pa_ml <- efa_parallel(test_models$case_11b$cormat, n_obs = 500, estimator = "ML",
                      n_datasets = 100, eigen_type = c("PCA", "SMC", "EFA"))

# example with ordinal data and polychoric correlations
pa_poly <- efa_parallel(GRiPS_raw, n_datasets = 100, cor_method = "poly")

# example without real data
pa_unreal <- efa_parallel(n_obs = 500, n_vars = 10, n_datasets = 100)
# }

# \donttest{
# for parallel computation. future::plan() returns the plan it replaces, so
# on.exit() puts the session back as it was -- also if the call fails.
pa_faster <- local({
  old_plan <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old_plan), add = TRUE)
  efa_parallel(test_models$case_11b$cormat, n_obs = 500, n_datasets = 100)
})
# }
```
