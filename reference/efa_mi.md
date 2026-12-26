# Exploratory factor analysis on multiple data imputations

Fits
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
to each of several imputed datasets, aligns the solutions, and pools the
estimates, standard errors, and model fit across the imputations.

## Usage

``` r
efa_mi(
  data_list,
  p = lifecycle::deprecated(),
  target_method = lifecycle::deprecated(),
  align_unrotated = c("signed_tucker_congruence", "none", "procrustes"),
  fit_pool_method = lifecycle::deprecated(),
  consensus_args = lifecycle::deprecated(),
  procrustes_args = list(),
  rmsea_ci_level = lifecycle::deprecated(),
  rmsr_upper = lifecycle::deprecated(),
  ...
)
```

## Arguments

- data_list:

  A list of two or more imputed datasets: data frames or matrices of raw
  data, or correlation matrices (see argument `x` of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)).
  Raw data must not contain missing values (also no SPSS user-missing
  values), except with `cor_method = "fiml"`. A `mids` object from mice
  gives its completed data sets.

- p:

  **\[deprecated\]** Use `ci` instead (through `...`), which is the
  confidence level, as in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).

- target_method, consensus_args:

  **\[deprecated\]** Ignored. The rotated solutions are always aligned
  to the medoid imputation.

- align_unrotated:

  How the unrotated solutions are aligned: `"signed_tucker_congruence"`
  (the default) matches them to the medoid imputation by factor order
  and sign, `"procrustes"` rotates them to the first imputation, and
  `"none"` does not align them. `"procrustes"` can be more accurate when
  the unrotated factors explain almost the same variance; `"none"` is
  correct only when all imputations give the same factor order and
  signs.

- fit_pool_method:

  **\[deprecated\]** Ignored. The chi-square is pooled with D4 for ML on
  Pearson correlations and with D2 otherwise.

- procrustes_args:

  A list of
  [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md)
  controls for the alignment of the rotated solutions, for example
  `oblique_maxit`.

- rmsea_ci_level:

  **\[deprecated\]** Ignored. The RMSEA interval is a 90% interval, as
  in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).

- rmsr_upper:

  **\[deprecated\]** Ignored.

- ...:

  Arguments to
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  for example `n_factors`, `estimator`, `rotation`, `se`, `n_obs`,
  `estimate_control`, and `rotate_control`. `ci` also sets the level of
  the pooled confidence intervals. `seed` seeds the whole call once, so
  the result is reproducible and each imputation draws different
  bootstrap samples. The former name `N` of `n_obs` still works.

## Value

A list of class `c("efa_mi", "EFA_POOLED", "efa", "EFA")`. It has the
slots of an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
solution, with pooled values, and these additional slots:

- fit_indices:

  The pooled fit indices. `pool_method` is the method that pooled the
  chi-square (`"D4"` or `"D2"`), and `NA` when no chi-square was pooled
  or with `se = "sandwich"`.

- MI:

  For each pooled family of estimates: the relative increase in variance
  (`RIV`), the fraction of missing information (`FMI`), and the degrees
  of freedom (`df`). `NULL` with `se = "sandwich"`.

- mi_diagnostics:

  The pooling of the model chi-square: the statistic `F`, its reference
  degrees of freedom `df1` and `df2`, `ARIV`, `FMI`, the mean
  per-imputation chi-square `chi_bar_naive`, the same values for the
  baseline model (suffix `_null`), and `m`. `chi_cfi` and `chi_null_cfi`
  are the pooled model and baseline chi-squares on the (N - 1) scale of
  RMSEA. `rmsea_averaged` is `TRUE` if RMSEA is the mean of the
  per-imputation values; `chi_cfi` and `chi_null_cfi` are then `NA`.
  `NULL` with `se = "sandwich"`.

- mi_admissibility:

  The imputations with Heywood cases (`heywood_imputations`, and
  `n_heywood_items` for each imputation), with an extraction that did
  not converge (`nonconverged`), and with more than one rotation optimum
  (`multiple_optima`; `NULL` when the fits do not record their optima),
  and the iterations of each extraction (`iter`). A pooled solution can
  be proper although some component fits are not.

- fits:

  The component
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solutions, in the order of `data_list`.

- alignment:

  The alignment of the rotated solutions: the medoid imputation
  (`anchor`), its rotated solution (`target`), the Procrustes rotations
  (`target_rotations`), the imputations without a valid rotation
  (`point_rotation_failures`), and whether all rotations `converged`.
  `NULL` without a rotation and with `se = "sandwich"`.

- mi_fit:

  With `se = "sandwich"` only: the fit to the pooled correlation matrix
  and asymptotic covariance.

- settings:

  The settings of the component fits, with `N` the mean N of the
  imputations, and `pooled`, `n_imputations`, `component_se` (the `se`
  of the component fits), `ci`, and `seed`. `se` is `"none"` if the
  standard errors could not be pooled.

As in
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
with a rotation the pooled unrotated loading standard errors can be `NA`
without a warning if an orientation is weakly determined. With the
default alignment, all of them are then `NA`.

## Details

Multiple imputation and full-information maximum likelihood
(`cor_method = "fiml"` in
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md))
both assume that the values are missing at random (MAR). FIML is one fit
and is the simpler choice when the factor model is the whole analysis.
Multiple imputation is more flexible: the imputation model can use
variables that are not in the factor model, and the same imputations can
be used for other analyses.

### Alignment

Factor solutions are unique only up to rotation, so `efa_mi()` puts them
into one orientation before it averages them. The reference is the
*medoid* imputation, whose unrotated solution is closest to those of all
the other imputations. Each rotated solution is aligned to the rotated
solution of the medoid by a Procrustes rotation (an oblique one for
oblique rotations, so that the factor correlations stay consistent). The
mean of the aligned solutions is then rotated once more with the
requested rotation, because it still has the rotation of the medoid,
with its sampling error. This rotation starts from the mean only. Thus,
if the rotation has more than one optimum, the pooled solution can be a
local optimum (see `mi_admissibility` in *Value*).

By default, the unrotated solutions are matched to that of the medoid by
factor order and sign (see `align_unrotated`). Their mean is then
rotated so that it satisfies the same identification constraint as the
unrotated solution of a single fit. Because the medoid is a property of
the set of imputations, the pooled solution does not depend on the order
of `data_list` (except with `align_unrotated = "procrustes"`, which
aligns the unrotated solutions to the first imputation).

### Pooling

The aligned estimates are averaged (see *Alignment*). The structure
matrix, the communalities, and the residuals come from the pooled
solution and the mean correlation matrix. The standard errors depend on
the `se` of the component fits:

- `"none"`: no standard errors.

- `"information"`: the analytic standard errors are pooled with
  Rubin's (1987) rules. For the rotated solution, the within-imputation
  variance is the squared standard error of the component fit, matched
  to the aligned solution by factor order.

- `"np-boot"`: the bootstrap standard errors are pooled with Rubin's
  rules. The bootstrap samples of each imputation are rotated as in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  and matched to the aligned solution by factor order and sign. Unless
  you give `b_boot`, each imputation draws 200 samples: the samples only
  estimate the within-imputation variance, which is then averaged over
  the imputations.

- `"sandwich"`: the two-stage MI2S method (Chung & Cai, 2019; Sriutaisuk
  et al., 2025). The correlation matrices and their asymptotic
  covariances are pooled, and one model is fitted to the pooled values.
  Use 20 or more imputations, and about 100 when much data are missing.

The confidence intervals are Wald intervals with Rubin's degrees of
freedom, at the level `ci`. If the `"information"` or `"np-boot"`
standard errors cannot be pooled, a warning tells you, the point
estimates are returned, and `settings$se` is `"none"`.

With `"information"` and `"np-boot"`, the intervals of `Phi` can be too
low, because oblique rotations underestimate the factor correlations
unless the sample is large (see *Standard errors* in
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)),
and missing data make this bias larger. In a simulation with factor
correlations of .40, 500 cases, and 25% missing values (oblimin), the
mean estimate was .36, and the 95% intervals contained the true value in
about 89% of the samples. With factor correlations of .70, they
contained it in only 50 to 60% of the samples.

### Model fit

For `estimator = "ML"` with Pearson correlations, the model chi-square
is pooled with D4 (Chan & Meng, 2022), as in lavaan.mi: the model is
fitted to the mean correlation matrix, and this statistic is corrected
for the variance between the imputations. The other estimators have no
likelihood, so their chi-square is pooled with D2 (Li et al., 1991),
which can be inaccurate when much information is missing. The p-value
comes from the reference F distribution of the pooling method. RMSEA
comes from the pooled chi-square, CFI and TLI are the means of the
per-imputation values, and SRMR comes from the pooled residuals. If the
component fits use `cor_method = "fiml"` or DWLS, RMSEA is also the mean
of the per-imputation values, without an interval. The mean CFI and TLI
are usually too low, because each imputed data set also has the random
variation of its imputations. In a simulation with ML and a correct
model (12 items, 3 factors, 300 cases, 8% missing values, 5
imputations), they were .98 and .96 on average, but above .99 for the
complete data and with `se = "sandwich"`. AIC, BIC, and ECVI are
descriptive values from the pooled chi-square; they are `NA` when the
component fits do not give them. With `se = "sandwich"`, all fit indices
come from the one fit to the pooled values. For polychoric, tetrachoric,
and Kendall correlations, the chi-square and the indices built on it are
`NA`, except with DWLS or `se = "sandwich"` (see *Fit indices* in
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)).

A warning that the component fits give is shown once, with the
imputations that gave it.

## References

Chan, K. W., & Meng, X.-L. (2022). Multiple improvements of multiple
imputation likelihood ratio tests. *Statistica Sinica*, 32(3),
1489-1514.

Chung, S., & Cai, L. (2019). Alternative multiple imputation inference
for categorical structural equation modeling. *Multivariate Behavioral
Research*, 54(3), 323-337.

Li, K. H., Meng, X.-L., Raghunathan, T. E., & Rubin, D. B. (1991).
Significance levels from repeated p-values with multiply-imputed data.
*Statistica Sinica*, 1(1), 65-92.

Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*.
Wiley.

Sriutaisuk, S., Liu, Y., Chung, S., Kim, H., & Gu, F. (2025). Evaluating
imputation-based fit statistics in structural equation modeling with
ordinal data: The MI2S approach. *Educational and Psychological
Measurement*, 85(1), 82-113.

## See also

Other factor analysis:
[`coef.efa()`](https://mdsteiner.github.io/EFAtools/reference/coef.efa.md),
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
[`plot.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_group.md),
[`print.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_group.md)

## Author

Andreas Soteriades, Markus Steiner

## Examples

``` r
# \donttest{
if (requireNamespace("mice", quietly = TRUE)) {
  # Make 10% of the values missing, then impute them five times.
  set.seed(1)
  dat <- GRiPS_raw
  dat[matrix(runif(prod(dim(dat))) < .1, nrow(dat))] <- NA
  imp <- mice::mice(dat, m = 5, printFlag = FALSE)

  mod <- efa_mi(imp, n_factors = 1, estimator = "ML", se = "information")
  print(mod)

  # Pooled standard errors and confidence intervals
  summary(mod)
}
#> 
#> Pooled EFA across 5 imputations performed with estimator = 'ML' and
#>   rotation = 'none' (N = 810).
#> 
#> ── Unrotated Loadings ──────────────────────────────────────────────────────────
#> 
#>             F1    h2    u2
#> fun        .787  .619  .381
#> friends    .843  .711  .289
#> enjoy      .875  .765  .235
#> hurt       .778  .606  .394
#> part       .811  .658  .342
#> commonly   .851  .724  .276
#> chances    .784  .614  .386
#> attracted  .844  .713  .287
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                 F1
#> SS loadings   5.409
#> Prop Tot Var   .676
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> D4-pooled χ²(20) = 45.92, p = .001
#> CFI (avg. over imputations): .99
#> TLI (avg. over imputations): .98
#> RMSEA [90% CI]: .04 [.02; .06]
#> SRMR: .02
#> 
#> Pooled EFA across 5 imputations performed with estimator = 'ML' and
#>   rotation = 'none' (N = 810).
#> 
#> ── Pooled Model Diagnostics ────────────────────────────────────────────────────
#> 
#> N: 810
#> Imputations: 5
#> Chi-square pooling: D4
#> Heywood cases: 0
#> 
#> ── Unrotated Loadings ──────────────────────────────────────────────────────────
#> 
#>             F1    h2    u2
#> fun        .787  .619  .381
#> friends    .843  .711  .289
#> enjoy      .875  .765  .235
#> hurt       .778  .606  .394
#> part       .811  .658  .342
#> commonly   .851  .724  .276
#> chances    .784  .614  .386
#> attracted  .844  .713  .287
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── 95% Wald/MI CIs for salient unrotated loadings ──────────────────────────────
#> 
#> Variable   Factor  est    lower  upper
#> fun        F1       .787   .757   .816
#> friends    F1       .843   .808   .878
#> enjoy      F1       .875   .855   .895
#> hurt       F1       .778   .746   .811
#> part       F1       .811   .780   .843
#> commonly   F1       .851   .828   .874
#> chances    F1       .784   .751   .816
#> attracted  F1       .844   .818   .870
#> 
#> ── Simple Structure Diagnostics ────────────────────────────────────────────────
#> 
#> All items have a salient loading (|loading| >= .300) and no cross-loading
#> (|loading| >= .300), all primary-loading gaps are at least .200, and all
#> factors have at least 3 salient indicators.
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                 F1
#> SS loadings   5.409
#> Prop Tot Var   .676
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> D4-pooled χ²(20) = 45.92, p = .001
#> CFI (avg. over imputations): .99
#> TLI (avg. over imputations): .98
#> RMSEA [90% CI]: .04 [.02; .06]
#> SRMR: .02
#> AIC: 5.92
#> BIC: -88.02
#> ECVI: 0.10
#> Note: the p of the pooled χ² uses the reference F(20, 684.2).
#> 
#> Note: Wald CIs from the expected information matrix, Rubin-pooled across
#> imputations (Rubin's 1987 degrees of freedom).
#> 
#> ── MI Uncertainty Summary ──────────────────────────────────────────────────────
#> 
#> Largest available FMI: .520
#> Median available FMI: .169
#> Largest available RIV: 1.082
#> Median available RIV: .203
#> 
#> ── Residual Diagnostics ────────────────────────────────────────────────────────
#> 
#> Residual cutoff: |r| > .100
#> Number of large residuals: 0
#> Largest absolute residual: .045
#> 
#> No absolute residuals > .100 occurred.
#> 
#> Inspect the residual matrix for details (e.g., with residuals()).
# }
```
