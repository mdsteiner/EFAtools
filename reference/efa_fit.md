# Exploratory factor analysis (EFA)

This function does an EFA with `PAF`, `ML`, `ULS`/`MINRES`, or `DWLS`
estimation, by default followed by an oblimin rotation. Estimation and
rotation are controlled through the control objects built by
[`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
and
[`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).
The default settings (`type = "EFAtools"`) are recommended; the settings
of SPSS and psych are also available.

## Usage

``` r
efa_fit(
  x,
  n_factors,
  n_obs = NA,
  estimator = c("PAF", "ML", "ULS", "MINRES", "DWLS"),
  rotation = c("oblimin", "none", "varimax", "equamax", "quartimax", "geominT",
    "bentlerT", "bifactorT", "promax", "quartimin", "simplimax", "bentlerQ", "geominQ",
    "bifactorQ"),
  se = c("none", "information", "sandwich", "np-boot"),
  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra", "fiml"),
  use = c("pairwise.complete.obs", "all.obs", "complete.obs", "everything",
    "na.or.complete"),
  estimate_control = NULL,
  rotate_control = NULL,
  b_boot = 1000,
  ci = 0.95,
  seed = NULL,
  ...
)
```

## Source

Grieder, S., & Steiner, M. D. (2022). Algorithmic jingle jungle: A
comparison of implementations of principal axis factoring and promax
rotation in R and SPSS. Behavior Research Methods, 54, 54–74. doi:
10.3758/s13428-021-01581-x

Hendrickson, A. E., & White, P. O. (1964). Promax: A quick method for
rotation to oblique simple structure. British Journal of Statistical
Psychology, 17 , 65–70. doi: 10.1111/j.2044-8317.1964.tb00244.x

Lorenzo-Seva, U., Timmerman, M. E., & Kiers, H. A. L. (2011). The Hull
Method for Selecting the Number of Common Factors, Multivariate
Behavioral Research, 46, 340-364, doi: 10.1080/00273171.2011.564527

Kaiser, H. F. (1958). The varimax criterion for analytic rotation in
factor analysis. Psychometrika, 23, 187–200. doi: 10.1007/BF02289233

Lawley, D. N., & Maxwell, A. E. (1971). Factor analysis as a statistical
method (2nd ed.). Butterworths.

Cudeck, R. (1989). Analysis of correlation matrices using covariance
structure models. Psychological Bulletin, 105, 317–327. doi:
10.1037/0033-2909.105.2.317

Olkin, I., & Siotani, M. (1976). Asymptotic distribution of functions of
a correlation matrix. In S. Ikeda (Ed.), Essays in probability and
statistics (pp. 235–251). Shinko Tsusho.

Jennrich, R. I. (1973). Standard errors for obliquely rotated factor
loadings. Psychometrika, 38, 593–604. doi: 10.1007/BF02291497

Zhang, G., & Preacher, K. J. (2015). Factor rotation and standard errors
in exploratory factor analysis. Journal of Educational and Behavioral
Statistics, 40, 579–603. doi: 10.3102/1076998615606098

Browne, M. W. (1984). Asymptotically distribution-free methods for the
analysis of covariance structures. British Journal of Mathematical and
Statistical Psychology, 37, 62–83. doi:
10.1111/j.2044-8317.1984.tb00789.x

Satorra, A., & Bentler, P. M. (1994). Corrections to test statistics and
standard errors in covariance structure analysis. In A. von Eye & C. C.
Clogg (Eds.), Latent variables analysis: Applications for developmental
research (pp. 399–419). Sage.

Asparouhov, T., & Muthén, B. (2010). Simple second order chi-square
correction. Mplus Technical Appendix.

Muthén, B., du Toit, S. H. C., & Spisic, D. (1997). Robust inference
using weighted least squares and quadratic estimating equations in
latent variable modeling with categorical and continuous outcomes.
Unpublished manuscript.

Yuan, K.-H., & Bentler, P. M. (2000). Three likelihood-based methods for
mean and covariance structure analysis with nonnormal missing data.
Sociological Methodology, 30, 165–200. doi: 10.1111/0081-1750.00078

Yuan, K.-H., Marshall, L. L., & Bentler, P. M. (2002). A unified
approach to exploratory factor analysis with missing data, nonnormal
data, and in the presence of outliers. Psychometrika, 67, 95–121. doi:
10.1007/BF02294711

Savalei, V., & Bentler, P. M. (2009). A two-stage approach to missing
data: Theory and application to auxiliary variables. Structural Equation
Modeling, 16, 477–497. doi: 10.1080/10705510903008238

Little, R. J. A., & Rubin, D. B. (2002). Statistical analysis with
missing data (2nd ed.). Wiley.

White, H. (1982). Maximum likelihood estimation of misspecified models.
Econometrica, 50, 1–25. doi: 10.2307/1912526

Yuan, K.-H., & Hayashi, K. (2006). Standard errors in covariance
structure models: Asymptotics versus bootstrap. British Journal of
Mathematical and Statistical Psychology, 59, 397–417. doi:
10.1348/000711005X85896

Bartlett, M. S. (1951). The effect of standardization on a Chi-square
approximation in factor analysis. Biometrika, 38, 337–344.

Bentler, P. M. (1990). Comparative fit indexes in structural models.
Psychological Bulletin, 107, 238–246. doi: 10.1037/0033-2909.107.2.238

Tucker, L. R., & Lewis, C. (1973). A reliability coefficient for maximum
likelihood factor analysis. Psychometrika, 38, 1–10. doi:
10.1007/BF02291170

Browne, M. W., & Cudeck, R. (1989). Single sample cross-validation
indices for covariance structures. Multivariate Behavioral Research, 24,
445–455. doi: 10.1207/s15327906mbr2404_4

Browne, M. W., & Cudeck, R. (1992). Alternative ways of assessing model
fit. Sociological Methods & Research, 21, 230–258. doi:
10.1177/0049124192021002005

Bentler, P. M. (1995). EQS structural equations program manual.
Multivariate Software.

Jöreskog, K. G., & van Thillo, M. (1971). New rapid algorithms for
factor analysis by unweighted least squares, generalized least squares
and maximum likelihood (Research Memorandum RM-71-5). Educational
Testing Service.

Marsh, H. W. (1998). Pairwise deletion for missing data in structural
equation models: Nonpositive definite matrices, parameter estimates,
goodness of fit, and adjusted sample sizes. Structural Equation
Modeling, 5, 22–36. doi: 10.1080/10705519809540087

Yuan, K.-H., Hayashi, K., & Yanagihara, H. (2007). A class of population
covariance matrices in the bootstrap approach to covariance structure
analysis. Multivariate Behavioral Research, 42, 261–281. doi:
10.1080/00273170701360662

Zhang, X., & Savalei, V. (2016). Bootstrapping confidence intervals for
fit indexes in structural equation modeling. Structural Equation
Modeling, 23, 392–408. doi: 10.1080/10705511.2015.1118692

Brosseau-Liard, P. E., Savalei, V., & Li, L. (2012). An investigation of
the sample performance of two nonnormality corrections for RMSEA.
Multivariate Behavioral Research, 47, 904–930. doi:
10.1080/00273171.2012.715252

Brosseau-Liard, P. E., & Savalei, V. (2014). Adjusting incremental fit
indices for nonnormality. Multivariate Behavioral Research, 49, 460–470.
doi: 10.1080/00273171.2014.933697

Savalei, V. (2018). On the computation of the RMSEA and CFI from the
mean-and-variance corrected test statistic with nonnormal data in SEM.
Multivariate Behavioral Research, 53, 419–429. doi:
10.1080/00273171.2018.1455142

Savalei, V. (2021). Improving fit indices in structural equation
modeling with categorical data. Multivariate Behavioral Research, 56,
390–407. doi: 10.1080/00273171.2020.1717922

## Arguments

- x:

  data.frame or matrix. Dataframe or matrix of raw data or matrix with
  correlations. If raw data is entered, the correlation matrix is found
  from the data. SPSS user-missing values (from
  `haven::read_sav(user_na = TRUE)`) are taken as missing values.

- n_factors:

  numeric. Number of factors to extract. Must be at least 1 and smaller
  than the number of variables (the common factor model is not
  identified otherwise). Use
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  to decide on a value.

- n_obs:

  numeric. The number of observations. Give `n_obs` only if `x` is a
  correlation matrix. Without `n_obs`, the chi-square-based fit indices
  are not available, with a warning; the same applies to a positive
  `n_obs` that is very small relative to the number of variables. With
  raw data, `n_obs` is found from the data:

  - the number of rows under the default pairwise deletion (`use`), with
    a warning if values are missing, because each correlation then rests
    on fewer cases, so the chi-square is too large and the standard
    errors are too small (Marsh, 1998);

  - the number of complete cases under listwise deletion, and whenever
    an asymptotic covariance is needed (`estimator = "DWLS"` or
    `se = "sandwich"`, except under `cor_method = "fiml"`);

  - the number of rows with at least one observed value under
    `cor_method = "fiml"`.

- estimator:

  character. The estimator used to fit the EFA: "PAF" (principal axis
  factoring), "ML" (maximum likelihood), "ULS" (unweighted least
  squares; "MINRES" is an accepted alias returning identical results),
  or "DWLS" (diagonally weighted least squares, for ordinal data). See
  the *Estimators* section in Details for their properties and data
  requirements. Lower-case versions (e.g., "paf") are also accepted.

- rotation:

  character. An oblique rotation ("oblimin", the default, "promax",
  "quartimin", "simplimax", "bentlerQ", "geominQ", or "bifactorQ"), an
  orthogonal rotation ("varimax", "equamax", "quartimax", "geominT",
  "bentlerT", or "bifactorT"), or no rotation ("none"). A single factor
  cannot be rotated, so with `n_factors = 1` the default is "none". See
  the *Rotations* section in Details for their properties and known
  issues.

- se:

  character. Whether and how to compute standard errors (and matching
  confidence intervals): "none" (default), "information" (analytic
  standard errors from the expected Fisher information of the ML
  solution), "sandwich" (robust standard errors from raw data, which
  stay reliable under non-normality or a misspecified estimator weight),
  or "np-boot" (non-parametric bootstrap). The methods differ in their
  assumptions, their data requirements, and which estimator, rotation,
  and `cor_method` combinations they support; see the *Standard errors*
  section in Details.

- cor_method:

  character. How the correlation is computed from raw data: `"pearson"`,
  `"spearman"`, or `"kendall"` (passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html)); `"poly"` /
  `"tetra"` for polychoric / tetrachoric correlations of ordinal /
  binary data; or `"fiml"` for a two-stage full-information
  maximum-likelihood correlation from raw data with missing values. See
  the *Correlation methods* section in Details for their properties and
  the combinations they support. Default is "pearson".

- use:

  character. Passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) if raw data is
  given as input. Default is "pairwise.complete.obs". It is ignored when
  `cor_method = "fiml"` (which handles the missingness itself, so every
  case contributes), and it is overridden to listwise deletion whenever
  an asymptotic covariance is required (the "DWLS" estimator, or
  `se = "sandwich"`), because the covariance must describe the same
  cases as the correlation matrix.

- estimate_control:

  a control object from
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  bundling the estimation control arguments: the `type` preset; the
  principal-axis-factoring iteration settings `init_comm`, `criterion`,
  `criterion_type`, `max_iter`, and `abs_eigen`; and the
  maximum-likelihood `start_method`. Defaults to
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md),
  which uses the `"EFAtools"` type. See
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).

- rotate_control:

  a control object from
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  bundling the rotation control arguments: the `type` preset; Kaiser
  `normalize`; the convergence `precision`; the factor `order_type`; the
  varimax/promax settings `varimax_type` and `p_type`; the
  simplimax/promax `k`; `random_starts`; and the rotation-engine
  arguments `gam` (oblimin), `delta` (geomin), and `maxit`. Defaults to
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md),
  which uses the `"EFAtools"` type. The estimation and rotation presets
  are independent. See
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  for details.

- b_boot:

  numeric. The number of bootstrap samples to draw. Default is 1000.
  Must be at least 2, the smallest number from which a standard error is
  defined. Under `cor_method = "fiml"` each bootstrap sample re-runs the
  EM moment estimation, so a smaller value may be advisable.

- ci:

  numeric. The level of the confidence intervals: the bootstrap
  intervals under `se = "np-boot"`, and the analytic Wald intervals
  under `se = "information"` and `se = "sandwich"`, the corrected
  two-stage intervals of `cor_method = "fiml"` included. Must be greater
  than 0 and smaller than 1. Default is .95 for 95% CIs.

- seed:

  numeric. An optional seed for the random-number generator.

- ...:

  **\[deprecated\]** The rotation-engine arguments that the selected
  rotation reads (`gam` for oblimin, `delta` for geomin, `maxit` for the
  criterion rotations). Give them to
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  instead. Any other argument is an error. The former name `N` of
  `n_obs` still works.

## Value

A list of class `c("efa", "EFA")` containing (a subset of) the
following:

- orig_R:

  Original correlation matrix.

- item_moments:

  A matrix with the columns `mean` and `sd`: the mean and the standard
  deviation of each variable, over the cases that the correlations use
  (with `cor_method = "fiml"`, from the EM algorithm). Only for raw
  data.
  [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
  standardizes the data with them. With polychoric or tetrachoric
  correlations, the columns `min` and `max` give the lowest and the
  highest category code in the data.

- item_sd:

  The standard deviations in `item_moments`. Only for raw data with
  `cor_method = "fiml"`, or with `cor_method = "pearson"` and no
  pairwise deletion of missing values (pairwise correlations do not have
  one set of cases).
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  uses them for the reliability of the sum of the raw scores.

- h2_init:

  Initial communality estimates from PAF.

- h2:

  Final communality estimates from the unrotated solution.

- orig_eigen:

  Eigen values of the original correlation matrix.

- init_eigen:

  Initial eigenvalues, obtained from the correlation matrix with the
  initial communality estimates as diagonal in PAF.

- final_eigen:

  Eigenvalues obtained from the correlation matrix with the final
  communality estimates as diagonal.

- iter:

  For PAF, the number of iterations until convergence. For ML, ULS, and
  DWLS, the number of objective-function evaluations used by the
  optimiser (not the number of optimiser iterations).

- convergence:

  Integer convergence code (0 = converged), using the codes of
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html). For ML and ULS
  it is the code from the bounded optimiser; for DWLS the fit runs a
  bounded warm start followed by an unconstrained polish, and the
  reported code is from the final polish. For PAF it is 1 if the maximum
  number of iterations was reached without meeting the convergence
  criterion and 0 otherwise. A non-zero code is also reported with a
  warning.

- heywood:

  A named integer vector of the variables with a Heywood (improper) case
  in the unrotated solution; empty if there are none. A variable is
  flagged if its communality is 1 or more or, for ML and ULS, if its
  estimated uniqueness is at its lower bound (0.005). Without this
  bound, the uniqueness would usually be 0.005 or less, and it is often
  negative. With the bound, the communality stays just below 1 for ML,
  but it can be slightly above 1 for ULS. The printed uniqueness `u2` is
  `1 - h2`, which comes from the loadings, so it can be less than 0.005,
  and negative for ULS. An oblique pattern coefficient above 1 alone is
  not a Heywood case.

- unrot_loadings:

  Loading matrix containing the final unrotated loadings.

- vars_accounted:

  Matrix of explained variances and sums of squared loadings. Based on
  the unrotated loadings. Its rows are `"SS loadings"` and
  `"Prop Tot Var"`, followed by `"Cum Prop Tot Var"`, `"Prop Comm Var"`,
  and `"Cum Prop Comm Var"`; those last three are omitted for a
  single-factor solution, where they would only repeat the two above
  them. So code that indexes a row by name (for example
  `["Prop Comm Var", ]`) must allow for the two-row form at
  `n_factors = 1`.

- fit_indices:

  A named list of fit indices computed from the unrotated loadings (see
  *Fit indices* in Details): the model Chi Square (`chi`, with `p_chi`
  and `df`), `CFI`, `TLI`, `RMSEA` with its 90% confidence interval
  (`RMSEA_LB`, `RMSEA_UB`), `AIC`, `BIC`, `ECVI`, `RMSR`, `SRMR`, `CAF`,
  and the independence-model baseline `chi_null`, `df_null`, and
  `p_null` (CFI and TLI come from them only on the unscaled paths).
  Whenever the Chi Square is scaled, `chi` is
  `chi_scaling * chi_unscaled + chi_shift`. `chi_unscaled` is the
  statistic before the correction: for ML, \\N\\ times the
  maximum-likelihood discrepancy (without the Bartlett correction); for
  the other estimators, \\N\\ times the weighted sum of the squared
  residual correlations. lavaan gives `1 / chi_scaling` as its scaling
  factor. The list then also has `chi_scaled_type`, the mean-adjusted
  `chi_mean_adjusted`, and the mean-and-variance-adjusted `chi_mean_var`
  with its df `df_mean_var`. The list also carries `Fm`, the estimator's
  own objective value at the solution – on its own scale, not the
  discrepancy the Chi Square is built from.

- model_implied_R:

  The model implied correlation matrix.

- residuals:

  Residual correlations, i.e., orig_R - model_implied_R

- standardized_residuals:

  Residual correlations standardized by their bootstrap standard errors.
  Only returned, if `se = "np-boot"`.

- rot_loadings:

  Loading matrix containing the final rotated loadings. For an oblique
  rotation this is the pattern matrix – each variable's unique
  contribution from each factor, with the other factors partialled out –
  and is the matrix normally interpreted (see *Rotations*).

- Phi:

  The factor intercorrelations (only for oblique rotations).

- Structure:

  The structure matrix `rot_loadings %*% Phi`, holding the plain
  variable-factor correlations, which are inflated by the factor
  intercorrelations (only for oblique rotations).

- rotmat:

  The rotation matrix. The rotated loadings are recovered from the
  unrotated loadings as `unrot_loadings %*% rotmat` for orthogonal
  rotations and for promax, and as `unrot_loadings %*% t(solve(rotmat))`
  for the other oblique rotations.

- vars_accounted_rot:

  Matrix of explained variances and sums of squared loadings. Based on
  rotated loadings and, for oblique rotations, the factor
  intercorrelations. Same rows as `vars_accounted`; it is returned only
  when a rotation was actually applied, which never happens for a
  single-factor solution, so it always has the five-row form.

- settings:

  A list of the settings used, including `seed` (`NULL` when none was
  supplied), `input_type` (`"raw"` or `"correlation"`, what `x` was),
  and `cor_method_used` (the correlation method that actually ran,
  `NA_character_` for a correlation-matrix input, which consumes none).
  `cor_method` keeps the requested value whether or not it was used. For
  the criterion rotations fitted by gradient projection it additionally
  carries `rotation_diagnostics`, a list summarising the multi-start
  run:

  - `converged`: whether the start whose solution is returned reached
    the convergence tolerance (reported separately from the counts below
    because the returned solution is the one with the lowest criterion
    value, which need not be a converged one).

  - `n_starts_total`: the `random_starts` random starts plus the
    rational start.

  - `n_optimized`: how many of those starts were optimized; equal to
    `n_starts_total`.

  - `n_converged`: how many optimized starts reached the convergence
    tolerance.

  - `n_distinct_minima`: how many distinct local optima those converged
    starts found; more than one means the criterion is multimodal on
    these data.

  - `criterion_spread`: the range of the criterion values they attained.

  - `criterion_best`: the criterion value of the returned solution.

  When `normalize = TRUE`, `criterion_best` and `criterion_spread` are
  evaluated on the Kaiser-normalized loadings the criterion is optimized
  on, not on the returned `rot_loadings`, so they are not directly
  comparable to a criterion recomputed from the returned loadings.

- fiml:

  Diagnostics of the FIML correlation's EM estimation, present only for
  `cor_method = "fiml"`: whether it `converged` before `fiml_max_iter`,
  how many iterations it took (`iter`), the number of distinct
  missingness patterns (`n_patterns`), and the number of cases used
  (`n`, the reported `N`). A `converged` of `FALSE` means the analysed
  correlation is the EM's last iterate, not the true FIML estimate; this
  is flagged in the printed output. Set `fiml_max_iter` and `fiml_tol`
  through
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).

- SE:

  A named list of standard error matrices, returned only when `se` is
  not `"none"` (see *Standard errors* in Details for what each method
  assumes and when a component comes back `NA`). For `se = "np-boot"`:
  bootstrap SDs of the loadings (rotated too, if a rotation was
  applied), the residuals, and, where available, RMSEA, CFI, and TLI
  (`fit_indices`, from the transformed cases), plus – for oblique
  rotations – `Phi` and the structure coefficients; `valid_replicates`
  (and, when rotated, `valid_target_rotations`) records how many
  bootstrap replicates each of those is based on (for `fit_indices`,
  count the rows of `replicates$fit_indices` without `NA`). For
  `se = "information"` and `se = "sandwich"`: Wald-type SEs for the
  loadings, the uniquenesses, and the communalities – identical to each
  other, since communality is just `1 - uniqueness` – plus `Phi` and the
  structure coefficients for oblique rotations. `"sandwich"` stays valid
  under non-normality; `"information"` assumes the model is correctly
  specified.

- CI:

  A named list of confidence intervals of width `ci`, matching the
  components of `SE`: normal intervals (estimate +/- z \* SE), but
  percentile intervals for the residuals and the fit indices of
  `se = "np-boot"`. A normal interval is not limited to the range from
  -1 to 1. Only returned if `se` is not `"none"`. See *Standard errors*
  in Details for when the bootstrap gives `fit_indices`.

- replicates:

  A named list of raw bootstrap replicate arrays – the matched loadings,
  `Phi`, structure coefficients, residuals, and RMSEA, CFI, and TLI
  behind `SE` and `CI` – with one replicate per array's last dimension
  (first dimension for `fit_indices`). Failed replicates are left `NA`.
  Populated only for `se = "np-boot"`; `NULL` otherwise.

- vcov_unrot_loadings:

  The full unrotated-loading covariance matrix behind
  `SE$unrot_loadings`: a `p * n_factors` by `p * n_factors` matrix in
  column-major `vec(Lambda)` order, with rows and columns labelled
  `"<variable>_<factor>"`. Populated for `se = "information"` and
  `se = "sandwich"` – always the unrotated block, even when a rotation
  is applied – and `NA`-filled if the analytic covariance is unreliable
  (a Heywood case or a singular information matrix); `NULL` for
  `se = "np-boot"` and `se = "none"`. It can be populated even when
  `SE$unrot_loadings` is `NA`: a weakly determined rotational
  orientation invalidates only the marginal SEs of the factors
  concerned, not the underlying covariance.

## Details

### Estimators

- **PAF** (principal axis factoring) iterates the communalities and
  makes no distributional assumption. This makes it robust and a good
  general-purpose default. A converged PAF solution is a stationary
  point of the ULS criterion (Jöreskog & van Thillo, 1971). The default
  convergence criterion uses the change in the sum of the communalities,
  so PAF can stop early. Its solution and fit indices can then differ
  from ULS (e.g., in the second decimal of the CFI). To prevent this,
  use ULS or set a smaller `criterion` in
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).

- **ML** (maximum likelihood) assumes multivariate normality. Except
  under `cor_method = "fiml"`, it is the only estimator with
  `se = "information"`. It is the most prone to Heywood (improper)
  cases. `start_method` sets its starting values. ML can stop at a local
  minimum although `convergence` is 0, mostly if `n_factors` is too
  large. To check this, run
  [`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) with
  `covmat = fit$orig_R`, the same number of factors, and
  `control = list(nstart = 50)`, and compare its `criteria["objective"]`
  with `fit$fit_indices$Fm`. If its value is smaller, look at its
  uniquenesses: the better solution is often a Heywood case (a
  uniqueness of 0.005). Then consider fewer factors.

- **ULS** (unweighted least squares; "MINRES" is an alias) minimizes the
  sum of squared correlation residuals. It makes no normality
  assumption.

- **DWLS** (diagonally weighted least squares) is the recommended
  estimator for ordinal data. It weights each correlation residual by
  the inverse asymptotic variance of the polychoric correlation (Muthén,
  du Toit, & Spisic, 1997). It needs raw data with `cor_method = "poly"`
  or `"tetra"`, and it uses the listwise-complete cases.

### Correlation methods

`cor_method` applies to raw data only.

- **"pearson"** (default), **"spearman"**, and **"kendall"** go to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). A rank correlation
  is analyzed on its own scale, not converted to the Pearson scale;
  Kendall's tau gives the most attenuated loadings and no test of fit.
  For ordinal items, use `"poly"` / `"tetra"`.

- **"poly"** / **"tetra"** estimate polychoric / tetrachoric
  correlations of ordinal / binary data with a two-step estimator,
  assuming bivariate-normal latent variables. Their asymptotic
  covariance, which the DWLS weights and the sandwich statistic use,
  relies on large samples: with small samples and rare categories,
  interpret the weights and standard errors with caution or collapse
  rare categories. Each variable pair is a separate optimization, so the
  time grows quadratically with the number of variables;
  `se = "np-boot"` repeats it for each replicate. For a test of fit, use
  DWLS or `se = "sandwich"`. If one variable of a pair has the same
  value in all cases with values on both (for example, if a question was
  asked only after one of the answers to another question), the data do
  not determine the correlation, and the function stops with an error.

- **"fiml"** is a two-stage full-information maximum-likelihood
  correlation for raw data with missing values. An EM algorithm
  estimates the saturated mean and covariance, assuming the data are
  missing at random (Yuan, Marshall, & Bentler, 2002; Little & Rubin,
  2002), and the standardized covariance is analyzed. `use` is ignored,
  and DWLS is not available. For a comparison with multiple imputation
  ([`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)),
  see
  [`vignette("Ordinal_and_missing_data", package = "EFAtools")`](https://mdsteiner.github.io/EFAtools/articles/Ordinal_and_missing_data.md).

### Rotations

Orthogonal rotations keep the factors uncorrelated. Oblique rotations
let them correlate and return the pattern matrix `rot_loadings` (the
unique contribution of each factor, which is what you interpret), the
structure matrix `Structure = rot_loadings %*% Phi` (the variable-factor
correlations), and the factor intercorrelations `Phi`. Oblique rotations
are usually more realistic for psychological constructs, so the default,
oblimin, is oblique: if `Phi` is near zero, the solution is practically
the orthogonal one, but an orthogonal rotation of correlated factors
distorts the pattern.

- Orthogonal: **varimax** (column simplicity; the most widely used),
  **quartimax** (row simplicity; tends to a general factor), **equamax**
  (a Crawford-Ferguson compromise of the two), **geominT** (a
  geometric-mean criterion that tolerates cross-loadings; a smaller
  `delta` gives a sparser solution but sharper local minima),
  **bentlerT** (Bentler's invariant pattern simplicity), and
  **bifactorT** (Jennrich-Bentler bifactor: a general factor plus group
  factors).

- Oblique: **oblimin** (quartimin at the default `gam = 0`; a larger
  `gam` allows more strongly correlated factors and can cause factor
  collapse, so inspect `Phi`), **promax** (a varimax solution raised to
  a power, set by `k` and `p_type`, is the target of an oblique fit),
  **quartimin** (row simplicity), **simplimax** (drives the `k` smallest
  loadings toward zero), **bentlerQ**, **geominQ**, and **bifactorQ**.

- With bifactorT and bifactorQ, the first factor (F1) is the general
  factor. This is so also if a group factor has a larger sum of squared
  loadings. The two rotations need `n_factors >= 3`. With two factors
  the criterion is identically zero, so the unrotated loadings are
  returned with a warning.

All rotations except varimax and promax use gradient projection. Each of
the `random_starts` random starts is fully optimized, and the solution
with the lowest criterion value is returned, so the run time increases
with `random_starts`. simplimax and geominQ are the most multimodal:
give them more starts (several hundred for simplimax). The starts come
from the random-number generator, so pass `seed` (or call
[`base::set.seed()`](https://rdrr.io/r/base/Random.html)) for a
reproducible fit.

### Standard errors

Standard errors and confidence intervals cover the unrotated and rotated
loadings and, for oblique rotations, `Phi` and the structure
coefficients. The analytic methods also cover the uniquenesses and
communalities; the bootstrap also covers the residuals and RMSEA, CFI,
and TLI.

- **"none"** (default): no standard errors.

- **"information"**: analytic standard errors from the expected (Fisher)
  information of the ML solution. It needs `cor_method = "pearson"` with
  `estimator = "ML"`, where a correlation matrix with `n_obs` is
  sufficient, or `cor_method = "fiml"` (see below). The rotated standard
  errors propagate the unrotated covariance through the rotation
  (Jennrich, 1973). They assume multivariate normality and a correct
  model; under heavy tails or misfit they can be too small.

- **"sandwich"**: robust standard errors from raw data, valid under
  non-normality and a misspecified estimator weight (Browne, 1984;
  Satorra & Bentler, 1994). It needs `cor_method = "poly"` or `"tetra"`
  with ML, ULS, or DWLS, `cor_method = "pearson"` with ML or ULS, or
  `cor_method = "fiml"` (see below). By default, the outer part of the
  sandwich is the observed information (the Hessian of the discrepancy
  function). Thus, for ML and ULS the standard errors also stay valid
  when the model does not fit exactly (White, 1982; Yuan & Hayashi,
  2006). For the expected information, use
  `estimate_control(sandwich_bread = "expected")`. The sandwich also
  gives a scaled chi-square: `chi` is the scaled-and-shifted statistic
  (see `chi_scaled_type`), `chi_mean_adjusted` the mean-adjusted one.
  Except under `"fiml"`, it uses the listwise-complete cases, so `N`,
  the correlation matrix, and the estimate come from the complete cases
  whatever `use` is.

- **"np-boot"**: a non-parametric case bootstrap. It needs raw data and
  works with every estimator, rotation, and `cor_method`, but it is the
  slowest method. Each replicate is rotated with the requested rotation
  (with at most five random starts, plus one start near the sample
  solution), and its factors are matched to the sample solution. The
  loadings, `Phi`, and the structure coefficients get normal intervals
  (estimate +/- z \* SE), because their percentile intervals can miss
  the true value. The residuals and the fit indices get percentile
  intervals. The replicates are fitted in the `future` framework;
  register a plan with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  to run them in parallel. With `seed`, the result is the same for any
  number of workers. Each resample gets the checks and smoothing of the
  sample, and a resample whose matrix the sample analysis would refuse
  (singular, or not positive definite under `type = "SPSS"`) is dropped;
  `SE$valid_replicates` gives the number used. Under `type = "SPSS"`
  with poly/tetra or pairwise deletion, many resamples can be dropped
  and the standard errors can be too small. Under `"fiml"` each resample
  re-runs the EM, so a smaller `b_boot` may be advisable.

  The intervals of RMSEA, CFI, and TLI come from a second, unrotated set
  of fits on cases transformed so that their misfit equals the estimated
  population misfit (Yuan, Hayashi, & Yanagihara, 2007). In simulations
  with normal data (Zhang & Savalei, 2016), they had good coverage; use
  them with caution if CFI is below about .76 or RMSEA is above about
  .10. They need `cor_method = "pearson"`, no missing values in the
  analysed cases, and df \> 0; otherwise CFI and TLI print without an
  interval. The print method shows the analytic RMSEA interval; the
  bootstrap one is in `CI$fit_indices`. The other fit indices get no
  interval (SRMR had poor coverage).

Oblique rotations underestimate the factor correlations unless the
sample is large, and all these methods then give intervals of `Phi` that
are too low. The bias is largest for high factor correlations. In a
simulation with three factors that correlate .70 (18 variables,
oblimin), the mean estimate was .62 with 500 cases and .66 with 1000
cases, and the 95% sandwich intervals contained the true value in only
62% and 74% of the samples (bootstrap with 500 cases: 56%). With
simplimax, the bootstrap intervals of `Phi` can be too narrow also for
moderate factor correlations.

The analytic methods are not available for PAF (use ULS, which gives
practically the same solution as a converged PAF without Heywood cases)
or with promax or simplimax (use `"np-boot"`). Under
`cor_method = "fiml"`, `"information"` and `"sandwich"` both need ML or
ULS, and both return corrected two-stage sandwich standard errors on all
cases with an observed value (Yuan & Bentler, 2000; Savalei & Bentler,
2009), with the same outer part as `"sandwich"`.

The orientation of two or more unrotated factors can be unclear for the
sample size, e.g., if these factors have almost the same strength. Then
their analytic unrotated loading standard errors are `NA`. Without a
rotation, a warning (class `efa_se_unreliable`) tells you this. With a
rotation, there is no warning, because the rotated solution does not
depend on that orientation. No other quantity depends on it. The same
rule applies to `"np-boot"`, with the covariance of the bootstrap
replicates; the bootstrap does not make these standard errors reliable.
For loading-level uncertainty, apply a rotation. At a Heywood case the
whole analytic `SE`/`CI` block is `NA` with a warning; a scaled
chi-square is still reported. To compare standard errors with other
programs, see
[`vignette("Migrating_to_efa", package = "EFAtools")`](https://mdsteiner.github.io/EFAtools/articles/Migrating_to_efa.md).

### Fit indices

For ML, ULS, and PAF (exceptions below), `efa_fit()` returns the model
chi-square with df and p-value, CFI (Bentler, 1990), TLI (also NNFI;
Tucker & Lewis, 1973), RMSEA with its 90% interval (Browne & Cudeck,
1992), AIC, BIC, ECVI (Browne & Cudeck, 1989), RMSR, SRMR (Bentler,
1995), and CAF (Lorenzo-Seva, Timmerman, & Kiers, 2011), plus the
baseline `chi_null`, `df_null` (\\p(p - 1)/2\\ for \\p\\ variables), and
`p_null`. On the unscaled paths `chi_null` is Bartlett's test of
sphericity; a scaled or FIML chi-square has its own baseline.

The model chi-square is the Bartlett-corrected ML discrepancy (as in
[`stats::factanal()`](https://rdrr.io/r/stats/factanal.html)); for ULS
and PAF it is evaluated at the fitted solution, and its chi-square
distribution is an approximation. AIC and BIC can be negative. On the
unscaled paths CFI, TLI, and RMSEA use the uncorrected \\(N - 1)\\
scale. The print method shows the chi-square, CFI, TLI, RMSEA, and SRMR;
[`summary()`](https://rdrr.io/r/base/summary.html) adds AIC, BIC, and
ECVI, which are only useful to compare models. CAF is returned for
[`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md)
but not printed: a correct model gives a CAF near 0.5 (the KMO of
residuals that hold only sampling noise), so read it as a relative
measure. RMSR and SRMR are `NA` if a residual is unavailable; CAF is
`NA` where that KMO is undefined.

- **Polychoric, tetrachoric, and Kendall correlations** have no valid
  normal-theory chi-square, because their sampling variances are not
  those of Pearson correlations. In a simulation (10 items, N = 500),
  the test rejected a correct model in 100% (tetrachoric), 33%
  (polychoric, five categories), and 0% (Kendall) of the samples, not in
  5%. Thus, with PAF, ML, or ULS and without `se = "sandwich"`, the
  chi-square and the indices built on it are `NA` with a warning (class
  `efa_scaled_chisq_unavailable`). For polychoric and tetrachoric
  correlations, use DWLS, or ML or ULS with `se = "sandwich"`.
  `efa_fit()` does not know how a correlation matrix in `x` was
  calculated: if you give such a matrix with `n_obs`, do not interpret
  the chi-square and these indices.

- **DWLS** returns a scaled chi-square (Browne, 1984) and robust CFI,
  TLI, and RMSEA (see below), with or without `se = "sandwich"`. A fit
  with many variables takes longer and needs more memory (for 90
  variables and 1000 cases, about 20 seconds and 1 GB of memory).

- **`cor_method = "fiml"`** returns two-stage corrected statistics
  (Yuan, Marshall, & Bentler, 2002). If the correction is degenerate
  (typically a small sample, many missing values, or near-collinear
  variables), an uncorrected statistic replaces it with a warning and
  prints as `uncorrected`; read its p-value and the indices from it as
  indicative only.

With a scaled chi-square (`se = "sandwich"`, DWLS, or
`cor_method = "fiml"`), CFI, TLI, and RMSEA are robust indices
(Brosseau-Liard, Savalei, & Li, 2012; Brosseau-Liard & Savalei, 2014).
For every estimator, they use \\N\\ times the ML discrepancy at the
fitted solution, minus its expected value under the model (Savalei,
2021), so they estimate the population values also for non-normal data.
RMSEA uses \\N\\, not \\N - 1\\; its interval follows Savalei (2018).
These indices are not the scaled indices of Mplus or the `.scaled`
indices of lavaan. They are `NA` if the analysed or the model-implied
correlation matrix is not positive definite. With a scaled chi-square,
AIC, BIC, and ECVI are `NA` (see `fit_indices` in Value). If
`se = "sandwich"` or DWLS cannot form the scaled chi-square (e.g., an
unusable covariance of the correlations), the chi-square and the indices
built on it are `NA` with a warning, except under `cor_method = "fiml"`
(see above). The normal-theory statistic is not a substitute: it is
valid only for multivariate normal data. The chi-square and the fit
indices are `NA`, each with a warning, when `n_obs` is not given, when
df \< 0, or when `n_obs` is too small for the small-sample correction.
RMSR, SRMR, CAF, and df are still returned, but below zero df a
near-zero residual comes from over-parameterization, not close fit. A
model with df = 0 has no test of fit, so the print method shows only
SRMR and df; with `se = "sandwich"` (except under `"fiml"`) and for
polychoric, tetrachoric, and Kendall correlations, its chi-square block
is `NA`.

For how these statistics compare with those of psych, lavaan, and Mplus,
see
[`vignette("Migrating_to_efa", package = "EFAtools")`](https://mdsteiner.github.io/EFAtools/articles/Migrating_to_efa.md).

## See also

[`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
and
[`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
for the estimation and rotation tuning knobs.
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
for choosing `n_factors`, and
[`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md),
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md),
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
and
[`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
for working with the fitted solution.

Other factor analysis:
[`coef.efa()`](https://mdsteiner.github.io/EFAtools/reference/coef.efa.md),
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
[`plot.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_group.md),
[`print.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_group.md)

## Examples

``` r

# Principal axis factoring with oblimin rotation (the defaults), from raw data
mod_paf <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3)
mod_paf
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'oblimin' (N = 3123).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .020   .528   .109  .325  .675
#> ethR_2   .074   .494   .029  .291  .709
#> ethR_3   .016   .745  -.004  .564  .436
#> ethR_4  -.059   .585  -.017  .312  .688
#> ethR_5   .009   .517   .000  .271  .729
#> ethR_6  -.015   .628  -.076  .375  .625
#> finR_1   .844   .007  -.004  .715  .285
#> finR_2  -.070  -.055   .700  .447  .553
#> finR_3   .857  -.002  -.003  .731  .269
#> finR_4   .067   .063   .737  .613  .387
#> finR_5   .877  -.002   .010  .775  .225
#> finR_6   .060   .036   .744  .607  .393
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .448  1.000
#> F3   .403   .198  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.276  2.114  1.637
#> Prop Tot Var        .190   .176   .136
#> Cum Prop Tot Var    .190   .366   .502
#> Prop Comm Var       .378   .351   .272
#> Cum Prop Comm Var   .378   .728  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(33) = 88.02, p < .001
#> CFI: 1.00
#> TLI: .99
#> RMSEA [90% CI]: .02 [.02; .03]
#> SRMR: .01
summary(mod_paf)
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'oblimin' (N = 3123).
#> 
#> ── Model Diagnostics ───────────────────────────────────────────────────────────
#> 
#> N: 3123
#> Rotation local optima: 1 distinct from 101 starts
#> Heywood cases: 0
#> Factor intercorrelations > .85: none
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .020   .528   .109  .325  .675
#> ethR_2   .074   .494   .029  .291  .709
#> ethR_3   .016   .745  -.004  .564  .436
#> ethR_4  -.059   .585  -.017  .312  .688
#> ethR_5   .009   .517   .000  .271  .729
#> ethR_6  -.015   .628  -.076  .375  .625
#> finR_1   .844   .007  -.004  .715  .285
#> finR_2  -.070  -.055   .700  .447  .553
#> finR_3   .857  -.002  -.003  .731  .269
#> finR_4   .067   .063   .737  .613  .387
#> finR_5   .877  -.002   .010  .775  .225
#> finR_6   .060   .036   .744  .607  .393
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .448  1.000
#> F3   .403   .198  1.000
#> 
#> ── Structure Matrix ────────────────────────────────────────────────────────────
#> 
#>          F1    F2    F3
#> ethR_1  .301  .558  .221
#> ethR_2  .307  .533  .157
#> ethR_3  .348  .751  .150
#> ethR_4  .196  .555  .075
#> ethR_5  .240  .521  .105
#> ethR_6  .237  .607  .043
#> finR_1  .846  .385  .338
#> finR_2  .187  .052  .661
#> finR_3  .855  .381  .342
#> finR_4  .392  .238  .776
#> finR_5  .880  .393  .363
#> finR_6  .376  .210  .775
#> 
#> ── Simple Structure Diagnostics ────────────────────────────────────────────────
#> 
#> All items have a salient loading (|loading| >= .300) and no cross-loading
#> (|loading| >= .300), all primary-loading gaps are at least .200, and all
#> factors have at least 3 salient indicators.
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.276  2.114  1.637
#> Prop Tot Var        .190   .176   .136
#> Cum Prop Tot Var    .190   .366   .502
#> Prop Comm Var       .378   .351   .272
#> Cum Prop Comm Var   .378   .728  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(33) = 88.02, p < .001
#> CFI: 1.00
#> TLI: .99
#> RMSEA [90% CI]: .02 [.02; .03]
#> SRMR: .01
#> AIC: 22.02
#> BIC: -177.51
#> ECVI: 0.06
#> 
#> ── Residual Diagnostics ────────────────────────────────────────────────────────
#> 
#> Residual cutoff: |r| > .100
#> Number of large residuals: 0
#> Largest absolute residual: .027
#> 
#> No absolute residuals > .100 occurred.
#> 
#> Inspect the residual matrix for details (e.g., with residuals()).

# From a correlation matrix (give `n_obs`): ML estimation with promax rotation
mod_ml <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                  estimator = "ML", rotation = "promax")
mod_ml
#> 
#> EFA performed with estimator = 'ML' and rotation = 'promax' (N = 500).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>        F1     F2     F3    h2    u2
#> V1   -.051   .030   .624  .373  .627
#> V2    .001   .077   .470  .274  .726
#> V3    .064   .064   .441  .280  .720
#> V4    .101  -.008   .551  .379  .621
#> V5    .157  -.008   .429  .290  .710
#> V6   -.070  -.053   .709  .402  .598
#> V7    .005   .532   .089  .355  .645
#> V8   -.015   .573   .037  .345  .655
#> V9    .035   .545   .008  .328  .672
#> V10  -.031   .676  -.063  .385  .615
#> V11   .019   .353   .231  .296  .704
#> V12   .023   .663  -.026  .437  .563
#> V13   .620   .088  -.076  .397  .603
#> V14   .547  -.066   .086  .320  .680
#> V15   .559   .133  -.073  .363  .637
#> V16   .557  -.052   .091  .345  .655
#> V17   .663  -.046  -.018  .390  .610
#> V18   .556   .002   .049  .349  .651
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .619  1.000
#> F3   .647   .631  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.204  2.079  2.025
#> Prop Tot Var        .122   .115   .112
#> Cum Prop Tot Var    .122   .238   .350
#> Prop Comm Var       .349   .330   .321
#> Cum Prop Comm Var   .349   .679  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(102) = 123.75, p = .070
#> CFI: .99
#> TLI: .98
#> RMSEA [90% CI]: .02 [.00; .03]
#> SRMR: .03

# Tuning knobs are supplied through the control objects. Here the settings of SPSS 27 are
# used for the estimation and rotation, with the maximum PAF iterations raised.
mod_spss <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                    rotation = "promax",
                    estimate_control = estimate_control(type = "SPSS", max_iter = 500),
                    rotate_control = rotate_control(type = "SPSS"))
mod_spss
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>        F1     F2     F3    h2    u2
#> V1   -.048   .035   .613  .367  .633
#> V2   -.001   .067   .482  .277  .723
#> V3    .060   .056   .453  .283  .717
#> V4    .101  -.009   .551  .378  .622
#> V5    .157  -.018   .438  .293  .707
#> V6   -.072  -.049   .704  .399  .601
#> V7    .001   .533   .093  .357  .643
#> V8   -.016   .581   .030  .349  .651
#> V9    .038   .550  -.001  .330  .670
#> V10  -.021   .674  -.071  .383  .617
#> V11   .015   .356   .232  .297  .703
#> V12   .020   .651  -.010  .432  .568
#> V13   .614   .086  -.067  .394  .606
#> V14   .548  -.068   .088  .322  .678
#> V15   .561   .128  -.070  .363  .637
#> V16   .555  -.050   .091  .344  .656
#> V17   .664  -.037  -.027  .390  .610
#> V18   .555   .004   .050  .350  .650
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .617  1.000
#> F3   .648   .632  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.199  2.074  2.034
#> Prop Tot Var        .122   .115   .113
#> Cum Prop Tot Var    .122   .237   .350
#> Prop Comm Var       .349   .329   .323
#> Cum Prop Comm Var   .349   .677  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(102) = 123.92, p = .069
#> CFI: .99
#> TLI: .98
#> RMSEA [90% CI]: .02 [.00; .03]
#> SRMR: .02

# Analytic (expected-information) standard errors of an ML fit
ML_info <- efa_fit(DOSPERT_raw, n_factors = 6, estimator = "ML", se = "information")
ML_info
#> 
#> EFA performed with estimator = 'ML' and rotation = 'oblimin' (N = 3123).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3     F4     F5     F6    h2    u2
#> ethR_1   .042   .456  -.009   .007   .100   .127  .317  .683
#> ethR_2   .091   .488   .015   .051   .044   .034  .318  .682
#> ethR_3   .040   .631   .067  -.171   .036   .066  .520  .480
#> ethR_4  -.032   .577  -.020  -.019  -.004   .024  .319  .681
#> ethR_5   .012   .461   .109  -.082   .046   .012  .281  .719
#> ethR_6   .017   .637   .030   .044  -.033  -.054  .392  .608
#> finR_1   .853  -.029  -.014  -.017   .008   .016  .719  .281
#> finR_2  -.055  -.026  -.015   .051  -.070   .705  .462  .538
#> finR_3   .868  -.016   .006   .022  -.025   .003  .730  .270
#> finR_4   .067   .071  -.012  -.068  -.009   .756  .612  .388
#> finR_5   .890  -.001   .007   .017  -.059   .024  .775  .225
#> finR_6   .067   .036  -.016   .048   .032   .735  .613  .387
#> heaR_1   .123   .289   .054   .081   .210  -.032  .264  .736
#> heaR_2   .065   .278  -.005   .116   .266  -.033  .253  .747
#> heaR_3   .056   .170  -.026  -.041   .432   .000  .295  .705
#> heaR_4   .112   .125  -.017  -.073   .439  -.015  .301  .699
#> heaR_5  -.019   .146  -.050   .067   .397  -.018  .215  .785
#> heaR_6   .029   .187   .035   .089   .431   .047  .361  .639
#> recR_1  -.031  -.181   .160   .159   .421   .065  .299  .701
#> recR_2   .110  -.082   .243  -.153   .477   .091  .450  .550
#> recR_3   .031  -.116   .337  -.038   .451   .098  .470  .530
#> recR_4  -.008   .086   .974   .042  -.114  -.017  .874  .126
#> recR_5   .040   .102   .839  -.005  -.023  -.030  .718  .282
#> recR_6   .042  -.033   .508   .045   .169   .116  .452  .548
#> socR_1  -.057  -.019  -.023   .654  -.060  -.030  .427  .573
#> socR_2   .040   .080  -.002   .700   .013   .022  .500  .500
#> socR_3   .019  -.121  -.036   .620  -.036  -.015  .401  .599
#> socR_4   .035   .002   .028   .639   .005  -.005  .412  .588
#> socR_5  -.041   .036   .087   .367   .047   .049  .174  .826
#> socR_6   .017  -.012  -.015   .522   .025   .043  .287  .713
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3     F4     F5     F6
#> F1  1.000
#> F2   .413  1.000
#> F3   .252   .125  1.000
#> F4  -.059  -.079   .107  1.000
#> F5   .356   .447   .453   .175  1.000
#> F6   .386   .119   .354   .196   .247  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3     F4     F5     F6
#> SS loadings        2.527  2.396  2.345  2.277  1.871  1.797
#> Prop Tot Var        .084   .080   .078   .076   .062   .060
#> Cum Prop Tot Var    .084   .164   .242   .318   .381   .440
#> Prop Comm Var       .191   .181   .177   .172   .142   .136
#> Cum Prop Comm Var   .191   .373   .550   .722   .864  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(270) = 2432.68, p < .001
#> CFI: .93
#> TLI: .89
#> RMSEA [90% CI]: .05 [.05; .05]
#> SRMR: .03
summary(ML_info)
#> 
#> EFA performed with estimator = 'ML' and rotation = 'oblimin' (N = 3123).
#> 
#> ── Model Diagnostics ───────────────────────────────────────────────────────────
#> 
#> N: 3123
#> Rotation local optima: 1 distinct from 101 starts
#> Heywood cases: 0
#> Factor intercorrelations > .85: none
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3     F4     F5     F6    h2    u2
#> ethR_1   .042   .456  -.009   .007   .100   .127  .317  .683
#> ethR_2   .091   .488   .015   .051   .044   .034  .318  .682
#> ethR_3   .040   .631   .067  -.171   .036   .066  .520  .480
#> ethR_4  -.032   .577  -.020  -.019  -.004   .024  .319  .681
#> ethR_5   .012   .461   .109  -.082   .046   .012  .281  .719
#> ethR_6   .017   .637   .030   .044  -.033  -.054  .392  .608
#> finR_1   .853  -.029  -.014  -.017   .008   .016  .719  .281
#> finR_2  -.055  -.026  -.015   .051  -.070   .705  .462  .538
#> finR_3   .868  -.016   .006   .022  -.025   .003  .730  .270
#> finR_4   .067   .071  -.012  -.068  -.009   .756  .612  .388
#> finR_5   .890  -.001   .007   .017  -.059   .024  .775  .225
#> finR_6   .067   .036  -.016   .048   .032   .735  .613  .387
#> heaR_1   .123   .289   .054   .081   .210  -.032  .264  .736
#> heaR_2   .065   .278  -.005   .116   .266  -.033  .253  .747
#> heaR_3   .056   .170  -.026  -.041   .432   .000  .295  .705
#> heaR_4   .112   .125  -.017  -.073   .439  -.015  .301  .699
#> heaR_5  -.019   .146  -.050   .067   .397  -.018  .215  .785
#> heaR_6   .029   .187   .035   .089   .431   .047  .361  .639
#> recR_1  -.031  -.181   .160   .159   .421   .065  .299  .701
#> recR_2   .110  -.082   .243  -.153   .477   .091  .450  .550
#> recR_3   .031  -.116   .337  -.038   .451   .098  .470  .530
#> recR_4  -.008   .086   .974   .042  -.114  -.017  .874  .126
#> recR_5   .040   .102   .839  -.005  -.023  -.030  .718  .282
#> recR_6   .042  -.033   .508   .045   .169   .116  .452  .548
#> socR_1  -.057  -.019  -.023   .654  -.060  -.030  .427  .573
#> socR_2   .040   .080  -.002   .700   .013   .022  .500  .500
#> socR_3   .019  -.121  -.036   .620  -.036  -.015  .401  .599
#> socR_4   .035   .002   .028   .639   .005  -.005  .412  .588
#> socR_5  -.041   .036   .087   .367   .047   .049  .174  .826
#> socR_6   .017  -.012  -.015   .522   .025   .043  .287  .713
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── 95% Wald CIs (expected information) for salient rotated loadings ────────────
#> 
#> Variable  Factor  est    lower  upper
#> finR_1    F1       .853   .831   .874
#> finR_3    F1       .868   .847   .889
#> finR_5    F1       .890   .869   .911
#> ethR_1    F2       .456   .410   .502
#> ethR_2    F2       .488   .444   .532
#> ethR_3    F2       .631   .591   .671
#> ethR_4    F2       .577   .537   .616
#> ethR_5    F2       .461   .417   .506
#> ethR_6    F2       .637   .599   .676
#> recR_3    F3       .337   .292   .382
#> recR_4    F3       .974   .946  1.002
#> recR_5    F3       .839   .810   .868
#> recR_6    F3       .508   .471   .545
#> socR_1    F4       .654   .624   .683
#> socR_2    F4       .700   .672   .728
#> socR_3    F4       .620   .590   .651
#> socR_4    F4       .639   .610   .668
#> socR_5    F4       .367   .329   .404
#> socR_6    F4       .522   .489   .555
#> heaR_3    F5       .432   .375   .489
#> heaR_4    F5       .439   .384   .493
#> heaR_5    F5       .397   .340   .455
#> heaR_6    F5       .431   .373   .489
#> recR_1    F5       .421   .369   .473
#> recR_2    F5       .477   .424   .530
#> recR_3    F5       .451   .395   .506
#> finR_2    F6       .705   .673   .736
#> finR_4    F6       .756   .724   .788
#> finR_6    F6       .735   .703   .767
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3     F4     F5     F6
#> F1  1.000
#> F2   .413  1.000
#> F3   .252   .125  1.000
#> F4  -.059  -.079   .107  1.000
#> F5   .356   .447   .453   .175  1.000
#> F6   .386   .119   .354   .196   .247  1.000
#> 
#> ── 95% Wald CIs (expected information) for factor intercorrelations ────────────
#> 
#> Factors   est    lower  upper
#> F1 ~~ F2   .413   .377   .448
#> F1 ~~ F3   .252   .212   .292
#> F1 ~~ F4  -.059  -.098  -.020
#> F1 ~~ F5   .356   .319   .392
#> F1 ~~ F6   .386   .346   .425
#> F2 ~~ F3   .125   .083   .167
#> F2 ~~ F4  -.079  -.116  -.042
#> F2 ~~ F5   .447   .417   .477
#> F2 ~~ F6   .119   .078   .160
#> F3 ~~ F4   .107   .071   .142
#> F3 ~~ F5   .453   .420   .485
#> F3 ~~ F6   .354   .319   .390
#> F4 ~~ F5   .175   .141   .209
#> F4 ~~ F6   .196   .158   .235
#> F5 ~~ F6   .247   .208   .286
#> 
#> ── Structure Matrix ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3     F4    F5    F6
#> ethR_1   .312   .531   .150   .010  .347  .221
#> ethR_2   .321   .547   .136   .023  .318  .153
#> ethR_3   .365   .693   .177  -.197  .348  .155
#> ethR_4   .210   .564   .049  -.061  .236  .068
#> ethR_5   .256   .508   .186  -.097  .294  .105
#> ethR_6   .252   .623   .084  -.020  .266  .040
#> finR_1   .847   .328   .204  -.062  .293  .335
#> finR_2   .174  -.002   .191   .181  .075  .668
#> finR_3   .854   .330   .215  -.031  .284  .337
#> finR_4   .386   .188   .270   .068  .216  .771
#> finR_5   .879   .342   .215  -.040  .269  .359
#> finR_6   .369   .160   .285   .189  .254  .776
#> heaR_1   .314   .430   .213   .087  .413  .137
#> heaR_2   .253   .409   .168   .130  .423  .112
#> heaR_3   .276   .386   .201   .016  .509  .132
#> heaR_4   .314   .369   .213  -.018  .510  .132
#> heaR_5   .159   .302   .144   .117  .440  .085
#> heaR_6   .281   .394   .287   .161  .568  .217
#> recR_1   .100   .009   .360   .278  .445  .223
#> recR_2   .351   .230   .493  -.026  .585  .298
#> recR_3   .269   .155   .565   .104  .580  .320
#> recR_4   .223   .148   .929   .117  .365  .315
#> recR_5   .273   .209   .840   .064  .407  .288
#> recR_6   .259   .134   .637   .151  .436  .359
#> socR_1  -.142  -.128  -.008   .640  .008  .051
#> socR_2   .044   .049   .106   .698  .190  .187
#> socR_3  -.095  -.184  -.002   .616  .005  .078
#> socR_4   .005  -.029   .106   .640  .142  .145
#> socR_5   .010   .027   .159   .394  .164  .152
#> socR_6   .003  -.032   .070   .533  .121  .152
#> 
#> ── Simple Structure Diagnostics ────────────────────────────────────────────────
#> 
#> Items with no salient loading, |loading| >= .300:
#> • heaR_1
#> • heaR_2
#> 
#> Items with cross-loadings, |loading| >= .300 on multiple factors:
#> • recR_3: F5 = .451, F3 = .337
#> 
#> Items with primary-loading gap < .200:
#> • recR_3: F5 = .451, F3 = .337
#> 
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3     F4     F5     F6
#> SS loadings        2.527  2.396  2.345  2.277  1.871  1.797
#> Prop Tot Var        .084   .080   .078   .076   .062   .060
#> Cum Prop Tot Var    .084   .164   .242   .318   .381   .440
#> Prop Comm Var       .191   .181   .177   .172   .142   .136
#> Cum Prop Comm Var   .191   .373   .550   .722   .864  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(270) = 2432.68, p < .001
#> CFI: .93
#> TLI: .89
#> RMSEA [90% CI]: .05 [.05; .05]
#> SRMR: .03
#> AIC: 1892.68
#> BIC: 260.12
#> ECVI: 0.90
#> 
#> ── Residual Diagnostics ────────────────────────────────────────────────────────
#> 
#> Residual cutoff: |r| > .100
#> Number of large residuals: 4
#> Largest absolute residual: .205
#> 
#> Largest residuals:
#> • socR_5 ~~ socR_6: .205
#> • heaR_3 ~~ heaR_4: .203
#> • heaR_1 ~~ heaR_2: .145
#> • socR_2 ~~ socR_4: .117
#> 
#> Inspect the residual matrix for details (e.g., with residuals()).

# \donttest{
# Robust (sandwich) standard errors and a scaled chi-square for ordinal raw data.
# These need a polychoric/tetrachoric correlation method and estimator ML, ULS, or DWLS.
DWLS_rob <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3, cor_method = "poly",
                    estimator = "DWLS", se = "sandwich")
DWLS_rob
#> 
#> EFA performed with estimator = 'DWLS' and rotation = 'oblimin'
#>   (polychoric correlations, N = 3123).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .578   .039   .117  .403  .597
#> ethR_2   .556   .110   .024  .393  .607
#> ethR_3   .834   .006  -.002  .700  .300
#> ethR_4   .654  -.095  -.002  .371  .629
#> ethR_5   .611   .030  -.010  .391  .609
#> ethR_6   .681   .006  -.081  .452  .548
#> finR_1   .010   .904   .005  .831  .169
#> finR_2  -.044  -.092   .739  .487  .513
#> finR_3   .010   .908   .010  .842  .158
#> finR_4   .069   .090   .763  .684  .316
#> finR_5   .008   .920   .015  .867  .133
#> finR_6   .023   .103   .749  .650  .350
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .520  1.000
#> F3   .195   .452  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.666  2.635  1.772
#> Prop Tot Var        .222   .220   .148
#> Cum Prop Tot Var    .222   .442   .589
#> Prop Comm Var       .377   .373   .250
#> Cum Prop Comm Var   .377   .750  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> scaled χ²(33) = 110.85, p < .001
#> CFI (robust): .99
#> TLI (robust): .99
#> RMSEA (robust) [90% CI]: .03 [.02; .04]
#> SRMR: .01
summary(DWLS_rob)
#> 
#> EFA performed with estimator = 'DWLS' and rotation = 'oblimin'
#>   (polychoric correlations, N = 3123).
#> 
#> ── Model Diagnostics ───────────────────────────────────────────────────────────
#> 
#> N: 3123
#> Rotation local optima: 1 distinct from 101 starts
#> Heywood cases: 0
#> Factor intercorrelations > .85: none
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .578   .039   .117  .403  .597
#> ethR_2   .556   .110   .024  .393  .607
#> ethR_3   .834   .006  -.002  .700  .300
#> ethR_4   .654  -.095  -.002  .371  .629
#> ethR_5   .611   .030  -.010  .391  .609
#> ethR_6   .681   .006  -.081  .452  .548
#> finR_1   .010   .904   .005  .831  .169
#> finR_2  -.044  -.092   .739  .487  .513
#> finR_3   .010   .908   .010  .842  .158
#> finR_4   .069   .090   .763  .684  .316
#> finR_5   .008   .920   .015  .867  .133
#> finR_6   .023   .103   .749  .650  .350
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── 95% Wald CIs (robust sandwich) for salient rotated loadings ─────────────────
#> 
#> Variable  Factor  est    lower  upper
#> ethR_1    F1       .578   .538   .618
#> ethR_2    F1       .556   .513   .598
#> ethR_3    F1       .834   .801   .867
#> ethR_4    F1       .654   .617   .690
#> ethR_5    F1       .611   .571   .652
#> ethR_6    F1       .681   .643   .718
#> finR_1    F2       .904   .883   .925
#> finR_3    F2       .908   .888   .928
#> finR_5    F2       .920   .902   .938
#> finR_2    F3       .739   .712   .766
#> finR_4    F3       .763   .735   .791
#> finR_6    F3       .749   .722   .775
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .520  1.000
#> F3   .195   .452  1.000
#> 
#> ── 95% Wald CIs (robust sandwich) for factor intercorrelations ─────────────────
#> 
#> Factors   est    lower  upper
#> F1 ~~ F2   .520   .484   .556
#> F1 ~~ F3   .195   .156   .234
#> F2 ~~ F3   .452   .410   .493
#> 
#> ── Structure Matrix ────────────────────────────────────────────────────────────
#> 
#>          F1    F2    F3
#> ethR_1  .621  .393  .248
#> ethR_2  .618  .410  .183
#> ethR_3  .837  .439  .164
#> ethR_4  .604  .244  .082
#> ethR_5  .625  .343  .123
#> ethR_6  .668  .324  .055
#> finR_1  .481  .912  .416
#> finR_2  .052  .219  .689
#> finR_3  .484  .917  .422
#> finR_4  .265  .471  .817
#> finR_5  .490  .931  .432
#> finR_6  .223  .453  .800
#> 
#> ── Simple Structure Diagnostics ────────────────────────────────────────────────
#> 
#> All items have a salient loading (|loading| >= .300) and no cross-loading
#> (|loading| >= .300), all primary-loading gaps are at least .200, and all
#> factors have at least 3 salient indicators.
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.666  2.635  1.772
#> Prop Tot Var        .222   .220   .148
#> Cum Prop Tot Var    .222   .442   .589
#> Prop Comm Var       .377   .373   .250
#> Cum Prop Comm Var   .377   .750  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> scaled χ²(33) = 110.85, p < .001
#> CFI (robust): .99
#> TLI (robust): .99
#> RMSEA (robust) [90% CI]: .03 [.02; .04]
#> SRMR: .01
#> 
#> ── Residual Diagnostics ────────────────────────────────────────────────────────
#> 
#> Residual cutoff: |r| > .100
#> Number of large residuals: 0
#> Largest absolute residual: .038
#> 
#> No absolute residuals > .100 occurred.
#> 
#> Inspect the residual matrix for details (e.g., with residuals()).

# The same robust SEs and scaled chi-square for continuous data: a Pearson
# correlation with estimator ML or ULS (the fourth-moment ADF covariance).
ML_rob <- efa_fit(GRiPS_raw, n_factors = 1, cor_method = "pearson",
                  estimator = "ML", se = "sandwich")
ML_rob
#> 
#> EFA performed with estimator = 'ML' and rotation = 'none' (N = 810).
#> 
#> ── Unrotated Loadings ──────────────────────────────────────────────────────────
#> 
#>             F1    h2    u2
#> fun        .796  .634  .366
#> friends    .851  .725  .275
#> enjoy      .872  .760  .240
#> hurt       .767  .588  .412
#> part       .817  .667  .333
#> commonly   .832  .692  .308
#> chances    .788  .621  .379
#> attracted  .845  .715  .285
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                 F1
#> SS loadings   5.401
#> Prop Tot Var   .675
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> scaled χ²(20) = 33.52, p = .030
#> CFI (robust): .99
#> TLI (robust): .99
#> RMSEA (robust) [90% CI]: .04 [.01; .06]
#> SRMR: .01
summary(ML_rob)
#> 
#> EFA performed with estimator = 'ML' and rotation = 'none' (N = 810).
#> 
#> ── Model Diagnostics ───────────────────────────────────────────────────────────
#> 
#> N: 810
#> Heywood cases: 0
#> 
#> ── Unrotated Loadings ──────────────────────────────────────────────────────────
#> 
#>             F1    h2    u2
#> fun        .796  .634  .366
#> friends    .851  .725  .275
#> enjoy      .872  .760  .240
#> hurt       .767  .588  .412
#> part       .817  .667  .333
#> commonly   .832  .692  .308
#> chances    .788  .621  .379
#> attracted  .845  .715  .285
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── 95% Wald CIs (robust sandwich) for salient unrotated loadings ───────────────
#> 
#> Variable   Factor  est    lower  upper
#> fun        F1       .796   .760   .832
#> friends    F1       .851   .824   .878
#> enjoy      F1       .872   .851   .893
#> hurt       F1       .767   .726   .808
#> part       F1       .817   .782   .852
#> commonly   F1       .832   .800   .864
#> chances    F1       .788   .745   .831
#> attracted  F1       .845   .814   .877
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
#> SS loadings   5.401
#> Prop Tot Var   .675
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> scaled χ²(20) = 33.52, p = .030
#> CFI (robust): .99
#> TLI (robust): .99
#> RMSEA (robust) [90% CI]: .04 [.01; .06]
#> SRMR: .01
#> 
#> ── Residual Diagnostics ────────────────────────────────────────────────────────
#> 
#> Residual cutoff: |r| > .100
#> Number of large residuals: 0
#> Largest absolute residual: .030
#> 
#> No absolute residuals > .100 occurred.
#> 
#> Inspect the residual matrix for details (e.g., with residuals()).
# }

# \donttest{
# Two-stage FIML correlations from raw data with missing values: the saturated
# multivariate-normal moments are EM-estimated (assuming the data are missing at
# random) and the standardized covariance is analysed.
x_miss <- GRiPS_raw
x_miss[cbind(1:20, 1)] <- NA
efa_fiml <- efa_fit(x_miss, n_factors = 1, estimator = "ML", cor_method = "fiml")
efa_fiml
#> 
#> EFA performed with estimator = 'ML' and rotation = 'none'
#>   (two-stage FIML correlations, N = 810).
#> 
#> ── Unrotated Loadings ──────────────────────────────────────────────────────────
#> 
#>             F1    h2    u2
#> fun        .795  .632  .368
#> friends    .852  .725  .275
#> enjoy      .871  .759  .241
#> hurt       .767  .588  .412
#> part       .817  .667  .333
#> commonly   .832  .692  .308
#> chances    .788  .620  .380
#> attracted  .845  .715  .285
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                 F1
#> SS loadings   5.400
#> Prop Tot Var   .675
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> scaled χ²(20) = 56.49, p < .001
#> CFI (robust): .99
#> TLI (robust): .99
#> RMSEA (robust) [90% CI]: .05 [.03; .06]
#> SRMR: .01
# }

# \donttest{
# Bootstrap standard errors from raw data, reproducible via a fixed seed and run
# in parallel across replicates. future::plan() returns the plan it replaces, so
# on.exit() puts the session back as it was -- also if the fit fails.
efa_boot <- local({
  old_plan <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old_plan), add = TRUE)
  efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
          se = "np-boot", b_boot = 200, seed = 42)
})
# }
```
