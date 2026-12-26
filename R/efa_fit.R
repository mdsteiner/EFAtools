#' Exploratory factor analysis (EFA)
#'
#' This function does an EFA with `PAF`, `ML`, `ULS`/`MINRES`, or `DWLS` estimation,
#' by default followed by an oblimin rotation.
#' Estimation and rotation are controlled through the control objects built by
#' [estimate_control()] and [rotate_control()]. The default settings (`type = "EFAtools"`) are
#' recommended; the settings of SPSS and psych are also available.
#'
#' @param x data.frame or matrix. Dataframe or matrix of raw data or matrix with
#' correlations. If raw data is entered, the correlation matrix is found from the
#' data. SPSS user-missing values (from `haven::read_sav(user_na = TRUE)`) are taken as
#' missing values.
#' @param n_factors numeric. Number of factors to extract. Must be at least 1 and
#' smaller than the number of variables (the common factor model is not identified
#' otherwise). Use [efa_retain()] to decide on a value.
#' @param n_obs numeric. The number of observations. Give `n_obs` only if `x` is a
#' correlation matrix. Without `n_obs`, the chi-square-based fit indices are not
#' available, with a warning; the same applies to a positive `n_obs` that is very small
#' relative to the number of variables. With raw data, `n_obs` is found from the data:
#'  - the number of rows under the default pairwise deletion (`use`), with a warning
#'    if values are missing, because each correlation then rests on fewer cases, so the
#'    chi-square is too large and the standard errors are too small (Marsh, 1998);
#'  - the number of complete cases under listwise deletion, and whenever an asymptotic
#'    covariance is needed (`estimator = "DWLS"` or `se = "sandwich"`, except under
#'    `cor_method = "fiml"`);
#'  - the number of rows with at least one observed value under `cor_method = "fiml"`.
#' @param estimator character. The estimator used to fit the EFA: "PAF" (principal axis
#' factoring), "ML" (maximum likelihood), "ULS" (unweighted least squares; "MINRES" is an
#' accepted alias returning identical results), or "DWLS" (diagonally weighted least
#' squares, for ordinal data). See the *Estimators* section in Details for their
#' properties and data requirements. Lower-case versions (e.g., "paf") are also accepted.
#' @param rotation character. An oblique rotation ("oblimin", the default, "promax",
#' "quartimin", "simplimax", "bentlerQ", "geominQ", or "bifactorQ"), an orthogonal
#' rotation ("varimax", "equamax", "quartimax", "geominT", "bentlerT", or "bifactorT"),
#' or no rotation ("none"). A single factor cannot be rotated, so with `n_factors = 1`
#' the default is "none". See the *Rotations* section in Details for their properties
#' and known issues.
#' @param se character. Whether and how to compute standard errors (and matching
#'  confidence intervals): "none" (default), "information" (analytic standard errors
#'  from the expected Fisher information of the ML solution), "sandwich" (robust
#'  standard errors from raw data, which stay reliable under non-normality or a
#'  misspecified estimator weight), or "np-boot" (non-parametric bootstrap). The methods
#'  differ in their assumptions, their data requirements, and which estimator, rotation,
#'  and `cor_method` combinations they support; see the *Standard errors* section in
#'  Details.
#' @param use character. Passed to [stats::cor()] if raw data
#' is given as input. Default is "pairwise.complete.obs". It is ignored when
#' `cor_method = "fiml"` (which handles the missingness itself, so every case
#' contributes), and it is overridden to listwise deletion whenever an asymptotic
#' covariance is required (the "DWLS" estimator, or `se = "sandwich"`), because the
#' covariance must describe the same cases as the correlation matrix.
#' @param cor_method character. How the correlation is computed from raw data:
#'   `"pearson"`, `"spearman"`, or `"kendall"` (passed to [stats::cor()]); `"poly"` /
#'   `"tetra"` for polychoric / tetrachoric correlations of ordinal / binary data; or
#'   `"fiml"` for a two-stage full-information maximum-likelihood correlation from raw data
#'   with missing values. See the *Correlation methods* section in Details for their
#'   properties and the combinations they support. Default is "pearson".
#' @param estimate_control a control object from [estimate_control()] bundling the
#'  estimation control arguments: the `type` preset; the principal-axis-factoring iteration
#'  settings `init_comm`, `criterion`, `criterion_type`, `max_iter`, and `abs_eigen`; and
#'  the maximum-likelihood `start_method`. Defaults to `estimate_control()`, which uses
#'  the `"EFAtools"` type. See [estimate_control()].
#' @param rotate_control a control object from [rotate_control()] bundling the rotation
#'  control arguments: the `type` preset; Kaiser `normalize`; the convergence `precision`; the
#'  factor `order_type`; the varimax/promax settings `varimax_type` and `p_type`; the
#'  simplimax/promax `k`; `random_starts`; and the rotation-engine arguments `gam`
#'  (oblimin), `delta` (geomin), and `maxit`. Defaults to `rotate_control()`, which uses
#'  the `"EFAtools"` type. The estimation and rotation presets are independent. See
#'  [rotate_control()] for details.
#' @param b_boot numeric. The number of bootstrap samples to draw. Default is 1000.
#'  Must be at least 2, the smallest number from which a standard error is defined.
#'  Under `cor_method = "fiml"` each bootstrap sample re-runs the EM moment
#'  estimation, so a smaller value may be advisable.
#' @param ci numeric. The level of the confidence intervals: the bootstrap intervals under
#'  `se = "np-boot"`, and the analytic Wald intervals under
#'  `se = "information"` and `se = "sandwich"`, the corrected two-stage intervals of
#'  `cor_method = "fiml"` included. Must be greater than 0 and smaller than 1. Default is
#'  .95 for 95% CIs.
#' @param seed numeric. An optional seed for the random-number generator.
#' @param ... `r lifecycle::badge("deprecated")` The rotation-engine arguments that the
#'  selected rotation reads (`gam` for oblimin, `delta` for geomin, `maxit` for the
#'  criterion rotations). Give them to [rotate_control()] instead. Any other argument is an
#'  error.
#'   The former name `N` of `n_obs` still works.
#'
#' @details
#'
#' ## Estimators
#'
#' - **PAF** (principal axis factoring) iterates the communalities and makes no
#'   distributional assumption. This makes it robust and a good general-purpose default. A
#'   converged PAF solution is a stationary point of the ULS criterion (Jöreskog & van
#'   Thillo, 1971). The default convergence criterion uses the change in the sum of the
#'   communalities, so PAF can stop early. Its solution and fit indices can then differ from
#'   ULS (e.g., in the second decimal of the CFI). To prevent this, use ULS or set a smaller
#'   `criterion` in [estimate_control()].
#' - **ML** (maximum likelihood) assumes multivariate normality. Except under
#'   `cor_method = "fiml"`, it is the only estimator with `se = "information"`. It is the
#'   most prone to Heywood (improper) cases. `start_method` sets its starting values. ML can
#'   stop at a local minimum although `convergence` is 0, mostly if `n_factors` is too large.
#'   To check this, run [stats::factanal()] with `covmat = fit$orig_R`, the same number of
#'   factors, and `control = list(nstart = 50)`, and compare its `criteria["objective"]` with
#'   `fit$fit_indices$Fm`. If its value is smaller, look at its uniquenesses: the better
#'   solution is often a Heywood case (a uniqueness of 0.005). Then consider fewer factors.
#' - **ULS** (unweighted least squares; "MINRES" is an alias) minimizes the sum of squared
#'   correlation residuals. It makes no normality assumption.
#' - **DWLS** (diagonally weighted least squares) is the recommended estimator for ordinal
#'   data. It weights each correlation residual by the inverse asymptotic variance of the
#'   polychoric correlation (Muthén, du Toit, & Spisic, 1997). It needs raw data with
#'   `cor_method = "poly"` or `"tetra"`, and it uses the listwise-complete cases.
#'
#' ## Correlation methods
#'
#' `cor_method` applies to raw data only.
#'
#' - **"pearson"** (default), **"spearman"**, and **"kendall"** go to [stats::cor()]. A rank
#'   correlation is analyzed on its own scale, not converted to the Pearson scale; Kendall's
#'   tau gives the most attenuated loadings and no test of fit. For ordinal items, use
#'   `"poly"` / `"tetra"`.
#' - **"poly"** / **"tetra"** estimate polychoric / tetrachoric correlations of ordinal /
#'   binary data with a two-step estimator, assuming bivariate-normal latent variables.
#'   Their asymptotic covariance, which the DWLS weights and the sandwich statistic use,
#'   relies on large samples: with small samples and rare categories, interpret the weights
#'   and standard errors with caution or collapse rare categories. Each variable pair is a
#'   separate optimization, so the time grows quadratically with the number of variables;
#'   `se = "np-boot"` repeats it for each replicate. For a test of fit, use DWLS or
#'   `se = "sandwich"`. If one variable of a pair has the same value in all cases with values on
#'   both (for example, if a question was asked only after one of the answers to another
#'   question), the data do not determine the correlation, and the function stops with an error.
#' - **"fiml"** is a two-stage full-information maximum-likelihood correlation for raw data
#'   with missing values. An EM algorithm estimates the saturated mean and covariance,
#'   assuming the data are missing at random (Yuan, Marshall, & Bentler, 2002; Little &
#'   Rubin, 2002), and the standardized covariance is analyzed. `use` is ignored, and DWLS
#'   is not available. For a comparison with multiple imputation ([efa_mi()]), see
#'   `vignette("Ordinal_and_missing_data", package = "EFAtools")`.
#'
#' ## Rotations
#'
#' Orthogonal rotations keep the factors uncorrelated. Oblique rotations let them correlate
#' and return the pattern matrix `rot_loadings` (the unique contribution of each factor,
#' which is what you interpret), the structure matrix `Structure = rot_loadings %*% Phi`
#' (the variable-factor correlations), and the factor intercorrelations `Phi`. Oblique
#' rotations are usually more realistic for psychological constructs, so the default,
#' oblimin, is oblique: if `Phi` is near zero, the solution is practically the orthogonal
#' one, but an orthogonal rotation of correlated factors distorts the pattern.
#'
#' - Orthogonal: **varimax** (column simplicity; the most widely used), **quartimax** (row simplicity; tends to a
#'   general factor), **equamax** (a Crawford-Ferguson compromise of the two), **geominT**
#'   (a geometric-mean criterion that tolerates cross-loadings; a smaller `delta` gives a
#'   sparser solution but sharper local minima), **bentlerT** (Bentler's invariant pattern
#'   simplicity), and **bifactorT** (Jennrich-Bentler bifactor: a general factor plus group
#'   factors).
#' - Oblique: **oblimin** (quartimin at the default `gam = 0`; a larger `gam` allows more
#'   strongly correlated factors and can cause factor collapse, so inspect `Phi`),
#'   **promax** (a varimax solution raised to a power, set by `k` and `p_type`, is the target
#'   of an oblique fit), **quartimin** (row simplicity), **simplimax** (drives the `k`
#'   smallest loadings toward zero), **bentlerQ**, **geominQ**, and **bifactorQ**.
#' - With bifactorT and bifactorQ, the first factor (F1) is the general factor. This is so also
#'   if a group factor has a larger sum of squared loadings. The two rotations need
#'   `n_factors >= 3`. With two factors the criterion is identically zero, so the unrotated
#'   loadings are returned with a warning.
#'
#' All rotations except varimax and promax use gradient projection. Each of the
#' `random_starts` random starts is fully optimized, and the solution with the lowest
#' criterion value is returned, so the run time increases with `random_starts`. simplimax
#' and geominQ are the most multimodal: give them more starts (several hundred for
#' simplimax). The starts come from the random-number generator, so pass `seed` (or call
#' [base::set.seed()]) for a reproducible fit.
#'
#' ## Standard errors
#'
#' Standard errors and confidence intervals cover the unrotated and rotated loadings and,
#' for oblique rotations, `Phi` and the structure coefficients. The analytic methods also
#' cover the uniquenesses and communalities; the bootstrap also covers the residuals and
#' RMSEA, CFI, and TLI.
#'
#' - **"none"** (default): no standard errors.
#' - **"information"**: analytic standard errors from the expected (Fisher) information of
#'   the ML solution. It needs `cor_method = "pearson"` with `estimator = "ML"`, where a
#'   correlation matrix with `n_obs` is sufficient, or `cor_method = "fiml"` (see below). The
#'   rotated standard errors propagate the
#'   unrotated covariance through the rotation (Jennrich, 1973). They assume multivariate
#'   normality and a correct model; under heavy tails or misfit they can be too small.
#' - **"sandwich"**: robust standard errors from raw data, valid under non-normality and a
#'   misspecified estimator weight (Browne, 1984; Satorra & Bentler, 1994). It needs
#'   `cor_method = "poly"` or `"tetra"` with ML, ULS, or DWLS, `cor_method = "pearson"`
#'   with ML or ULS, or `cor_method = "fiml"` (see below). By default, the outer part of the
#'   sandwich is the observed information (the Hessian of the discrepancy function). Thus,
#'   for ML and ULS the standard errors also stay valid when the model does not fit exactly
#'   (White, 1982; Yuan & Hayashi, 2006). For the expected information, use
#'   `estimate_control(sandwich_bread = "expected")`. The sandwich also gives a scaled chi-square:
#'   `chi` is the scaled-and-shifted statistic (see `chi_scaled_type`), `chi_mean_adjusted` the mean-adjusted one. Except
#'   under `"fiml"`, it uses the listwise-complete cases, so `N`, the correlation matrix,
#'   and the estimate come from the complete cases whatever `use` is.
#' - **"np-boot"**: a non-parametric case bootstrap. It needs raw data and works with every
#'   estimator, rotation, and `cor_method`, but it is the slowest method. Each replicate is
#'   rotated with the requested rotation (with at most five random starts, plus one start near
#'   the sample solution), and its factors are matched to the sample solution. The loadings,
#'   `Phi`, and the structure coefficients get normal intervals (estimate +/- z * SE), because
#'   their percentile intervals can miss the true value. The residuals and the fit indices get
#'   percentile intervals. The replicates are fitted in
#'   the `future` framework; register a plan with [future::plan()] to run them in parallel.
#'   With `seed`, the result is the same for any number of workers. Each resample gets the
#'   checks and smoothing of the sample, and a resample whose matrix the sample analysis
#'   would refuse (singular, or not positive definite under `type = "SPSS"`) is dropped;
#'   `SE$valid_replicates` gives the number used. Under `type = "SPSS"` with poly/tetra or
#'   pairwise deletion, many resamples can be dropped and the standard errors can be too
#'   small. Under `"fiml"` each resample re-runs the EM, so a smaller `b_boot` may be
#'   advisable.
#'
#'   The intervals of RMSEA, CFI, and TLI come from a second, unrotated set of fits on cases
#'   transformed so that their misfit equals the estimated population misfit (Yuan, Hayashi,
#'   & Yanagihara, 2007). In simulations with normal data (Zhang & Savalei, 2016), they had
#'   good coverage; use them with caution if CFI is below about .76 or RMSEA is above about
#'   .10. They need
#'   `cor_method = "pearson"`, no missing values in the analysed cases, and df > 0;
#'   otherwise CFI and TLI print without an interval. The print method shows the analytic
#'   RMSEA interval; the bootstrap one is in `CI$fit_indices`. The other fit indices get no
#'   interval (SRMR had poor coverage).
#'
#' Oblique rotations underestimate the factor correlations unless the sample is large, and all
#' these methods then give intervals of `Phi` that are too low. The bias is largest for high
#' factor correlations. In a simulation with three
#' factors that correlate .70 (18 variables, oblimin), the mean estimate was .62 with 500 cases
#' and .66 with 1000 cases, and the 95% sandwich intervals contained the true value in only 62%
#' and 74% of the samples (bootstrap with 500 cases: 56%). With simplimax, the bootstrap
#' intervals of `Phi` can be too narrow also for moderate factor correlations.
#'
#' The analytic methods are not available for PAF (use ULS, which gives practically the same
#' solution as a converged PAF without Heywood cases) or with promax or simplimax (use
#' `"np-boot"`). Under `cor_method = "fiml"`, `"information"` and `"sandwich"` both need ML
#' or ULS, and both return corrected
#' two-stage sandwich standard errors on all cases with an observed value (Yuan & Bentler,
#' 2000; Savalei & Bentler, 2009), with the same outer part as `"sandwich"`.
#'
#' The orientation of two or more unrotated factors can be unclear for the sample size,
#' e.g., if these factors have almost the same strength. Then their analytic unrotated
#' loading standard errors are `NA`. Without a rotation, a warning (class
#' `efa_se_unreliable`) tells you this. With a rotation, there is no warning, because the
#' rotated solution does not depend on that orientation. No other quantity depends on it.
#' The same rule applies to `"np-boot"`, with the covariance of the
#' bootstrap replicates; the bootstrap does not make these standard errors reliable. For
#' loading-level uncertainty, apply a rotation. At a Heywood case the whole analytic `SE`/`CI`
#' block is `NA` with a warning; a scaled chi-square is still reported. To compare standard
#' errors with other programs, see `vignette("Migrating_to_efa", package = "EFAtools")`.
#'
#' ## Fit indices
#'
#' For ML, ULS, and PAF (exceptions below), `efa_fit()` returns the model chi-square with df and
#' p-value, CFI (Bentler, 1990), TLI (also NNFI; Tucker & Lewis, 1973), RMSEA with its 90%
#' interval (Browne & Cudeck, 1992), AIC, BIC, ECVI (Browne & Cudeck, 1989), RMSR, SRMR (Bentler, 1995), and
#' CAF (Lorenzo-Seva, Timmerman, & Kiers, 2011), plus the baseline `chi_null`, `df_null`
#' (\eqn{p(p - 1)/2} for \eqn{p} variables), and `p_null`. On the unscaled paths `chi_null`
#' is Bartlett's test of sphericity; a scaled or FIML chi-square has its own baseline.
#'
#' The model chi-square is the Bartlett-corrected ML discrepancy (as in
#' [stats::factanal()]); for ULS and PAF it is evaluated at the fitted solution, and its
#' chi-square distribution is an approximation. AIC and BIC can be negative. On the
#' unscaled paths CFI, TLI, and RMSEA use the uncorrected \eqn{(N - 1)} scale. The print
#' method shows the chi-square, CFI, TLI, RMSEA, and SRMR; `summary()` adds AIC, BIC, and
#' ECVI, which are only useful to compare models. CAF is returned for [efa_hull()] but not
#' printed: a correct model gives a CAF near 0.5 (the KMO of residuals that hold only
#' sampling noise), so read it as a relative measure. RMSR and SRMR are `NA` if a residual
#' is unavailable; CAF is `NA` where that KMO is undefined.
#'
#' - **Polychoric, tetrachoric, and Kendall correlations** have no valid normal-theory
#'   chi-square, because their sampling variances are not those of Pearson correlations. In a
#'   simulation (10 items, N = 500), the test rejected a correct model in 100% (tetrachoric),
#'   33% (polychoric, five categories), and 0% (Kendall) of the samples, not in 5%. Thus, with
#'   PAF, ML, or ULS and without `se = "sandwich"`, the chi-square and the indices built on it
#'   are `NA` with a warning (class `efa_scaled_chisq_unavailable`). For polychoric and
#'   tetrachoric correlations, use DWLS, or ML or ULS with `se = "sandwich"`. `efa_fit()` does
#'   not know how a correlation matrix in `x` was calculated: if you give such a matrix with
#'   `n_obs`, do not interpret the chi-square and these indices.
#' - **DWLS** returns a scaled chi-square (Browne, 1984) and robust CFI, TLI, and RMSEA (see
#'   below), with or without `se = "sandwich"`. A fit with many variables takes longer and
#'   needs more memory (for 90 variables and 1000 cases, about 20 seconds and 1 GB of memory).
#' - **`cor_method = "fiml"`** returns two-stage corrected statistics (Yuan, Marshall, &
#'   Bentler, 2002). If the correction is degenerate (typically a small sample, many missing
#'   values, or near-collinear variables), an uncorrected statistic replaces it with a
#'   warning and prints as `uncorrected`; read its p-value and the indices from it as
#'   indicative only.
#'
#' With a scaled chi-square (`se = "sandwich"`, DWLS, or `cor_method = "fiml"`), CFI, TLI, and RMSEA
#' are robust indices (Brosseau-Liard, Savalei, & Li, 2012; Brosseau-Liard & Savalei, 2014).
#' For every estimator, they use \eqn{N} times the ML discrepancy at the fitted solution, minus
#' its expected value under the model (Savalei, 2021), so they estimate the population values
#' also for non-normal data. RMSEA uses \eqn{N}, not \eqn{N - 1}; its interval follows Savalei
#' (2018). These indices are not the scaled indices of Mplus or the `.scaled` indices of
#' \pkg{lavaan}. They are `NA` if the analysed or the model-implied correlation matrix is not
#' positive definite. With a scaled chi-square, AIC, BIC, and ECVI are `NA` (see `fit_indices` in
#' Value). If `se = "sandwich"` or DWLS cannot form the scaled chi-square (e.g., an unusable
#' covariance of the correlations), the chi-square and the indices built on it are `NA` with a
#' warning, except under `cor_method = "fiml"` (see above). The normal-theory statistic is not a
#' substitute: it is valid only for multivariate normal data. The chi-square and the fit
#' indices are `NA`, each with a warning, when `n_obs` is not
#' given, when df < 0, or when `n_obs` is too small for the small-sample correction. RMSR, SRMR,
#' CAF, and df are still returned, but below zero df a near-zero residual comes from
#' over-parameterization, not close fit. A model with df = 0 has no test of fit, so the print
#' method shows only SRMR and df; with `se = "sandwich"` (except under `"fiml"`) and for
#' polychoric, tetrachoric, and Kendall correlations, its chi-square block is `NA`.
#'
#' For how these statistics compare with those of \pkg{psych}, \pkg{lavaan}, and Mplus, see
#' `vignette("Migrating_to_efa", package = "EFAtools")`.
#'
#' @return A list of class `c("efa", "EFA")` containing (a subset of) the following:
#'
#' \item{orig_R}{Original correlation matrix.}
#' \item{item_moments}{A matrix with the columns `mean` and `sd`: the mean and the standard
#'   deviation of each variable, over the cases that the correlations use (with
#'   `cor_method = "fiml"`, from the EM algorithm). Only for raw data. [efa_scores()]
#'   standardizes the data with them. With polychoric or tetrachoric correlations, the
#'   columns `min` and `max` give the lowest and the highest category code in the data.}
#' \item{item_sd}{The standard deviations in `item_moments`. Only for raw data
#'   with `cor_method = "fiml"`, or with `cor_method = "pearson"` and no pairwise deletion
#'   of missing values (pairwise correlations do not have one set of cases).
#'   [efa_reliability()] uses them for the reliability of the sum of the raw scores.}
#' \item{h2_init}{Initial communality estimates from PAF.}
#' \item{h2}{Final communality estimates from the unrotated solution.}
#' \item{orig_eigen}{Eigen values of the original correlation matrix.}
#' \item{init_eigen}{Initial eigenvalues, obtained from the correlation matrix
#'  with the initial communality estimates as diagonal in PAF.}
#' \item{final_eigen}{Eigenvalues obtained from the correlation matrix
#'  with the final communality estimates as diagonal.}
#' \item{iter}{For PAF, the number of iterations until convergence. For ML, ULS, and
#'  DWLS, the number of objective-function evaluations used by the optimiser (not the
#'  number of optimiser iterations).}
#' \item{convergence}{Integer convergence code (0 = converged), using the codes of
#'  [`stats::optim()`][stats::optim]. For ML and ULS it is the code from the bounded
#'  optimiser; for DWLS the fit runs a bounded warm start followed by an
#'  unconstrained polish, and the reported code is from the final polish. For PAF
#'  it is 1 if the maximum number of iterations was reached
#'  without meeting the convergence criterion and 0 otherwise. A non-zero code is
#'  also reported with a warning.}
#' \item{heywood}{A named integer vector of the variables with a Heywood (improper)
#'  case in the unrotated solution; empty if there are none. A variable is flagged if
#'  its communality is 1 or more or, for ML and ULS, if its estimated uniqueness is at
#'  its lower bound (0.005). Without this bound, the uniqueness would usually be 0.005
#'  or less, and it is often negative. With the bound, the communality stays just below
#'  1 for ML, but it can be slightly above 1 for ULS. The printed uniqueness `u2` is
#'  `1 - h2`, which comes from the loadings, so it can be less than 0.005, and negative
#'  for ULS. An oblique pattern coefficient above 1 alone is not a Heywood case.}
#' \item{unrot_loadings}{Loading matrix containing the final unrotated loadings.}
#' \item{vars_accounted}{Matrix of explained variances and sums of squared loadings. Based
#' on the unrotated loadings. Its rows are `"SS loadings"` and `"Prop Tot Var"`, followed by
#' `"Cum Prop Tot Var"`, `"Prop Comm Var"`, and `"Cum Prop Comm Var"`; those last three are
#' omitted for a single-factor solution, where they would only repeat the two above them. So
#' code that indexes a row by name (for example `["Prop Comm Var", ]`) must allow for the
#' two-row form at `n_factors = 1`.}
#' \item{fit_indices}{A named list of fit indices computed from the unrotated
#' loadings (see *Fit indices* in Details): the model Chi Square (`chi`, with `p_chi` and
#' `df`), `CFI`, `TLI`, `RMSEA` with its 90% confidence interval (`RMSEA_LB`, `RMSEA_UB`),
#' `AIC`, `BIC`, `ECVI`, `RMSR`, `SRMR`, `CAF`, and the independence-model baseline
#' `chi_null`, `df_null`, and `p_null` (CFI and TLI come from them only on the unscaled
#' paths). Whenever the Chi
#' Square is scaled, `chi` is `chi_scaling * chi_unscaled + chi_shift`. `chi_unscaled` is the
#' statistic before the correction: for ML, \eqn{N} times the maximum-likelihood discrepancy
#' (without the Bartlett correction); for the other estimators, \eqn{N} times the weighted
#' sum of the squared residual correlations. \pkg{lavaan} gives `1 / chi_scaling` as its
#' scaling factor. The list then also has `chi_scaled_type`, the mean-adjusted
#' `chi_mean_adjusted`, and the mean-and-variance-adjusted `chi_mean_var` with its df
#' `df_mean_var`. The list also carries `Fm`, the estimator's own objective value at the
#' solution -- on its own scale, not the discrepancy the Chi Square is built from.}
#' \item{model_implied_R}{The model implied correlation
#' matrix.}
#' \item{residuals}{Residual correlations, i.e., orig_R - model_implied_R}
#' \item{standardized_residuals}{Residual correlations standardized by their
#'  bootstrap standard errors. Only returned, if `se = "np-boot"`.}
#' \item{rot_loadings}{Loading matrix containing the final rotated loadings. For an oblique
#' rotation this is the pattern matrix -- each variable's unique contribution from each
#' factor, with the other factors partialled out -- and is the matrix normally interpreted
#' (see *Rotations*).}
#' \item{Phi}{The factor intercorrelations (only for oblique rotations).}
#' \item{Structure}{The structure matrix `rot_loadings %*% Phi`, holding the plain
#' variable-factor correlations, which are inflated by the factor intercorrelations (only
#' for oblique rotations).}
#' \item{rotmat}{The rotation matrix. The rotated loadings are recovered from the
#' unrotated loadings as `unrot_loadings %*% rotmat` for orthogonal rotations and
#' for promax, and as `unrot_loadings %*% t(solve(rotmat))` for the other oblique
#' rotations.}
#' \item{vars_accounted_rot}{Matrix of explained variances and sums of squared
#' loadings. Based on rotated loadings and, for oblique rotations, the factor
#' intercorrelations. Same rows as `vars_accounted`; it is returned only when a rotation
#' was actually applied, which never happens for a single-factor solution, so it always
#' has the five-row form.}
#' \item{settings}{A list of the settings used, including `seed` (`NULL` when none was
#' supplied), `input_type` (`"raw"` or `"correlation"`, what `x` was), and
#' `cor_method_used` (the correlation method that actually ran, `NA_character_` for a
#' correlation-matrix input, which consumes none). `cor_method` keeps the requested value
#' whether or not it was used. For the criterion rotations fitted by gradient projection
#' it additionally carries `rotation_diagnostics`, a list summarising the multi-start run:
#'  - `converged`: whether the start whose solution is returned reached the convergence
#'    tolerance (reported separately from the counts below because the returned solution
#'    is the one with the lowest criterion value, which need not be a converged one).
#'  - `n_starts_total`: the `random_starts` random starts plus the rational start.
#'  - `n_optimized`: how many of those starts were optimized; equal to `n_starts_total`.
#'  - `n_converged`: how many optimized starts reached the convergence tolerance.
#'  - `n_distinct_minima`: how many distinct local optima those converged starts found;
#'    more than one means the criterion is multimodal on these data.
#'  - `criterion_spread`: the range of the criterion values they attained.
#'  - `criterion_best`: the criterion value of the returned solution.
#'
#'  When `normalize = TRUE`, `criterion_best` and `criterion_spread` are evaluated on
#'  the Kaiser-normalized loadings the criterion is optimized on, not on the returned
#'  `rot_loadings`, so they are not directly comparable to a criterion recomputed from
#'  the returned loadings.}
#' \item{fiml}{Diagnostics of the FIML correlation's EM estimation, present only for
#' `cor_method = "fiml"`: whether it `converged` before `fiml_max_iter`, how many
#' iterations it took (`iter`), the number of distinct missingness patterns
#' (`n_patterns`), and the number of cases used (`n`, the reported `N`). A `converged`
#' of `FALSE` means the analysed correlation is the EM's last iterate, not the true
#' FIML estimate; this is flagged in the printed output. Set
#' `fiml_max_iter` and `fiml_tol` through [estimate_control()].}
#' \item{SE}{A named list of standard error matrices, returned only when `se` is not
#' `"none"` (see *Standard errors* in Details for what each method assumes and when a
#' component comes back `NA`). For `se = "np-boot"`: bootstrap SDs of the loadings
#' (rotated too, if a rotation was applied), the residuals, and, where available, RMSEA,
#' CFI, and TLI (`fit_indices`, from the transformed cases), plus
#' -- for oblique rotations -- `Phi` and the structure coefficients; `valid_replicates`
#' (and, when rotated, `valid_target_rotations`) records how many bootstrap replicates
#' each of those is based on (for `fit_indices`, count the rows of
#' `replicates$fit_indices` without `NA`). For `se = "information"` and `se = "sandwich"`: Wald-type
#' SEs for the loadings, the uniquenesses, and the communalities -- identical to each
#' other, since communality is just `1 - uniqueness` -- plus `Phi` and the structure
#' coefficients for oblique rotations. `"sandwich"` stays valid under non-normality;
#' `"information"` assumes the model is correctly specified.}
#' \item{CI}{A named list of confidence intervals of width `ci`, matching the
#' components of `SE`: normal intervals (estimate +/- z * SE), but percentile intervals for the
#' residuals and the fit indices of `se = "np-boot"`. A normal interval is not limited to the
#' range from -1 to 1. Only returned if `se` is not `"none"`.
#' See *Standard errors* in Details for when the bootstrap gives `fit_indices`.}
#' \item{replicates}{A named list of raw bootstrap replicate arrays -- the matched
#' loadings, `Phi`, structure coefficients, residuals, and RMSEA, CFI, and TLI behind `SE`
#' and `CI` -- with one replicate per array's last dimension (first dimension for
#' `fit_indices`). Failed replicates are left `NA`. Populated only for
#' `se = "np-boot"`; `NULL` otherwise.}
#' \item{vcov_unrot_loadings}{The full unrotated-loading covariance matrix behind
#' `SE$unrot_loadings`: a `p * n_factors` by `p * n_factors` matrix in column-major
#' `vec(Lambda)` order, with rows and columns labelled `"<variable>_<factor>"`.
#' Populated for `se = "information"` and `se = "sandwich"` -- always the unrotated
#' block, even when a rotation is applied -- and `NA`-filled if the analytic covariance
#' is unreliable (a Heywood case or a singular information matrix); `NULL` for
#' `se = "np-boot"` and `se = "none"`. It can be populated even when
#' `SE$unrot_loadings` is `NA`: a weakly determined rotational orientation invalidates
#' only the marginal SEs of the factors concerned, not the underlying covariance.}
#'
#' @source Grieder, S., & Steiner, M. D. (2022). Algorithmic jingle jungle: A comparison
#' of implementations of principal axis factoring and promax rotation in R and SPSS.
#' Behavior Research Methods, 54, 54–74. doi: 10.3758/s13428-021-01581-x
#' @source Hendrickson, A. E., & White, P. O. (1964). Promax: A quick method for
#' rotation to oblique simple structure. British Journal of Statistical Psychology,
#' 17 , 65–70. doi: 10.1111/j.2044-8317.1964.tb00244.x
#' @source Lorenzo-Seva, U., Timmerman, M. E., & Kiers, H. A. L. (2011). The
#' Hull Method for Selecting the Number of Common Factors, Multivariate Behavioral
#' Research, 46, 340-364, doi: 10.1080/00273171.2011.564527
#' @source Kaiser, H. F. (1958). The varimax criterion for analytic rotation in
#' factor analysis. Psychometrika, 23, 187–200. doi: 10.1007/BF02289233
#' @source Lawley, D. N., & Maxwell, A. E. (1971). Factor analysis as a statistical
#' method (2nd ed.). Butterworths.
#' @source Cudeck, R. (1989). Analysis of correlation matrices using covariance
#' structure models. Psychological Bulletin, 105, 317–327.
#' doi: 10.1037/0033-2909.105.2.317
#' @source Olkin, I., & Siotani, M. (1976). Asymptotic distribution of functions of a
#' correlation matrix. In S. Ikeda (Ed.), Essays in probability and statistics
#' (pp. 235–251). Shinko Tsusho.
#' @source Jennrich, R. I. (1973). Standard errors for obliquely rotated factor
#' loadings. Psychometrika, 38, 593–604. doi: 10.1007/BF02291497
#' @source Zhang, G., & Preacher, K. J. (2015). Factor rotation and standard errors
#' in exploratory factor analysis. Journal of Educational and Behavioral Statistics,
#' 40, 579–603. doi: 10.3102/1076998615606098
#' @source Browne, M. W. (1984). Asymptotically distribution-free methods for the
#' analysis of covariance structures. British Journal of Mathematical and Statistical
#' Psychology, 37, 62–83. doi: 10.1111/j.2044-8317.1984.tb00789.x
#' @source Satorra, A., & Bentler, P. M. (1994). Corrections to test statistics and
#' standard errors in covariance structure analysis. In A. von Eye & C. C. Clogg (Eds.),
#' Latent variables analysis: Applications for developmental research (pp. 399–419). Sage.
#' @source Asparouhov, T., & Muthén, B. (2010). Simple second order chi-square
#' correction. Mplus Technical Appendix.
#' @source Muthén, B., du Toit, S. H. C., & Spisic, D. (1997). Robust inference using
#' weighted least squares and quadratic estimating equations in latent variable modeling
#' with categorical and continuous outcomes. Unpublished manuscript.
#' @source Yuan, K.-H., & Bentler, P. M. (2000). Three likelihood-based methods for mean
#' and covariance structure analysis with nonnormal missing data. Sociological Methodology,
#' 30, 165–200. doi: 10.1111/0081-1750.00078
#' @source Yuan, K.-H., Marshall, L. L., & Bentler, P. M. (2002). A unified approach to
#' exploratory factor analysis with missing data, nonnormal data, and in the presence of
#' outliers. Psychometrika, 67, 95–121. doi: 10.1007/BF02294711
#' @source Savalei, V., & Bentler, P. M. (2009). A two-stage approach to missing data:
#' Theory and application to auxiliary variables. Structural Equation Modeling, 16, 477–497.
#' doi: 10.1080/10705510903008238
#' @source Little, R. J. A., & Rubin, D. B. (2002). Statistical analysis with missing data
#' (2nd ed.). Wiley.
#' @source White, H. (1982). Maximum likelihood estimation of misspecified models.
#' Econometrica, 50, 1–25. doi: 10.2307/1912526
#' @source Yuan, K.-H., & Hayashi, K. (2006). Standard errors in covariance structure models:
#' Asymptotics versus bootstrap. British Journal of Mathematical and Statistical Psychology,
#' 59, 397–417. doi: 10.1348/000711005X85896
#' @source Bartlett, M. S. (1951). The effect of standardization on a Chi-square
#' approximation in factor analysis. Biometrika, 38, 337–344.
#' @source Bentler, P. M. (1990). Comparative fit indexes in structural models.
#' Psychological Bulletin, 107, 238–246. doi: 10.1037/0033-2909.107.2.238
#' @source Tucker, L. R., & Lewis, C. (1973). A reliability coefficient for maximum
#' likelihood factor analysis. Psychometrika, 38, 1–10. doi: 10.1007/BF02291170
#' @source Browne, M. W., & Cudeck, R. (1989). Single sample cross-validation indices
#' for covariance structures. Multivariate Behavioral Research, 24, 445–455.
#' doi: 10.1207/s15327906mbr2404_4
#' @source Browne, M. W., & Cudeck, R. (1992). Alternative ways of assessing model fit.
#' Sociological Methods & Research, 21, 230–258. doi: 10.1177/0049124192021002005
#' @source Bentler, P. M. (1995). EQS structural equations program manual. Multivariate
#' Software.
#' @source Jöreskog, K. G., & van Thillo, M. (1971). New rapid algorithms for factor
#' analysis by unweighted least squares, generalized least squares and maximum likelihood
#' (Research Memorandum RM-71-5). Educational Testing Service.
#' @source Marsh, H. W. (1998). Pairwise deletion for missing data in structural equation
#' models: Nonpositive definite matrices, parameter estimates, goodness of fit, and adjusted
#' sample sizes. Structural Equation Modeling, 5, 22–36. doi: 10.1080/10705519809540087
#' @source Yuan, K.-H., Hayashi, K., & Yanagihara, H. (2007). A class of population
#' covariance matrices in the bootstrap approach to covariance structure analysis.
#' Multivariate Behavioral Research, 42, 261–281. doi: 10.1080/00273170701360662
#' @source Zhang, X., & Savalei, V. (2016). Bootstrapping confidence intervals for fit
#' indexes in structural equation modeling. Structural Equation Modeling, 23, 392–408.
#' doi: 10.1080/10705511.2015.1118692
#' @source Brosseau-Liard, P. E., Savalei, V., & Li, L. (2012). An investigation of the
#' sample performance of two nonnormality corrections for RMSEA. Multivariate Behavioral
#' Research, 47, 904–930. doi: 10.1080/00273171.2012.715252
#' @source Brosseau-Liard, P. E., & Savalei, V. (2014). Adjusting incremental fit indices for
#' nonnormality. Multivariate Behavioral Research, 49, 460–470.
#' doi: 10.1080/00273171.2014.933697
#' @source Savalei, V. (2018). On the computation of the RMSEA and CFI from the
#' mean-and-variance corrected test statistic with nonnormal data in SEM. Multivariate
#' Behavioral Research, 53, 419–429. doi: 10.1080/00273171.2018.1455142
#' @source Savalei, V. (2021). Improving fit indices in structural equation modeling with
#' categorical data. Multivariate Behavioral Research, 56, 390–407.
#' doi: 10.1080/00273171.2020.1717922
#'
#' @family factor analysis
#'
#' @seealso [estimate_control()] and [rotate_control()] for the estimation and rotation
#'  tuning knobs. [efa_retain()] for choosing `n_factors`, and [efa_scores()],
#'  [efa_reliability()], [efa_schmid_leiman()], and [efa_compare()] for working with the
#'  fitted solution.
#'
#' @export
#'
#' @examples
#'
#' # Principal axis factoring with oblimin rotation (the defaults), from raw data
#' mod_paf <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3)
#' mod_paf
#' summary(mod_paf)
#'
#' # From a correlation matrix (give `n_obs`): ML estimation with promax rotation
#' mod_ml <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
#'                   estimator = "ML", rotation = "promax")
#' mod_ml
#'
#' # Tuning knobs are supplied through the control objects. Here the settings of SPSS 27 are
#' # used for the estimation and rotation, with the maximum PAF iterations raised.
#' mod_spss <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
#'                     rotation = "promax",
#'                     estimate_control = estimate_control(type = "SPSS", max_iter = 500),
#'                     rotate_control = rotate_control(type = "SPSS"))
#' mod_spss
#'
#' # Analytic (expected-information) standard errors of an ML fit
#' ML_info <- efa_fit(DOSPERT_raw, n_factors = 6, estimator = "ML", se = "information")
#' ML_info
#' summary(ML_info)
#'
#' \donttest{
#' # Robust (sandwich) standard errors and a scaled chi-square for ordinal raw data.
#' # These need a polychoric/tetrachoric correlation method and estimator ML, ULS, or DWLS.
#' DWLS_rob <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3, cor_method = "poly",
#'                     estimator = "DWLS", se = "sandwich")
#' DWLS_rob
#' summary(DWLS_rob)
#'
#' # The same robust SEs and scaled chi-square for continuous data: a Pearson
#' # correlation with estimator ML or ULS (the fourth-moment ADF covariance).
#' ML_rob <- efa_fit(GRiPS_raw, n_factors = 1, cor_method = "pearson",
#'                   estimator = "ML", se = "sandwich")
#' ML_rob
#' summary(ML_rob)
#' }
#'
#' \donttest{
#' # Two-stage FIML correlations from raw data with missing values: the saturated
#' # multivariate-normal moments are EM-estimated (assuming the data are missing at
#' # random) and the standardized covariance is analysed.
#' x_miss <- GRiPS_raw
#' x_miss[cbind(1:20, 1)] <- NA
#' efa_fiml <- efa_fit(x_miss, n_factors = 1, estimator = "ML", cor_method = "fiml")
#' efa_fiml
#' }
#'
#' \donttest{
#' # Bootstrap standard errors from raw data, reproducible via a fixed seed and run
#' # in parallel across replicates. future::plan() returns the plan it replaces, so
#' # on.exit() puts the session back as it was -- also if the fit fails.
#' efa_boot <- local({
#'   old_plan <- future::plan(future::multisession, workers = 2)
#'   on.exit(future::plan(old_plan), add = TRUE)
#'   efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
#'           se = "np-boot", b_boot = 200, seed = 42)
#' })
#' }
#'
efa_fit <- function(x, n_factors, n_obs = NA,
                    estimator = c("PAF", "ML", "ULS", "MINRES", "DWLS"),
                    rotation = c("oblimin", "none", "varimax", "equamax", "quartimax",
                                 "geominT", "bentlerT", "bifactorT", "promax", "quartimin",
                                 "simplimax", "bentlerQ", "geominQ", "bifactorQ"),
                    se = c("none", "information", "sandwich", "np-boot"),
                    cor_method = c("pearson", "spearman", "kendall", "poly", "tetra",
                                   "fiml"),
                    use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                            "everything", "na.or.complete"),
                    estimate_control = NULL,
                    rotate_control = NULL,
                    b_boot = 1000, ci = .95, seed = NULL, ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_fit")) return(.recall_renamed("efa_fit"))
  # The internal arguments of .efa_fit() are not arguments of efa_fit().
  internal <- intersect(...names(), c("keep_gamma", "unrot_boot_only", "error_call"))
  if (length(internal) > 0L) {
    cli::cli_abort(
      c("{.arg {internal}} {?is/are} not {?an argument/arguments} of {.fn efa_fit}.",
        "i" = "Check for a misspelled argument name."),
      class = "efa_unused_dots"
    )
  }
  # Forward only the supplied arguments, so that missing() stays usable in .efa_fit(), and
  # show this call in its errors. Evaluate in the caller's frame itself: missing() looks for an
  # argument symbol only in that frame, so a child frame breaks a missing argument that a
  # wrapper passes on.
  call <- match.call()
  call[[1L]] <- .efa_fit
  call$error_call <- environment()
  eval(call, parent.frame())
}

# The fit behind efa_fit(). It has the formals of efa_fit() and three internal arguments.
# `keep_gamma` keeps the asymptotic covariance of the correlations, which efa_mi() pools.
# `unrot_boot_only` skips the bootstrap of the fit indices and of the rotated replicates;
# efa_group() reads only the unrotated replicates. `error_call` is the call that the errors
# show (no call when NULL).
.efa_fit <- function(x, n_factors, n_obs = NA,
                     estimator = c("PAF", "ML", "ULS", "MINRES", "DWLS"),
                     rotation = c("oblimin", "none", "varimax", "equamax", "quartimax",
                                  "geominT", "bentlerT", "bifactorT", "promax", "quartimin",
                                  "simplimax", "bentlerQ", "geominQ", "bifactorQ"),
                     se = c("none", "information", "sandwich", "np-boot"),
                     cor_method = c("pearson", "spearman", "kendall", "poly", "tetra",
                                    "fiml"),
                     use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                             "everything", "na.or.complete"),
                     estimate_control = NULL,
                     rotate_control = NULL,
                     b_boot = 1000, ci = .95, seed = NULL, ...,
                     keep_gamma = FALSE, unrot_boot_only = FALSE, error_call = NULL) {
  rlang::local_error_call(error_call)

  # A literal `estimate_control = estimate_control()` default would recurse into its own
  # promise, so the controls default to NULL and are built here.
  if (is.null(estimate_control)) estimate_control <- estimate_control()
  if (is.null(rotate_control)) rotate_control <- rotate_control()

  x <- .assert_cor_input(x)

  if (missing(n_factors)) {
    # e.g. `nfactors`, the name in psych::fa()
    unknown <- setdiff(...names(), c("", .rotation_extra_union))
    cli::cli_abort(
      c("{.arg n_factors} is required.",
        "x" = if (length(unknown) > 0L) {
          "{.arg {unknown}} {?is/are} not {?an argument/arguments} of {.fn efa_fit}."
        },
        "i" = "Use {.fn efa_retain} to decide how many factors to extract."),
      class = "efa_missing_n_factors"
    )
  }
  # A retention object holds one suggested count per criterion or variant, so name the
  # component that holds them and ask the reader to choose.
  if (inherits(n_factors, c("efa_retain", "efa_retention"))) {
    n_suggested <- length(n_factors$n_factors)
    cli::cli_abort(
      c("{.arg n_factors} must be a single count, not an {.cls {class(n_factors)[[1]]}} object.",
        "i" = "Its {.code $n_factors} holds {n_suggested} suggested count{?s}; supply
               {?it/one of them}."),
      class = "efa_n_factors_object"
    )
  }

  estimator <- .match_arg_ci(estimator)
  # "MINRES" is an alias of "ULS"; the settings report the canonical name, and the errors
  # repeat the name that was given.
  estimator_requested <- estimator
  if (estimator == "MINRES") estimator <- "ULS"
  # A single factor cannot be rotated, so the default rotation becomes "none" there without
  # the warning that an explicit rotation request gives.
  if (missing(rotation) && isTRUE(n_factors == 1)) rotation <- "none"
  rotation <- .match_arg_ci(rotation)
  se <- .match_arg_ci(se)
  use <- .match_arg_ci(use)
  cor_method <- .match_arg_ci(cor_method)

  .assert_estimate_control(estimate_control)
  .assert_rotate_control(rotate_control)
  ec <- estimate_control
  rc <- rotate_control
  # Deprecated: the rotation-engine extras in `...` are forwarded to rotate_control() with a
  # warning; the dots win on a name clash.
  if (...length() > 0L) {
    dots <- list(...)
    nms <- names(dots) %||% rep("", length(dots))
    .reject_flat_knobs(nms, fn = "efa_fit")
    # Only the extras that the selected rotation reads are accepted.
    allowed <- .rotation_dot_extras(rotation)
    bad <- setdiff(nms, allowed)
    if (length(bad) > 0L) {
      named_bad <- bad[nzchar(bad)]
      cli::cli_abort(
        c(if (length(named_bad) > 0L) {
          "{.arg {named_bad}} {?is/are} not {?an argument/arguments} of {.fn efa_fit} or of
           the {.val {rotation}} rotation."
        } else {
          "{.fn efa_fit} got more arguments without a name than it has."
        },
        "i" = if (any(named_bad %in% .rotation_extra_union) && length(allowed) > 0L) {
          "The {.val {rotation}} rotation reads only {.arg {allowed}}. Give them to
           {.fn rotate_control}."
        } else if (any(named_bad %in% .rotation_extra_union)) {
          "The {.val {rotation}} rotation reads no rotation-engine arguments."
        } else if (length(named_bad) == 0L) {
          "Give the arguments by name."
        } else {
          "Check for a misspelled argument name."
        }),
        class = "efa_unused_dots"
      )
    }
    .assert_rotation_extras(dots)
    lifecycle::deprecate_warn("1.2.0", "efa_fit(...)", "rotate_control()")
    rc$extra_args <- utils::modifyList(rc$extra_args, dots)
  }

  if (is.na(ec$start_method) && estimator == "ML") {
    cli::cli_abort(
      c("{.arg start_method} must be set when {.code estimator = \"ML\"}.",
        "i" = "Set {.arg start_method} to {.val psych} or {.val factanal}."),
      class = "efa_ml_start_missing"
    )
  }

  .assert_args({
    checkmate::assert_count(n_factors)
    # 0 is an impossible sample size, not an unknown one; NA means "unknown".
    checkmate::assert_count(n_obs, positive = TRUE, na.ok = TRUE)
  })
  .assert_boot_args(b_boot, ci, seed, null_ok = FALSE)

  # The common factor model needs at least one factor and fewer factors than variables. Check
  # both here, so that the bound checks of the compiled fitters are never the user-facing error.
  n_vars <- ncol(x)
  range_hint <- if (n_vars > 1) " The admissible range is 1 to {n_vars - 1}." else ""
  if (n_factors < 1) {
    cli::cli_abort(
      c("{.arg n_factors} must be at least 1.",
        "x" = paste0("You requested {n_factors} factor{?s}.", range_hint),
        "i" = "A factor retention criterion that returns 0 means no factor is worth
               extracting, so there is no exploratory factor model to fit."),
      class = "efa_too_few_factors"
    )
  }
  if (n_factors >= n_vars) {
    cli::cli_abort(
      c("{.arg n_factors} must be smaller than the number of variables.",
        "x" = paste0("You requested {n_factors} factor{?s} for {n_vars} variable{?s}.",
                     range_hint),
        "i" = "Extract fewer factors."),
      class = "efa_too_many_factors"
    )
  }

  is_cormat <- .is_cormat(x)
  .check_fit_support(estimator, rotation, se, cor_method, is_cormat,
                     requested = estimator_requested)
  # Analytic standard errors scale with N, which a correlation matrix does not carry.
  if (se == "information" && is_cormat && is.na(n_obs)) {
    cli::cli_abort(
      c("{.code se = \"information\"} requires the sample size.",
        "i" = "Supply {.arg n_obs} when {.arg x} is a correlation matrix."),
      class = "efa_se_no_n"
    )
  }
  if (cor_method == "fiml" && use != "pairwise.complete.obs") {
    cli::cli_warn(
      c("{.arg use} is ignored when {.code cor_method = \"fiml\"}.",
        "i" = "FIML uses every case and handles the missing values itself, so
               {.code use = {.val {use}}} has no effect."),
      class = "efa_fiml_use_ignored"
    )
  }

  # A fixed seed makes the whole fit reproducible (the random starts of the rotation and the
  # bootstrap resamples) and leaves the caller's random-number stream as it was.
  .set_local_seed(seed)

  # Only PAF can start from a singular matrix (the SMCs of .smc_singular()), so only the psych
  # preset with PAF skips the check. The bootstrap replicates use the same two checks.
  check_singular <- !(ec$type == "psych" && estimator == "PAF")
  posdef_abort <- ec$type == "SPSS"
  prep <- .prepare_cor_input(x, N = n_obs, use = use, cor_method = cor_method,
                             N_policy = "optional",
                             # The sandwich and the DWLS scaled chi-square need the full
                             # asymptotic covariance of the correlations; its diagonal gives
                             # the DWLS weights.
                             acov = if ((se == "sandwich" && cor_method != "fiml") ||
                                        estimator == "DWLS") "full" else "none",
                             dwls = estimator == "DWLS",
                             fiml_max_iter = ec$fiml_max_iter, fiml_tol = ec$fiml_tol,
                             check_singular = check_singular, posdef_abort = posdef_abort)
  N <- prep$N
  nt_chisq <- is_cormat || .has_nt_chisq(cor_method)

  .warn_pairwise_n(
    prep,
    # Without a normal-theory chi-square, the fit has no analytic standard errors either.
    effect = if (nt_chisq) {
      "The chi-square test therefore rejects the model too often, and the standard errors
       are too small."
    },
    hint = if (.is_poly_cor(cor_method)) {
      "For ordinal data with missing values, use multiple imputation with {.fn efa_mi}."
    } else {
      "For data with missing values, use {.code cor_method = \"fiml\"}."
    })

  # The EM moments and the raw data feed the two-stage FIML fit indices.
  fiml_pt <- if (cor_method == "fiml") c(list(data = x), prep$fiml)
  # An analytic-SE fit needs the saturated FIML covariance of the correlations twice (for the
  # scaled chi-square and for the sandwich), so build it once here. NULL on a degenerate
  # covariance, where each consumer recomputes it with its own guard.
  if (!is.null(fiml_pt) && se %in% c("information", "sandwich")) {
    fiml_pt$acov_cor <- tryCatch(
      .fiml_saturated_acov(fiml_pt$data, fiml_pt$mu, fiml_pt$sigma)$cor,
      error = function(e) NULL)
  }

  boot_rep <- NULL
  boot_idx <- NULL
  if (se == "np-boot") {
    # Resample the cases R was computed from (Efron & Tibshirani, 1993): the complete cases
    # under listwise deletion and for DWLS, the rows with at least one observed value under
    # FIML, and every row otherwise.
    rows <- if (cor_method == "fiml") {
      which(rowSums(!is.na(x)) > 0L)
    } else if (.is_listwise_use(use) || estimator == "DWLS") {
      which(stats::complete.cases(x))
    } else {
      seq_len(nrow(x))
    }
    # Draw all resamples here, in a fixed order, so that a seeded bootstrap gives the same
    # result for any number of parallel workers. The workers compute the correlations.
    boot_idx <- lapply(seq_len(b_boot), function(i) sample(rows, size = N, replace = TRUE))
    # Without missing values, "everything" gives the same correlations up to rounding, and
    # stats::cor() is much faster than with pairwise deletion. A criterion rotation can end in
    # another local optimum after a change in the last digit, so its replicates keep `use`.
    boot_use <- if (rotation %in% c("none", "varimax", "promax") && !anyNA(x)) {
      "everything"
    } else {
      use
    }
    boot_rep <- .boot_rep_maker(x, cor_method = cor_method, use = boot_use,
                                dwls = estimator == "DWLS",
                                fiml_max_iter = ec$fiml_max_iter, fiml_tol = ec$fiml_tol,
                                check_singular = check_singular, posdef_abort = posdef_abort)
  }

  out <- .efa_core(
    R = prep$R, N = N, weights = prep$weights, Gamma = prep$Gamma, fiml = fiml_pt,
    boot_rep = boot_rep, boot_idx = boot_idx, np_boot = se == "np-boot", b_boot = b_boot,
    estimator = estimator, rotation = rotation, estimate_control = ec, rotate_control = rc,
    n_factors = n_factors, se = se, ci = ci, use = use, cor_method = cor_method,
    unrot_boot_only = unrot_boot_only, nt_chisq = nt_chisq)

  # Bootstrap intervals of RMSEA, CFI, and TLI from transformed cases (.yhy_fit_boot()). The
  # transformation is linear, so it needs Pearson correlations.
  if (se == "np-boot" && cor_method == "pearson" && !unrot_boot_only) {
    out <- .yhy_fit_boot(out, x, rows, boot_idx, ci = ci,
                         check_singular = check_singular, posdef_abort = posdef_abort,
                         estimate_control = ec, method = estimator, n_factors = n_factors,
                         N = N)
  }

  # Provenance that .efa_core() cannot see: what `x` was and how the run was seeded.
  # `cor_method` keeps the requested value; `cor_method_used` says what actually ran.
  out$settings <- append(
    out$settings,
    list(input_type = if (is_cormat) "correlation" else "raw",
         cor_method_used = if (is_cormat) NA_character_ else cor_method),
    after = match("cor_method", names(out$settings)))
  out$settings <- append(out$settings, list(seed = seed),
                         after = match("ci", names(out$settings)))

  # The means and standard deviations of the variables, over the cases behind the correlations,
  # with which efa_scores() standardizes the data. An asymptotic covariance (se = "sandwich",
  # DWLS) restricts the correlations to the complete cases.
  if (!is_cormat) {
    if (cor_method == "fiml") {
      moments <- cbind(mean = prep$fiml$mu, sd = sqrt(diag(prep$fiml$sigma)))
    } else {
      xm <- data.matrix(x)
      if (.is_listwise_use(use) || se == "sandwich" || estimator == "DWLS") {
        xm <- xm[stats::complete.cases(xm), , drop = FALSE]
      }
      moments <- cbind(mean = colMeans(xm, na.rm = TRUE),
                       sd = apply(xm, 2L, stats::sd, na.rm = TRUE))
    }
    # The range of the category codes lets efa_scores() find data with another coding, for
    # example the labels 0, 1, ... of ordered factors, whose codes here are 1, 2, ...
    if (.is_poly_cor(cor_method)) {
      codes <- apply(data.matrix(x), 2L, range, na.rm = TRUE)
      moments <- cbind(moments, min = codes[1L, ], max = codes[2L, ])
    }
    rownames(moments) <- colnames(out$orig_R)
    out$item_moments <- moments
    # With these standard deviations, efa_reliability() describes the sum of the raw scores.
    # Pairwise correlations have no common set of cases, so D R D would not be a covariance
    # matrix of one sample; they get no `item_sd`.
    if (cor_method == "fiml" || (cor_method == "pearson" && !anyNA(xm))) {
      out$item_sd <- moments[, "sd"]
    }
  }
  # The asymptotic covariance of the correlations is large (about 11 MB at p = 50) and only
  # efa_mi() reads it, so it is kept only on request.
  if (!keep_gamma) out$Gamma <- NULL
  out
}

# Reject the estimator, rotation, standard-error, and correlation-method combinations that
# efa_fit() cannot fit, before any computation. Expected-information SEs come from the ML
# discrepancy and the normal-theory covariance of Pearson (or FIML) correlations. Sandwich SEs
# need a covariance of the correlations estimated from raw data: the polychoric one, or the
# fourth-moment one of Pearson correlations (Browne, 1984), which goes with ML or ULS. Neither
# analytic method has a rotation Jacobian for promax (a two-step target rotation) or simplimax
# (a non-smooth criterion).
.check_fit_support <- function(estimator, rotation, se, cor_method, is_cormat,
                               requested = estimator, call = rlang::caller_env()) {
  stop_fit <- function(msg, class = "efa_se_unsupported") {
    cli::cli_abort(msg, class = class, call = call, .envir = parent.frame())
  }
  analytic <- se %in% c("information", "sandwich")
  boot_hint <- "Use {.code se = \"np-boot\"} instead."
  matrix_hint <- "With a correlation matrix, the only standard errors are
                  {.code se = \"information\"}. They need {.code estimator = \"ML\"}, Pearson
                  correlations, {.arg n_obs}, and a rotation other than promax or simplimax. For
                  all other standard errors, supply the raw data."
  dwls_hint <- "Supply raw ordinal data with {.code cor_method = \"poly\"} or {.code \"tetra\"}."

  if (cor_method == "fiml") {
    if (is_cormat) {
      stop_fit(c("{.code cor_method = \"fiml\"} needs raw data, not a correlation matrix.",
                 "i" = "Supply raw data with missing values, or choose another {.arg cor_method}."),
               class = "efa_fiml_needs_raw")
    }
    if (estimator == "DWLS") {
      stop_fit(c("{.code estimator = \"DWLS\"} cannot be used with {.code cor_method = \"fiml\"}.",
                 "i" = "DWLS needs polychoric correlations. With FIML, use {.val ML}, {.val ULS},
                        or {.val PAF}."),
               class = "efa_fiml_unsupported_method")
    }
  }

  # DWLS cannot be used with a matrix at all, so this comes before the checks of `se`.
  if (estimator == "DWLS" && is_cormat) {
    stop_fit(c("{.code estimator = \"DWLS\"} requires a polychoric asymptotic covariance.",
               "x" = "You supplied a correlation matrix, so no asymptotic covariance can be estimated.",
               "i" = dwls_hint),
             class = "efa_dwls_no_acov")
  }
  if (is_cormat && se == "np-boot") {
    stop_fit(c("{.code se = \"np-boot\"} needs raw data, not a correlation matrix.",
               "x" = "A correlation matrix has no cases to resample.",
               "i" = matrix_hint),
             class = "efa_boot_cormat")
  }
  if (is_cormat && se == "sandwich") {
    stop_fit(c("{.code se = \"sandwich\"} needs raw data, not a correlation matrix.",
               "x" = "The sandwich estimates the covariance of the correlations from the cases.",
               "i" = matrix_hint))
  }
  if (is_cormat) boot_hint <- matrix_hint

  if (analytic && rotation %in% c("promax", "simplimax")) {
    stop_fit(c("{.code se = {.val {se}}} is not available with {.code rotation = {.val {rotation}}}.",
               "i" = boot_hint))
  }
  # A converged PAF solution is a stationary point of the ULS criterion, so without Heywood
  # cases ULS gives practically the same solution (ULS keeps the uniquenesses above a floor;
  # PAF does not).
  paf_hint <- "Use {.code estimator = \"ULS\"}, which gives practically the same solution as
               a converged PAF without Heywood cases, or {.code se = \"np-boot\"}."
  if (analytic && cor_method == "fiml" && !estimator %in% c("ML", "ULS")) {
    stop_fit(c("Analytic standard errors with {.code cor_method = \"fiml\"} require
                {.code estimator = \"ML\"} or {.val ULS}.",
               "i" = paf_hint))
  }
  if (se == "information" && cor_method != "fiml") {
    if (estimator != "ML") {
      stop_fit(c("{.code se = \"information\"} is only available for {.code estimator = \"ML\"}.",
                 "x" = "You requested {.code estimator = {.val {requested}}}.",
                 "i" = boot_hint))
    }
    if (cor_method != "pearson") {
      stop_fit(c("{.code se = \"information\"} requires {.code cor_method = \"pearson\"} or {.val fiml}.",
                 "x" = "You requested {.code cor_method = {.val {cor_method}}}.",
                 "i" = "The expected information assumes the normal-theory sampling behaviour of
                        Pearson correlations.",
                 # Spearman and Kendall have no analytic SEs; only the bootstrap remains.
                 "i" = if (.is_poly_cor(cor_method) && is_cormat) {
                   "Supply the raw data and use {.code se = \"sandwich\"}."
                 } else if (.is_poly_cor(cor_method)) {
                   "Use {.code se = \"sandwich\"} for {.val {cor_method}}."
                 } else if (is_cormat) {
                   "Supply the raw data and use {.code se = \"np-boot\"}."
                 } else {
                   boot_hint
                 }))
    }
  }
  if (se == "sandwich" && cor_method != "fiml") {
    if (estimator == "PAF") {
      stop_fit(c("{.code se = \"sandwich\"} is not available for {.code estimator = \"PAF\"}.",
                 "i" = paf_hint))
    }
    if (!.is_poly_cor(cor_method) && !(cor_method == "pearson" && estimator %in% c("ML", "ULS"))) {
      stop_fit(c("{.code se = \"sandwich\"} is not available for this correlation and estimator.",
                 "x" = "You requested {.code cor_method = {.val {cor_method}}} with
                        {.code estimator = {.val {requested}}}.",
                 "i" = "Use {.code cor_method = \"poly\"} or {.val tetra} (any estimator but PAF),
                        or {.code cor_method = \"pearson\"} with {.val ML} or {.val ULS}.
                        Otherwise, use {.code se = \"np-boot\"}."))
    }
  }

  if (estimator == "DWLS" && !.is_poly_cor(cor_method)) {
    stop_fit(c("{.code estimator = \"DWLS\"} requires a polychoric asymptotic covariance.",
               "x" = "{.code cor_method = {.val {cor_method}}} does not produce one.",
               "i" = dwls_hint),
             class = "efa_dwls_no_acov")
  }

  invisible(NULL)
}

# Explanation for a non-zero optimiser convergence code, branched on what the code means:
# 1 is the fixed iteration limit, 51 and 52 are L-BFGS-B's line-search warning and error
# (which are not iteration limits and are not fixed by running longer).
.nonconvergence_cause <- function(convergence) {
  if (isTRUE(convergence == 1)) {
    paste("It reached the optimiser's fixed iteration limit before meeting the",
          "convergence tolerance; that limit is not user-adjustable.")
  } else if (isTRUE(convergence %in% c(51, 52))) {
    paste("The bounded optimiser's line search failed, which typically means the",
          "objective is flat or ill-conditioned near the point it stopped at.")
  } else {
    "It stopped before meeting the convergence tolerance."
  }
}

# Give a fitted solution its class, after a check that the slots that the efa methods and the
# functions that take an efa object read are not NULL. `subclass` goes before c("efa", "EFA").
# A missing slot is a defect in EFAtools.
.new_efa <- function(x, subclass = character()) {
  required <- c("orig_R", "h2", "unrot_loadings", "vars_accounted", "fit_indices",
                "model_implied_R", "residuals", "settings")
  missing_slots <- required[vapply(x[required], is.null, logical(1))]
  if (length(missing_slots) > 0L) {
    cli::cli_abort("The {.cls efa} result has no {.field {missing_slots}} slot{?s}.",
                   class = "efa_invalid_result", .internal = TRUE)
  }
  class(x) <- c(subclass, "efa", "EFA")
  x
}

# Fit the common-factor model from already-prepared inputs: a correlation matrix R, the
# sample size N, optional DWLS weights, the optional sandwich meat Gamma, the optional FIML
# moments, and -- for the bootstrap -- `boot_rep`, the per-replicate input function from
# .boot_rep_maker(), with `boot_idx`, the list of resample indices it takes. The settings come
# from the two control objects. It is a separate function so that efa_mi() can run the same
# estimate -> rotate -> standard-error pipeline on pooled inputs without the raw-data preparation.
# `nt_chisq = FALSE` withholds the normal-theory chi-square block (.has_nt_chisq()).
.efa_core <- function(R, N, weights = NULL, Gamma = NULL, fiml = NULL, boot_rep = NULL,
                      boot_idx = NULL,
                      np_boot = FALSE, b_boot = 1000, estimator, rotation,
                      estimate_control, rotate_control,
                      n_factors, se = "none", ci = .95,
                      use = "pairwise.complete.obs", cor_method = "pearson",
                      unrot_boot_only = FALSE, nt_chisq = TRUE) {

  type <- estimate_control$type
  # A control object saved by an earlier version has no `sandwich_bread`.
  sandwich_bread <- estimate_control$sandwich_bread %||% "observed"

  m <- ncol(R)
  df <- .efa_df(m, n_factors)

  if(df < 0){

    chisq_block <- .fit_unavailable_text("chisq_block")
    residuals_kept <- .fit_unavailable_text("residuals_kept")
    not_identification <- .fit_unavailable_text("residuals_not_identification")
    cli::cli_warn(
      c("The model is underidentified ({.code df = {df}}); {chisq_block}.",
        "!" = "{residuals_kept}",
        "!" = "{not_identification}",
        "i" = "Use fewer factors or more indicators."),
      class = "efa_underidentified"
    )

  } else if (df == 0){

    cli::cli_warn(
      c("The model is just identified ({.code df = 0}).",
        "i" = "Consider fewer factors or more indicators."),
      class = "efa_just_identified"
    )

  }

  if (estimator != "PAF" && type == "SPSS") {
    cli::cli_warn(
      c("Only {.val PAF} is validated against the SPSS implementation.",
        "i" = "{.val {estimator}} results may differ from those returned by SPSS."),
      class = "efa_spss_method_untested"
    )
  }

  if (is.na(N)) {
    cli::cli_warn(
      c("The sample size is {.val NA}; not all fit indices could be computed.",
        "i" = "Provide the sample size ({.arg n_obs}) or raw data to compute all fit indices."),
      class = "efa_fit_na_n"
    )
  } else if (estimator != "DWLS" && is.null(fiml) && se != "sandwich" && nt_chisq &&
             df >= 0 && .bartlett_mult(N, m, n_factors) <= 0) {
    # A very small N turns Bartlett's multiplier non-positive, so .gof() leaves the chi-square
    # block undefined. Warn here, not in .gof(), which runs once per bootstrap replicate. The
    # FIML statistic has no Bartlett correction, and the sandwich refills the block with a
    # scaled statistic or gives its own warning (below).
    chisq_block <- .fit_unavailable_text("chisq_block")
    mult_note <- .fit_unavailable_text("bartlett_mult", N = N, p = m, q = n_factors)
    residuals_kept <- .fit_unavailable_text("residuals_kept")
    cli::cli_warn(
      c("The sample size is too small for the small-sample correction; {chisq_block}.",
        "i" = "{mult_note}",
        "i" = "{residuals_kept}"),
      class = "efa_fit_indices_undefined"
    )
  }

  fit_out <- .estimate_from_control(R, estimate_control, method = estimator,
                                    n_factors = n_factors, N = N, weights = weights,
                                    fiml = fiml)

  # Heywood cases and non-convergence of the point estimate; the bootstrap replicates suppress
  # their own warnings (PAF warns about non-convergence from inside .PAF()).
  if (length(fit_out$heywood) > 0) {
    # Fall back to the indices if the correlation matrix carried no variable names.
    heywood_vars <- names(fit_out$heywood) %||% as.character(fit_out$heywood)
    bound <- .uniqueness_floor
    cli::cli_warn(
      c(paste("{cli::qty(heywood_vars)}Heywood case{?s} detected for {.val {heywood_vars}}:",
              "a communality of 1 or more, or an estimated uniqueness at its lower bound",
              "({bound})."),
        "i" = "Interpret the affected loadings and uniquenesses with caution."),
      class = "efa_heywood"
    )
  }

  if (estimator != "PAF" && isTRUE(fit_out$convergence != 0)) {
    cli::cli_warn(
      c("The {.val {estimator}} optimiser did not converge (convergence code {fit_out$convergence}).",
        "i" = paste(.nonconvergence_cause(fit_out$convergence),
                    "The results may not be interpretable."),
        "i" = paste("Try extracting fewer factors, or check the correlation matrix for",
                    "near-collinear variables.")),
      class = "efa_nonconvergence"
    )
  }

  # Only the bootstrap produces replicate fits; the analytic SE methods leave this NULL.
  boot_fits <- NULL
  if (isTRUE(np_boot)) {
    # Each replicate fits only the quantities the bootstrap aggregation reads (lean = TRUE).
    # Its fit indices are not read: efa_fit() bootstraps them separately (.yhy_fit_boot()).
    boot_fits <- .boot_fun(boot_rep, boot_idx, .estimate_from_control,
                           estimate_control = estimate_control, method = estimator,
                           n_factors = n_factors, N = N, lean = TRUE, gof = FALSE)
  }

  rot_out <- NULL
  boot_rot <- "none"
  if (rotation != "none") {
    if (rotate_control$type == "SPSS" && !rotation %in% c("promax", "varimax")) {
      cli::cli_warn(
        c("Only the {.val promax} and {.val varimax} rotations are validated against the SPSS implementation.",
          "i" = "{.val {rotation}} results may differ from those returned by SPSS."),
        class = "efa_spss_rotation_untested"
      )
    }
    rot_out <- .rotate_from_control(fit_out$unrot_loadings, rotation, rotate_control,
                                    rotate_control$random_starts)
    boot_rot <- .rotation_family(rotation)
  }

  settings_EFA <- list(
    estimator = estimator,
    # back-compat alias: the output settings keep the former field name alongside the
    # current one, as they do for the frozen P_type/randomStarts rotate keys
    method = estimator,
    rotation = rotation,
    type = type,
    n_factors = n_factors,
    N = N,
    use = use,
    cor_method = cor_method,
    se = se,
    sandwich_bread = sandwich_bread,
    b_boot = b_boot,
    ci = ci
  )
  # The single-factor fallback of .rotate_model() returns NULL slots (Phi, Structure,
  # vars_accounted_rot); leave them out, as for an unrotated fit.
  drop_slots <- function(l) l[names(l) != "settings" & !vapply(l, is.null, logical(1))]
  output <- c(drop_slots(fit_out), drop_slots(rot_out),
              list(settings = c(settings_EFA, fit_out$settings, rot_out$settings)))

  # Stage-1 diagnostics of the FIML correlation, kept on the object because callers that
  # suppress per-fit warnings would otherwise lose the EM's non-convergence.
  if (!is.null(fiml)) {
    output$fiml <- list(converged = fiml$converged, iter = fiml$iter,
                        n_patterns = fiml$n_patterns, n = fiml$n)
  }

  # The unrotated loading covariance (filled below for the analytic SEs) and the covariance of
  # the correlations (sandwich only) stay present-but-NULL elsewhere, for efa_mi(); efa_fit()
  # drops `Gamma` unless efa_mi() asks for it.
  output["vcov_unrot_loadings"] <- list(NULL)
  output["Gamma"] <- list(if (se == "sandwich") Gamma)

  # The sandwich returns the robust scaled chi-square with its SEs; a DWLS fit without the
  # sandwich forms the same statistic from the full covariance of the correlations.
  scaled_test <- NULL
  scaled_fit <- se == "sandwich" || estimator == "DWLS"
  if (scaled_fit && se != "sandwich") {
    scaled_test <- .scaled_test_only(fit_out, N, Gamma, estimator)
  }

  if (se != "none") {
    if (rotation == "none") {
      L_rot <- NULL
      rot_info <- NULL
    } else {
      L_rot <- rot_out$rot_loadings
      # Analytic rotated SEs re-solve the rotation when finite-differencing its Jacobian, so they
      # need the converged transformation, the factor correlations, the resolved Kaiser-
      # normalization flag, and the criterion's tuning arguments (the same `.gpf_crit` defaults the
      # rotation itself used). The bootstrap rotates each replicate again: five random starts are
      # enough, because its first start is near the sample solution (.rotate_matched()).
      rot_info <- if (se %in% c("information", "sandwich")) {
        list(rotation = rotation,
             rotmat = rot_out$rotmat,
             rot_loadings = rot_out$rot_loadings,
             Phi = rot_out$Phi,
             normalize = rot_out$settings$normalize,
             crit_args = list(gam = .gpf_crit(rotate_control$extra_args, "gam", 0),
                              delta = .gpf_crit(rotate_control$extra_args, "delta", 0.01)))
      } else {
        list(Phi = rot_out$Phi,
             Structure = rot_out$Structure,
             rotate = function(L) {
               .rotate_from_control(L, rotation, rotate_control,
                                    min(rotate_control$random_starts, 5))
             })
      }
    }
    # efa_group() reads only the unrotated replicates, so it skips the rotated alignment.
    if (unrot_boot_only) boot_rot <- "none"
    boot_out <- .compute_se_ci(fit_out, L_rot, se_method = se,
                               boot_fits = boot_fits, boot_rot = boot_rot,
                               ci = ci, b = b_boot, N = N, rot_info = rot_info,
                               gamma = Gamma, method = estimator, fiml = fiml,
                               bread = sandwich_bread)
    # The sandwich also returns the robust scaled chi-square block; it is patched into the
    # fit indices below rather than carried in the SE schema, so strip it before merging.
    if (se == "sandwich") scaled_test <- boot_out$scaled_test
    boot_out$scaled_test <- NULL
    output$SE <- boot_out$SE
    output$CI <- boot_out$CI
    # Single-bracket assignment keeps a present-but-NULL slot where the method has none.
    output["replicates"] <- list(boot_out$replicates)
    output["vcov_unrot_loadings"] <- list(boot_out$vcov_unrot_loadings)
    # Only the bootstrap gives an SE for every residual. The diagonal (residual 0, SE 0)
    # is set to 0 instead of NaN.
    if (!is.null(boot_out$SE$residuals)) {
      std_resid <- output$residuals / boot_out$SE$residuals
      diag(std_resid) <- 0
      output$standardized_residuals <- std_resid
    }
  }

  # Fill the chi-square block of the fit indices with the robust scaled chi-square
  # (Satorra-Bentler / scaled-shifted): .gof() leaves it undefined for DWLS, and for
  # ML/ULS the unscaled discrepancy chi-square is not robust to non-normal or ordinal data.
  if (scaled_fit && !is.null(scaled_test)) {
    output$fit_indices <- .apply_scaled_test(output$fit_indices, scaled_test, N)
  } else if ((scaled_fit || !nt_chisq) && is.null(fiml) &&
             isTRUE(output$fit_indices$df >= 0) && !is.na(N)) {
    # No scaled test: it was not requested, the model is just identified (df = 0), or the test
    # could not be formed (an unusable Gamma or bordered information matrix, or degenerate trace
    # coefficients). The normal-theory statistics that .gof() gives (model and baseline) assume
    # the sample correlations have the Wishart covariance. `se = "sandwich"` does not assume it,
    # and polychoric, tetrachoric, and Kendall correlations do not have it, so these statistics
    # are not a valid substitute: report the chi-square block as NA. The FIML fallback
    # (.gof()) differs: its plain statistic is the likelihood ratio of the fitted estimator.
    output$fit_indices <- .drop_chisq_block(output$fit_indices)
    # A just-identified model has no test of fit to lose, so it gets no warning.
    if (df > 0 && !scaled_fit) {
      .warn_no_nt_chisq(cor_method)
    } else if (df > 0) {
      chisq_block <- .fit_unavailable_text("chisq_block")
      cli::cli_warn(
        c("The scaled chi-square could not be formed, so {chisq_block}.",
          "i" = .fit_unavailable_text("residuals_kept"),
          "i" = if (cor_method == "pearson") {
            "For multivariate normal data, refit without {.code se = \"sandwich\"} to get the
             normal-theory chi-square."
          }),
        class = "efa_scaled_chisq_unavailable"
      )
    }
  }

  .new_efa(output)

}



# Check the bootstrap arguments that efa_fit(), efa_reliability(), and efa_item_analysis() share.
# In the last two, `b_boot = NULL` means no bootstrap.
.assert_boot_args <- function(b_boot, ci, seed, null_ok = TRUE, call = rlang::caller_env()) {
  .assert_args({
    checkmate::assert_integerish(b_boot, len = 1, any.missing = FALSE, null.ok = null_ok)
    checkmate::assert_number(ci)
    checkmate::assert_int(seed, null.ok = TRUE)
  }, call = call)
  # A bootstrap standard error is the spread across replicates, so it needs two of them.
  if (!is.null(b_boot) && b_boot < 2) {
    cli::cli_abort(
      c("{.arg b_boot} must be at least 2.",
        "x" = "You supplied {.arg b_boot} = {b_boot}.",
        "i" = "A bootstrap standard error is the spread across replicates and is undefined below
               two of them. A usual value is {.val {1000}}."),
      class = "efa_b_boot_too_small", call = call
    )
  }
  # At ci = 1 every Wald bound is infinite, and at ci = 0 every interval has zero width.
  if (ci <= 0 || ci >= 1) {
    cli::cli_abort(
      c("{.arg ci} must be greater than 0 and smaller than 1.",
        "x" = "You supplied {.arg ci} = {ci}.",
        "i" = "At 1 every analytic bound is infinite, and at 0 every interval has zero width.
               The default is {.val {0.95}}."),
      class = "efa_ci_out_of_bounds", call = call
    )
  }
}

# Build the per-replicate input of the case bootstrap: a function of the resample's row indices
# that computes its correlation matrix (plus the DWLS weights). It runs inside
# the parallel workers, because polychoric and FIML correlations take much longer than the fit to
# them. It closes over the raw data only, so a parallel plan sends the data once; the indices
# travel as the elements of the parallel map, so each worker gets only its own share. The matrix
# is screened and smoothed as the point estimate is (.screen_cor(), with the same
# `check_singular` and `posdef_abort`), so every replicate uses the same estimator. A resample
# that the point estimate would refuse, or a degenerate one (a constant column, a failed
# polychoric or EM estimation), gives NULL, and the replicate is dropped.
.boot_rep_maker <- function(x, cor_method, use, dwls, fiml_max_iter, fiml_tol,
                            check_singular = TRUE, posdef_abort = FALSE) {
  force(x); force(cor_method); force(use); force(dwls); force(fiml_max_iter); force(fiml_tol)
  force(check_singular); force(posdef_abort)
  vars <- colnames(x)
  # stats::cor() converts a data frame to a matrix; do it once, not for each resample.
  if (!.is_poly_cor(cor_method) && cor_method != "fiml") x <- as.matrix(x)
  # .cor_complete() repeats only the arithmetic of pairwise deletion.
  complete_pairwise <- cor_method == "pearson" && use == "pairwise.complete.obs" && !anyNA(x)
  function(ind) {
    xi <- x[ind, , drop = FALSE]
    rep_i <- tryCatch(suppressWarnings({
      cor_i <- if (.is_poly_cor(cor_method)) {
        poly <- .polychoric(xi, binary_only = cor_method == "tetra",
                            acov = if (dwls) "diag" else "none", label_acov = FALSE)
        list(R = poly$R, W = if (dwls) .poly_weight_matrix(poly$acov, ncol(xi)))
      } else if (cor_method == "fiml") {
        # The replicate fit indices are not used, so the EM moments that feed the two-stage
        # statistic are not passed on.
        em <- .fiml_em_moments(xi, max_iter = fiml_max_iter, tol = fiml_tol)
        list(R = stats::cov2cor(em$sigma))
      } else {
        list(R = if (complete_pairwise) {
          .cor_complete(xi)
        } else {
          stats::cor(xi, use = .rank_cor_use(xi, use, cor_method), method = cor_method)
        })
      }
      # The DWLS weights stay those of the unsmoothed matrix, as for the point estimate.
      screened <- .screen_cor(cor_i$R, check_singular = check_singular,
                              posdef_abort = posdef_abort)
      if (screened$status %in% c("singular", "not_posdef")) {
        NULL
      } else {
        cor_i$R <- screened$R
        cor_i
      }
    }), error = function(e) NULL)
    if (!is.null(rep_i)) dimnames(rep_i$R) <- list(vars, vars)
    rep_i
  }
}

# Fit the bootstrap replicates, one per element of `units` (the input `boot_rep` takes), in
# parallel across replicates with future.apply; the default plan runs them sequentially.
# future.seed = TRUE gives each replicate its own L'Ecuyer-CMRG stream, so the result does not
# depend on the number of workers. A replicate that cannot be built or fitted is NULL and is
# skipped later. Per-replicate warnings would repeat the same information for every replicate,
# so they are suppressed; non-convergence and the efa_smc_adjusted message are counted and
# reported once. `future_seed = FALSE` is for fits that draw no random numbers: it leaves the
# caller's random-number stream as it was, which future.seed = TRUE advances. `boot_rep` and
# `call_fun` must bring what they need in their own environments: future.globals = FALSE skips the
# search for global variables in their code, which took longer than the fits of 100 replicates.
.boot_fun <- function(boot_rep, units, call_fun, ..., future_seed = TRUE) {
  boot_list <- future.apply::future_lapply(units, .boot_one, boot_rep = boot_rep,
                                           call_fun = call_fun, ..., future.seed = future_seed,
                                           future.globals = FALSE)

  n_smc <- sum(vapply(boot_list, function(b) isTRUE(b$smc), logical(1)))
  boot_list <- lapply(boot_list, function(b) b$fit)
  if (n_smc > 0L) {
    cli::cli_inform(
      c("i" = paste("The correlation matrix was singular or nearly singular in {n_smc} of",
                    "{length(units)} bootstrap replicate{?s}. The initial communality is 1",
                    "for each variable that is a linear combination of the other variables.")),
      class = "efa_smc_adjusted"
    )
  }

  n_nonconverged <- sum(vapply(boot_list,
                               function(fit_i) isTRUE(fit_i$convergence != 0),
                               logical(1)))

  if (n_nonconverged > 0L) {
    cli::cli_warn(
      c("{n_nonconverged} of {length(units)} bootstrap replicate{?s} did not converge.",
        "i" = "Their bootstrap standard errors and confidence intervals may be unreliable."),
      class = "efa_boot_nonconvergence"
    )
  }

  boot_list
}

# One replicate of .boot_fun(): the fit, and whether it gave the efa_smc_adjusted message. A
# top-level function, so the parallel workers do not receive the resample indices of the others.
.boot_one <- function(unit, boot_rep, call_fun, ...) {
  rep_i <- boot_rep(unit)
  if (is.null(rep_i)) return(NULL)
  smc <- FALSE
  fit <- tryCatch(suppressWarnings(withCallingHandlers(
    call_fun(rep_i$R, ..., weights = rep_i$W),
    efa_smc_adjusted = function(m) {
      smc <<- TRUE
      invokeRestart("muffleMessage")
    })), error = function(e) NULL)
  list(fit = fit, smc = smc)
}

# Bootstrap intervals of RMSEA, CFI, and TLI (Zhang & Savalei, 2016). A case bootstrap of the raw
# data adds sampling misfit to the misfit the sample already has, so its intervals of these
# indices are shifted toward worse fit. Here the cases are first transformed to the estimated
# misfit (.yhy_transform()) and then resampled with the same row indices as the case bootstrap.
# TLI is CFI rescaled by a constant, so its interval behaves in the same way (Zhang & Savalei,
# 2016, p. 394). The other fit indices get no interval: SRMR had poor coverage under both
# bootstraps, and Zhang and Savalei did not study the others. The replicate fits draw no random
# numbers, so they leave the caller's random-number stream as it was. `check_singular` and
# `posdef_abort` screen the replicates as in .boot_rep_maker(); `...` goes to
# .estimate_from_control(). Returns `out` unchanged where the transformation is undefined: with
# missing values in the analysed cases (it is linear in the cases), without a chi-square, or with
# df <= 0.
.yhy_fit_boot <- function(out, x, rows, boot_idx, ci, check_singular = TRUE,
                          posdef_abort = FALSE, ...) {
  fit <- out$fit_indices
  if (!isTRUE(fit$df > 0) || !is.finite(fit$chi)) return(out)
  x_rows <- data.matrix(x[rows, , drop = FALSE])
  if (anyNA(x_rows)) return(out)
  # The model-implied matrix of the chi-square (.gof()): LL' with a unit diagonal.
  R_hat <- tcrossprod(unclass(out$unrot_loadings))
  diag(R_hat) <- 1
  yhy <- .yhy_transform(scale(x_rows), R_hat, out$settings$N, fit$df)
  if (is.null(yhy)) return(out)

  # The resample indices are row numbers of `x`, so the transformed cases keep those rows.
  x_yhy <- matrix(NA_real_, nrow(x), ncol(x), dimnames = list(NULL, colnames(x)))
  x_yhy[rows, ] <- yhy$data
  boot_rep <- .boot_rep_maker(x_yhy, cor_method = "pearson", use = "everything", dwls = FALSE,
                              fiml_max_iter = NA, fiml_tol = NA,
                              check_singular = check_singular, posdef_abort = posdef_abort)
  # One warning about non-converged replicates and one efa_smc_adjusted message are enough:
  # these fits enter the percentiles in the same way as those of the case bootstrap, which
  # has already given them.
  fits <- suppressMessages(suppressWarnings(
    .boot_fun(boot_rep, boot_idx, .yhy_rep_fit, ..., future_seed = FALSE),
    classes = "efa_boot_nonconvergence"), classes = "efa_smc_adjusted")

  keep <- c("RMSEA", "CFI", "TLI")
  reps <- t(vapply(fits, function(fit_i) {
    if (is.null(fit_i)) rep(NA_real_, length(keep)) else fit_i$fit_indices
  }, numeric(length(keep))))
  colnames(reps) <- keep
  l_ci <- (1 - ci) / 2
  agg <- .array_se_ci(reps, c(l_ci, ci + l_ci), M = 2)
  # Each slot goes before `residuals`, in the same order as the other bootstrap components.
  put <- function(l, value) {
    append(l, list(fit_indices = value), after = match("residuals", names(l)) - 1L)
  }
  out$SE <- put(out$SE, agg$se)
  out$CI <- put(out$CI, agg$ci)
  out$replicates <- put(out$replicates, reps)
  out
}

# One replicate of .yhy_fit_boot(): RMSEA, CFI, and TLI of a lean fit, and its convergence code.
# A top-level function, so the parallel workers do not receive the caller's data with it.
.yhy_rep_fit <- function(R, ...) {
  fit <- .estimate_from_control(R, ..., lean = TRUE)
  list(fit_indices = unlist(fit$fit_indices[c("RMSEA", "CFI", "TLI")]),
       convergence = fit$convergence)
}

# Yuan, Hayashi, and Yanagihara (2007) transformation of the standardized cases `z`, whose
# correlation matrix R is the one the model was fitted to. The transformed cases have the
# correlation matrix
# R_a = a R + (1 - a) R_hat, with R_hat the model-implied matrix (unit diagonal), so R_a also has
# a unit diagonal. `a` makes the ML discrepancy F(R_a, R_hat) equal the estimated misfit
# tau = max(0, F - df / (N - 1)), the noncentrality estimate behind the reported RMSEA and CFI
# (Zhang & Savalei, 2016, eqs. 4 and 11). With d the eigenvalues of R_hat^-1 R,
# F(R_a, R_hat) = g(a) = sum(a (d - 1) - log(1 + a (d - 1))), which increases strictly from
# g(0) = 0 to g(1) = F (YHY, Theorem 2), so a is in [0, 1]; tau = 0 gives a = 0, the Bollen-Stine
# population (YHY, p. 275). The fitted solution also fits R_a best, because the ML and
# least-squares estimating equations are linear in R (YHY, Theorem 1 and p. 275); this holds for
# PAF too, which converges to a stationary point of the ULS criterion. The square roots are
# symmetric, as in lavaan's bootstrapLavaan(type = "yuan"). Returns the transformed cases and `a`, or NULL when R is
# numerically singular or R_hat is not positive definite.
.yhy_transform <- function(z, R_hat, N, df) {
  # R is taken from the cases, so that the transformed cases have exactly R_a. It needs an
  # inverse square root. The rank tolerance p * eps is the one of .screen_cor(), which
  # explains it; the psych preset of PAF lets a singular R through (smoothed).
  R <- crossprod(z) / (nrow(z) - 1)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) / max(ev) < ncol(R) * .Machine$double.eps) return(NULL)
  U <- tryCatch(chol(R_hat), error = function(e) NULL)
  if (is.null(U)) return(NULL)
  # R_hat = U'U, so U^-T R U^-1 has the eigenvalues of R_hat^-1 R.
  E <- backsolve(U, t(backsolve(U, R, transpose = TRUE)), transpose = TRUE)
  d <- eigen(E, symmetric = TRUE, only.values = TRUE)$values
  g <- function(a) sum(a * (d - 1) - log1p(a * (d - 1)))
  F_hat <- g(1)
  if (!is.finite(F_hat)) return(NULL)
  tau <- max(0, F_hat - df / (N - 1))
  # g(0) - tau = -tau < 0 and g(1) - tau = df / (N - 1) > 0, so the root is bracketed.
  a <- if (tau > 0) {
    stats::uniroot(function(a) g(a) - tau, c(0, 1), tol = 1e-10)$root
  } else {
    0
  }
  R_a <- a * R + (1 - a) * R_hat
  list(data = z %*% .inv_mat_sqrt(R) %*% .mat_sqrt(R_a), a = a)
}
