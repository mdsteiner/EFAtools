#' Exploratory factor analysis on multiple data imputations
#'
#' @author Andreas Soteriades, Markus Steiner
#'
#' @description
#' Fits [efa_fit()] to each of several imputed datasets, aligns the solutions, and
#' pools the estimates, standard errors, and model fit across the imputations.
#'
#' @details
#' Multiple imputation and full-information maximum likelihood (`cor_method = "fiml"`
#' in [efa_fit()]) both assume that the values are missing at random (MAR). FIML is one
#' fit and is the simpler choice when the factor model is the whole analysis. Multiple
#' imputation is more flexible: the imputation model can use variables that are not in
#' the factor model, and the same imputations can be used for other analyses.
#'
#' ## Alignment
#'
#' Factor solutions are unique only up to rotation, so `efa_mi()` puts them into one
#' orientation before it averages them. The reference is the *medoid* imputation, whose
#' unrotated solution is closest to those of all the other imputations. Each rotated
#' solution is aligned to the rotated solution of the medoid by a Procrustes rotation
#' (an oblique one for oblique rotations, so that the factor correlations stay
#' consistent). The mean of the aligned solutions is then rotated once more with the requested
#' rotation, because it still has the rotation of the medoid, with its sampling error. This
#' rotation starts from the mean only. Thus, if the rotation has more than one optimum, the
#' pooled solution can be a local optimum (see `mi_admissibility` in *Value*).
#'
#' By default, the unrotated solutions are matched to that of the medoid by
#' factor order and sign (see `align_unrotated`). Their mean is then rotated so that it
#' satisfies the same identification constraint as the unrotated solution of a single
#' fit. Because the medoid is a property of the set of imputations, the pooled solution
#' does not depend on the order of `data_list` (except with
#' `align_unrotated = "procrustes"`, which aligns the unrotated solutions to the first
#' imputation).
#'
#' ## Pooling
#'
#' The aligned estimates are averaged (see *Alignment*). The structure matrix, the
#' communalities, and the residuals come from the pooled solution and the mean correlation matrix. The standard
#' errors depend on the `se` of the component fits:
#'
#' - `"none"`: no standard errors.
#' - `"information"`: the analytic standard errors are pooled with Rubin's (1987)
#'   rules. For the rotated solution, the within-imputation variance is the squared
#'   standard error of the component fit, matched to the aligned solution by factor order.
#' - `"np-boot"`: the bootstrap standard errors are pooled with Rubin's rules. The bootstrap
#'   samples of each imputation are rotated as in [efa_fit()] and matched to the aligned
#'   solution by factor order and sign. Unless you give `b_boot`, each imputation
#'   draws 200 samples: the samples only estimate the within-imputation variance, which
#'   is then averaged over the imputations.
#' - `"sandwich"`: the two-stage MI2S method (Chung & Cai, 2019; Sriutaisuk et al.,
#'   2025). The correlation matrices and their asymptotic covariances are pooled, and one
#'   model is fitted to the pooled values. Use 20 or more imputations, and about 100 when
#'   much data are missing.
#'
#' The confidence intervals are Wald intervals with Rubin's degrees of freedom, at the
#' level `ci`. If the `"information"` or `"np-boot"` standard errors cannot be pooled, a
#' warning tells you, the point estimates are returned, and `settings$se` is `"none"`.
#'
#' With `"information"` and `"np-boot"`, the intervals of `Phi` can be too low, because oblique
#' rotations underestimate the factor correlations unless the sample is large (see *Standard
#' errors* in [efa_fit()]), and missing data make this bias larger. In a simulation with
#' factor correlations of .40, 500 cases, and 25% missing values (oblimin), the mean estimate
#' was .36, and the 95% intervals contained the true value in about 89% of the samples. With
#' factor correlations of .70, they contained it in only 50 to 60% of the samples.
#'
#' ## Model fit
#'
#' For `estimator = "ML"` with Pearson correlations, the model chi-square is pooled with
#' D4 (Chan & Meng, 2022), as in lavaan.mi: the model is fitted to the mean correlation
#' matrix, and this statistic is corrected for the variance between the imputations. The
#' other estimators have no likelihood, so their chi-square is pooled with D2 (Li et al.,
#' 1991), which can be inaccurate when much information is missing. The p-value comes
#' from the reference F distribution of the pooling method. RMSEA comes from the pooled
#' chi-square, CFI and TLI are the means of the per-imputation values, and SRMR comes
#' from the pooled residuals. If the component fits use `cor_method = "fiml"` or DWLS, RMSEA
#' is also the mean of the per-imputation values, without an interval. The mean CFI and TLI are
#' usually too low, because each imputed data set also has the random variation of its
#' imputations. In a simulation with ML and a correct model (12 items, 3 factors, 300 cases, 8%
#' missing values, 5 imputations), they were .98 and .96 on average, but above .99 for the
#' complete data and with `se = "sandwich"`. AIC, BIC, and ECVI are
#' descriptive values from the pooled chi-square; they are `NA` when the component fits do
#' not give them. With
#' `se = "sandwich"`, all fit indices come from the one fit to the pooled values. For
#' polychoric, tetrachoric, and Kendall correlations, the chi-square and the indices built on
#' it are `NA`, except with DWLS or `se = "sandwich"` (see *Fit indices* in [efa_fit()]).
#'
#' A warning that the component fits give is shown once, with the imputations that
#' gave it.
#'
#' @param data_list A list of two or more imputed datasets: data frames or matrices of
#'   raw data, or correlation matrices (see argument `x` of [efa_fit()]). Raw data
#'   must not contain missing values (also no SPSS user-missing values), except with
#'   `cor_method = "fiml"`. A `mids` object from \pkg{mice} gives its completed data sets.
#' @param p `r lifecycle::badge("deprecated")` Use `ci` instead (through `...`), which
#'   is the confidence level, as in [efa_fit()].
#' @param align_unrotated How the unrotated solutions are aligned:
#'   `"signed_tucker_congruence"` (the default) matches them to the medoid imputation by
#'   factor order and sign, `"procrustes"` rotates them to the first imputation, and
#'   `"none"` does not align them. `"procrustes"` can be more accurate when the unrotated
#'   factors explain almost the same variance; `"none"` is correct only when all
#'   imputations give the same factor order and signs.
#' @param target_method,consensus_args `r lifecycle::badge("deprecated")` Ignored. The
#'   rotated solutions are always aligned to the medoid imputation.
#' @param fit_pool_method `r lifecycle::badge("deprecated")` Ignored. The chi-square is
#'   pooled with D4 for ML on Pearson correlations and with D2 otherwise.
#' @param rmsea_ci_level `r lifecycle::badge("deprecated")` Ignored. The RMSEA interval is
#'   a 90% interval, as in [efa_fit()].
#' @param rmsr_upper `r lifecycle::badge("deprecated")` Ignored.
#' @param procrustes_args A list of [efa_procrustes()] controls for the alignment of the
#'   rotated solutions, for example `oblique_maxit`.
#' @param ... Arguments to [efa_fit()], for example `n_factors`, `estimator`,
#'   `rotation`, `se`, `n_obs`, `estimate_control`, and `rotate_control`. `ci` also sets the
#'   level of the pooled confidence intervals. `seed` seeds the whole call once, so the
#'   result is reproducible and each imputation draws different bootstrap samples.
#'   The former name `N` of `n_obs` still works.
#'
#' @returns A list of class `c("efa_mi", "EFA_POOLED", "efa", "EFA")`. It has the slots
#'   of an [efa_fit()] solution, with pooled values, and these additional slots:
#' \describe{
#' \item{fit_indices}{The pooled fit indices. `pool_method` is the method that pooled the
#'   chi-square (`"D4"` or `"D2"`), and `NA` when no chi-square was pooled or with
#'   `se = "sandwich"`.}
#' \item{MI}{For each pooled family of estimates: the relative increase in variance
#'   (`RIV`), the fraction of missing information (`FMI`), and the degrees of freedom
#'   (`df`). `NULL` with `se = "sandwich"`.}
#' \item{mi_diagnostics}{The pooling of the model chi-square: the statistic `F`, its
#'   reference degrees of freedom `df1` and `df2`, `ARIV`, `FMI`, the mean
#'   per-imputation chi-square `chi_bar_naive`, the same values for the baseline model
#'   (suffix `_null`), and `m`. `chi_cfi` and `chi_null_cfi` are the pooled model and
#'   baseline chi-squares on the (N - 1) scale of RMSEA. `rmsea_averaged` is `TRUE` if
#'   RMSEA is the mean of the per-imputation values; `chi_cfi` and `chi_null_cfi` are then
#'   `NA`. `NULL` with `se = "sandwich"`.}
#' \item{mi_admissibility}{The imputations with Heywood cases (`heywood_imputations`,
#'   and `n_heywood_items` for each imputation), with an extraction that did not
#'   converge (`nonconverged`), and with more than one rotation optimum
#'   (`multiple_optima`; `NULL` when the fits do not record their optima), and the
#'   iterations of each extraction (`iter`). A pooled
#'   solution can be proper although some component fits are not.}
#' \item{fits}{The component [efa_fit()] solutions, in the order of `data_list`.}
#' \item{alignment}{The alignment of the rotated solutions: the medoid imputation
#'   (`anchor`), its rotated solution (`target`), the Procrustes rotations
#'   (`target_rotations`), the imputations without a valid rotation
#'   (`point_rotation_failures`), and whether all rotations `converged`. `NULL` without
#'   a rotation and with `se = "sandwich"`.}
#' \item{mi_fit}{With `se = "sandwich"` only: the fit to the pooled correlation matrix
#'   and asymptotic covariance.}
#' \item{settings}{The settings of the component fits, with `N` the mean N of the
#'   imputations, and `pooled`, `n_imputations`, `component_se` (the `se` of the
#'   component fits), `ci`, and `seed`. `se` is `"none"` if the standard errors could not
#'   be pooled.}
#' }
#' As in [efa_fit()], with a rotation the pooled unrotated loading standard errors can be
#' `NA` without a warning if an orientation is weakly determined. With the default
#' alignment, all of them are then `NA`.
#'
#' @references
#' Chan, K. W., & Meng, X.-L. (2022). Multiple improvements of multiple imputation
#' likelihood ratio tests. *Statistica Sinica*, 32(3), 1489-1514.
#'
#' Chung, S., & Cai, L. (2019). Alternative multiple imputation inference for
#' categorical structural equation modeling. *Multivariate Behavioral
#' Research*, 54(3), 323-337.
#'
#' Li, K. H., Meng, X.-L., Raghunathan, T. E., & Rubin, D. B. (1991).
#' Significance levels from repeated p-values with multiply-imputed data.
#' *Statistica Sinica*, 1(1), 65-92.
#'
#' Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*. Wiley.
#'
#' Sriutaisuk, S., Liu, Y., Chung, S., Kim, H., & Gu, F. (2025). Evaluating
#' imputation-based fit statistics in structural equation modeling with ordinal
#' data: The MI2S approach. *Educational and Psychological Measurement*, 85(1),
#' 82-113.
#'
#' @family factor analysis
#'
#' @export
#'
#' @examples
#' \donttest{
#' if (requireNamespace("mice", quietly = TRUE)) {
#'   # Make 10% of the values missing, then impute them five times.
#'   set.seed(1)
#'   dat <- GRiPS_raw
#'   dat[matrix(runif(prod(dim(dat))) < .1, nrow(dat))] <- NA
#'   imp <- mice::mice(dat, m = 5, printFlag = FALSE)
#'
#'   mod <- efa_mi(imp, n_factors = 1, estimator = "ML", se = "information")
#'   print(mod)
#'
#'   # Pooled standard errors and confidence intervals
#'   summary(mod)
#' }
#' }
efa_mi <- function(data_list,
                   p = lifecycle::deprecated(),
                   target_method = lifecycle::deprecated(),
                   align_unrotated = c("signed_tucker_congruence", "none", "procrustes"),
                   fit_pool_method = lifecycle::deprecated(),
                   consensus_args = lifecycle::deprecated(),
                   procrustes_args = list(),
                   rmsea_ci_level = lifecycle::deprecated(),
                   rmsr_upper = lifecycle::deprecated(),
                   ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_mi")) return(.recall_renamed("efa_mi"))

  efa_args <- list(...)

  # A flat tuning knob or the former `method` spelling in the dots would only surface from
  # inside the first per-imputation fit, with the error attributed to efa_fit(); reject it
  # here so the message names the function the user called.
  .reject_flat_knobs(...names(), fn = "efa_mi")

  # The per-imputation do.call(.efa_fit, ...) binds the dots by R's argument matching,
  # which accepts unique abbreviations of efa_fit()'s formals (e.g. `rotate_c =` for
  # `rotate_control`), but the pooling routes below read `efa_args` by exact name.
  # Canonicalize abbreviated names up front with the same exact-first, unique-prefix
  # matching do.call() applies; ambiguous or unknown names are left untouched and
  # rejected below.
  arg_names <- names(efa_args)
  if (length(arg_names)) {
    efa_fit_formals <- .efa_fit_arg_names()
    canonical <- pmatch(arg_names, efa_fit_formals)
    names(efa_args)[!is.na(canonical)] <- efa_fit_formals[canonical[!is.na(canonical)]]
  }
  # A name that is not an efa_fit() argument would only fail inside the first per-imputation
  # fit; reject it here so the message names efa_mi().
  .reject_unknown_fit_dots(names(efa_args), fn = "efa_mi")

  # A mids object from mice holds the imputations; take the completed data sets from it.
  if (inherits(data_list, "mids")) {
    rlang::check_installed("mice", reason = "to use a `mids` object.")
    data_list <- mice::complete(data_list, "all")
  }

  .assert_args(checkmate::assert_list(data_list, null.ok = FALSE))
  # Arity is asserted here rather than through checkmate's `min.len`, so that too few
  # imputations signal the documented `efa_pooled_min_fits` condition instead of a
  # plain checkmate error.
  if (length(data_list) < 2L) {
    cli::cli_abort(
      c("At least two imputations are required for MI pooling.",
        "i" = "{.arg data_list} has {length(data_list)} element{?s}."),
      class = "efa_pooled_min_fits"
    )
  }
  .assert_args({
    lapply(data_list, checkmate::assert_multi_class, c("matrix", "data.frame"))
    checkmate::assert_list(procrustes_args, null.ok = FALSE)
  })
  .efa_pooled_check_procrustes_args(procrustes_args)
  data_list <- lapply(data_list, .user_na_to_na)
  # Except with FIML, a missing value left in an imputed data set is deleted pairwise or
  # listwise inside the fit, which the pooled variances do not take into account. The
  # value is matched as efa_fit() matches it, so an abbreviation of "fiml" counts too; an
  # invalid value (NA) is left to the error of efa_fit().
  cor_request <- if (is.character(efa_args$cor_method) && length(efa_args$cor_method) == 1L) {
    tryCatch(.match_arg_ci(efa_args$cor_method, eval(formals(efa_fit)$cor_method)),
             efa_bad_choice = function(e) NA_character_)
  }
  if (!identical(cor_request, "fiml") && !identical(cor_request, NA_character_)) {
    # As character, so that cli takes the count, not the values, for the plurals.
    incomplete <- as.character(which(vapply(data_list, anyNA, logical(1))))
    if (length(incomplete) > 0L) {
      cli::cli_abort(
        c("The data sets in {.arg data_list} must not contain missing values.",
          "x" = "Imputation{?s} {incomplete} contain{?s/} missing values.",
          "i" = "Impute the data again, or use {.code cor_method = \"fiml\"}."),
        class = "efa_pooled_incomplete_data"
      )
    }
  }

  # `rmsr_upper` is deprecated and ignored; warn the caller.
  if (lifecycle::is_present(rmsr_upper)) {
    lifecycle::deprecate_warn(
      when = "1.1.0",
      what = "efa_mi(rmsr_upper)",
      details = c(
        "i" = paste("It selected between two RMSR conventions that coincide for a symmetric",
                    "residual matrix, so it never affected the reported RMSR."),
        "i" = paste("RMSR is the root mean square of the unique off-diagonal residuals; SRMR,",
                    "which divides the same sum by the non-redundant elements, is reported",
                    "alongside it.")
      )
    )
  }

  if (lifecycle::is_present(p)) {
    # `p` is the second formal, so a number of factors given by position lands here.
    if (!(checkmate::test_number(p) && p > 0 && p < 1)) {
      cli::cli_abort(
        c("{.arg p} must be a number strictly between 0 and 1.",
          "i" = "To set the number of factors, give it by name, for example
                 {.code efa_mi(data_list, n_factors = 2)}."),
        class = "efa_pooled_bad_ci"
      )
    }
    lifecycle::deprecate_warn("1.2.0", "efa_mi(p)", "efa_mi(ci)",
                              details = "`ci` is the confidence level, as in `efa_fit()`.")
    if (is.null(efa_args$ci)) efa_args$ci <- 1 - p
  }
  if (lifecycle::is_present(fit_pool_method)) {
    lifecycle::deprecate_warn(
      "1.2.0", "efa_mi(fit_pool_method)",
      details = "The chi-square is pooled with D4 for ML on Pearson correlations and with D2 otherwise."
    )
  }
  if (lifecycle::is_present(target_method) || lifecycle::is_present(consensus_args)) {
    lifecycle::deprecate_warn(
      "1.2.0", I("The `target_method` and `consensus_args` arguments of `efa_mi()`"),
      details = "The rotated solutions are always aligned to the medoid imputation."
    )
  }
  if (lifecycle::is_present(rmsea_ci_level)) {
    lifecycle::deprecate_warn("1.2.0", "efa_mi(rmsea_ci_level)",
                              details = "The RMSEA interval is a 90% interval, as in `efa_fit()`.")
  }
  # The pooled level is the component fits' `ci`. Check it here, so that a bad value is not
  # reported as a failed imputation.
  ci <- efa_args$ci %||% .95
  if (!checkmate::test_number(ci) || ci <= 0 || ci >= 1) {
    cli::cli_abort("{.arg ci} must be a number strictly between 0 and 1.",
                   class = "efa_pooled_bad_ci")
  }

  # Bootstrap replicates only estimate the within-imputation variance of the Rubin-pooled
  # Wald intervals, and that variance is averaged over the imputations, so fewer replicates
  # per imputation than a single fit needs give a precise standard error.
  se_request <- if (is.character(efa_args$se) && length(efa_args$se) == 1L) {
    tryCatch(.match_arg_ci(efa_args$se, c("none", "information", "sandwich", "np-boot")),
             efa_bad_choice = function(e) NA_character_)
  }
  if (identical(se_request, "np-boot") && is.null(efa_args$b_boot)) {
    efa_args$b_boot <- 200L
  }

  # Seed once for the whole call, so that the imputations draw different bootstrap
  # resamples and rotation starts; a seed passed on to each fit would repeat the same draws.
  seed <- efa_args$seed
  .assert_args(checkmate::assert_int(seed, null.ok = TRUE))
  efa_args$seed <- NULL
  .set_local_seed(seed)

  align_unrotated <- .match_arg_ci(align_unrotated)

  m_imp <- length(data_list)

  ## -------------------------------------------------------------------------
  ## Fit EFA to each imputed dataset
  ## -------------------------------------------------------------------------

  # Pooling is all-or-nothing, so one unfittable imputation ends the call. Name it:
  # the component condition is raised by efa_fit() and identifies no imputation, which
  # leaves a long `data_list` to be bisected by hand. The original condition is kept as
  # the parent so its own diagnosis stays visible.
  fits <- vector("list", m_imp)
  # The component fits raise the same warning once per imputation; collect them and give
  # each kind once, with the imputations that raised it.
  fit_warnings <- list()
  for (d in seq_len(m_imp)) {
    # The sandwich route pools the per-imputation covariance of the correlations, which
    # efa_fit() otherwise drops.
    fits[[d]] <- withCallingHandlers(
      tryCatch(do.call(.efa_fit, c(list(x = data_list[[d]]), efa_args,
                                   list(keep_gamma = TRUE))),
               error = function(e) e),
      warning = function(w) {
        # The sandwich route reports only the chi-square and the SEs of the pooled fit, which
        # gives its own warnings, so these component warnings are of no interest.
        if (!(identical(se_request, "sandwich") &&
              inherits(w, c("efa_scaled_chisq_unavailable", "efa_se_unreliable")))) {
          fit_warnings[[length(fit_warnings) + 1L]] <<- list(w = w, d = d)
        }
        invokeRestart("muffleWarning")
      }
    )
    if (inherits(fits[[d]], "error")) {
      # Give the warnings collected so far first; they often explain the failure.
      .rethrow_fit_warnings(fit_warnings, m_imp)
      cli::cli_abort(
        c("Imputation {d} could not be fitted.",
          "i" = "Inspect {.code data_list[[{d}]]}, then re-fit or replace it."),
        class = "efa_pooled_fit_failed", parent = fits[[d]]
      )
    }
  }
  .rethrow_fit_warnings(fit_warnings, m_imp)
  # `fits` is returned to the user, so it keeps whatever names `data_list` carried.
  names(fits) <- names(data_list)

  .efa_pooled_check_fits(fits)

  # Select the SE-pooling pathway from the component fits' shared se method. A
  # heterogeneous se cannot be pooled into a single MI estimate, so abort rather
  # than silently producing an uninterpretable mixture.
  route <- .efa_pooled_route(fits)
  if (identical(route, "mixed")) {
    .efa_pooled_mixed_se_abort(fits)
  }

  settings <- fits[[1]]$settings
  estimator <- settings$estimator
  rotation <- settings$rotation
  var_names <- rownames(fits[[1]]$orig_R)
  if (is.null(var_names)) {
    var_names <- colnames(data_list[[1]])
  }

  rotation_type <- if (is.null(rotation)) "none" else .rotation_family(rotation)

  ## -------------------------------------------------------------------------
  ## MI2S route (Chung & Cai 2019; Sriutaisuk et al. 2025): when the component
  ## fits carry sandwich (robust) standard errors, pool the correlation matrix
  ## and the asymptotic covariance of its off-diagonal entries across imputations
  ## and fit a single model on the pooled inputs. The single fit yields native
  ## scaled-shifted chi-square and sandwich SEs that reflect the multiple-
  ## imputation uncertainty, so this path bypasses the per-imputation rotation
  ## alignment and Rubin pooling used by the bootstrap/information routes below.
  ## -------------------------------------------------------------------------
  if (identical(route, "sandwich")) {
    out <- .efa_pooled_mi2s(
      fits = fits, data_list = data_list, efa_args = efa_args,
      settings = settings, estimator = estimator, rotation = rotation,
      rotation_type = rotation_type, align_unrotated = align_unrotated, ci = ci
    )
    out$settings["seed"] <- list(seed)
    return(out)
  }

  ## -------------------------------------------------------------------------
  ## Extract and align unrotated loadings
  ## -------------------------------------------------------------------------

  unrot_loadings <- lapply(.extract_list_object(fits, "unrot_loadings"),
                           .change_class, "matrix")

  # The medoid imputation is the common reference for the alignment. It is a property of
  # the set of imputations, so the pooled solution does not depend on their order. Only the
  # rotated alignment and the default unrotated alignment use it.
  anchor <- if (rotation_type != "none" || align_unrotated == "signed_tucker_congruence") {
    .efa_pooled_medoid_anchor(unrot_loadings)
  }
  aligned_unrot <- .efa_pooled_align_unrotated_list(
    unrot_loadings = unrot_loadings,
    align_unrotated = align_unrotated,
    anchor = anchor
  )
  unrot_loadings_aligned <- aligned_unrot$loadings
  unrot_align_meta       <- aligned_unrot$meta

  mean_unrot_loadings <- .average_matrices(unrot_loadings_aligned)

  ## -------------------------------------------------------------------------
  ## Align rotated loadings and Phi, if a rotation was requested
  ## -------------------------------------------------------------------------

  # A single-factor solution cannot be rotated and has no factor correlations, so
  # an oblique request on one factor is treated as the no-Phi case throughout,
  # matching a single-fit efa_fit() (which returns Phi = NULL for one factor).
  oblique <- rotation_type == "oblique" && ncol(unrot_loadings_aligned[[1]]) >= 2L

  phis <- NULL
  structure_loadings <- NULL

  if (rotation_type != "none") {
    rot_loadings_initial <- lapply(.extract_list_object(fits, "rot_loadings"),
                                   .change_class, "matrix")

    # Align each rotated solution to the rotated solution of the medoid imputation.
    target_rotations <- vector("list", m_imp)
    rot_loadings <- vector("list", m_imp)
    phis <- vector("list", m_imp)
    # One factor is aligned by sign only; an oblique Procrustes is neither
    # needed nor well defined for a single column.
    proc_rotation <- if (oblique) "oblique" else "orthogonal"
    final_target <- rot_loadings_initial[[anchor]]

    point_rotation_failures <- logical(m_imp)
    for (d in seq_len(m_imp)) {
      if (d == anchor) {
        rot_loadings[[d]] <- final_target
        if (oblique) phis[[d]] <- fits[[d]]$Phi
        next
      }
      target_rotations[[d]] <- do.call(
        efa_procrustes,
        c(list(a = unrot_loadings[[d]], target = final_target, rotation = proc_rotation),
          procrustes_args)
      )
      point_rotation_failures[d] <- isFALSE(target_rotations[[d]]$valid)
      rot_loadings[[d]] <- target_rotations[[d]]$loadings
      if (oblique) phis[[d]] <- target_rotations[[d]]$Phi
    }

    if (any(point_rotation_failures)) {
      cli::cli_warn(
        c("At least one fixed-target Procrustes alignment could not be aligned to a valid rotation.",
          "i" = "The pooled point estimates still use the best available {.fn efa_procrustes} alignment; inspect {.code alignment$point_rotation_failures}."),
        class = "efa_pooled_align_failed"
      )
    }

    inner_converged <- vapply(target_rotations[-anchor], function(x) {
      isTRUE(x$valid) && (is.null(x$convergence) || isTRUE(x$convergence))
    }, logical(1L))
    alignment <- list(method = "medoid",
                      anchor = anchor,
                      target = final_target,
                      target_rotations = target_rotations,
                      point_rotation_failures = which(point_rotation_failures),
                      converged = all(inner_converged))

    mean_rot_loadings <- .average_matrices(rot_loadings)
    rownames(mean_rot_loadings) <- var_names
    mean_phis <- if (oblique) .average_matrices(phis)

    # The averaged solution has the rotation of the medoid, and thus the sampling error of the
    # rotation of that one imputation. Rotate it once more with the requested criterion. The
    # averaged solution is the only start: random starts can end in an optimum far from the
    # solutions of the imputations. The model-implied correlations do not change.
    # Simplimax has many local optima, so it must start exactly at the averaged solution. For the
    # other rotations, the start with uncorrelated factors in .rotate_matched() is near enough.
    # The component fits do not run this rotation, so its warnings are given here. Only the
    # warning about a bifactor rotation of two factors would repeat theirs.
    if (ncol(mean_rot_loadings) >= 2L) {
      rotation_warning <- function(w) {
        if (!inherits(w, "efa_bifactor_trivial")) {
          cli::cli_warn("The last rotation of the pooled solution gave a warning.",
                        class = class(w)[1L], parent = w)
        }
        invokeRestart("muffleWarning")
      }
      rotated <- tryCatch({
        L_orth <- if (oblique) mean_rot_loadings %*% t(chol(mean_phis)) else mean_rot_loadings
        withCallingHandlers(
          .rotate_matched(L_orth, mean_rot_loadings, function(L) {
            control <- efa_args$rotate_control %||% rotate_control()
            if (rotation == "simplimax") {
              # The T with L %*% solve(t(T)) equal to the averaged loadings
              control$extra_args$T_init <- t(qr.solve(mean_rot_loadings, L))
            }
            .rotate_from_control(L, rotation, control, random_starts = 0)
          }),
          warning = rotation_warning)
      }, error = function(e) {
        cli::cli_warn(
          c("The pooled solution could not be rotated with {.val {rotation}}.",
            "i" = "The rotated solution is the mean of the aligned solutions of the imputations."),
          class = "efa_pooled_align_failed", parent = e
        )
        NULL
      })
      if (!is.null(rotated)) {
        mean_rot_loadings[] <- rotated$loadings
        if (oblique) mean_phis[] <- rotated$Phi
      }
    }

    if (oblique) {
      # Ensure mean_phis is symmetric (needed, as due to floating point imprecision,
      # the pooled matrix can be asymmetric, leading to issues in downstream checks
      # of matrix symmetry)
      mean_phis <- (mean_phis + t(mean_phis)) / 2
      structure_loadings <- Map(function(L, Phi) L %*% Phi, rot_loadings, phis)
      # Keep Structure parallel to the returned pooled pattern matrix and Phi:
      # it is the plug-in structure of the pooled solution, not the arithmetic
      # mean of the imputation-specific structure matrices.
      mean_structure_loadings <- mean_rot_loadings %*% mean_phis
      dimnames(mean_structure_loadings) <- dimnames(mean_rot_loadings)
    } else {
      mean_structure_loadings <- NULL
    }

  } else {
    rot_loadings <- NULL
    mean_rot_loadings <- NULL
    mean_phis <- NULL
    mean_structure_loadings <- NULL
    alignment <- NULL
  }

  ## -------------------------------------------------------------------------
  ## Pooled observed and model-implied correlation matrices; residuals and RMSR
  ## -------------------------------------------------------------------------

  orig_R_list <- .extract_list_object(fits, "orig_R")

  pooled_orig_R <- .average_matrices(orig_R_list)

  if (oblique) {
    common_R <- mean_rot_loadings %*% mean_phis %*% t(mean_rot_loadings)
  } else if (rotation_type != "none") {
    common_R <- mean_rot_loadings %*% t(mean_rot_loadings)
  } else {
    common_R <- mean_unrot_loadings %*% t(mean_unrot_loadings)
  }

  h2 <- diag(common_R)
  names(h2) <- rownames(common_R)

  model_implied_R <- common_R
  diag(model_implied_R) <- 1
  dimnames(model_implied_R) <- list(var_names, var_names)

  residuals <- pooled_orig_R - model_implied_R
  diag(residuals) <- 0
  dimnames(residuals) <- list(var_names, var_names)

  RMSR <- .rmsr(residuals)

  ## -------------------------------------------------------------------------
  ## Variance-accounted tables
  ## -------------------------------------------------------------------------

  mean_vars_accounted <- .compute_vars(
    L_unrot = mean_unrot_loadings,
    L_rot = mean_unrot_loadings,
    Phi = NULL
  )

  if (oblique) {
    mean_vars_accounted_rot <- .compute_vars(
      L_unrot = mean_unrot_loadings,
      L_rot = mean_rot_loadings,
      Phi = mean_phis
    )
  } else if (rotation_type != "none") {
    mean_vars_accounted_rot <- .compute_vars(
      L_unrot = mean_unrot_loadings,
      L_rot = mean_rot_loadings,
      Phi = NULL
    )
  } else {
    mean_vars_accounted_rot <- NULL
  }

  ## -------------------------------------------------------------------------
  ## Fit indices: residual-based from pooled residuals, chi-square-based via D2
  ## -------------------------------------------------------------------------

  Ns <- .efa_pooled_get_Ns(data_list, fits, efa_args)
  Ns_ok <- Ns[is.finite(Ns)]
  if (length(Ns_ok) == 0L) {
    N_pool <- NA_real_
    cli::cli_warn(
      c("N could not be recovered for any imputation.",
        "i" = "Chi-square-based fit indices cannot be computed."),
      class = "efa_pooled_no_n"
    )
  } else {
    if (length(Ns_ok) < length(Ns)) {
      cli::cli_warn(
        c("N could not be recovered for every imputation.",
          "i" = "Fit indices use the mean of the available Ns."),
        class = "efa_pooled_partial_n"
      )
    }
    if (length(unique(Ns_ok)) > 1L) {
      cli::cli_warn(
        c("The imputed datasets appear to have different N.",
          "i" = "Fit indices use the mean N across imputations."),
        class = "efa_pooled_unequal_n"
      )
    }
    N_pool <- mean(Ns_ok)
  }

  pooled_fit <- .efa_pooled_fit_indices(
    fits = fits,
    pooled_R = pooled_orig_R,
    residuals = residuals,
    RMSR = RMSR,
    N = N_pool,
    Ns = Ns
  )
  fit_indices <- pooled_fit$fit_indices
  mi_diagnostics <- pooled_fit$mi_diagnostics

  ## -------------------------------------------------------------------------
  ## SEs and CIs for pooled MI estimates. Two routes: a bootstrap pool that
  ## requires component-level replicate cubes, and an analytic pool that
  ## consumes the per-imputation closed-form SE matrices populated by
  ## se = "information" via Rubin's (1987) rules.
  ## -------------------------------------------------------------------------

  # The route fixes which pool runs: "information" consumes the per-imputation
  # closed-form SE matrices, "np-boot" the replicate cubes. A pooling failure on
  # either route is non-fatal and falls back to point-estimate-only pooling,
  # signalling the umbrella `efa_pooled_se_unavailable` condition. The "sandwich"
  # route returned via .efa_pooled_mi2s() above, and "none" requests no SEs at all.
  boot_pooled <- NULL
  se_failed <- FALSE
  # Shared fallback: a classed analytic-pool abort becomes a point-estimate-only
  # solution flagged with the umbrella condition. `route` (captured here) resolves
  # to the active route inside each branch, so it labels the warning correctly.
  se_unavailable_handler <- function(e) {
    se_failed <<- TRUE
    .efa_pooled_se_unavailable(route, parent = e)
    NULL
  }
  if (identical(route, "information")) {
    # Catch only the analytic pool's own classed aborts (an unreliable/absent
    # unrotated covariance, or missing alignment metadata) and fall back to
    # point-estimate-only pooling; an unexpected error is a real bug and must
    # propagate rather than be silently downgraded to "se unavailable".
    boot_pooled <- tryCatch(
      .efa_pooled_analytic_pool(
        fits = fits,
        unrot_loadings_aligned = unrot_loadings_aligned,
        align_meta = unrot_align_meta,
        ci = ci,
        align_unrotated = align_unrotated,
        rotation_type = rotation_type,
        rot_loadings = rot_loadings,
        phis = phis,
        structure_loadings = structure_loadings,
        mean_rot_loadings = mean_rot_loadings,
        mean_structure_loadings = mean_structure_loadings,
        mean_phis = mean_phis,
        h2 = h2
      ),
      efa_pooled_unreliable_vcov = se_unavailable_handler,
      efa_pooled_no_vcov = se_unavailable_handler,
      efa_pooled_analytic_align_meta_missing = se_unavailable_handler
    )
  } else if (identical(route, "np-boot")) {
    # The bootstrap pool soft-returns NULL (with its own classed warning) when it
    # cannot pool; that NULL is handled by the fallback check below. It has no
    # classed aborts of its own, so call it directly and let any unexpected error
    # propagate rather than masking it as "se unavailable".
    boot_pooled <- .efa_pooled_bootstrap_pool(
      fits = fits,
      orig_R_list = orig_R_list,
      unrot_loadings_aligned = unrot_loadings_aligned,
      mean_unrot_loadings = mean_unrot_loadings,
      rot_loadings = rot_loadings,
      phis = phis,
      structure_loadings = structure_loadings,
      mean_rot_loadings = mean_rot_loadings,
      mean_structure_loadings = mean_structure_loadings,
      mean_phis = mean_phis,
      rotation_type = rotation_type,
      align_unrotated = align_unrotated,
      h2 = h2,
      residuals = residuals,
      alpha = 1 - ci,
      align_meta = unrot_align_meta
    )
  }

  # A soft failure (the helper returned NULL after emitting its own specific
  # condition, e.g. too few bootstrap replicates) still downgrades to no SE
  # pooling; surface the umbrella condition unless the tryCatch handler already
  # did so for a classed abort.
  if ((identical(route, "information") || identical(route, "np-boot")) &&
      is.null(boot_pooled) && !se_failed) {
    .efa_pooled_se_unavailable(route)
  }

  ## -------------------------------------------------------------------------
  ## Return object
  ## -------------------------------------------------------------------------

  mean_unrot_loadings <- .change_class(mean_unrot_loadings,
                                       c("efa_loadings", "LOADINGS"))
  if (!is.null(mean_rot_loadings)) {
    mean_rot_loadings <- .change_class(mean_rot_loadings,
                                       c("efa_loadings", "LOADINGS"))
  }
  if (!is.null(mean_structure_loadings)) {
    mean_structure_loadings <- .change_class(mean_structure_loadings,
                                             c("efa_loadings", "LOADINGS"))
  }

  settings_pooled <- settings
  settings_pooled$N <- N_pool
  settings_pooled$pooled_N <- N_pool
  settings_pooled$pooled <- TRUE
  settings_pooled$component_se <- settings$se
  # Downgrade se only on the fallback path: a requested se = "information" /
  # "np-boot" whose pooled SEs could not be produced (an `efa_pooled_se_unavailable`
  # warning was emitted above). The se = "none" route never requested SEs, so it
  # keeps "none" without a warning or downgrade. `component_se` retains the
  # requested method so print.efa_mi() can still describe what the component
  # fits used.
  if (is.null(boot_pooled) && !identical(route, "none")) {
    settings_pooled$se <- "none"
  }
  settings_pooled$n_imputations <- m_imp
  settings_pooled$align_unrotated <- align_unrotated
  settings_pooled["seed"] <- list(seed)
  # The rotation of the pooled solution has one start only, so it says nothing about other
  # optima; the optima of the component fits are summarised in `mi_admissibility`.
  settings_pooled$rotation_diagnostics <- NULL
  if (!is.null(boot_pooled) && !is.null(boot_pooled$n_boot)) {
    settings_pooled$b_boot <- boot_pooled$n_boot
  }

  results <- list(
    h2 = h2,
    unrot_loadings = mean_unrot_loadings,
    vars_accounted = mean_vars_accounted,
    fit_indices = fit_indices,
    model_implied_R = model_implied_R,
    residuals = residuals,
    orig_R = pooled_orig_R,
    settings = settings_pooled,
    fits = fits,
    alignment = alignment,
    mi_diagnostics = mi_diagnostics,
    mi_admissibility = .efa_pooled_admissibility(fits)
  )

  if (rotation_type != "none") {
    results$rot_loadings <- mean_rot_loadings
    results$vars_accounted_rot <- mean_vars_accounted_rot
  }

  if (oblique) {
    results$Phi <- mean_phis
    results$Structure <- mean_structure_loadings
  }

  if (!is.null(boot_pooled)) {
    results$SE <- boot_pooled$SE
    results$CI <- boot_pooled$CI
    results$MI <- boot_pooled$MI
    # Single-bracket list assignment preserves a present-but-NULL `replicates`
    # slot on the analytic path, matching the efa_fit() schema contract pinned in
    # test-efa_fit-fields.R; `results$replicates <- NULL` would remove the slot.
    results["replicates"] <- list(boot_pooled$replicates)
    if (!is.null(boot_pooled$SE$residuals)) {
      # The residual diagonal is fixed at 0 with SE 0, so 0/0 would yield NaN on
      # the diagonal; the off-diagonal standardised residuals are the meaningful
      # quantities, so set the diagonal to 0 (matches single-fit efa_fit()).
      std_resid <- results$residuals / boot_pooled$SE$residuals
      diag(std_resid) <- 0
      results$standardized_residuals <- std_resid
    }
  }

  # The trailing legacy classes are load-bearing: "EFA_POOLED" keeps
  # `inherits(x, "EFA_POOLED")` resolving, and "efa"/"EFA" keep the shared print,
  # format, summary, and residuals methods (and the single-fit accessors) working.
  .new_efa(results, subclass = c("efa_mi", "EFA_POOLED"))
}

## =============================================================================
## Internal helpers for efa_mi
## =============================================================================

.efa_pooled_setting_chr <- function(f, name) {
  # A component fit's settings value as a length-1 character (NA when absent), for
  # comparing settings across imputations.
  val <- f$settings[[name]]
  if (is.null(val)) NA_character_ else as.character(val)
}

.rethrow_fit_warnings <- function(records, m, unit = "imputation") {
  # Signal each kind of warning the component fits raised once, with its classes kept and a
  # note that names the components that raised it. `records` holds list(w = condition,
  # d = component index or name); `unit` names a component in the note. A kind is the
  # condition class; base warnings, which all share the class simpleWarning, are told apart
  # by their message. The message shown is the first one; the note says when the details
  # differ between components.
  if (length(records) == 0L) return(invisible(NULL))
  key <- vapply(records, function(r) {
    if (inherits(r$w, "simpleWarning")) conditionMessage(r$w) else class(r$w)[[1L]]
  }, character(1))
  for (k in unique(key)) {
    hits <- records[key == k]
    w <- hits[[1L]]$w
    ids <- unique(unlist(lapply(hits, function(r) r$d)))
    n_ids <- length(ids)
    differ <- length(unique(vapply(hits, function(r) conditionMessage(r$w), ""))) > 1L
    note <- paste(cli::symbol$info, cli::format_inline(
      "Raised in {n_ids} of {m} {unit}s: {ids}.",
      if (differ) " The details differ; this message is from {unit} {ids[[1L]]}."
    ))
    if (inherits(w, "rlang_warning")) {
      w$message <- c(w$message, "i" = note)
    } else {
      w$message <- paste0(conditionMessage(w), "\n", note)
    }
    rlang::cnd_signal(w)
  }
  invisible(NULL)
}

.efa_pooled_route <- function(fits) {
  # Decide which multiple-imputation SE-pooling pathway a set of component fits
  # selects, from the standard-error method recorded on each fit. Pooling is only
  # defined when every imputation used the same se, so a heterogeneous (or
  # absent) se returns "mixed" and the caller aborts. Returns one of "none",
  # "np-boot", "information", "sandwich", or "mixed".
  ses <- vapply(fits, .efa_pooled_setting_chr, character(1), name = "se")
  if (anyNA(ses) || length(unique(ses)) != 1L) {
    return("mixed")
  }
  ses[[1L]]
}

.efa_pooled_check_procrustes_args <- function(procrustes_args) {
  # Restrict `procrustes_args` to efa_procrustes() algorithm controls. The matrices and
  # the rotation family are derived from the imputations, and `s` is the cross-product
  # of the loadings being rotated: supplying any of them here would either duplicate a
  # formal do.call() already supplies or replace an internally derived quantity with one
  # that does not belong to the alignment being run. efa_procrustes() accepts abbreviated
  # and former argument names; canonicalize the names the same way before deciding, or
  # `tar =` would slip through as an override of `target`.
  # `charmatch()` rather than `pmatch()`: it separates an abbreviation that matches
  # several formals (0) from one that matches none (NA), so an ambiguous name is
  # diagnosed as ambiguous instead of as a typo.
  if (length(procrustes_args) == 0L) {
    return(invisible(TRUE))
  }
  nms <- names(procrustes_args)
  if (is.null(nms) || any(!nzchar(nms))) {
    cli::cli_abort(
      c("Every element of {.arg procrustes_args} must be named.",
        "i" = "Positional arguments cannot be matched to {.fn efa_procrustes} formals."),
      class = "efa_pooled_bad_procrustes_args"
    )
  }

  current <- setdiff(names(formals(efa_procrustes)), "...")
  former <- .former_args$efa_procrustes
  procrustes_formals <- c(current, names(former))
  matched <- charmatch(nms, procrustes_formals)
  resolved <- !is.na(matched) & matched > 0L
  canonical <- nms
  canonical[resolved] <- procrustes_formals[matched[resolved]]
  reserved <- c("a", "target", "rotation", "s", "A", "Target", "S")

  bad_reserved <- nms[canonical %in% reserved]
  if (length(bad_reserved) > 0L) {
    cli::cli_abort(
      c("{.arg procrustes_args} must not set {.arg {bad_reserved}}.",
        "i" = "{.fn efa_mi} derives the loadings, the alignment target, the rotation family, and the cross-product {.arg s} from the imputations; pass only {.fn efa_procrustes} algorithm controls (for example {.arg oblique_maxit})."),
      class = "efa_pooled_bad_procrustes_args"
    )
  }

  ambiguous <- nms[!is.na(matched) & matched == 0L]
  if (length(ambiguous) > 0L) {
    cli::cli_abort(
      c("{cli::qty(length(ambiguous))}{?An/Some} abbreviated {.arg procrustes_args} name{?s} {cli::qty(length(ambiguous))}match{?es/} more than one {.fn efa_procrustes} argument.",
        "x" = "Ambiguous: {.val {ambiguous}}.",
        "i" = "Spell {cli::qty(length(ambiguous))}{?it/them} out."),
      class = "efa_pooled_bad_procrustes_args"
    )
  }

  bad_unknown <- nms[is.na(matched)]
  if (length(bad_unknown) > 0L) {
    cli::cli_abort(
      c("{.arg procrustes_args} may only contain {.fn efa_procrustes} arguments.",
        "x" = "{cli::qty(length(bad_unknown))}Unknown name{?s}: {.val {bad_unknown}}.",
        "i" = "Available controls: {.arg {setdiff(current, reserved)}}."),
      class = "efa_pooled_bad_procrustes_args"
    )
  }

  invisible(TRUE)
}

.efa_pooled_mixed_se_abort <- function(fits) {
  # Abort a pool whose component fits recorded different `se` methods, naming the
  # imputations that broke the shared method.
  ses <- vapply(fits, .efa_pooled_setting_chr, character(1), name = "se")
  known <- ses[!is.na(ses)]
  majority <- if (length(known) > 0L) {
    names(sort(table(known), decreasing = TRUE))[[1L]]
  } else {
    NA_character_
  }
  odd <- which(is.na(ses) | ses != majority)

  bullets <- "The component {.fn efa_fit} fits use different {.arg se} methods, so their standard errors cannot be pooled."
  if (!is.na(majority) && length(odd) > 0L) {
    odd_ses <- unique(ses[odd])
    n_rest <- length(ses) - length(odd)
    bullets <- c(
      bullets,
      "x" = "{cli::qty(length(odd))}Imputation{?s} {.val {odd}} recorded {.code se} {.val {odd_ses}}; the remaining {n_rest} recorded {.val {majority}}."
    )
  }

  bullets <- c(bullets,
    "i" = "Re-fit every imputation with the same {.arg se} (all {.val none}, {.val information}, {.val sandwich}, or {.val np-boot}).")

  cli::cli_abort(bullets, class = "efa_pooled_mixed_se")
}

.efa_pooled_admissibility <- function(fits) {
  # Admissibility and convergence of the component fits, aggregated onto the pooled
  # object. Averaging aligned solutions pulls boundary communalities back inside the
  # admissible range, so a pooled matrix can be proper while several component fits were
  # not; without this record the pooled object holds no evidence of that outside `$fits`,
  # and the per-fit conditions raised at fitting time are gone once it is saved.
  n_heywood <- vapply(fits, function(f) length(f[["heywood"]]), integer(1))
  # Read non-convergence with the same predicate the print layer uses, so the recorded
  # indices cannot disagree with the banner a component fit would print on its own.
  nonconverged <- vapply(fits, function(f) {
    .efa_iteration_nonconvergence(list(convergence = f[["convergence"]],
                                       iter = f[["iter"]],
                                       max_iter = f$settings$max_iter))
  }, logical(1))
  iter <- vapply(fits, function(f) {
    it <- f[["iter"]]
    if (is.numeric(it) && length(it) == 1L) as.integer(it) else NA_integer_
  }, integer(1))
  # A rotation with several distinct optima can land in different solutions across
  # imputations, which the alignment then has to reconcile. NULL when no fit records its
  # optima (no rotation, or a rotation without random starts).
  n_minima <- vapply(fits, function(f) {
    as.numeric(f$settings$rotation_diagnostics$n_distinct_minima %||% NA_real_)
  }, numeric(1))
  multiple_optima <- if (all(is.na(n_minima))) NULL else which(n_minima > 1)

  list(
    m = length(fits),
    heywood_imputations = which(n_heywood > 0L),
    n_heywood_items = n_heywood,
    nonconverged = which(nonconverged),
    iter = iter,
    multiple_optima = multiple_optima
  )
}

.efa_pooled_se_unavailable <- function(route, parent = NULL) {
  # Umbrella condition for "the requested standard-error method could not be
  # pooled". Emitted whenever efa_mi() falls back to point-estimate-only
  # pooling on the information / np-boot routes, layered over any specific
  # condition the pooling helper raised (carried as `parent` for a classed
  # abort, NULL when the helper soft-returned NULL after its own warning).
  cli::cli_warn(
    c("Pooled standard errors could not be produced for the {.val {route}} standard-error method; the pooled point estimates are returned without standard errors.",
      "i" = "Inspect the component {.fn efa_fit} fits and any preceding condition for the cause."),
    parent = parent, class = "efa_pooled_se_unavailable"
  )
}

## -----------------------------------------------------------------------------
## MI2S (multiple imputation, two-stage) pooled-inputs route for sandwich SEs
## -----------------------------------------------------------------------------

.efa_pooled_mi2s_inputs <- function(fits) {
  # Pool the per-imputation correlation matrices and their asymptotic covariances
  # into a single correlation matrix r_bar and a single ACOV Gamma_tilde via the
  # two-stage pooled-input ACOV of Chung & Cai (2019) and Sriutaisuk, Liu, Chung,
  # Kim & Gu (2025, Educ. Psychol. Meas.). This is the ACOV-pooling step of MI2S,
  # distinct from the parameter-pooling Rubin's-rules routes (which carry FMI/df):
  #   r_bar       = (1/m) sum_d R_d                         (element-wise mean)
  #   Gamma_W     = (1/m) sum_d Gamma_d                     (within-imputation ACOV)
  #   Gamma_B     = (1/(m-1)) sum_d (v_d - v_bar)(v_d - v_bar)'   (between, = cov())
  #   Gamma_tilde = Gamma_W + (1 + 1/m) Gamma_B             (total pooled ACOV)
  # All quantities stay on the per-fit variance scale (Var(rho-hat)) and in the
  # utils::combn(p, 2) off-diagonal order that efa_fit()'s $Gamma uses, so the pooled
  # ACOV feeds the sandwich core unchanged.
  m <- length(fits)
  R_list <- lapply(fits, function(f) as.matrix(f$orig_R))
  G_list <- lapply(fits, function(f) as.matrix(f$Gamma))
  p <- ncol(R_list[[1]])

  idx <- utils::combn(p, 2L)
  pair_ij <- cbind(idx[1L, ], idx[2L, ])
  q <- ncol(idx)

  r_bar <- Reduce(`+`, R_list) / m
  r_bar <- (r_bar + t(r_bar)) / 2          # symmetrise away round-off
  diag(r_bar) <- 1

  # Stack the off-diagonal correlations (combn order) for the between-imputation
  # covariance; stats::cov() uses the m - 1 divisor required by Rubin's rule.
  V <- t(vapply(R_list, function(R) R[pair_ij], numeric(q)))

  Gamma_W <- Reduce(`+`, G_list) / m
  Gamma_B <- stats::cov(V)
  Gamma_tilde <- Gamma_W + (1 + 1 / m) * Gamma_B
  Gamma_tilde <- (Gamma_tilde + t(Gamma_tilde)) / 2

  # Gamma_tilde = Gamma_W + (1 + 1/m) Gamma_B is in exact arithmetic a sum of two
  # positive-semidefinite matrices (Gamma_W averages PSD per-fit ACOVs; Gamma_B is
  # a sample covariance), so it cannot become indefinite from a small m alone. A
  # negative eigenvalue therefore signals floating-point round-off or a degenerate
  # / corrupted per-fit Gamma rather than imputation noise. Abort rather than
  # silently project to the nearest PD matrix (which would distort the sandwich
  # meat and the test statistic without warning).
  ev <- eigen(Gamma_tilde, symmetric = TRUE, only.values = TRUE)$values
  tol <- sqrt(.Machine$double.eps) * max(abs(ev))
  if (min(ev) < -tol) {
    cli::cli_abort(
      c("The pooled asymptotic covariance is not positive semidefinite.",
        "x" = "Its smallest eigenvalue is {.val {min(ev)}}, beyond round-off; a per-imputation asymptotic covariance is likely degenerate or corrupted.",
        "i" = "Check the per-imputation {.code $Gamma} matrices (e.g. a near-singular polychoric correlation); re-fitting the affected imputations usually resolves it."),
      class = "efa_pooled_mi2s_acov_not_psd"
    )
  }

  # Preserve the off-diagonal labelling/order from the per-fit Gamma so the
  # sandwich core and any downstream consumer see the same schema.
  dimnames(Gamma_tilde) <- dimnames(G_list[[1]])
  dimnames(r_bar) <- dimnames(R_list[[1]])

  list(r_bar = r_bar, Gamma_tilde = Gamma_tilde, m = m)
}

.efa_pooled_mi2s <- function(fits, data_list, efa_args, settings, estimator,
                             rotation, rotation_type,
                             align_unrotated, ci) {
  # Two-stage (MI2S) pooled-inputs route for component fits carrying sandwich
  # (robust) SEs. Pools the correlation matrix and its asymptotic covariance
  # across imputations (.efa_pooled_mi2s_inputs), then fits the model once on the
  # pooled inputs via the shared .efa_core(), so the resulting object carries
  # native scaled-shifted chi-square and sandwich SEs that already reflect the
  # multiple-imputation uncertainty. No per-imputation rotation alignment or
  # Rubin pooling of estimates is performed on this path.
  m_imp <- length(fits)

  ## ---- Fail closed on inconsistent inputs --------------------------------
  ses <- vapply(fits, .efa_pooled_setting_chr, character(1), name = "se")
  cor_methods <- vapply(fits, .efa_pooled_setting_chr, character(1),
                        name = "cor_method")
  gamma_ok <- vapply(fits, function(f) {
    !is.null(f$Gamma) && !anyNA(f$Gamma)
  }, logical(1))
  if (anyNA(ses) || !all(ses == "sandwich") ||
      length(unique(cor_methods)) != 1L ||
      !cor_methods[[1L]] %in% c("poly", "tetra", "pearson") ||
      !all(gamma_ok)) {
    # The settings can be perfectly consistent and still unsupported here (e.g.
    # cor_method = "fiml", whose sandwich carries no poolable correlation ACOV);
    # advising the user to "re-fit with the same settings" would then be wrong.
    unsupported_cor <- !anyNA(ses) && all(ses == "sandwich") &&
      length(unique(cor_methods)) == 1L &&
      !cor_methods[[1L]] %in% c("poly", "tetra", "pearson")
    hint <- if (unsupported_cor) {
      c("i" = "The imputations were fitted with {.code cor_method = \"{cor_methods[[1L]]}\"}, which carries no poolable asymptotic correlation covariance; use {.code se = \"np-boot\"} to pool such fits.")
    } else {
      c("i" = "Re-fit every imputation with the same {.code se = \"sandwich\"} setting and {.arg cor_method}.")
    }
    cli::cli_abort(
      c("MI2S pooling requires every imputation to be fitted with {.code se = \"sandwich\"} and the same {.arg cor_method} ({.val poly}, {.val tetra}, or {.val pearson}), each carrying a valid asymptotic covariance.",
        hint),
      class = "efa_pooled_mi2s_inputs_inconsistent"
    )
  }
  cor_method <- cor_methods[[1L]]
  n_factors <- settings$n_factors
  use_setting <- settings$use
  if (is.null(use_setting)) use_setting <- "pairwise.complete.obs"

  ## ---- Sample size -------------------------------------------------------
  Ns <- .efa_pooled_get_Ns(data_list, fits, efa_args)
  Ns_ok <- Ns[is.finite(Ns)]
  if (length(Ns_ok) == 0L) {
    cli::cli_abort(
      c("MI2S sandwich pooling requires the sample size.",
        "i" = "Supply raw data or {.arg n_obs} for the imputations."),
      class = "efa_pooled_mi2s_no_n"
    )
  }
  if (length(unique(Ns_ok)) > 1L) {
    cli::cli_warn(
      c("The imputed datasets appear to have different N.",
        "i" = "MI2S pooling uses the mean N across imputations."),
      class = "efa_pooled_unequal_n"
    )
  }
  N_pool <- mean(Ns_ok)

  ## ---- Imputation-count guidance -----------------------------------------
  if (m_imp < 20L) {
    cli::cli_warn(
      c("MI2S pooling was run with only {m_imp} imputation{?s}.",
        "i" = "The scaled-shifted statistic is calibrated for 20 or more imputations (more at higher rates of missingness; Sriutaisuk et al. 2025); interpret the pooled fit and SEs with caution."),
      class = "efa_pooled_mi2s_n_too_small"
    )
  }

  ## ---- Alignment settings do not apply to a single pooled fit ------------
  if (!identical(align_unrotated, "signed_tucker_congruence")) {
    cli::cli_warn(
      c("{.arg align_unrotated} is ignored with {.code se = \"sandwich\"}.",
        "i" = "MI2S pools the inputs and fits a single solution, so the imputations are not aligned."),
      class = "efa_pooled_mi2s_alignment_ignored"
    )
  }

  ## ---- Pool inputs and fit once ------------------------------------------
  pooled <- .efa_pooled_mi2s_inputs(fits)
  r_bar <- pooled$r_bar
  Gamma_tilde <- pooled$Gamma_tilde

  weights <- if (estimator == "DWLS") {
    # A non-positive pooled asymptotic variance makes .poly_weight_matrix() abort
    # with the low-level efa_dwls_degenerate_weight; relabel it to the documented
    # MI2S condition with the "increase imputations" remediation.
    tryCatch(
      .poly_weight_matrix(diag(Gamma_tilde), ncol(r_bar)),
      efa_dwls_degenerate_weight = function(e) {
        cli::cli_abort(
          c("The pooled asymptotic covariance has a non-positive diagonal entry, so DWLS weights cannot be formed.",
            "i" = "Increase the number of imputations (Sriutaisuk et al. 2025 recommend 20 or more, and more at higher rates of missingness)."),
          class = "efa_pooled_mi2s_acov_not_psd", parent = e
        )
      }
    )
  } else {
    NULL
  }

  # Run the estimate -> rotate -> SE pipeline of efa_fit() with the control objects of the
  # component fits (or with the default ones, as efa_fit() does).
  mi_fit <- .efa_core(R = r_bar, N = N_pool, weights = weights, Gamma = Gamma_tilde,
                      estimator = estimator, rotation = rotation,
                      estimate_control = efa_args$estimate_control %||% estimate_control(),
                      rotate_control = efa_args$rotate_control %||% rotate_control(),
                      n_factors = n_factors, se = "sandwich", ci = ci, use = use_setting,
                      cor_method = cor_method)

  # The pooled fit indices are the single fit's, reported under the same names and in
  # the same order as on the other routes so that code reading `names(fit_indices)`
  # does not have to branch on the route. `pool_method` is present but `NA`: this path
  # applies no pooling rule to the chi-square -- the statistic is the pooled-inputs
  # fit's own scaled one -- and an absent field would read as "not recorded" exactly
  # where a caller asks whether the chi-square was D2-pooled. The extra quantities the
  # scaled statistic carries follow the common block. `mi_fit` itself is left as
  # .efa_core() returned it, so it stays comparable with a single efa_fit() solution.
  fit_indices_pooled <- mi_fit$fit_indices
  if (!is.null(fit_indices_pooled)) {
    fit_indices_pooled$pool_method <- NA_character_
    fit_indices_pooled <- .efa_pooled_order_fit_indices(fit_indices_pooled)
  }

  ## ---- Assemble the pooled object ----------------------------------------
  settings_pooled <- settings
  settings_pooled$N <- N_pool
  settings_pooled$pooled_N <- N_pool
  settings_pooled$pooled <- TRUE
  settings_pooled$component_se <- "sandwich"
  settings_pooled$se <- "sandwich"
  settings_pooled$n_imputations <- m_imp
  settings_pooled$align_unrotated <- align_unrotated
  settings_pooled$rotation_diagnostics <- NULL

  results <- list(
    h2 = mi_fit$h2,
    unrot_loadings = mi_fit$unrot_loadings,
    vars_accounted = mi_fit$vars_accounted,
    fit_indices = fit_indices_pooled,
    model_implied_R = mi_fit$model_implied_R,
    residuals = mi_fit$residuals,
    orig_R = mi_fit$orig_R,
    settings = settings_pooled,
    fits = fits,
    alignment = NULL,
    mi_diagnostics = NULL,
    mi_admissibility = .efa_pooled_admissibility(fits),
    mi_fit = mi_fit
  )

  if (rotation_type != "none") {
    results$rot_loadings <- mi_fit$rot_loadings
    results$vars_accounted_rot <- mi_fit$vars_accounted_rot
  }
  if (rotation_type == "oblique") {
    results$Phi <- mi_fit$Phi
    results$Structure <- mi_fit$Structure
  }

  results$SE <- mi_fit$SE
  results$CI <- mi_fit$CI
  # No per-parameter Rubin pooling on the MI2S path: the imputation uncertainty
  # is carried by Gamma_tilde, not by element-wise between-imputation variance.
  # The slots stay present-but-NULL so the schema matches the other pooled paths.
  results["MI"] <- list(NULL)
  results["replicates"] <- list(NULL)

  # Same load-bearing legacy classes as the Rubin/bootstrap return above.
  .new_efa(results, subclass = c("efa_mi", "EFA_POOLED"))
}

.efa_pooled_get_Ns <- function(data_list, fits, efa_args) {
  # Recover the N used in each efa_fit() call. Correlation-matrix input may not carry N,
  # so return NA unless N was supplied to efa_fit() or stored in settings.
  vapply(seq_along(data_list), function(d) {
    if (!is.null(fits[[d]]$settings$N) && !is.na(fits[[d]]$settings$N)) {
      return(as.numeric(fits[[d]]$settings$N))
    }
    if (!is.null(efa_args$n_obs) && !is.na(efa_args$n_obs)) {
      return(as.numeric(efa_args$n_obs))
    }
    if (!.is_cormat(data_list[[d]])) {
      return(nrow(data_list[[d]]))
    }
    NA_real_
  }, numeric(1))
}

.efa_pooled_check_fits <- function(fits) {
  # Fail early if the fitted efa_fit() objects are not conformable. Pooling only makes
  # sense when all imputations estimate the same model on the same variables. The
  # arity of the list is already asserted on `data_list` by the caller.
  dims <- vapply(fits, function(x) {
    paste(dim(as.matrix(x$unrot_loadings)), collapse = "x")
  }, character(1))
  if (length(unique(dims)) != 1L) {
    cli::cli_abort("All unrotated loading matrices must have the same dimensions.", class = "efa_pooled_dim_mismatch")
  }

  var_names <- lapply(fits, function(x) rownames(as.matrix(x$orig_R)))
  if (!all(vapply(var_names[-1], identical, logical(1), var_names[[1]]))) {
    cli::cli_abort("All imputations must contain the same variables in the same order.", class = "efa_pooled_var_mismatch")
  }

  for (nm in c("estimator", "rotation", "n_factors")) {
    vals <- vapply(fits, .efa_pooled_setting_chr, character(1), name = nm)
    vals <- vals[!is.na(vals)]
    if (length(unique(vals)) > 1L) {
      cli::cli_abort("All imputations must use the same {.arg {nm}}.", class = "efa_pooled_setting_mismatch")
    }
  }

  invisible(TRUE)
}
