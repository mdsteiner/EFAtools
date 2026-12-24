#' Average EFA solutions across estimators, implementations, and rotations
#'
#' Different EFA procedures can give different solutions. `efa_average()` fits an
#' EFA with [efa_fit()] for each combination of the specified estimators (e.g., ML and
#' PAF), implementations (e.g., the SPSS and psych implementations of PAF), and
#' rotations of the same kind (e.g., promax and oblimin). Then it summarises the
#' solutions. This shows how much a solution depends on these analytic choices.
#'
#' @param x data.frame or matrix. Raw data or a correlation matrix.
#' @param n_factors numeric. The number of factors to extract.
#' @param n_obs numeric. The number of observations. Needed only for a correlation
#'   matrix. Without `n_obs`, the chi-square-based fit indices are `NA`.
#' @param estimator character vector. Any combination of "PAF", "ML", and "ULS"
#'   ("MINRES" is a synonym for "ULS"). Default is "PAF". "DWLS" is not available,
#'   because it needs the asymptotic covariance of polychoric correlations; use
#'   [efa_fit()] for it.
#' @param rotation character vector. "none"; one or more orthogonal rotations
#'   ("varimax", "equamax", "quartimax", "geominT", "bentlerT", and "bifactorT"); or
#'   one or more oblique rotations ("promax", "oblimin", "quartimin", "simplimax",
#'   "bentlerQ", "geominQ", and "bifactorQ"). "orthogonal" and "oblique" select all
#'   rotations of that kind except the bifactor rotation, which looks for a different
#'   factor structure, and quartimin, which is the same as oblimin with the default
#'   `gam = 0`. Do not mix orthogonal and oblique rotations. Default is "promax".
#' @param type character vector. Any combination of "none" (default), "EFAtools",
#'   "psych", and "SPSS". "none" uses the settings from the arguments below. The other
#'   types use the settings of that implementation (see [efa_fit()]). These differ for
#'   PAF, varimax, and promax, and in the Kaiser normalization of the other rotations
#'   ("psych" does not normalize them).
#' @param averaging character. "mean" (default) or "median".
#' @param trim numeric. The fraction of solutions to remove from each end before the
#'   mean is calculated (see [base::mean()]). Used only for `averaging = "mean"`.
#'   Default is 0.
#' @param salience_threshold numeric. A loading with an absolute value of at least this
#'   threshold is salient. Default is 0.3. Unrotated loadings of more than one factor
#'   seldom have a simple structure, so for `rotation = "none"`, salience and
#'   admissibility are of little use.
#' @param max_iter numeric. The maximum number of PAF iterations. Default is 10,000.
#'   A named `type` uses its own maximum (SPSS 25, psych 50, and EFAtools 300).
#' @param init_comm character vector. Any combination of "smc", "mac", and "unity":
#'   the initial PAF communalities are the squared multiple correlations, the maximum
#'   absolute correlations, or 1. Default is all three.
#' @param criterion numeric vector. The PAF convergence criterion. Default is `0.001`.
#' @param criterion_type character vector. Any combination of "sum" and
#'   "max_individual": PAF converges when the change in the sum of the communalities,
#'   or the largest change in one communality, is less than `criterion`. Default is
#'   both.
#' @param abs_eigen logical vector. Any combination of TRUE and FALSE. If TRUE, PAF uses
#'   the absolute eigenvalues (as SPSS does); if FALSE, the eigenvalues (as
#'   [psych::fa()] does). Default is TRUE.
#' @param varimax_type character vector. Any combination of "svd" (as
#'   [stats::varimax()]) and "kaiser" (as SPSS; Kaiser, 1958; Grieder & Steiner, 2022).
#'   Used for varimax and promax. Default is both.
#' @param normalize logical vector. Any combination of TRUE and FALSE. If TRUE, a Kaiser
#'   normalization is done before the rotation. Used for type "none" only. Default is
#'   TRUE.
#' @param k_promax numeric vector. The power for the promax target matrix. Default is
#'   `2:4`.
#' @param k_simplimax numeric vector. The number of near-zero loadings for simplimax:
#'   whole numbers from 1 to the number of loadings. Default is `ncol(x)`.
#' @param p_type character vector. Any combination of "norm" and "unnorm": the promax
#'   target matrix with or without normalization (Hendrickson & White, 1964). Default
#'   is both.
#' @param precision numeric vector. The convergence tolerance of the rotation. Default
#'   is `1e-5`.
#' @param start_method character vector. Any combination of "psych" and "factanal":
#'   the ML starting values of [psych::fa()] or [stats::factanal()]. Default is both.
#' @param use character. Passed to [stats::cor()] for raw data. Default is
#'   "pairwise.complete.obs". Not used for `cor_method = "fiml"`.
#' @param cor_method character. The correlation for raw data: "pearson" (default),
#'   "spearman", "kendall", "poly", "tetra", or "fiml" (see [efa_fit()] and Details).
#' @param show_progress logical. If TRUE (default), a progress bar is shown.
#' @param seed numeric or `NULL`. A seed that makes the result reproducible, also with
#'   parallel workers (set a plan with [future::plan()]). Necessary only for
#'   criterion-based rotations, which use random starts. The random-number state of
#'   the session is restored afterwards. Default is `NULL`.
#' @param estimate_control An [estimate_control()] object or `NULL` (default). Only
#'   `fiml_max_iter` and `fiml_tol` are used, for `cor_method = "fiml"`. Keep the other
#'   fields at their defaults. Its `type` and `start_method` have no effect: use the
#'   arguments `type` and `start_method`.
#' @param rotate_control A [rotate_control()] object or `NULL` (default). Only
#'   `random_starts` and the engine extras (`maxit`, `gam`, and `delta`) are used, the
#'   same for all fits. An extra applies only to the rotations that use it. Default
#'   `maxit` is 50,000. Keep the other fields at their defaults. Its `type` has no
#'   effect: use the argument `type`.
#' @param se Not used. `efa_average()` gives no standard errors, so a value other than
#'   `NULL` (default) is an error.
#' @param ... Only for the former argument names `N` and `P_type`,
#'   which still work. Any other argument is an error.
#'
#' @details
#' `efa_average()` makes a grid of all setting combinations that give different
#' models, fits each model with [efa_fit()], and summarises the solutions. The
#' correlation matrix is calculated one time and used for all fits. The arguments
#' from `max_iter` to `start_method` apply only to `type = "none"`, except
#' `k_simplimax`, which applies to all types. Each argument applies only to the
#' estimators and rotations that use it. The settings in `estimate_control` and
#' `rotate_control` are the same for all fits and all types.
#'
#' Before the solutions are averaged, the factors of each solution are matched in
#' order and sign to the first solution that is not excluded, by Tucker congruence.
#' For this reason, all fits use the eigenvalue-based factor order, also for a named
#' `type`. Thus, a fit in `efa_list` can show a different factor order than the same
#' fit from [efa_fit()].
#'
#' A solution is excluded from the averaging if its fit gave an error, if the
#' estimation or the rotation did not converge, or if it has a Heywood case (a
#' communality of 1 or more, or an ML or ULS uniqueness at its lower bound). A
#' solution is admissible if it is not excluded and each factor has at least two
#' salient loadings. Solutions that are not admissible are averaged too. If all fits
#' give an error, `efa_average()` stops with the error message. If no solution is
#' left for other reasons, the summaries are `NA`.
#'
#' Each loading, communality, factor intercorrelation, and fit index is summarised
#' separately across the solutions. Thus, the average, minimum, and maximum loading
#' matrices are not fitted solutions: they do not reproduce the correlation matrix.
#' Likewise, the fit indices are averages of the fit indices of the solutions, not
#' the fit of the averaged loadings. The averaged `p_chi` is descriptive only. Without
#' `n_obs`, only CAF (Lorenzo-Seva, Timmerman, & Kiers, 2011), SRMR, and RMSR are
#' available. The same applies to `cor_method = "poly"`, `"tetra"`, and `"kendall"`, with a
#' warning, because the normal-theory chi-square is not valid for these correlations (see
#' *Fit indices* in [efa_fit()]).
#'
#' With `cor_method = "fiml"`, the EM algorithm estimates the saturated moments one
#' time, with the assumption that the data are missing at random. The chi-square and
#' the indices calculated from it are the ML or ULS statistics for this correlation
#' matrix, not the corrected two-stage statistics of [efa_fit()].
#'
#' @returns A list of class `efa_average` with:
#' \item{orig_R}{The correlation matrix.}
#' \item{h2}{The communalities.}
#' \item{loadings}{The loadings: unrotated for `rotation = "none"`, otherwise rotated
#'   (pattern coefficients).}
#' \item{Phi}{The factor intercorrelations of oblique solutions, otherwise `NA`.}
#' \item{ind_fac_corres}{For each loading, the proportion of solutions in which it is
#'   salient. The row sums can be more than 1 because of cross-loadings.}
#' \item{vars_accounted}{The variances accounted for, with the rows "SS loadings",
#'   "Prop Tot Var", and, for more than one factor, "Prop Comm Var". From the rotated
#'   loadings, except for `rotation = "none"` or one factor.}
#' \item{fit_indices}{A data frame with one row for each fit index and for df.}
#' \item{implementations_grid}{A data frame with one row for each fit: its settings,
#'   `errors` and `error_m` (the error message), `converged` (0 = converged; for ML and
#'   ULS the codes of [stats::optim()], for PAF 1 if `max_iter` was reached),
#'   `rot_converged` (`NA` without a rotation), `heywood`, `admissible`, and the fit
#'   indices.}
#' \item{efa_list}{The [efa_fit()] objects (a `try-error` object for a fit that gave
#'   an error), with the row names of `implementations_grid`.}
#' \item{settings}{The settings used, including `seed`.}
#'
#' `h2`, `loadings`, `Phi`, and `vars_accounted` are lists with the elements
#' `average`, `sd`, `min`, `max`, and `range`; `fit_indices` has these as columns.
#' `average` is the (trimmed) mean or the median, and `range` is the difference
#' `max - min`.
#'
#' If the arguments give only one model, `efa_average()` gives a warning and returns
#' that [efa_fit()] object. Its `settings` are the settings of that fit, with
#' `type = "none"` and `order_type = "eigen"`.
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
#'
#' @family factor analysis
#'
#' @export
#'
#' @examples
#' # One implementation each of PAF, ULS, and ML, with promax (3 EFAs)
#' Aver_meth <- efa_average(DOSPERT_raw[, 1:12], n_factors = 3,
#'                          estimator = c("PAF", "ULS", "ML"), type = "EFAtools",
#'                          start_method = "psych")
#'
#' \donttest{
#' # Different implementations of PAF and promax (72 EFAs)
#' Aver_PAF <- efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500)
#'
#' # The median instead of the mean (72 EFAs)
#' Aver_PAF_md <- efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
#'                            averaging = "median")
#'
#' # Different implementations of PAF and promax, and ULS and different
#' # versions of ML (108 EFAs)
#' Aver_meth_ext <- efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
#'                              estimator = c("PAF", "ULS", "ML"))
#'
#' # Different oblique rotations with one implementation of ML (5 EFAs)
#' Aver_rot <- efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
#'                          estimator = "ML", rotation = "oblique", type = "EFAtools",
#'                          start_method = "psych")
#'
#' # The same, with more random starts and a larger geomin delta
#' Aver_rot_rc <- efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
#'                            estimator = "ML", rotation = "oblique", type = "EFAtools",
#'                            start_method = "psych",
#'                            rotate_control = rotate_control(random_starts = 200,
#'                                                            delta = 0.05))
#'}
#'
#' \donttest{
#' # Two-stage FIML correlations from raw data with missing values
#' x_miss <- GRiPS_raw
#' x_miss[cbind(1:20, 1)] <- NA
#' Aver_fiml <- efa_average(x_miss, n_factors = 1, estimator = c("PAF", "ML"),
#'                          cor_method = "fiml")
#' }
#'
efa_average <- function(x, n_factors, n_obs = NA, estimator = "PAF", rotation = "promax",
                        type = "none", averaging = c("mean", "median"), trim = 0,
                        salience_threshold = .3,
                        max_iter = 1e4,
                        init_comm = c("smc", "mac", "unity"),
                        criterion = c(1e-3),
                        criterion_type = c("sum", "max_individual"),
                        abs_eigen = c(TRUE),
                        varimax_type = c("svd", "kaiser"),
                        normalize = TRUE,
                        k_promax = 2:4, k_simplimax = ncol(x),
                        p_type = c("norm", "unnorm"), precision = 1e-5,
                        start_method = c("psych", "factanal"),
                        use = c("pairwise.complete.obs", "all.obs",
                                "complete.obs", "everything", "na.or.complete"),
                        cor_method = c("pearson", "spearman", "kendall", "poly",
                                       "tetra", "fiml"),
                        show_progress = TRUE, seed = NULL,
                        estimate_control = NULL, rotate_control = NULL,
                        se = NULL, ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_average")) return(.recall_renamed("efa_average"))
  .reject_dots(...names(), ...length(), fn = "efa_average")

  rotation_missing <- missing(rotation)
  x <- .assert_cor_input(x)

  # `se` is a formal only so that R does not partially match it to `seed`.
  if (!is.null(se)) {
    cli::cli_abort(
      c("{.arg se} is not available in {.fn efa_average}, because it gives no standard errors.",
        "i" = "Fit the model of interest with {.fn efa_fit} to get standard errors."),
      class = "efa_se_unsupported"
    )
  }

  .assert_args({
    checkmate::assert_count(n_factors)
    # N and seed are checked here too, because the grid runs each fit inside try(), which
    # would hide the error.
    checkmate::assert_count(n_obs, positive = TRUE, na.ok = TRUE)
    checkmate::assert_int(seed, null.ok = TRUE)
    # The choice arguments are case-insensitive: map them to the canonical spellings first.
    estimator <- .map_subset_ci(estimator, c("PAF", "ML", "ULS", "MINRES"))
    checkmate::assert_subset(estimator, c("PAF", "ML", "ULS", "MINRES"),
                             empty.ok = FALSE)
    estimator[estimator == "MINRES"] <- "ULS"
    estimator <- unique(estimator)
    rotation_choices <- c("none", "orthogonal", "oblique", "varimax",
                          "equamax", "quartimax", "geominT", "bentlerT",
                          "bifactorT", "promax", "oblimin", "quartimin",
                          "simplimax", "bentlerQ", "geominQ", "bifactorQ")
    rotation <- .map_subset_ci(rotation, rotation_choices)
    checkmate::assert_subset(rotation, rotation_choices, empty.ok = FALSE)
    rotation <- unique(rotation)
    type <- .map_subset_ci(type, c("none", "EFAtools", "psych", "SPSS"))
    checkmate::assert_subset(type, c("none", "EFAtools", "psych", "SPSS"),
                             empty.ok = FALSE)
    type <- unique(type)
    averaging <- .match_arg_ci(averaging)
    checkmate::assert_number(trim, lower = 0, upper = 0.5)
    if (averaging == "median" && trim > 0) {
      cli::cli_inform(
        c("i" = "{.arg trim} is only used when {.code averaging = \"mean\"}; it is ignored for the median."),
        class = "efa_avg_trim_ignored"
      )
    }
    checkmate::assert_number(salience_threshold, lower = 0, upper = 1)
    checkmate::assert_count(max_iter)
    init_comm <- .map_subset_ci(init_comm, c("smc", "mac", "unity"))
    checkmate::assert_subset(init_comm, c("smc", "mac", "unity"),
                             empty.ok = FALSE)
    init_comm <- unique(init_comm)
    checkmate::assert_vector(criterion, strict = TRUE, any.missing = FALSE,
                             min.len = 1)
    checkmate::assert_true(all(criterion > 0 & criterion < 1))
    criterion_type <- .map_subset_ci(criterion_type, c("max_individual", "sum"))
    checkmate::assert_subset(criterion_type, c("max_individual", "sum"),
                             empty.ok = FALSE)
    criterion_type <- unique(criterion_type)
    checkmate::assert_subset(abs_eigen, c(TRUE, FALSE),
                             empty.ok = FALSE)
    varimax_type <- .map_subset_ci(varimax_type, c("svd", "kaiser"))
    checkmate::assert_subset(varimax_type, c("svd", "kaiser"),
                             empty.ok = FALSE)
    varimax_type <- unique(varimax_type)
    checkmate::assert_subset(normalize, c(TRUE, FALSE),
                             empty.ok = FALSE)
    p_type <- .map_subset_ci(p_type, c("unnorm", "norm"))
    checkmate::assert_subset(p_type, c("unnorm", "norm"),
                             empty.ok = FALSE)
    p_type <- unique(p_type)
    checkmate::assert_vector(precision, strict = TRUE, any.missing = FALSE,
                             min.len = 1)
    checkmate::assert_true(all(precision > 0 & precision < 1))
    start_method <- .map_subset_ci(start_method, c("psych", "factanal"))
    checkmate::assert_subset(start_method, c("psych", "factanal"),
                             empty.ok = FALSE)
    start_method <- unique(start_method)
    use <- .match_arg_ci(use)
    cor_method <- .match_arg_ci(cor_method)
    checkmate::assert_flag(show_progress)
  })
  fixed <- .avg_controls(estimate_control, rotate_control)

  prep <- .prepare_cor_input(x, N = n_obs, use = use, cor_method = cor_method,
                             N_policy = "optional", fiml_max_iter = fixed$fiml_max_iter,
                             fiml_tol = fixed$fiml_tol)
  R <- prep$R
  N <- prep$N

  df <- .efa_df(ncol(R), n_factors)

  if (df < 0) {
    cli::cli_abort(
      c("The model is underidentified.",
        "i" = "Use fewer factors or more indicators, then try again."),
      class = "efa_underidentified"
    )
  } else if (df == 0) {
    cli::cli_warn(
      c("The model is just identified ({.code df = 0}).",
        "i" = "Consider fewer factors or more indicators."),
      class = "efa_just_identified"
    )
  }

  fixed$cor_method_used <- if (prep$is_cormat) NA_character_ else cor_method
  # Without N there is no chi-square, and with df = 0 there is no test of fit.
  if (!.has_nt_chisq(fixed$cor_method_used) && df > 0 && !is.na(N)) .warn_no_nt_chisq(cor_method)

  if (n_factors == 1 && !all(rotation == "none")) {
    if (!rotation_missing) {
      cli::cli_inform(
        c("i" = "{.arg n_factors} is 1 but {.arg rotation} is not {.val none}; setting {.arg rotation} to {.val none}, as single-factor solutions cannot be rotated."),
        class = "efa_avg_single_factor_rotation"
      )
    }
    rotation <- "none"
  }

  # Checked here, and not only in the fits, for the reason given at the check of `N`.
  if ("none" %in% type && any(c("promax", "oblique") %in% rotation) &&
      !(checkmate::test_numeric(k_promax, finite = TRUE, any.missing = FALSE, min.len = 1) &&
        all(k_promax > 0))) {
    cli::cli_abort("{.arg k_promax} must contain numbers greater than 0.",
                   class = "efa_invalid_argument")
  }
  n_loadings <- ncol(R) * n_factors
  if (any(c("simplimax", "oblique") %in% rotation) &&
      !checkmate::test_integerish(k_simplimax, lower = 1, upper = n_loadings,
                                  any.missing = FALSE, min.len = 1)) {
    cli::cli_abort(
      "{.arg k_simplimax} must contain whole numbers from 1 to {n_loadings}, the number of loadings.",
      class = "efa_invalid_argument"
    )
  }

  arg_grid <- .build_avg_grid(
    estimator = estimator, type = type, rotation = rotation, init_comm = init_comm,
    criterion = criterion, criterion_type = criterion_type, abs_eigen = abs_eigen,
    max_iter = max_iter, start_method = start_method, k_promax = k_promax,
    normalize = normalize, P_type = p_type, precision = precision,
    varimax_type = varimax_type, k_simplimax = k_simplimax)

  # A bifactor rotation looks for a general factor, the other rotations for simple
  # structure, so a cell-wise average of the two mixes different factor structures.
  bifactor <- .is_bifactor(rotation)
  if (any(bifactor) && !all(bifactor)) {
    cli::cli_warn(
      c("The average of a bifactor rotation and other rotations mixes different factor structures.",
        "i" = "Average the bifactor solutions separately."),
      class = "efa_avg_bifactor_mixed"
    )
  }

  # Set before the single-model shortcut, so that it is covered too. future_lapply()
  # derives the streams of the fits from this state, so the result does not depend on
  # the number of workers.
  .set_local_seed(seed)

  if (nrow(arg_grid) == 1) {
    cli::cli_warn("There was only one combination of arguments; returning a normal EFA output.",
                  class = "efa_avg_single_combination")
    single <- .avg_fit_row(arg_grid, R, n_factors, N, fixed)
    # `[<-` keeps a NULL seed in the list; `$<-` would remove the field.
    single$settings["seed"] <- list(seed)
    return(single)
  }

  n_efa <- nrow(arg_grid)

  old_handlers <- getOption("progressr.handlers")
  progressr::handlers(if (isTRUE(show_progress)) "cli" else "void")
  on.exit(options(progressr.handlers = old_handlers), add = TRUE)

  runs <- progressr::with_progress({
    tick <- progressr::progressor(steps = n_efa)
    future.apply::future_lapply(seq_len(n_efa), .avg_run_row, grid = arg_grid, R = R,
                                n_factors = n_factors, N = N, fixed = fixed, tick = tick,
                                future.seed = TRUE)
  })

  efa_list <- lapply(runs, `[[`, "fit")
  names(efa_list) <- rownames(arg_grid)
  rot_converged <- vapply(runs, `[[`, logical(1), "rot_converged")

  errored <- vapply(efa_list, inherits, logical(1), "try-error")
  # The first line of each different error message, most frequent first. The bullets refer to
  # `msgs` by index, so that cli does not interpret braces in the messages.
  msgs <- table(vapply(efa_list[errored], function(e) sub("\n.*", "", .avg_error_text(e)),
                       character(1)))
  msgs <- names(sort(msgs, decreasing = TRUE))
  shown <- seq_len(min(3L, length(msgs)))
  n_more <- length(msgs) - length(shown)
  error_bullets <- c(stats::setNames(sprintf("{msgs[%d]}", shown), rep("x", length(shown))),
                     if (n_more > 0) c("i" = "{n_more} other error message{?s}."))
  if (all(errored)) {
    cli::cli_abort(c("All {n_efa} EFAs gave an error.", error_bullets),
                   class = "efa_avg_all_failed")
  }

  ext_list <- .extract_data(efa_list, R, n_factors, n_efa, rotation, salience_threshold,
                            rot_converged)
  excluded <- .avg_excluded(ext_list$for_grid)

  n_excluded <- sum(excluded)
  if (n_excluded > 0L) {
    cli::cli_warn(
      c(paste("Excluded {n_excluded} of {length(excluded)} EFA{?s} from averaging because of",
              "errors, non-convergence, or Heywood cases."),
        error_bullets,
        "i" = "Inspect {.field implementations_grid} in the returned object for the per-model details."),
      class = "efa_avg_excluded_solutions"
    )
  }

  if (all(excluded)) {

    av_list <- list(
      h2 = NA,
      loadings = NA,
      phi = NA,
      ind_fac_corres = NA,
      vars_accounted = NA,
      fit_indices = NA)

  } else {

    if (n_factors > 1) {
      re_list <- .array_reorder(ext_list$vars_accounted, ext_list$L, ext_list$L_corres,
                                ext_list$phi, ext_list$extract_phi)
    } else {
      re_list <- ext_list
    }

    av_list <- .average_values(re_list$vars_accounted, re_list$L, re_list$L_corres,
                               ext_list$h2, re_list$phi, ext_list$extract_phi,
                               averaging, trim,
                               ext_list$for_grid[, c("chisq", "p_chi", "caf", "cfi",
                                                     "rmsea", "aic", "bic", "srmr",
                                                     "tli", "ecvi", "rmsr")], df,
                               colnames(R))

  }

  arg_grid <- cbind(arg_grid, ext_list$for_grid)

  settings <- list(
    estimator = estimator,
    # former name of `estimator`
    method = estimator,
    rotation = rotation,
    type = type,
    n_factors = n_factors,
    N = N,
    init_comm = init_comm,
    criterion = criterion,
    criterion_type = criterion_type,
    abs_eigen = abs_eigen,
    varimax_type = varimax_type,
    normalize = normalize,
    k_promax = k_promax,
    k_simplimax = k_simplimax,
    P_type = p_type,
    precision = precision,
    start_method = start_method,
    use = use,
    cor_method = cor_method,
    fiml_max_iter = fixed$fiml_max_iter,
    fiml_tol = fixed$fiml_tol,
    random_starts = fixed$random_starts,
    extra_args = fixed$extra_args,
    max_iter = max_iter,
    averaging = averaging,
    trim = trim,
    salience_threshold = salience_threshold,
    seed = seed
  )

  output <- list(
    orig_R = R,
    h2 = av_list$h2,
    loadings = av_list$loadings,
    Phi = av_list$phi,
    ind_fac_corres = av_list$ind_fac_corres,
    vars_accounted = av_list$vars_accounted,
    fit_indices = av_list$fit_indices,
    implementations_grid = arg_grid,
    efa_list = efa_list,
    settings = settings
  )

  class(output) <- c("efa_average", "EFA_AVERAGE")

  output

}
