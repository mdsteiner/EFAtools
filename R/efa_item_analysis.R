#' Item analysis of a questionnaire scale
#'
#' Computes the reliability of a scale score and the main statistics of its items from raw
#' item data. For each scale, the function fits a one-factor model. It reports omega and alpha
#' of the sum of the raw item scores, and the fit of the model. For each item, it reports the
#' mean, the standard deviation, the standardized loading, the item-rest correlation, and
#' omega and alpha of the scale without the item. `summary()` also shows the chi-square test,
#' the largest residual correlation, and the share of missing values of each item.
#'
#' @details ## Model and coefficients
#'
#' The function fits a one-factor model to each scale with maximum likelihood ([efa_fit()]
#' with `estimator = "ML"`). Omega is the share of the variance of the sum score that the
#' factor explains (McDonald, 1999). Its denominator is the observed variance of the sum score
#' (Kelley & Pornprasertmanit, 2016, call this coefficient "hierarchical omega"; it is not the
#' `omega_hierarchical` of [efa_reliability()]). Alpha (Cronbach, 1951) is given for comparison. Alpha
#' assumes that all items have the same loading in raw units (essential tau-equivalence). If
#' this is not true, alpha is lower than omega in the population. In a sample, alpha can be
#' higher, for example when the model does not fit. Both coefficients describe the sum of the raw item
#' scores, which is the usual scale score. For the sum of standardized scores, use
#' [efa_reliability()].
#'
#' ## Scales from a factor solution
#'
#' Give an [efa_fit()] (or [efa_mi()]) solution in `x` and the raw data in `data`. Each item
#' then goes to the factor with its largest absolute rotated loading (pattern coefficient), as
#' in [efa_reliability()], and the items of each factor are one scale. The scales get the names
#' of the factors. The function then analyses each scale with its own one-factor model, because
#' the scale score is the sum of its items. The function does not accept a solution with a
#' general factor (`"bifactorT"` or `"bifactorQ"` rotation) or an unrotated solution with two
#' or more factors. For these, give the scales in `scales`.
#'
#' The omega of a scale is then the omega of its own one-factor model. [efa_reliability()]
#' with the same solution computes omega from the whole model and also counts the variance from
#' the loadings on the other factors, so its omega is usually higher when items have
#' cross-loadings.
#'
#' ## Model fit
#'
#' Omega is correct only when the one-factor model fits (Savalei & Reise, 2019). The printout
#' shows a note when the fit is poor (RMSEA above .10 or SRMR above .08). These limits are
#' conventions, not tests. With three items, the model is just identified, so its fit cannot be
#' tested. With two items, the model is not identified. The function then gives only alpha.
#'
#' ## Missing values
#'
#' By default (`missing = "fiml"`), the EM algorithm estimates the covariance matrix and the
#' means of the items. It uses all available values. It assumes that the values are missing at
#' random. The one-factor model is then fitted to this covariance matrix (two-stage
#' full-information maximum likelihood; Yuan et al., 2002). With `missing = "listwise"`, the
#' function uses only the cases with values on all items of the scale. All statistics of a
#' scale come from the same covariance matrix and means. Cases without a value on any item of
#' a scale are not used for that scale.
#'
#' ## Confidence intervals
#'
#' With `b_boot`, omega and alpha of each scale get a bootstrap confidence interval. The
#' function resamples the cases and computes the coefficients of all scales from each
#' resample, in the same way as in the sample. The interval is the estimate +/- z * SE on the
#' logit scale, where the SE is the standard deviation of the logits of the bootstrap values
#' (Kelley & Pornprasertmanit, 2016). Thus, its ends are always between 0 and 1. In a
#' simulation with 6 and 10 items and 100 to 500 cases, these 95% intervals covered the
#' population value in 95% of the samples on average (at least 90% in each condition), also
#' for skewed and five-category items. The percentile intervals covered it less often.
#'
#' Before you use an interval, note:
#'
#' - It shows only the sampling error of the coefficient of the one-factor model. If the model
#'   does not fit, omega can be far from the reliability of the sum score, and the interval
#'   does not show this. Look at the model fit first.
#' - With three items, the sample omega is on average too high, so the 95% interval of omega
#'   covers less, and most of the intervals that miss the population value are above it. In the
#'   simulation, the coverage was 94% on average with loadings from .4 to .8, but only 88% with
#'   loadings from .3 to .5.
#' - If the scales come from a factor solution, the interval takes the scales as given. It does
#'   not include the uncertainty about which item belongs to which scale.
#' - There is no interval (`NA`) if the coefficient is not between 0 and 1. There are no
#'   intervals for omega and alpha if an item is deleted.
#'
#' A resample that cannot be analysed (for example, because an item has only one value) is not
#' used, and a warning gives the number. If this occurs often, do not trust the interval. The
#' column `valid_replicates` of `reliability` gives the number of resamples used. A resample in
#' which the EM algorithm or the one-factor model does not converge is used, and a warning
#' gives the number. With `missing = "fiml"`, each resample runs the EM algorithm again, which
#' can take minutes. The resamples are analysed in the `future` framework; register a plan with
#' [future::plan()] to run them in parallel. With `seed`, the result is the same for any number
#' of workers.
#'
#' ## Item statistics
#'
#' - **Item-rest correlation** (`item-rest`): the correlation of the item with the sum of the
#'   other items of the scale (the corrected item-total correlation).
#' - **Loading**: the standardized loading of the item on the factor. The function changes the
#'   signs of the loadings so that their sum is positive.
#' - **Opposite**: the loading of the item is below -.10, so the item correlates negatively
#'   with most other items. In a scale of two items, both items are opposite when their
#'   correlation is below -.10. Most often, it is a reverse-keyed item that is not recoded yet.
#'   Find the reverse-keyed items in the manual of the scale. Recode them before you compute
#'   the scale score and its reliability (Flora, 2020): subtract each value from the sum of the
#'   lowest and the highest response option (for example `6 - x` on a 1-to-5 response scale).
#'   The item-rest correlations do not always show these items. When many items are reversed,
#'   all item-rest correlations can be negative.
#' - **Omega if deleted** (`omega_del`): the omega of the scale without the
#'   item. It uses the loadings of the whole scale. The function does not fit the model again
#'   (Raykov, 2007). Thus, it is also available for a scale of three items. Its denominator is
#'   the observed variance of the shorter sum, as for omega; Raykov (2007) uses the
#'   model-implied variance, which gives almost the same value when the model fits.
#' - **Alpha if deleted** (`alpha_del`): the alpha of the scale without the
#'   item. Alpha if deleted can increase when the deletion makes the reliability lower. Thus,
#'   use omega if deleted to decide about an item (Raykov, 2007).
#'
#' Do not delete an item only because of these statistics. The content of the scale can need
#' the item. Check a decision in a new sample (Raykov, 2007).
#'
#' @param x data.frame or matrix, or an [efa_fit()] solution. The raw item data: one row per
#'   case, one column per item. All items must be numeric (or logical). Include only item
#'   columns (no identifier or demographic columns), or select the items with `scales`. SPSS
#'   user-missing values (from `haven::read_sav(user_na = TRUE)`) are taken as missing
#'   values. With an [efa_fit()] solution, the scales come from its loadings (see Details),
#'   and `data` gives the raw data.
#' @param data data.frame or matrix. The raw item data, if `x` is an [efa_fit()] solution. It
#'   must have a column for each variable of the solution.
#' @param scales list. The items of each scale: a named list of character vectors of column
#'   names, for example `list(ethical = paste0("ethR_", 1:6))`. A character vector gives one
#'   scale. If `NULL` (default), all columns are one scale. Not used if `x` is an [efa_fit()]
#'   solution.
#' @param missing character. How to handle missing values: `"fiml"` (default) for
#'   full-information maximum likelihood, or `"listwise"` to use only the complete cases. Data
#'   without missing values give the same results with both.
#' @param b_boot numeric. The number of bootstrap samples for the confidence intervals of omega
#'   and alpha, at least 2; 1000 is a usual value. If `NULL` (default), there are no intervals.
#' @param ci numeric. The level of the confidence intervals, greater than 0 and smaller than 1.
#'   Default is .95. Used only with `b_boot`.
#' @param seed numeric. An optional seed for the random-number generator. Used only with
#'   `b_boot`.
#'
#' @returns An object of class `efa_item_analysis`, a list with:
#'   \item{reliability}{The reliability coefficients of each scale, an [efa_reliability()]
#'     object. With `b_boot`, it has the columns `ci_lower`, `ci_upper`, and
#'     `valid_replicates`.}
#'   \item{items}{A data frame with one row per item and scale: `scale`, `item`, `n` (the
#'     number of values of the item; with `missing = "listwise"`, the number of complete
#'     cases), `mean`, `sd`, `missing` (the share of missing values among the cases with a
#'     value on at least one item of the scale), `loading`, `item_rest`, `omega_if_deleted`,
#'     `alpha_if_deleted`, and `opposite` (see Details).}
#'   \item{scales}{A data frame with one row per scale: `scale`, `n_items`, `n` (the number of
#'     cases used), `n_complete` (the number of cases with values on all items), `missing`
#'     (`"none"`, `"fiml"`, or `"listwise"`), and `alpha_standardized` (the alpha of the sum
#'     of the standardized scores).}
#'   \item{fit}{A named list with the one-factor [efa_fit()] solution of each scale (`NULL`
#'     for a scale of two items).}
#'
#' @source Cronbach, L. J. (1951). Coefficient alpha and the internal structure of tests.
#'   Psychometrika, 16, 297-334.
#' @source Flora, D. B. (2020). Your coefficient alpha is probably wrong, but which
#'   coefficient omega is right? A tutorial on using R to obtain better reliability
#'   estimates. Advances in Methods and Practices in Psychological Science, 3, 484-501,
#'   and its supplemental material.
#' @source Kelley, K., & Pornprasertmanit, S. (2016). Confidence intervals for population
#'   reliability coefficients: Evaluation of methods, recommendations, and software for
#'   composite measures. Psychological Methods, 21, 69-92.
#' @source McDonald, R. P. (1999). Test theory: A unified treatment. Mahwah, NJ: Erlbaum.
#' @source Raykov, T. (2007). Reliability if deleted, not 'alpha if deleted': Evaluation of
#'   scale reliability following component deletion. British Journal of Mathematical and
#'   Statistical Psychology, 60, 201-216.
#' @source Savalei, V., & Reise, S. P. (2019). Don't forget the model: A commentary on
#'   McNeish (2018). Collabra: Psychology, 5, 36.
#' @source Yuan, K.-H., Marshall, L. L., & Bentler, P. M. (2002). A unified approach to
#'   exploratory factor analysis with missing data, nonnormal data, and in the presence of
#'   outliers. Psychometrika, 67, 95-121.
#'
#' @family reliability coefficients
#' @seealso [efa_reliability()] for the coefficients of a fitted factor solution, and
#'   [efa_screen()] for the response categories and the outliers of the data.
#'
#' @export
#'
#' @examples
#' ## The ethical and the financial items of the DOSPERT (answers from 1 to 7).
#' dospert <- DOSPERT_raw[, 1:12]
#'
#' ## One scale: the six ethical items.
#' efa_item_analysis(dospert[, 1:6])
#'
#' ## With 95% bootstrap intervals for omega and alpha.
#' efa_item_analysis(dospert[, 1:6], b_boot = 200, seed = 1)
#'
#' ## Two scales, given by hand. The financial items do not measure one factor, so the
#' ## printout shows a poor fit.
#' efa_item_analysis(dospert, scales = list(ethical = paste0("ethR_", 1:6),
#'                                          financial = paste0("finR_", 1:6)))
#'
#' ## The scales of a factor solution: each item goes to the factor with its largest
#' ## loading. The financial items split into two factors of three items.
#' ## summary() shows all statistics.
#' fit <- efa_fit(dospert, n_factors = 3)
#' ia <- efa_item_analysis(fit, dospert)
#' summary(ia)
#'
#' ## Make ethR_3 reverse-keyed. The printout marks it "opposite". To correct such an
#' ## item, recode it with 8 - x.
#' ethical <- dospert[, 1:6]
#' ethical$ethR_3 <- 8 - ethical$ethR_3
#' efa_item_analysis(ethical)
#'
efa_item_analysis <- function(x, data = NULL, scales = NULL,
                              missing = c("fiml", "listwise"), b_boot = NULL, ci = .95,
                              seed = NULL) {
  .local_fixed_notation()
  missing <- .match_arg_ci(missing)
  .assert_boot_args(b_boot, ci, seed)
  arg <- "x"

  if (inherits(x, "EFA")) {
    if (is.null(data)) {
      cli::cli_abort(
        c("{.arg data} is required when {.arg x} is a factor solution.",
          "i" = "The item statistics need the raw data: give them in {.arg data}."),
        class = "efa_reliability_missing_data"
      )
    }
    if (!is.null(scales)) {
      cli::cli_warn(
        c("{.arg scales} is not used when {.arg x} is a factor solution.",
          "i" = "The scales come from the loadings of the solution."),
        class = "efa_reliability_args_ignored"
      )
    }
    scales <- .rel_scales_from_fit(x)
    absent <- setdiff(unlist(scales), colnames(data))
    if (length(absent) > 0) {
      cli::cli_abort(
        c("Some variables of the factor solution are not columns of {.arg data}.",
          "x" = "Not found: {.val {absent}}.",
          "i" = "Give the raw data that the solution was fitted to. {.arg data} and the
                 solution must have the same variable names."),
        class = "efa_reliability_bad_scales"
      )
    }
    x <- data
    arg <- "data"
  } else if (!is.data.frame(x) && !is.matrix(x)) {
    cli::cli_abort(
      c("{.arg x} must be raw item data (a data frame or a matrix) or an {.fn efa_fit} solution.",
        "x" = "You supplied {.obj_type_friendly {x}}.", .simulated_hint(x, raw_only = TRUE)),
      class = "efa_reliability_invalid_input"
    )
  } else if (!is.null(data)) {
    # A second positional argument is most often a misplaced `scales` or a swapped order.
    cli::cli_abort(
      c("{.arg data} is used only when {.arg x} is a factor solution.",
        "i" = if (inherits(data, "EFA")) {
          "Give the solution first: {.code efa_item_analysis(fit, data)}."
        } else if (is.list(data) && !is.data.frame(data) || is.character(data)) {
          "To name the scales, write {.code scales = ...}."
        } else {
          "Give the raw data in {.arg x} only."
        }),
      class = "efa_reliability_misplaced_data"
    )
  }

  raw <- .rel_raw_scales(x, scales = scales, missing = missing, arg = arg)
  # The printout states that a scale of two items has no omega.
  reliability <- withCallingHandlers(
    .rel_raw_result(raw, variance = "correlation", metric = "raw"),
    efa_reliability_two_items = function(m) invokeRestart("muffleMessage"))
  reliability <- .rel_raw_ci(reliability, raw, b_boot = b_boot, ci = ci, seed = seed)

  items <- do.call(rbind, lapply(raw, .ia_item_stats))
  rownames(items) <- NULL

  scale_info <- data.frame(
    scale = vapply(raw, `[[`, character(1), "label"),
    n_items = vapply(raw, function(s) length(s$items), integer(1)),
    n = vapply(raw, `[[`, numeric(1), "n"),
    n_complete = vapply(raw, `[[`, numeric(1), "n_complete"),
    missing = vapply(raw, `[[`, character(1), "method"),
    alpha_standardized = vapply(raw, function(s) .alpha_coef(stats::cov2cor(s$S)),
                                numeric(1)),
    stringsAsFactors = FALSE
  )

  fits <- stats::setNames(lapply(raw, `[[`, "fit"), scale_info$scale)

  structure(list(reliability = reliability, items = items, scales = scale_info,
                 fit = fits),
            class = "efa_item_analysis")
}


# The scales of an efa_fit() solution: each variable goes to the factor with its largest
# absolute loading (rotated pattern; unrotated for one factor), as in efa_reliability().
.rel_scales_from_fit <- function(fit, error_call = rlang::caller_env()) {
  L <- unclass(fit$unrot_loadings)
  rotation <- fit$settings$rotation %||% "none"
  if (NCOL(L) > 1L) {
    if (rotation == "none") {
      cli::cli_abort(
        c("{.arg x} is an unrotated solution with {NCOL(L)} factors.",
          "i" = "Refit it with a rotation, or give the scales in {.arg scales}."),
        class = "efa_reliability_not_rotated", call = error_call
      )
    }
    if (.is_bifactor(rotation)) {
      cli::cli_abort(
        c("{.arg x} has a general factor ({.code rotation = \"{rotation}\"}), which loads on all items.",
          "i" = "Give the scales in {.arg scales}, with the raw data in {.arg x}."),
        class = "efa_reliability_bifactor_scales", call = error_call
      )
    }
    L <- unclass(fit$rot_loadings)
  }
  labels <- colnames(L) %||% paste0("F", seq_len(ncol(L)))
  map <- .rel_map(L) == 1
  scales <- stats::setNames(lapply(seq_len(ncol(L)), function(j) rownames(L)[map[, j]]),
                            labels)
  few <- labels[lengths(scales) < 2L]
  if (length(few) > 0) {
    cli::cli_abort(
      c("{cli::qty(few)}The factor{?s} {.val {few}} {?has/have} fewer than two items with
         {?its/their} largest loading on {?it/them}.",
        "i" = "Fit fewer factors, or give the scales in {.arg scales}."),
      class = "efa_reliability_few_items", call = error_call
    )
  }
  scales
}


# Cronbach's (1951) alpha of the sum of the variables of the covariance matrix C.
.alpha_coef <- function(C) {
  k <- ncol(C)
  k / (k - 1) * (1 - sum(diag(C)) / sum(C))
}


# An item is "opposite" when its loading (in a scale of two items: their correlation) is
# below -.10. A loading near zero is no evidence of a reverse-keyed item.
.ia_opposite <- function(v) v < -0.10


# Read raw item data for efa_reliability() and efa_item_analysis(). Check the items; then, for
# each scale, estimate the covariance matrix and the means (EM, or the complete cases) and fit
# a one-factor ML model (none for two items). Returns one list per scale, with the checked items
# of all cases in the attribute "data".
.rel_raw_scales <- function(x, scales = NULL, missing = "fiml",
                            arg = "x", error_call = rlang::caller_env()) {

  x <- if (is.data.frame(x)) .user_na_to_na(x) else as.data.frame(x)
  if (is.null(names(x)) || anyDuplicated(names(x))) {
    cli::cli_abort(
      c("The columns of {.arg {arg}} must have unique names.",
        "i" = "The names identify the items in the output and in {.arg scales}."),
      class = "efa_reliability_raw_names", call = error_call
    )
  }

  scales <- .rel_raw_scale_list(scales, names(x), error_call = error_call)
  used <- unique(unlist(scales))

  bad_type <- used[!vapply(x[used], function(v) is.numeric(v) || is.logical(v), logical(1))]
  if (length(bad_type) > 0) {
    cli::cli_abort(
      c("All items must be numeric.",
        "x" = "{.val {bad_type}} {?is/are} not numeric.",
        "i" = "Give only the item columns, or name the items in {.arg scales}.",
        "i" = "Convert text items to numbers first. For a factor, check the order of its
               levels; for numbers stored as text, use {.code as.numeric(as.character(x))}."),
      class = "efa_reliability_raw_not_numeric", call = error_call
    )
  }

  data <- data.matrix(x[used])
  # A correlation, covariance, or loading matrix is not raw data. Answers to items are whole
  # numbers or have values outside [-1, 1]; loadings and correlations do not.
  if (.is_cormat(data) || .is_covmat(data) ||
      (all(abs(data) <= 1, na.rm = TRUE) && any(data != round(data), na.rm = TRUE))) {
    cli::cli_abort(
      c("{.arg {arg}} looks like a correlation, covariance, or loading matrix, not raw data.",
        "i" = "Give the answers of the cases: one row per case, one column per item.",
        "i" = "To compute the coefficients of a fitted solution, give the solution itself.",
        "i" = "If these are raw scores between -1 and 1, multiply them by 10. The
               coefficients do not change."),
      class = "efa_reliability_not_raw", call = error_call
    )
  }
  .assert_finite_data(data, error_call = error_call)

  # An identifier (a whole number that is different in every case) is not an item.
  id_like <- used[apply(data, 2L, function(v) {
    v <- v[!is.na(v)]
    length(v) >= 10L && all(v == round(v)) && !anyDuplicated(v)
  })]
  if (length(id_like) > 0) {
    cli::cli_warn(
      c("{.val {id_like}} {?has/have} a different whole number in every case, as an
         identifier has.",
        "i" = "Give only the item columns, or name the items in {.arg scales}."),
      class = "efa_reliability_id_column"
    )
  }

  ec <- estimate_control()

  raw <- lapply(names(scales), function(label) {

    items <- scales[[label]]
    k <- length(items)
    m <- data[, items, drop = FALSE]
    # Cases without a value on any item of this scale carry no information.
    m <- m[rowSums(!is.na(m)) > 0, , drop = FALSE]
    prop_missing <- colMeans(is.na(m))
    n_obs <- colSums(!is.na(m))
    complete <- stats::complete.cases(m)
    method <- if (!anyNA(m)) "none" else missing
    used_rows <- if (method == "listwise") complete else rep(TRUE, nrow(m))
    if (method == "listwise") n_obs[] <- sum(complete)

    n <- sum(used_rows)
    if (n <= k) {
      cli::cli_abort(
        c("The scale {.val {label}} has too few cases.",
          "x" = "It has {n} case{?s} for {k} items.",
          "i" = if (method == "listwise") {
            "Use {.code missing = \"fiml\"}, which uses the cases with missing values too."
          } else {
            "The covariance matrix of {k} items needs more than {k} cases."
          }),
        class = "efa_reliability_too_few_cases", call = error_call
      )
    }

    sds <- apply(m[used_rows, , drop = FALSE], 2L, stats::sd, na.rm = TRUE)
    constant <- items[!is.finite(sds) | sds == 0]
    if (length(constant) > 0) {
      cli::cli_abort(
        c("Each item needs at least two different values.",
          "x" = "{.val {constant}} {?has/have} only one value or none in the cases used.",
          "i" = "{cli::qty(constant)}Remove {?this item/these items} from the scale."),
        class = "efa_reliability_constant_item", call = error_call
      )
    }

    # The fit of a scale with three items is just identified (df = 0), which is expected
    # here and does not need a warning.
    fit <- if (k >= 3L) {
      tryCatch(
        withCallingHandlers(
          efa_fit(m, n_factors = 1, estimator = "ML",
                  cor_method = if (method == "fiml") "fiml" else "pearson",
                  use = if (method == "listwise") "complete.obs" else "pairwise.complete.obs"),
          efa_just_identified = function(w) invokeRestart("muffleWarning")),
        error = function(e) {
          cli::cli_abort("The one-factor model of the scale {.val {label}} cannot be fitted.",
                         parent = e, class = "efa_reliability_scale_fit", call = error_call)
        })
    }

    if (method == "fiml") {
      # The EM moments: from the FIML fit (k >= 3), else estimated here. The EM covariance has
      # the divisor n; rescaled to n - 1 as for complete data. All coefficients are ratios and
      # do not change.
      if (is.null(fit)) {
        em <- .fiml_em_moments(m, max_iter = ec$fiml_max_iter, tol = ec$fiml_tol)
        sigma <- em$sigma
        mu <- em$mu
      } else {
        sigma <- unclass(fit$orig_R) * tcrossprod(fit$item_sd)
        mu <- fit$item_moments[, "mean"]
      }
      S <- sigma * n / (n - 1)
    } else {
      S <- stats::cov(m[complete, , drop = FALSE])
      mu <- colMeans(m[complete, , drop = FALSE])
    }
    dimnames(S) <- list(items, items)
    mu <- stats::setNames(as.numeric(mu), items)

    list(label = label, items = items, S = S, mu = mu, n = as.numeric(n),
         n_complete = as.numeric(sum(complete)), n_obs = n_obs, prop_missing = prop_missing,
         method = method, fit = fit)
  })
  attr(raw, "data") <- data
  raw
}


# Check `scales` and return it as a named list of item vectors. Without names, a single scale
# is labelled "scale" and several scales "scale1", "scale2", ...
.rel_raw_scale_list <- function(scales, columns, error_call = rlang::caller_env()) {

  if (is.null(scales)) scales <- list(columns)
  if (is.character(scales)) scales <- list(scales)

  if (!is.list(scales) || length(scales) == 0L ||
      !all(vapply(scales, function(s) is.character(s) && length(s) > 0L && !anyNA(s),
                  logical(1)))) {
    cli::cli_abort(
      c("{.arg scales} must be a list of character vectors with the item names of each scale.",
        "i" = "For example: {.code list(ethical = c(\"ethR_1\", \"ethR_2\", \"ethR_3\"))}."),
      class = "efa_reliability_bad_scales", call = error_call
    )
  }

  labels <- names(scales)
  if (is.null(labels)) labels <- character(length(scales))
  default <- if (length(scales) == 1L) "scale" else paste0("scale", seq_along(scales))
  labels[is.na(labels) | !nzchar(labels)] <- default[is.na(labels) | !nzchar(labels)]
  if (anyDuplicated(labels)) {
    cli::cli_abort(
      c("The scales must have unique names.",
        "x" = "{.val {unique(labels[duplicated(labels)])}} occur{?s/} more than once."),
      class = "efa_reliability_bad_scales", call = error_call
    )
  }
  names(scales) <- labels

  unknown <- setdiff(unique(unlist(scales)), columns)
  if (length(unknown) > 0) {
    cli::cli_abort(
      c("Some items in {.arg scales} are not columns of the data.",
        "x" = "Unknown: {.val {unknown}}."),
      class = "efa_reliability_bad_scales", call = error_call
    )
  }
  dup <- labels[vapply(scales, anyDuplicated, integer(1)) > 0]
  if (length(dup) > 0) {
    cli::cli_abort(
      c("Each item can occur only once in a scale.",
        "x" = "{cli::qty(dup)}The scale{?s} {.val {dup}} {?has/have} an item more than once."),
      class = "efa_reliability_bad_scales", call = error_call
    )
  }
  few <- labels[lengths(scales) < 2L]
  if (length(few) > 0) {
    cli::cli_abort(
      c("Each scale needs at least two items.",
        "x" = "{cli::qty(few)}The scale{?s} {.val {few}} {?has/have} only one item."),
      class = "efa_reliability_few_items", call = error_call
    )
  }

  scales
}


# The efa_reliability result of the scales from .rel_raw_scales(). A scale with a fit is
# scored as its one-factor solution; a scale of two items has alpha only. The keying warning
# names the "opposite" items of the scale, or no item when no loading is below -.10.
.rel_raw_result <- function(raw, variance, metric) {

  parts <- lapply(raw, function(s) {

    if (!is.null(s$fit)) {
      keyed <- FALSE
      res <- withCallingHandlers(
        efa_reliability(s$fit, variance = variance, metric = metric, fac_names = s$label),
        efa_reliability_mixed_keying = function(w) {
          keyed <<- TRUE
          invokeRestart("muffleWarning")
        })
      if (keyed) {
        neg <- s$items[.ia_opposite(s$fit$unrot_loadings[, 1])]
        where <- if (length(raw) > 1L) paste0("In the scale \"", s$label, "\", ") else ""
        # The negative loadings can cancel the positive ones while all are near zero: then
        # no item is named as reverse-keyed.
        msg <- if (length(neg) > 0L) {
          c("{where}{.val {neg}} {?has a/have} negative loading{?s}:
             {?it correlates/they correlate} negatively with most other items.",
            "i" = "Find the reverse-keyed items in the manual of the scale. Recode them:
                   subtract each value from the sum of the lowest and the highest response
                   option (for example, on a 1-to-5 scale, 1 becomes 5 and 2 becomes 4).
                   Then compute the coefficients again (Flora, 2020).")
        } else {
          lead <- if (nzchar(where)) paste0(where, "the") else "The"
          c("{lead} negative loadings cancel a large part of the positive ones, but no
             loading is below -.10.",
            "i" = "The items do not measure one construct well. Check the content of the
                   scale before you use its sum.")
        }
        cli::cli_warn(msg, class = "efa_reliability_mixed_keying")
      }
      return(res)
    }

    cli::cli_inform(
      c("i" = "The scale {.val {s$label}} has two items. A one-factor model of two items is
               not identified, so omega is not given.",
        " " = "Alpha assumes that both items have the same loading. For standardized
               scores, it equals the Spearman-Brown coefficient."),
      class = "efa_reliability_two_items"
    )
    if (.ia_opposite(stats::cov2cor(s$S)[1L, 2L])) {
      cli::cli_warn(
        c("The two items of the scale {.val {s$label}} correlate negatively.",
          "i" = "One of them is probably reverse-keyed. Recode it, then compute the
                 coefficients again (Flora, 2020)."),
        class = "efa_reliability_mixed_keying"
      )
    }
    C <- if (metric == "raw") s$S else stats::cov2cor(s$S)
    data.frame(coefficient = "alpha", level = "general", factor = s$label,
               group = NA_character_, value = .alpha_coef(C), n_items = 2L,
               stringsAsFactors = FALSE)
  })

  # One table in the row order of a single solution: by coefficient, then by scale.
  out <- do.call(rbind, lapply(parts, function(p) data.frame(unclass(p),
                                                             stringsAsFactors = FALSE)))
  reg <- .reliability_registry()
  labels <- vapply(raw, `[[`, character(1), "label")
  out <- out[order(match(out$coefficient, reg$coefficient), match(out$factor, labels)), ,
             drop = FALSE]
  rownames(out) <- NULL
  misfit <- vapply(raw, function(s) .one_factor_misfit(s$fit), logical(1))
  .new_efa_reliability(out,
                       settings = list(variance = variance, no_general = FALSE, metric = metric,
                                       poor_fit = unname(labels[misfit])),
                       kind = stats::setNames(reg$kind, reg$coefficient)[unique(out$coefficient)])
}


# Add the bootstrap intervals of omega and alpha to `res`, the result of .rel_raw_result(); the
# other coefficients get NA. The resamples are drawn here from all cases of the data, so a scale
# gets the same interval alone and together with other scales. The interval is normal on the logit
# scale (Kelley & Pornprasertmanit, 2016, eqs. 31-33). In a simulation (3 to 10 items,
# N 100-500, normal, skewed, and categorical items), it covered better than the percentile and
# the BCa interval, which were too low most of all for alpha. Without `b_boot`, `res` is returned
# as it is.
.rel_raw_ci <- function(res, raw, b_boot, ci, seed) {

  if (is.null(b_boot)) return(res)
  .set_local_seed(seed)

  settings <- attr(res, "settings")
  cols <- c("omega_total", "alpha", "nonconverged")
  rows <- which(res$coefficient %in% cols)
  if (length(rows) == 0L) {
    cli::cli_warn(
      c("{.arg b_boot} is not used for these {.arg coefficients}.",
        "i" = "Only omega total and alpha get intervals."),
      class = "efa_reliability_args_ignored"
    )
    return(res)
  }

  data <- attr(raw, "data")
  n <- nrow(data)
  boot_idx <- lapply(seq_len(b_boot), function(i) sample.int(n, replace = TRUE))
  # The replicates draw no random numbers, so they need no seed of their own.
  reps <- future.apply::future_lapply(
    boot_idx, .rel_raw_rep, data = data, scales = lapply(raw, `[`, c("items", "method")),
    variance = settings$variance, metric = settings$metric, ec = estimate_control(),
    future.seed = FALSE)
  labels <- vapply(raw, `[[`, character(1), "label")
  reps <- array(unlist(reps), c(length(cols), length(raw), b_boot), list(cols, labels, NULL))

  limits <- data.frame(ci_lower = rep(NA_real_, nrow(res)), ci_upper = NA_real_,
                       valid_replicates = NA_integer_)
  undefined <- dropped <- character(0)
  for (i in rows) {
    est <- res$value[i]
    what <- paste0(if (res$coefficient[i] == "alpha") "alpha" else "omega",
                   if (length(raw) > 1L) paste0(" of the scale \"", res$factor[i], "\""))
    if (!isTRUE(est > 0 && est < 1)) {
      undefined <- c(undefined, what)
      next
    }
    b <- reps[res$coefficient[i], res$factor[i], ]
    b <- b[is.finite(b) & b > 0 & b < 1]
    limits$valid_replicates[i] <- length(b)
    if (length(b) < b_boot) dropped <- c(dropped, paste0(what, ": ", b_boot - length(b)))
    if (length(b) >= 2L) {
      limits[i, c("ci_lower", "ci_upper")] <- stats::plogis(
        stats::qlogis(est) +
          c(-1, 1) * stats::qnorm((1 + ci) / 2) * stats::sd(stats::qlogis(b)))
    }
  }

  if (length(undefined) > 0L) {
    cli::cli_warn(
      c("No interval for {undefined}: the value is not between 0 and 1.",
        "i" = "Check the scale for reverse-keyed items and for items that do not belong to it."),
      class = "efa_reliability_ci_undefined"
    )
  }
  if (length(dropped) > 0L) {
    cli::cli_warn(
      c("Some of the {b_boot} bootstrap replicates are not used for the intervals.",
        stats::setNames(gsub("([{}])", "\\1\\1", dropped), rep("*", length(dropped))),
        "i" = "The resample could not be analysed (for example, an item had only one value), or
               the value was not between 0 and 1. If this occurs often, do not trust the
               interval."),
      class = "efa_boot_replicate_failed"
    )
  }
  n_analyses <- b_boot * length(raw)
  n_nonconverged <- sum(reps["nonconverged", , ], na.rm = TRUE)
  if (n_nonconverged > 0L) {
    cli::cli_warn(
      c("In {n_nonconverged} of {n_analyses} scale analyses of the bootstrap replicates, the EM
         algorithm for missing values or the one-factor model did not converge.",
        "i" = "If this occurs often, the intervals can be wrong."),
      class = "efa_boot_nonconvergence"
    )
  }

  # The new columns follow the value.
  at <- seq_len(match("value", names(res)))
  .new_efa_reliability(data.frame(unclass(res)[at], limits, unclass(res)[-at]),
                       settings = c(settings, list(b_boot = b_boot, ci = ci)),
                       kind = attr(res, "kind"))
}

# One bootstrap replicate for .rel_raw_ci(): omega, alpha, and non-convergence of each scale from
# the cases `ind`; NA for a scale that cannot be analysed. A top-level function, so the parallel
# workers get the data only once.
.rel_raw_rep <- function(ind, data, scales, variance, metric, ec) {
  data <- data[ind, , drop = FALSE]
  vapply(scales, function(s) {
    tryCatch(
      suppressMessages(suppressWarnings(
        .rel_raw_coef(data[, s$items, drop = FALSE], s$method, variance, metric, ec))),
      error = function(e) rep(NA_real_, 3L))
  }, numeric(3L))
}

# Omega, alpha, and non-convergence (0 or 1; of the EM algorithm or the fit) of the items `m`,
# computed as in .rel_raw_scales() and efa_reliability(), without the parts that a replicate does
# not need. NA where these functions refuse the data; omega is NA for two items.
.rel_raw_coef <- function(m, method, variance, metric, ec) {
  m <- m[rowSums(!is.na(m)) > 0, , drop = FALSE]
  if (method == "listwise") m <- m[stats::complete.cases(m), , drop = FALSE]
  k <- ncol(m)
  constant <- apply(m, 2L, function(v) {
    v <- v[!is.na(v)]
    all(v == v[1L])
  })
  if (nrow(m) <= k || any(constant)) return(rep(NA_real_, 3L))

  em <- if (method == "fiml") {
    .fiml_em_moments(m, max_iter = ec$fiml_max_iter, tol = ec$fiml_tol)
  }
  em_failed <- isFALSE(em$converged)
  S <- if (is.null(em)) stats::cov(m) else em$sigma
  sds <- sqrt(diag(S))
  R <- stats::cov2cor(S)
  if (metric == "standardized") {
    S <- R
    sds[] <- 1
  }
  if (k == 2L) return(c(NA_real_, .alpha_coef(S), as.numeric(em_failed)))

  screened <- .screen_cor(R)
  if (screened$status == "singular") return(rep(NA_real_, 3L))
  fit <- .estimate_from_control(screened$R, ec, method = "ML", n_factors = 1, N = nrow(m),
                                lean = TRUE, gof = FALSE)
  lam <- fit$unrot_loadings[, 1L]
  common <- sum(lam * sds)^2
  total <- if (variance == "correlation") sum(S) else common + sum((1 - lam^2) * sds^2)
  c(common / total, .alpha_coef(S), as.numeric(em_failed || fit$convergence != 0))
}


# The item statistics of one scale from .rel_raw_scales(), all from its covariance matrix S:
# item-rest correlation, and omega and alpha if deleted (omega from the loadings of the whole
# scale as in Raykov, 2007, Eq. 15, but over the observed variance of the shortened sum).
.ia_item_stats <- function(s) {

  S <- s$S
  k <- ncol(S)
  sds <- sqrt(diag(S))

  item_rest <- vapply(seq_len(k), function(i) {
    sum(S[i, -i]) / sqrt(S[i, i] * sum(S[-i, -i]))
  }, numeric(1))

  if (is.null(s$fit)) {
    loading <- omega_del <- alpha_del <- rep(NA_real_, k)
    opposite <- rep(.ia_opposite(stats::cov2cor(S)[1L, 2L]), k)
  } else {
    loading <- as.numeric(s$fit$unrot_loadings[, 1])
    lam_raw <- loading * sds
    omega_del <- vapply(seq_len(k), function(i) {
      sum(lam_raw[-i])^2 / sum(S[-i, -i])
    }, numeric(1))
    alpha_del <- vapply(seq_len(k), function(i) .alpha_coef(S[-i, -i, drop = FALSE]),
                        numeric(1))
    opposite <- .ia_opposite(loading)
  }

  data.frame(scale = s$label, item = s$items, n = as.numeric(s$n_obs),
             mean = as.numeric(s$mu), sd = sds, missing = as.numeric(s$prop_missing),
             loading = loading, item_rest = item_rest, omega_if_deleted = omega_del,
             alpha_if_deleted = alpha_del, opposite = opposite,
             stringsAsFactors = FALSE, row.names = NULL)
}
