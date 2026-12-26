#' Comparison data
#'
#' Factor retention method introduced by Ruscio and Roche (2012). The code was
#' adapted from the CD code published by Auerswald and Moshagen (2019), available
#' at <https://osf.io/x5cz2/>.
#'
#' @param x data.frame or matrix. Dataframe or matrix of raw data.
#' @param n_factors_max numeric. The maximum number of factors to test against.
#'  Larger numbers will increase the duration the procedure takes, but test more
#'  possible solutions. If left NA (default) the maximum number of factors for
#'  which the model is still over-identified (df > 0) is used.
#' @param n_pop numeric. Size of finite populations of comparison data. Default
#'  is 10000.
#' @param n_samples numeric. Number of samples drawn from each population.
#'  Default is 500.
#' @param alpha numeric. The alpha level used to test the significance of the
#'  improvement added by an additional factor. Default is .30.
#' @param cor_method character. One of `"pearson"` (default), `"spearman"`, or
#'   `"kendall"`, passed to [stats::cor()]. Ruscio and Roche (2012) use Pearson
#'   correlations, and the comparison data keep the observed values of each variable, so
#'   `"pearson"` also suits ordinal data. `"poly"` and `"tetra"` are not available.
#' @param max_iter numeric. The maximum number of iterations after which the
#'  iterative PAF procedure inside the comparison-data generation is halted; it
#'  does not cap an EFA of `x`. Default is 50.
#' @param ... Only for the former argument names `N_pop` and `N_samples`,
#'   which still work. Any other argument is an error.
#'
#' @details Comparison data (CD) extends parallel analysis by reproducing the
#' observed correlation matrix rather than generating random data: datasets with a
#' known factor structure are generated with an increasing number of factors, and
#' the smallest number for which adding a further factor no longer significantly
#' improves the reproduction of the observed eigenvalues is retained (Ruscio &
#' Roche, 2012).
#'
#' Because it reproduces the observed correlation structure instead of a null model,
#' CD was among the more accurate criteria across a broad range of conditions in
#' Ruscio and Roche (2012). It is, however, the only criterion in this family that
#' requires raw data, and by some margin the most computationally intensive one: a
#' finite population of `n_pop` cases is generated and `n_samples` samples are drawn
#' from it at every candidate factor count. It is therefore a good choice when the
#' raw data are at hand and the runtime is acceptable, and a poor one for a quick
#' look at a correlation matrix.
#'
#' The comparison data are obtained by simulation, so the suggested number of factors
#' varies slightly from run to run. Call [base::set.seed()] beforehand to make a run
#' reproducible.
#'
#' The search starts with one factor, so CD never suggests 0 factors, not even for
#' uncorrelated variables. Use Bartlett's test ([efa_bartlett()]) to check for these.
#'
#' Note that if the data contains missing values, these will be removed for the
#' comparison data procedure using [`stats::na.omit()`][stats::na.fail]. If
#' missing data should be treated differently, e.g., by imputation, do this outside
#' `efa_cd()` and then pass the complete data.
#'
#' @returns An object of class `efa_retention` (see [print.efa_retention()] and
#'   [plot.efa_retention()] for the print and plot methods). Its main fields are:
#' \item{n_factors}{A named numeric vector (`"CD"`) with the suggested number of
#'   factors according to comparison data results.}
#' \item{results}{A list with a single record holding the mean RMSE between the
#'   eigenvalues of the generated and the entered data per number of factors
#'   (used for the plot) and, in `rmse_eigenvalues`, the per-sample RMSE matrix
#'   (rows are samples, columns are factor counts; columns beyond the last tested
#'   factor count are `NA`).}
#' \item{settings}{A list of the settings used.}
#'
#' @source Auerswald, M., & Moshagen, M. (2019). How to determine the number of
#' factors to retain in exploratory factor analysis: A comparison of extraction
#' methods under realistic conditions. Psychological Methods, 24(4), 468–491.
#' https://doi.org/10.1037/met0000200
#'
#' @source Ruscio, J., & Roche, B. (2012). Determining the number of factors to
#' retain in an exploratory factor analysis using comparison data of known
#' factorial structure. Psychological Assessment, 24, 282–292.
#' doi: 10.1037/a0025697
#'
#' @family factor retention criteria
#'
#' @seealso [efa_retain()] as a wrapper function for this and the other factor
#'   retention criteria.
#'
#' @export
#'
#'
#' @examples
#' \donttest{
#' # determine n factors of the GRiPS
#' efa_cd(GRiPS_raw, n_pop = 500, n_samples = 20)
#'
#' # determine n factors of the DOSPERT risk subscale
#' efa_cd(DOSPERT_raw, n_pop = 500, n_samples = 20)
#'}
efa_cd <- function(x, n_factors_max = NA, n_pop = 10000, n_samples = 500, alpha = .30,
               cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
               max_iter = 50, ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_cd")) return(.recall_renamed("efa_cd"))
  .reject_dots(...names(), ...length(), fn = "efa_cd")

  # Perform argument checks
  x <- .assert_cor_input(x, raw_only = TRUE)

  if (.is_cormat(x)) {
    cli::cli_abort("{.arg x} is a correlation matrix, but CD only works with raw data.",
                   class = "efa_cd_needs_raw")
  }

  if (inherits(x, c("tbl_df", "tbl"))) {
    x <- as.data.frame(x)
  }

  cor_method <- .match_arg_ci(cor_method)
  .reject_poly_reference(
    cor_method, "efa_cd",
    why = "{.fn {fn}} makes its comparison data from the observed values of each variable, so {.val pearson} also suits ordinal data.")

  .assert_args({
    checkmate::assert_count(n_factors_max, na.ok = TRUE, positive = TRUE)
    checkmate::assert_count(n_pop)
    checkmate::assert_count(n_samples, positive = TRUE)
    checkmate::assert_number(alpha, lower = 0, upper = 1)
    checkmate::assert_count(max_iter, positive = TRUE)
  })

  if (n_pop < 2L) {
    cli::cli_abort(
      c("The comparison-data population needs at least 2 cases.",
        "x" = "{.arg n_pop} is {n_pop}."),
      class = "efa_cd_degenerate_population"
    )
  }

  # CD deletes incomplete rows. With fewer than two complete rows every variable would look
  # constant below, so say what is wrong.
  n_complete <- sum(stats::complete.cases(x))
  if (n_complete < 2L) {
    nms <- colnames(x)
    if (is.null(nms)) nms <- paste0("V", seq_len(ncol(x)))
    empty <- nms[colSums(!is.na(x)) == 0]
    cli::cli_abort(
      c("Comparison data need at least two complete rows.",
        "x" = "{n_complete} row{?s} {?is/are} complete across all variables.",
        if (length(empty)) c("x" = "{cli::qty(empty)}Variable{?s} {.val {empty}} {?has/have} no observed values."),
        "i" = if (anyNA(x)) {
          "Remove variables with many missing values, or impute the missing values."
        } else {
          "Supply data with at least two cases."
        }),
      class = "efa_cor_no_complete_cases"
    )
  }

  if (any(is.na(x))) {
    n_row_complete <- nrow(x)
    x <- stats::na.omit(x)
    n_row_new <- nrow(x)
    n_rows_removed <- n_row_complete - n_row_new

    cli::cli_warn(
      c("Comparison data uses only the rows without missing values.",
        "i" = "{n_rows_removed} of {n_row_complete} row{?s} removed."),
      class = "efa_cd_missing_removed"
    )
  }
  n_cases <- nrow(x)
  k <- ncol(x)

  # A constant variable has no correlation, so its row and column of R are NA and the
  # eigenvalue decomposition below would abort with a base-R error. It also cannot be
  # reproduced by the comparison-data generation. Reject it here, naming the columns.
  # Checked after the listwise deletion above, which can leave a variable constant.
  n_distinct <- apply(x, 2L, function(col) length(unique(col)))
  if (any(n_distinct < 2L)) {
    bad <- colnames(x)[n_distinct < 2L]
    if (is.null(bad)) bad <- as.character(which(n_distinct < 2L))
    cli::cli_abort(
      c("Every variable must have at least two distinct values.",
        "x" = "{cli::qty(bad)}Constant variable{?s}: {.val {bad}}.",
        "i" = "{cli::qty(bad)}Remove {?it/them}; comparison data cannot reproduce a variable with no variance."),
      class = "efa_cd_constant_variable"
    )
  }

  m_possible <- .det_max_factors(k)

  # Comparison data needs at least one over-identified model (df > 0) to compare
  # against; with too few indicators no such model exists and the search range is
  # empty, so abort rather than silently returning zero factors.
  if (m_possible < 1) {
    cli::cli_abort(
      c("Comparison data cannot be run because no factor model with {k} indicator{?s} is over-identified.",
        "i" = "Provide more indicators."),
      class = "efa_cd_min_indicators"
    )
  }

  if (is.na(n_factors_max) || n_factors_max > m_possible) {

    if (!is.na(n_factors_max) && n_factors_max > m_possible) {
      cli::cli_warn(
        c("{.arg n_factors_max} was set to {n_factors_max}, but at most {m_possible} factor{?s} can be extracted.",
          "i" = "Setting {.arg n_factors_max} to {m_possible}."),
        class = "efa_cd_max_factors"
      )
    }

    n_factors_max <- m_possible

  }

  # Correlation matrix with the checks that the other criteria apply: a non-numeric
  # column or a singular matrix aborts with a classed error. x has no missing values at
  # this point (incomplete rows were removed above), so use = "everything" is exact.
  R <- .prepare_cor_input(
    x, use = "everything", cor_method = cor_method, N_policy = "none",
    non_numeric_hint = "Convert ordinal items to their numeric codes, e.g. with {.fn data.matrix}; comparison data use the observed values.")$R

  eigvals_real <- eigen(R, symmetric = TRUE, only.values = TRUE)$values

  # initialize objects for iterative procedures; untested factor counts stay NA
  RMSE_eigvals <- matrix(NA_real_, nrow = n_samples, ncol = n_factors_max)
  sig <- TRUE
  n_factors <- 1



  while (n_factors <= n_factors_max && isTRUE(sig)) {

    pop <- .simulate_cfm_empirical(R = R, x = x, n_factors = n_factors, N = n_pop,
                                   cor_method = cor_method, max_iter = max_iter)

    for (j in seq_len(n_samples)) {

      samp <- pop[sample.int(n_pop, size = n_cases, replace = TRUE),]
      R_samp <- stats::cor(samp, method = cor_method)
      eigvals_samp <- eigen(R_samp, symmetric = TRUE, only.values = TRUE)$values
      RMSE_eigvals[j,n_factors] <- sqrt(sum((eigvals_samp - eigvals_real) *
                                         (eigvals_samp - eigvals_real)) / k)
    }

    if (n_factors > 1) {

      sig <- (stats::wilcox.test(RMSE_eigvals[,n_factors],
                          RMSE_eigvals[,(n_factors - 1)], "less")$p.value < alpha)
    }
    if (isTRUE(sig)) {
      n_factors <- n_factors + 1
    }

  }

  n_factors <- n_factors - 1

  settings <- list(
    n_factors_max = n_factors_max,
    N_pop = n_pop,
    N_samples = n_samples,
    alpha = alpha,
    cor_method = cor_method,
    max_iter = max_iter
  )

  # The RMSE curve is plotted over every tested factor count, including the first
  # count whose lack of significant improvement stopped the search (one beyond the
  # retained number), so the flattening that drives the decision stays visible.
  # When the search instead ran to n_factors_max, all columns are populated.
  n_tested <- min(n_factors + 1, n_factors_max)

  # single record: the mean RMSE curve over candidate factor counts (the full
  # per-sample RMSE matrix is kept in rmse_eigenvalues)
  results <- list(list(
    name = "CD",
    label = "Suggested number of factors",
    n_factors = n_factors,
    plot_type = "eigen",
    x = seq_len(n_tested),
    y = colMeans(RMSE_eigvals)[seq_len(n_tested)],
    highlight = if (n_factors >= 1) n_factors else NULL,
    y_label = "RMSE eigenvalues",
    rmse_eigenvalues = RMSE_eigvals
  ))

  out <- .new_efa_retention(
    "CD",
    results = results,
    settings = settings
  )

  return(out)

}


# Ruscio-Kaczetow iterative rank matching: a comparison-data population of `N` cases with the
# empirical column marginals of `x` (each column resampled with replacement) and an
# `n_factors`-factor correlation structure that approximates `R`. Each trial generates
# common-factor scores from the principal-axis loadings of the intermediate correlation and
# assigns the sorted resamples to their ranks; the intermediate correlation moves by the residual
# of an improving trial, and the step is halved after a trial without improvement, until
# `max_trials` trials in a row fail. The scores are drawn once, so the iteration itself draws no
# random numbers.
# Ruscio, J., & Kaczetow, W. (2008). Simulating multivariate nonnormal data using an iterative
# algorithm. Multivariate Behavioral Research, 43(3), 355-381. doi: 10.1080/00273170802285693
.simulate_cfm_empirical <- function(R, x, n_factors, N, cor_method = "pearson",
                                    max_trials = 5, initial_multiplier = 1,
                                    max_iter = 100) {

  k <- ncol(x)
  dists <- vapply(seq_len(k), function(i) sort(sample(x[, i], size = N, replace = TRUE)),
                  numeric(N))
  # A category rare enough that N draws miss all but one value leaves a constant resample,
  # which has no correlation; the sorted columns make the check their two extremes.
  constant <- dists[1L, ] == dists[N, ]
  if (any(constant)) {
    bad <- as.character(which(constant))
    cli::cli_abort(
      c("The comparison-data population could not be generated from these data.",
        "x" = "{cli::qty(bad)}Resampling the marginals gave {?a constant column/constant columns} ({bad}).",
        "i" = "Increase {.arg n_pop} (currently {N}), or collapse response categories too rare to be drawn."),
      class = "efa_cd_degenerate_population", call = rlang::caller_env()
    )
  }

  shared_comp <- matrix(stats::rnorm(N * n_factors), nrow = N, ncol = n_factors)
  unique_comp <- matrix(stats::rnorm(N * k), nrow = N, ncol = k)

  # Factor scores for the intermediate correlation `Ri` (Heywood loadings clipped to +-1),
  # rank-matched to the sorted marginals.
  gen <- function(Ri) {
    L <- suppressWarnings(.paf_iter(rep(1, k), criterion = .001, R = Ri, n_fac = n_factors,
                                    abs_eig = TRUE, crit_type = 1, max_iter = max_iter)$L)
    L <- matrix(pmin(pmax(L, -1), 1), k, n_factors)
    if (L[1L, 1L] < 0) L <- -L
    z <- tcrossprod(shared_comp, L) +
      sweep(unique_comp, 2L, sqrt(pmax(1 - rowSums(L^2), 0)), "*")
    for (i in seq_len(k)) z[, i] <- dists[rank(z[, i], ties.method = "first"), i]
    z
  }

  best_RMSE <- 1
  R_inter <- R_best <- R
  res_best <- matrix(0, k, k)
  t_no_impr <- 0
  while (t_no_impr < max_trials) {
    R_res <- R - stats::cor(gen(R_inter), method = cor_method)
    RMSE <- sqrt(mean(R_res[lower.tri(R_res)]^2))
    if (RMSE < best_RMSE) {
      best_RMSE <- RMSE
      R_best <- R_inter
      res_best <- R_res
      R_inter <- R_inter + initial_multiplier * R_res
      t_no_impr <- 0
    } else {
      t_no_impr <- t_no_impr + 1
      R_inter <- R_best + initial_multiplier * .5^t_no_impr * res_best
    }
  }

  gen(R_best)
}
