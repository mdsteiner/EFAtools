#' Bartlett's test of sphericity
#'
#' This function tests whether a correlation matrix is significantly different
#' from an identity matrix (Bartlett, 1951). If the Bartlett's test is not
#' significant, the correlation matrix is not suitable for factor analysis
#' because the variables show too little covariance.
#'
#' @inheritParams efa_kmo
#' @param n_obs numeric. The number of observations. Give `n_obs` only if `x` is a
#' correlation matrix. For raw data with missing values and pairwise deletion (see `use`),
#' the number of rows is used. It is larger than the number of cases behind the
#' correlations, so the test can be significant too often. A warning gives the numbers.
#' @param ... Only for the former argument name `N`,
#'   which still works. Any other argument is an error.
#'
#' @details Bartlett (1951) proposed this statistic to determine a correlation
#' matrix' suitability for factor analysis. The statistic is approximately
#' chi square distributed with \eqn{df = \frac{p(p - 1)}{2}} and is given by
#'
#' \deqn{chi^2 = -log(det(R)) (N - 1 - (2 * p + 5)/6)}
#'
#' where \eqn{det(R)} is the determinant of the correlation matrix, \eqn{N} is
#' the sample size, and \eqn{p} is the number of variables.
#'
#' This test requires multivariate normality. If this condition is not met,
#' the Kaiser-Meyer-Olkin criterion ([efa_kmo()])
#' can still be used.
#'
#' With `cor_method = "poly"` or `"tetra"` and raw data, the test uses the Pearson correlations
#' of the data. The chi-square distribution is not valid for polychoric correlations, because
#' these vary more from sample to sample. In a simulation with 10 independent items and 200 or
#' 500 cases, the test of the polychoric correlations was significant in 21% (five symmetric
#' categories) to 100% (binary items) of the samples, but the test of the Pearson correlations
#' in 3 to 7%. The null hypothesis is the same: under the normal model behind the polychoric
#' correlations, variables with a correlation of zero are independent, so their Pearson
#' correlation is also zero. If `x` is a matrix of polychoric correlations, the function cannot
#' know this. Do not use the test for such a matrix.
#'
#' This function was heavily influenced by the [psych::cortest.bartlett()] function from the psych package.
#'
#' The `efa_bartlett` function can also be called together with the
#'  ([efa_kmo()]) function and with factor retention criteria
#'  in the [efa_retain()] function.
#'
#' @return A list containing
#' \item{chisq}{The chi square statistic, or `NA`, with a warning, if `n_obs` is too
#'   small for the Bartlett correction (i.e. \eqn{N - 1 - (2p + 5)/6 \le 0}).}
#' \item{p_value}{The p value of the chi square statistic, or `NA` when `chisq`
#'   is `NA`.}
#' \item{df}{The degrees of freedom for the chi square statistic.}
#' \item{settings}{A list of the settings used. `cor_method_used` is the correlation that the
#'   test used: `"pearson"` for polychoric and tetrachoric correlations, and `NA` if `x` is a
#'   correlation matrix.}
#'
#' @source Bartlett, M. S. (1951). The effect of standardization on a Chi-square
#' approximation in factor analysis. Biometrika, 38, 337-344.
#'
#' @family factor analysis suitability
#'
#' @seealso [efa_kmo()] for another measure to determine
#'  suitability for factor analysis.
#'
#'  [efa_retain()] as a wrapper function for this function,
#'  [efa_kmo()] and several factor retention criteria.
#'
#' @export
#'
#' @examples
#' # with raw data
#' efa_bartlett(DOSPERT_raw[, 1:12])
#'
#' # with a correlation matrix (give `n_obs`)
#' efa_bartlett(test_models$baseline$cormat, n_obs = 500)
#'
efa_bartlett <- function(x, n_obs = NA, use = c("pairwise.complete.obs", "all.obs",
                                            "complete.obs", "everything",
                                            "na.or.complete"),
                         cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                         ...){
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_bartlett")) return(.recall_renamed("efa_bartlett"))
  .reject_dots(...names(), ...length(), fn = "efa_bartlett")

  # Perform argument checks
  x <- .assert_cor_input(x)

  use <- .match_arg_ci(use)
  cor_method <- .match_arg_ci(cor_method)
  .assert_args(checkmate::assert_count(n_obs, na.ok = TRUE))

  # The chi-square is not valid for polychoric correlations, so raw data are tested with their
  # Pearson correlations. data.matrix() codes ordered factors by level, as .polychoric() does.
  poly <- .is_poly_cor(cor_method) && !.is_cormat(x)
  if (poly) {
    .assert_ordered_items(x)
    x <- data.matrix(x)
    if (cor_method == "tetra") {
      .assert_binary_items(apply(x, 2L, function(col) length(unique(col[!is.na(col)]))),
                           colnames(x) %||% paste0("V", seq_len(ncol(x))))
    }
  }
  cor_method_used <- if (poly) "pearson" else cor_method

  # Detect or compute the correlation matrix, check it, and smooth it if needed
  prep <- .prepare_cor_input(
    x, N = n_obs, use = use, cor_method = cor_method_used, N_policy = "required",
    singular_tail = "Bartlett's test cannot be executed",
    N_required_msg = c("The sample size is {.val NA}; Bartlett's test could not be executed.",
                       "i" = "Provide the sample size ({.arg n_obs}) or raw data."))
  R <- prep$R
  N <- prep$N
  .warn_pairwise_n(prep, if (cor_method != "kendall") {
    "With this sample size, Bartlett's test can be significant too often."
  })

  # Calculate test statistic. Bartlett's test of sphericity is the likelihood-ratio
  # test of the independence model, i.e. the null-model chi-square shared with the
  # CFI baseline in .gof().
  p <- nrow(R)
  statistic <- .null_chisq(R, N)
  df <- p * (p - 1)/2

  # An undefined statistic needs a reason at the point of use; the helper owns both the
  # condition and the wording, shared with efa_screen().
  if (is.na(statistic)) .warn_bartlett_n_too_small(N, p)

  pval <- stats::pchisq(statistic, df, lower.tail = FALSE)

  # prepare the output
  settings <- list(N = N,
                   use = use,
                   cor_method = cor_method,
                   cor_method_used = if (prep$is_cormat) NA_character_ else cor_method_used)

  output <- list(chisq = statistic,
                 p_value = pval,
                 df = df,
                 settings = settings)

  # the trailing legacy class is load-bearing: it keeps `inherits(x, "BARTLETT")`
  # working in code written against the superseded name. Do not drop it.
  class(output) <- c("efa_bartlett", "BARTLETT")

  return(output)

}

# Bartlett's test inside efa_screen() and efa_retain() for raw data and polychoric correlations.
# Its warnings are about the auxiliary Pearson matrix, or the caller's report gives them. The
# Pearson matrix can be singular when the analysed matrix is not (for example, with a duplicated
# item); then only this test has no result.
.bartlett_pearson <- function(x, use, cor_method) {
  tryCatch(
    suppressWarnings(
      efa_bartlett(x, use = use, cor_method = cor_method),
      classes = c("efa_cor_smoothed", "efa_pairwise_n", "efa_bartlett_n_too_small")),
    efa_cor_singular = function(e) {
      p <- ncol(x)
      structure(
        list(chisq = NA_real_, p_value = NA_real_, df = p * (p - 1) / 2,
             settings = list(N = e$N, use = use, cor_method = cor_method,
                             cor_method_used = "pearson"),
             singular = TRUE),
        class = c("efa_bartlett", "BARTLETT"))
    })
}
