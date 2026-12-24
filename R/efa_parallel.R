#' Parallel analysis
#'
#' Various methods for performing parallel analysis. This function uses
#' [future_lapply()][future.apply::future_lapply] for which a parallel processing plan can
#' be selected. To do so, register a plan with [future::plan()], for example
#'  `future::plan(future::multisession, workers = 2)`; see examples.
#'
#' @param x matrix or data.frame. The real data to compare the simulated eigenvalues
#'  against. Must not contain variables of classes other than numeric. Can be a
#'  correlation matrix or raw data.
#' @param n_obs numeric. The number of cases / observations to simulate. Only has to
#'  be specified if `x` is either a correlation matrix or `NULL`. If
#'  x contains raw data, `n_obs` is found from the dimensions of `x`. Must be larger
#'  than the number of variables. With missing values and pairwise deletion (see `use`),
#'  `n_obs` is larger than the number of cases behind the correlations, so the function can
#'  suggest too many factors. A warning gives the numbers.
#' @param n_vars numeric. The number of variables / indicators to simulate.
#' Only has to be specified if `x` is left as `NULL` as otherwise the
#' dimensions are taken from `x`.
#' @param n_datasets numeric. The number of reference correlation matrices to simulate.
#'  Must be at least 1. Default is 1000.
#' @param percent numeric. The percentile to take from the simulated eigenvalues.
#'  Default is 95.
#' @param eigen_type character. On what the eigenvalues should be found: "SMC",
#'  "PCA", or "EFA". If using "SMC", the diagonal of the correlation
#'  matrix is replaced by the squared multiple correlations (SMCs) of the
#'  indicators. If using "PCA", the diagonal values of the correlation matrices
#'  are left to be 1. If using "EFA", eigenvalues are found on the correlation
#'  matrices with the final communalities of an EFA solution as diagonal. One or more of
#'  them; default is `"PCA"`. `"EFA"` fits an EFA to every simulated correlation matrix.
#' @inheritParams efa_hull
#' @param cor_method character. One of `"pearson"`, `"spearman"`, or `"kendall"`,
#'   passed to [stats::cor()]. Default is `"pearson"`. `"poly"` and `"tetra"` are not
#'   supported because parallel analysis compares the data against simulated continuous
#'   reference data.
#' @param decision_rule character. Which rule to use to determine the number of
#'  factors to retain. Default is `"means"`, which will use the average
#'  simulated eigenvalues. `"percentile"`, uses the percentiles specified
#'  in percent. `"crawford"` uses the 95th percentile for the first factor
#'  and the mean afterwards (based on Crawford et al, 2010). All three rules retain
#'  the factors up to the first observed eigenvalue that fails to exceed its
#'  reference value; an eigenvalue further down the series that rises above its own
#'  reference again therefore adds no factor. Because the average simulated
#'  eigenvalue is a lower reference than the percentile, `"means"` tends to retain
#'  more factors than the more conservative `"percentile"` rule (Glorfeld, 1995).
#' @param n_factors numeric. Number of factors to extract if "EFA" is included in
#' `eigen_type`. Default is 1.
#' @param estimate_control an [estimate_control()] object with the estimation settings for the
#'  [efa_fit()] fits (of both the real and the simulated data) when `"EFA"` is included in
#'  `eigen_type`. `NULL` (default) uses the [efa_fit()] defaults. The fits are unrotated, so no
#'  rotation settings apply.
#' @param ... Additional arguments passed to [efa_fit()]. For example,
#' `estimator`, to change the estimator (default is "PAF"). PAF is more
#' robust, but it will take longer compared to the other estimators
#' available ("ML" and "ULS"). The estimation tuning knobs are not passed here; they live in
#' `estimate_control`, and the standard-error arguments (`se`, `b_boot`, `ci`, `seed`) are
#' not accepted because the fits are internal steps that keep only their eigenvalues.
#'   The former name `N` of `n_obs` still works.
#'
#' @details Parallel analysis (Horn, 1965) compares the eigenvalues obtained from
#' the sample
#'  correlation matrix against those of null model correlation matrices (i.e.,
#'  with uncorrelated variables) of the same sample size. This way, it accounts
#'  for the variation in eigenvalues introduced by sampling error and thus
#'  eliminates the main problem inherent in the Kaiser-Guttman criterion
#'  ([efa_kgc()]).
#'
#'  Parallel analysis is often argued to be one of the most accurate factor
#'  retention criteria. However, for highly correlated
#'  factor structures it has been shown to underestimate the correct number of
#'  factors. The reason for this is that a null model (uncorrelated variables)
#'  is used as reference. However, when factors are highly correlated, the first
#'  eigenvalue will be much larger compared to the following ones, as
#'  later eigenvalues are conditional on the earlier ones in the sequence and thus
#'  the shared variance is already accounted in the first eigenvalue (e.g.,
#'  Braeken & van Assen, 2017).
#'
#'  For Pearson correlations, each simulated correlation matrix comes directly from the
#'  exact sampling distribution of the correlation matrix of `n_obs` cases of uncorrelated
#'  normal variables. It is a Wishart matrix scaled to correlations (Anderson, 2003,
#'  Sec. 7.2).
#'  No raw data are simulated.
#'  Rank correlations (`"spearman"`, `"kendall"`) need raw data, so for them the data
#'  are simulated and then correlated. With `"kendall"` this is slow: 1000 datasets can take
#'  several minutes, and much longer with many cases or variables. A smaller `n_datasets`
#'  helps.
#'
#'  The reference eigenvalues are obtained by simulation, so the suggested number
#'  of factors varies slightly from run to run. Call [base::set.seed()] beforehand to make a
#'  run reproducible; the result is then also independent of the parallel plan set via
#'  [future::plan()], so it can be reproduced on a machine with a different number of
#'  cores. For `"PCA"` and `"SMC"` the simulation is drawn in independently seeded blocks;
#'  a block that fails -- which happens when a simulated correlation matrix is singular, so
#'  that no eigenvalues can be taken from it -- is redrawn on its own, leaving the blocks
#'  that succeeded with the draws they already made. The `"EFA"` series instead redraws the
#'  single dataset that could not be fitted; if that dataset still cannot be fitted, the
#'  call stops with an error.
#'
#'  When both `"PCA"` and `"SMC"` are requested, the two are read off the *same* simulated
#'  datasets rather than from two independent simulations: they differ only in the diagonal
#'  substituted into the simulated correlation matrix, so one set of draws serves both and
#'  the two reference series are paired dataset by dataset. A draw that cannot be used for
#'  the SMC series -- a simulated matrix with no inverse, and hence no squared multiple
#'  correlations -- is discarded for the `"PCA"` series as well, so that the pairing stays
#'  exact. `"EFA"` fits a model to each simulated dataset and draws its own.
#'
#'  The `efa_parallel` function can also be called together with other factor
#'  retention criteria in the [efa_retain()] function.
#'
#' @returns An object of class `efa_retention` (see [print.efa_retention()] and
#'   [plot.efa_retention()] for the print and plot methods). Its main fields are:
#' \item{n_factors}{A named numeric vector with the suggested number of factors for
#'   each requested eigenvalue type (`"PCA"`, `"SMC"`, and/or `"EFA"`). These are
#'   `NA` when no real data are supplied (i.e. only `n_obs` and `n_vars` are given). When
#'   every observed eigenvalue exceeds its reference value (no crossing is found), all
#'   `n_vars` components are retained and a warning is issued.}
#' \item{results}{A list with one record per eigenvalue type, each holding the
#'   observed eigenvalues (when real data were supplied) and the simulated reference
#'   values (means and percentiles) used for printing and plotting.}
#' \item{settings}{A list of the settings used.}
#'
#' @source Anderson, T. W. (2003). An introduction to multivariate statistical analysis
#' (3rd ed.). Wiley.
#'
#' @source Braeken, J., & van Assen, M. A. (2017). An empirical Kaiser criterion.
#' Psychological Methods, 22, 450--466. https://doi.org/10.1037/met0000074
#'
#' @source Crawford, A. V., Green, S. B., Levy, R., Lo, W. J., Scott, L.,
#' Svetina, D., & Thompson, M. S. (2010). Evaluation of parallel analysis methods
#' for determining the number of factors. Educational and Psychological
#' Measurement, 70(6), 885-901.
#'
#' @source Glorfeld, L. W. (1995). An improvement on Horn's parallel analysis
#' methodology for selecting the correct number of factors to retain. Educational
#' and Psychological Measurement, 55(3), 377-393.
#'
#' @source Horn, J. L. (1965). A rationale and test for the number of factors in
#' factor analysis. Psychometrika, 30(2), 179--185. https://doi.org/10.1007/BF02289447
#'
#' @family factor retention criteria
#'
#' @seealso [efa_retain()] as a wrapper function for this and the other factor
#'   retention criteria.
#'
#' @export
#'
#' @examples
#' \donttest{
#' # example with raw data with all eigen_types and PAF estimation
#' pa_paf <- efa_parallel(DOSPERT_raw[, 1:12], n_datasets = 100,
#'                        eigen_type = c("PCA", "SMC", "EFA"))
#'
#' # example with correlation matrix with all eigen_types and ML estimation
#' pa_ml <- efa_parallel(test_models$case_11b$cormat, n_obs = 500, estimator = "ML",
#'                       n_datasets = 100, eigen_type = c("PCA", "SMC", "EFA"))
#'
#' # example without real data
#' pa_unreal <- efa_parallel(n_obs = 500, n_vars = 10, n_datasets = 100)
#'}
#'
#' \donttest{
#' # for parallel computation. future::plan() returns the plan it replaces, so
#' # on.exit() puts the session back as it was -- also if the call fails.
#' pa_faster <- local({
#'   old_plan <- future::plan(future::multisession, workers = 2)
#'   on.exit(future::plan(old_plan), add = TRUE)
#'   efa_parallel(test_models$case_11b$cormat, n_obs = 500, n_datasets = 100)
#' })
#' }

efa_parallel <- function(x = NULL,
                     n_obs = NA,
                     n_vars = NA,
                     n_datasets = 1000,
                     percent = 95,
                     eigen_type = "PCA",
                     use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                             "everything", "na.or.complete"),
                     cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                     decision_rule = c("means", "percentile", "crawford"),
                     n_factors = 1,
                     estimate_control = NULL,
                     ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_parallel")) return(.recall_renamed("efa_parallel"))

  .reject_flat_knobs(...names(), fn = "efa_parallel")
  .reject_unknown_fit_dots(...names(), fn = "efa_parallel", unrotated = TRUE)
  .reject_rotation_dots(list(...), fn = "efa_parallel")

  if(!is.null(x) && !inherits(x, c("matrix", "data.frame"))){

    cli::cli_abort(
      c("{.arg x} must be {.code NULL}, a correlation matrix, or a data frame/matrix of raw data.",
        "x" = "You supplied {.obj_type_friendly {x}}.", .simulated_hint(x)),
      class = "efa_input_not_matrix"
    )

  }
  eigen_type <- .match_arg_ci(eigen_type, several.ok = TRUE,
                              choices = c("PCA", "SMC", "EFA"))
  use <- .match_arg_ci(use)
  cor_method <- .match_arg_ci(cor_method)
  .reject_poly_reference(cor_method, "efa_parallel")
  decision_rule <- .match_arg_ci(decision_rule)
  .assert_estimate_control(estimate_control)
  .assert_args({
    checkmate::assert_count(n_factors, positive = TRUE)
    checkmate::assert_count(n_obs, na.ok = TRUE, positive = TRUE)
    checkmate::assert_count(n_vars, na.ok = TRUE, positive = TRUE)
    checkmate::assert_count(n_datasets, positive = TRUE)
    checkmate::assert_number(percent, lower = 0, upper = 100)
  })

  # The simulated datasets are drawn in chunks, one future per chunk, under
  # future.seed = TRUE -- which assigns one L'Ecuyer stream per element of the chunk
  # vector. The number of chunks therefore has to be independent of the number of
  # workers: deriving it from nbrOfWorkers() would make the per-chunk streams, and hence
  # the reference eigenvalues, differ between a sequential and a multisession plan for the
  # same set.seed(). A fixed count of 20 chunks keeps a seeded run reproducible on any plan;
  # workers beyond 20 stay idle. The chunk count never exceeds n_datasets, so no chunk is
  # empty.
  size_vec <- .parallel_chunks(n_datasets, max(1L, min(n_datasets, 20L)))

  # Prepare objects
  N <- n_obs
  results_PCA <- NA
  results_SMC <- NA
  results_EFA <- NA
  eigvals_real_PCA <- NA
  eigvals_real_SMC <- NA
  eigvals_real_EFA <- NA
  n_fac_PCA <- NA
  n_fac_SMC <- NA
  n_fac_EFA <- NA
  x_dat <- FALSE

  if (!is.null(x)){

      x <- .assert_cor_input(x)

      if (!is.na(n_vars)) {
        cli::cli_warn(
          c("Both {.arg n_vars} and {.arg x} were supplied.",
            "i" = "Taking {.arg n_vars} from {.arg x}."),
          class = "efa_nvars_from_data"
        )
      }
      n_vars <- ncol(x)
      x_dat <- TRUE

      # Detect or compute the correlation matrix, check it, and smooth it if needed
      prep <- .prepare_cor_input(x, N = n_obs, use = use, cor_method = cor_method,
                                 N_policy = "optional",
                                 singular_tail = "parallel analysis is not possible")
      R <- prep$R
      N <- prep$N
      .warn_pairwise_n(prep, "With this sample size, parallel analysis can suggest too many factors.")
      eigvals_R <- eigen(R, symmetric = TRUE, only.values = TRUE)$values

      if ("PCA" %in% eigen_type) {
        eigvals_real_PCA <- matrix(eigvals_R, ncol = 1)
        colnames(eigvals_real_PCA) <- "Real Eigenvalues"
      }

      if ("SMC" %in% eigen_type) {
        # compute smcs
        R_SMC <- R
        diag(R_SMC) <- .smc_start(R)
        eigvals_real_SMC <- matrix(eigen(R_SMC, symmetric = TRUE,
                                     only.values = TRUE)$values, ncol = 1)
        colnames(eigvals_real_SMC) <- "Real Eigenvalues"
      }

      if ("EFA" %in% eigen_type) {
        # Internal fit used only for its eigenvalues; suppress its warnings so a
        # forwarded estimator that does not converge does not raise a warning from
        # inside efa_parallel().
        eigvals_real_EFA <- matrix(suppressWarnings(
          efa_fit(R, n_factors = n_factors, n_obs = N, rotation = "none",
                  estimate_control = estimate_control, ...)$final_eigen),  ncol = 1)
        colnames(eigvals_real_EFA) <- "Real Eigenvalues"
      }

  }

  if (is.na(n_vars)) {
    cli::cli_abort(
      c("{.arg n_vars} was not set and could not be taken from the data.",
        "i" = "Specify {.arg n_vars} and try again."),
      class = "efa_nvars_required"
    )
  }

  if (is.na(N)) {

    cli::cli_abort(
      c("The sample size was not set and could not be taken from the data.",
        "i" = "Specify it in {.arg n_obs} and try again."),
      class = "efa_n_required"
    )

  }

  .assert_n_gt_vars(N, n_vars)

    # PCA and SMC differ only in the diagonal substituted into the same simulated
    # correlation matrix, so when both are requested they are read off one set of
    # simulated datasets instead of two independent ones -- which halves the simulation
    # and pairs the two reference series dataset by dataset.
    if (all(c("PCA", "SMC") %in% eigen_type)) {

      eigvals_both <- .parallel_sim_chunks(size_vec, label = "PCA and SMCs", N = N,
                                           n_vars = n_vars, eigen_type = 3,
                                           cor_method = cor_method,
                                           maxit = n_datasets * 10)
      eigvals_PCA <- eigvals_both[, seq_len(n_vars), drop = FALSE]
      eigvals_SMC <- eigvals_both[, n_vars + seq_len(n_vars), drop = FALSE]

    } else if ("PCA" %in% eigen_type) {

      eigvals_PCA <- .parallel_sim_chunks(size_vec, label = "PCA", N = N,
                                          n_vars = n_vars, eigen_type = 1,
                                          cor_method = cor_method)

    } else if ("SMC" %in% eigen_type) {

      eigvals_SMC <- .parallel_sim_chunks(size_vec, label = "SMCs", N = N,
                                          n_vars = n_vars, eigen_type = 2,
                                          cor_method = cor_method,
                                          maxit = n_datasets * 10)

    }

    if ("PCA" %in% eigen_type) {

      results_PCA <- .parallel_summarise(eigvals_PCA, percent = percent,
                                        n_vars = n_vars)

      colnames(results_PCA) <- c("Means", paste(percent, "Percentile"))

      if (isTRUE(x_dat)) {
        n_fac_PCA <- .determine_factors(decision_rule = decision_rule,
                                        eigvals_real = eigvals_real_PCA,
                                        results = results_PCA,
                                        percent = percent)
      }

    }

    if ("SMC" %in% eigen_type) {

      results_SMC <- .parallel_summarise(eigvals_SMC, percent = percent,
                                        n_vars = n_vars)

      colnames(results_SMC) <- c("Means", paste(percent, "Percentile"))

      if (isTRUE(x_dat)) {
      n_fac_SMC <- .determine_factors(decision_rule = decision_rule,
                                      eigvals_real = eigvals_real_SMC,
                                      results = results_SMC,
                                      percent = percent)
      }

    }

    if ("EFA" %in% eigen_type) {

      eigvals_EFA <- future.apply::future_lapply(size_vec, .parallel_EFA_sim,
                                             n_vars = n_vars, N = N,
                                             n_factors = n_factors,
                                             cor_method = cor_method,
                                             estimate_control = estimate_control, ...,
                                             future.seed = TRUE)
      eigvals_EFA <- do.call(rbind, eigvals_EFA)

      results_EFA <- .parallel_summarise(eigvals_EFA, percent = percent,
                                        n_vars = n_vars)

      colnames(results_EFA) <- c("Means", paste(percent, "Percentile"))

      if (isTRUE(x_dat)) {
      n_fac_EFA <- .determine_factors(decision_rule = decision_rule,
                                      eigvals_real = eigvals_real_EFA,
                                      results = results_EFA,
                                      percent = percent)
      }

    }

  settings <- list(
    x_dat = x_dat,
    N = N,
    n_vars = n_vars,
    n_datasets = n_datasets,
    percent = percent,
    eigen_type = eigen_type,
    use = use,
    cor_method = cor_method,
    decision_rule = decision_rule,
    n_factors = n_factors
  )

  # one record per requested eigenvalue type: the real eigenvalues (the solid
  # line, absent when no real data are given) plus the simulated reference series
  # (means and percentile) drawn as dashed lines
  sim_list <- list(PCA = results_PCA, SMC = results_SMC, EFA = results_EFA)
  real_list <- list(PCA = eigvals_real_PCA, SMC = eigvals_real_SMC,
                    EFA = eigvals_real_EFA)
  nfac_list <- list(PCA = n_fac_PCA, SMC = n_fac_SMC, EFA = n_fac_EFA)

  results <- list()
  for (et in c("PCA", "SMC", "EFA")) {
    if (!(et %in% eigen_type)) next
    sim <- sim_list[[et]]
    refs <- stats::setNames(lapply(seq_len(ncol(sim)), function(j) sim[, j]),
                            colnames(sim))
    if (isTRUE(x_dat)) {
      n_fac <- nfac_list[[et]]
      y <- as.numeric(real_list[[et]])
      highlight <- if (!is.na(n_fac) && n_fac >= 1) n_fac else NULL
    } else {
      # no real data: no real-eigenvalue series and no suggestion
      n_fac <- NA_real_
      y <- NULL
      highlight <- NULL
    }
    results[[et]] <- list(
      name = et,
      label = et,
      n_factors = n_fac,
      plot_type = "eigen",
      x = seq_len(n_vars),
      y = y,
      references = refs,
      highlight = highlight
    )
  }

  out <- .new_efa_retention(
    "PARALLEL",
    results = unname(results),
    settings = settings,
    subtitle = .eigen_subtitle(
      eigen_type,
      paste0(.retention_count(n_datasets), " simulated datasets")),
    note = if (isTRUE(x_dat)) {
      paste0("Number of factors retained using the \"", decision_rule,
             "\" decision rule.")
    } else {
      "No data were entered; showing the simulated eigenvalues only. No number of factors is suggested."
    }
  )

  return(out)

}


# Reference eigenvalues for one "EFA" simulation chunk: the final eigenvalues of an EFA fit
# to each simulated null-model correlation matrix.
.parallel_EFA_sim <- function(n_datasets, n_vars, N, n_factors, cor_method,
                              estimate_control = NULL, ...){

  eigvals <- matrix(nrow = n_datasets, ncol = n_vars)

  # The null model has uncorrelated variables (identity correlation). A Pearson
  # reference matrix is drawn directly from its exact sampling distribution, the
  # Wishart distribution rescaled to correlations, as .parallel_sim() does. Rank
  # correlations need data, so for them the data are drawn with the shared
  # multivariate-normal kernel and then correlated.
  R_null <- diag(n_vars)
  draw_R <- if (cor_method == "pearson") {
    function() stats::cov2cor(stats::rWishart(1L, N - 1, R_null)[, , 1])
  } else {
    function() stats::cor(.simulate_cfm_mvn(R_null, N), method = cor_method)
  }

  for(i in seq_len(n_datasets)){

    R <- draw_R()
    eigvals_i <- try(suppressWarnings(suppressMessages(
      efa_fit(R, n_factors = n_factors, n_obs = N, rotation = "none",
              estimate_control = estimate_control, ...)$final_eigen)), silent = TRUE)
    it_i <- 1
    while (inherits(eigvals_i, "try-error") && it_i < 25) {
      R <- draw_R()
      eigvals_i <- try(suppressWarnings(suppressMessages(
        efa_fit(R, n_factors = n_factors, n_obs = N, rotation = "none",
                estimate_control = estimate_control, ...)$final_eigen)), silent = TRUE)
      it_i <- it_i + 1
    }

    if (inherits(eigvals_i, "try-error")) {
      cli::cli_abort(
        c("Eigenvalues from simulated data via {.val EFA} could not be found in 25 tries.",
          "i" = "This is likely due to singular matrices."),
        class = "efa_parallel_sim_failed"
      )
    }

    eigvals[i,] <- eigvals_i

  }

  return(eigvals)
}

# One simulation chunk, reporting a failure instead of raising it, so that one bad draw
# costs its own chunk rather than the whole batch (see .parallel_sim_chunks()).
.parallel_sim_eig_try <- function(n_datasets, ...) {
  try(.parallel_sim_eig(n_datasets, ...), silent = TRUE)
}

# Reference eigenvalues for the whole simulation, one future per chunk of `size_vec`, the
# chunks stacked into one matrix of n_datasets rows.
#
# A chunk can fail: the simulation refuses a draw whose correlation matrix is singular and
# gives up once it has exhausted its own per-draw budget. Such a chunk is redrawn on its own,
# up to `max_tries` times, while the chunks that already succeeded keep the draws they made.
# Repeating the whole batch instead would discard every chunk that had nothing wrong with it
# for one bad draw and -- because future.seed = TRUE spawns fresh random-number streams for
# every call -- would replace their draws as well.
#
# The try() around the batch covers the parallel backend rather than the simulation: a chunk
# reports its own failure through .parallel_sim_eig_try(), so what is caught here is a failure
# of future.apply itself (a lost worker, say), which is retried the same way.
#
# `label` names the eigenvalue type in the abort, which carries the failure that defeated the
# last attempt as its parent, so the reason a chunk kept failing is not lost.
.parallel_sim_chunks <- function(size_vec, label, ..., max_tries = 25L) {

  out <- vector("list", length(size_vec))
  todo <- seq_along(size_vec)
  cause <- NULL

  for (i in seq_len(max_tries)) {

    res <- try(future.apply::future_lapply(size_vec[todo], .parallel_sim_eig_try, ...,
                                           future.seed = TRUE),
               silent = TRUE)

    if (inherits(res, "try-error")) {
      cause <- attr(res, "condition")
      next
    }

    out[todo] <- res
    failed <- vapply(res, inherits, logical(1L), what = "try-error")
    if (!any(failed)) return(do.call(rbind, out))

    todo <- todo[failed]
    cause <- attr(out[[todo[1L]]], "condition")
  }

  cli::cli_abort(
    c("Eigenvalues from simulated data via {.val {label}} could not be found in
       {max_tries} tries.",
      "i" = "This is likely due to singular matrices."),
    class = "efa_parallel_sim_failed",
    parent = cause
  )
}

# Reference eigenvalues for one simulation chunk. Horn's (1965) parallel analysis
# requires the reference matrices to be built with the same correlation estimator
# as the observed data. The default Pearson case uses the compiled .parallel_sim(),
# which draws each reference correlation matrix directly from its exact sampling
# distribution (no data are simulated, so the cost does not grow with N). Rank-based
# estimators ("spearman", "kendall") need data: they draw the null-model data with the
# shared multivariate-normal kernel (.simulate_cfm_mvn on the identity correlation --
# uncorrelated variables) and then correlate them with stats::cor(), so the reference
# matches the observed correlation estimator rather than always being Pearson.
.parallel_sim_eig <- function(n_datasets, n_vars, N, eigen_type, cor_method,
                              maxit = 10000) {

  if (cor_method == "pearson") {
    return(.parallel_sim(n_datasets, n_vars, N, eigen_type, maxit))
  }

  want_pca <- eigen_type %in% c(1, 3)
  want_smc <- eigen_type %in% c(2, 3)

  eig_vals <- matrix(NA_real_, nrow = n_datasets,
                     ncol = (want_pca + want_smc) * n_vars)
  smc_col <- if (want_pca) n_vars else 0L
  success <- 0L
  iter <- 0L

  # The null-model reference data are uncorrelated variables, drawn with the shared
  # kernel from the identity correlation (the no-factor case).
  R_null <- diag(n_vars)

  # One loop over the draws for both series, matching the compiled .parallel_sim(): PCA
  # and SMC differ only in the diagonal substituted into the same simulated correlation
  # matrix, so one draw serves both and a draw the SMC series cannot use is discarded
  # for the PCA series too. Only the SMC series can reject a draw and so needs the maxit
  # retry bound; the PCA series runs all n_datasets draws regardless of maxit.
  while (success < n_datasets && (!want_smc || iter < maxit)) {
    iter <- iter + 1L
    x <- .simulate_cfm_mvn(R_null, N)
    R <- stats::cor(x, method = cor_method)

    if (want_smc) { # SMC: replace the diagonal with squared multiple correlations;
      # skip the draw if the simulated matrix is singular.
      smc <- try(.smc_start(R), silent = TRUE)
      if (inherits(smc, "try-error")) next
    }

    success <- success + 1L

    if (want_pca) {
      eig_vals[success, seq_len(n_vars)] <-
        eigen(R, symmetric = TRUE, only.values = TRUE)$values
    }

    if (want_smc) {
      diag(R) <- smc
      eig_vals[success, smc_col + seq_len(n_vars)] <-
        eigen(R, symmetric = TRUE, only.values = TRUE)$values
    }
  }

  if (success < n_datasets) {
    cli::cli_abort("Could not generate enough non-singular matrices.",
                   class = "efa_parallel_sim_failed")
  }

  eig_vals
}

.determine_factors <- function(decision_rule, eigvals_real, results, percent){

# determine the number of factors to retain
if (decision_rule == "crawford") {
  # n factors from resampling
  if ("95 Percentile" %in% colnames(results)) {
    crawford <- c(results[1, "95 Percentile"],
                  results[-1, "Means"])
    n_fac <- which(!(eigvals_real > crawford))[1] - 1
  } else {
    cli::cli_warn(
      c("{.code decision_rule = \"crawford\"} was specified, but the 95th percentile was not used; using means instead.",
        "i" = "To use {.val crawford}, set {.code percent = 95}."),
      class = "efa_parallel_crawford"
    )
    n_fac <- which(!(eigvals_real > results[, "Means"]))[1] - 1
  }

} else if (decision_rule == "means") {
  n_fac <- which(!(eigvals_real > results[, "Means"]))[1] - 1

} else if (decision_rule == "percentile") {

  pp <- paste(percent, "Percentile")
  n_fac <- which(!(eigvals_real > results[, pp]))[1] - 1

}

  # When every observed eigenvalue exceeds its reference the rule finds no crossing
  # (`which()` is empty, so the index is NA). Every dimension then sits above the
  # noise reference, so retain all tested components (the same "all-exceed"
  # convention as the empirical Kaiser criterion in [efa_ekc()]) and flag the boundary
  # with a classed warning rather than returning a silent NA.
  if (is.na(n_fac)) {
    n_fac <- length(eigvals_real)
    cli::cli_warn(
      c("All observed eigenvalues exceeded their parallel analysis reference value; no crossing was found.",
        "i" = "Retaining all {n_fac} component{?s}. This often indicates a near-singular or highly collinear correlation matrix; interpret the suggestion with caution."),
      class = "efa_parallel_no_crossing"
    )
  }

  return(n_fac)

}

.parallel_summarise <- function(eig_vals, percent, n_vars) {

  results <- matrix(NA, nrow = n_vars, ncol = length(percent) + 1)
  results[, 1] <- colMeans(eig_vals)

  # percentile reference series via stats::quantile (type 7, matching
  # psych::fa.parallel) rather than a manual order statistic
  for (root in seq_len(n_vars)) {
    results[root, -1] <- stats::quantile(eig_vals[, root], probs = percent / 100,
                                         names = FALSE, na.rm = TRUE)
  }

  return(results)
}

# Split n_datasets into n_chunks non-negative integer chunks that sum to n_datasets,
# distributing the remainder one per chunk. Avoids a negative final chunk when
# n_datasets is not much larger than the number of chunks.
.parallel_chunks <- function(n_datasets, n_chunks) {
  size_vec <- rep(n_datasets %/% n_chunks, n_chunks)
  rem <- n_datasets %% n_chunks
  if (rem > 0) size_vec[seq_len(rem)] <- size_vec[seq_len(rem)] + 1
  size_vec
}
