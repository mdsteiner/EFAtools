#' Extract a list object by its name
#'
#' Consider a list of named sub-lists. This function extracts, for each sub-list,
#' the sub-list element that is specified by the user. This function is useful
#' for extracting results from [efa_fit()] for each imputation in
#' [efa_mi()].
#'
#' @param alist A list of sub-lists, typically a list of \eqn{m} objects of class
#' `"efa"`, where \eqn{m} is the number of imputations passed to
#' [efa_mi()].
#' @param object String of length 1. The name of the object to extract e.g.
#' `"h2"` or `"vars_accounted"`.
#'
#' @return A list of length \eqn{m}, with each element containing the extracted
#' `object` for the \eqn{k}th element (\eqn{k = 1,..., m}).
#'
#' @author Andreas Soteriades
#'
#' @keywords internal
.extract_list_object <- function(alist, object) {
  lapply(
    alist,
    function(x) {
      x[[object]]
    }
  )
}

# Set `seed` for the duration of the *calling* function and restore the caller's
# global RNG state when that function returns, so `.Random.seed` carries no lasting
# side effect: the caller's stream is saved and reinstated on exit or -- if none
# existed yet -- the state set.seed() creates is removed again. The restoring
# on.exit() is registered in the caller's frame (`envir`, via do.call) so it fires
# when the public function returns, not when this helper does; the saved state is
# inlined into the handler with bquote() so it resolves in that frame. `add = TRUE`
# composes with any other on.exit() handlers the caller has registered. A NULL
# `seed` is a no-op. Used to make seeded, worker-count-independent bootstraps and
# simulations reproducible without disturbing the caller's RNG stream.
.set_local_seed <- function(seed, envir = parent.frame()) {
  if (is.null(seed)) {
    return(invisible(NULL))
  }
  seed_existed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  saved_seed <- if (seed_existed) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  do.call(
    on.exit,
    list(
      bquote({
        if (.(seed_existed)) {
          assign(".Random.seed", .(saved_seed), envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
          rm(".Random.seed", envir = globalenv())
        }
      }),
      add = TRUE
    ),
    envir = envir
  )
  set.seed(seed)
  invisible(NULL)
}

# Abort (classed) when the suggested lavaan package is unavailable; guards the lavaan
# input paths of efa_reliability(), its lavaan adapter .rel_adapt_lavaan() (which OMEGA()
# also uses), efa_schmid_leiman(), and OMEGA(). `call` is forwarded so the error points at the caller.
.require_lavaan <- function(call = rlang::caller_env()) {
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    cli::cli_abort(
      c("The {.pkg lavaan} package must be installed to use a {.cls lavaan} object as input.",
        "i" = 'Install it with {.code install.packages("lavaan")}.'),
      class = "efa_lavaan_not_installed",
      call = call
    )
  }
}

# The loadings of a fitted efa object as a plain matrix (rotated, else unrotated), with its
# factor intercorrelations (NULL for an orthogonal or unrotated solution).
.efa_loadings_of <- function(x) {
  L <- if (is.null(x$rot_loadings)) x$unrot_loadings else x$rot_loadings
  list(Lambda = unclass(L), Phi = x$Phi)
}

# One deprecation warning for the retired option of the empirical Kaiser criterion reference
# values. The two arguments that selected it (`efa_ekc(type)` and `efa_retain(ekc_type)`) share
# it, so their wording cannot drift apart.
#
# `always = TRUE`: the fallback changes the number of factors the criterion suggests. A warning
# that goes quiet after the first call of a session is too easy to miss.
#
# `user_env = globalenv()` tells lifecycle that the caller is a user, and it is load-bearing for
# EVERY call, not only the ones that arrive through EKC() or N_FACTORS(). lifecycle reads
# `user_env` to find out whether a user named the deprecated argument, or whether a package named
# it in its own internals; only the second case is rate limited, and it also adds a footer that
# tells the reader to report a bug against the package. The default resolves two frames out from
# lifecycle's own, which is this helper's caller -- so it is efa_ekc() or efa_retain(), this
# package, whichever route the call took. Without the override lifecycle would therefore ignore
# `always` and misattribute the warning to EFAtools even for a direct call.
#
# The assertion is safe because nothing in the package passes either argument on, and the
# superseded wrappers forward the lifecycle sentinel unless the caller named the argument. A call
# that gets here is therefore always a user's.
.deprecate_ekc_type <- function(what) {
  lifecycle::deprecate_warn(
    when = "1.1.0",
    what = what,
    always = TRUE,
    details = c(
      "i" = paste("The reference values of \"AM2019\" do not depend on the observed",
                  "eigenvalues, so they do not apply the empirical correction that",
                  "defines the criterion."),
      "i" = paste("The criterion is now always computed as in Braeken and van Assen",
                  "(2017), so the number of factors can differ from earlier results.")
    ),
    user_env = globalenv()
  )
}

# Evaluate a block of argument checks and re-raise checkmate's assertion failures under
# `efa_invalid_argument`. checkmate's assert_*() functions signal a plain `simpleError`,
# which leaves an invalid argument as the one condition in the package that cannot be
# caught or tested by class; this keeps checkmate's wording but gives it the class the
# rest of the package guarantees. cli_abort() raises an rlang condition rather than a
# `simpleError`, so classed checks inside the block pass through untouched. Only messages
# carrying checkmate's `mstop()` prefix are relabelled: an "object not found" or any other
# unclassed error from the block is an internal fault, not a user input problem, and is
# rethrown unchanged rather than disguised as one. `call` is forwarded so the error points
# at the user's call, not at this helper.
.assert_args <- function(expr, call = rlang::caller_env()) {
  tryCatch(
    expr,
    simpleError = function(e) {
      if (!startsWith(conditionMessage(e), "Assertion on ")) stop(e)
      cli::cli_abort("{conditionMessage(e)}", class = "efa_invalid_argument", call = call)
    }
  )
}

# Set the number display until the caller returns, so that cli, paste0(), format() and print()
# give the same text for all users: scipen at least 5 (counts up to 1e9 in fixed notation, "3",
# not "3e+00"), OutDec "." (the fixed text also uses ".", e.g. "p < .001"), and digits 7 (print()
# of a rounded table shows fewer decimals below 7 and binary noise such as 0.90000000000000002
# from 16). Text that an export builds and keeps in its result also follows these options.
# Options that are already correct stay as they are. Called first in every export and S3
# method, except print methods and one-call forwarders.
.local_fixed_notation <- function(frame = parent.frame()) {
  opts <- list()
  if (getOption("scipen", 0L) < 5L) opts$scipen <- 5L
  if (!identical(getOption("OutDec"), ".")) opts$OutDec <- "."
  if (!identical(getOption("digits"), 7L)) opts$digits <- 7L
  if (length(opts)) rlang::local_options(!!!opts, .frame = frame)
}

# Second-order Schmid-Leiman group-factor loadings: scale the first-order factor
# loadings by the residual standard deviations of the first-order factors. Only
# the psi diagonal is used (off-diagonal first-order disturbance covariances are
# not residual standard deviations); `nrow` keeps diag() a matrix when there is a
# single first-order factor. Shared by efa_schmid_leiman() and the lavaan adapter
# .rel_adapt_lavaan() (used by efa_reliability() and OMEGA()) for lavaan second-order
# input. Schmid & Leiman (1957, Psychometrika).
.sl_group_loadings <- function(loadings, psi, col_names) {
  loadings %*% diag(sqrt(diag(psi)[col_names]), nrow = length(col_names))
}

# The parts of the standardized solution `std` of one group of the lavaan fit `fit`. lavaan
# shows an observed variable that is linked to a latent variable (a covariate or an outcome) as
# a latent variable with a residual variance of 0, so the regular latent variables `lv` come
# from lavNames(). The items are the indicators that lavaan does not show as latent variables.
# `linked` names the latent variables with a path from such an observed variable or a
# covariance with it (in `gamma` with `conditional.x = TRUE`). `item_paths` names the items
# that lavaan shows as latent variables too: items with a regression path, or with a
# covariance with such an observed variable. Shared by efa_schmid_leiman() and
# .rel_adapt_lavaan().
.lavaan_parts <- function(fit, std) {
  lv <- lavaan::lavNames(fit, "lv.regular")
  covs <- setdiff(colnames(std$lambda), lv)
  tol <- .Machine$double.eps * 100
  hit <- function(m) if (!is.null(m)) rownames(m)[rowSums(abs(m) > tol, na.rm = TRUE) > 0]
  linked <- unique(c(hit(std$beta[lv, covs, drop = FALSE]), hit(std$psi[lv, covs, drop = FALSE]),
                     hit(std$gamma[lv, , drop = FALSE])))
  ind <- lavaan::lavNames(fit, "ov.ind")
  list(lv = lv, items = setdiff(intersect(rownames(std$lambda), ind), covs), linked = linked,
       item_paths = intersect(covs, ind))
}

# The names of the improper (Heywood) variances in the named vector `v` of (residual) variances
# of a lavaan fit: a negative variance, or a free variance estimated at 0. `free` holds the
# matching entries of lavInspect(fit, "free"), 0 for a fixed parameter. A variance that the model
# fixes at 0 is not an estimate, so it is not improper. Shared by efa_schmid_leiman() and
# .rel_adapt_lavaan().
.lavaan_improper <- function(v, free) names(v)[v < 0 | (free != 0 & v == 0)]

#' Convert an `"efa_loadings"` table to matrix or a matrix to `"efa_loadings"`
#'
#' The loadings tables returned by [efa_fit()] are of class
#' `c("efa_loadings", "LOADINGS")`, which prevents applying functions on them.
#' This function changes their class to `"matrix"`, and changes it back to
#' `"efa_loadings"` when done.
#'
#' @param x A table of class `"matrix"` or `"efa_loadings"`.
#' @param cl A character vector with the class to change the table to. Should be
#' `c("efa_loadings", "LOADINGS")` or `"matrix"`.
#'
#' @return A table with the loadings, of class either `"efa_loadings"` or
#' `"matrix"`.
#'
#' @author Andreas Soteriades
#'
#' @keywords internal
.change_class <- function(x, cl = 'matrix') {
  class(x) <- cl
  return(x)
}

# Vectorize the lower triangle of a symmetric matrix (diagonal included) in column-major
# order, dropping the duplicated upper triangle. This is the standard vech() ordering (the
# one MBESS::vech() returns), which callers rely on when they pair the vectorized entries
# with duplication-matrix weights.
.vech <- function(M) {
  M <- as.matrix(M)
  M[lower.tri(M, diag = TRUE)]
}

# Reconstruct a symmetric matrix from .vech() output.
.unvech <- function(v, k) {
  M <- matrix(NA_real_, k, k)
  M[lower.tri(M, diag = TRUE)] <- v
  M[upper.tri(M)] <- t(M)[upper.tri(M)]
  M
}

# Varimax simplicity criterion monitored for convergence by .VARIMAX_SPSS(); the
# rotation stops once it stabilises. This is the criterion SV given in the SPSS
# Statistics Algorithms manual (FACTOR, "Orthogonal Rotations (Harman, 1976)"),
# evaluated on the Kaiser-normalized loadings: for each factor, n times the sum of
# its fourth-power loadings minus the squared sum of its squared loadings, summed
# over factors and divided by n^2 (Kaiser, 1958).
.SV <- function(lambda) {

  n <- nrow(lambda)

  sum(n * colSums(lambda ** 4) - colSums(lambda ** 2) ** 2) / n ** 2

}


.onUnload <- function (libpath) {
  library.dynam.unload("EFAtools", libpath)
}

.det_max_factors <- function(m) {
  q <- floor((2*m + 1 - sqrt(8 * m + 9)) / 2)
  if(q < 0) q <- 0
  return(q)
}

# Eigenvalues of the correlation matrix under each requested diagonal convention used by the
# eigenvalue-based retention criteria: "PCA" keeps the unit diagonal, "SMC" substitutes the
# squared multiple correlations, and "EFA" substitutes the final communalities of an EFA
# solution (default principal axis factoring extracting `n_factors`). Returns a named list
# (PCA/SMC/EFA); an entry is NA for any convention not requested. `...` is forwarded to efa_fit()
# for the "EFA" convention.
.three_eigen <- function(R, eigen_type, n_factors = 1, ...) {

  eigen_R_PCA <- NA
  eigen_R_SMC <- NA
  eigen_R_EFA <- NA

  if ("PCA" %in% eigen_type) {
    eigen_R_PCA <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  }

  if ("SMC" %in% eigen_type) {
    R_SMC <- R
    diag(R_SMC) <- .smc_start(R)
    eigen_R_SMC <- eigen(R_SMC, symmetric = TRUE, only.values = TRUE)$values
  }

  if ("EFA" %in% eigen_type) {
    R_EFA <- R
    EFA_h2 <- suppressMessages(suppressWarnings(
      efa_fit(R, n_factors = n_factors, rotation = "none", ...)$h2))
    diag(R_EFA) <- EFA_h2
    eigen_R_EFA <- eigen(R_EFA, symmetric = TRUE, only.values = TRUE)$values
  }

  list(PCA = eigen_R_PCA, SMC = eigen_R_SMC, EFA = eigen_R_EFA)
}

# The common look of every plot the package returns: `theme_minimal()` with a bold,
# centred title. Defined once so that panels from different functions agree when a user
# puts them together in one report. Callers add only the settings that are specific to
# their plot (for example, a hidden legend) after this.
.gg_theme <- function() {
  ggplot2::theme_minimal() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}

# Fall back to `y` when `x` is NULL. Defined here because the base R version was
# only added in R 4.4.0, below the package's minimum.
`%||%` <- function(x, y) if (is.null(x)) y else x
