# Procrustes rotation: input validation, the closed-form orthogonal Procrustes solution, and
# the orthogonal GPA consensus target that efa_group() aligns groups to.

#' Average a list of matrices elementwise
#'
#' @param x List of conformable matrices.
#'
#' @returns A matrix with the same dimensions as the inputs.
#'
#' @noRd
.average_matrices <- function(x) {
  if (!is.list(x) || length(x) < 1L) {
    cli::cli_abort("{.arg x} must be a non-empty list of conformable matrices.",
                   class = "efa_not_matrix_list")
  }
  out <- Reduce(`+`, x) / length(x)
  dimnames(out) <- dimnames(x[[1L]])
  out
}


# Internal scalar checks for Procrustes routines
#
# These helpers use base R rather than checkmate: they give classed errors and
# stop invalid control values before the compiled optimizer starts.
.procrustes_is_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

.procrustes_check_numeric_scalar <- function(x, name, lower = -Inf, lower_closed = TRUE) {
  if (!.procrustes_is_scalar(x)) {
    cli::cli_abort("{.arg {name}} must be a finite numeric scalar.",
                   class = "efa_not_scalar")
  }
  if (if (lower_closed) x < lower else x <= lower) {
    left <- if (lower_closed) "[" else "("
    cli::cli_abort("{.arg {name}} must be in {left}{lower}, Inf).",
                   class = "efa_out_of_range")
  }
  x
}

.procrustes_check_integer_scalar <- function(x, name, lower = 0L) {
  if (!.procrustes_is_scalar(x) || abs(x - round(x)) > sqrt(.Machine$double.eps)) {
    cli::cli_abort("{.arg {name}} must be a finite integer-like scalar.",
                   class = "efa_not_integer")
  }
  # Check the range before the integer cast, which gives NA outside the integer range.
  x <- round(x)
  upper <- .Machine$integer.max
  if (x < lower || x > upper) {
    cli::cli_abort("{.arg {name}} must be an integer in [{lower}, {upper}].",
                   class = "efa_out_of_range")
  }
  as.integer(x)
}

.procrustes_check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    cli::cli_abort("{.arg {name}} must be {.code TRUE} or {.code FALSE}.",
                   class = "efa_not_flag")
  }
  x
}

.procrustes_as_matrix <- function(x, name) {
  if (inherits(x, "LOADINGS")) {
    x <- unclass(x)
  }

  x <- as.matrix(x)
  if (!is.numeric(x)) {
    cli::cli_abort("{.arg {name}} must be a numeric matrix.", class = "efa_not_matrix")
  }
  storage.mode(x) <- "double"

  if (length(dim(x)) != 2L || any(dim(x) < 1L)) {
    cli::cli_abort("{.arg {name}} must have at least one row and one column.",
                   class = "efa_empty_matrix")
  }
  if (any(!is.finite(x))) {
    cli::cli_abort("{.arg {name}} must contain only finite values.",
                   class = "efa_nonfinite")
  }

  x
}

.procrustes_validate_matrix_pair <- function(A, B) {
  A <- .procrustes_as_matrix(A, "a")
  B <- .procrustes_as_matrix(B, "target")

  if (!identical(dim(A), dim(B))) {
    cli::cli_abort("{.arg a} and {.arg target} must have identical dimensions.",
                   class = "efa_dim_mismatch")
  }
  .check_item_order(rownames(B), rownames(A), "target", "a", call = rlang::caller_env())

  list(A = A, B = B)
}

# Abort when two objects name the same items in a different order, because their rows are
# compared by position. Missing or different names are accepted. `hint` says how to match them.
.check_item_order <- function(x_names, y_names, x_arg, y_arg,
                              hint = "Put the rows of the loading matrices in the same
                                      order, for example {.code {y_arg}[rownames({x_arg}), , drop = FALSE]}.",
                              call = rlang::caller_env()) {
  if (is.null(x_names) || is.null(y_names) || identical(x_names, y_names) ||
      !identical(sort(x_names), sort(y_names))) {
    return(invisible(NULL))
  }
  if (anyDuplicated(x_names)) {
    hint <- "Some item names occur more than once. Give every item its own name first."
  }
  cli::cli_abort(
    c("{.arg {x_arg}} and {.arg {y_arg}} have the same items in a different order.",
      "i" = hint),
    class = "efa_item_order", call = call
  )
}

.procrustes_default_names <- function(n, prefix) {
  paste0(prefix, seq_len(n))
}

.procrustes_names <- function(A, B) {
  p <- nrow(A)
  k <- ncol(A)

  item_names <- rownames(B)
  if (is.null(item_names)) item_names <- rownames(A)
  if (is.null(item_names)) item_names <- .procrustes_default_names(p, "V")

  target_factor_names <- colnames(B)
  if (is.null(target_factor_names)) target_factor_names <- colnames(A)
  if (is.null(target_factor_names)) target_factor_names <- .procrustes_default_names(k, "F")

  source_factor_names <- colnames(A)
  if (is.null(source_factor_names)) source_factor_names <- target_factor_names

  list(
    items = item_names,
    source_factors = source_factor_names,
    target_factors = target_factor_names
  )
}

.procrustes_apply_dimnames <- function(out, A, B) {
  dn <- .procrustes_names(A, B)

  if (!is.null(out$loadings)) {
    dimnames(out$loadings) <- list(dn$items, dn$target_factors)
  }
  if (!is.null(out$T)) {
    dimnames(out$T) <- list(dn$source_factors, dn$target_factors)
  }
  if (!is.null(out$Phi)) {
    dimnames(out$Phi) <- list(dn$target_factors, dn$target_factors)
  }

  if (!is.null(out$all_values) && is.null(names(out$all_values))) {
    start_names <- if (!is.null(out$all_start_indices)) {
      paste0("start_", out$all_start_indices)
    } else {
      paste0("start_", seq_along(out$all_values))
    }
    names(out$all_values) <- start_names
  }
  if (!is.null(out$all_converged) && is.null(names(out$all_converged)) &&
      !is.null(names(out$all_values))) {
    names(out$all_converged) <- names(out$all_values)
  }
  if (!is.null(out$all_iterations) && is.null(names(out$all_iterations)) &&
      !is.null(names(out$all_values))) {
    names(out$all_iterations) <- names(out$all_values)
  }

  out
}

# Validate the optional cross-product shortcut against the matrix it stands for.
# `S` replaces `crossprod(A)` inside the compiled oblique objective and its analytic
# gradient, so anything else makes the solver minimize a different criterion while
# still reporting `convergence` and `valid`: the returned `value` then does not
# measure the returned loadings and is not even bounded below by zero. So `S` is
# validated wherever it is used.
.procrustes_validate_crossprod <- function(S, k, A) {
  S <- .procrustes_as_matrix(S, "s")
  if (!identical(dim(S), c(k, k))) {
    cli::cli_abort("{.arg s} must be a {k} x {k} matrix.", class = "efa_dim_mismatch")
  }
  SA <- crossprod(A)
  dev <- max(abs(S - SA))
  if (dev > 1e-8 * max(1, max(abs(SA)))) {
    cli::cli_abort(
      c("{.arg s} must be {.code crossprod(a)}.",
        "x" = "Largest absolute deviation from {.code crossprod(a)}: {signif(dev, 3)}.",
        "i" = "Omit {.arg s} to have it computed from {.arg a}."),
      class = "efa_bad_crossprod"
    )
  }
  # The quadratic form depends only on the symmetric part of S, and its analytic
  # gradient assumes that same matrix. `crossprod(A)` is symmetric and the check
  # above admits only deviations far below the solver's tolerance, so symmetrizing
  # cannot move the solution; divide before adding to avoid overflow near double.xmax.
  S / 2 + t(S) / 2
}

.procrustes_validate_t_init <- function(T_init, k) {
  T_init <- .procrustes_as_matrix(T_init, "t_init")
  if (!identical(dim(T_init), c(k, k))) {
    cli::cli_abort("{.arg t_init} must be a {k} x {k} matrix.", class = "efa_dim_mismatch")
  }
  if (any(sqrt(colSums(T_init * T_init)) <= sqrt(.Machine$double.eps))) {
    cli::cli_abort("{.arg t_init} must not contain zero or near-zero columns.",
                   class = "efa_zero_column")
  }
  if (qr(T_init)$rank < k) {
    cli::cli_abort("{.arg t_init} must be nonsingular.", class = "efa_singular")
  }
  T_init
}

.procrustes_validate_oblique_controls <- function(oblique_eps,
                                                  oblique_maxit,
                                                  oblique_max_line_search,
                                                  oblique_step0,
                                                  oblique_normalize,
                                                  oblique_random_starts,
                                                  oblique_screen_keep,
                                                  oblique_triage_maxit,
                                                  oblique_triage_improve_tol) {
  list(
    oblique_eps = .procrustes_check_numeric_scalar(
      oblique_eps, "oblique_eps", lower = 0, lower_closed = FALSE
    ),
    oblique_maxit = .procrustes_check_integer_scalar(
      oblique_maxit, "oblique_maxit", lower = 0L
    ),
    oblique_max_line_search = .procrustes_check_integer_scalar(
      oblique_max_line_search, "oblique_max_line_search", lower = 0L
    ),
    oblique_step0 = .procrustes_check_numeric_scalar(
      oblique_step0, "oblique_step0", lower = 0, lower_closed = FALSE
    ),
    oblique_normalize = .procrustes_check_flag(oblique_normalize, "oblique_normalize"),
    oblique_random_starts = .procrustes_check_integer_scalar(
      oblique_random_starts, "oblique_random_starts", lower = 0L
    ),
    oblique_screen_keep = .procrustes_check_integer_scalar(
      oblique_screen_keep, "oblique_screen_keep", lower = 0L
    ),
    oblique_triage_maxit = .procrustes_check_integer_scalar(
      oblique_triage_maxit, "oblique_triage_maxit", lower = 0L
    ),
    oblique_triage_improve_tol = .procrustes_check_numeric_scalar(
      oblique_triage_improve_tol, "oblique_triage_improve_tol", lower = 0
    )
  )
}


# Bare closed-form orthogonal Procrustes transform: the orthogonal `T` minimizing
# `||A %*% T - B||_F`. For warm starts where `A` and `B` are already validated;
# `.orthogonal_procrustes()` wraps this with input validation and full output.
.procrustes_orthogonal_T <- function(A, B) {
  s <- svd(crossprod(A, B))
  s$u %*% t(s$v)
}

# Closed-form orthogonal Procrustes rotation of `A` to the target `B`: minimizes
# ||A %*% T - B||_F^2 subject to t(T) %*% T = I. Returns the rotated loadings, T, Phi = I, the
# value 0.5 * ||A %*% T - B||_F^2, and diagnostics. Schoenemann (1966, Psychometrika, 31, 1-10).
.orthogonal_procrustes <- function(A, B) {
  mats <- .procrustes_validate_matrix_pair(A, B)
  A <- mats$A
  B <- mats$B

  Tmat <- .procrustes_orthogonal_T(A, B)

  Lrot <- A %*% Tmat
  value <- 0.5 * sum((Lrot - B)^2)

  out <- list(
    loadings = Lrot,
    T = Tmat,
    Phi = diag(ncol(A)),
    value = value,
    convergence = TRUE,
    # the closed-form orthogonal solution always exists; report the same `valid`
    # field the oblique path returns so callers can test the contract uniformly
    valid = TRUE,
    iterations = 0L,
    kappa_T = 1,
    Table = cbind(iter = 0, f = value, log10_s = NA_real_, step = NA_real_),
    method = "orthogonal_procrustes",
    best_start_index = 1L,
    all_start_indices = 1L,
    all_values = value,
    all_converged = TRUE,
    all_iterations = 0L,
    line_search_failed = FALSE
  )

  .procrustes_apply_dimnames(out, A, B)
}


# Orthogonal Generalized Procrustes consensus of a list of loading matrices (Gower, 1975):
# rotate each matrix to the target by orthogonal Procrustes rotation, replace the target by
# the mean of the rotated matrices (its columns matched in order and sign to the old target),
# and stop when the relative Frobenius change of the target is below `tol`. At tol = 1e-3 the
# target still differs by about 3e-5 between orders of the list, so the default is tighter;
# the extra iterations are cheap. `start` is the start target.
.gpa_consensus_target <- function(unrotated_list, start = unrotated_list[[1L]], tol = 1e-8,
                                  max_iter = 1000L) {
  dn <- dimnames(start)
  align <- function(target) {
    lapply(unrotated_list, function(L) {
      out <- L %*% .procrustes_orthogonal_T(L, target)
      dimnames(out) <- dn
      out
    })
  }

  target <- start
  converged <- FALSE
  iter <- 0L
  for (iter in seq_len(max_iter)) {
    centroid <- .average_matrices(align(target))
    if (ncol(target) > 1L) centroid <- .align_solution(L_target = target, L = centroid)$loadings
    change <- norm(centroid - target, "F") / (norm(target, "F") + 1e-12)
    target <- centroid
    if (change < tol) {
      converged <- TRUE
      break
    }
  }

  aligned <- align(target)
  list(
    converged = converged,
    iterations = iter,
    loss = mean(vapply(aligned, function(L) sum((L - target)^2), numeric(1L))),
    target = target,
    aligned_loadings = aligned
  )
}
