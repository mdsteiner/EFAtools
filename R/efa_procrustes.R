#' Rotate a loading matrix to a target using Procrustes alignment
#'
#' `efa_procrustes()` aligns one loading matrix to a target loading matrix with the
#' same dimensions. It is used internally by `efa_mi()`, but can also be used
#' directly when factor columns must be brought into a common orientation before
#' averaging or comparing solutions.
#'
#' `a` must have uncorrelated factors: give unrotated loadings (for example the
#' `unrot_loadings` of an [efa_fit()] solution) or loadings after an orthogonal
#' rotation. Do not give the pattern matrix of an oblique rotation (for example the
#' `rot_loadings` after the default oblimin rotation). The function cannot detect
#' such input, and then the results are wrong.
#'
#' The rows of `a` and `target` are compared by position. If both name the same items in a
#' different order, the function stops with an error of class `efa_item_order`.
#'
#' For `rotation = "orthogonal"`, the function solves the closed-form orthogonal
#' Procrustes problem
#'
#' \deqn{\min_T \frac{1}{2}\|A T - B\|_F^2 \quad \textrm{subject to}\quad T'T = I,}
#'
#' where \eqn{A} is the loading matrix `a` and \eqn{B} is `target`.
#'
#' For `rotation = "oblique"`, the function calls the compiled
#' `.oblique_procrustes()` optimizer. The oblique convention is the same as in
#' `GPArotation::targetQ()`:
#'
#' \deqn{L = A T^{-T}, \qquad \Phi = T'T, \qquad diag(\Phi) = 1.}
#'
#' By default the oblique solver is warm-started from the closed-form orthogonal
#' Procrustes solution, which resolves the factor permutation and sign
#' indeterminacy and avoids the poor local minima an identity start can fall
#' into. Supply `t_init` to override this start. Random starts are only used for
#' oblique alignment. For one-factor models, oblique and orthogonal alignment are
#' equivalent, so the function uses the stable one-factor orthogonal solution
#' instead of calling the oblique optimizer.
#'
#' @param a Numeric loading matrix to be aligned. Its factors must be uncorrelated:
#'   give unrotated or orthogonally rotated loadings, not an oblique pattern matrix.
#' @param target Numeric target matrix with the same dimensions, and the items in the same
#'   order, as `a`.
#' @param rotation Character string, either `"orthogonal"` or `"oblique"`.
#' @param s Optional `k x k` cross-product matrix `crossprod(a)`. Omitting it gives
#'   the same result. It enters both the oblique criterion and its gradient, so it
#'   must agree with `crossprod(a)` up to a relative tolerance of `1e-8`. `s` is used,
#'   and checked, only on the oblique path with more than one factor and
#'   `oblique_normalize = FALSE`; under Kaiser normalization it is ignored.
#' @param t_init Optional `k x k` starting transformation matrix for the oblique
#'   solver. Its columns are normalized internally, and the normalized matrix must
#'   be well enough conditioned to define a proper factor correlation matrix: its
#'   smallest singular value must be at least `1e-4`, the same floor the solver
#'   applies to every candidate it evaluates. If `NULL` (the default), the oblique
#'   solver is warm-started from the closed-form orthogonal Procrustes solution.
#' @param oblique_eps Positive convergence tolerance for the projected-gradient
#'   norm in the oblique solver.
#' @param oblique_maxit Non-negative integer. Maximum number of projected-gradient
#'   updates in the full oblique solver.
#' @param oblique_max_line_search Non-negative integer. Maximum number of
#'   step-halving attempts after the initial line-search step.
#' @param oblique_step0 Positive initial step size for the oblique solver.
#' @param oblique_normalize Logical; if `TRUE`, apply Kaiser row normalization to
#'   the loadings (only) in the oblique solver and back-transform the aligned
#'   loadings afterwards, leaving the target matrix unnormalized (as in
#'   `GPArotation::targetQ(normalize = TRUE)`).
#' @param oblique_random_starts Non-negative integer. Number of additional random
#'   starts used by the oblique solver.
#' @param oblique_screen_keep Non-negative integer. Number of random starts
#'   retained after cheap objective screening and sent to triage optimization.
#' @param oblique_triage_maxit Non-negative integer. Number of short optimization
#'   iterations used in the triage stage.
#' @param oblique_triage_improve_tol Non-negative scalar. Relative improvement
#'   required for a triaged start to be promoted to full optimization.
#' @param ... Only for the former argument names `A`, `Target`, `S`, and `T_init`,
#'   which still work. Any other argument is an error.
#'
#' @returns A list of class `efa_procrustes` (see [print.efa_procrustes()]). Every
#' path returns the following components:
#'
#' \item{loadings}{Aligned loading matrix.}
#' \item{T}{Transformation matrix.}
#' \item{Phi}{Factor intercorrelation matrix; the identity for orthogonal and
#'   one-factor alignment.}
#' \item{value}{Target criterion at the returned solution.}
#' \item{convergence}{Logical; `TRUE` for the closed-form orthogonal solution.}
#' \item{valid}{Logical; whether the transformation defines an admissible `Phi`.}
#' \item{iterations}{Number of solver iterations; `0` for the closed-form
#'   orthogonal solution.}
#' \item{kappa_T}{Condition number of `T`; a constant `1` on the orthogonal path.}
#' \item{Table}{Iteration history with columns `iter`, `f`, `log10_s`, and `step`;
#'   a single placeholder row on the orthogonal path.}
#' \item{method}{`"orthogonal_procrustes"`, `"oblique_procrustes"`, or
#'   `"single_factor_procrustes"` for a one-factor oblique request.}
#' \item{line_search_failed}{Logical line-search diagnostic.}
#' \item{best_start_index, all_start_indices, all_values, all_converged,
#'   all_iterations}{Multi-start summary of the starts that were fully
#'   optimized; each has a single entry when no random starts were used.}
#'
#' The oblique solver additionally returns `screen_start_indices` and
#' `screen_values` (the starts kept by cheap objective screening and their
#' criterion values) together with the counts `n_random_starts`, `n_screened`,
#' `n_triaged`, and `n_fully_optimized`. These six components are absent for
#' `rotation = "orthogonal"` and for one-factor models, which are aligned with the
#' orthogonal solution.
#'
#' Row and column names are preserved where possible. When
#' `oblique_normalize = TRUE` the returned `loadings` are back-transformed to the
#' original scale, but `value` is the criterion on the Kaiser-normalized loadings,
#' so it is not `0.5 * sum((loadings - target)^2)`.
#'
#' @family factor rotation
#'
#' @export
#'
#' @examples
#' ## Align an estimated loading matrix to a known target pattern: fit an
#' ## unrotated three-factor model, then rotate its loadings toward the true
#' ## population pattern.
#' efa_mod <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3,
#'                    estimator = "PAF", rotation = "none")
#' target <- population_models$loadings$baseline
#'
#' ## Orthogonal target rotation (rigid rotation/reflection):
#' efa_procrustes(efa_mod$unrot_loadings, target, rotation = "orthogonal")
#'
#' ## Oblique target rotation (lets the aligned factors correlate):
#' efa_procrustes(efa_mod$unrot_loadings, target, rotation = "oblique")
#'
efa_procrustes <- function(a,
                           target,
                           rotation = c("orthogonal", "oblique"),
                           s = NULL,
                           t_init = NULL,
                           oblique_eps = 1e-5,
                           oblique_maxit = 1000,
                           oblique_max_line_search = 10,
                           oblique_step0 = 1,
                           oblique_normalize = FALSE,
                           oblique_random_starts = 0,
                           oblique_screen_keep = 2,
                           oblique_triage_maxit = 25,
                           oblique_triage_improve_tol = 0,
                           ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_procrustes")) return(.recall_renamed("efa_procrustes"))
  .reject_dots(...names(), ...length(), fn = "efa_procrustes")
  rotation <- .match_arg_ci(rotation)

  mats <- .procrustes_validate_matrix_pair(a, target)
  A <- mats$A
  target <- mats$B
  k <- ncol(A)

  if (rotation == "orthogonal" || k == 1L) {
    out <- .orthogonal_procrustes(A, target)
    if (rotation == "oblique" && k == 1L) {
      out$method <- "single_factor_procrustes"
    }
    return(.change_class(out, "efa_procrustes"))
  }

  controls <- .procrustes_validate_oblique_controls(
    oblique_eps = oblique_eps,
    oblique_maxit = oblique_maxit,
    oblique_max_line_search = oblique_max_line_search,
    oblique_step0 = oblique_step0,
    oblique_normalize = oblique_normalize,
    oblique_random_starts = oblique_random_starts,
    oblique_screen_keep = oblique_screen_keep,
    oblique_triage_maxit = oblique_triage_maxit,
    oblique_triage_improve_tol = oblique_triage_improve_tol
  )

  # Under Kaiser normalization the solver works on the row-weighted loadings and
  # recomputes the cross-product itself, so a supplied `s` is neither consumed nor
  # checked there; on the orthogonal and one-factor paths the function has already
  # returned above.
  S_arg <- if (is.null(s) || controls$oblique_normalize) {
    NULL
  } else {
    .procrustes_validate_crossprod(s, k, A)
  }
  T_arg <- if (is.null(t_init)) NULL else .procrustes_validate_t_init(t_init, k)

  # Warm-start the oblique solver from the closed-form orthogonal Procrustes
  # solution when the user supplies no start. The identity start can be trapped
  # in poor local minima on well-conditioned problems (and trapped solutions
  # still report convergence), whereas the orthogonal solution resolves the
  # factor permutation and sign structure and lands in the basin of the global
  # oblique optimum. An explicit `t_init` overrides this.
  if (is.null(T_arg)) {
    if (controls$oblique_normalize) {
      # Compute the start in the same Kaiser row-normalized space the compiled
      # solver optimizes in: the loadings are row-weighted, the target is left raw
      # (mirrors the row weighting in .oblique_procrustes()).
      w <- sqrt(rowSums(A^2))
      w[!is.finite(w) | w < 1e-15] <- 1
      T_arg <- .procrustes_orthogonal_T(A / w, target)
    } else {
      T_arg <- .procrustes_orthogonal_T(A, target)
    }
  }

  out <- .oblique_procrustes(
    A = A,
    B = target,
    S_r = S_arg,
    T_init_r = T_arg,
    eps = controls$oblique_eps,
    maxit = controls$oblique_maxit,
    max_line_search = controls$oblique_max_line_search,
    step0 = controls$oblique_step0,
    normalize = controls$oblique_normalize,
    random_starts = controls$oblique_random_starts,
    screen_keep = controls$oblique_screen_keep,
    triage_maxit = controls$oblique_triage_maxit,
    triage_improve_tol = controls$oblique_triage_improve_tol
  )

  out$method <- "oblique_procrustes"
  .change_class(.procrustes_apply_dimnames(out, A, target), "efa_procrustes")
}
