#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include "gpf_engine.h"
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// `normalize_cols_cpp` (column normalization onto diag(t(T) %*% T) = 1) and
// `inverse_checked_cpp` (rejecting checked inverse) are shared leaf helpers defined in
// gpf_common.h, included via gpf_engine.h above.

// Oblique Procrustes manifold for the shared gradient-projection engine. The
// transformation T lives on the column-normalized manifold diag(t(T) %*% T) = 1; the
// rotated loadings are L = A %*% solve(t(T)). The objective is the k x k form
// 0.5 * (tr(U' S U) - 2 tr(U' C) + tr(B'B)) of 0.5 * ||A solve(t(T)) - B||_F^2, with
// U = solve(t(T)), S = A'A, C = A'B. A non-invertible T yields an infinite (invalid)
// objective and is rejected rather than evaluated through a pseudo-inverse. U is not
// carried in the iteration state; it is reconstructed from the winning T in
// finalize_oblique(). The multi-start screen, which reads the objective alone, takes it
// from screen_objective() and so skips the gradient and the tangent projection.
struct ProcrustesManifold {
  const arma::mat& S;
  const arma::mat& C;
  double BtB;

  // Loadings transform and objective at T, shared by compute() and the objective-only
  // screen below so both read one source. Returns false for a state the manifold rejects
  // before any gradient work (a non-invertible T, a non-finite transform or objective).
  bool value_at(const arma::mat& Tmat, arma::mat& U, arma::mat& SU, double& f) const {
    arma::mat invT;
    if (!inverse_checked_cpp(Tmat, invT, oblq_min_sigma)) {
      return false;
    }

    U = invT.t();
    SU = S * U;
    f = 0.5 * (accu(U % SU) - 2.0 * accu(U % C) + BtB);
    return std::isfinite(f) && all_finite_cpp(U);
  }

  GpfState compute(const arma::mat& Tmat) const {
    arma::mat U;
    arma::mat SU;
    double f;
    if (!value_at(Tmat, U, SU, f)) {
      return gpf_invalid_state();
    }

    arma::mat GU = SU - C;
    arma::mat G = -U * GU.t() * U;

    arma::mat Gp;
    double s;
    oblique_tangent_project(Tmat, G, Gp, s);

    GpfState out;
    out.f = f;
    out.s = s;
    out.Gp = Gp;
    out.valid = std::isfinite(s) && all_finite_cpp(G) && all_finite_cpp(Gp);

    if (!out.valid) {
      return gpf_invalid_state();
    }
    return out;
  }

  double screen_objective(const arma::mat& Tmat) const {
    arma::mat U;
    arma::mat SU;
    double f = gpf_invalid_objective();
    if (!value_at(Tmat, U, SU, f)) {
      return gpf_invalid_objective();
    }
    return f;
  }

  // The column-normalization projection always returns a candidate on the manifold;
  // a singular candidate is rejected later by the inverse check in compute().
  bool retract(const arma::mat& X, arma::mat& T_out) const {
    T_out = normalize_cols_cpp(X);
    return true;
  }

  arma::mat normalize_start(const arma::mat& Tmat) const {
    return normalize_cols_cpp(Tmat);
  }
};

static double cond_checked_cpp(const arma::mat& X) {
  if (!all_finite_cpp(X)) {
    return NA_REAL;
  }
  try {
    double out = arma::cond(X);
    return std::isfinite(out) ? out : NA_REAL;
  } catch (...) {
    return NA_REAL;
  }
}

// Kaiser row normalization: scale each row of the
// loadings A_work by its inverse row norm, returning the weights so the rotated
// loadings can be back-transformed. The target is left unnormalized, matching
// GPArotation::targetQ(normalize = TRUE), which normalizes only the loadings. A
// zero/non-finite row norm is floored to 1 to leave that row unchanged.
static arma::vec kaiser_normalize_rows(arma::mat& A_work) {
  arma::vec W = sqrt(sum(square(A_work), 1));
  for (arma::uword i = 0; i < W.n_elem; ++i) {
    if (!std::isfinite(W(i)) || W(i) < 1e-15) {
      W(i) = 1.0;
    }
  }
  A_work.each_col() /= W;
  return W;
}

// `finalize_oblique()` (reconstruct the rotated loadings and factor correlations from a
// fitted transformation) is a shared inline in gpf_engine.h, used by this Procrustes path
// and the criterion rotations in rotate.cpp.

// Oblique Procrustes rotation of A to the target B by gradient projection (multistart).
// Same convention as GPArotation::targetQ(): A %*% solve(t(T)) gives the rotated loadings,
// Phi = t(T) %*% T, and diag(t(T) %*% T) = 1. The objective is 0.5 * ||A solve(t(T)) - B||_F^2.
// S_r is an optional crossprod(A); it is ignored when normalize = TRUE. T_init_r is the
// primary start (identity when NULL). normalize = TRUE applies Kaiser normalization to A only,
// not to B. Random starts are screened by their start objective; the best screen_keep starts
// get triage_maxit triage iterations, and a start gets a full optimization only if it improves
// on the incumbent by the relative amount triage_improve_tol.
// Returns the loadings, T, Phi, the objective value, convergence and line-search diagnostics,
// kappa_T (condition number of T), the iteration Table and the multistart summaries.
// Refs: Bernaards & Jennrich (2005), Educ. Psychol. Meas. 65, 676-696;
// Browne (2001), Multivariate Behav. Res. 36, 111-150.
// [[Rcpp::export(.oblique_procrustes)]]
Rcpp::List oblique_procrustes(const arma::mat& A,
                              const arma::mat& B,
                              Rcpp::Nullable<Rcpp::NumericMatrix> S_r = R_NilValue,
                              Rcpp::Nullable<Rcpp::NumericMatrix> T_init_r = R_NilValue,
                              double eps = 1e-5,
                              int maxit = 1000,
                              int max_line_search = 10,
                              double step0 = 1.0,
                              bool normalize = false,
                              int random_starts = 0,
                              int screen_keep = 2,
                              int triage_maxit = 25,
                              double triage_improve_tol = 0.0) {
  if (A.n_rows != B.n_rows || A.n_cols != B.n_cols) {
    Rcpp::stop("A and B must have identical dimensions.");
  }
  if (A.n_rows == 0 || A.n_cols == 0) {
    Rcpp::stop("A and B must be non-empty matrices.");
  }
  if (A.n_cols <= 1) {
    Rcpp::stop("Use the R wrapper for one-factor Procrustes alignment; oblique optimization is not needed.");
  }
  if (!all_finite_cpp(A) || !all_finite_cpp(B)) {
    Rcpp::stop("A and B must contain only finite values.");
  }
  validate_gpf_scalars(eps, maxit, max_line_search, step0, random_starts,
                       screen_keep, triage_maxit, triage_improve_tol);

  const unsigned int k = A.n_cols;

  arma::mat A_work = A;
  arma::vec W;

  if (normalize) {
    // normalize only the loadings; the target B stays raw (targetQ parity)
    W = kaiser_normalize_rows(A_work);
  }

  arma::mat S;
  if (normalize || S_r.isNull()) {
    S = A_work.t() * A_work;
  } else {
    S = Rcpp::as<arma::mat>(S_r);
    if (S.n_rows != k || S.n_cols != k) {
      Rcpp::stop("S must be a k x k matrix.");
    }
    if (!all_finite_cpp(S)) {
      Rcpp::stop("S must contain only finite values.");
    }
    // Only the symmetric part contributes to U' S U. Canonicalize it here so
    // the native objective and its symmetry-derived analytic gradient agree even
    // when this registered entry point is called without the R wrapper.
    S = S / 2.0 + S.t() / 2.0;
  }

  arma::mat C = A_work.t() * B;
  double BtB = accu(B % B);
  if (!all_finite_cpp(S) || !all_finite_cpp(C) || !std::isfinite(BtB)) {
    Rcpp::stop("The Procrustes objective could not be formed from finite values.");
  }

  arma::mat T_primary(k, k, fill::eye);
  if (!T_init_r.isNull()) {
    T_primary = Rcpp::as<arma::mat>(T_init_r);
    if (T_primary.n_rows != k || T_primary.n_cols != k) {
      Rcpp::stop("T_init must be a k x k matrix.");
    }
    if (!all_finite_cpp(T_primary)) {
      Rcpp::stop("T_init must contain only finite values.");
    }
    T_primary = normalize_cols_cpp(T_primary);

    arma::mat tmp_inv;
    if (!inverse_checked_cpp(T_primary, tmp_inv, oblq_min_sigma)) {
      Rcpp::stop("T_init must be well enough conditioned after column normalization: "
                 "its smallest singular value must be at least %g.", oblq_min_sigma);
    }
  }

  ProcrustesManifold manifold{S, C, BtB};
  GpfSummary summary = run_gpf_multistart(
    manifold, T_primary, eps, maxit, max_line_search, step0,
    random_starts, screen_keep, triage_maxit, triage_improve_tol
  );
  const GpfFit& best_fit = summary.best_fit;

  arma::mat Lrot, Phi;
  finalize_oblique(best_fit, A_work, W, normalize, Lrot, Phi);

  Rcpp::NumericMatrix table_r = Rcpp::wrap(best_fit.Table);
  colnames(table_r) = Rcpp::CharacterVector::create("iter", "f", "log10_s", "step");

  return Rcpp::List::create(
    Rcpp::Named("loadings") = Lrot,
    Rcpp::Named("T") = best_fit.T,
    Rcpp::Named("Phi") = Phi,
    Rcpp::Named("value") = best_fit.value,
    Rcpp::Named("convergence") = best_fit.convergence,
    Rcpp::Named("valid") = best_fit.valid,
    Rcpp::Named("iterations") = best_fit.iterations,
    Rcpp::Named("kappa_T") = cond_checked_cpp(best_fit.T),
    Rcpp::Named("Table") = table_r,
    Rcpp::Named("line_search_failed") = best_fit.line_search_failed,
    Rcpp::Named("method") = "oblique_procrustes",
    Rcpp::Named("best_start_index") = summary.best_start_index,
    Rcpp::Named("all_start_indices") = Rcpp::wrap(summary.all_start_indices),
    Rcpp::Named("all_values") = Rcpp::wrap(summary.all_values),
    Rcpp::Named("all_converged") = Rcpp::wrap(summary.all_converged),
    Rcpp::Named("all_iterations") = Rcpp::wrap(summary.all_iterations),
    Rcpp::Named("screen_start_indices") = Rcpp::wrap(summary.screen_start_indices),
    Rcpp::Named("screen_values") = Rcpp::wrap(summary.screen_values),
    Rcpp::Named("n_random_starts") = random_starts,
    Rcpp::Named("n_screened") = static_cast<int>(summary.screen_values.size()),
    Rcpp::Named("n_triaged") = summary.n_triaged,
    Rcpp::Named("n_fully_optimized") = summary.n_fully_optimized
  );
}
