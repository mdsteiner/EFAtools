// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "eig_utils.h"

using namespace Rcpp;
using namespace arma;

// Iterative principal axis factoring (PAF) loop.
// R is the correlation matrix with the initial communalities h2 in its diagonal; n_fac is in
// [1, ncol(R) - 1]. abs_eig = TRUE uses absolute eigenvalues for the loadings. The change in
// the communalities is the maximum absolute change (crit_type = 1) or the absolute change in
// their sum (crit_type = 2). The loop stops when that change is <= criterion or after max_iter
// iterations. Returns list(h2, R, iter, L, delta, neg_eigen): delta is the last change, and
// neg_eigen is TRUE if a negative eigenvalue stopped the loop (abs_eig = FALSE only).
// [[Rcpp::export(.paf_iter, rng = false)]]
Rcpp::List paf_iter(arma::vec h2, double criterion, arma::mat R,
                    const int n_fac, bool abs_eig, int crit_type,
                    int max_iter) {

  // Guard the eigen-extraction below: it reads the largest n_fac eigenpairs and
  // would index past the available eigenvalues if n_fac >= ncol(R) (undefined
  // behaviour / crash in an unchecked build). Convert that into a catchable error.
  if (n_fac < 1 || static_cast<arma::uword>(n_fac) >= R.n_cols) {
    Rcpp::stop("n_fac must be at least 1 and smaller than the number of "
               "variables (got n_fac = %d for %d variables).",
               n_fac, static_cast<int>(R.n_cols));
  }

  // Only crit_type 1 and 2 are handled in the loop below; any other value would
  // leave delta undefined and the loading matrix uninitialised (empty).
  if (crit_type != 1 && crit_type != 2) {
    Rcpp::stop("crit_type must be 1 (maximum individual change) or 2 (sum of "
               "changes).");
  }

  // With a non-positive budget the loop below never runs and the loading matrix is
  // returned default-constructed (0 x 0), which the caller would read as a
  // zero-factor solution. estimate_control() rejects such a budget at the R layer;
  // this keeps the kernel safe on its own side of the boundary.
  if (max_iter < 1) {
    Rcpp::stop("max_iter must be at least 1 (got %d).", max_iter);
  }

  // iter counts completed iterations: start at 0 and stop once max_iter passes
  // have run, so a run that converges on the Nth pass reports N (not N + 1).
  int iter = 0;
  // Start above the criterion so the iteration runs at least once even when
  // criterion >= 1 (EFA() rejects that, but keep the kernel self-contained).
  double delta = criterion + 1.0;
  // Flagged (instead of aborting here) when an eigenvalue turns negative in a
  // non-absolute branch, so PAF() can raise a classed R condition.
  bool neg_eigen = false;
  arma::vec Lambda;
  arma::mat V;
  arma::mat L;
  arma::vec new_h2;
  arma::vec eigval;
  arma::mat eigvec;

  // One iterative loop parameterised on abs_eig, crit_type, and the n_fac == 1
  // special case. The per-iteration branches are loop-invariant and negligible
  // next to the eigendecomposition, while collapsing the eight near-identical
  // variants keeps the procedure in a single place.
  while ((delta > criterion) & (iter < max_iter)) {

    // compute the eigenvalues and eigenvectors
    eig_sym_checked(eigval, eigvec, R);
    Lambda = flipud(eigval);
    // SPSS uses absolute eigenvalues to avoid problems taking the square root;
    // taking the absolute value here matches the signed branch when all
    // retained eigenvalues are non-negative.
    if (abs_eig) {
      Lambda = arma::abs(Lambda);
    }
    Lambda = Lambda.head(n_fac);
    V = top_eigvec(eigvec, n_fac);

    // Negative eigenvalues make the loadings (square roots of the eigenvalues)
    // undefined; only the signed branch can hit this, so flag and stop there.
    if (!abs_eig && any(Lambda < 0)) {
      neg_eigen = true;
      break;
    }

    // compute the loadings from the eigenvector matrix and diagonal eigenvalue
    // matrix
    if (n_fac > 1) {
      L = V * arma::diagmat(arma::sqrt(Lambda));
    } else {
      Lambda = arma::sqrt(Lambda);
      L = V * Lambda[0];
    }

    // get the new communality estimates from the loadings; diag(L L') is the row
    // sums of squares of L, so the full p x p product is never formed
    new_h2 = arma::sum(arma::square(L), 1);

    // change in the communality estimates: the maximum individual change
    // (crit_type 1) or the change in their sum, as used by the psych package
    // (crit_type 2)
    if (crit_type == 1) {
      delta = arma::abs(h2 - new_h2).max();
    } else {
      delta = std::abs(arma::accu(h2) - arma::accu(new_h2));
    }

    // update diagonal of R with the new communality estimates
    R.diag() = new_h2;

    // update old communality estimates with new ones
    h2 = new_h2;

    // increase iterator
    iter += 1;

  }

  // Return the final change in the communality estimates and the
  // negative-eigenvalue flag so PAF() can raise the convergence and
  // negative-eigenvalue conditions as classed R conditions.
  return Rcpp::List::create(Rcpp::Named("h2") = h2,
                            Rcpp::Named("R") = R,
                            Rcpp::Named("iter") = iter,
                            Rcpp::Named("L") = L,
                            Rcpp::Named("delta") = delta,
                            Rcpp::Named("neg_eigen") = neg_eigen);
}
