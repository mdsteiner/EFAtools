// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "eig_utils.h"

using namespace Rcpp;
using namespace arma;

// Wishart draw of a simulated correlation matrix; defined and explained in sim.cpp.
void wishart_factor(arma::mat& U, const int n);
void cov2cor_inplace(arma::mat& W);

// Eigenvalues of simulated Pearson correlation matrices for efa_parallel().
// Each matrix is a Wishart(I, N - 1) draw rescaled to correlations: the exact sampling
// distribution for N cases of n_vars uncorrelated normal variables, without simulated data.
// N must be larger than n_vars. eigen_type 1 = PCA (unit diagonal), 2 = SMC diagonal,
// 3 = both from the same draws (PCA in the first n_vars columns, SMC in the next n_vars).
// Returns one row of descending eigenvalues per draw. maxit limits the draws only when SMCs are
// needed: a singular draw is discarded for both series.
// [[Rcpp::export(.parallel_sim)]]
arma::mat parallel_sim(const int n_datasets, const int n_vars, const int N,
                          const int eigen_type, const int maxit = 10000) {
  if (n_datasets < 1) {
    stop("n_datasets must be at least 1.");
  }
  if (n_vars < 1) {
    stop("n_vars must be at least 1.");
  }
  if (N <= n_vars) {
    stop("N must be larger than n_vars.");
  }
  if (eigen_type != 1 && eigen_type != 2 && eigen_type != 3) {
    stop("eigen_type must be 1 (PCA), 2 (SMC), or 3 (both).");
  }
  if (maxit < 1) {
    stop("maxit must be at least 1.");
  }

  const bool want_pca = (eigen_type != 2);
  const bool want_smc = (eigen_type != 1);

  // Initialize needed objects. The Wishart factor `U` and the simulated correlation
  // matrix `R` keep their dimensions across replicates, so they are allocated once here
  // and refilled in place instead of once per draw. Only the upper triangle of `U` is
  // redrawn; its strict lower triangle stays zero.
  arma::vec eigval(n_vars);
  arma::mat eig_vals(n_datasets, (want_pca + want_smc) * n_vars);
  arma::mat U(n_vars, n_vars, arma::fill::zeros);
  arma::mat R(n_vars, n_vars);
  // Only the SMC series inverts the simulated matrix, so its workspace is left empty
  // otherwise.
  arma::mat temp;
  if (want_smc) {
    temp.set_size(n_vars, n_vars);
  }

  // One loop over the draws for both series: PCA and SMC differ only in the diagonal
  // substituted into the same simulated correlation matrix, so a single draw serves
  // both and the two series stay paired dataset by dataset. A draw the SMC series
  // cannot use -- a simulated matrix with no inverse, hence no squared multiple
  // correlations -- is therefore discarded for the PCA series as well, which keeps
  // that pairing exact. Only the SMC series can reject, so only it needs the maxit
  // bound; the PCA series runs all n_datasets draws whatever maxit says.
  const int smc_col = want_pca ? n_vars : 0;
  int success = 0;
  int iter = 0;

  while ((success < n_datasets) && (!want_smc || (iter < maxit))) {
    iter++;
    wishart_factor(U, N - 1);
    R = U.t() * U;
    cov2cor_inplace(R);

    if (want_smc && !inv_sympd(temp, R)) {
      continue;
    }

    if (want_pca) {
      eig_sym_values_checked(eigval, R, "the parallel-analysis simulation");
      eig_vals.submat(success, 0, success, n_vars - 1) = flipud(eigval).t();
    }

    if (want_smc) {
      R.diag() = 1 - (1 / temp.diag());
      eig_sym_values_checked(eigval, R, "the parallel-analysis simulation");
      eig_vals.submat(success, smc_col, success, smc_col + n_vars - 1) =
        flipud(eigval).t();
    }

    success++;
  }

  if (success < n_datasets) {
    stop("Could not generate enough non-singular matrices.");
  }

  return eig_vals;

}
