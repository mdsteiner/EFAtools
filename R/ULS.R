## Unweighted Least Squares Estimation of Factor Loadings
## Thin fitter: returns the raw ULS results; shared post-processing happens in
## .finalize_fit() / .estimate_model(). `Fm` is the ULS objective (half the squared
## Frobenius norm of the reduced residual) that the C++ backend minimises.
.ULS <- function(x, n_factors) {

  # Bounded L-BFGS-B over the uniquenesses, run entirely in C++ (roptim drives
  # R's lbfgsb routine, so the box constraints and control match stats::optim).
  .raw_fit(x, .fit_uls_cpp(x, n_factors, diag(x) - .smc_start(x), .uniqueness_floor))
}
