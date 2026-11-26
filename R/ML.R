## Maximum Likelihood Estimation of Factor Loadings
## Thin fitter: returns the raw ML results; shared post-processing happens in
## .finalize_fit() / .estimate_model(). Start values as in psych::fa() or stats::factanal().
.ML <- function(x, n_factors, start_method = "psych") {

  if (start_method == "psych") {
    # psych::fa()-style start: the uniqueness start diag(R) - smc, or a flat 0.5
    # fallback sized to the variables (the optimiser parameter is the length-p
    # uniqueness vector).
    smc <- .smc_start(x)
    start <- if (sum(smc) == n_factors && n_factors > 1) rep(.5, ncol(x)) else diag(x) - smc
  } else {
    start <- (1 - 0.5 * n_factors / ncol(x)) / diag(solve(x))
  }

  # Bounded L-BFGS-B over the uniquenesses, run entirely in C++ (roptim drives
  # R's lbfgsb routine, so the box constraints and control match stats::optim).
  out <- .raw_fit(x, .fit_ml_cpp(x, n_factors, start, .uniqueness_floor))
  out$settings <- list(start_method = start_method)
  out
}
