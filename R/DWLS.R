## Diagonally-Weighted Least Squares Estimation of Factor Loadings
## Thin fitter: returns the raw DWLS results; shared post-processing happens in
## .finalize_fit() / .estimate_model(). Unlike ULS, DWLS optimises the loadings
## directly (weighted off-diagonal least squares) so the per-element weights shape the
## solution. The C++ backend (DwlsFunctor in src/estimate.cpp) warm-starts with the
## weighted-ULS solution and then polishes the free loadings to the DWLS optimum.
.DWLS <- function(x, n_factors, weights) {

  if (is.null(weights)) {
    cli::cli_abort(
      c("DWLS estimation requires a per-element weight matrix.",
        "i" = "Weights are produced by {.fn .prepare_cor_input} with {.code acov = \"diag\"} or {.code \"full\"} on raw ordinal data."),
      class = "efa_dwls_no_weights"
    )
  }

  # `Fm` is the weighted off-diagonal objective. DWLS has no lower bound on the uniquenesses,
  # so the boundary-uniqueness Heywood rule in .finalize_fit() (for the box-constrained ML/ULS
  # optimisers) does not apply: psi is NULL, and only a communality at or above 1 flags a
  # Heywood case.
  .raw_fit(x, .fit_dwls_cpp(x, n_factors, weights), psi = NULL)
}
