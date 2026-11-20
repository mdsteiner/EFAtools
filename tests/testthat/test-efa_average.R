# efa_average runs its grid of EFAs through future.apply with future.seed = TRUE,
# so the random starts of the oblique rotation engines draw from the session RNG.
# Seed once here so the fixtures below - and the print snapshot built from them -
# are reproducible regardless of what ran earlier in the test run.
#
# The vector-valued default tuning settings expand to ~144 inner EFA fits per
# fixture, so the un-collapsed `efa_def` / `efa_all_none` / `efa_all_md`
# fixtures dominate the file (~25s combined). Skipped by default; opt in with
# `Sys.setenv(EFATOOLS_TEST_SLOW = "true")`. See helper-slow.R.
if (is_slow_test()) {
set.seed(42)

efa_def <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                       show_progress = FALSE)
efa_ml <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                      estimator = "ML", show_progress = FALSE)
efa_uls <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                      estimator = "ULS", show_progress = FALSE)

# Scalar overrides on the six default-vector tuning axes (init_comm,
# criterion_type, varimax_type, k_promax, P_type, start_method) for the
# fixtures whose downstream tests don't depend on the multi-value defaults.
# `efa_def` (above) still pins the vector defaults end-to-end; `efa_all_none`
# and `efa_all_md` (below) keep their full-grid expansion because they feed
# print-snapshot tests. Each of these scalar fixtures drops from ~1728 to ~12
# inner EFA fits.
.scalar_axes <- list(
  init_comm     = "smc",
  criterion_type = "sum",
  varimax_type  = "svd",
  k_promax      = 4,
  P_type        = "norm",
  start_method  = "psych"
)
efa_all <- do.call(efa_average, c(
  list(test_models$baseline$cormat, n_factors = 3, N = 500,
       estimator = c("PAF", "ML", "ULS"),
       type = c("none", "EFAtools", "psych", "SPSS"),
       salience_threshold = .2, show_progress = FALSE),
  .scalar_axes))
efa_all_oblq <- do.call(efa_average, c(
  list(test_models$baseline$cormat, n_factors = 3, N = 500,
       estimator = c("PAF", "ML", "ULS"),
       type = c("none", "EFAtools", "psych", "SPSS"),
       rotation = "oblique", show_progress = FALSE),
  .scalar_axes))
efa_all_orth <- do.call(efa_average, c(
  list(test_models$baseline$cormat, n_factors = 3, N = 500,
       estimator = c("PAF", "ML", "ULS"),
       type = c("none", "EFAtools", "psych", "SPSS"),
       rotation = "orthogonal", show_progress = FALSE),
  .scalar_axes))
efa_all_none <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                            estimator = c("PAF", "ML", "ULS"),
                            type = c("none", "EFAtools", "psych", "SPSS"),
                            rotation = "none", show_progress = FALSE)

efa_all_md <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                            estimator = c("PAF", "ML", "ULS"),
                            type = c("none", "EFAtools", "psych", "SPSS"),
                            rotation = "oblique", averaging = "median", show_progress = FALSE)
efa_all_tm <- do.call(efa_average, c(
  list(test_models$baseline$cormat, n_factors = 3, N = 500,
       estimator = c("PAF", "ML", "ULS"),
       type = c("none", "EFAtools", "psych", "SPSS"),
       rotation = "oblique", averaging = "mean",
       trim = .2, show_progress = FALSE),
  .scalar_axes))
efa_raw <- efa_average(GRiPS_raw, n_factors = 1, rotation = "none", show_progress = FALSE)
efa_raw_p <- efa_average(GRiPS_raw, n_factors = 2, rotation = "promax", show_progress = FALSE)
}  # is_slow_test()

test_that("efa_average runs end to end on a cheap grid (smoke test)", {
  # The rest of this file is gated behind EFATOOLS_TEST_SLOW, so without an
  # always-on test CRAN would never run efa_average() end to end. A two-row grid
  # (PAF and ML at the EFAtools preset, promax) fits in well under a second.
  local_reproducible_output()
  set.seed(42)
  res <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                     estimator = c("PAF", "ML"), type = "EFAtools",
                     rotation = "promax", start_method = "psych",
                     show_progress = FALSE)

  expect_s3_class(res, "efa_average")
  # PAF and ML at one preset and one rotation collapse to exactly two rows.
  expect_identical(nrow(res$implementations_grid), 2L)

  # Slot shapes: variables x factors loadings (carrying the LOADINGS class), a
  # square factor-correlation matrix from the oblique rotation, one communality
  # per variable, and the same-shaped indicator-to-factor correspondence matrix.
  m <- ncol(test_models$baseline$cormat)
  expect_s3_class(res$loadings$average, "LOADINGS")
  expect_identical(dim(res$loadings$average), c(m, 3L))
  expect_identical(dim(res$Phi$average), c(3L, 3L))
  expect_length(res$h2$average, m)
  expect_identical(dim(res$ind_fac_corres), c(m, 3L))

  # The averaged variance table carries three rows for more than one factor (the
  # single-factor form is pinned separately below).
  expect_identical(rownames(res$vars_accounted$average),
                   c("SS loadings", "Prop Tot Var", "Prop Comm Var"))

  # The averaging-rate sentence must never contain NaN (the empty-denominator guard).
  expect_no_match(paste(cli::ansi_strip(format(res)), collapse = " "), "NaN",
                  fixed = TRUE)
})

test_that("warnings raised while averaging reach the caller", {
  # The averaging step must not be run under a blanket suppression: an entirely missing
  # fit index is dealt with where the range is formed, so anything else the averaging
  # raises is a real signal and has to surface. Captured before mocking so the stand-in
  # can delegate to it instead of recursing.
  real_average_values <- .average_values
  testthat::local_mocked_bindings(
    .average_values = function(...) {
      cli::cli_warn("Something happened while averaging.",
                    class = "efa_test_average_warning")
      real_average_values(...)
    }
  )

  expect_warning(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = c("PAF", "ML"), type = "EFAtools", rotation = "promax",
                start_method = "psych", show_progress = FALSE),
    class = "efa_test_average_warning"
  )
})

test_that("an impossible N is rejected at the argument, not inside the grid", {
  # efa_average() runs every grid cell inside try(), so an N that efa_fit() refuses is
  # rejected before the fits, with the same condition class efa_fit() uses. NA still means
  # "sample size unknown".
  expect_error(efa_average(test_models$baseline$cormat, n_factors = 3, N = 0,
                           show_progress = FALSE),
               class = "efa_invalid_argument")
})

test_that("the averaged variance table drops 'Prop Comm Var' for a single factor", {
  # With one factor the proportion of common variance is identically 1, so the row is
  # omitted and these matrices have two rows rather than three. User code indexing a row by
  # name depends on it, so the documented return says so and this pins it.
  # Two grid rows, so the averaged (list) form is returned rather than the
  # single-combination shortcut's plain efa_fit() object.
  res_1 <- efa_average(test_models$baseline$cormat, n_factors = 1, N = 500,
                       estimator = c("PAF", "ML"), type = "EFAtools",
                       rotation = "none", start_method = "psych",
                       show_progress = FALSE)
  for (stat in c("average", "sd", "min", "max", "range")) {
    expect_identical(rownames(res_1$vars_accounted[[stat]]),
                     c("SS loadings", "Prop Tot Var"))
  }
})

test_that("output class and dimensions are correct", {
  skip_if_not_slow()
  expect_s3_class(efa_def, "efa_average")
  expect_s3_class(efa_ml, "efa_average")
  expect_s3_class(efa_uls, "efa_average")
  expect_s3_class(efa_all, "efa_average")
  expect_s3_class(efa_all_oblq, "efa_average")
  expect_s3_class(efa_all_orth, "efa_average")
  expect_s3_class(efa_all_none, "efa_average")
  expect_s3_class(efa_all_md, "efa_average")
  expect_s3_class(efa_all_tm, "efa_average")
  expect_s3_class(efa_raw, "efa_average")
  expect_s3_class(efa_raw_p, "efa_average")

  # the old class string is kept alongside the new one, so `inherits(x, "EFA_AVERAGE")`
  # in existing code still resolves
  expect_identical(class(efa_def), c("efa_average", "EFA_AVERAGE"))

  expect_s3_class(efa_def$loadings$average, "LOADINGS")
  expect_s3_class(efa_ml$loadings$average, "LOADINGS")
  expect_s3_class(efa_uls$loadings$average, "LOADINGS")
  expect_s3_class(efa_all$loadings$average, "LOADINGS")
  expect_s3_class(efa_all_oblq$loadings$average, "LOADINGS")
  expect_s3_class(efa_all_orth$loadings$average, "LOADINGS")
  expect_s3_class(efa_all_none$loadings$average, "LOADINGS")
  expect_s3_class(efa_all_md$loadings$average, "LOADINGS")
  expect_s3_class(efa_all_tm$loadings$average, "LOADINGS")
  expect_s3_class(efa_raw$loadings$average, "LOADINGS")
  expect_s3_class(efa_raw_p$loadings$average, "LOADINGS")

  expect_named(efa_def, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_ml, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_uls, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_all, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_all_oblq, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_all_orth, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_all_none, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_all_md, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_all_tm, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_raw, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
  expect_named(efa_raw_p, c("orig_R", "h2", "loadings", "Phi", "ind_fac_corres",
                          "vars_accounted", "fit_indices", "implementations_grid",
                          "efa_list", "settings"))
})

test_that("settings are returned correctly", {
  skip_if_not_slow()
  expect_named(efa_def$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                   "init_comm", "criterion", "criterion_type",
                                   "abs_eigen", "varimax_type", "normalize",
                                   "k_promax", "k_simplimax", "P_type",
                                   "precision", "start_method", "use",
                                   "cor_method", "max_iter", "averaging",
                                   "trim", "salience_threshold", "seed"))
  expect_named(efa_ml$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                  "init_comm", "criterion", "criterion_type",
                                  "abs_eigen", "varimax_type", "normalize",
                                  "k_promax", "k_simplimax", "P_type",
                                  "precision", "start_method", "use",
                                  "cor_method", "max_iter", "averaging",
                                  "trim", "salience_threshold", "seed"))
  expect_named(efa_uls$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                   "init_comm", "criterion", "criterion_type",
                                   "abs_eigen", "varimax_type", "normalize",
                                   "k_promax", "k_simplimax", "P_type",
                                   "precision", "start_method", "use",
                                   "cor_method", "max_iter", "averaging",
                                   "trim", "salience_threshold", "seed"))
  expect_named(efa_all$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                   "init_comm", "criterion", "criterion_type",
                                   "abs_eigen", "varimax_type", "normalize",
                                   "k_promax", "k_simplimax", "P_type",
                                   "precision", "start_method", "use",
                                   "cor_method", "max_iter", "averaging",
                                   "trim", "salience_threshold", "seed"))
  expect_named(efa_all_oblq$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                        "init_comm", "criterion", "criterion_type",
                                        "abs_eigen", "varimax_type", "normalize",
                                        "k_promax", "k_simplimax", "P_type",
                                        "precision", "start_method", "use",
                                        "cor_method", "max_iter", "averaging",
                                        "trim", "salience_threshold", "seed"))
  expect_named(efa_all_orth$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                        "init_comm", "criterion", "criterion_type",
                                        "abs_eigen", "varimax_type", "normalize",
                                        "k_promax", "k_simplimax", "P_type",
                                        "precision", "start_method", "use",
                                        "cor_method", "max_iter", "averaging",
                                        "trim", "salience_threshold", "seed"))
  expect_named(efa_all_none$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                        "init_comm", "criterion", "criterion_type",
                                        "abs_eigen", "varimax_type", "normalize",
                                        "k_promax", "k_simplimax", "P_type",
                                        "precision", "start_method", "use",
                                        "cor_method", "max_iter", "averaging",
                                        "trim", "salience_threshold", "seed"))
  expect_named(efa_all_md$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                      "init_comm", "criterion", "criterion_type",
                                      "abs_eigen", "varimax_type", "normalize",
                                      "k_promax", "k_simplimax", "P_type",
                                      "precision", "start_method", "use",
                                      "cor_method", "max_iter", "averaging",
                                      "trim", "salience_threshold", "seed"))
  expect_named(efa_all_tm$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                      "init_comm", "criterion", "criterion_type",
                                      "abs_eigen", "varimax_type", "normalize",
                                      "k_promax", "k_simplimax", "P_type",
                                      "precision", "start_method", "use",
                                      "cor_method", "max_iter", "averaging",
                                      "trim", "salience_threshold", "seed"))
  expect_named(efa_raw$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                   "init_comm", "criterion", "criterion_type",
                                   "abs_eigen", "varimax_type", "normalize",
                                   "k_promax", "k_simplimax", "P_type",
                                   "precision", "start_method", "use",
                                   "cor_method", "max_iter", "averaging",
                                   "trim", "salience_threshold", "seed"))
  expect_named(efa_raw_p$settings, c("estimator", "method", "rotation", "type", "n_factors", "N",
                                     "init_comm", "criterion", "criterion_type",
                                     "abs_eigen", "varimax_type", "normalize",
                                     "k_promax", "k_simplimax", "P_type",
                                     "precision", "start_method", "use",
                                     "cor_method", "max_iter", "averaging",
                                     "trim", "salience_threshold", "seed"))


  # the seed is part of the record, so a saved object says how its grid was seeded
  expect_null(efa_def$settings$seed)
  expect_equal(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = c("PAF", "ML"), rotation = "none", init_comm = "smc",
                criterion_type = "sum", start_method = "psych", show_progress = FALSE,
                seed = 11)$settings$seed,
    11)

  expect_equal(efa_def$settings$estimator, "PAF")
  expect_equal(efa_ml$settings$estimator, "ML")
  expect_equal(efa_uls$settings$estimator, "ULS")
  expect_equal(efa_all$settings$estimator, c("PAF", "ML", "ULS"))
  expect_equal(efa_all_oblq$settings$estimator, c("PAF", "ML", "ULS"))
  expect_equal(efa_all_orth$settings$estimator, c("PAF", "ML", "ULS"))
  expect_equal(efa_all_none$settings$estimator, c("PAF", "ML", "ULS"))
  expect_equal(efa_all_md$settings$estimator, c("PAF", "ML", "ULS"))
  expect_equal(efa_all_tm$settings$estimator, c("PAF", "ML", "ULS"))
  expect_equal(efa_raw$settings$estimator, "PAF")
  expect_equal(efa_raw_p$settings$estimator, "PAF")

  expect_equal(efa_def$settings$rotation, "promax")
  expect_equal(efa_ml$settings$rotation, "promax")
  expect_equal(efa_uls$settings$rotation, "promax")
  expect_equal(efa_all$settings$rotation, "promax")
  expect_equal(efa_all_oblq$settings$rotation, "oblique")
  expect_equal(efa_all_orth$settings$rotation, "orthogonal")
  expect_equal(efa_all_none$settings$rotation, "none")
  expect_equal(efa_all_md$settings$rotation, "oblique")
  expect_equal(efa_all_tm$settings$rotation, "oblique")
  expect_equal(efa_raw$settings$rotation, "none")
  expect_equal(efa_raw_p$settings$rotation, "promax")

  expect_equal(efa_def$settings$type, "none")
  expect_equal(efa_ml$settings$type, "none")
  expect_equal(efa_uls$settings$type, "none")
  expect_equal(efa_all$settings$type, c("none", "EFAtools", "psych", "SPSS"))
  expect_equal(efa_all_oblq$settings$type, c("none", "EFAtools", "psych", "SPSS"))
  expect_equal(efa_all_orth$settings$type, c("none", "EFAtools", "psych", "SPSS"))
  expect_equal(efa_all_none$settings$type, c("none", "EFAtools", "psych", "SPSS"))
  expect_equal(efa_all_md$settings$type, c("none", "EFAtools", "psych", "SPSS"))
  expect_equal(efa_all_tm$settings$type, c("none", "EFAtools", "psych", "SPSS"))
  expect_equal(efa_raw$settings$type, "none")
  expect_equal(efa_raw_p$settings$type, "none")

  expect_equal(efa_def$settings$n_factors, 3)
  expect_equal(efa_ml$settings$n_factors, 3)
  expect_equal(efa_uls$settings$n_factors, 3)
  expect_equal(efa_all$settings$n_factors, 3)
  expect_equal(efa_all_oblq$settings$n_factors, 3)
  expect_equal(efa_all_orth$settings$n_factors, 3)
  expect_equal(efa_all_none$settings$n_factors, 3)
  expect_equal(efa_all_md$settings$n_factors, 3)
  expect_equal(efa_all_tm$settings$n_factors, 3)
  expect_equal(efa_raw$settings$n_factors, 1)
  expect_equal(efa_raw_p$settings$n_factors, 2)

  expect_equal(efa_def$settings$N, 500)
  expect_equal(efa_ml$settings$N, 500)
  expect_equal(efa_uls$settings$N, 500)
  expect_equal(efa_all$settings$N, 500)
  expect_equal(efa_all_oblq$settings$N, 500)
  expect_equal(efa_all_orth$settings$N, 500)
  expect_equal(efa_all_none$settings$N, 500)
  expect_equal(efa_all_md$settings$N, 500)
  expect_equal(efa_all_tm$settings$N, 500)
  expect_equal(efa_raw$settings$N, 810)
  expect_equal(efa_raw_p$settings$N, 810)

  expect_equal(efa_def$settings$init_comm, c("smc", "mac", "unity"))
  expect_equal(efa_ml$settings$init_comm, c("smc", "mac", "unity"))
  expect_equal(efa_uls$settings$init_comm, c("smc", "mac", "unity"))
  expect_equal(efa_all$settings$init_comm, "smc")
  expect_equal(efa_all_oblq$settings$init_comm, "smc")
  expect_equal(efa_all_orth$settings$init_comm, "smc")
  expect_equal(efa_all_none$settings$init_comm, c("smc", "mac", "unity"))
  expect_equal(efa_all_md$settings$init_comm, c("smc", "mac", "unity"))
  expect_equal(efa_all_tm$settings$init_comm, "smc")
  expect_equal(efa_raw$settings$init_comm, c("smc", "mac", "unity"))
  expect_equal(efa_raw_p$settings$init_comm, c("smc", "mac", "unity"))

  expect_equal(efa_def$settings$criterion, 0.001)
  expect_equal(efa_ml$settings$criterion, 0.001)
  expect_equal(efa_uls$settings$criterion, 0.001)
  expect_equal(efa_all$settings$criterion, 0.001)
  expect_equal(efa_all_oblq$settings$criterion, 0.001)
  expect_equal(efa_all_orth$settings$criterion, 0.001)
  expect_equal(efa_all_none$settings$criterion, 0.001)
  expect_equal(efa_all_md$settings$criterion, 0.001)
  expect_equal(efa_all_tm$settings$criterion, 0.001)
  expect_equal(efa_raw$settings$criterion, 0.001)
  expect_equal(efa_raw_p$settings$criterion, 0.001)

  expect_equal(efa_def$settings$criterion_type, c("sum", "max_individual"))
  expect_equal(efa_ml$settings$criterion_type, c("sum", "max_individual"))
  expect_equal(efa_uls$settings$criterion_type, c("sum", "max_individual"))
  expect_equal(efa_all$settings$criterion_type, "sum")
  expect_equal(efa_all_oblq$settings$criterion_type, "sum")
  expect_equal(efa_all_orth$settings$criterion_type, "sum")
  expect_equal(efa_all_none$settings$criterion_type, c("sum", "max_individual"))
  expect_equal(efa_all_md$settings$criterion_type, c("sum", "max_individual"))
  expect_equal(efa_all_tm$settings$criterion_type, "sum")
  expect_equal(efa_raw$settings$criterion_type, c("sum", "max_individual"))
  expect_equal(efa_raw_p$settings$criterion_type, c("sum", "max_individual"))

  expect_equal(efa_def$settings$abs_eigen, TRUE)
  expect_equal(efa_ml$settings$abs_eigen, TRUE)
  expect_equal(efa_uls$settings$abs_eigen, TRUE)
  expect_equal(efa_all$settings$abs_eigen, TRUE)
  expect_equal(efa_all_oblq$settings$abs_eigen, TRUE)
  expect_equal(efa_all_orth$settings$abs_eigen, TRUE)
  expect_equal(efa_all_none$settings$abs_eigen, TRUE)
  expect_equal(efa_all_md$settings$abs_eigen, TRUE)
  expect_equal(efa_all_tm$settings$abs_eigen, TRUE)
  expect_equal(efa_raw$settings$abs_eigen, TRUE)
  expect_equal(efa_raw_p$settings$abs_eigen, TRUE)

  expect_equal(efa_def$settings$varimax_type, c("svd", "kaiser"))
  expect_equal(efa_ml$settings$varimax_type, c("svd", "kaiser"))
  expect_equal(efa_uls$settings$varimax_type, c("svd", "kaiser"))
  expect_equal(efa_all$settings$varimax_type, "svd")
  expect_equal(efa_all_oblq$settings$varimax_type, "svd")
  expect_equal(efa_all_orth$settings$varimax_type, "svd")
  expect_equal(efa_all_none$settings$varimax_type, c("svd", "kaiser"))
  expect_equal(efa_all_md$settings$varimax_type, c("svd", "kaiser"))
  expect_equal(efa_all_tm$settings$varimax_type, "svd")
  expect_equal(efa_raw$settings$varimax_type, c("svd", "kaiser"))
  expect_equal(efa_raw_p$settings$varimax_type, c("svd", "kaiser"))

  expect_equal(efa_def$settings$normalize, TRUE)
  expect_equal(efa_ml$settings$normalize, TRUE)
  expect_equal(efa_uls$settings$normalize, TRUE)
  expect_equal(efa_all$settings$normalize, TRUE)
  expect_equal(efa_all_oblq$settings$normalize, TRUE)
  expect_equal(efa_all_orth$settings$normalize, TRUE)
  expect_equal(efa_all_none$settings$normalize, TRUE)
  expect_equal(efa_all_md$settings$normalize, TRUE)
  expect_equal(efa_all_tm$settings$normalize, TRUE)
  expect_equal(efa_raw$settings$normalize, TRUE)
  expect_equal(efa_raw_p$settings$normalize, TRUE)

  expect_equal(efa_def$settings$k_promax, 2:4)
  expect_equal(efa_ml$settings$k_promax, 2:4)
  expect_equal(efa_uls$settings$k_promax, 2:4)
  expect_equal(efa_all$settings$k_promax, 4)
  expect_equal(efa_all_oblq$settings$k_promax, 4)
  expect_equal(efa_all_orth$settings$k_promax, 4)
  expect_equal(efa_all_none$settings$k_promax, 2:4)
  expect_equal(efa_all_md$settings$k_promax, 2:4)
  expect_equal(efa_all_tm$settings$k_promax, 4)
  expect_equal(efa_raw$settings$k_promax, 2:4)
  expect_equal(efa_raw_p$settings$k_promax, 2:4)

  expect_equal(efa_def$settings$k_simplimax, 18)
  expect_equal(efa_ml$settings$k_simplimax, 18)
  expect_equal(efa_uls$settings$k_simplimax, 18)
  expect_equal(efa_all$settings$k_simplimax, 18)
  expect_equal(efa_all_oblq$settings$k_simplimax, 18)
  expect_equal(efa_all_orth$settings$k_simplimax, 18)
  expect_equal(efa_all_none$settings$k_simplimax, 18)
  expect_equal(efa_all_md$settings$k_simplimax, 18)
  expect_equal(efa_all_tm$settings$k_simplimax, 18)
  expect_equal(efa_raw$settings$k_simplimax, 8)
  expect_equal(efa_raw_p$settings$k_simplimax, 8)

  expect_equal(efa_def$settings$P_type, c("norm", "unnorm"))
  expect_equal(efa_ml$settings$P_type, c("norm", "unnorm"))
  expect_equal(efa_uls$settings$P_type, c("norm", "unnorm"))
  expect_equal(efa_all$settings$P_type, "norm")
  expect_equal(efa_all_oblq$settings$P_type, "norm")
  expect_equal(efa_all_orth$settings$P_type, "norm")
  expect_equal(efa_all_none$settings$P_type, c("norm", "unnorm"))
  expect_equal(efa_all_md$settings$P_type, c("norm", "unnorm"))
  expect_equal(efa_all_tm$settings$P_type, "norm")
  expect_equal(efa_raw$settings$P_type, c("norm", "unnorm"))
  expect_equal(efa_raw_p$settings$P_type, c("norm", "unnorm"))

  expect_equal(efa_def$settings$precision, 1e-5)
  expect_equal(efa_ml$settings$precision, 1e-5)
  expect_equal(efa_uls$settings$precision, 1e-5)
  expect_equal(efa_all$settings$precision, 1e-5)
  expect_equal(efa_all_oblq$settings$precision, 1e-5)
  expect_equal(efa_all_orth$settings$precision, 1e-5)
  expect_equal(efa_all_none$settings$precision, 1e-5)
  expect_equal(efa_all_md$settings$precision, 1e-5)
  expect_equal(efa_all_tm$settings$precision, 1e-5)
  expect_equal(efa_raw$settings$precision, 1e-5)
  expect_equal(efa_raw_p$settings$precision, 1e-5)

  expect_equal(efa_def$settings$start_method, c("psych", "factanal"))
  expect_equal(efa_ml$settings$start_method, c("psych", "factanal"))
  expect_equal(efa_uls$settings$start_method, c("psych", "factanal"))
  expect_equal(efa_all$settings$start_method, "psych")
  expect_equal(efa_all_oblq$settings$start_method, "psych")
  expect_equal(efa_all_orth$settings$start_method, "psych")
  expect_equal(efa_all_none$settings$start_method, c("psych", "factanal"))
  expect_equal(efa_all_md$settings$start_method, c("psych", "factanal"))
  expect_equal(efa_all_tm$settings$start_method, "psych")
  expect_equal(efa_raw$settings$start_method, c("psych", "factanal"))
  expect_equal(efa_raw_p$settings$start_method, c("psych", "factanal"))

  expect_equal(efa_def$settings$use, "pairwise.complete.obs")
  expect_equal(efa_ml$settings$use, "pairwise.complete.obs")
  expect_equal(efa_uls$settings$use, "pairwise.complete.obs")
  expect_equal(efa_all$settings$use, "pairwise.complete.obs")
  expect_equal(efa_all_oblq$settings$use, "pairwise.complete.obs")
  expect_equal(efa_all_orth$settings$use, "pairwise.complete.obs")
  expect_equal(efa_all_none$settings$use, "pairwise.complete.obs")
  expect_equal(efa_all_md$settings$use, "pairwise.complete.obs")
  expect_equal(efa_all_tm$settings$use, "pairwise.complete.obs")
  expect_equal(efa_raw$settings$use, "pairwise.complete.obs")
  expect_equal(efa_raw_p$settings$use, "pairwise.complete.obs")

  expect_equal(efa_def$settings$cor_method, "pearson")
  expect_equal(efa_ml$settings$cor_method, "pearson")
  expect_equal(efa_uls$settings$cor_method, "pearson")
  expect_equal(efa_all$settings$cor_method, "pearson")
  expect_equal(efa_all_oblq$settings$cor_method, "pearson")
  expect_equal(efa_all_orth$settings$cor_method, "pearson")
  expect_equal(efa_all_none$settings$cor_method, "pearson")
  expect_equal(efa_all_md$settings$cor_method, "pearson")
  expect_equal(efa_all_tm$settings$cor_method, "pearson")
  expect_equal(efa_raw$settings$cor_method, "pearson")
  expect_equal(efa_raw_p$settings$cor_method, "pearson")

  expect_equal(efa_def$settings$max_iter, 10000)
  expect_equal(efa_ml$settings$max_iter, 10000)
  expect_equal(efa_uls$settings$max_iter, 10000)
  expect_equal(efa_all$settings$max_iter, 10000)
  expect_equal(efa_all_oblq$settings$max_iter, 10000)
  expect_equal(efa_all_orth$settings$max_iter, 10000)
  expect_equal(efa_all_none$settings$max_iter, 10000)
  expect_equal(efa_all_md$settings$max_iter, 10000)
  expect_equal(efa_all_tm$settings$max_iter, 10000)
  expect_equal(efa_raw$settings$max_iter, 10000)
  expect_equal(efa_raw_p$settings$max_iter, 10000)

  expect_equal(efa_def$settings$averaging, "mean")
  expect_equal(efa_ml$settings$averaging, "mean")
  expect_equal(efa_uls$settings$averaging, "mean")
  expect_equal(efa_all$settings$averaging, "mean")
  expect_equal(efa_all_oblq$settings$averaging, "mean")
  expect_equal(efa_all_orth$settings$averaging, "mean")
  expect_equal(efa_all_none$settings$averaging, "mean")
  expect_equal(efa_all_md$settings$averaging, "median")
  expect_equal(efa_all_tm$settings$averaging, "mean")
  expect_equal(efa_raw$settings$averaging, "mean")
  expect_equal(efa_raw_p$settings$averaging, "mean")

  expect_equal(efa_def$settings$trim, 0)
  expect_equal(efa_ml$settings$trim, 0)
  expect_equal(efa_uls$settings$trim, 0)
  expect_equal(efa_all$settings$trim, 0)
  expect_equal(efa_all_oblq$settings$trim, 0)
  expect_equal(efa_all_orth$settings$trim, 0)
  expect_equal(efa_all_none$settings$trim, 0)
  expect_equal(efa_all_md$settings$trim, 0)
  expect_equal(efa_all_tm$settings$trim, 0.2)
  expect_equal(efa_raw$settings$trim, 0)
  expect_equal(efa_raw_p$settings$trim, 0)

  expect_equal(efa_def$settings$salience_threshold, 0.3)
  expect_equal(efa_ml$settings$salience_threshold, 0.3)
  expect_equal(efa_uls$settings$salience_threshold, 0.3)
  expect_equal(efa_all$settings$salience_threshold, 0.2)
  expect_equal(efa_all_oblq$settings$salience_threshold, 0.3)
  expect_equal(efa_all_orth$settings$salience_threshold, 0.3)
  expect_equal(efa_all_none$settings$salience_threshold, 0.3)
  expect_equal(efa_all_md$settings$salience_threshold, 0.3)
  expect_equal(efa_all_tm$settings$salience_threshold, 0.3)
  expect_equal(efa_raw$settings$salience_threshold, 0.3)
  expect_equal(efa_raw_p$settings$salience_threshold, 0.3)


})


test_that("errors are thrown correctly", {
  skip_if_not_slow()
  expect_error(efa_average(1:5, show_progress = FALSE), class = "efa_input_not_matrix")
  # Extracting two factors from the unidimensional GRiPS overshoots, and psych's
  # 50-iteration cap now stops that solution short of convergence, so it is
  # excluded with a warning; suppress that incidental warning to assert the target
  # condition (as the n_factors = 1 cases below already do).
  # Raw data give no message that the correlations are computed (as in efa_fit()).
  expect_no_message(suppressWarnings(
    efa_average(GRiPS_raw, n_factors = 2, estimator = "PAF", type = c("EFAtools", "psych"), show_progress = FALSE),
    classes = "efa_avg_excluded_solutions"),
                 class = "efa_cor_from_data")
  expect_warning(suppressWarnings(
    efa_average(GRiPS_raw, n_factors = 2, estimator = "PAF", type = c("EFAtools", "psych"),
                N = 20, show_progress = FALSE),
    classes = "efa_avg_excluded_solutions"),
                 class = "efa_n_from_data")
  expect_error(efa_average(sing_raw, n_factors = 1, show_progress = FALSE),
               class = "efa_cor_singular")
  expect_error(efa_average(sing_cor, N = sing_N, n_factors = 1, show_progress = FALSE),
               class = "efa_cor_singular")
  expect_error(efa_average(matrix(rnorm(30), ncol = 3), n_factors = 2, show_progress = FALSE),
               class = "efa_underidentified")
  expect_warning(suppressWarnings(efa_average(matrix(rnorm(30), ncol = 3), n_factors = 1,
                             estimator = "PAF", type = c("EFAtools", "psych"), show_progress = FALSE),
                             class = c("efa_avg_excluded_solutions")),
                 class = "efa_just_identified")
  expect_warning(suppressWarnings(efa_average(cor_nposdef, n_factors = 1, N = 10, estimator = "PAF",
                     type = c("EFAtools", "psych"), show_progress = FALSE), classes = c("efa_just_identified", "efa_avg_excluded_solutions")), class = "efa_cor_smoothed")
  expect_message(efa_average(GRiPS_raw, n_factors = 1, estimator = "PAF", type = c("EFAtools", "psych"),
                             rotation = "promax", show_progress = FALSE),
                 class = "efa_avg_single_factor_rotation")
  expect_warning(efa_average(GRiPS_raw, n_factors = 1, estimator = "PAF", type = c("EFAtools"),
                             rotation = "none", show_progress = FALSE),
                 class = "efa_avg_single_combination")
})

test_that("a named type brings its tuning into the grid, but not its factor ordering", {
  # The solutions are realigned to a common target before averaging, so a per-fit factor
  # order would not survive into the averaged result; every row is therefore fitted
  # eigenvalue-ordered even under a named `type`. That is user-visible, because the
  # individual fits are returned, so it is documented and pinned here.
  avg <- suppressWarnings(efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                                      estimator = c("PAF", "ML"), rotation = "promax",
                                      type = "SPSS", show_progress = FALSE))
  order_types <- vapply(avg$efa_list, function(f) f$settings$order_type, character(1))
  expect_true(all(order_types == "eigen"))

  # ... and on the single-row path, where that fit *is* the return value, the recorded
  # settings are the concrete arguments it ran under rather than the type that supplied
  # them: the SPSS iteration cap, but type "none" and the grid's eigenvalue ordering.
  single <- suppressWarnings(efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                                         estimator = "PAF", rotation = "promax",
                                         type = "SPSS", show_progress = FALSE))
  expect_s3_class(single, "efa")
  expect_identical(single$settings$type, "none")
  expect_identical(single$settings$order_type, "eigen")
  expect_equal(single$settings$max_iter, 25)
})

test_that("the single-combination shortcut still records the seed", {
  single <- function(seed) suppressMessages(suppressWarnings(
    efa_average(GRiPS_raw, n_factors = 1, estimator = "PAF", type = "EFAtools",
                rotation = "none", show_progress = FALSE, seed = seed)))

  # the shortcut returns an efa_fit() object rather than an efa_average one, but the
  # run was still governed by `seed`, so the record must say so
  expect_equal(single(11)$settings$seed, 11)
  # and the field stays in the schema when no seed was supplied
  s <- single(NULL)$settings
  expect_true("seed" %in% names(s))
  expect_null(s$seed)
})

test_that("the grid progress bar declares exactly the steps it signals", {
  # progressr is inert in a non-interactive session and the other tests use
  # show_progress = FALSE, so the progress bar is only tested here. The bar gets one tick
  # for each EFA; more ticks than declared steps make with_progress() warn.
  withr::local_options(progressr.enable = TRUE)
  expect_no_warning(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = c("PAF", "ULS", "ML"), type = "EFAtools",
                start_method = "psych"))
})

test_that("the Model Fit block reports a smaller n for the chi-square-based indices", {
  local_reproducible_output()
  set.seed(42)
  res <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                     estimator = c("PAF", "ML"), type = "EFAtools",
                     rotation = "promax", start_method = "psych",
                     show_progress = FALSE)

  # Both solutions have a chi-square, so no count is shown.
  out <- paste(cli::ansi_strip(format(res)), collapse = " ")
  expect_no_match(out, "chi-square-based indices are available", fixed = TRUE)

  # A solution without a chi-square (e.g., a model-implied matrix that is not positive
  # definite) is reported.
  res$implementations_grid$chisq[1] <- NA
  out <- paste(cli::ansi_strip(format(res)), collapse = " ")
  expect_match(out, "The chi-square-based indices are available for 1 of the 2 averaged solutions.",
               fixed = TRUE)
})

test_that("the Model Fit block names the aggregation it reports", {
  # The sentence introducing the block must agree with the M / Md header below it.
  local_reproducible_output()
  set.seed(42)
  args <- list(test_models$baseline$cormat, n_factors = 3, N = 500,
               estimator = c("PAF", "ML"), type = "EFAtools", rotation = "promax",
               start_method = "psych", show_progress = FALSE)

  mn <- paste(cli::ansi_strip(format(do.call(efa_average, args))), collapse = " ")
  expect_match(mn, "the mean of the fit indices of the solutions", fixed = TRUE)
  expect_match(mn, "Averaging method: mean.", fixed = TRUE)

  md <- paste(cli::ansi_strip(format(do.call(efa_average, c(args, averaging = "median")))),
              collapse = " ")
  expect_match(md, "the median of the fit indices of the solutions", fixed = TRUE)

  tm <- paste(cli::ansi_strip(format(do.call(efa_average, c(args, trim = 0.2)))),
              collapse = " ")
  expect_match(tm, "Averaging method: mean (trim = 0.2).", fixed = TRUE)
})

test_that("a trim that the median cannot use is flagged", {
  # trim only reaches mean(), so a non-zero trim under averaging = "median" changes
  # nothing; it must not be accepted silently. The message is raised during argument
  # checking, before any EFA is fitted, so this needs no grid.
  expect_message(
    suppressWarnings(efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                                 estimator = "PAF", type = "EFAtools", rotation = "none",
                                 averaging = "median", trim = 0.2,
                                 show_progress = FALSE)),
    class = "efa_avg_trim_ignored"
  )
  # ... and not raised when the trim is actually used.
  expect_no_message(
    suppressWarnings(efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                                 estimator = "PAF", type = "EFAtools", rotation = "none",
                                 averaging = "mean", trim = 0.2,
                                 show_progress = FALSE)),
    class = "efa_avg_trim_ignored"
  )
})

test_that("an averaging grid without converged solutions returns an empty (NA) result", {
  skip_if_not_slow()
  # When every solution fails (here all runs hit max_iter and do not converge),
  # the averaged result is NA rather than an error or an average over an empty set.
  res <- suppressWarnings(efa_average(test_models$baseline$cormat, n_factors = 3,
                                      N = 500, max_iter = 1, estimator = "PAF",
                                      type = "none", rotation = "none",
                                      show_progress = FALSE))
  expect_s3_class(res, "efa_average")
  expect_true(all((res$implementations_grid$converged != 0) %in% TRUE))
  expect_true(all(is.na(res$h2)))
  expect_true(all(is.na(res$loadings)))
})

test_that("an all-Heywood averaging grid returns an empty (NA) result", {
  skip_if_not_slow()
  # A 3-variable matrix whose single-factor solution implies a communality > 1, so
  # every fitted solution is a Heywood case and is excluded; with nothing left to
  # average, the communalities and loadings come back as NA rather than an error.
  m <- matrix(c(1, .8, .8,  .8, 1, .5,  .8, .5, 1), 3, 3)
  res <- suppressWarnings(efa_average(m, n_factors = 1, N = 200, estimator = "PAF",
                                      type = "none", rotation = "none",
                                      show_progress = FALSE))
  expect_s3_class(res, "efa_average")
  expect_true(all(res$implementations_grid$heywood))
  expect_true(all(is.na(res$h2)))
  expect_true(all(is.na(res$loadings)))
})

test_that("print output is stable", {
  skip_if_not_slow()
  skip_on_cran()
  local_reproducible_output()

  # default view (oblique -> Phi section, average + range)
  expect_snapshot(print(efa_def, plot = FALSE), transform = scrub_num_counts)

  # all statistics, no Phi (orthogonal-free rotation = "none")
  expect_snapshot(print(efa_all_none, stat = c("average", "sd", "min", "max"),
                        plot = FALSE), transform = scrub_num_counts)

  # median averaging (Md / Median labels)
  expect_snapshot(print(efa_all_md, plot = FALSE), transform = scrub_num_counts)
})

test_that("format.efa_average is the source of truth", {
  skip_on_cran()
  skip_if_not_slow()
  local_reproducible_output()

  # print() is exactly cat(format(x), sep = "\n") (with plot = FALSE, the default, so
  # nothing is drawn), so the two agree line for line.
  expect_identical(utils::capture.output(print(efa_def)), format(efa_def))
})

test_that("plot returns a ggplot", {
  skip_on_cran()
  skip_if_not_slow()
  expect_s3_class(plot(efa_def), "ggplot")
})

test_that("the average-loading plot is visually stable", {
  skip_if_not_installed("vdiffr")

  # A literal fixture: plot.efa_average() reads only the average/min/max loading
  # matrices and the two settings below, so hand-chosen values keep the baseline
  # deterministic (the fitted fixtures above are grids of many EFAs).
  L <- matrix(c( 0.82, -0.11,
                 0.45,  0.60,
                -0.30,  0.71,
                 0.04, -0.05),
              nrow = 4, byrow = TRUE,
              dimnames = list(paste0("V", 1:4), c("F1", "F2")))
  avg <- structure(
    list(loadings = list(average = L, min = L - 0.08, max = L + 0.12),
         settings = list(averaging = "mean", salience_threshold = 0.2)),
    class = "efa_average")

  # the axis title, the caption naming the four marks, and the marks themselves
  vdiffr::expect_doppelganger("efa_average loading plot", plot(avg))
})

test_that("a solution whose rotation did not converge is excluded", {
  # The rotation warning of each fit is muffled in the grid, so it is recorded instead.
  real_fit_row <- .avg_fit_row
  testthat::local_mocked_bindings(
    .avg_fit_row = function(row, ...) {
      if (row$estimator == "ML") {
        cli::cli_warn("Not converged.", class = "efa_rotation_no_convergence")
      }
      real_fit_row(row, ...)
    }
  )
  expect_warning(
    res <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = c("PAF", "ML"), type = "EFAtools", rotation = "promax",
                start_method = "psych", show_progress = FALSE),
    class = "efa_avg_excluded_solutions")
  grid <- res$implementations_grid
  expect_identical(grid$rot_converged, c(TRUE, FALSE))
  expect_identical(grid$admissible, c(TRUE, FALSE))
  expect_true(is.na(grid$chisq[2]))
  # Only the PAF solution is averaged.
  expect_equal(unclass(res$loadings$average),
               unclass(res$efa_list[[1]]$rot_loadings), ignore_attr = TRUE)
})

test_that("the shorthand rotations exclude the bifactor rotations, and a mix warns", {
  grid <- .build_avg_grid("ML", "EFAtools", "oblique", NA, NA, NA, NA, NA, "psych",
                          4, TRUE, "norm", 1e-5, "kaiser", 18)
  expect_false("bifactorQ" %in% grid$rotation)
  grid <- .build_avg_grid("ML", "EFAtools", "orthogonal", NA, NA, NA, NA, NA, "psych",
                          4, TRUE, "norm", 1e-5, "kaiser", 18)
  expect_false("bifactorT" %in% grid$rotation)

  expect_warning(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500, estimator = "ML",
                rotation = c("oblimin", "bifactorQ"), type = "EFAtools",
                show_progress = FALSE, seed = 1),
    class = "efa_avg_bifactor_mixed")
  # No warning when the call aborts for mixed rotation kinds, or when one factor is not rotated.
  expect_no_warning(
    expect_error(
      efa_average(test_models$baseline$cormat, n_factors = 3, N = 500, estimator = "ML",
                  rotation = c("promax", "bifactorT"), show_progress = FALSE),
      class = "efa_rotation_mismatch"),
    class = "efa_avg_bifactor_mixed")
  expect_no_warning(suppressMessages(
    efa_average(test_models$baseline$cormat, n_factors = 1, N = 500,
                estimator = c("PAF", "ML"), type = "EFAtools", start_method = "psych",
                rotation = c("oblimin", "bifactorQ"), show_progress = FALSE)),
    class = "efa_avg_bifactor_mixed")
})

test_that("argument errors are not hidden in the grid", {
  # An invalid k_simplimax or k_promax is rejected before the fits.
  expect_error(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500, estimator = "ML",
                rotation = "simplimax", type = "EFAtools", k_simplimax = 0.5,
                show_progress = FALSE),
    class = "efa_invalid_argument")
  expect_error(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500, estimator = "ML",
                rotation = "promax", k_promax = c(4, 0), show_progress = FALSE),
    class = "efa_invalid_argument")
  # `se` is not taken as `seed`, and a bad seed is rejected up front
  expect_error(efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                           se = "np-boot"),
               class = "efa_se_unsupported")
  expect_error(efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                           seed = "a"),
               class = "efa_invalid_argument")

  # If every fit gives an error, efa_average() stops and shows the error. Braces in the
  # message would make cli fail with another condition class.
  testthat::local_mocked_bindings(
    .avg_fit_row = function(...) stop("Bad {setting}.\nSecond line.")
  )
  expect_error(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = c("ML", "ULS"), type = "EFAtools", start_method = "psych",
                show_progress = FALSE),
    class = "efa_avg_all_failed")
})

test_that("a fit that gave an error has no rotation convergence flag", {
  real_fit_row <- .avg_fit_row
  testthat::local_mocked_bindings(
    .avg_fit_row = function(row, ...) {
      if (row$estimator == "ML") stop("Failed.")
      real_fit_row(row, ...)
    }
  )
  # The warning carries the message; braces in it must not break cli.
  testthat::local_mocked_bindings(
    .avg_fit_row = function(row, ...) {
      if (row$estimator == "ML") stop("Failed {x}.")
      real_fit_row(row, ...)
    }
  )
  expect_warning(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = c("PAF", "ML"), type = "EFAtools", rotation = "promax",
                start_method = "psych", show_progress = FALSE),
    class = "efa_avg_excluded_solutions")
  testthat::local_mocked_bindings(
    .avg_fit_row = function(row, ...) {
      if (row$estimator == "ML") stop("Failed.")
      real_fit_row(row, ...)
    }
  )
  expect_warning(
    res <- efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                       estimator = c("PAF", "ML"), type = "EFAtools", rotation = "promax",
                       start_method = "psych", show_progress = FALSE),
    class = "efa_avg_excluded_solutions")
  grid <- res$implementations_grid
  expect_identical(grid$errors, c(FALSE, TRUE))
  expect_identical(grid$rot_converged, c(TRUE, NA))
  expect_identical(grid$error_m[2], "Failed.")
})

test_that("one factor with the default rotation gives no message", {
  expect_no_message(
    efa_average(test_models$baseline$cormat, n_factors = 1, N = 500,
                estimator = c("PAF", "ML"), type = "EFAtools", start_method = "psych",
                show_progress = FALSE))
})

test_that("a vector-valued precision is recycled across the grid", {
  skip_if_not_slow()
  # A vector precision is expanded into the grid; each EFA must receive its own
  # scalar value rather than the whole vector (which would fail every fit and
  # return an all-NA result).
  res <- suppressWarnings(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                estimator = "ML", rotation = "promax", type = "none",
                precision = c(1e-5, 1e-3), show_progress = FALSE))
  expect_s3_class(res, "efa_average")
  expect_setequal(unique(res$implementations_grid$precision), c(1e-5, 1e-3))
  expect_false(any(res$implementations_grid$errors))
  expect_false(all(is.na(res$loadings$average)))
  expect_true(all(is.finite(res$loadings$average)))
})

test_that("problematic solutions are summarised in a single warning", {
  skip_if_not_slow()
  # All runs hit max_iter and are excluded, so one summary warning is raised
  # rather than one per model.
  expect_warning(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                max_iter = 1, estimator = "PAF", type = "none", rotation = "none",
                show_progress = FALSE),
    class = "efa_avg_excluded_solutions"
  )
})

# The rates summary reads only the implementations_grid, so it can be tested without fits.
rates_text <- function(grid) {
  paste(cli::ansi_strip(cli::cli_format_method(.efa_emit_average_rates(grid))),
        collapse = " ")
}

test_that("the summary counts the averaged EFAs and gives one reason for each exclusion", {
  local_reproducible_output()
  # 2 errors, 2 estimations that did not converge, 3 Heywood cases (one of them also with a
  # rotation that did not converge), 1 rotation that did not converge, and 2 averaged EFAs,
  # one of them admissible.
  grid <- data.frame(
    errors        = c(rep(TRUE, 2), rep(FALSE, 8)),
    converged     = c(rep(NA, 2), rep(1, 2), rep(0, 6)),
    rot_converged = c(rep(NA, 4), FALSE, TRUE, TRUE, FALSE, TRUE, TRUE),
    heywood       = c(rep(NA, 4), rep(TRUE, 3), rep(FALSE, 3)),
    admissible    = c(rep(NA, 4), rep(FALSE, 5), TRUE)
  )

  out <- rates_text(grid)
  expect_match(out, "Averaged EFAs: 2 of 10.", fixed = TRUE)
  expect_match(out, "Admissible (at least two salient loadings on each factor): 1.", fixed = TRUE)
  expect_match(out, paste("Excluded: 2 errors, 2 estimations that did not converge,",
                          "3 Heywood cases, and 1 rotation that did not converge."),
               fixed = TRUE)
})

test_that("the summary covers grids without exclusions and without averaged EFAs", {
  local_reproducible_output()
  ok <- data.frame(errors = FALSE, converged = c(0, 0), heywood = FALSE,
                   admissible = c(TRUE, FALSE))
  expect_match(rates_text(ok), "All 2 EFAs were averaged.", fixed = TRUE)

  # A grid saved without `rot_converged` still works.
  none <- data.frame(errors = FALSE, converged = c(1, 1), heywood = NA, admissible = NA)
  out <- rates_text(none)
  expect_no_match(out, "NaN", fixed = TRUE)
  expect_match(out, "None of the 2 EFAs were averaged. Excluded: 2 estimations that did not converge.",
               fixed = TRUE)
})

test_that("printing a run in which no EFA converged reports no NaN rate", {
  skip_if_not_slow()
  local_reproducible_output()
  # Every run hits max_iter, so the Heywood and admissibility rates have an empty
  # denominator on the way through the public API.
  res <- suppressWarnings(
    efa_average(test_models$baseline$cormat, n_factors = 3, N = 500,
                max_iter = 1, estimator = "PAF", type = "none", rotation = "none",
                show_progress = FALSE))

  expect_no_match(paste(cli::ansi_strip(format(res)), collapse = " "), "NaN", fixed = TRUE)
})

test_that("printing does not plot by default", {
  expect_false(formals(getS3method("print", "efa_average"))$plot)
})

test_that("admissibility is reported as an outcome, not a varied setting", {
  skip_on_cran()
  skip_if_not_slow()
  local_reproducible_output()
  obj <- efa_def
  # Force mixed admissibility so the column would surface in the varied-settings
  # list if it were (incorrectly) treated as a setting.
  obj$implementations_grid$admissible[1] <- !obj$implementations_grid$admissible[1]
  out <- tolower(paste(cli::ansi_strip(utils::capture.output(print(obj, plot = FALSE))),
                       collapse = " "))
  # "admissible" appears only in the summary, never in the settings list.
  expect_equal(unname(lengths(gregexpr("admissible", out, fixed = TRUE))), 1L)
})

test_that("settings varied equally across the grid are still listed", {
  local_reproducible_output()
  # A grid whose settings columns each hold the same number of distinct values must
  # still report every varied setting. Every model is a Heywood case, so the report
  # stops after the summary and no averaged solution is needed.
  obj <- structure(list(
    settings = list(estimator = c("PAF", "ML"), rotation = c("promax", "oblimin"),
                    averaging = "mean", trim = 0),
    implementations_grid = data.frame(
      estimator  = c("PAF", "ML"),
      rotation   = c("promax", "oblimin"),
      errors     = FALSE,
      converged  = 0,
      heywood    = TRUE,
      admissible = FALSE
    )), class = "efa_average")

  out <- paste(cli::ansi_strip(format(obj)), collapse = " ")
  expect_match(out, "Varied settings: estimator and rotation.", fixed = TRUE)
})

test_that("averaged fit indices match the per-model grid means", {
  skip_if_not_slow()
  # efa_def uses the untrimmed mean, so each averaged index equals the column
  # mean over the included models (and the new residual indices are averaged too).
  fi <- efa_def$fit_indices
  grid <- efa_def$implementations_grid
  expect_equal(fi$average[fi$index == "caf"], mean(grid$caf, na.rm = TRUE))
  expect_equal(fi$average[fi$index == "srmr"], mean(grid$srmr, na.rm = TRUE))

  # df is constant across the averaged solutions, so its dispersion is zero: the
  # sd and range cells of the df row are 0 (average/min/max hold df itself).
  expect_equal(fi$sd[fi$index == "df"], 0)
  expect_equal(fi$range[fi$index == "df"], 0)
  expect_equal(fi$average[fi$index == "df"], fi$min[fi$index == "df"])
})

if (is_slow_test()) {
  rm(efa_def, efa_ml, efa_uls, efa_all, efa_all_oblq, efa_all_orth, efa_all_none,
     efa_all_md, efa_all_tm, efa_raw, efa_raw_p)
}



