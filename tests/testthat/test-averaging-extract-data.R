# Unit tests for .extract_data() (R/averaging.R), which stacks the per-run efa_fit()
# solutions of efa_average() into the loading/Phi/fit-index arrays the averaging step
# consumes. Covered across three fixtures: a clean run, one carrying a non-converged
# fit, and a rotated run.

efa_list <- list(efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                         rotation = "none"),
                 efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                         estimator = "ML", rotation = "none"),
                 efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                         estimator = "ULS", rotation = "none"),
                 suppressWarnings(efa_fit(test_models$baseline$cormat, n_factors = 3,
                                          n_obs = 500, rotation = "none",
                                          estimate_control = estimate_control(max_iter = 2))))


ext_a <- .extract_data(efa_list, test_models$baseline$cormat, 3, 4, "none", .3)

efa_list_er <- list(efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                            rotation = "none"),
                    efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                            estimator = "ML", rotation = "none"),
                    efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                            estimator = "ULS", rotation = "none"),
                    try(suppressWarnings(
                      efa_fit(test_models$baseline$cormat, n_factors = 15, n_obs = 500,
                              rotation = "none",
                              estimate_control = estimate_control(type = "psych"))),
                      silent = TRUE))

ext_er <- .extract_data(efa_list_er, test_models$baseline$cormat, 3, 4, "none", .3)

efa_list_rot <- list(efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                             rotation = "promax"),
                     efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                             estimator = "ML", rotation = "promax"),
                     efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                             estimator = "ULS", rotation = "promax"))

ext_rot <- .extract_data(efa_list_rot, test_models$baseline$cormat, 3, 3, "promax",
                         .3)

test_that(".extract_data works", {
  # ext_a: one non-converged fit, no rotation; ext_er: one fit that gave an error, no
  # rotation; ext_rot: no errors, promax rotation
  exts <- list(a = ext_a, er = ext_er, rot = ext_rot)
  m <- ncol(test_models$baseline$cormat)
  fit_cols <- c("chisq", "p_chi", "srmr", "rmsr", "tli", "ecvi")

  expect_identical(vapply(exts, typeof, ""), c(a = "list", er = "list", rot = "list"))
  expect_identical(lapply(exts, \(e) vapply(e$for_grid[fit_cols], typeof, "")),
                   rep(list(setNames(rep("double", 6), fit_cols)), 3) |>
                     setNames(names(exts)))

  # The fit indices of the first three fits are the same in every fixture. The fourth fit
  # of ext_a and ext_er (non-converged, or an error) contributes NA to every index.
  has_failed_fit <- c(a = TRUE, er = TRUE, rot = FALSE)
  for (nm in names(exts)) {
    ext <- exts[[nm]]
    fg <- ext$for_grid
    # NA for a fixture with a failed fourth fit, else NULL (c() then drops it)
    na <- if (has_failed_fit[[nm]]) NA
    expect_named(ext, c("L", "L_corres", "phi", "extract_phi", "h2",
                        "vars_accounted", "for_grid"), info = nm)
    expect_named(fg, c("errors", "error_m", "converged", "rot_converged", "heywood",
                       "admissible", "chisq", "p_chi", "caf", "cfi",
                       "rmsea", "aic", "bic", "srmr", "tli", "ecvi",
                       "rmsr"), info = nm)
    expect_equal(dim(ext$L), c(m, 3, 3), info = nm)
    expect_equal(dim(ext$L_corres), c(m, 3, 3), info = nm)
    expect_equal(dim(ext$vars_accounted), c(3, 3, 3), info = nm)

    expect_equal(fg$heywood, c(FALSE, FALSE, FALSE, na), info = nm)
    expect_equal(round(fg$caf, 2), c(0.5, 0.5, 0.5, na), info = nm)
    expect_equal(fg$cfi > .95, c(TRUE, TRUE, TRUE, na), info = nm)
    expect_equal(fg$rmsea < .05, c(TRUE, TRUE, TRUE, na), info = nm)
    expect_equal(sign(fg$aic), c(-1, -1, -1, na), info = nm)
    expect_equal(sign(fg$bic), c(-1, -1, -1, na), info = nm)
    expect_equal(vapply(fg[fit_cols], \(x) sum(is.na(x)), 1),
                 setNames(rep(sum(has_failed_fit[[nm]]), length(fit_cols)), fit_cols),
                 info = nm)
  }

  expect_equal(ext_a$phi, NA)
  expect_equal(ext_er$phi, NA)
  expect_equal(dim(ext_rot$phi), c(3, 3, 3))
  expect_equal(ext_a$extract_phi, FALSE)
  expect_equal(ext_er$extract_phi, FALSE)

  expect_equal(dim(ext_a$h2), c(4, m))
  expect_equal(dim(ext_er$h2), c(4, m))
  expect_equal(dim(ext_rot$h2), c(3, m))

  expect_equal(ext_a$for_grid$errors, rep(FALSE, 4))
  expect_equal(ext_er$for_grid$errors, c(rep(FALSE, 3), TRUE))
  expect_equal(ext_rot$for_grid$errors, rep(FALSE, 3))
  expect_true(all(is.na(ext_a$for_grid$error_m)))
  expect_equal(sum(is.na(ext_er$for_grid$error_m)), 3)

  expect_equal(ext_a$for_grid$converged, c(0, 0, 0, 1))
  expect_equal(ext_er$for_grid$converged, c(0, 0, 0, NA))
  expect_equal(ext_rot$for_grid$converged, c(0, 0, 0))
})


test_that(".extract_data excludes a solution whose rotation did not converge", {
  ext <- .extract_data(efa_list_rot, test_models$baseline$cormat, 3, 3, "promax", .3,
                       rot_converged = c(TRUE, FALSE, TRUE))
  expect_equal(dim(ext$L)[3], 2)
  expect_equal(dim(ext$phi)[3], 2)
  expect_equal(ext$for_grid$admissible, c(TRUE, FALSE, TRUE))
  expect_equal(ext$for_grid$heywood, c(FALSE, FALSE, FALSE))
  expect_true(is.na(ext$for_grid$chisq[2]))
})

rm(efa_list, ext_a, efa_list_er, ext_er, efa_list_rot, ext_rot)
