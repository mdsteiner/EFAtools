bart_cor <- efa_bartlett(test_models$baseline$cormat, n_obs = 500)
bart_raw <- efa_bartlett(GRiPS_raw)

withr::local_seed(500)
bart_rand <- efa_bartlett(matrix(rnorm(100), ncol = 4))

test_that("output class and dimensions are correct", {
  expect_identical(class(bart_cor), c("efa_bartlett", "BARTLETT"))
  expect_length(bart_cor, 4)
  expect_identical(class(bart_raw), c("efa_bartlett", "BARTLETT"))
  expect_length(bart_raw, 4)
})


test_that("p-values and df are correct", {
  expect_lt(bart_cor$p_value, 0.0001)
  expect_lt(bart_raw$p_value, 0.0001)
  expect_gt(bart_rand$p_value, 0.05)

  expect_equal(bart_cor$df, 153)
  expect_equal(bart_raw$df, 28)
  expect_equal(bart_rand$df, 6)
})

test_that("chi-square statistic matches psych", {
  skip_on_cran()
  skip_if_not_installed("psych")

  # correlation-matrix branch (also pinned to the known value so a wrong Bartlett
  # correction is caught even without psych)
  expect_equal(bart_cor$chisq,
               psych::cortest.bartlett(test_models$baseline$cormat, n = 500)$chisq,
               tolerance = 1e-4)
  expect_equal(bart_cor$chisq, 2173.283, tolerance = 1e-3)

  # raw-data branch (N recovered from the data)
  expect_equal(bart_raw$chisq,
               psych::cortest.bartlett(stats::cor(GRiPS_raw),
                                       n = nrow(GRiPS_raw))$chisq,
               tolerance = 1e-4)

  # non-significant random branch
  set.seed(500)
  rand_mat <- matrix(rnorm(100), ncol = 4)
  expect_equal(bart_rand$chisq,
               psych::cortest.bartlett(stats::cor(rand_mat),
                                       n = nrow(rand_mat))$chisq,
               tolerance = 1e-4)
})

test_that("settings are returned correctly", {
  expect_named(bart_cor$settings, c("N", "use", "cor_method", "cor_method_used"))

  expect_equal(bart_cor$settings$N, 500)
  expect_equal(bart_raw$settings$N, 810)
  expect_equal(bart_rand$settings$N, 25)

  expect_equal(bart_raw$settings$use, "pairwise.complete.obs")
  expect_equal(bart_raw$settings$cor_method, "pearson")
})

test_that("with raw data and polychoric correlations, the test uses Pearson correlations", {
  # the chi-square is not valid for polychoric correlations
  pear <- efa_bartlett(GRiPS_raw)
  poly <- efa_bartlett(GRiPS_raw, cor_method = "poly")
  expect_equal(poly[c("chisq", "p_value", "df")], pear[c("chisq", "p_value", "df")])
  expect_identical(poly$settings$cor_method, "poly")
  expect_identical(poly$settings$cor_method_used, "pearson")
  expect_snapshot(print(poly), transform = scrub_num)

  # ordered factors are coded by their levels
  ord <- as.data.frame(lapply(as.data.frame(GRiPS_raw), ordered))
  expect_equal(efa_bartlett(ord, cor_method = "poly")$chisq, pear$chisq)
  # without a response order, the codes would be arbitrary
  unord <- as.data.frame(lapply(as.data.frame(GRiPS_raw), factor))
  expect_error(efa_bartlett(unord, cor_method = "poly"), class = "efa_cor_unordered_factor")

  # tetrachoric correlations need binary items, also if they are not computed
  expect_error(efa_bartlett(GRiPS_raw, cor_method = "tetra"), class = "efa_cor_not_binary")
  bin <- 1L * (GRiPS_raw > 3)
  expect_equal(efa_bartlett(bin, cor_method = "tetra")$chisq, efa_bartlett(bin)$chisq)

  # a correlation matrix is tested as it is, without the note
  R <- stats::cor(GRiPS_raw)
  mat <- efa_bartlett(R, n_obs = 810, cor_method = "poly")
  expect_equal(mat$chisq, pear$chisq)
  expect_identical(mat$settings$cor_method_used, NA_character_)
  expect_identical(format(mat), format(pear))

  # efa_screen() gives the same test
  scr <- efa_screen(GRiPS_raw, cor_method = "poly")
  expect_equal(scr$bartlett, poly[c("chisq", "p_value", "df")])
})

test_that("a singular Pearson matrix does not stop a report on polychoric correlations", {
  # a duplicated item: the polychoric correlation stays below 1, the Pearson correlation is 1
  x <- as.data.frame(GRiPS_raw)
  x$dup <- x[[1]]
  expect_error(efa_bartlett(x, cor_method = "poly"), class = "efa_cor_singular")
  expect_warning(scr <- efa_screen(x, cor_method = "poly"), class = "efa_cor_boundary")
  expect_identical(scr$bartlett$p_value, NA_real_)
  expect_true(all(c("fun", "dup") %in% scr$collinear))
  expect_snapshot(cat(grep("Bartlett|singular|copy", format(scr), value = TRUE), sep = "\n"))

  nf <- suppressWarnings(efa_retain(x, cor_method = "poly", criteria = "MAP"))
  expect_identical(nf$suitability$bartlett$p_value, NA_real_)
  expect_false(is.null(nf$outputs$MAP))
  expect_true(any(grepl("singular", format(nf))))
  expect_true(any(grepl("singular", format(nf$suitability$bartlett))))
})

test_that("the chi-square is NA when N is too small for the Bartlett correction", {
  # the documented guard: the multiplier N - 1 - (2p + 5)/6 turns non-positive at
  # N = 5 for these p = 18 variables, so no statistic is reported. N relative to p is the
  # only actionable fact behind that NA, so it is reported rather than left silent.
  expect_warning(bart_small <- efa_bartlett(test_models$baseline$cormat, n_obs = 5),
                 class = "efa_bartlett_n_too_small")
  expect_true(is.na(bart_small$chisq))
  expect_true(is.na(bart_small$p_value))

  # An N that keeps the multiplier positive must not warn.
  expect_no_warning(efa_bartlett(test_models$baseline$cormat, n_obs = 500),
                    class = "efa_bartlett_n_too_small")
})

test_that("errors are thrown correctly", {
  expect_error(efa_bartlett(1:5), class = "efa_input_not_matrix")
  expect_error(efa_bartlett(test_models$baseline$cormat), class = "efa_n_required")
  expect_no_message(efa_bartlett(GRiPS_raw))
  expect_warning(efa_bartlett(GRiPS_raw, n_obs = 20), class = "efa_n_from_data")
  expect_error(efa_bartlett(sing_raw), class = "efa_cor_singular")
  expect_error(efa_bartlett(sing_cor, n_obs = sing_N), class = "efa_cor_singular")
  expect_warning(efa_bartlett(cor_nposdef, n_obs = 10), class = "efa_cor_smoothed")
})

test_that("a near-singular but positive-definite matrix still yields a statistic", {
  # det() underflows to 0 for a large, highly correlated (but positive-definite)
  # matrix; the null-model chi-square must be recovered from the log-determinant
  # rather than turning into NA and silently NA-ing Bartlett's test or crashing
  # the CFI/TLI block of the model fit indices.
  R <- matrix(0.999, 110, 110)
  diag(R) <- 1
  expect_gt(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_equal(det(R), 0)  # documents why a naive determinant fails here

  bart <- efa_bartlett(R, n_obs = 500)
  expect_true(is.finite(bart$chisq))
  expect_true(is.finite(bart$p_value))

  # the same matrix must not crash the model fit indices (CFI/TLI use the null)
  expect_no_error(
    suppressWarnings(suppressMessages(efa_fit(R, n_factors = 1, n_obs = 500, estimator = "ML",
                                              rotation = "none"))))
})

test_that("print output is stable", {
  # significant
  expect_snapshot(print(bart_cor), transform = scrub_num)

  # not significant
  expect_snapshot(print(bart_rand), transform = scrub_num)

  # test did not render a result
  bart_na <- structure(list(chisq = NA_real_, df = NA_integer_, p_value = NA_real_,
                            settings = list()), class = c("efa_bartlett", "BARTLETT"))
  expect_snapshot(print(bart_na), transform = scrub_num)

  # missing components (NULL) must not error and must still print a stable line
  bart_null <- structure(list(chisq = NULL, df = NULL, p_value = NULL,
                              settings = list()), class = c("efa_bartlett", "BARTLETT"))
  expect_snapshot(print(bart_null), transform = scrub_num)
})

rm(bart_cor, bart_raw, bart_rand)


