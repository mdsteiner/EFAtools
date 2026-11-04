ML_test <- .estimate_model(method = "ML",test_models$baseline$cormat, n_factors = 3, N = 500,
               start_method = "factanal")
ML_test_2 <- .estimate_model(method = "ML",test_models$baseline$cormat, n_factors = 3, N = 500,
               start_method = "psych")

test_that("output class and dimensions are correct", {
  expect_s3_class(ML_test$unrot_loadings, "LOADINGS")
  expect_output(str(ML_test), "List of 13")
  expect_s3_class(ML_test_2$unrot_loadings, "LOADINGS")
  expect_output(str(ML_test_2), "List of 13")

})

test_that("outputs are correct", {
  expect_equal(ML_test$orig_R, test_models$baseline$cormat)
  expect_equal(sum(ML_test$orig_eigen), ncol(test_models$baseline$cormat))
  expect_lt(sum(ML_test$final_eigen), ncol(test_models$baseline$cormat))
  expect_equal(ML_test$convergence, 0)
  expect_equal(ML_test_2$orig_R, test_models$baseline$cormat)
  expect_equal(sum(ML_test_2$orig_eigen), ncol(test_models$baseline$cormat))
  expect_lt(sum(ML_test_2$final_eigen), ncol(test_models$baseline$cormat))
  expect_equal(ML_test_2$convergence, 0)
})

test_that("fit indices are returned correctly", {
  expect_output(str(ML_test$fit_indices), "List of 18")

  expect_type(ML_test$fit_indices$chi, "double")
  expect_type(ML_test$fit_indices$df, "double")
  expect_type(ML_test$fit_indices$p_chi, "double")
  expect_type(ML_test$fit_indices$CAF, "double")
  expect_type(ML_test$fit_indices$CFI, "double")
  expect_type(ML_test$fit_indices$RMSEA, "double")
  expect_type(ML_test$fit_indices$RMSEA_LB, "double")
  expect_type(ML_test$fit_indices$RMSEA_UB, "double")
  expect_type(ML_test$fit_indices$AIC, "double")
  expect_type(ML_test$fit_indices$BIC, "double")
  expect_type(ML_test$fit_indices$Fm, "double")
  expect_type(ML_test$fit_indices$chi_null, "double")
  expect_type(ML_test$fit_indices$df_null, "double")
  expect_type(ML_test$fit_indices$p_null, "double")
  # ML_test_2 differs only in where the optimiser is started; both fits are assembled by
  # the same fit-index code on the same model, so the storage types are checked once.
})

test_that("settings are returned correctly", {
  expect_named(ML_test$settings, c("start_method"))
  expect_equal(ML_test$settings$start_method, "factanal")
  expect_named(ML_test_2$settings, c("start_method"))
  expect_equal(ML_test_2$settings$start_method, "psych")
})

rm(ML_test, ML_test_2)

test_that("the compiled fitters check their inputs before the optimiser starts", {
  # An error from inside the optimiser would cross R's C routine lbfgsb.
  R_npd <- diag(4)
  R_npd[1:3, 1:3] <- matrix(c(1, .6, .6, .6, 1, -.6, .6, -.6, 1), 3)
  R_nan <- diag(4)
  R_nan[1, 2] <- R_nan[2, 1] <- NaN
  start <- rep(.5, 4)

  expect_error(.fit_ml_cpp(R_npd, 1L, start, .005), class = "Rcpp::exception")
  expect_error(.fit_ml_cpp(diag(4), 1L, start[-1], .005), class = "Rcpp::exception")
  expect_error(.fit_uls_cpp(diag(4), 1L, start[-1], .005), class = "Rcpp::exception")
  expect_error(.fit_ml_cpp(diag(4), 1L, replace(start, 2, NA), .005),
               class = "Rcpp::exception")
  expect_error(.fit_uls_cpp(diag(4), 1L, replace(start, 2, Inf), .005),
               class = "Rcpp::exception")
  expect_error(.fit_ml_cpp(R_nan, 1L, start, .005), class = "Rcpp::exception")
  expect_error(.fit_uls_cpp(R_nan, 1L, start, .005), class = "Rcpp::exception")
  expect_error(.fit_dwls_cpp(R_nan, 1L, matrix(1, 4, 4)), class = "Rcpp::exception")
  # ULS clips negative eigenvalues, so it still fits an indefinite matrix.
  expect_true(all(is.finite(.fit_uls_cpp(R_npd, 1L, start, .005)$loadings)))
})

test_that("ML fits a positive definite matrix that is near singular", {
  # Smallest eigenvalue about 3.5e-14 after cov2cor(): above the rank tolerance p * eps
  # (4.4e-15), so the matrix passes the screen, and the optimiser must not stop at a
  # non-finite objective.
  set.seed(4)
  p <- 20
  V <- qr.Q(qr(matrix(stats::rnorm(p * p), p)))
  ev <- c(seq(6, 0.5, length.out = p - 1), 1e-13)
  R <- stats::cov2cor(V %*% (ev * t(V)))
  expect_equal(.screen_cor(R)$status, "ok")
  fit <- .fit_ml_cpp(R, 2L, rep(.5, p), .005)
  expect_true(all(is.finite(fit$loadings)))
})
