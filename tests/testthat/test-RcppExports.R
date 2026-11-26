test_that("native simulation and polychoric entry points reject malformed inputs", {
  expect_error(.parallel_sim(0, 3, 20, 1, 10), class = "Rcpp::exception")
  expect_error(.parallel_sim(1, 3, 20, 9, 10), class = "Rcpp::exception")
  expect_error(.parallel_sim(1, 3, 3, 2, 10), class = "Rcpp::exception")
  # the Wishart draw needs N - 1 >= n_vars degrees of freedom for every eigen_type
  expect_error(.parallel_sim(1, 3, 3, 1, 10), class = "Rcpp::exception")
  expect_error(.simulate_cfm_eigen(1L, 3L, matrix(numeric(0), 3, 0), rep(1, 3), 1L),
               class = "Rcpp::exception")

  bad_negative <- cbind(c(0L, 1L, -1L), c(0L, 1L, 0L))
  expect_error(.polychoric_cpp(bad_negative, "none"), class = "Rcpp::exception")
  bad_gap <- cbind(c(0L, 2L, 2L), c(0L, 1L, 0L))
  expect_error(.polychoric_cpp(bad_gap, "none"), class = "Rcpp::exception")
})


test_that("exports that draw no random numbers leave the RNG state alone", {
  # A deterministic export must not create .Random.seed: in a fresh parallel worker that
  # makes future.apply warn RngFutureWarning for replicates run with future.seed = FALSE.
  withr::local_preserve_seed()
  if (exists(".Random.seed", globalenv())) rm(".Random.seed", envir = globalenv())
  R <- test_models$baseline$cormat
  .fit_ml_cpp(R, 3L, rep(.5, ncol(R)), .005)
  .fit_uls_cpp(R, 3L, rep(.5, ncol(R)), .005)
  .paf_iter(rep(.5, ncol(R)), 1e-3, R, 3L, FALSE, 1L, 300L)
  .polychoric_cpp(cbind(c(0L, 1L, 1L, 0L), c(0L, 1L, 0L, 1L)), "none")
  expect_false(exists(".Random.seed", globalenv()))
})
