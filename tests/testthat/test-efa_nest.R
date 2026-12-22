# NEST simulates reference eigenvalues at every candidate factor count, which makes
# the file-top fixtures ~10s. Skipped by default; opt in with
# `Sys.setenv(EFATOOLS_TEST_SLOW = "true")`. See helper-slow.R.
if (is_slow_test()) {
# seed the reference-data simulation so the retained-factor counts are reproducible
withr::local_seed(42)
nest_cor <- efa_nest(test_models$baseline$cormat, n_obs = 500)
nest_raw <- efa_nest(GRiPS_raw)
}  # is_slow_test()

test_that("output class and dimensions are correct", {
  skip_if_not_slow()
  expect_s3_class(nest_cor, "efa_retention")
  expect_length(nest_cor, 6)
  expect_s3_class(nest_raw, "efa_retention")
  expect_length(nest_raw, 6)
  expect_equal(.retention_record(nest_cor, "NEST")$plot_type, "eigen")
})


test_that("found eigenvalues are correct", {
  skip_if_not_slow()
  expect_equal(sum(.retention_record(nest_cor, "NEST")$y),
               ncol(test_models$baseline$cormat))
  expect_equal(sum(.retention_record(nest_raw, "NEST")$y), ncol(GRiPS_raw))
  expect_length(.retention_record(nest_cor, "NEST")$y,
                ncol(test_models$baseline$cormat))
  expect_length(.retention_record(nest_raw, "NEST")$y, ncol(GRiPS_raw))
})

test_that("reference eigenvalues are correct", {
  skip_if_not_slow()
  nf_cor <- nest_cor$n_factors[["NEST"]]
  eig_cor <- .retention_record(nest_cor, "NEST")$y
  ref_cor <- .retention_record(nest_cor, "NEST")$reference
  nf_raw <- nest_raw$n_factors[["NEST"]]
  eig_raw <- .retention_record(nest_raw, "NEST")$y
  ref_raw <- .retention_record(nest_raw, "NEST")$reference

  # the reference series is padded with NA to the length of the empirical
  # eigenvalues; only the tested positions carry a value
  expect_length(ref_cor, length(eig_cor))
  expect_length(ref_raw, length(eig_raw))
  expect_equal(sum(!is.na(ref_cor)), nf_cor + 1)
  expect_equal(sum(!is.na(ref_raw)), nf_raw + 1)
  expect_lte(eig_cor[nf_cor + 1], ref_cor[nf_cor + 1])
  expect_true(all(eig_cor[1:nf_cor] > ref_cor[1:nf_cor]))
  expect_lte(eig_raw[nf_raw + 1], ref_raw[nf_raw + 1])
  expect_true(all(eig_raw[1:nf_raw] > ref_raw[1:nf_raw]))
})

test_that("identified number of factors is correct", {
  skip_if_not_slow()
  expect_equal(nest_cor$n_factors[["NEST"]], 3)
  expect_equal(nest_raw$n_factors[["NEST"]], 1)
})

test_that("errors are thrown correctly", {
  withr::local_seed(1)
  skip_if_not_slow()
  expect_error(efa_nest(1:5), class = "efa_input_not_matrix")
  expect_error(efa_nest(test_models$baseline$cormat), class = "efa_n_required")
  expect_warning(efa_nest(GRiPS_raw, n_obs = 20), class = "efa_n_from_data")
  expect_error(efa_nest(sing_raw), class = "efa_cor_singular")
  expect_error(efa_nest(sing_cor, n_obs = sing_N), class = "efa_cor_singular")
})

test_that("NEST requires more observations than variables", {
  # the accepted call below simulates reference data, so pin the stream: the RNG
  # state reaching this test otherwise depends on which earlier blocks were skipped
  set.seed(321)
  R <- diag(5)
  expect_error(efa_nest(R, n_obs = 0, n_datasets = 1), class = "efa_invalid_argument")
  expect_error(efa_nest(R, n_obs = 1, n_datasets = 1), class = "efa_n_too_small")
  expect_error(efa_nest(R, n_obs = 5, n_datasets = 1), class = "efa_n_too_small")
  expect_s3_class(efa_nest(R, n_obs = 6, n_datasets = 1), "efa_retention")
})

test_that("a Heywood case in the reference model stops NEST with a warning", {
  # set before the call: the count is built into the note when NEST stops
  withr::local_options(scipen = -5)
  set.seed(1)
  # a positive-definite matrix whose one-factor model has a communality above 1:
  # NEST keeps the one factor accepted so far and does not test the second
  R_hey <- diag(4)
  R_hey[1, 2:4] <- R_hey[2:4, 1] <- .9
  R_hey[2, 3:4] <- R_hey[3:4, 2] <- .78
  R_hey[3, 4] <- R_hey[4, 3] <- .78
  expect_gt(min(eigen(R_hey, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_warning(res <- efa_nest(R_hey, n_obs = 200, n_datasets = 50),
                 class = "efa_nest_heywood")
  expect_equal(res$n_factors[["NEST"]], 1)
  expect_true(is.na(.retention_record(res, "NEST")$reference[2]))
  expect_no_match(res$note, "e[+-][0-9]")
  # ML bounds the uniquenesses, so its Heywood case is a uniqueness at the lower
  # bound, not a negative one; it stops NEST in the same way
  expect_warning(res_ml <- efa_nest(R_hey, n_obs = 200, n_datasets = 50, estimator = "ML"),
                 class = "efa_nest_heywood")
  expect_equal(res_ml$n_factors[["NEST"]], 1)
})

test_that("the last accepted model is retained at the no-stop boundary", {
  skip_if_not_slow()
  # Four variables with two clear factors: NEST accepts the 1st empirical
  # eigenvalue (vs the identity reference) and the 2nd (vs the one-factor
  # reference). The search then runs out of testable factors -- floor(.8 * nvar)
  # is 3, but the (nf - 1)-factor reference model must stay over-identified
  # (df > 0), which caps it at 2. With no rejection, the retained count must be
  # the last *accepted* model (2), not the loop's just-past index (1).
  R_bound <- matrix(c(1, .7, .1, .1,
                      .7, 1, .1, .1,
                      .1, .1, 1, .7,
                      .1, .1, .7, 1), 4, 4)

  set.seed(123)
  nest_bound <- efa_nest(R_bound, n_obs = 200, n_datasets = 300)
  rec_bound <- .retention_record(nest_bound, "NEST")

  expect_equal(nest_bound$n_factors[["NEST"]], 2)
  # every tested empirical eigenvalue exceeded its reference (no rejection), so
  # the reference series has one value per retained factor (not n_factors + 1),
  # padded with NA up to the number of empirical eigenvalues
  expect_length(rec_bound$reference, length(rec_bound$y))
  expect_equal(sum(!is.na(rec_bound$reference)),
               nest_bound$n_factors[["NEST"]])
  expect_true(all(rec_bound$y[seq_len(nest_bound$n_factors[["NEST"]])] >
                    rec_bound$reference[seq_len(nest_bound$n_factors[["NEST"]])]))

  # The reference fits stay over-identified: an uncapped floor(.8 * nvar) = 3
  # would fit a 2-factor (df < 0) reference for 4 variables; the df > 0 bound
  # prevents that, so no under-identified reference fit is triggered.
  expect_no_warning(
    {
      set.seed(123)
      efa_nest(R_bound, n_obs = 200, n_datasets = 300)
    },
    class = "efa_underidentified"
  )
})

test_that("settings are returned correctly", {
  skip_if_not_slow()

  expect_equal(nest_cor$settings$N, 500)
  expect_equal(nest_raw$settings$N, 810)

  expect_equal(nest_cor$settings$use, "pairwise.complete.obs")
  expect_equal(nest_raw$settings$use, "pairwise.complete.obs")

  expect_equal(nest_cor$settings$cor_method, "pearson")
  expect_equal(nest_raw$settings$cor_method, "pearson")
})

# The reference correlation matrices are drawn by .simulate_cfm_eigen from their Wishart
# sampling distribution. These fast tests run unconditionally: the first two check the
# draw against stats::rWishart() and pin it, the third drives efa_nest() itself so the
# wiring from each reference model into the kernel is covered without the slow fixtures.
test_that("the reference draw is a Wishart draw on the stats::rWishart() stream", {
  # Under one seed, the nf-th reference eigenvalue must equal a recompute from
  # stats::rWishart() with N - 1 degrees of freedom and the reference-model covariance,
  # rescaled with stats::cov2cor(): the kernel uses the same Bartlett draw order. This
  # checks the null (identity) model (nf = 1) and a one-factor model (nf = 2). The
  # tolerance covers the different linear-algebra routines of the two computations.
  N <- 60; p <- 4; nd <- 4
  L <- matrix(c(.7, .6, .5, .4), p, 1)
  Psi <- as.vector(1 - L^2)

  wishart_eigen <- function(Sigma, nf) {
    vapply(seq_len(nd), function(i) {
      W <- stats::rWishart(1L, N - 1, Sigma)[, , 1]
      eigen(stats::cov2cor(W), symmetric = TRUE, only.values = TRUE)$values[nf]
    }, numeric(1))
  }

  set.seed(11)
  got_null <- .simulate_cfm_eigen(1L, N, matrix(numeric(0), p, 0), rep(1, p), nd)
  set.seed(11)
  expect_equal(as.vector(got_null), wishart_eigen(diag(p), 1L), tolerance = 1e-10)

  set.seed(12)
  got_one <- .simulate_cfm_eigen(2L, N, L, Psi, nd)
  set.seed(12)
  expect_equal(as.vector(got_one), wishart_eigen(tcrossprod(L) + diag(Psi), 2L),
               tolerance = 1e-10)
})

test_that("the factor-model reference draw matches its pinned reference eigenvalues", {
  # A one-factor reference model (the nf = 2 draw path). The reference eigenvalues are
  # pinned; the draw must reproduce them under this seed. expect_equal (not identical)
  # because the linear algebra downstream of the platform-independent RNG draw varies by
  # ~1e-13 across BLAS implementations, whereas any change to the draw stream is O(1).
  N <- 50; nd <- 5
  L <- matrix(c(.7, .6, .5, .4), 4, 1)
  Psi <- 1 - L^2

  set.seed(123)
  got <- .simulate_cfm_eigen(2L, N, L, as.vector(Psi), nd)

  expect_equal(
    as.vector(got),
    c(1.01450926035357, 0.972389824811252, 0.894813770054858,
      0.860823287614562, 0.938033057140992)
  )
})

test_that("NEST equals a replica built from factanal() and rWishart()", {
  skip_on_cran()
  # The replica follows Achim (2017) with base R: the (k - 1)-factor ML model from
  # stats::factanal(), Wishart draws rescaled to correlations with the same seed (the draw
  # order is checked above), the 1 - alpha quantile of the k-th eigenvalue, and the stop at
  # the first empirical eigenvalue at or below its reference. Here the search stops before
  # the cap on the factor count and with no Heywood case, so the replica leaves out these
  # two rules. Rnest::nest() is no oracle: it takes the eigenvalues of the simulated
  # covariance matrices, not of the correlation matrices. The tolerance covers the
  # convergence gap between the ML fits of efa_fit() and factanal().
  R <- test_models$baseline$cormat
  N <- 500; nd <- 190; p <- ncol(R)
  set.seed(31)
  res <- efa_nest(R, n_obs = N, n_datasets = nd, estimator = "ML")
  ref <- .retention_record(res, "NEST")$reference

  emp <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  replica <- numeric(0)
  set.seed(31)
  for (k in seq_len(p)) {
    Sigma <- diag(p)
    if (k > 1) {
      fa <- stats::factanal(covmat = R, factors = k - 1, n.obs = N)
      Sigma <- tcrossprod(unclass(fa$loadings)) + diag(fa$uniquenesses)
    }
    draws <- vapply(seq_len(nd), function(i) {
      W <- stats::rWishart(1L, N - 1, Sigma)[, , 1]
      eigen(stats::cov2cor(W), symmetric = TRUE, only.values = TRUE)$values[k]
    }, numeric(1))
    replica[k] <- stats::quantile(draws, probs = .95)
    if (emp[k] <= replica[k]) break
  }

  expect_equal(res$n_factors[["NEST"]], length(replica) - 1)
  expect_equal(ref[seq_along(replica)], replica, tolerance = 1e-5)
  expect_true(all(is.na(ref[-seq_along(replica)])))
})

test_that("NEST recovers a clear two-factor structure end to end", {
  # Drives efa_nest() itself so the wiring from each reference model into .simulate_cfm_eigen
  # -- the loadings and uniquenesses efa_nest() passes it -- is exercised by a fast test. Two
  # well-separated factors keep the retained count stable at a small number of simulated
  # datasets; the nf = 3 step builds a two-factor reference, covering a multi-column
  # loading matrix in the draw.
  R2 <- matrix(.1, 6, 6)
  R2[1:3, 1:3] <- .6
  R2[4:6, 4:6] <- .6
  diag(R2) <- 1

  set.seed(2024)
  nest_2f <- efa_nest(R2, n_obs = 300, n_datasets = 100)

  expect_s3_class(nest_2f, "efa_retention")
  expect_equal(nest_2f$n_factors[["NEST"]], 2)
})

if (is_slow_test()) rm(nest_cor, nest_raw)
