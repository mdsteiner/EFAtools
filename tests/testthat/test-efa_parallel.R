# Each efa_parallel() call simulates ~100 datasets and eigen-decomposes them, so this
# fixture block dominates the file (~50s). Skipped by default; opt in with
# `Sys.setenv(EFATOOLS_TEST_SLOW = "true")` to run. See helper-slow.R.

# The kernel-routing check below compares two separate eigen-decomposition runs, so it uses
# expect_equal() with an explicit tolerance rather than expect_identical(): a threaded BLAS
# (Apple's Accelerate, for one) is free to vary its GEMM reduction order between calls, so
# one function on one input can differ in the last ulp. waldo still compares S3 classes,
# names, attributes and structure exactly, so only numeric values are given slack -- a draw
# that did not route through the shared kernel consumes a different random-number stream and
# produces wholly different eigenvalues, so it still fails loudly. (A set tolerance does relax
# integer against double, which these eigenvalues never are.)
fp_tol <- 1e-8

if (is_slow_test()) {
# seed the parallel-analysis simulation so the retained-factor counts are
# reproducible (future_lapply uses future.seed = TRUE under the sequential plan)
withr::local_seed(42)
pa_cor <- efa_parallel(test_models$baseline$cormat, n_obs = 500, eigen_type = c("PCA", "SMC", "EFA"))
pa_cor_pca <- efa_parallel(test_models$baseline$cormat, n_obs = 500, eigen_type = "PCA")
pa_raw <- efa_parallel(GRiPS_raw, eigen_type = c("PCA", "SMC", "EFA"))
pa_nodat <- efa_parallel(n_obs = 20, n_vars = 5, eigen_type = c("PCA", "SMC", "EFA"))
pa_means <- efa_parallel(test_models$baseline$cormat, n_obs = 500, eigen_type = "PCA",
                    decision_rule = "means")
pa_perc <- efa_parallel(test_models$baseline$cormat, n_obs = 500, eigen_type = "PCA",
                    decision_rule = "percentile")
}  # is_slow_test()

test_that("output class and dimensions are correct", {
  skip_if_not_slow()
  pas <- list(cor = pa_cor, raw = pa_raw, cor_pca = pa_cor_pca, nodat = pa_nodat,
              means = pa_means, perc = pa_perc)
  expect_identical(vapply(pas, \(x) inherits(x, "efa_retention"), TRUE),
                   setNames(rep(TRUE, length(pas)), names(pas)))
  expect_length(pa_cor, 6)
  expect_length(pa_raw, 6)

  expect_named(pa_cor_pca$n_factors, "PCA")
  expect_named(pa_nodat$n_factors, c("PCA", "SMC", "EFA"))
  expect_equal(.retention_record(pa_cor, "PCA")$plot_type, "eigen")
})


test_that("found eigenvalues are correct", {
  skip_if_not_slow()
  # real eigenvalues form the solid line (record $y)
  expect_equal(sum(.retention_record(pa_cor, "PCA")$y),
               ncol(test_models$baseline$cormat))
  expect_lt(sum(.retention_record(pa_cor, "SMC")$y),
            ncol(test_models$baseline$cormat))
  expect_lt(sum(.retention_record(pa_cor, "EFA")$y),
            ncol(test_models$baseline$cormat))

  # simulated eigenvalues form the dashed reference series (record $references)
  expect_equal(sum(.retention_record(pa_cor, "PCA")$references$Means),
               ncol(test_models$baseline$cormat))
  expect_gt(sum(.retention_record(pa_cor, "PCA")$references[["95 Percentile"]]),
            ncol(test_models$baseline$cormat))
  expect_lt(sum(.retention_record(pa_cor, "SMC")$references$Means),
            ncol(test_models$baseline$cormat))
  expect_lt(sum(.retention_record(pa_cor, "EFA")$references$Means),
            ncol(test_models$baseline$cormat))

  expect_equal(sum(.retention_record(pa_raw, "PCA")$y), ncol(GRiPS_raw))
  expect_named(.retention_record(pa_raw, "PCA")$references,
               c("Means", "95 Percentile"))
  expect_equal(sum(.retention_record(pa_raw, "PCA")$references$Means),
               ncol(GRiPS_raw))
  expect_gt(sum(.retention_record(pa_raw, "PCA")$references[["95 Percentile"]]),
            ncol(GRiPS_raw))
  expect_lt(sum(.retention_record(pa_raw, "SMC")$y), ncol(GRiPS_raw))
  expect_lt(sum(.retention_record(pa_raw, "EFA")$y), ncol(GRiPS_raw))

  # references is a named two-series list (means + percentile)
  refs <- .retention_record(pa_cor, "PCA")$references
  checkmate::expect_list(refs, len = 2)
  expect_named(refs, c("Means", "95 Percentile"))

  # only the requested eigenvalue type produces a record
  expect_null(.retention_record(pa_cor_pca, "SMC"))
  expect_null(.retention_record(pa_cor_pca, "EFA"))

  # no real data: no real-eigenvalue series, but the simulated references remain
  expect_null(.retention_record(pa_nodat, "PCA")$y)
  expect_named(.retention_record(pa_nodat, "PCA")$references,
               c("Means", "95 Percentile"))
})


test_that("identified number of factors is correct", {
  skip_if_not_slow()
  expect_equal(pa_cor$n_factors, c(PCA = 3, SMC = 3, EFA = 3))
  expect_equal(pa_raw$n_factors, c(PCA = 1, SMC = 1, EFA = 1))

  expect_true(all(is.na(pa_nodat$n_factors)))

  # the eigenvalue types and the decision rules each take their own path to the count
  pca_only <- list(cor_pca = pa_cor_pca, means = pa_means, perc = pa_perc)
  expect_equal(vapply(pca_only, \(x) x$n_factors[["PCA"]], 1),
               c(cor_pca = 3, means = 3, perc = 3))
})


test_that("settings are returned correctly", {
  skip_if_not_slow()
  # The settings record the arguments, so each default is checked on one fixture.
  expect_named(pa_cor$settings, c("x_dat", "N", "n_vars", "n_datasets", "percent",
                                  "eigen_type", "use", "cor_method", "decision_rule",
                                  "n_factors"))

  expect_true(pa_cor$settings$x_dat)
  expect_false(pa_nodat$settings$x_dat)

  expect_equal(pa_cor$settings$N, 500)
  expect_equal(pa_raw$settings$N, 810)
  expect_equal(pa_nodat$settings$N, 20)

  expect_equal(pa_cor$settings$n_vars, 18)
  expect_equal(pa_raw$settings$n_vars, 8)
  expect_equal(pa_nodat$settings$n_vars, 5)

  expect_equal(pa_cor$settings$eigen_type, c("PCA", "SMC", "EFA"))
  expect_equal(pa_cor_pca$settings$eigen_type, "PCA")

  expect_equal(pa_cor$settings$decision_rule, "crawford")
  expect_equal(pa_means$settings$decision_rule, "means")
  expect_equal(pa_perc$settings$decision_rule, "percentile")

  expect_equal(pa_cor$settings$n_datasets, 1000)
  expect_equal(pa_cor$settings$percent, 95)
  expect_equal(pa_raw$settings$use, "pairwise.complete.obs")
  expect_equal(pa_raw$settings$cor_method, "pearson")
  expect_equal(pa_cor$settings$n_factors, 1)
})

burt <- .burt_cormat()


#sim_NA <- data.frame(rnorm(30), rnorm(30), rnorm(30), rep("a", 30))

test_that("errors are thrown correctly", {
  withr::local_seed(1)
  skip_if_not_slow()
  expect_error(efa_parallel(1:5), class = "efa_input_not_matrix")
  expect_warning(suppressMessages(efa_parallel(GRiPS_raw, n_vars = 5)), class = "efa_nvars_from_data")
  expect_warning(suppressMessages(efa_parallel(GRiPS_raw, n_obs = 20, eigen_type = "PCA")), class = "efa_n_from_data")
  expect_error(suppressMessages(efa_parallel(n_obs = 500)), class = "efa_nvars_required")
  expect_error(efa_parallel(test_models$baseline$cormat, eigen_type = "PCA"), class = "efa_n_required")
  expect_error(efa_parallel(sing_raw), class = "efa_cor_singular")
  expect_error(efa_parallel(sing_cor, n_obs = sing_N), class = "efa_cor_singular")
  expect_warning(efa_parallel(burt, n_obs = 100, eigen_type = "PCA"), class = "efa_cor_smoothed")
  expect_error(efa_parallel(test_models$baseline$cormat, n_obs = 15), class = "efa_n_too_small")
  expect_error(efa_parallel(test_models$baseline$cormat, n_obs = 18), class = "efa_n_too_small")
})

test_that("the n_vars override names the input instead of assuming raw data", {
  # The override runs for any non-NULL `x`, so a correlation matrix reaches it as well. The
  # message must not call that input "raw data", which is the one thing a correlation matrix
  # is not. The handler exits at the warning, so no reference datasets are simulated.
  w <- tryCatch(
    efa_parallel(test_models$baseline$cormat, n_obs = 500, n_vars = 18, n_datasets = 20),
    efa_nvars_from_data = function(w) w)
  expect_s3_class(w, "efa_nvars_from_data")
  expect_snapshot(cat(conditionMessage(w)))
})

test_that("the defaults are PCA eigenvalues and the crawford rule", {
  withr::local_seed(1)
  pa <- efa_parallel(n_obs = 20, n_vars = 5, n_datasets = 5)
  expect_identical(pa$settings$eigen_type, "PCA")
  expect_identical(pa$settings$decision_rule, "crawford")
})

test_that("the crawford rule uses the 95th percentile first, whatever `percent` is", {
  # The first eigenvalue is between the mean and the 95th percentile of the reference, so
  # "means" retains one factor and "crawford" none.
  cormat <- matrix(.06, 6, 6)
  diag(cormat) <- 1
  run <- function(...) {
    set.seed(1)
    efa_parallel(cormat, n_obs = 200, n_datasets = 200, ...)
  }
  default <- run()
  refs <- .retention_record(default, "PCA")$references
  eig <- .retention_record(default, "PCA")$y[1]
  expect_gt(eig, refs$Means[1] + .02)
  expect_lt(eig, refs[["95 Percentile"]][1] - .02)
  expect_equal(default$n_factors[["PCA"]], 0)
  expect_equal(run(decision_rule = "means")$n_factors[["PCA"]], 1)

  # percent = 1 gives a first reference value below the eigenvalue, so a rule that took it
  # instead of the 95th percentile would retain one factor
  expect_no_warning(low <- run(percent = 1))
  expect_equal(low$n_factors[["PCA"]], 0)
  low_refs <- .retention_record(low, "PCA")$references
  expect_named(low_refs, c("Means", "1 Percentile", "95 Percentile"))
  expect_equal(low_refs[["95 Percentile"]], refs[["95 Percentile"]])
  # the other rules do not add the 95th percentile
  expect_named(.retention_record(run(percent = 1, decision_rule = "means"), "PCA")$references,
               c("Means", "1 Percentile"))
})

test_that("parallel-analysis simulation counts must be positive", {
  # all four are refused at the R boundary with the package's argument class,
  # rather than reaching the simulation and answering from an empty reference
  expect_error(efa_parallel(n_obs = 0, n_vars = 4, n_datasets = 1),
               class = "efa_invalid_argument")
  expect_error(efa_parallel(n_obs = 20, n_vars = 0, n_datasets = 1),
               class = "efa_invalid_argument")
  expect_error(efa_parallel(n_obs = 20, n_vars = 4, n_datasets = 0),
               class = "efa_invalid_argument")
  expect_error(efa_parallel(n_obs = 20, n_vars = 4, n_factors = 0),
               class = "efa_invalid_argument")
})

test_that("the simulated PCA reference matches psych::fa.parallel", {
  skip_if_not_slow()
  skip_if_not_installed("psych")
  # Both draw their reference eigenvalues from independent random normal data, so
  # they agree only up to Monte-Carlo error; 2000 datasets bring that well inside
  # the tolerance (observed max absolute difference ~0.0013).
  R <- test_models$baseline$cormat

  set.seed(42)
  ours <- efa_parallel(R, n_obs = 500, n_datasets = 2000, eigen_type = "PCA")

  # fa.parallel reports its suggestion with cat(), so capture that output
  invisible(utils::capture.output(
    theirs <- suppressWarnings(psych::fa.parallel(R, n.obs = 500, fa = "pc",
                                                  n.iter = 2000, plot = FALSE))
  ))

  expect_equal(.retention_record(ours, "PCA")$references$Means, theirs$pc.sim,
               tolerance = 0.01)
  expect_equal(ours$n_factors[["PCA"]], theirs$ncomp)
})

test_that(".parallel_chunks splits exactly into non-negative integer chunks", {
  # the documented degenerate case: 11 datasets across 7 workers must not yield a
  # negative chunk (rounding and backfilling gives c(2, 2, 2, 2, 2, 2, -1))
  chunks_11_7 <- .parallel_chunks(11, 7)
  expect_length(chunks_11_7, 7)
  expect_equal(sum(chunks_11_7), 11)
  expect_true(all(chunks_11_7 >= 0))

  # a range of awkward (n_datasets, n_cores) pairs: always exact, never negative
  for (n_cores in 1:8) {
    for (n_datasets in c(1, 3, 11, 100, 1000)) {
      chunks <- .parallel_chunks(n_datasets, n_cores)
      expect_length(chunks, n_cores)
      expect_equal(sum(chunks), n_datasets)
      expect_true(all(chunks >= 0))
    }
  }

  # a single chunk takes all datasets
  expect_equal(.parallel_chunks(1000, 1), 1000)
})


test_that("efa_parallel does not size its chunks from the worker count", {
  withr::local_seed(1)
  # The simulated datasets are split into chunks, one future per chunk, and
  # future.seed = TRUE assigns one random-number stream per chunk. If the chunk count
  # tracked the worker count, the streams -- and hence the reference eigenvalues -- would
  # differ between parallel plans for the same set.seed().
  #
  # Assert that through efa_parallel() itself rather than by re-computing the chunk
  # formula here: a test that only restates the arithmetic would still pass if the call
  # site were reverted to nbrOfWorkers(). Faking the reported worker count exercises the
  # call site while keeping the run sequential, so no workers are started and the check
  # runs on CRAN -- unlike the end-to-end test below.
  skip_if_not_installed("testthat", "3.2.0")

  run_reporting <- function(n_workers) {
    testthat::local_mocked_bindings(nbrOfWorkers = function(...) n_workers,
                                    .package = "future")
    set.seed(2024)
    suppressWarnings(suppressMessages(
      efa_parallel(n_obs = 250, n_vars = 6, n_datasets = 24, eigen_type = "PCA")))
  }

  expect_equal(run_reporting(1L)$results[[1]]$references,
               run_reporting(4L)$results[[1]]$references)
})


test_that(".parallel_chunks is exact at the sizes efa_parallel asks for", {
  # fewer datasets than the fixed chunk count: one chunk each, never an empty chunk
  expect_equal(.parallel_chunks(5, max(1L, min(5, 20L))), rep(1, 5))

  # the degenerate n_datasets = 0 must not divide by a zero chunk count
  expect_equal(.parallel_chunks(0, max(1L, min(0, 20L))), 0)
})


test_that("only the simulation chunk that failed is redrawn", {
  withr::local_seed(1)
  # Deterministic chunk failure: the mocked simulation fails one chunk evaluation and only
  # that one, so the redraw meets a working simulation again. Counting the evaluations shows
  # what a failure costs -- redrawing the whole batch would repeat every chunk, which for a
  # failure in the last of twenty chunks is nineteen sound chunks thrown away.
  skip_if_not_installed("testthat", "3.2.0")

  # The mock replaces the simulation in this process only, so the chunks have to resolve
  # here; an ambient parallel plan would run the real one in a worker and count nothing.
  old_plan <- future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  real <- .parallel_sim_eig
  n_chunks <- length(.parallel_chunks(40, max(1L, min(40, 20L))))

  count <- function(fail_on) {
    calls <- 0L
    local_mocked_bindings(
      .parallel_sim_eig = function(n_datasets, ...) {
        calls <<- calls + 1L
        if (isTRUE(calls == fail_on)) {
          cli::cli_abort("simulated chunk failure", class = "efa_test_chunk_failure")
        }
        real(n_datasets, ...)
      }
    )
    set.seed(11)
    suppressWarnings(suppressMessages(
      efa_parallel(n_obs = 200, n_vars = 5, n_datasets = 40, eigen_type = "PCA")))
    calls
  }

  expect_identical(count(NA_integer_), n_chunks)
  expect_identical(count(3L), n_chunks + 1L)
  expect_identical(count(n_chunks), n_chunks + 1L)
})


test_that("a redrawn chunk leaves the other chunks' draws untouched", {
  withr::local_seed(1)
  # The retry runs on the failing chunk alone, so the chunks that succeeded keep the exact
  # draws of the first attempt; only the redrawn one gets a fresh random-number stream.
  skip_if_not_installed("testthat", "3.2.0")

  old_plan <- future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  real <- .parallel_sim_eig
  size_vec <- .parallel_chunks(40, max(1L, min(40, 20L)))
  failed_rows <- (sum(size_vec[1:2]) + 1L):sum(size_vec[1:3])

  run <- function(fail_on) {
    calls <- 0L
    local_mocked_bindings(
      .parallel_sim_eig = function(n_datasets, ...) {
        calls <<- calls + 1L
        if (isTRUE(calls == fail_on)) {
          cli::cli_abort("simulated chunk failure", class = "efa_test_chunk_failure")
        }
        real(n_datasets, ...)
      }
    )
    set.seed(11)
    .parallel_sim_chunks(size_vec, label = "PCA", N = 200, n_vars = 5,
                         eigen_type = 1, cor_method = "pearson")
  }

  clean <- run(NA_integer_)
  broken <- run(3L)

  expect_identical(broken[-failed_rows, ], clean[-failed_rows, ])
  expect_false(identical(broken[failed_rows, ], clean[failed_rows, ]))
})


test_that("the parallel-analysis abort carries the failure that caused it", {
  withr::local_seed(1)
  skip_if_not_installed("testthat", "3.2.0")

  old_plan <- future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  local_mocked_bindings(
    .parallel_sim_eig = function(n_datasets, ...) {
      cli::cli_abort("no usable draw", class = "efa_test_sim_failure")
    }
  )

  cnd <- expect_error(
    .parallel_sim_chunks(.parallel_chunks(4, 2), label = "PCA", N = 200, n_vars = 5,
                         eigen_type = 1, cor_method = "pearson", max_tries = 3L),
    class = "efa_parallel_sim_failed")
  expect_s3_class(cnd$parent, "efa_test_sim_failure")
})


test_that("a failing parallel backend is retried and reported the same way", {
  # A chunk reports its own failure, so what the batch-level retry covers is the backend
  # itself -- a lost worker, say. It must reach the same classed abort, not leak out raw.
  skip_if_not_installed("testthat", "3.2.0")

  local_mocked_bindings(
    future_lapply = function(...) {
      cli::cli_abort("the workers are gone", class = "efa_test_backend_failure")
    },
    .package = "future.apply")

  cnd <- expect_error(
    .parallel_sim_chunks(.parallel_chunks(4, 2), label = "SMCs", N = 200, n_vars = 5,
                         eigen_type = 2, cor_method = "pearson", max_tries = 2L),
    class = "efa_parallel_sim_failed")
  expect_s3_class(cnd$parent, "efa_test_backend_failure")
})


test_that("a seeded efa_parallel run is invariant to the number of workers", {
  skip_on_cran()
  skip_if_not_slow()
  skip_if_not(testthat::is_checking(), "multisession workers load the installed build")
  # End-to-end counterpart to the chunk-vector test above: the same set.seed() must give
  # the same reference eigenvalues sequentially and on a two-worker multisession plan.
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)

  run <- function() {
    set.seed(2024)
    suppressWarnings(suppressMessages(
      efa_parallel(n_obs = 300, n_vars = 8, n_datasets = 60, eigen_type = "PCA")))
  }

  future::plan(future::sequential)
  one <- run()

  future::plan(future::multisession, workers = 2)
  two <- run()

  # `results[[1]]$references` holds the simulated reference eigenvalues (means and
  # percentiles), which is what the chunk streams determine. Bit-for-bit equality is not
  # asserted: the workers are separate processes whose BLAS/LAPACK may sum in a different
  # order.
  expect_equal(one$results[[1]]$references, two$results[[1]]$references,
               tolerance = 1e-10)
  expect_equal(one$n_factors, two$n_factors)
})


test_that(".parallel_summarise uses stats::quantile for the percentile series", {
  set.seed(42)
  eig_vals <- matrix(stats::rnorm(1000 * 4), nrow = 1000, ncol = 4)

  res <- .parallel_summarise(eig_vals, percent = 95, n_vars = 4)
  expect_equal(dim(res), c(4, 2))
  expect_equal(res[, 1], colMeans(eig_vals))
  for (root in 1:4) {
    expect_equal(res[root, 2],
                 stats::quantile(eig_vals[, root], probs = 0.95, names = FALSE))
  }

  # multiple percentiles produce one column each
  res2 <- .parallel_summarise(eig_vals, percent = c(50, 95), n_vars = 4)
  expect_equal(dim(res2), c(4, 3))
  for (root in 1:4) {
    expect_equal(res2[root, 2:3],
                 stats::quantile(eig_vals[, root], probs = c(0.5, 0.95),
                                 names = FALSE))
  }

  # a NA/NaN simulated eigenvalue is tolerated, not turned into a hard error
  eig_na <- eig_vals
  eig_na[1, 1] <- NA
  expect_no_error(res_na <- .parallel_summarise(eig_na, percent = 95, n_vars = 4))
  expect_equal(res_na[1, 2],
               stats::quantile(eig_na[, 1], probs = 0.95, names = FALSE,
                               na.rm = TRUE))
})

test_that(".determine_factors retains all components and warns when no crossing", {
  # every real eigenvalue exceeds its reference: the rule finds no crossing, so
  # instead of a silent NA it retains all tested components and flags the boundary
  eigvals_real <- matrix(c(3, 2, 1.5), ncol = 1)
  results <- cbind(c(2, 1, 0.5), c(2.5, 1.2, 0.6))
  colnames(results) <- c("Means", "95 Percentile")

  for (rule in c("means", "percentile", "crawford")) {
    expect_warning(
      n_fac <- .determine_factors(rule, eigvals_real, results, percent = 95),
      class = "efa_parallel_no_crossing"
    )
    expect_equal(n_fac, nrow(eigvals_real), info = rule)
  }
})

test_that(".determine_factors returns a normal crossing and 0 without the warning", {
  results <- cbind(c(1, 1, 1), c(1.2, 1.2, 1.2))
  colnames(results) <- c("Means", "95 Percentile")

  # first eigenvalue exceeds the reference, the second does not -> retain 1
  expect_no_warning(
    n1 <- .determine_factors("means", matrix(c(3, 0.5, 0.2), ncol = 1),
                             results, percent = 95),
    class = "efa_parallel_no_crossing"
  )
  expect_equal(n1, 1)

  # "crawford": the 95th percentile for the first eigenvalue, the mean for the later ones
  expect_equal(.determine_factors("crawford", matrix(c(1.1, 1.1, 0.8), ncol = 1),
                                  results, percent = 95), 0)
  expect_equal(.determine_factors("crawford", matrix(c(1.3, 1.1, 0.6), ncol = 1),
                                  results, percent = 95), 2)

  # the first eigenvalue is already at/below the reference -> retain 0
  expect_no_warning(
    n0 <- .determine_factors("means", matrix(c(0.5, 0.4, 0.3), ncol = 1),
                             results, percent = 95),
    class = "efa_parallel_no_crossing"
  )
  expect_equal(n0, 0)
})

test_that("the compiled Pearson reference is a Wishart draw on the stats::rWishart() stream", {
  # The compiled .parallel_sim() draws each null-model correlation matrix from its Wishart
  # sampling distribution with the Bartlett draw order of stats::rWishart(). Under one seed
  # its eigenvalues must therefore equal a recompute from stats::rWishart() with N - 1
  # degrees of freedom, rescaled with stats::cov2cor(), up to the different linear-algebra
  # routines of the two computations.
  N <- 60; p <- 5; nd <- 3

  set.seed(101)
  e_fast <- .parallel_sim(nd, p, N, 1L)

  set.seed(101)
  e_wishart <- t(vapply(seq_len(nd), function(i) {
    W <- stats::rWishart(1L, N - 1, diag(p))[, , 1]
    eigen(stats::cov2cor(W), symmetric = TRUE, only.values = TRUE)$values
  }, numeric(p)))

  expect_equal(e_fast, e_wishart, tolerance = 1e-10)
})

test_that("the Wishart reference has the distribution of correlated raw data", {
  skip_on_cran()
  # The compiled draw replaces correlating N simulated normal cases. Both must give the
  # same distribution of reference eigenvalues: the mean PCA and SMC eigenvalues of the
  # two simulations agree within four Monte Carlo standard errors. N is close to p, where
  # a wrong number of degrees of freedom would show most clearly.
  N <- 10; p <- 5; nd <- 4000

  set.seed(505)
  wishart <- .parallel_sim(nd, p, N, 3L, nd * 10L)
  raw <- t(vapply(seq_len(nd), function(i) {
    R <- stats::cor(matrix(stats::rnorm(N * p), N, p))
    R_smc <- R
    diag(R_smc) <- .smc_start(R)
    c(eigen(R, symmetric = TRUE, only.values = TRUE)$values,
      eigen(R_smc, symmetric = TRUE, only.values = TRUE)$values)
  }, numeric(2 * p)))

  se <- sqrt((apply(wishart, 2, stats::var) + apply(raw, 2, stats::var)) / nd)
  expect_lt(max(abs(colMeans(wishart) - colMeans(raw)) / se), 4)
})

test_that(".parallel_sim_eig draws its rank-method reference from the shared kernel", {
  # The rank-method PCA path never rejects a draw, so its reference eigenvalues must match a
  # direct per-draw recompute through the shared kernel under the same random-number stream
  # -- a guard that the draw routes through .simulate_cfm_mvn().
  N <- 60; p <- 5; nd <- 4

  set.seed(202)
  got <- .parallel_sim_eig(nd, n_vars = p, N = N, eigen_type = 1L,
                           cor_method = "spearman")

  set.seed(202)
  want <- t(vapply(seq_len(nd), function(i) {
    eigen(stats::cor(.simulate_cfm_mvn(diag(p), N), method = "spearman"),
          symmetric = TRUE, only.values = TRUE)$values
  }, numeric(p)))

  expect_equal(got, want, tolerance = fp_tol)
})

test_that("the PCA and SMC series are taken from one set of simulated datasets", {
  withr::local_seed(1)
  # PCA and SMC differ only in the diagonal put into the same simulated correlation matrix,
  # so asking for both must simulate n_datasets datasets, not 2 * n_datasets. Counted at the
  # kernel rather than by restating the branch, so a call site that reverted to two
  # independent simulations would fail here.
  skip_if_not_installed("testthat", "3.2.0")

  # The mock counts draws in this process, so the chunks have to resolve here.
  old_plan <- future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  real <- .parallel_sim
  n_datasets <- 20
  n_chunks <- length(.parallel_chunks(n_datasets, max(1L, min(n_datasets, 20L))))

  traced <- function(eigen_type) {
    drawn <- 0L
    types <- numeric(0)
    local_mocked_bindings(
      .parallel_sim = function(n_datasets, n_vars, N, eigen_type, maxit) {
        drawn <<- drawn + n_datasets
        types <<- c(types, eigen_type)
        real(n_datasets, n_vars, N, eigen_type, maxit)
      })
    set.seed(3)
    suppressWarnings(suppressMessages(
      efa_parallel(n_obs = 200, n_vars = 5, n_datasets = n_datasets,
                   eigen_type = eigen_type)))
    list(drawn = drawn, types = types)
  }

  pca <- traced("PCA")
  expect_identical(pca$drawn, n_datasets)
  expect_equal(pca$types, rep(1, n_chunks))

  smc <- traced("SMC")
  expect_identical(smc$drawn, n_datasets)
  expect_equal(smc$types, rep(2, n_chunks))

  both <- traced(c("PCA", "SMC"))
  expect_identical(both$drawn, n_datasets)
  expect_equal(both$types, rep(3, n_chunks))

  # the default set adds "EFA", which fits a model per dataset and draws its own
  all_three <- traced(c("PCA", "SMC", "EFA"))
  expect_identical(all_three$drawn, n_datasets)
  expect_equal(all_three$types, rep(3, n_chunks))
})

test_that("the shared draw feeds both series with the eigenvalues each would get alone", {
  # The shared kernel run must return exactly the two series the single-type runs produce
  # from the same random-number stream: the PCA eigenvalues in the first n_vars columns and
  # the SMC eigenvalues in the next, replicate by replicate.
  N <- 200L; p <- 6L; nd <- 25L

  set.seed(4)
  shared <- .parallel_sim(nd, p, N, 3L, nd * 10L)
  set.seed(4)
  pca_only <- .parallel_sim(nd, p, N, 1L, nd * 10L)
  set.seed(4)
  smc_only <- .parallel_sim(nd, p, N, 2L, nd * 10L)

  expect_identical(dim(shared), c(nd, 2L * p))
  expect_identical(shared[, seq_len(p)], pca_only)
  expect_identical(shared[, p + seq_len(p)], smc_only)
})

test_that("a draw the SMC series cannot use is discarded for the PCA series too", {
  # A simulated correlation matrix with no inverse yields no squared multiple correlations,
  # and the draw is then dropped from both series so that they stay paired. Admissible input
  # essentially never produces such a matrix, so the rejection is forced here, on the
  # rank-based route where it is taken in R.
  skip_if_not_installed("testthat", "3.2.0")

  N <- 60; p <- 5
  real <- .smc_start

  set.seed(606)
  clean <- .parallel_sim_eig(4, n_vars = p, N = N, eigen_type = 3L,
                             cor_method = "spearman")

  calls <- 0L
  local_mocked_bindings(
    .smc_start = function(R, ...) {
      calls <<- calls + 1L
      if (calls == 2L) stop("singular simulated matrix")
      real(R, ...)
    })
  set.seed(606)
  rejected <- .parallel_sim_eig(3, n_vars = p, N = N, eigen_type = 3L,
                                cor_method = "spearman")

  # the second draw is gone from both halves, and the third took its place in both
  expect_identical(rejected[1L, ], clean[1L, ])
  expect_identical(rejected[2L, ], clean[3L, ])
  expect_identical(rejected[3L, ], clean[4L, ])
})

test_that(".parallel_EFA_sim draws its reference matrices by correlation method", {
  # A Pearson reference matrix comes from stats::rWishart(), as in the compiled path; a
  # rank-method reference correlates data drawn with the shared kernel. Under a fixed seed
  # the eigenvalues equal a direct recompute that draws the same way.
  N <- 60; p <- 5; nd <- 2
  efa_eigen <- function(R) {
    suppressWarnings(suppressMessages(efa_fit(R, n_factors = 1, n_obs = N)$final_eigen))
  }

  set.seed(303)
  got <- .parallel_EFA_sim(nd, n_vars = p, N = N, n_factors = 1,
                           cor_method = "pearson")
  set.seed(303)
  want <- t(vapply(seq_len(nd), function(i) {
    efa_eigen(stats::cov2cor(stats::rWishart(1L, N - 1, diag(p))[, , 1]))
  }, numeric(p)))
  expect_equal(got, want)

  set.seed(304)
  got <- .parallel_EFA_sim(nd, n_vars = p, N = N, n_factors = 1,
                           cor_method = "spearman")
  set.seed(304)
  want <- t(vapply(seq_len(nd), function(i) {
    efa_eigen(stats::cor(.simulate_cfm_mvn(diag(p), N), method = "spearman"))
  }, numeric(p)))
  expect_equal(got, want)
})

# `n` cases on `p` items of one factor (loadings .7), cut at 15% or 85%, so that every second item
# is skewed in the opposite direction.
sim_mixed_skew <- function(n, p) {
  z <- .7 * stats::rnorm(n) + sqrt(1 - .7^2) * matrix(stats::rnorm(n * p), n)
  cut_at <- stats::qnorm(rep_len(c(.15, .85), p))
  x <- 1 * (z > rep(cut_at, each = n))
  colnames(x) <- paste0("i", seq_len(p))
  x
}

test_that("with polychoric correlations, items skewed in opposite directions give one factor", {
  withr::local_seed(1)
  x <- sim_mixed_skew(1000, 8)
  # Pearson correlations of these items have a second factor of item difficulty
  expect_gt(efa_parallel(x, n_datasets = 100)$n_factors[["PCA"]], 1)
  pa <- suppressWarnings(efa_parallel(x, n_datasets = 40, cor_method = "tetra",
                                      eigen_type = c("PCA", "SMC", "EFA")),
                         classes = "efa_cor_zero_cell")
  expect_identical(pa$n_factors[["PCA"]], 1)
  expect_identical(pa$settings$cor_method, "tetra")
  expect_match(pa$subtitle, "40 permuted datasets", fixed = TRUE)

  # the observed eigenvalues are those of the polychoric matrix
  R <- .polychoric(x, label_acov = FALSE)$R
  expect_equal(.retention_record(pa, "PCA")$y,
               eigen(R, symmetric = TRUE, only.values = TRUE)$values)
})

test_that("the polychoric reference permutes the observed values and keeps the missing ones", {
  withr::local_seed(1)
  x <- sim_mixed_skew(150, 4)
  x[cbind(1:60, rep_len(1:4, 60))] <- NA
  seen <- list()
  real <- .polychoric_cpp
  local_mocked_bindings(.polychoric_cpp = function(x, ...) {
    seen[[length(seen) + 1L]] <<- x
    real(x, ...)
  })
  set.seed(1)
  got <- .parallel_sim_eig(3, n_vars = 4, N = 150, eigen_type = 3, cor_method = "tetra",
                           perm_data = x)
  expect_length(seen, 3)
  for (y in seen) {
    expect_identical(is.na(y), is.na(x))
    expect_equal(colSums(y, na.rm = TRUE), colSums(x, na.rm = TRUE))
    expect_false(all(y == x, na.rm = TRUE))
  }
  expect_false(identical(seen[[1]], seen[[2]]))
  R <- .polychoric(seen[[2]], label_acov = FALSE)$R
  expect_equal(got[2, 1:4], eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  diag(R) <- .smc_start(R)
  expect_equal(got[2, 5:8], eigen(R, symmetric = TRUE, only.values = TRUE)$values)
})

test_that("a reference matrix is smoothed as the observed matrix", {
  # few cases and many skewed binary items: the tetrachoric matrix has clearly negative
  # eigenvalues
  withr::local_seed(1)
  x <- sim_mixed_skew(60, 12)
  R <- NULL
  real <- .polychoric_cpp
  local_mocked_bindings(.polychoric_cpp = function(...) {
    out <- real(...)
    R <<- out$R
    out
  })
  got <- .parallel_sim_eig(1, n_vars = 12, N = 60, eigen_type = 1, cor_method = "tetra",
                           perm_data = x)
  expect_lt(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), -.01)
  smoothed <- .screen_cor(R)
  expect_identical(smoothed$status, "smoothed")
  expect_equal(got[1, ], eigen(smoothed$R, symmetric = TRUE, only.values = TRUE)$values)
})

test_that("polychoric parallel analysis uses the cases of `use` and gives no warning on N", {
  withr::local_seed(1)
  x <- GRiPS_raw[1:300, 1:5]
  x[cbind(1:50, rep_len(1:5, 50))] <- NA
  permuted <- NULL
  local_mocked_bindings(.parallel_sim_chunks = function(size_vec, ..., perm_data) {
    permuted <<- perm_data
    matrix(1, sum(size_vec), 5)
  })
  expect_no_warning(efa_parallel(x, n_datasets = 2, cor_method = "poly"))
  expect_identical(permuted, data.matrix(x))
  expect_no_warning(efa_parallel(x, n_datasets = 2, cor_method = "poly", use = "complete.obs"))
  expect_identical(permuted, data.matrix(x[stats::complete.cases(x), ]))
})

test_that("polychoric parallel analysis needs raw data", {
  expect_error(efa_parallel(test_models$baseline$cormat, n_obs = 500, cor_method = "poly"),
               class = "efa_cor_method_unsupported")
  expect_error(efa_parallel(n_obs = 500, n_vars = 5, cor_method = "tetra"),
               class = "efa_cor_method_unsupported")
})

test_that("permuted data without a correlation matrix are drawn again, with a limit", {
  withr::local_seed(1)
  x <- GRiPS_raw[1:200, 1:4]
  real <- .polychoric_cpp
  no_matrix <- list(R = matrix(NA_real_, 4, 4))
  # `fails(i)`: does draw i (after the observed matrix) have no correlation matrix?
  run <- function(fails, ...) {
    draws <- -1L
    local_mocked_bindings(.polychoric_cpp = function(...) {
      draws <<- draws + 1L
      if (draws > 0L && fails(draws)) no_matrix else real(...)
    })
    efa_parallel(x, n_datasets = 40, cor_method = "poly", ...)
  }
  expect_no_warning(run(\(i) i == 3L))
  expect_warning(pa <- run(\(i) i %% 4L == 0L), class = "efa_parallel_redrawn")
  expect_identical(pa$settings$n_datasets, 40)
  expect_warning(run(\(i) i %% 4L == 0L, eigen_type = "EFA"), class = "efa_parallel_redrawn")
  # the limit counts the failures in a row, not all failures of a chunk
  draws <- 0L
  local_mocked_bindings(.polychoric_cpp = function(...) {
    draws <<- draws + 1L
    if (draws %% 2L == 1L) no_matrix else real(...)
  })
  eig <- .parallel_sim_eig(30, n_vars = 4, N = 200, eigen_type = 1, cor_method = "poly",
                           perm_data = data.matrix(x))
  expect_identical(attr(eig, "n_redrawn"), 30L)
  expect_error(run(\(i) TRUE), class = "efa_parallel_sim_failed")
  expect_error(run(\(i) TRUE, eigen_type = "EFA"), class = "efa_parallel_sim_failed")
})

test_that("a seeded polychoric run does not depend on the number of workers", {
  run_reporting <- function(n_workers) {
    testthat::local_mocked_bindings(nbrOfWorkers = function(...) n_workers, .package = "future")
    set.seed(2024)
    efa_parallel(GRiPS_raw[1:200, 1:4], n_datasets = 24, cor_method = "poly")
  }
  expect_equal(run_reporting(1L)$results, run_reporting(4L)$results)
})

test_that("the polychoric reference is close to that of psych::fa.parallel()", {
  skip_if_not_slow()
  skip_if_not_installed("psych")
  # psych resamples the values of each item with replacement; here they are permuted. Both
  # remove the associations, so the mean eigenvalues agree up to simulation error.
  x <- GRiPS_raw[, 1:6]
  set.seed(42)
  ours <- efa_parallel(x, n_datasets = 200, cor_method = "poly")
  invisible(utils::capture.output(
    theirs <- suppressMessages(suppressWarnings(
      psych::fa.parallel(x, fa = "pc", n.iter = 50, cor = "poly", sim = FALSE, plot = FALSE)))))
  expect_equal(.retention_record(ours, "PCA")$references$Means, as.numeric(theirs$pc.simr),
               tolerance = .02)
  expect_equal(ours$n_factors[["PCA"]], theirs$ncomp)
})

if (is_slow_test()) {
  rm(pa_cor, pa_cor_pca, pa_raw, pa_nodat, pa_means, pa_perc)
}
rm(burt)
