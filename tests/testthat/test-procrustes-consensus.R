# Property tests for the internal GPA-consensus engine that backs
# efa_group()'s consensus alignment: symmetry across the m inputs, agreement
# with a hand-coded Gower (1975) GPA loop, and stationary-point convergence.

gpa_consensus_target <- EFAtools:::.gpa_consensus_target

# Synthetic m-list around a simple-structure L_true with random per-imputation
# orthogonal unrotations + small noise. Inputs are kept small to minimise
# test runtime.
.make_imp_list <- function(m, p, k, sigma = 0, seed = 1L) {
  withr::local_seed(seed)
  L_true <- matrix(0, p, k)
  per <- p %/% k
  for (j in seq_len(k)) {
    L_true[((j - 1L) * per + 1L):(j * per), j] <- runif(per, 0.6, 0.8)
  }
  unrot <- lapply(seq_len(m), function(d) {
    L_true %*% qr.Q(qr(matrix(rnorm(k * k), k, k))) +
      matrix(rnorm(p * k, sd = sigma), p, k)
  })
  list(L_true = L_true, unrot = unrot)
}


test_that(".gpa_consensus_target is symmetric in its m inputs (orthogonal)", {
  d <- .make_imp_list(m = 3L, p = 8L, k = 2L, sigma = 0.02, seed = 11)
  fit1 <- gpa_consensus_target(d$unrot, start = d$L_true)
  perm <- c(3L, 1L, 2L)
  fit2 <- gpa_consensus_target(d$unrot[perm], start = d$L_true)
  expect_equal(unname(fit1$target), unname(fit2$target), tolerance = 1e-7)
})


test_that("consensus target is a fixed point of one more centroid update", {
  d <- .make_imp_list(m = 3L, p = 8L, k = 2L, sigma = 0.03, seed = 31)
  tol <- 1e-8
  fit <- gpa_consensus_target(d$unrot, tol = tol)
  expect_true(fit$converged)
  next_aligned <- lapply(d$unrot, function(L) {
    efa_procrustes(L, fit$target, rotation = "orthogonal")$loadings
  })
  centroid_next <- Reduce(`+`, next_aligned) / length(next_aligned)
  rel <- norm(unname(centroid_next) - unname(fit$target), type = "F") /
    (norm(unname(fit$target), type = "F") + 1e-12)
  expect_lt(rel, 100 * tol)
})


test_that("orthogonal consensus matches a hand-coded Gower 1975 GPA loop (m = 2)", {
  # Independent reference: alternate orthogonal Procrustes per d, then
  # arithmetic-mean centroid. Same limit at the convergence tolerance.
  d <- .make_imp_list(m = 2L, p = 8L, k = 2L, sigma = 0.05, seed = 37)
  fit <- gpa_consensus_target(d$unrot, tol = 1e-12)
  target <- d$unrot[[1L]]
  for (it in seq_len(200L)) {
    aligned <- lapply(d$unrot, function(L) {
      s <- svd(crossprod(L, target))
      L %*% (s$u %*% t(s$v))
    })
    new_target <- Reduce(`+`, aligned) / length(aligned)
    rel <- norm(new_target - target, type = "F") /
      (norm(target, type = "F") + 1e-12)
    target <- new_target
    if (rel < 1e-12) break
  }
  expect_equal(unname(fit$target), unname(target), tolerance = 1e-8)
})


test_that("the consensus reports non-convergence at its iteration cap", {
  d <- .make_imp_list(m = 3L, p = 8L, k = 2L, sigma = 0.05, seed = 41)
  fit <- gpa_consensus_target(d$unrot, max_iter = 1L)
  expect_false(fit$converged)
  expect_identical(fit$iterations, 1L)
  expect_named(fit, c("converged", "iterations", "loss", "target", "aligned_loadings"))
  expect_equal(fit$loss, mean(vapply(fit$aligned_loadings,
                                     function(L) sum((L - fit$target)^2), numeric(1))),
               tolerance = 1e-12)
})
