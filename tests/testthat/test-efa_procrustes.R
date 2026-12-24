
# EFAs of ten similar datasets (bootstrap samples of DOSPERT_raw). Only the first two are
# read by the blocks that run everywhere; samples 3..10 feed the warm-start comparison
# alone, which is skip_on_cran(). Each is a six-factor ML fit with promax on 3,123 x 30
# rows, so they are fitted on first request rather than up front.
#
# The resample row indices are drawn eagerly, in the original order and under the original
# seed, and only the fits are deferred. That keeps every fixture byte-identical to the
# eager version: an ML extraction with promax draws no random numbers, so interleaving the
# draws with the fits never mattered (verified against the eager construction).
withr::local_seed(42)
boot_rows <- lapply(1:10, function(x) sample(1:nrow(DOSPERT_raw), replace = TRUE))

efa_at <- local({
  cache <- vector("list", 10)
  function(d) {
    if (is.null(cache[[d]])) {
      cache[[d]] <<- efa_fit(DOSPERT_raw[boot_rows[[d]], ], n_factors = 6, estimator = "ML",
                             rotation = "promax")
    }
    cache[[d]]
  }
})

unrot_loadings <- function(d) efa_at(d)$unrot_loadings
rot_loadings <- function(d) efa_at(d)$rot_loadings


test_that("efa_procrustes matches psych::Procrustes and GPArotation::targetQ outputs", {
  skip_on_cran()
  skip_if_not_installed("psych")
  expect_equal(
    psych::Procrustes(unrot_loadings(2), rot_loadings(1))$loadings,
    efa_procrustes(unrot_loadings(2), rot_loadings(1))$loadings,
    ignore_attr = TRUE
    )
  # The default single start of GPArotation::targetQ() is itself trapped in a
  # local minimum on this matrix; random starts are needed for it to reach the
  # global oblique target-rotation optimum that efa_procrustes() finds.
  skip_if_not_installed("GPArotation")
  set.seed(42)
  oracle <- suppressWarnings(
    GPArotation::targetQ(unrot_loadings(2), Target = rot_loadings(1),
                         randomStarts = 20)
  )
  expect_equal(
    oracle$loadings,
    efa_procrustes(unrot_loadings(2), rot_loadings(1), rotation = "oblique")$loadings,
    tolerance = 1e-3,
    ignore_attr = TRUE
  )
})


test_that("oblique efa_procrustes recovers a known oblique transform from its default start", {
  skip_on_cran()

  # Self-recovery: with A = L0 %*% t(T0) and target L0, the oblique optimum is T0
  # with objective 0. The default warm orthogonal-Procrustes start lands in the
  # global basin and recovers the generating loadings and factor correlations.
  L0 <- matrix(0, 9, 3)
  L0[1:3, 1] <- c(.75, .70, .65)
  L0[4:6, 2] <- c(.72, .68, .62)
  L0[7:9, 3] <- c(.80, .74, .66)
  L0[1, 2] <- .15; L0[5, 3] <- .12; L0[8, 1] <- .10
  Phi0 <- matrix(c(1, .3, .2, .3, 1, .25, .2, .25, 1), 3)
  T0 <- chol(Phi0)                       # unit-norm columns; t(T0) %*% T0 == Phi0
  A <- L0 %*% t(T0)

  fit <- efa_procrustes(A, target = L0, rotation = "oblique")

  expect_lt(fit$value, 1e-6)
  expect_true(fit$convergence)
  expect_equal(unclass(fit$loadings), L0, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(fit$Phi, Phi0, tolerance = 1e-4, ignore_attr = TRUE)

  # matches the GPArotation target-rotation oracle on the same clean problem
  skip_if_not_installed("GPArotation")
  oracle <- GPArotation::targetQ(A, Target = L0)
  expect_equal(unclass(fit$loadings), unclass(oracle$loadings),
               tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("oblique efa_procrustes warm start escapes identity-start local minima", {
  skip_on_cran()

  # On the 6-factor bootstrap loadings the identity start is trapped in poor local
  # minima (still reporting convergence) for some matrices; the default warm
  # orthogonal-Procrustes start reaches a far lower target-criterion value.
  target <- rot_loadings(1)
  warm <- vapply(2:10, function(d)
    efa_procrustes(unrot_loadings(d), target = target, rotation = "oblique")$value,
    numeric(1))
  identity_start <- vapply(2:10, function(d)
    efa_procrustes(unrot_loadings(d), target = target, rotation = "oblique",
               t_init = diag(6))$value,
    numeric(1))

  # The default start is never worse than the identity start. Where the two starts land in
  # the same basin the objectives differ only by the solver's own stopping slack: the
  # projected-gradient norm is driven below oblique_eps = 1e-5, and at a flat oblique optimum
  # the corresponding objective gap is ||g||^2 / (2 * lambda), which for a small curvature
  # lambda can exceed 1e-16-scale rounding by several orders. The slack is therefore stated
  # at the solver's own resolution rather than at machine precision -- this is an all() over
  # nine bootstrap matrices, so a single such tie would otherwise fail it. The contract is
  # "never worse", which the >1-unit rescue asserted next shows is not vacuous.
  expect_true(all(warm <= identity_start + 1e-4))
  # ... and rescues at least one matrix the identity start traps badly
  expect_gt(max(identity_start - warm), 1)
})

test_that("oblique multi-start selection keeps the lowest objective, not the converged one", {
  # A converged suboptimal local minimum must not be preferred over a strictly
  # better but not-yet-converged fit. Use a reflected-factor stationary point
  # (a genuine converged local minimum) as the primary start, then let the random
  # starts reach the global optimum under a budget too small to converge there.
  set.seed(6)
  k <- 2
  p <- 8
  L0 <- matrix(runif(p * k, -.1, .1), p, k)
  for (j in seq_len(k)) L0[((j - 1) * 4 + 1):(j * 4), j] <- runif(4, .5, .85)
  T0 <- chol(matrix(c(1, .7, .7, 1), 2))
  A <- L0 %*% t(T0)

  # a converged suboptimal stationary point (objective ~2.13 vs 0 at the global)
  trapped <- efa_procrustes(A, target = L0, rotation = "oblique",
                        t_init = T0 %*% diag(c(-1, 1)), oblique_maxit = 1000)$T

  set.seed(2)
  fit <- efa_procrustes(A, target = L0, rotation = "oblique", t_init = trapped,
                    oblique_random_starts = 12, oblique_screen_keep = 12,
                    oblique_maxit = 3, oblique_triage_maxit = 2)

  # the returned fit is the minimum-objective start ...
  expect_equal(fit$value, min(fit$all_values))
  expect_lt(fit$value, 0.5)
  # ... even though the primary start (index 1) converged at a much higher
  # objective: a convergence-first rule would have returned that worse solution.
  expect_true(as.logical(fit$all_converged[1]))
  expect_gt(fit$all_values[1], fit$value + 0.5)
})


test_that("efa_procrustes rejects invalid matrices and oblique controls", {
  A <- rot_loadings(1)

  expect_error(efa_procrustes("a", A), class = "efa_not_matrix")
  expect_error(efa_procrustes(A, replace(A, 1, NA)), class = "efa_nonfinite")
  expect_error(efa_procrustes(matrix(numeric(0), 0, 0), A), class = "efa_empty_matrix")

  # the oblique control checks run only on the oblique branch
  ob <- function(...) efa_procrustes(A, A, rotation = "oblique", ...)
  expect_error(ob(oblique_maxit = 2.5), class = "efa_not_integer")
  # a whole number beyond the integer range is out of range, not a base coercion error
  expect_error(ob(oblique_maxit = 1e12), class = "efa_out_of_range")
  expect_error(ob(oblique_eps = -1), class = "efa_out_of_range")
  expect_error(ob(oblique_eps = c(1, 2)), class = "efa_not_scalar")
  expect_error(ob(oblique_normalize = "y"), class = "efa_not_flag")

  k <- ncol(A)
  T_zero <- diag(k)
  T_zero[, 1] <- 0
  expect_error(ob(t_init = T_zero), class = "efa_zero_column")
  # nonzero columns throughout, but rank k - 1
  T_sing <- diag(k)
  T_sing[, k] <- T_sing[, 1]
  expect_error(ob(t_init = T_sing), class = "efa_singular")
})


test_that("the same items in another order are an error", {
  target <- population_models$loadings$baseline
  rownames(target) <- paste0("i", seq_len(nrow(target)))
  rev_rows <- target[rev(rownames(target)), ]
  for (rotation in c("orthogonal", "oblique")) {
    expect_error(efa_procrustes(rev_rows, target, rotation = rotation),
                 class = "efa_item_order")
  }
  expect_error(PROCRUSTES(rev_rows, target), class = "efa_item_order")
  # rows in the same order, and names that say nothing about the order
  expect_lt(efa_procrustes(rev_rows[rownames(target), ], target)$value, 1e-20)
  expect_s3_class(efa_procrustes(unname(rev_rows), target), "efa_procrustes")
  rownames(rev_rows) <- paste0("x", seq_len(nrow(target)))
  expect_s3_class(efa_procrustes(rev_rows, target), "efa_procrustes")

  # the message names the arguments and shows how to reorder the rows
  expect_snapshot(efa_procrustes(target[rev(rownames(target)), ], target), error = TRUE)
})


test_that("S is rejected unless it is crossprod(A)", {
  A <- unrot_loadings(2)
  target <- rot_loadings(1)
  S_ok <- crossprod(A)
  # symmetric, correctly sized, and a perfectly plausible slip: the cross-product of a
  # different group's loadings. It enters the oblique criterion and its gradient, so
  # the solver would minimize a different problem and report that problem's value.
  S_wrong <- crossprod(unrot_loadings(1))
  S_asym <- S_ok
  S_asym[1, 2] <- S_asym[1, 2] + 1

  expect_error(efa_procrustes(A, target, rotation = "oblique", s = S_wrong),
               class = "efa_bad_crossprod")
  expect_error(efa_procrustes(A, target, rotation = "oblique", s = S_asym),
               class = "efa_bad_crossprod")
  expect_error(efa_procrustes(A, target, rotation = "oblique", s = S_ok[-1, -1]),
               class = "efa_dim_mismatch")

  # the correct cross-product is accepted, and is only the shortcut it claims to be
  fit_S <- efa_procrustes(A, target, rotation = "oblique", s = S_ok)
  fit_internal <- efa_procrustes(A, target, rotation = "oblique")
  expect_equal(fit_S$value, fit_internal$value, tolerance = 1e-8)
  expect_equal(fit_S$loadings, fit_internal$loadings, tolerance = 1e-6)
})

test_that("S is left unchecked, and unused, on the paths that never consume it", {
  A <- unrot_loadings(2)
  target <- rot_loadings(1)
  S_wrong <- crossprod(unrot_loadings(1))
  A_1 <- A[, 1, drop = FALSE]
  target_1 <- target[, 1, drop = FALSE]

  # Asserted as equality with the same call without S, not merely as the absence of
  # an error: a wrong S must not reach the result on these paths either.

  # orthogonal alignment is closed-form and never sees S ...
  expect_equal(efa_procrustes(A, target, rotation = "orthogonal", s = S_wrong),
               efa_procrustes(A, target, rotation = "orthogonal"))
  # ... a one-factor oblique request is answered with the orthogonal solution ...
  expect_equal(efa_procrustes(A_1, target_1, rotation = "oblique",
                              s = S_wrong[1, 1, drop = FALSE]),
               efa_procrustes(A_1, target_1, rotation = "oblique"))
  # ... and Kaiser normalization changes the loadings, so the solver recomputes the
  # cross-product on the normalized matrix regardless of what was supplied.
  expect_equal(efa_procrustes(A, target, rotation = "oblique", s = S_wrong,
                              oblique_normalize = TRUE, oblique_maxit = 5),
               efa_procrustes(A, target, rotation = "oblique",
                              oblique_normalize = TRUE, oblique_maxit = 5))
})

test_that("the native oblique solver uses only the symmetric part of S", {
  A <- unrot_loadings(2)
  S <- crossprod(A)
  S[1, 2] <- S[1, 2] + 1
  S_sym <- S / 2 + t(S) / 2

  # The quadratic form depends only on the symmetric part of S, and the analytic
  # gradient assumes that same matrix. The registered native entry point enforces
  # this contract when called directly, without the R validator above it.
  native <- .oblique_procrustes(A, rot_loadings(1), S_r = S)
  native_sym <- .oblique_procrustes(A, rot_loadings(1), S_r = S_sym)
  expect_equal(native$value, native_sym$value)
  expect_equal(native$loadings, native_sym$loadings)
})

test_that("smooth Procrustes does not use objective stalling as convergence", {
  set.seed(1)
  A <- matrix(stats::rnorm(24), 8, 3)
  B <- A + matrix(stats::rnorm(24), 8, 3) * 1e-7

  fit <- .oblique_procrustes(A, B, T_init_r = diag(3), eps = 1e-30,
                             maxit = 10L)

  expect_false(fit$convergence)
  expect_gt(10^tail(fit$Table[, "log10_s"], 1), 1e-30)
})

test_that("the oblique multi-start screen scores a start by the objective at that start", {
  # The screen ranks random starts by the objective alone. Under a zero-iteration budget
  # every optimization reports exactly the objective at the start it was handed, so the
  # screened value and the optimized value of each start must agree start for start -- a
  # screen scoring starts by any other quantity would diverge here.
  set.seed(15)
  A <- matrix(stats::rnorm(16), 8, 2)
  B <- A + matrix(stats::rnorm(16, sd = .1), 8, 2)

  set.seed(3)
  fit <- .oblique_procrustes(A, B, random_starts = 8L, screen_keep = 8L,
                             triage_maxit = 0L, maxit = 0L)

  expect_length(fit$screen_values, 8L)
  # screened ascending, so the retained starts are the best-scoring ones
  expect_false(is.unsorted(fit$screen_values))
  optimized <- fit$all_values[match(fit$screen_start_indices, fit$all_start_indices)]
  expect_equal(optimized, fit$screen_values, tolerance = 1e-8)
})

test_that("piecewise-smooth simplimax retains objective-stall convergence", {
  set.seed(1)
  L <- matrix(stats::rnorm(24), 8, 3)
  fit <- .rotate_simplimax_oblq(L, k = nrow(L), eps = 1e-30,
                                normalize = FALSE, random_starts = 0L,
                                maxit = 100L)
  expect_true(fit$convergence)
})


rm(boot_rows, efa_at, unrot_loadings, rot_loadings)

test_that("efa_procrustes returns a classed object with a compact print", {
  # Exact recovery problems: the aligned loadings equal L0 to ~1e-6, so the printed
  # three-decimal values do not depend on the platform. The iteration count of the
  # converged fit can, so it is masked in the snapshot.
  L0 <- matrix(0, 6, 2, dimnames = list(paste0("V", 1:6), c("F1", "F2")))
  L0[1:3, 1] <- c(.8, .7, .6)
  L0[4:6, 2] <- c(.75, .65, .55)
  L0[1, 2] <- .2
  Q <- matrix(c(.6, .8, -.8, .6), 2)          # orthogonal
  Phi0 <- matrix(c(1, .4, .4, 1), 2)
  A_orth <- L0 %*% Q
  A_obl <- L0 %*% t(chol(Phi0))

  orth <- efa_procrustes(A_orth, L0)
  obl <- efa_procrustes(A_obl, L0, rotation = "oblique")
  one <- efa_procrustes(L0[, 1, drop = FALSE], L0[, 1, drop = FALSE],
                        rotation = "oblique")
  stopped <- efa_procrustes(A_obl, L0, rotation = "oblique", oblique_maxit = 1)
  for (x in list(orth, obl, one, stopped)) expect_s3_class(x, "efa_procrustes")
  expect_false(stopped$convergence)
  # Only the two alert lines are of interest here: give the unconverged object the
  # exact solution, so its printed numbers cannot depend on the platform.
  stopped[c("loadings", "Phi", "value")] <- obl[c("loadings", "Phi", "value")]
  stopped$valid <- FALSE

  mask <- function(x) gsub("Converged after [0-9]+ iterations?", "Converged after <n> iterations", x)
  expect_snapshot({
    print(orth)
    print(obl)
    print(one)
    print(stopped)
  }, transform = mask)
})
