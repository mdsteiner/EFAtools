# Analytic expected-information standard errors for the ML solution.

# Independent reference for the correlation-structure information. theta = vec(Lambda) alone (the
# analysed diagonal is fixed at 1, so the uniquenesses are a function of Lambda, not free
# parameters): Gamma is assembled by an elementwise double loop over the pair index using the
# Olkin-Siotani formula, the model Jacobian Delta and the constraint Jacobian by central finite
# differences, and the information Delta' Gamma^-1 Delta is bordered, inverted and scaled by
# 1 / (N - 1). This shares no code with the package's vectorised assembly.
.ref_se_information <- function(L, psi, N) {
  p <- nrow(L); k <- ncol(L); pk <- p * k
  Sigma <- tcrossprod(L); diag(Sigma) <- 1
  prs <- utils::combn(p, 2L); n <- ncol(prs)

  # N Cov(r_ij, r_kl) under normality, one pair combination at a time.
  G <- matrix(0, n, n)
  for (s in seq_len(n)) for (t in seq_len(n)) {
    i <- prs[1, s]; j <- prs[2, s]; kk <- prs[1, t]; l <- prs[2, t]
    G[s, t] <- 0.5 * Sigma[i, j] * Sigma[kk, l] *
      (Sigma[i, kk]^2 + Sigma[i, l]^2 + Sigma[j, kk]^2 + Sigma[j, l]^2) +
      Sigma[i, kk] * Sigma[j, l] + Sigma[i, l] * Sigma[j, kk] -
      Sigma[i, j] * (Sigma[i, kk] * Sigma[i, l] + Sigma[j, kk] * Sigma[j, l]) -
      Sigma[kk, l] * (Sigma[i, kk] * Sigma[j, kk] + Sigma[i, l] * Sigma[j, l])
  }

  # sigma_offdiag(vec Lambda) and the gauge constraint off-diag(Lambda' Psi^-1 Lambda) = 0, both
  # differentiated by central finite differences.
  sig <- function(th) { Lm <- matrix(th, p, k); tcrossprod(Lm)[t(prs)] }
  g <- function(th) { Lm <- matrix(th, p, k); ps <- 1 - rowSums(Lm^2)
                      M <- crossprod(Lm, Lm / ps); M[upper.tri(M)] }
  th0 <- as.vector(L); nc <- k * (k - 1L) / 2L
  Delta <- matrix(0, n, pk); Cmat <- matrix(0, nc, pk); h <- 1e-6
  for (jj in seq_len(pk)) {
    tp <- th0; tp[jj] <- tp[jj] + h; tm <- th0; tm[jj] <- tm[jj] - h
    Delta[, jj] <- (sig(tp) - sig(tm)) / (2 * h)
    if (nc > 0) Cmat[, jj] <- (g(tp) - g(tm)) / (2 * h)
  }

  A <- crossprod(Delta, solve(G, Delta))
  Aug <- if (nc > 0) rbind(cbind(A, t(Cmat)), cbind(Cmat, matrix(0, nc, nc))) else A
  V <- solve(Aug)[seq_len(pk), seq_len(pk), drop = FALSE] / (N - 1)
  se <- sqrt(diag(V))
  # h2_i = rowSums(Lambda^2)_i has gradient 2 Lambda[i, ]; psi_i = 1 - h2_i shares its SE.
  G_h <- matrix(0, p, pk)
  for (i in seq_len(p)) G_h[i, (seq_len(k) - 1L) * p + i] <- 2 * L[i, ]
  list(loadings_se = matrix(se, p, k),
       uniquenesses_se = sqrt(rowSums((G_h %*% V) * G_h)))
}


# Match the columns of B to the columns of A by maximum absolute loading-column correlation,
# returning the permutation and signs that align B to A. Rotated solutions order and sign factors
# arbitrarily across packages and bootstrap replicates, so the rotated SEs must be aligned before
# they are compared.
.align_factor_cols <- function(A, B) {
  k <- ncol(A); perm <- integer(k); sgn <- numeric(k); used <- logical(k)
  for (j in seq_len(k)) {
    cors <- vapply(seq_len(k),
                   function(i) if (used[i]) NA_real_ else stats::cor(A[, j], B[, i]), 0)
    i <- which.max(abs(cors)); perm[j] <- i; sgn[j] <- sign(cors[i]); used[i] <- TRUE
  }
  list(perm = perm, sgn = sgn)
}


# The three-factor information-SE fits on the baseline correlation matrix -- one unrotated, one
# oblimin -- are each needed by more than one block below, and each assembles and inverts a
# 54 x 54 bordered information matrix, so each is computed once and shared. The memoisation is
# lazy so that a block skipped before it asks never pays for the fit, and so that the oblimin fit's
# random rotation starts are drawn at the point in the RNG stream where the first consumer runs.
# N = 20000 makes the orientation of factors 2 and 3 (canonical variances 1.20 and 1.02) determined:
# their angle SD is about .09, against .55 at N = 500, where the unrotated SEs are withheld.
.info_fit_unrot <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 20000,
                        estimator = "ML", rotation = "none", se = "information")
    }
    cache
  }
})

.info_fit_oblq <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 20000,
                        estimator = "ML", rotation = "oblimin", se = "information")
    }
    cache
  }
})


test_that("information SEs match an independent correlation-structure reference", {
  # The two factors carry deliberately different strengths, so the ML canonical variances
  # diag(Lambda' Psi^-1 Lambda) are well separated (4.23 vs 1.16) and the rotational gauge is
  # firmly identified. Equal strengths leave the orientation unpinned, and the unrotated loading
  # SEs then diverge along the gauge -- a regime the path deliberately withholds (see the gauge
  # tests below), which would leave nothing here to compare against the reference.
  L <- matrix(c(0.80, 0.75, 0.70, 0.10, 0.00, 0.20,
                0.10, 0.05, 0.20, 0.55, 0.50, 0.45), 6, 2)
  psi <- 1 - rowSums(L^2)
  fit_out <- list(unrot_loadings = L)

  ours <- EFAtools:::.se_information(fit_out, rot_info = NULL, N = 250, ci = 0.95,
                                     method = "ML")
  ref <- .ref_se_information(L, psi, N = 250)

  expect_equal(unname(ours$SE$unrot_loadings), ref$loadings_se, tolerance = 1e-5)
  expect_equal(unname(ours$SE$uniquenesses), ref$uniquenesses_se, tolerance = 1e-5)
})


test_that("the normal-theory Gamma reproduces the known variance of a correlation", {
  # The diagonal of the Olkin-Siotani covariance is the classical asymptotic variance of a
  # Pearson correlation, N Var(r_ij) = (1 - rho_ij^2)^2, which pins the formula's scale and its
  # pair ordering independently of the off-diagonal terms.
  R <- test_models$baseline$cormat
  prs <- utils::combn(ncol(R), 2L)
  G <- .normal_theory_gamma(R, prs)

  expect_equal(unname(diag(G)), unname((1 - R[t(prs)]^2)^2), tolerance = 1e-12)
  expect_true(isSymmetric(G, tol = 1e-12))
  # It is the covariance of the sample correlations, so it must be positive definite at a
  # positive-definite Sigma.
  expect_gt(min(eigen(G, symmetric = TRUE, only.values = TRUE)$values), 0)
})


test_that("the closed-form information equals Delta' Gamma^-1 Delta", {
  L3 <- cbind(c(.8, .7, .6, .1, 0, .2, .1, .15), c(.1, .2, 0, .7, .65, .6, .1, 0),
              c(0, .1, .3, .1, .2, 0, .5, .45))
  L_small_psi <- L3
  L_small_psi[1, ] <- c(.95, .29, .05)   # uniqueness .01
  for (L in list(L3[, 1, drop = FALSE], L3, L_small_psi)) {
    p <- nrow(L)
    k <- ncol(L)
    pairs <- utils::combn(p, 2L)
    Sigma <- tcrossprod(L)
    diag(Sigma) <- 1
    # column-major vec(Lambda): d sigma_ij = Lambda[j, ] d Lambda[i, ] + Lambda[i, ] d Lambda[j, ]
    Delta <- apply(diag(p * k), 2L, function(e) {
      E <- matrix(e, p, k)
      (tcrossprod(E, L) + tcrossprod(L, E))[t(pairs)]
    })
    dense <- crossprod(Delta, solve(.normal_theory_gamma(Sigma, pairs), Delta))
    expect_equal(.ml_information(L), dense, tolerance = 1e-8, info = k)
  }
})


test_that("information uniqueness and loading SEs agree with the robust sandwich", {
  skip_on_cran()

  # `information` and `sandwich` build the same correlation-structure covariance from different
  # meats -- the normal-theory Gamma at the model-implied Sigma versus the fourth-moment (ADF)
  # Gamma of the observed correlations -- so on multivariate normal data they estimate the same
  # quantity and agree up to finite-sample meat noise. That makes the sandwich an independent
  # check on the uniqueness SEs within the correlation metric. lavaan's default fit is NOT the
  # comparator here: it analyses a covariance structure, so its uniqueness SEs carry the sampling
  # variability of a diagonal that is fixed at 1 in the model EFAtools fits (and under
  # `correlation = TRUE` lavaan derives the uniquenesses and reports their SE as 0). The
  # population has well-separated canonical variances (angle SDs below .01 for factors 1 and 2 and
  # .07 for factors 2 and 3 at this N), so no unrotated SE is withheld.
  set.seed(11)
  R0 <- test_models$case_6b$cormat
  X <- matrix(stats::rnorm(3000 * ncol(R0)), 3000) %*% chol(R0)
  colnames(X) <- colnames(R0)

  fi <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "none", se = "information")
  fs <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "none", se = "sandwich")

  expect_lt(abs(stats::median(fi$SE$uniquenesses / fs$SE$uniquenesses) - 1), 0.1)
  expect_lt(abs(stats::median(fi$SE$unrot_loadings / fs$SE$unrot_loadings) - 1), 0.1)
  expect_gt(stats::cor(c(fi$SE$unrot_loadings), c(fs$SE$unrot_loadings)), 0.9)
})


test_that("single-factor information loading SEs match lavaan's standardized solution", {
  skip_on_cran()
  skip_if_not_installed("lavaan")

  # With one factor there is no rotational indeterminacy, so the loadings are identified (up to
  # sign) the same way in both packages and their SEs are directly comparable. The oracle is the
  # covariance-structure ML fit with the Wishart likelihood (divisor N - 1) and the expected
  # information; the delta-method SEs of its standardized loadings are the correlation-structure
  # SEs. (lavaan 0.7-2 runs GLS under `correlation = TRUE`, so that fit is no oracle.)
  fit <- efa_fit(GRiPS_raw, n_factors = 1, estimator = "ML", rotation = "none",
                 se = "information")

  vn <- colnames(GRiPS_raw)
  mod <- paste0("f =~ ", paste(vn, collapse = " + "))
  lav_fit <- lavaan::cfa(mod, data = as.data.frame(GRiPS_raw), std.lv = TRUE,
                         likelihood = "wishart", information = "expected")
  ss <- lavaan::standardizedSolution(lav_fit)
  ss <- ss[ss$op == "=~", ]; ss <- ss[match(vn, ss$rhs), ]

  # observed agreement: 1e-6 (relative)
  expect_equal(as.vector(fit$SE$unrot_loadings), ss$se, tolerance = 1e-4)
})


test_that("information loading SEs track the bootstrap on an identifiable solution", {
  skip_on_cran()
  skip_if_not_slow()

  # Well-separated three-factor structure at a large N (angle SDs at most .07), so the unrotated
  # solution is cleanly identified and the bootstrap alignment is stable. The data are multivariate
  # normal and the model is correctly specified, the regime in which the expected-information
  # and the bootstrap SE are both consistent and coincide (Yuan & Hayashi, 2006); they are
  # different finite-sample estimators, so they agree in structure (strong correlation)
  # rather than to a tight per-element tolerance.
  set.seed(123)
  R0 <- test_models$case_6b$cormat
  X <- matrix(rnorm(2500 * ncol(R0)), 2500) %*% chol(R0)
  colnames(X) <- colnames(R0)

  fa <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "none", se = "information")
  fb <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "none", se = "np-boot",
                b_boot = 250, seed = 1)

  expect_gt(cor(c(fa$SE$unrot_loadings), c(fb$SE$unrot_loadings)), 0.9)
  expect_lt(abs(median(fa$SE$unrot_loadings / fb$SE$unrot_loadings) - 1), 0.35)
})


test_that("information SEs populate the bootstrap SE/CI schema", {
  R <- test_models$baseline$cormat
  fit <- .info_fit_unrot()

  expect_setequal(names(fit$SE), c("unrot_loadings", "uniquenesses", "communalities"))
  expect_setequal(names(fit$CI), c("unrot_loadings", "uniquenesses", "communalities"))
  expect_null(fit$replicates)

  expect_equal(dim(fit$SE$unrot_loadings), dim(fit$unrot_loadings))
  expect_length(fit$SE$uniquenesses, ncol(R))
  expect_false(anyNA(fit$SE$unrot_loadings))

  # h2 = 1 - psi exactly, so the unrotated path reports the communality SEs it already holds,
  # with the mirrored Wald interval.
  expect_equal(unname(fit$SE$communalities), unname(fit$SE$uniquenesses))
  expect_equal(unname(fit$CI$communalities$upper), unname(1 - fit$CI$uniquenesses$lower))
  expect_equal(unname(fit$CI$communalities$lower), unname(1 - fit$CI$uniquenesses$upper))

  # Wald intervals bracket the point estimates.
  expect_true(all(fit$CI$unrot_loadings$lower <= fit$unrot_loadings))
  expect_true(all(fit$unrot_loadings <= fit$CI$unrot_loadings$upper))
  expect_named(fit$CI$uniquenesses, c("lower", "upper"))
})


test_that("information SEs populate the rotated SE/CI schema under an oblique rotation", {
  withr::local_seed(1)
  R <- test_models$baseline$cormat
  fit <- .info_fit_oblq()

  expect_setequal(names(fit$SE),
                  c("unrot_loadings", "uniquenesses", "rot_loadings",
                    "communalities", "Phi", "Structure"))
  expect_setequal(names(fit$CI),
                  c("unrot_loadings", "uniquenesses", "rot_loadings",
                    "communalities", "Phi", "Structure"))
  expect_null(fit$replicates)

  expect_equal(dim(fit$SE$rot_loadings), dim(fit$rot_loadings))
  expect_equal(dim(fit$SE$Structure), dim(fit$rot_loadings))
  expect_equal(dim(fit$SE$Phi), dim(fit$Phi))
  expect_length(fit$SE$communalities, ncol(R))
  expect_false(anyNA(fit$SE$rot_loadings))

  # The unit diagonal of Phi is fixed, so it carries no sampling variance.
  expect_true(all(diag(fit$SE$Phi) == 0))

  # Wald intervals bracket every rotated point estimate.
  expect_true(all(fit$CI$rot_loadings$lower <= fit$rot_loadings &
                    fit$rot_loadings <= fit$CI$rot_loadings$upper))
  expect_true(all(fit$CI$Structure$lower <= fit$Structure &
                    fit$Structure <= fit$CI$Structure$upper))
  expect_named(fit$CI$Phi, c("lower", "upper"))

  # h2_i = 1 - psi_i exactly, so the communality and uniqueness are a single estimand up to sign
  # and must carry the same standard error (and a mirrored Wald interval). Both are the ordinary
  # delta method on the loading covariance, so they agree by construction -- under a
  # covariance-structure information the two routes disagreed by up to 18%. The unrotated
  # assembly path is a different one, and pins the same contract in the block above.
  expect_equal(unname(fit$SE$communalities), unname(fit$SE$uniquenesses))
  expect_equal(unname(fit$CI$communalities$upper), unname(1 - fit$CI$uniquenesses$lower))
  expect_equal(unname(fit$CI$communalities$lower), unname(1 - fit$CI$uniquenesses$upper))
})


test_that("an unusable covariance NAs the communality SEs along with the uniqueness SEs", {
  withr::local_seed(1)
  # The post-solve PSD gate leaves a FINITE covariance next to NA marginal SEs (only the marginals
  # are NA-filled). The communalities are a delta method on that covariance, so they must fail
  # closed with it -- otherwise the object ships a finite `SE$communalities` beside an all-NA
  # `SE$uniquenesses` and an all-NA `vcov_unrot_loadings`, contradicting both the one-estimand
  # contract and the "no finite SE next to an NA covariance" invariant.
  R <- test_models$baseline$cormat
  fit <- efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ML", rotation = "oblimin",
                 se = "none")
  fit_out <- list(unrot_loadings = fit$unrot_loadings)
  rot_info <- list(rotation = "oblimin", rotmat = fit$rotmat, rot_loadings = fit$rot_loadings,
                   Phi = fit$Phi, normalize = fit$settings$normalize,
                   crit_args = list(gam = 0, delta = 0.01))

  out <- testthat::with_mocked_bindings(
    suppressWarnings(
      EFAtools:::.se_information(fit_out, rot_info, N = 500, ci = 0.95, method = "ML")),
    .is_psd = function(M) FALSE,
    .package = "EFAtools"
  )

  expect_true(all(is.na(out$SE$uniquenesses)))
  expect_true(all(is.na(out$SE$communalities)))
  expect_true(all(is.na(out$SE$rot_loadings)))
  expect_true(all(is.na(out$vcov_unrot_loadings)))
})


test_that("information SEs under an orthogonal rotation omit Phi and the structure matrix", {
  R <- test_models$baseline$cormat
  fit <- efa_fit(R, n_factors = 3, n_obs = 20000, estimator = "ML", rotation = "varimax",
                 se = "information")

  expect_setequal(names(fit$SE),
                  c("unrot_loadings", "uniquenesses", "rot_loadings", "communalities"))
  expect_null(fit$SE$Phi)
  expect_null(fit$SE$Structure)
  expect_equal(dim(fit$SE$rot_loadings), dim(fit$rot_loadings))
  expect_false(anyNA(fit$SE$rot_loadings))
  expect_false(anyNA(fit$SE$communalities))
})


test_that("the rotated SEs use the criterion parameters of rotate_control()", {
  # The SEs repeat the rotation. With the default `gam` or `delta` the repeated rotation does not
  # give the reported loadings of these fits, so the rotated SEs would be NA.
  R <- test_models$baseline$cormat
  fit <- function(rotation, ...) {
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ML", rotation = rotation,
            se = "information", rotate_control = rotate_control(...), seed = 51)
  }
  expect_false(anyNA(fit("oblimin", gam = 0.4)$SE$rot_loadings))
  expect_false(anyNA(fit("geominQ", delta = 2)$SE$rot_loadings))
})


test_that("information SEs are produced for every supported native rotation", {
  skip_on_cran()
  # The lavaan oracle below validates the SE magnitude for a representative rotation; this guards
  # every native criterion against a wrong criterion mapping in `.rotation_se_method` or a
  # warm-start reproduction failure that would silently degrade its rotated SEs to NA. All eleven
  # mapped rotations are covered: equamax (param = k / (2 p)) and geominT/geominQ (param = delta)
  # are the only entries whose Jacobian parameter is COMPUTED rather than fixed, so a transposed
  # k / p or a drifted delta default would hide there. The bifactor REORDER path is exercised by
  # the next block; this block covers the non-reorder case.
  R <- test_models$baseline$cormat
  orth <- c("varimax", "quartimax", "equamax", "bentlerT", "geominT", "bifactorT")
  oblq <- c("oblimin", "quartimin", "bentlerQ", "geominQ", "bifactorQ")
  for (rot in c(orth, oblq)) {
    # The native criterion rotations run `random_starts` random starts, so without a seed inside
    # the loop which local optimum is tested depends on the RNG state left by the preceding
    # iteration (and by preceding test blocks).
    set.seed(51)
    fit <- efa_fit(R, n_factors = 3, n_obs = 20000, estimator = "ML", rotation = rot,
                   se = "information")
    expect_false(anyNA(fit$SE$rot_loadings), info = rot)
    expect_equal(dim(fit$SE$rot_loadings), dim(fit$rot_loadings), info = rot)
    expect_false(anyNA(fit$SE$communalities), info = rot)
    if (rot %in% oblq) {
      expect_false(anyNA(fit$SE$Phi), info = rot)
      expect_false(anyNA(fit$SE$Structure), info = rot)
      expect_true(all(diag(fit$SE$Phi) == 0), info = rot)
    } else {
      expect_null(fit$SE$Phi, info = rot)
    }
  }
})


test_that("bifactor rotated SEs exist with a weak general factor", {
  # The bifactor criterion exempts the first factor. If the reported solution had the general
  # factor in another column, the re-rotation could not reproduce the loadings, and the SEs
  # would be NA. Here each group factor (.75) has a larger sum of squares than the general
  # factor (.30 on every variable).
  set.seed(1)
  p <- 12
  Lp <- matrix(0, p, 3); Lp[, 1] <- 0.30; Lp[1:6, 2] <- 0.75; Lp[7:12, 3] <- 0.75
  Sig <- Lp %*% t(Lp); diag(Sig) <- 1
  X <- matrix(stats::rnorm(800 * p), 800) %*% chol(Sig)
  colnames(X) <- paste0("v", seq_len(p))

  for (rot in c("bifactorT", "bifactorQ")) {
    # The two group factors are equally strong by construction, so their canonical variances
    # nearly coincide and the unrotated orientation is weakly determined. The fit therefore
    # warns (`efa_se_unreliable`) and withholds the unrotated loading SEs -- that is the
    # documented gauge behaviour, not a failure, and the point of this test is that it must
    # not take the rotated SEs down with it. The warning is suppressed rather than asserted
    # by class because it sits on a numeric threshold and need not fire identically on every
    # BLAS; the substantive assertion below is what this test pins.
    fit <- suppressWarnings(
      efa_fit(X, n_factors = 3, estimator = "ML", rotation = rot, se = "information"))
    L <- unclass(fit$rot_loadings)
    expect_gt(max(colSums(L[, -1]^2)), sum(L[, 1]^2))
    expect_false(anyNA(fit$SE$rot_loadings), info = rot)
  }
})


test_that("bifactor rotated SEs exist when a variable has no general factor loading", {
  skip_on_cran()
  # In this sample, the smallest loading on the general factor is smaller than the smallest
  # loading on a group factor. No uniqueness is at its lower bound.
  L <- cbind(c(0, rep(.6, 11)), kronecker(diag(3), rep(.5, 4)))
  Sig <- tcrossprod(L)
  diag(Sig) <- 1
  X <- withr::with_seed(14, matrix(stats::rnorm(500 * 12), 500) %*% chol(Sig))
  colnames(X) <- paste0("V", 1:12)
  fit <- suppressWarnings(efa_fit(X, n_factors = 4, estimator = "ML", rotation = "bifactorT",
                                  se = "information", seed = 1))
  expect_false(anyNA(fit$SE$rot_loadings))
})


test_that("rotated information SEs match lavaan and a numerical delta method", {
  skip_on_cran()
  skip_if_not_installed("lavaan")

  set.seed(42)
  R0 <- test_models$baseline$cormat
  X <- matrix(stats::rnorm(1500 * ncol(R0)), 1500) %*% chol(R0)
  colnames(X) <- colnames(R0)
  N <- 1500

  # normalize = FALSE matches lavaan's row.weights = "none"; oblimin (gam = 0) is quartimin, the
  # criterion lavaan rotates to under rotation = "oblimin".
  fit <- suppressWarnings(
    efa_fit(X, n_factors = 3, estimator = "ML", rotation = "oblimin", se = "information",
            rotate_control = rotate_control(normalize = FALSE)))
  if (utils::packageVersion("lavaan") >= "0.7.0") {
    ef <- lavaan::efa(sample.cov = stats::cor(X), sample.nobs = N, nfactors = 3,
                      rotation = list("oblimin", row_weights = "none"),
                      rotation.se = "delta")
  } else {
    # lavaan < 0.7 used a separate rotation.args argument.
    ef <- lavaan::efa(sample.cov = stats::cor(X), sample.nobs = N, nfactors = 3,
                      rotation = "oblimin", rotation.se = "delta",
                      rotation.args = list(row.weights = "none"))
  }
  lf <- Filter(function(e) inherits(e, "lavaan"), ef)[[1]]
  Ll <- lavaan::lavInspect(lf, "est")$lambda
  SEl <- lavaan::lavInspect(lf, "se")$lambda

  Lt <- unclass(fit$rot_loadings)
  al <- .align_factor_cols(Ll, Lt)
  Lt_a <- sweep(Lt[, al$perm, drop = FALSE], 2, al$sgn, "*")
  SEt_a <- fit$SE$rot_loadings[, al$perm, drop = FALSE]

  # Both packages reach the same (identification-invariant) rotated solution.
  expect_equal(max(abs(Lt_a - Ll)), 0, tolerance = 0.01)
  # Their delta-method loading SEs agree closely. The band is loose because lavaan 0.7-2
  # propagates a covariance-structure unrotated covariance (larger SEs on the salient loadings);
  # lavaan 0.7-4 agrees to 3e-4 (mean relative difference).
  expect_gt(stats::cor(c(SEt_a), c(SEl)), 0.93)
  expect_lt(mean(abs(SEt_a - SEl)), 0.004)

  # Factor-correlation SEs, matched by correlation value (the two packages order factors differently
  # so the off-diagonal positions do not line up).
  pe <- lavaan::parameterEstimates(lf)
  fc <- pe[pe$op == "~~" & pe$lhs != pe$rhs, ]
  ours <- data.frame(corr = fit$Phi[lower.tri(fit$Phi)],
                     se = fit$SE$Phi[lower.tri(fit$SE$Phi)])
  ours <- ours[order(ours$corr), ]
  fc <- fc[order(fc$est), ]
  expect_lt(max(abs(ours$se - fc$se)), 0.01)

  # Delta-method oracle for the rotated loadings, Phi and the structure matrix, on the same
  # unrotated covariance: GPArotation re-rotates vec(A) +- h from the reported transformation to
  # its own tolerance, and central differences give the Jacobian J of vec(L, Phi, L Phi). Its
  # residual is the finite-difference Jacobian of the package (step 1e-4, re-rotation tolerance
  # 1e-7): mean relative difference 3e-4 (L), 1.2e-3 (Phi), 9e-4 (structure).
  skip_if_not_installed("GPArotation")
  A <- unclass(fit$unrot_loadings)
  p <- nrow(A); k <- ncol(A)
  stack <- function(a) {
    r <- GPArotation::oblimin(matrix(a, p, k), Tmat = fit$rotmat, gam = 0, normalize = FALSE,
                              eps = 1e-12, maxit = 1e5)
    L <- unclass(r$loadings)
    c(L, r$Phi, L %*% r$Phi)
  }
  base <- stack(as.vector(A))
  expect_equal(base[seq_len(p * k)], as.vector(Lt), tolerance = 1e-5)
  h <- 1e-5
  J <- vapply(seq_len(p * k), function(j) {
    e <- replace(numeric(p * k), j, h)
    (stack(as.vector(A) + e) - stack(as.vector(A) - e)) / (2 * h)
  }, numeric(length(base)))
  se_ref <- sqrt(pmax(rowSums((J %*% fit$vcov_unrot_loadings) * J), 0))
  i_phi <- p * k + seq_len(k * k)
  low <- which(lower.tri(fit$Phi))
  expect_equal(as.vector(fit$SE$rot_loadings), se_ref[seq_len(p * k)], tolerance = 5e-3)
  expect_equal(fit$SE$Phi[low], se_ref[i_phi][low], tolerance = 5e-3)
  expect_equal(as.vector(fit$SE$Structure), se_ref[p * k + k * k + seq_len(p * k)],
               tolerance = 5e-3)
})


test_that("rotated information SEs track the bootstrap", {
  skip_on_cran()
  skip_if_not_slow()

  set.seed(7)
  R0 <- test_models$baseline$cormat
  X <- matrix(stats::rnorm(2000 * ncol(R0)), 2000) %*% chol(R0)
  colnames(X) <- colnames(R0)

  fa <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "oblimin", se = "information")
  fb <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "oblimin", se = "np-boot",
                b_boot = 300, seed = 1)

  al <- .align_factor_cols(unclass(fa$rot_loadings), unclass(fb$rot_loadings))
  SEb <- fb$SE$rot_loadings[, al$perm, drop = FALSE]

  # The bootstrap and the analytic delta method are different finite-sample estimators (Yuan &
  # Hayashi, 2006) that agree in overall magnitude (median ratio near 1) rather than cell by cell.
  expect_lt(abs(stats::median(fa$SE$rot_loadings / SEb) - 1), 0.3)

  SEs_b <- fb$SE$Structure[, al$perm, drop = FALSE]
  expect_lt(abs(stats::median(fa$SE$Structure / SEs_b) - 1), 0.3)

  # Communalities are rotation-invariant (no alignment), so they are compared cell by cell. The
  # analytic communality SE is the delta-method value it shares with the uniqueness
  # (h2 = 1 - psi); the bootstrap has no communality slot, so the reference is recomputed from the
  # replicate loadings. The two agree in magnitude (median ratio near 1); the normal-theory SE and
  # the bootstrap are different finite-sample estimators, so the per-variable pattern correlation is
  # positive but looser than the magnitude agreement.
  comm_b <- apply(fb$replicates$unrot_loadings, 3, function(L) rowSums(L^2))
  comm_b_se <- apply(comm_b, 1, stats::sd, na.rm = TRUE)
  expect_gt(stats::cor(fa$SE$communalities, comm_b_se), 0.4)
  expect_lt(abs(stats::median(fa$SE$communalities / comm_b_se) - 1), 0.4)
})


test_that("a Heywood case under a rotation yields NA rotated SEs with a classed warning", {
  # A communality above one drives a uniqueness below its zero boundary, where the solution sits
  # on the parameter-space boundary and the Wald intervals this path reports are not valid, so no
  # analytic SE -- rotated or unrotated -- is offered.
  L <- matrix(c(sqrt(1.11), 0.6, 0.5, 0.4, 0.2, 0.7,
                0.1, 0.05, 0.2, 0.3, 0.15, 0.25), 6, 2)   # h2[1] > 1, so psi[1] < 0
  fit_out <- list(unrot_loadings = L)
  rot_info <- list(rotation = "oblimin", rotmat = diag(2), rot_loadings = L,
                   Phi = diag(2), normalize = FALSE, crit_args = list(gam = 0, delta = 0.01))

  expect_warning(
    out <- EFAtools:::.se_information(fit_out, rot_info, N = 200, ci = 0.95, method = "ML"),
    class = "efa_se_unreliable"
  )
  expect_true(anyNA(out$SE$rot_loadings))
  expect_true(anyNA(out$SE$Phi))
  expect_true(anyNA(out$SE$communalities))
})


test_that("information SEs are available from a correlation matrix and match the raw fit", {
  # A population whose unrotated orientation is determined at this N (angle SDs at most .09), so
  # no unrotated SE is withheld.
  set.seed(5)
  R0 <- test_models$case_6b$cormat
  X <- matrix(rnorm(2000 * ncol(R0)), 2000) %*% chol(R0)
  colnames(X) <- colnames(R0)

  raw <- efa_fit(X, n_factors = 3, estimator = "ML", rotation = "none", se = "information")
  cmat <- efa_fit(stats::cor(X), n_factors = 3, n_obs = 2000, estimator = "ML",
                  rotation = "none", se = "information")

  expect_equal(raw$SE$unrot_loadings, cmat$SE$unrot_loadings, tolerance = 1e-5)
  expect_equal(raw$SE$uniquenesses, cmat$SE$uniquenesses, tolerance = 1e-5)
})


test_that("a Heywood case yields NA SEs with a classed warning", {
  # A communality above one drives a uniqueness below its zero boundary. The correlation-structure
  # information is still assembleable there, but the solution sits on the parameter-space boundary,
  # where a Wald interval is not valid, so the path declines to report one.
  L <- matrix(c(sqrt(1.11), 0.6, 0.5, 0.4), 4, 1)   # h2[1] = 1.11 > 1, so psi[1] < 0
  fit_out <- list(unrot_loadings = L)

  expect_warning(
    out <- EFAtools:::.se_information(fit_out, rot_info = NULL, N = 200, ci = 0.95,
                                      method = "ML"),
    class = "efa_se_unreliable"
  )
  expect_true(anyNA(out$SE$unrot_loadings))
})


test_that("a uniqueness pinned at the fitter's floor is treated as a Heywood case", {
  # The ML/ULS/DWLS fitters constrain the uniquenesses to [.uniqueness_floor, 1], so an improper
  # solution is pinned AT that floor and never reaches zero. A gate keyed on `psi <= 0` therefore
  # fires only for a hand-built covariance and never for a fitted one, letting a boundary solution
  # report a hugely inflated Wald standard error. Pin the boundary the fitters can actually reach.
  L <- matrix(c(sqrt(1 - EFAtools:::.uniqueness_floor), 0.6, 0.5, 0.4,
                0.00, 0.05, 0.20, 0.30), 4, 2)
  psi <- 1 - rowSums(L^2)
  expect_lte(min(psi), EFAtools:::.uniqueness_floor + sqrt(.Machine$double.eps))
  expect_gt(min(psi), 0)                       # strictly above zero

  expect_warning(
    out <- EFAtools:::.se_information(list(unrot_loadings = L), rot_info = NULL,
                                      N = 250, ci = 0.95, method = "ML"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(out$SE$unrot_loadings)))
  expect_true(all(is.na(out$SE$uniquenesses)))
})


test_that("a Heywood case from an actual fit withholds the analytic SEs", {
  # The companion test above drives `.se_information()` with a hand-built psi, which bypasses the
  # optimiser -- and the optimiser is precisely what makes the boundary reachable only AT the floor
  # rather than below zero. Drive the public path on data that fits an improper solution, so the
  # gate is exercised against a uniqueness the fitter actually produced.
  set.seed(2)
  Lh <- matrix(0, 6, 2)
  Lh[1:3, 1] <- c(.95, .55, .50)
  Lh[4:6, 2] <- c(.90, .50, .45)
  Rh <- tcrossprod(Lh)
  diag(Rh) <- 1
  x <- matrix(stats::rnorm(150 * 6), 150, 6) %*% chol(Rh)
  colnames(x) <- paste0("V", seq_len(6))

  fit <- suppressMessages(suppressWarnings(
    efa_fit(x, n_factors = 2, estimator = "ML", rotation = "none", se = "information")
  ))
  skip_if(length(fit$heywood) == 0L, "this platform's optimiser did not land on the boundary")

  # The uniqueness is pinned AT the floor, strictly above zero.
  psi <- 1 - rowSums(unclass(fit$unrot_loadings)^2)
  expect_lte(min(psi), EFAtools:::.uniqueness_floor + sqrt(.Machine$double.eps))
  expect_gt(min(psi), 0)

  expect_true(all(is.na(fit$SE$unrot_loadings)))
  expect_true(all(is.na(fit$SE$uniquenesses)))
  expect_true(anyNA(fit$vcov_unrot_loadings))
})


test_that("a weakly determined rotational gauge withholds only the unrotated loading SEs", {
  # When two ML canonical variances diag(Lambda' Psi^-1 Lambda) coincide, the orientation within
  # that two-plane is arbitrary and the unrotated loadings have no well-defined limiting
  # distribution. The covariance stays finite and PSD, so it passes the PSD gate -- without the
  # orientation check the path would report a standard error of order 10 or 100 for a parameter
  # bounded in [-1, 1].
  L <- matrix(c(0.70, 0.60, 0.50, 0.10, 0.00, 0.20,
                0.10, 0.05, 0.20, 0.70, 0.60, 0.50), 6, 2)
  psi <- 1 - rowSums(L^2)
  canon <- diag(crossprod(L, L / psi))
  expect_lt(abs(diff(canon)) / max(canon), 1e-2)       # the two-plane really is degenerate

  expect_warning(
    out <- EFAtools:::.se_information(list(unrot_loadings = L), rot_info = NULL,
                                      N = 250, ci = 0.95, method = "ML"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(out$SE$unrot_loadings)))
  # The communalities rowSums(Lambda^2) are invariant under Lambda -> Lambda T, so they survive.
  expect_false(anyNA(out$SE$communalities))
  expect_equal(unname(out$SE$uniquenesses), unname(out$SE$communalities))
  # The covariance itself is correct; only its gauge-dependent marginals are unusable.
  expect_false(anyNA(out$vcov_unrot_loadings))
})


test_that("a weakly determined gauge leaves the rotated SEs intact", {
  withr::local_seed(1)
  # The rotation Jacobian annihilates the gauge directions, so the rotated loadings, Phi and the
  # structure coefficients are gauge-invariant and must NOT be withheld along with the unrotated
  # ones -- otherwise the gate would destroy the very quantities that remain trustworthy.
  # Drive the whole public path so the rotation, its Jacobian and the gauge diagnostic all come
  # from the same fitted solution rather than a hand-built rot_info. Two disjoint blocks make
  # Lambda' Psi^-1 Lambda exactly diagonal, so the population solution IS the canonical one; the
  # 0.98 scaling puts the two canonical variances close together (2.371 / 2.203) without making
  # them equal, which is the near-degenerate regime the gate targets. At exactly equal strengths
  # the bordered matrix is exactly singular and the pre-existing singular-information path takes
  # over instead.
  Lp <- matrix(0, 6, 2)
  Lp[1:3, 1] <- c(0.72, 0.65, 0.60)
  Lp[4:6, 2] <- c(0.72, 0.65, 0.60) * 0.98
  R <- tcrossprod(Lp)
  diag(R) <- 1
  colnames(R) <- rownames(R) <- paste0("V", seq_len(6))

  # The rotated solution was requested and is valid, so there is no condition.
  expect_no_warning(expect_no_message(
    fit <- efa_fit(R, n_factors = 2, n_obs = 250, estimator = "ML", rotation = "oblimin",
                   se = "information")
  ))
  expect_true(all(is.na(fit$SE$unrot_loadings)))
  expect_false(anyNA(fit$SE$rot_loadings))
  expect_false(anyNA(fit$SE$communalities))
  expect_false(anyNA(fit$SE$Phi))
  # ... and the surviving rotated SEs are of a plausible magnitude, not gauge-inflated.
  expect_lt(max(fit$SE$rot_loadings), 0.5)
  # The covariance the rotated SEs were propagated from stays intact, so consumers that pool in a
  # common gauge across fits (efa_mi) keep the gauge-invariant quantities.
  expect_false(anyNA(fit$vcov_unrot_loadings))
  # Without a rotation the unrotated SEs are the requested output, so the same solution warns.
  expect_warning(
    efa_fit(R, n_factors = 2, n_obs = 250, estimator = "ML", rotation = "none", se = "information"),
    class = "efa_se_unreliable"
  )
})


test_that("a well-separated gauge is not flagged and reports finite SEs", {
  # Guard the other direction: the orientation check must not fire on an ordinary solution (angle
  # SD about .07 at N = 250).
  L <- matrix(c(0.80, 0.75, 0.70, 0.10, 0.00, 0.20,
                0.10, 0.05, 0.20, 0.55, 0.50, 0.45), 6, 2)

  expect_no_warning(
    out <- EFAtools:::.se_information(list(unrot_loadings = L), rot_info = NULL,
                                      N = 250, ci = 0.95, method = "ML"),
    class = "efa_se_unreliable"
  )
  expect_false(anyNA(out$SE$unrot_loadings))
  expect_lt(max(out$SE$unrot_loadings), 0.5)
})


test_that("the orientation check flags a factor pair by the SD of its rotation angle", {
  # A covariance that holds only a rotation of factors 1 and 2 by an angle with SD s is
  # V = s^2 w w', with w = vec(Lambda S_12) the direction such a rotation moves the loadings in.
  # The check must then read back s for pair (1, 2) and zero for the other pairs, whose directions
  # are orthogonal to w for loadings on disjoint items.
  L <- matrix(0, 9, 3)
  L[1:3, 1] <- c(0.8, 0.7, 0.6)
  L[4:6, 2] <- c(0.7, 0.6, 0.5)
  L[7:9, 3] <- c(0.6, 0.5, 0.4)
  w <- as.vector(cbind(-L[, 2], L[, 1], 0))

  expect_identical(EFAtools:::.gauge_weak_columns(L, 0.1^2 * tcrossprod(w)),
                   c(FALSE, FALSE, FALSE))
  expect_identical(EFAtools:::.gauge_weak_columns(L, 0.4^2 * tcrossprod(w)),
                   c(TRUE, TRUE, FALSE))

  # A single factor has no orientation to determine, and a non-finite covariance is left to the
  # callers' own reliability gate.
  expect_identical(EFAtools:::.gauge_weak_columns(L[, 1, drop = FALSE], diag(9)), FALSE)
  expect_identical(EFAtools:::.gauge_weak_columns(L, matrix(NA_real_, 27, 27)),
                   c(FALSE, FALSE, FALSE))
})


test_that("the orientation check depends on the sample size", {
  # The angle SD shrinks as 1 / sqrt(N), so the same near-equal canonical variances withhold the
  # unrotated loading SEs at a small N (angle SD about 1.2) and keep them at a large N (about .06).
  Lp <- matrix(0, 6, 2)
  Lp[1:3, 1] <- c(0.72, 0.65, 0.60)
  Lp[4:6, 2] <- c(0.72, 0.65, 0.60) * 0.98
  R <- tcrossprod(Lp)
  diag(R) <- 1
  colnames(R) <- rownames(R) <- paste0("V", seq_len(6))

  expect_warning(
    small <- efa_fit(R, n_factors = 2, n_obs = 250, estimator = "ML", rotation = "none",
                     se = "information"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(small$SE$unrot_loadings)))

  expect_no_warning(
    large <- efa_fit(R, n_factors = 2, n_obs = 1e5, estimator = "ML", rotation = "none",
                     se = "information"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.finite(large$SE$unrot_loadings)))
})


test_that("only the factors of a weakly determined pair lose their unrotated loading SEs", {
  # Factors 2 and 3 have near-equal canonical variances (angle SD about 1.6 at N = 250); factor 1
  # is well separated from both (about .05). Only columns 2 and 3 depend on the weak angle.
  L <- matrix(0, 9, 3)
  L[1:3, 1] <- 0.85
  L[4:6, 2] <- c(0.65, 0.60, 0.55)
  L[7:9, 3] <- c(0.65, 0.60, 0.55) * 0.98
  R <- tcrossprod(L)
  diag(R) <- 1
  colnames(R) <- rownames(R) <- paste0("V", seq_len(9))

  expect_warning(
    fit <- efa_fit(R, n_factors = 3, n_obs = 250, estimator = "ML", rotation = "none",
                   se = "information"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.finite(fit$SE$unrot_loadings[, 1])))
  expect_true(all(is.na(fit$SE$unrot_loadings[, 2:3])))
  expect_true(all(is.finite(fit$SE$uniquenesses)))
})


test_that("the orientation check withholds near-equal canonical variances in repeated samples", {
  skip_on_cran()

  # Two blocks of six items; the relative gap between the column sums of squared loadings of the
  # two blocks is 0.01 or 0.2. In a simulation with 300 samples of N = 1000, the rule withheld the
  # unrotated SEs in 92 % and 0 % of the samples; without the rule, their 95 % intervals covered
  # .74 and .95.
  share_withheld <- function(gap, reps = 25, N = 1000) {
    L <- matrix(0, 12, 2)
    L[1:6, 1] <- 0.7
    L[7:12, 2] <- sqrt(0.7^2 * (1 - gap) / (1 + gap))
    S <- tcrossprod(L)
    diag(S) <- 1
    U <- chol(S)
    withr::with_seed(2026, {
      mean(vapply(seq_len(reps), function(r) {
        X <- matrix(stats::rnorm(N * 12), N) %*% U
        colnames(X) <- paste0("V", seq_len(12))
        fit <- suppressWarnings(efa_fit(X, n_factors = 2, estimator = "ML", rotation = "none",
                                        se = "information"))
        anyNA(fit$SE$unrot_loadings)
      }, logical(1)))
    })
  }

  expect_gte(share_withheld(0.01), 0.7)
  expect_lte(share_withheld(0.2), 0.05)
})


test_that("unsupported se combinations abort early with a clear class", {
  R <- test_models$baseline$cormat

  expect_error(
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "none",
            se = "information"),
    class = "efa_se_unsupported"
  )
  expect_error(
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ML", rotation = "promax",
            se = "information"),
    class = "efa_se_unsupported"
  )
  # simplimax has a non-smooth (piecewise) criterion, so it has no usable analytic rotation Jacobian.
  expect_error(
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ML", rotation = "simplimax",
            se = "information"),
    class = "efa_se_unsupported"
  )
  expect_error(
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "none",
            se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # Sandwich SEs require an ordinal correlation method; a continuous (Pearson) matrix is rejected.
  expect_error(
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ML", rotation = "none",
            se = "sandwich"),
    class = "efa_se_unsupported"
  )
  expect_error(
    efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ULS", rotation = "none",
            se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # A correlation matrix carries no sample size, which the analytic methods require.
  expect_error(
    efa_fit(R, n_factors = 3, estimator = "ML", rotation = "none", se = "information"),
    class = "efa_se_no_n"
  )
})


test_that("information SEs are rejected for non-Pearson correlation methods", {
  # The expected information is built from the normal-theory covariance of Pearson correlations.
  # A polychoric correlation additionally carries first-stage threshold estimation error and a rank
  # correlation is not a Pearson moment at all, so neither may reach this path silently -- the
  # sandwich is the supported route for both.
  x <- DOSPERT_raw[1:300, 1:8]

  for (cm in c("poly", "tetra", "spearman", "kendall")) {
    expect_error(
      efa_fit(x, n_factors = 2, estimator = "ML", rotation = "none", se = "information",
              cor_method = cm),
      class = "efa_se_unsupported",
      info = cm
    )
  }

  # Pearson and fiml stay available.
  expect_s3_class(
    efa_fit(x, n_factors = 2, estimator = "ML", rotation = "none", se = "information",
            cor_method = "pearson"),
    "EFA"
  )
})


test_that("a refused information request names a supported route", {
  x <- DOSPERT_raw[1:300, 1:8]
  # Spearman and Kendall have no analytic SEs, so the hint is the bootstrap.
  expect_snapshot(error = TRUE,
    efa_fit(x, 2, estimator = "ML", se = "information", cor_method = "spearman"))
  expect_snapshot(error = TRUE,
    efa_fit(stats::cor(x, method = "kendall"), 2, n_obs = 300, estimator = "ML",
            se = "information", cor_method = "kendall"))
  # The alias is reported as given.
  expect_snapshot(error = TRUE, efa_fit(x, 2, estimator = "MINRES", se = "information"))
})


test_that("an analytic-SE fit prints and summarises without error", {
  fit <- .info_fit_unrot()

  expect_no_error(testthat::capture_output(print(fit)))
  expect_no_error(testthat::capture_output(print(summary(fit))))

  # The Wald provenance note (with the CI table) appears in the full summary, but not in the
  # brief print() view nor when intervals are suppressed with ci = "none".
  expect_true(any(grepl("Wald", testthat::capture_output(print(summary(fit))), fixed = TRUE)))
  expect_false(any(grepl("Wald", testthat::capture_output(print(fit)), fixed = TRUE)))
  expect_false(any(grepl("Wald", testthat::capture_output(print(summary(fit, ci = "none"))), fixed = TRUE)))
})


test_that("every component of the analytic SE schema carries the point estimate's dimnames", {
  # The SEs are subset by name as routinely as the estimates they belong to, so an unlabelled
  # component is an inconsistency a reader trips over -- and at k = 6+ leaves them counting columns.
  fit <- .info_fit_oblq()

  expect_identical(dimnames(fit$SE$unrot_loadings), dimnames(unclass(fit$unrot_loadings)))
  expect_identical(dimnames(fit$SE$rot_loadings), dimnames(unclass(fit$rot_loadings)))
  expect_identical(dimnames(fit$SE$Structure), dimnames(unclass(fit$rot_loadings)))
  expect_identical(dimnames(fit$SE$Phi), dimnames(fit$Phi))
  expect_identical(names(fit$SE$uniquenesses), rownames(unclass(fit$unrot_loadings)))
  expect_identical(names(fit$SE$communalities), rownames(unclass(fit$unrot_loadings)))

  # A withheld (all-NA) SE must be labelled the same way, so it stays subsettable by name.
  L <- matrix(c(sqrt(1.11), 0.6, 0.5, 0.4, 0.2, 0.7,
                0.1, 0.05, 0.2, 0.3, 0.15, 0.25), 6, 2,
              dimnames = list(paste0("V", 1:6), c("F1", "F2")))
  Phi <- matrix(c(1, 0.3, 0.3, 1), 2, dimnames = list(c("F1", "F2"), c("F1", "F2")))
  rot_info <- list(rotation = "oblimin", rotmat = diag(2), rot_loadings = L, Phi = Phi,
                   normalize = FALSE, crit_args = list(gam = 0, delta = 0.01))
  expect_warning(
    na_out <- EFAtools:::.se_information(list(unrot_loadings = L), rot_info, N = 200,
                                         ci = 0.95, method = "ML"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(na_out$SE$Phi)))
  expect_identical(dimnames(na_out$SE$Phi), dimnames(Phi))
})


test_that("a boundary solution can still report unrotated SEs when only the rotation failed", {
  # The two-stage FIML sandwich builds its own `se0` and reaches the rotation propagation without
  # passing through the boundary gate, so a Heywood solution can arrive here with a perfectly usable
  # loading covariance and lose only the rotated quantities. The withholding hint must not then be
  # attributed to the boundary: the unrotated loadings and uniquenesses ARE reported.
  L <- matrix(c(sqrt(1 - EFAtools:::.uniqueness_floor), 0.6, 0.5, 0.4,
                0.00, 0.05, 0.20, 0.30), 4, 2,
              dimnames = list(paste0("V", 1:4), c("F1", "F2")))
  expect_true(EFAtools:::.at_uniqueness_boundary(L))

  pk <- length(L)
  se0 <- list(vcov = diag(pk) * 1e-3,
              loadings_se = matrix(0.05, 4, 2),
              uniquenesses_se = rep(0.05, 4))
  # An unusable rotation matrix is what strands the rotated block while the unrotated one stands.
  rot_info <- list(rotation = "oblimin", rotmat = matrix(NA_real_, 2, 2), rot_loadings = L,
                   Phi = diag(2), normalize = FALSE, crit_args = list(gam = 0, delta = 0.01))

  expect_warning(
    out <- EFAtools:::.se_information_rotated(list(unrot_loadings = L), rot_info,
                                              ci = 0.95, se0 = se0),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.finite(out$SE$unrot_loadings)))
  expect_true(all(is.finite(out$SE$uniquenesses)))
  expect_true(all(is.finite(out$SE$communalities)))
  expect_true(all(is.na(out$SE$rot_loadings)))
})
