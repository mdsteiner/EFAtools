# Rubin's-rules pooling of analytic ROTATED-quantity SEs in efa_mi() on the
# se = "information" path: rotated loadings, communalities (h2), and (oblique)
# factor correlations (Phi) and structure coefficients.
#
# A rotated-loading SE is conditional on the rotation criterion (Archer &
# Jennrich 1973; Jennrich 1973, 1974; Zhang, Preacher, & Jennrich 2012; Zhang &
# Preacher 2015), so for ORTHOGONAL and OBLIQUE
# rotations alike the within-imputation variance is each fit's own criterion-aware
# delta-method rotated SE (the quantity efa_fit() returns), reused after a
# signed-permutation alignment to the MI target; the between-imputation variance
# is the sample variance of the aligned per-imputation rotated loadings. Both
# rotation families are flagged MI$<param>$method = "signed_permutation_approx".
# A fixed-rotation linear map of the unrotated covariance is deliberately NOT used
# for rotated-loading SEs (it would inflate them by redistributing the rotational
# indeterminacy variance the criterion pins down). Communalities are
# rotation-invariant and pool with no alignment.
#
# Assertion groups:
#   1. Identity-imputation invariance (orthogonal): pooled rotated SE equals the
#      per-fit criterion-aware delta SE; B = 0; FMI = 0.
#   2. Point-estimate / orthogonal-Procrustes sanity.
#   3. Orthogonal rotated SE is the delta SE, not the inflated
#      fixed-Q propagation.
#   4. Communalities pooling (gauge-invariant, no alignment).
#   5. np-boot cross-check on an orthogonal solution (informational).
#   6. Oblique approximation: signed-permutation path, flagged, does not abort.
#   7. Phi and Structure (oblique): shapes, diag(Phi SE) = 0, symmetry, invariance.
#   8. Slot shape under se = "information" + rotation.
#   9. An unreliable per-imputation rotated SE blanks the pooled rotated SEs.
#  10. np-boot: the within-imputation variance is that of the component fits, whose
#      replicates are rotated with the requested criterion.

cormat <- test_models$baseline$cormat
p_vars <- ncol(cormat)
N_id   <- 500L
k      <- 2L
m_id   <- 5L
identical_list <- replicate(m_id, cormat, simplify = FALSE)

# The orthogonal (varimax) identity-imputation pool and its single-fit oracle
# are needed by several groups below with byte-identical arguments, so they are
# built once here and only ever read. Varimax is the closed-form SVD path with
# no random start, so neither object consumes RNG and sharing them cannot move
# the stream the oblique groups below draw from. The oblique fixtures are
# deliberately NOT shared: an oblique engine draws random starts, so each of
# those groups seeds and fits its own solution.
pooled_varimax <- suppressMessages(efa_mi(identical_list, n_factors = k, n_obs = N_id,
                                          estimator = "ML", rotation = "varimax",
                                          se = "information"))
oracle_varimax <- efa_fit(cormat, n_factors = k, n_obs = N_id, estimator = "ML",
                          rotation = "varimax", se = "information")

# ---- Group 1 ---------------------------------------------------------------

test_that("identity imputations (orthogonal): pooled rotated SE equals the per-fit criterion-aware delta SE, B = 0", {
  expect_identical(pooled_varimax$settings$se, "information")

  # Pooled point estimate is the MI target (= the single fit's varimax solution).
  expect_equal(unclass(pooled_varimax$rot_loadings),
               unclass(oracle_varimax$rot_loadings), tolerance = 1e-8)

  # The within-imputation variance is each fit's criterion-aware delta-method
  # rotated SE (the quantity efa_fit() returns); with identical imputations the
  # signed-permutation alignment is the identity and B = 0, so the pooled rotated
  # SE equals the single-fit rotated SE exactly.
  expect_equal(unname(pooled_varimax$SE$rot_loadings),
               unname(oracle_varimax$SE$rot_loadings), tolerance = 1e-6)

  fmi <- pooled_varimax$MI$rot_loadings$FMI
  riv <- pooled_varimax$MI$rot_loadings$RIV
  expect_true(all(abs(fmi[is.finite(fmi)]) < 1e-6))
  expect_true(all(abs(riv[is.finite(riv)]) < 1e-6))

  # Provenance flag: the criterion-aware signed-permutation reuse (orthogonal and
  # oblique alike).
  expect_identical(pooled_varimax$MI$rot_loadings$method,
                   "signed_permutation_approx")
})

# ---- Group 2 ---------------------------------------------------------------

test_that("orthogonal point estimate: L_d^unrot Q_d reproduces the aligned rotated loadings", {
  A      <- unclass(oracle_varimax$unrot_loadings)
  target <- unclass(oracle_varimax$rot_loadings)
  Q      <- EFAtools:::.procrustes_orthogonal_T(A, target)

  # Q recovers the orthogonal rotation, so A Q reproduces the rotated loadings.
  expect_equal(unname(A %*% Q), unname(target), tolerance = 1e-8)
  # Orthogonality of the recovered transform.
  expect_equal(crossprod(Q), diag(k), tolerance = 1e-10)
})

# ---- Group 3 ---------------------------------------------------------------

test_that("orthogonal rotated SE is the criterion-aware delta SE, not the inflated fixed-Q propagation", {
  # The pooled orthogonal rotated SE is the per-fit criterion-aware delta SE.
  expect_equal(unname(pooled_varimax$SE$rot_loadings),
               unname(oracle_varimax$SE$rot_loadings), tolerance = 1e-6)

  # A fixed-Q Kronecker propagation of the unrotated covariance is a DISTINCT matrix
  # from the reported (criterion-aware) SE -- an orthogonal Q preserves each row's total
  # variance, so it redistributes the rotational-indeterminacy variance the criterion
  # otherwise pins down (and is never smaller). Confirm the reported SE is not that
  # propagated quantity; the gap grows from modest on this well-separated structure to
  # several-fold when factors are weakly separated.
  A      <- unclass(oracle_varimax$unrot_loadings)
  V      <- oracle_varimax$vcov_unrot_loadings
  target <- unclass(oracle_varimax$rot_loadings)
  Q      <- EFAtools:::.procrustes_orthogonal_T(A, target)
  kron_se <- EFAtools:::.efa_pooled_propagate_procrustes_vcov(V, Q, p_vars, k)

  reported <- unclass(pooled_varimax$SE$rot_loadings)
  expect_gt(max(abs(kron_se - reported)), 1e-3)
})

# ---- Group 4 ---------------------------------------------------------------

test_that("communalities pool is gauge-invariant: Rubin's rules on per-fit communality SEs, no alignment", {
  # Identical imputations -> B = 0 -> pooled communality SE equals the per-fit
  # communality SE exactly (no alignment is applied; communalities are
  # rotation-invariant).
  expect_length(pooled_varimax$SE$communalities, p_vars)
  expect_equal(unname(pooled_varimax$SE$communalities),
               unname(oracle_varimax$SE$communalities), tolerance = 1e-10)
  se_comm <- pooled_varimax$SE$communalities
  expect_true(all(se_comm[!is.na(se_comm)] >= 0))

  fmi <- pooled_varimax$MI$communalities$FMI
  expect_true(all(abs(fmi[is.finite(fmi)]) < 1e-12))
  expect_identical(pooled_varimax$MI$communalities$method, "gauge_invariant")
})

test_that("`h2` stays available as an alias of the canonical communality SE/CI", {
  # `communalities` is what efa_fit() and the two-stage route call it, so it is the
  # canonical name on every route; `h2` is what this route has always returned.
  expect_identical(pooled_varimax$SE$h2, pooled_varimax$SE$communalities)
  expect_identical(pooled_varimax$CI$h2, pooled_varimax$CI$communalities)

  # The MI diagnostics carry the canonical name only: the printed FMI/RIV summary
  # walks the whole MI tree, so an aliased family would be counted twice there.
  expect_null(pooled_varimax$MI$h2)
})

# ---- Group 4b --------------------------------------------------------------

test_that("distinct imputations (B > 0): pooled rotated-loading and h2 SEs match an independent Rubin computation", {
  # Identical imputations leave B = 0, which cannot exercise the
  # between-imputation variance, the (1 + 1/m) B scaling, or the column
  # alignment under genuine disagreement. Drive B > 0 with deterministically
  # distinct datasets (base-R draws, no MASS) from a 2-factor population and
  # check the pooled SEs against a hand-computed Rubin reference.
  set.seed(20260621)
  p_b <- 6L
  k_b <- 2L
  N_b <- 250L
  m_b <- 4L
  Lp <- matrix(0, p_b, k_b)
  Lp[1:3, 1] <- c(0.72, 0.65, 0.60)
  Lp[4:6, 2] <- c(0.72, 0.65, 0.60)
  Sig <- tcrossprod(Lp)
  diag(Sig) <- 1
  Rt <- chol(Sig)
  imps_b <- lapply(seq_len(m_b), function(i) {
    X <- matrix(stats::rnorm(N_b * p_b), N_b, p_b) %*% Rt
    colnames(X) <- paste0("V", seq_len(p_b))
    X
  })

  # One imputation warns that its *unrotated* SEs are not identified (two canonical
  # variances nearly coincide); the rotated loadings and h2 tested here are unaffected.
  pooled_b <- suppressWarnings(suppressMessages(efa_mi(imps_b, n_factors = k_b,
                                                       estimator = "ML", rotation = "varimax",
                                                       se = "information")))

  m <- length(pooled_b$fits)

  # --- Communalities (gauge-invariant): independent Rubin from per-fit pieces ---
  comm    <- t(vapply(pooled_b$fits, function(f) as.numeric(f$h2), numeric(p_b)))
  se_comm <- t(vapply(pooled_b$fits, function(f) as.numeric(f$SE$communalities),
                      numeric(p_b)))
  expect_false(anyNA(se_comm))
  Ubar_h2 <- colMeans(se_comm^2)
  B_h2    <- apply(comm, 2, stats::var)
  ref_se_h2 <- sqrt(Ubar_h2 + (1 + 1 / m) * B_h2)
  expect_equal(unname(pooled_b$SE$communalities), unname(ref_se_h2), tolerance = 1e-8)
  expect_true(any(B_h2 > 0))                 # the regime is genuinely B > 0
  expect_true(any(pooled_b$MI$communalities$FMI > 0))  # and it flows through to FMI

  # --- Rotated loadings: independent Rubin from the per-fit criterion-aware delta
  # SE. Mirror the production gauge exactly: the MI target is the medoid fit's
  # rotated solution; the medoid uses it directly and the others are
  # Procrustes-aligned to it. The within-imputation variance is each fit's $SE$rot_loadings, reordered
  # by the signed-permutation alignment of its own rotated solution to Lr_d; B is
  # the sample variance of the aligned rotated loadings. ---
  target  <- as.matrix(pooled_b$alignment$target)
  est_mat <- matrix(NA_real_, m, p_b * k_b)
  se_mat  <- matrix(NA_real_, m, p_b * k_b)
  for (d in seq_len(m)) {
    if (d == pooled_b$alignment$anchor) {
      Lr_d <- target
    } else {
      A    <- unclass(pooled_b$fits[[d]]$unrot_loadings)
      Lr_d <- unclass(EFAtools::efa_procrustes(A, target, rotation = "orthogonal")$loadings)
    }
    se_d <- pooled_b$fits[[d]]$SE$rot_loadings
    expect_false(is.null(se_d) || anyNA(se_d))
    fo <- EFAtools:::.align_solution(
      L_target = Lr_d, L = unclass(pooled_b$fits[[d]]$rot_loadings)
    )$factor_order
    est_mat[d, ] <- as.vector(Lr_d)
    se_mat[d, ]  <- as.vector(unclass(se_d)[, fo, drop = FALSE])
  }
  Ubar_r <- colMeans(se_mat^2)
  B_r    <- apply(est_mat, 2, stats::var)
  ref_se_rot <- matrix(sqrt(Ubar_r + (1 + 1 / m) * B_r), p_b, k_b)
  expect_equal(unname(pooled_b$SE$rot_loadings), unname(ref_se_rot),
               tolerance = 1e-6)
  expect_true(any(pooled_b$MI$rot_loadings$FMI > 0))

  # Factor-column labels are consistent across the loading-shaped SE families.
  expect_identical(colnames(pooled_b$SE$rot_loadings),
                   colnames(pooled_b$SE$unrot_loadings))
})

# ---- Group 5 ---------------------------------------------------------------

test_that("np-boot cross-check: analytic and bootstrap pooled orthogonal rotated SEs agree to within ~order of magnitude (informational)", {
  skip_on_cran()
  skip_if_not_slow()

  set.seed(20260621)
  p_syn <- 6L
  N_syn <- 300L
  m_syn <- 3L
  # Independent-cluster 2-factor population (orthogonal), strong primary loadings.
  L_true <- matrix(0, p_syn, 2)
  L_true[1:3, 1] <- c(0.75, 0.70, 0.65)
  L_true[4:6, 2] <- c(0.75, 0.70, 0.65)
  Sigma <- tcrossprod(L_true)
  diag(Sigma) <- 1
  # As in the block above, draw through the Cholesky factor: every uniqueness is
  # positive so Sigma is positive definite, chol() is then unique, and the seeded
  # sample is reproduced on every LAPACK build.
  Rt <- chol(Sigma)

  imps <- lapply(seq_len(m_syn), function(i) {
    X <- matrix(stats::rnorm(N_syn * p_syn), N_syn, p_syn) %*% Rt
    colnames(X) <- paste0("V", seq_len(p_syn))
    as.data.frame(X)
  })

  pooled_info <- suppressWarnings(suppressMessages(efa_mi(imps, n_factors = 2,
                                                          estimator = "ML",
                                                          rotation = "varimax",
                                                          se = "information")))

  pooled_boot <- suppressWarnings(suppressMessages(efa_mi(imps, n_factors = 2,
                                                          estimator = "ML",
                                                          rotation = "varimax", se = "np-boot",
                                                          b_boot = 200)))

  se_info <- pooled_info$SE$rot_loadings
  se_boot <- pooled_boot$SE$rot_loadings
  est     <- unclass(pooled_info$rot_loadings)

  # Compare on the primary (marker) loadings where the SE is well determined.
  primary <- abs(est) >= 0.3 & is.finite(se_info) & is.finite(se_boot) &
    se_boot > 0
  expect_true(any(primary))
  ratio <- se_info[primary] / se_boot[primary]

  # Informational: both within-imputation variances are those of the component fits
  # under the same rotation criterion, so the analytic and the bootstrap SE should agree
  # to within roughly 10-20%; the band is deliberately loose (not a strict oracle).
  expect_gt(stats::median(ratio), 0.5)
  expect_lt(stats::median(ratio), 1.6)
})

# ---- Group 6 ---------------------------------------------------------------

test_that("oblique rotated SE pooling uses the signed-permutation fallback, is flagged, and does not abort", {
  set.seed(42)
  pooled <- suppressMessages(efa_mi(identical_list, n_factors = k, n_obs = N_id,
                                    estimator = "ML", rotation = "oblimin",
                                    se = "information"))
  oracle <- efa_fit(cormat, n_factors = k, n_obs = N_id, estimator = "ML",
                    rotation = "oblimin", se = "information")

  # Results are produced (no abort) and carry the documentation flag.
  expect_false(is.null(pooled$SE$rot_loadings))
  expect_identical(pooled$MI$rot_loadings$method, "signed_permutation_approx")

  # Signed-permutation reuse of the per-fit rotated SE: with identical imputations
  # the alignment is the identity, so the within-imputation variance (Ubar) is the
  # single-fit SE exactly. The pooled SE differs only by the tiny between-imputation
  # variance the iterative oblique Procrustes alignment injects into the per-fit
  # rotated point estimates (the closed-form orthogonal path has none); its
  # magnitude depends on the oblimin flat-optimum geometry, so allow headroom.
  expect_equal(unname(pooled$SE$rot_loadings), unname(oracle$SE$rot_loadings),
               tolerance = 1e-3)

  fmi <- pooled$MI$rot_loadings$FMI
  expect_true(all(abs(fmi[is.finite(fmi)]) < 1e-2))
})

# ---- Group 7 ---------------------------------------------------------------

test_that("oblique Phi and Structure SE pooling: shapes, diag(Phi SE) = 0, symmetry, invariance, flags", {
  set.seed(42)
  pooled <- suppressMessages(efa_mi(identical_list, n_factors = k, n_obs = N_id,
                                    estimator = "ML", rotation = "oblimin",
                                    se = "information"))
  oracle <- efa_fit(cormat, n_factors = k, n_obs = N_id, estimator = "ML",
                    rotation = "oblimin", se = "information")

  # Phi SE: k x k, fixed unit diagonal -> zero SE, symmetric. (1e-3 headroom for
  # the iterative-oblique-Procrustes B injection, as in the previous group.)
  expect_identical(dim(pooled$SE$Phi), c(k, k))
  expect_equal(diag(pooled$SE$Phi), rep(0, k), tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(pooled$SE$Phi, t(pooled$SE$Phi), tolerance = 1e-12)
  expect_equal(unname(pooled$SE$Phi), unname(oracle$SE$Phi), tolerance = 1e-3)
  expect_identical(pooled$MI$Phi$method, "signed_permutation_approx")

  # The fixed unit diagonal carries no MI diagnostics (NA), unlike the off-diagonal.
  expect_true(all(is.na(diag(pooled$MI$Phi$FMI))))
  expect_true(all(is.na(diag(pooled$MI$Phi$df))))

  # Structure SE: p x k, invariance under identical imputations.
  expect_identical(dim(pooled$SE$Structure), c(p_vars, k))
  expect_equal(unname(pooled$SE$Structure), unname(oracle$SE$Structure),
               tolerance = 1e-3)
  expect_identical(pooled$MI$Structure$method, "signed_permutation_approx")
})

# ---- Group 8 ---------------------------------------------------------------

test_that("se = 'information' + rotation fills the rotated SE/CI/MI slots with correct shapes", {
  withr::local_seed(1)
  # Orthogonal: rot_loadings + communalities; no Phi/Structure.
  rot_dn <- dimnames(unclass(pooled_varimax$rot_loadings))

  expect_identical(dim(pooled_varimax$SE$rot_loadings), c(p_vars, k))
  expect_identical(dimnames(pooled_varimax$SE$rot_loadings), rot_dn)
  expect_identical(dim(pooled_varimax$CI$rot_loadings$lower), c(p_vars, k))
  expect_identical(dim(pooled_varimax$CI$rot_loadings$upper), c(p_vars, k))
  expect_setequal(names(pooled_varimax$MI$rot_loadings),
                  c("RIV", "FMI", "df", "method"))
  expect_identical(dim(pooled_varimax$MI$rot_loadings$df), c(p_vars, k))

  expect_length(pooled_varimax$SE$communalities, p_vars)
  expect_length(pooled_varimax$CI$communalities$lower, p_vars)
  expect_setequal(names(pooled_varimax$MI$communalities),
                  c("RIV", "FMI", "df", "method"))

  expect_null(pooled_varimax$SE$Phi)
  expect_null(pooled_varimax$SE$Structure)
  expect_null(pooled_varimax$replicates)

  # Oblique: adds Phi and Structure.
  pooled_oblq <- suppressMessages(efa_mi(identical_list, n_factors = k, n_obs = N_id,
                                         estimator = "ML", rotation = "oblimin",
                                         se = "information"))
  expect_identical(dim(pooled_oblq$SE$Phi), c(k, k))
  expect_identical(dim(pooled_oblq$CI$Phi$lower), c(k, k))
  expect_identical(dim(pooled_oblq$SE$Structure), c(p_vars, k))
  expect_setequal(names(pooled_oblq$MI$Structure),
                  c("RIV", "FMI", "df", "method"))

  # Unrotated families keep their RIV/FMI/df-only MI shape (no method tag).
  expect_setequal(names(pooled_oblq$MI$unrot_loadings), c("RIV", "FMI", "df"))
  expect_setequal(names(pooled_oblq$MI$uniquenesses), c("RIV", "FMI", "df"))
})

# ---- Group 9 ---------------------------------------------------------------

test_that("an unreliable per-imputation rotated SE warns and NA-blanks the pooled rotated SE family", {
  withr::local_seed(1)
  base_fit <- efa_fit(cormat, n_factors = k, n_obs = N_id, estimator = "ML",
                      rotation = "oblimin", se = "information")
  fits <- replicate(3L, base_fit, simplify = FALSE)

  # Mimic a fit whose rotated-SE Jacobian could not be reproduced: efa_fit() leaves the
  # rotated SE matrices NA-filled while the unrotated covariance stays reliable, so
  # the whole-fit vcov reliability gate does not catch it.
  fits[[2]]$SE$rot_loadings[] <- NA_real_
  fits[[2]]$SE$Phi[]          <- NA_real_
  fits[[2]]$SE$Structure[]    <- NA_real_

  unrot_list <- lapply(fits, function(f) unclass(f$unrot_loadings))
  aligned <- EFAtools:::.efa_pooled_align_unrotated_list(
    unrot_list, align_unrotated = "signed_tucker_congruence"
  )
  rot_list <- lapply(fits, function(f) unclass(f$rot_loadings))
  phi_list <- lapply(fits, function(f) f$Phi)
  str_list <- Map(function(L, Phi) L %*% Phi, rot_list, phi_list)
  h2 <- EFAtools:::.efa_pooled_communalities(rot_list[[1]], phi_list[[1]])

  expect_warning(
    pooled <- EFAtools:::.efa_pooled_analytic_pool(
      fits = fits,
      unrot_loadings_aligned = aligned$loadings,
      align_meta = aligned$meta,
      ci = 0.95,
      align_unrotated = "signed_tucker_congruence",
      rotation_type = "oblique",
      rot_loadings = rot_list,
      phis = phi_list,
      structure_loadings = str_list,
      mean_structure_loadings = str_list[[1]],
      mean_phis = phi_list[[1]],
      h2 = h2
    ),
    class = "efa_pooled_rotated_se_unreliable"
  )

  # The affected rotated families are fully NA-blanked by the fail-closed mask,
  # while the gauge-invariant communalities and the unrotated families stay finite.
  expect_true(all(is.na(pooled$SE$rot_loadings)))
  expect_true(all(is.na(pooled$SE$Structure)))
  expect_true(all(is.na(pooled$SE$Phi[upper.tri(pooled$SE$Phi)])))
  expect_false(all(is.na(pooled$SE$unrot_loadings)))
  expect_false(all(is.na(pooled$SE$communalities)))
})

# ---- Group 10 --------------------------------------------------------------

# Distinct "imputations": independent samples from one population.
draw_imps <- function(L, m, n) {
  R <- tcrossprod(L)
  diag(R) <- 1
  lapply(seq_len(m), function(i) {
    X <- matrix(stats::rnorm(n * nrow(L)), n) %*% chol(R)
    colnames(X) <- paste0("V", seq_len(nrow(L)))
    X
  })
}

test_that("np-boot pools the rotated standard errors of the component fits", {
  skip_on_cran()
  group <- kronecker(diag(2), c(.6, .5, .4, .5))

  for (rot in c("oblimin", "bifactorT")) {
    withr::local_seed(4)
    L <- if (rot == "bifactorT") cbind(.6, group) else group + .1
    pooled <- suppressWarnings(efa_mi(draw_imps(L, 3, 400), n_factors = ncol(L),
                                      estimator = "ULS", rotation = rot, se = "np-boot",
                                      b_boot = 6, seed = 1))
    m <- length(pooled$fits)
    # The point estimates of each imputation, rotated to the solution of the medoid.
    aligned <- pooled$alignment$target_rotations
    aligned[[pooled$alignment$anchor]] <-
      list(loadings = pooled$alignment$target, Phi = pooled$fits[[pooled$alignment$anchor]]$Phi)
    ord <- Map(function(a, f) EFAtools:::.align_solution(a$loadings, f$rot_loadings)$factor_order,
               aligned, pooled$fits)
    rubin <- function(est, se) {
      est <- do.call(cbind, lapply(est, as.vector))
      se <- do.call(cbind, lapply(se, as.vector))
      sqrt(rowMeans(se^2) + (1 + 1 / m) * apply(est, 1, stats::var))
    }

    expect_equal(
      as.vector(pooled$SE$rot_loadings),
      rubin(lapply(aligned, function(a) unclass(a$loadings)),
            Map(function(f, o) f$SE$rot_loadings[, o], pooled$fits, ord)),
      tolerance = 1e-8, info = rot
    )
    if (rot == "oblimin") {
      expect_equal(
        pooled$SE$Phi[1, 2],
        rubin(lapply(aligned, function(a) a$Phi[1, 2]),
              Map(function(f, o) f$SE$Phi[o, o][1, 2], pooled$fits, ord))[[1]],
        tolerance = 1e-8
      )
      expect_equal(
        as.vector(pooled$SE$Structure),
        rubin(lapply(aligned, function(a) unclass(a$loadings) %*% a$Phi),
              Map(function(f, o) f$SE$Structure[, o], pooled$fits, ord)),
        tolerance = 1e-8
      )
    }
  }
})

test_that("np-boot replicates follow the aligned solution, and a failed rotation is excluded", {
  withr::local_seed(5)
  imps <- draw_imps(kronecker(diag(3), c(.7, .6, .5)) + .1, 2, 300)
  fits <- lapply(imps, function(x) {
    suppressWarnings(efa_fit(x, n_factors = 3, estimator = "ULS", rotation = "oblimin",
                             se = "np-boot", b_boot = 10, seed = 1))
  })
  L_rot <- lapply(fits, function(f) unclass(f$rot_loadings))
  Phi <- lapply(fits, function(f) f$Phi)
  Str <- lapply(fits, function(f) unclass(f$Structure))
  pool <- function(fits) {
    L_unrot <- lapply(fits, function(f) unclass(f$unrot_loadings))
    EFAtools:::.efa_pooled_bootstrap_pool(
      fits = fits, orig_R_list = lapply(fits, `[[`, "orig_R"),
      unrot_loadings_aligned = L_unrot, mean_unrot_loadings = L_unrot[[1]],
      rot_loadings = L_rot, phis = Phi, structure_loadings = Str,
      mean_structure_loadings = Str[[1]], rotation_type = "oblique",
      h2 = fits[[1]]$h2, residuals = fits[[1]]$residuals
    )
  }
  ref <- pool(fits)
  expect_equal(ref$replicates$Phi[[1]][, 2], fits[[1]]$replicates$Phi[1, 2, ])

  # Exchange the factors of one component fit and reflect one of them. The cyclic order is
  # not its own inverse, and three factors make a wrong order visible in `Phi`.
  swapped <- fits
  o <- c(2, 3, 1)
  s <- c(-1, 1, 1)
  flip <- function(a) sweep(a[, o, , drop = FALSE], 2, s, `*`)
  f <- swapped[[1]]
  f$rot_loadings <- L_rot[[1]][, o] %*% diag(s)
  f$replicates$rot_loadings <- flip(f$replicates$rot_loadings)
  f$replicates$Structure <- flip(f$replicates$Structure)
  f$replicates$Phi <- sweep(f$replicates$Phi[o, o, ], 1:2, tcrossprod(s), `*`)
  swapped[[1]] <- f
  res <- pool(swapped)
  for (nm in c("rot_loadings", "Phi", "Structure")) {
    expect_equal(res$replicates[[nm]], ref$replicates[[nm]], info = nm)
  }

  # A replicate that was fitted but not rotated leaves only the rotated families.
  failed <- fits
  for (nm in c("rot_loadings", "Phi", "Structure")) failed[[2]]$replicates[[nm]][, , 3] <- NA
  expect_warning(res <- pool(failed), class = "efa_pooled_boot_nonconv")
  expect_identical(res$MI$bootstrap_rotation_failures, c(0L, 1L))
  expect_identical(res$MI$bootstrap_rotation_valid, c(10L, 9L))
  expect_true(all(is.na(res$replicates$rot_loadings[[2]][3, ])))
  expect_true(all(is.finite(res$SE$rot_loadings)))
  expect_equal(res$SE$communalities, ref$SE$communalities)
})

test_that("an invalid alignment of one imputation withholds the pooled rotated np-boot SEs", {
  withr::local_seed(5)
  imps <- draw_imps(kronecker(diag(2), c(.7, .6, .5, .6)) + .1, 3, 300)
  # The first alignment is invalid: efa_procrustes() then returns zero loadings.
  align <- efa_procrustes
  n_call <- 0
  local_mocked_bindings(efa_procrustes = function(...) {
    n_call <<- n_call + 1
    out <- align(...)
    if (n_call == 1) {
      out$valid <- FALSE
      out$loadings[] <- 0
      out$Phi[] <- 0
    }
    out
  })
  classes <- character()
  pooled <- withCallingHandlers(
    efa_mi(imps, n_factors = 2, estimator = "ULS", rotation = "oblimin", se = "np-boot",
           b_boot = 4, seed = 1),
    warning = function(w) {
      classes <<- c(classes, class(w)[1])
      invokeRestart("muffleWarning")
    })

  expect_true(all(c("efa_pooled_align_failed", "efa_pooled_boot_nonconv") %in% classes))
  bad <- pooled$alignment$point_rotation_failures
  expect_identical(pooled$MI$bootstrap_rotation_failures, replace(integer(3), bad, 4L))
  for (nm in c("rot_loadings", "Structure")) {
    expect_true(all(is.na(pooled$SE[[nm]])), info = nm)
  }
  expect_true(is.na(pooled$SE$Phi[1, 2]))
  expect_true(all(is.finite(pooled$SE$residuals[lower.tri(pooled$SE$residuals)])))
  expect_no_error(format(summary(pooled)))
})
