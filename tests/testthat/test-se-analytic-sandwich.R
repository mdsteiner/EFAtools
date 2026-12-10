# Robust (Godambe sandwich) standard errors and the scaled (Satorra-Bentler) chi-square for the
# ordinal/polychoric path (method ML/ULS/DWLS, cor_method poly/tetra).

# The unrotated two-factor polychoric DWLS fit on the first eight DOSPERT items is the reference
# sandwich fit for the SE/CI schema, the CI-provenance note and the unscaled statistic alike. Its
# cost is the polychoric correlations and their full 28 x 28 ACOV over 3,123 rows, so it is built
# once and shared. The memoisation is lazy because one of the three consumers is skipped on CRAN,
# where building it would be wasted work; the fit takes no random draws, so sharing it cannot
# perturb any RNG stream.
.dwls_sandwich_fit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- EFA(DOSPERT_raw[, 1:8], n_factors = 2, cor_method = "poly", method = "DWLS",
                    rotation = "none", se = "sandwich")
    }
    cache
  }
})

test_that("sandwich SEs fill the unrotated SE/CI schema and a scaled chi-square", {
  fit <- .dwls_sandwich_fit()

  # Unrotated loading and uniqueness SEs are present, finite, and positive.
  expect_equal(dim(fit$SE$unrot_loadings), c(8L, 2L))
  expect_true(all(is.finite(fit$SE$unrot_loadings)))
  expect_true(all(fit$SE$unrot_loadings > 0))
  expect_length(fit$SE$uniquenesses, 8L)
  expect_true(all(is.finite(fit$SE$uniquenesses)))

  # Wald intervals bracket the point estimates.
  ci <- fit$CI$unrot_loadings
  expect_true(all(ci$lower <= unclass(fit$unrot_loadings)))
  expect_true(all(ci$upper >= unclass(fit$unrot_loadings)))

  # The scaled chi-square block is populated (it is NA from .gof() for DWLS).
  fi <- fit$fit_indices
  expect_true(is.finite(fi$chi))
  expect_true(is.finite(fi$p_chi))
  expect_true(all(is.finite(c(fi$CFI, fi$TLI, fi$RMSEA))))
  expect_identical(fi$chi_scaled_type, "scaled.shifted")
  expect_true(all(is.finite(c(fi$chi_scaling, fi$chi_shift, fi$chi_unscaled,
                              fi$chi_mean_adjusted, fi$chi_mean_var, fi$df_mean_var))))
  # AIC/BIC/ECVI are likelihood-ratio chi-square criteria with no meaning for the moment-scaled
  # statistic, so they are deliberately left NA on the sandwich path.
  expect_true(all(is.na(c(fi$AIC, fi$BIC, fi$ECVI))))
})


test_that("the unrotated sandwich CI tables name the robust sandwich, not the information matrix", {
  skip_on_cran()

  fit <- .dwls_sandwich_fit()

  # The CI table titles of a robust (Godambe sandwich) fit must name the sandwich covariance,
  # not the expected information matrix (which is correct only for se = "information").
  body <- cli::ansi_strip(format(summary(fit)))
  expect_true(any(grepl("Wald CIs (robust sandwich)", body, fixed = TRUE)))
  expect_false(any(grepl("expected information", body)))
})


test_that(".chi_fit_indices is robust to an undefined (NA) baseline chi-square", {
  # A degenerate scaled baseline yields chi_null = NA while the model chi stays finite; the shared
  # fit-index helper must return NA CFI/TLI (not error) and still compute the model-only RMSEA. The
  # scaled path passes its statistics as the noncentrality inputs (chi_cfi / chi_null_cfi).
  idx <- EFAtools:::.chi_fit_indices(chi = 50, df = 10, chi_null = NA_real_,
                                     df_null = 28, N = 500, m = 8, ci = TRUE,
                                     chi_cfi = 50, chi_null_cfi = NA_real_)
  expect_true(is.na(idx$CFI))
  expect_true(is.na(idx$TLI))
  expect_true(is.na(idx$p_null))
  expect_true(is.finite(idx$RMSEA))
  expect_true(is.finite(idx$p_chi))
})


test_that("the unscaled sandwich statistic equals the DWLS objective Fm", {
  fit <- .dwls_sandwich_fit()
  # T = N (s - sigma)' V (s - sigma) with V = 1/diag(Gamma) equals the weighted off-diagonal
  # objective the DWLS backend minimised, because the variance-scale weights absorb the N.
  expect_equal(fit$fit_indices$chi_unscaled, fit$fit_indices$Fm, tolerance = 1e-8)
})


test_that("requesting the sandwich does not change the DWLS point estimate", {
  dat <- DOSPERT_raw[, 1:6]
  base <- EFA(dat, n_factors = 1, cor_method = "poly", method = "DWLS",
              rotation = "none", se = "none")
  rob <- EFA(dat, n_factors = 1, cor_method = "poly", method = "DWLS",
             rotation = "none", se = "sandwich")
  # Both fit on the listwise-complete rows, and the full ACOV's diagonal reproduces the DWLS
  # "diag" weights, so the converged loadings are identical (up to the optimiser tolerance).
  expect_equal(unclass(rob$unrot_loadings), unclass(base$unrot_loadings), tolerance = 1e-6)
})


test_that("sandwich SEs propagate through an oblique rotation", {
  dat <- DOSPERT_raw[, 1:8]
  fit <- EFA(dat, n_factors = 2, cor_method = "poly", method = "DWLS",
             rotation = "oblimin", se = "sandwich")

  expect_equal(dim(fit$SE$rot_loadings), c(8L, 2L))
  expect_true(all(is.finite(fit$SE$rot_loadings)))
  # Factor correlations: a symmetric SE matrix with a fixed (zero-variance) unit diagonal. It
  # carries the factor names, so compare the diagonal on its values alone.
  expect_equal(dim(fit$SE$Phi), c(2L, 2L))
  expect_equal(unname(diag(fit$SE$Phi)), c(0, 0))
  expect_equal(fit$SE$Phi, t(fit$SE$Phi))
  expect_true(is.finite(fit$SE$Phi[1, 2]))
  # Structure coefficients and communalities are reported for the oblique solution.
  expect_equal(dim(fit$SE$Structure), c(8L, 2L))
  expect_length(fit$SE$communalities, 8L)
  # Communalities are rotation-invariant, so their SEs equal the unrotated uniqueness SEs.
  expect_equal(unname(fit$SE$communalities), unname(fit$SE$uniquenesses),
               tolerance = 1e-8)

  # The rotated SEs come from the unrotated loading covariance through the rotation Jacobian of
  # `.se_information_rotated()`, the same code as for `se = "information"`. A numerical delta
  # method checks that propagation in test-se-analytic-information.R; the single-factor sandwich
  # covariance has a lavaan robust.sem oracle below.
})


test_that("sandwich SEs are available for ULS and ML on the ordinal path", {
  dat <- DOSPERT_raw[, 1:8]
  fits <- list()
  for (m in c("ULS", "ML")) {
    fits[[m]] <- fit <- EFA(dat, n_factors = 2, cor_method = "poly", method = m,
                            rotation = "none", se = "sandwich")
    expect_true(all(is.finite(fit$SE$unrot_loadings)),
                info = paste("method", m))
    expect_true(is.finite(fit$fit_indices$chi), info = paste("method", m))
  }
  # For ML the corrected statistic is N times the ML discrepancy (the likelihood-ratio statistic).
  # Fm is the optimizer's objective, so allow for its convergence error.
  fi_ml <- fits$ML$fit_indices
  expect_equal(fi_ml$chi_unscaled, fits$ML$settings$N * fi_ml$Fm, tolerance = 1e-6)
})


test_that("sandwich SEs reject the unsupported method/rotation/correlation combinations", {
  dat <- DOSPERT_raw[, 1:6]
  cormat <- test_models$baseline$cormat

  # Continuous correlations have no polychoric ACOV for the robust meat.
  expect_error(
    EFA(dat, n_factors = 2, cor_method = "pearson", method = "DWLS", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # PAF has no discrepancy-based information for a sandwich.
  expect_error(
    EFA(dat, n_factors = 2, cor_method = "poly", method = "PAF", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # promax and simplimax have no usable analytic rotation Jacobian.
  expect_error(
    EFA(dat, n_factors = 2, cor_method = "poly", method = "DWLS",
        rotation = "promax", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  expect_error(
    EFA(dat, n_factors = 2, cor_method = "poly", method = "DWLS",
        rotation = "simplimax", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # A correlation matrix carries no raw data to estimate the polychoric ACOV from. (DWLS rejects a
  # correlation matrix even earlier, via its own weight precondition, so use ML here to exercise
  # the sandwich-specific raw-data guard.)
  expect_error(
    EFA(cormat, n_factors = 3, N = 500, cor_method = "poly", method = "ML", se = "sandwich"),
    class = "efa_se_unsupported"
  )
})


test_that("single-factor sandwich loading SEs match lavaan robust.sem (DWLS and ULS)", {
  skip_on_cran()
  skip_if_not_installed("lavaan", minimum_version = "0.7-3")

  dat <- as.data.frame(DOSPERT_raw[, 1:6])
  vn <- colnames(dat)
  mod <- paste0("f =~ ", paste(vn, collapse = " + "))

  for (m in c("DWLS", "ULS")) {
    for (b in c("observed", "expected")) {
      fit <- efa_fit(dat, n_factors = 1, cor_method = "poly", estimator = m,
                     rotation = "none", se = "sandwich",
                     estimate_control = estimate_control(sandwich_bread = b))

      lfit <- lavaan::cfa(mod, data = dat, ordered = vn, estimator = m, se = "robust.sem",
                          std.lv = TRUE, information.bread = b)
      pe <- lavaan::parameterEstimates(lfit, standardized = TRUE)
      lam <- pe[pe$op == "=~", ]
      L_lav <- lam$std.all
      SE_lav <- lam$se
      # lavaan scales its WLS objective by (N - 1)/N, and its observed bread keeps that factor,
      # so its observed-bread covariance is larger by (N / (N - 1))^2. The expected bread has
      # no such factor.
      N <- lavaan::nobs(lfit)
      if (b == "observed") SE_lav <- SE_lav * (N - 1) / N

      sgn <- sign(sum(as.numeric(fit$unrot_loadings) * L_lav))

      # One factor: no rotational indeterminacy, so the loadings (up to sign) and their robust
      # SEs are directly comparable. The gaps (about 5e-6) come from the small difference in
      # the polychoric correlations.
      expect_equal(as.numeric(fit$unrot_loadings) * sgn, L_lav, tolerance = 1e-4,
                   info = paste(m, b))
      expect_equal(as.numeric(fit$SE$unrot_loadings), SE_lav, tolerance = 5e-5,
                   info = paste(m, b))
    }
  }
})


test_that("the scaled chi-square matches lavaan WLSMV", {
  skip_on_cran()
  skip_if_not_installed("lavaan")

  dat <- as.data.frame(DOSPERT_raw[, 1:8])
  vn <- colnames(dat)

  fit <- EFA(dat, n_factors = 2, cor_method = "poly", method = "DWLS",
             rotation = "none", se = "sandwich")

  lf <- lavaan::efa(dat, nfactors = 2, ordered = vn, estimator = "DWLS",
                    rotation = "geomin", test = "scaled.shifted", se = "robust.sem")
  lfit <- lf[[1]]
  ss <- lavaan::lavInspect(lfit, "test")[["scaled.shifted"]]

  # The scaled-shifted statistic, its shift, and the degrees of freedom match lavaan WLSMV; the
  # chi-square gap (4e-4) is the small polychoric-correlation difference (the shift, a function
  # of the scale-invariant trace coefficients, matches more tightly).
  expect_equal(fit$fit_indices$df, ss$df)
  expect_equal(fit$fit_indices$chi, ss$stat, tolerance = 2e-3)
  expect_equal(fit$fit_indices$chi_shift, ss$shift.parameter, tolerance = 1e-3)
  # lavaan stores the scaling factor as the reciprocal of the multiplier a.
  expect_equal(1 / fit$fit_indices$chi_scaling, ss$scaling.factor, tolerance = 1e-3)
})


test_that("the EFAtools polychoric Gamma matches lavaan's NACOV up to the N scale", {
  skip_on_cran()
  skip_if_not_installed("lavaan")

  dat <- as.data.frame(DOSPERT_raw[, 1:6])
  vn <- colnames(dat)

  poly <- EFAtools:::.polychoric(as.matrix(dat), binary_only = FALSE, acov = "full")
  N <- sum(stats::complete.cases(dat))

  lf <- lavaan::efa(dat, nfactors = 1, ordered = vn, estimator = "DWLS", se = "robust.sem")
  lfit <- lf[[1]]
  Glav <- lavaan::lavInspect(lfit, "gamma")
  if (is.list(Glav)) Glav <- Glav[[1]]
  cor_rows <- grep("~~", rownames(Glav))
  Glav_corr <- unname(Glav[cor_rows, cor_rows])

  # EFAtools' Gamma is on the variance scale Var(rho-hat); lavaan's NACOV is N times that.
  rel_F <- norm(N * poly$acov - Glav_corr, "F") / norm(Glav_corr, "F")
  expect_lt(rel_F, 1e-3)
})


# Continuous (Pearson) path: the fourth-moment (ADF; Browne, 1984) covariance of the sample
# correlations is the robust meat for method ML/ULS, giving MLM/MLR-style robust SEs and a scaled
# (Satorra-Bentler) chi-square without an ordinal correlation method.

# Deterministic non-normal continuous fixture: a k-factor model whose common factors and unique
# errors are standardised chi-square(1) draws (mean 0, variance 1, skew ~ 2.8, excess kurtosis
# ~ 12), so the columns are markedly non-normal and the ADF covariance departs clearly from
# normal theory. Each column has approximately unit variance and the population correlations are
# the simple-structure loading products.
.adf_fixture <- function(N, loadings, seed) {
  set.seed(seed)
  p <- nrow(loadings)
  k <- ncol(loadings)
  skew <- function(n) (stats::rchisq(n, df = 1) - 1) / sqrt(2)
  Fmat <- matrix(skew(N * k), N, k)
  E <- matrix(skew(N * p), N, p)
  uniq <- sqrt(pmax(1 - rowSums(loadings^2), 0))
  X <- Fmat %*% t(loadings) + sweep(E, 2L, uniq, "*")
  colnames(X) <- paste0("V", seq_len(p))
  as.data.frame(X)
}


test_that("continuous Pearson sandwich SEs fill the SE/CI schema and a scaled chi-square", {
  dat <- .adf_fixture(N = 600, loadings = matrix(c(.7, .65, .6, .75, .55, .5, .45, .6), ncol = 1L),
                      seed = 1)

  for (m in c("ML", "ULS")) {
    fit <- EFA(dat, n_factors = 1, cor_method = "pearson", method = m,
               rotation = "none", se = "sandwich")

    # Unrotated loading and uniqueness SEs are present, finite, and positive.
    expect_true(all(is.finite(fit$SE$unrot_loadings)), info = m)
    expect_true(all(fit$SE$unrot_loadings > 0), info = m)
    expect_true(all(is.finite(fit$SE$uniquenesses)), info = m)

    # Wald intervals bracket the point estimates.
    ci <- fit$CI$unrot_loadings
    expect_true(all(ci$lower <= unclass(fit$unrot_loadings)), info = m)
    expect_true(all(ci$upper >= unclass(fit$unrot_loadings)), info = m)

    # The scaled chi-square block is populated (the unscaled ML/ULS discrepancy is not robust to
    # non-normality).
    fi <- fit$fit_indices
    expect_true(is.finite(fi$chi), info = m)
    expect_true(is.finite(fi$p_chi), info = m)
    expect_true(all(is.finite(c(fi$CFI, fi$TLI, fi$RMSEA))), info = m)
    expect_identical(fi$chi_scaled_type, "scaled.shifted")
    expect_true(all(is.na(c(fi$AIC, fi$BIC, fi$ECVI))), info = m)
  }
})


test_that("continuous Pearson sandwich SEs propagate through an oblique rotation", {
  L <- matrix(0, 8L, 2L)
  L[1:4, 1] <- c(.7, .65, .6, .55)
  L[5:8, 2] <- c(.7, .6, .65, .5)
  dat <- .adf_fixture(N = 700, loadings = L, seed = 2)

  fit <- EFA(dat, n_factors = 2, cor_method = "pearson", method = "ML",
             rotation = "oblimin", se = "sandwich")

  expect_equal(dim(fit$SE$rot_loadings), c(8L, 2L))
  expect_true(all(is.finite(fit$SE$rot_loadings)))
  expect_equal(dim(fit$SE$Phi), c(2L, 2L))
  expect_equal(unname(diag(fit$SE$Phi)), c(0, 0))
  expect_equal(fit$SE$Phi, t(fit$SE$Phi))
  expect_true(is.finite(fit$SE$Phi[1, 2]))
  expect_equal(dim(fit$SE$Structure), c(8L, 2L))
  expect_length(fit$SE$communalities, 8L)
  # Communalities are rotation-invariant, so their SEs equal the unrotated uniqueness SEs.
  expect_equal(unname(fit$SE$communalities), unname(fit$SE$uniquenesses),
               tolerance = 1e-8)
})


test_that("continuous Pearson sandwich rejects the unsupported method/rotation/data combinations", {
  dat <- .adf_fixture(N = 400, loadings = matrix(c(.7, .6, .65, .55, .5, .6), ncol = 1L), seed = 3)
  cormat <- test_models$baseline$cormat

  # DWLS has no continuous asymptotic covariance (it is an ordinal estimator).
  expect_error(
    EFA(dat, n_factors = 1, cor_method = "pearson", method = "DWLS", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # promax and simplimax have no usable analytic rotation Jacobian.
  expect_error(
    EFA(dat, n_factors = 2, cor_method = "pearson", method = "ML",
        rotation = "promax", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  expect_error(
    EFA(dat, n_factors = 2, cor_method = "pearson", method = "ML",
        rotation = "simplimax", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # Spearman/Kendall correlations have no fourth-moment covariance in this implementation.
  expect_error(
    EFA(dat, n_factors = 1, cor_method = "spearman", method = "ML", se = "sandwich"),
    class = "efa_se_unsupported"
  )
  # A correlation matrix carries no raw data to estimate the ADF covariance from.
  expect_error(
    EFA(cormat, n_factors = 3, N = 500, cor_method = "pearson", method = "ML", se = "sandwich"),
    class = "efa_se_unsupported"
  )
})


test_that(".prepare_cor_input rejects a full ADF covariance for non-Pearson correlations", {
  dat <- .adf_fixture(N = 200, loadings = matrix(c(.7, .6, .5, .55), ncol = 1L), seed = 7)
  # The fourth-moment ADF covariance is Pearson-specific; a rank correlation with acov = "full"
  # would mismatch R and Gamma. EFA() gates this earlier, but the helper guards its own contract.
  expect_error(
    EFAtools:::.prepare_cor_input(as.matrix(dat), cor_method = "spearman", acov = "full"),
    class = "efa_acov_unsupported"
  )
})


test_that("the continuous ADF Gamma matches lavaan's correlation NACOV up to the N scale", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if(utils::packageVersion("lavaan") < "0.6.9")

  L <- matrix(c(.7, .65, .6, .75, .55, .5), ncol = 1L)
  dat <- .adf_fixture(N = 600, loadings = L, seed = 4)
  vn <- colnames(dat)
  N <- nrow(dat)

  Gamma <- EFAtools:::.adf_gamma(as.matrix(dat))

  # Use WLS. From lavaan 0.7-3, an ML-family estimator fits correlation structures in the
  # covariance metric, where the NACOV is that of the covariances.
  mod <- paste0("f =~ ", paste(vn, collapse = " + "))
  lfit <- lavaan::cfa(mod, data = dat, estimator = "WLS", std.lv = TRUE,
                      correlation = TRUE, meanstructure = TRUE)
  Glav <- lavaan::lavInspect(lfit, "gamma")
  if (is.list(Glav)) Glav <- Glav[[1]]
  # correlation = TRUE drops the variance (Vi~~Vi) rows, leaving exactly the p(p-1)/2 off-diagonal
  # correlation rows in utils::combn(p, 2) order. `correlation` is consumed via ... (not a formal
  # cfa() argument), so a lavaan build that silently ignored it keeps the variance rows (a
  # covariance-structure NACOV that is not comparable) -- detect that and skip rather than fail on
  # a feature-version guard that does not track when the option landed.
  sides <- strsplit(rownames(Glav), "~~")
  is_var <- vapply(sides, function(s) length(s) == 2L && s[1] == s[2], logical(1))
  skip_if(any(is_var), "this lavaan build did not apply correlation = TRUE")
  cor_rows <- which(vapply(sides, function(s) length(s) == 2L && s[1] != s[2], logical(1)))
  Glav_corr <- unname(Glav[cor_rows, cor_rows])

  # EFAtools' Gamma is on the variance scale Var(rho-hat); lavaan's NACOV is N times that.
  rel_F <- norm(N * unname(Gamma) - Glav_corr, "F") / norm(Glav_corr, "F")
  expect_lt(rel_F, 1e-4)
})


test_that("continuous 1-factor sandwich (ML, ULS) matches lavaan (scaled: 0.7-2)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if(utils::packageVersion("lavaan") < "0.6.9")

  L <- matrix(c(.7, .65, .6, .75, .55, .5), ncol = 1L)
  dat <- .adf_fixture(N = 700, loadings = L, seed = 5)
  vn <- colnames(dat)
  mod <- paste0("f =~ ", paste(vn, collapse = " + "))

  # The ML oracle is lavaan MLMV (= ML + scaled.shifted test + robust.sem SEs); the ULS oracle
  # (at the end of this block) is lavaan ULS with robust.sem SEs. For continuous data lavaan uses
  # the expected bread by default, so the EFAtools fits use it too.
  ec_exp <- estimate_control(sandwich_bread = "expected")
  fit <- efa_fit(dat, n_factors = 1, cor_method = "pearson", estimator = "ML",
                 rotation = "none", se = "sandwich", estimate_control = ec_exp)

  lfit <- lavaan::cfa(mod, data = dat, estimator = "MLMV", std.lv = TRUE,
                      correlation = TRUE, meanstructure = TRUE)
  pe <- lavaan::parameterEstimates(lfit)
  lam <- pe[pe$op == "=~", ]
  L_lav <- lam$est; SE_lav <- lam$se

  L_efa <- as.numeric(fit$unrot_loadings)
  sgn <- sign(sum(L_efa * L_lav))

  # One factor: no rotational indeterminacy, and the Pearson correlations are identical to
  # lavaan's, so the loadings (up to sign) and their robust SEs match closely. In lavaan 0.7-2 the
  # SEs differ only by the N vs N-1 convention (a uniform ~sqrt(N/(N-1)) ratio). The covariance-
  # metric fit of lavaan 0.7-3 adds about 0.15 % to the mean relative difference, which the 2e-3
  # band bounds.
  expect_equal(L_efa * sgn, L_lav, tolerance = 0.01)
  expect_equal(as.numeric(fit$SE$unrot_loadings), SE_lav, tolerance = 2e-3)

  tests <- lavaan::lavInspect(lfit, "test")
  expect_equal(fit$fit_indices$df, tests[["standard"]]$df)
  # Same correlations and the same likelihood-ratio statistic N * F_ML.
  expect_equal(fit$fit_indices$chi_unscaled, tests[["standard"]]$stat, tolerance = 1e-4)
  # The scaled-shifted statistic, shift, and (reciprocal) scaling factor of lavaan 0.7-2 on this
  # fixture. From version 0.7-3, lavaan fits this model in the covariance metric, and these values
  # differ.
  expect_equal(fit$fit_indices$chi, 7.4917806, tolerance = 1e-4)
  expect_equal(fit$fit_indices$chi_shift, 0.5731367, tolerance = 1e-4)
  expect_equal(1 / fit$fit_indices$chi_scaling, 0.9358073, tolerance = 1e-4)

  # ULS: the same correlations, so the loadings and robust SEs agree to 1e-6 (relative).
  fit_uls <- efa_fit(dat, n_factors = 1, estimator = "ULS", rotation = "none", se = "sandwich",
                     estimate_control = ec_exp)
  lfit_uls <- lavaan::cfa(mod, data = dat, estimator = "ULS", std.lv = TRUE,
                          correlation = TRUE, se = "robust.sem")
  lam_uls <- lavaan::parameterEstimates(lfit_uls)
  lam_uls <- lam_uls[lam_uls$op == "=~", ]
  L_uls <- as.numeric(fit_uls$unrot_loadings)
  expect_equal(L_uls * sign(sum(L_uls * lam_uls$est)), lam_uls$est, tolerance = 1e-5)
  expect_equal(as.numeric(fit_uls$SE$unrot_loadings), lam_uls$se, tolerance = 1e-5)

  # The observed bread against lavaan's observed bread (from version 0.7-3), which carries the
  # extra factor (N / (N - 1))^2 on the covariance (see the polychoric oracle above).
  skip_if_not_installed("lavaan", minimum_version = "0.7-3")
  fit_obs <- efa_fit(dat, n_factors = 1, estimator = "ULS", rotation = "none", se = "sandwich")
  lfit_obs <- lavaan::cfa(mod, data = dat, estimator = "ULS", std.lv = TRUE, correlation = TRUE,
                          se = "robust.sem", information.bread = "observed")
  se_obs <- lavaan::parameterEstimates(lfit_obs)
  se_obs <- se_obs$se[se_obs$op == "=~"] * (nrow(dat) - 1) / nrow(dat)
  expect_equal(as.numeric(fit_obs$SE$unrot_loadings), se_obs, tolerance = 1e-5)
})


test_that("the ML scaled chi-square and baseline match lavaan (scaled: 0.7-2) under misfit", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if(utils::packageVersion("lavaan") < "0.6.9")

  # Two-factor data, one factor fitted: the misfit separates the likelihood-ratio statistic from
  # its quadratic approximation, and the baseline model always fits badly.
  L <- cbind(c(.7, .65, .6, 0, 0, 0), c(0, 0, 0, .75, .55, .5))
  dat <- .adf_fixture(N = 700, loadings = L, seed = 5)

  fit <- EFA(dat, n_factors = 1, cor_method = "pearson", method = "ML",
             rotation = "none", se = "sandwich")
  # This misspecified model has two local optima, so start lavaan at the EFAtools solution.
  st <- signif(as.numeric(fit$unrot_loadings), 4)
  mod <- paste0("f =~ ", paste0("start(", st, ")*", colnames(dat), collapse = " + "))
  lfit <- lavaan::cfa(mod, data = dat, estimator = "MLMV", std.lv = TRUE,
                      correlation = TRUE, meanstructure = TRUE)
  # Same optimum first, so a failure below points to the scaled statistic.
  expect_equal(fit$fit_indices$chi_unscaled, lavaan::fitMeasures(lfit, "chisq")[["chisq"]],
               tolerance = 1e-4)
  fi <- fit$fit_indices

  # lavaan 0.7-2 values on this fixture (chisq.scaled, baseline.chisq.scaled, cfi.robust,
  # tli.robust, rmsea.robust, and the bounds of its scaled-shifted interval). From version 0.7-3,
  # lavaan fits this model in the covariance metric, and these values differ under misfit.
  expect_equal(fi$chi, 124.4888004, tolerance = 1e-4)
  expect_equal(fi$chi_null, 305.8306729, tolerance = 1e-4)
  # Each value on its own: expect_equal() on a vector checks only the mean relative difference.
  robust <- c(fi$CFI, fi$TLI, fi$RMSEA, fi$RMSEA_LB, fi$RMSEA_UB)
  expect_lt(max(abs(robust / c(0.6092259, 0.3487099, 0.1843218, 0.1563576, 0.2137585) - 1)),
            1e-4)
})


test_that("polychoric robust CFI, TLI, and RMSEA match lavaan's ML-based (catML) indices", {
  skip_on_cran()
  skip_if_not_installed("lavaan", "0.6.13")

  dat <- as.data.frame(DOSPERT_raw[, 1:8])
  vn <- colnames(dat)
  for (m in c("DWLS", "ULS")) {
    fit <- efa_fit(dat, n_factors = 2, cor_method = "poly", estimator = m, rotation = "none",
                   se = "sandwich")
    lf <- lavaan::efa(dat, nfactors = 2, ordered = vn, estimator = m, rotation = "geomin",
                      test = "scaled.shifted", se = "robust.sem")[[1]]
    fm <- lavaan::fitMeasures(lf, c("cfi.robust", "tli.robust", "rmsea.robust"))
    fi <- fit$fit_indices
    # Both evaluate the ML discrepancy at the DWLS/ULS solution (Savalei, 2021). The small gap is
    # the polychoric correlation difference. lavaan's interval uses the mean-adjusted statistic, so
    # only the point values are compared.
    expect_equal(c(fi$CFI, fi$TLI, fi$RMSEA), unname(fm), tolerance = 1e-4, info = m)
  }
})


# Dense normal-theory (ML) weight on the off-diagonal correlations at Sigma = Lambda Lambda' with
# unit diagonal: entry P_ac P_bd + P_ad P_bc for pairs (a, b), (c, d), P = Sigma^-1 (Browne, 1974).
# The package never forms it; the tests use it as the reference for the structured products.
.dense_ml_weight <- function(L) {
  Sigma <- tcrossprod(L)
  diag(Sigma) <- 1
  P <- solve(Sigma)
  pr <- utils::combn(nrow(L), 2L)
  V <- matrix(0, ncol(pr), ncol(pr))
  for (s in seq_len(ncol(pr))) {
    a <- pr[1, s]
    b <- pr[2, s]
    V[, s] <- P[pr[1, ], a] * P[pr[2, ], b] + P[pr[1, ], b] * P[pr[2, ], a]
  }
  V
}


test_that("the scaled-test traces equal their dense forms", {
  # .scaled_chisq() never forms the projector U or the ML weight; check its traces against the dense
  # matrices for every weight, with two factors.
  dat <- as.data.frame(DOSPERT_raw[, 1:8])
  N <- nrow(dat)
  G <- N * .polychoric(as.matrix(dat), binary_only = FALSE, acov = "full")$acov

  for (m in c("DWLS", "ULS", "ML")) {
    fit <- efa_fit(dat, n_factors = 2, cor_method = "poly", estimator = m, rotation = "none",
                   se = "sandwich")
    L <- unclass(fit$unrot_loadings)
    pc <- .offdiag_sandwich_pieces(L, m, Gamma = G)
    st <- .scaled_chisq(fit, G, pc$pairs, pc$vdiag, pc$Abread, N, m)
    V <- if (m == "ML") .dense_ml_weight(L) else diag(pc$vdiag)
    df <- st$df

    # The weighted Jacobian, (V Delta)' Gamma, and the scaled test with that product given.
    expect_equal(pc$VD, V %*% pc$Delta, tolerance = 1e-12, info = m)
    VtG <- .vd_t_gamma(L, G, pc$pairs, pc$vdiag, pc$P)
    expect_equal(VtG, crossprod(pc$VD, unname(G)), tolerance = 1e-12, info = m)
    expect_equal(.scaled_chisq(fit, G, pc$pairs, pc$vdiag, pc$Abread, N, m, VtG), st,
                 tolerance = 1e-12, info = m)

    # c1 = tr(U Gamma), c2 = tr((U Gamma)^2) with U = V - V Delta A^- Delta' V.
    UG <- (V - pc$VD %*% pc$Abread %*% t(pc$VD)) %*% G
    expect_equal(c(st$chi_mean_adjusted, st$chi_scaling),
                 c(st$chi_unscaled * df / sum(diag(UG)), sqrt(df / sum(diag(UG %*% UG)))),
                 tolerance = 1e-10, info = m)

    # Robust-index traces of W_ml = M' Vml M, with M = I - Delta A^- Delta' V.
    M <- diag(ncol(pc$pairs)) - pc$Delta %*% pc$Abread %*% t(pc$VD)
    WG <- t(M) %*% .dense_ml_weight(L) %*% M %*% G
    expect_equal(c(st$c1_ml, st$c2_ml), c(sum(diag(WG)), sum(diag(WG %*% WG))),
                 tolerance = 1e-10, info = m)

    # Baseline: weight diag(v0), v0 = the DWLS/ULS weight or 1 for ML.
    v0 <- if (m == "ML") rep(1, ncol(pc$pairs)) else pc$vdiag
    R <- fit$orig_R
    T0 <- if (m == "ML") -N * log(det(R)) else N * sum(v0 * R[t(pc$pairs)]^2)
    V0G <- v0 * G
    expect_equal(st$chi_null,
                 .scaled_variants(T0, ncol(pc$pairs), sum(diag(V0G)), sum(diag(V0G %*% V0G)))$T_ss,
                 tolerance = 1e-10, info = m)
  }
})


test_that("the structured Delta and ML-weight products equal their dense forms", {
  # .scaled_chisq() never forms Delta' X, Delta Y, or Vml X as dense products; check the three
  # structured products against them with two factors, so that the p x k reshapes are exercised.
  set.seed(11)
  p <- 7
  L <- matrix(runif(p * 2, -0.3, 0.7), p, 2)
  pc <- .offdiag_sandwich_pieces(L, "ML")
  n <- ncol(pc$pairs)
  X <- matrix(rnorm(n * 3), n, 3)
  Y <- matrix(rnorm(p * 2 * 3), p * 2, 3)
  Sigma <- tcrossprod(L)
  diag(Sigma) <- 1

  expect_equal(.delta_t_apply(L, X, pc$pairs), crossprod(pc$Delta, X), tolerance = 1e-12)
  expect_equal(.delta_apply(L, Y, pc$pairs), pc$Delta %*% Y, tolerance = 1e-12)
  expect_equal(.ml_weight_apply(solve(Sigma), X, pc$pairs), .dense_ml_weight(L) %*% X,
               tolerance = 1e-12)
  # A method with no known weight gives no pieces, so the callers NA-fill.
  expect_null(.offdiag_sandwich_pieces(L, "PAF"))
})


test_that("robust indices reduce to the normal-theory RMSEA under a normal-theory Gamma", {
  # For ML, tr(U Gamma) = df exactly when Gamma is the inverse of the ML weight, so the robust
  # RMSEA is sqrt(max(T - df, 0) / (N df)) with T = N * F_ML.
  L2 <- cbind(c(.7, .65, .6, 0, 0, 0), c(0, 0, 0, .75, .55, .5))
  dat <- .adf_fixture(N = 700, loadings = L2, seed = 5)
  fit <- efa_fit(dat, n_factors = 1, cor_method = "pearson", estimator = "ML",
                 rotation = "none", se = "sandwich")
  N <- fit$settings$N
  L <- unclass(fit$unrot_loadings)
  G <- solve(.dense_ml_weight(L))
  pc <- .offdiag_sandwich_pieces(L, "ML", Gamma = G)
  st <- .scaled_chisq(fit, G, pc$pairs, pc$vdiag, pc$Abread, N, "ML")
  fi <- .apply_scaled_test(fit$fit_indices, st, N)

  df <- fit$fit_indices$df
  expect_equal(st$c1_ml, df, tolerance = 1e-8)
  expect_equal(fi$RMSEA, sqrt(max(st$chi_ml - df, 0) / (N * df)), tolerance = 1e-8)
  expect_lte(fi$RMSEA_LB, fi$RMSEA)
  expect_gte(fi$RMSEA_UB, fi$RMSEA)

  # The print method marks the robust indices.
  out <- format(fit)
  for (lbl in c("CFI (robust):", "TLI (robust):", "RMSEA (robust) [")) {
    expect_true(any(grepl(lbl, out, fixed = TRUE)), info = lbl)
  }
})


test_that("continuous sandwich SEs are in the same ballpark as the bootstrap (ML and ULS)", {
  skip_on_cran()

  L <- matrix(c(.7, .65, .6, .75, .55, .5), ncol = 1L)
  dat <- .adf_fixture(N = 500, loadings = L, seed = 6)

  for (m in c("ML", "ULS")) {
    rob <- EFA(dat, n_factors = 1, cor_method = "pearson", method = m,
               rotation = "none", se = "sandwich")
    boot <- EFA(dat, n_factors = 1, cor_method = "pearson", method = m,
                rotation = "none", se = "np-boot", b_boot = 50, seed = 123)

    se_rob <- as.numeric(rob$SE$unrot_loadings)
    se_boot <- as.numeric(boot$SE$unrot_loadings)

    # Robust and bootstrap SEs estimate the same sampling variability (observed median ratio ~1.02
    # for both ML and ULS). This is a coarse cross-check robust to the b_boot = 50 Monte-Carlo
    # noise -- the precise validation is the lavaan oracle above (ML and ULS); the band still
    # catches a gross (>~40%) systematic miscalibration of the robust SE.
    expect_true(all(se_rob > 0 & se_boot > 0), info = m)
    expect_gt(stats::median(se_rob / se_boot), 0.7)
    expect_lt(stats::median(se_rob / se_boot), 1.4)
  }
})


# Unrotated robust loading SEs are gauge-dependent: they must be scaled in the orientation the
# estimator reports its loadings in (Lambda'Lambda diagonal for the eigen-based ULS/DWLS, Lambda'
# Psi^-1 Lambda diagonal for ML; Lawley & Maxwell). Independent reference: the Godambe sandwich with
# the gauge-constraint Jacobian taken by CENTRAL FINITE DIFFERENCES of the orientation function,
# sharing no code with the package's analytic constraint (.se_sandwich_constraint). With `R` (the
# correlation matrix the model was fitted to), the bread is the observed information: central
# differences of the analytic gradient of F/2, sharing no code with `.observed_bread()`. Without
# `R`, it is the expected bread Delta' V Delta.
.ref_sandwich_loading_se <- function(L, Gamma, N, method, gauge, R = NULL) {
  p <- nrow(L); k <- ncol(L); pk <- p * k; G <- N * Gamma
  pr <- utils::combn(p, 2L); pii <- pr[1, ]; pjj <- pr[2, ]; n <- ncol(pr)
  Delta <- matrix(0, n, pk)
  for (f in seq_len(k)) {
    Delta[cbind(seq_len(n), (f - 1L) * p + pii)] <- L[pjj, f]
    Delta[cbind(seq_len(n), (f - 1L) * p + pjj)] <- L[pii, f]
  }
  if (method %in% c("ULS", "DWLS")) {
    vw <- if (method == "ULS") rep(1, n) else 1 / diag(G)
    VD <- vw * Delta
  } else {
    VD <- .dense_ml_weight(L) %*% Delta
  }
  A <- crossprod(Delta, VD)
  par0 <- as.vector(L)
  if (!is.null(R)) {
    # Gradient of F/2 in vec(Lambda): E Lambda with E = P - P R P (ML) or -W * (R - Sigma) (least
    # squares, W the pair weights), both with a zero diagonal.
    W <- matrix(0, p, p)
    if (method != "ML") { W[t(pr)] <- vw; W <- W + t(W) }
    grad <- function(par) {
      Lm <- matrix(par, p, k); S <- tcrossprod(Lm); diag(S) <- 1
      E <- if (method == "ML") { Pm <- solve(S); Pm - Pm %*% R %*% Pm } else -W * (R - S)
      diag(E) <- 0
      as.vector(E %*% Lm)
    }
    h <- 1e-5
    for (j in seq_len(pk)) {
      pp <- par0; pp[j] <- pp[j] + h; pm <- par0; pm[j] <- pm[j] - h
      A[, j] <- (grad(pp) - grad(pm)) / (2 * h)
    }
    A <- (A + t(A)) / 2
  }
  gfun <- function(par) {
    Lm <- matrix(par, p, k)
    M <- if (gauge == "LtL") crossprod(Lm) else {
      ps <- 1 - rowSums(Lm^2); crossprod(Lm, Lm / ps)
    }
    M[upper.tri(M)]
  }
  nc <- k * (k - 1L) / 2L; Cmat <- matrix(0, nc, pk); h <- 1e-6
  for (j in seq_len(pk)) {
    pp <- par0; pp[j] <- pp[j] + h; pm <- par0; pm[j] <- pm[j] - h
    Cmat[, j] <- (gfun(pp) - gfun(pm)) / (2 * h)
  }
  Aug <- rbind(cbind(A, t(Cmat)), cbind(Cmat, matrix(0, nc, nc)))
  Ab <- solve(Aug)[seq_len(pk), seq_len(pk)]
  V_AA <- (Ab %*% crossprod(VD, G %*% VD) %*% Ab) / (N - 1)
  matrix(sqrt(diag(V_AA)), p, k)
}


test_that("the unrotated sandwich loading SEs match the estimator's reporting gauge", {
  # The reference SEs need the covariance of the correlations, which efa_fit() keeps only
  # on request.
  .efa_state$keep_gamma <- TRUE
  withr::defer(.efa_state$keep_gamma <- FALSE)
  # A two-factor structure with cross-loadings, so the Lambda'Lambda and Lambda'Psi^-1 Lambda
  # orientations differ noticeably (and a wrong gauge would be caught).
  set.seed(2024)
  Lp <- matrix(c(.75, .70, .65, .20, .10, .15,
                 .15, .10, .20, .75, .70, .65), 6, 2)
  Sig <- Lp %*% t(Lp); diag(Sig) <- 1
  X <- matrix(stats::rnorm(800 * 6), 800) %*% chol(Sig)
  colnames(X) <- paste0("v", seq_len(6))
  N <- nrow(X)

  # ML reports loadings in the Lambda'Psi^-1 Lambda orientation, so its robust unrotated loading
  # SEs must be scaled in that gauge -- and are materially different from the Lambda'Lambda gauge.
  fit_ml <- EFA(X, n_factors = 2, cor_method = "pearson", method = "ML",
                rotation = "none", se = "sandwich")
  L_ml <- unclass(fit_ml$unrot_loadings)
  R_ml <- unclass(fit_ml$orig_R)
  ref_ml_correct <- .ref_sandwich_loading_se(L_ml, fit_ml$Gamma, N, "ML", "LtPiL", R = R_ml)
  ref_ml_wrong   <- .ref_sandwich_loading_se(L_ml, fit_ml$Gamma, N, "ML", "LtL", R = R_ml)
  expect_equal(unclass(fit_ml$SE$unrot_loadings), ref_ml_correct,
               tolerance = 1e-5, ignore_attr = TRUE)
  expect_gt(max(abs(ref_ml_correct - ref_ml_wrong)) / mean(ref_ml_correct), 0.05)

  # ULS reports loadings in the (eigen-based) Lambda'Lambda orientation, so its robust unrotated
  # loading SEs stay in that gauge.
  fit_uls <- EFA(X, n_factors = 2, cor_method = "pearson", method = "ULS",
                 rotation = "none", se = "sandwich")
  L_uls <- unclass(fit_uls$unrot_loadings)
  ref_uls_correct <- .ref_sandwich_loading_se(L_uls, fit_uls$Gamma, N, "ULS", "LtL",
                                              R = unclass(fit_uls$orig_R))
  expect_equal(unclass(fit_uls$SE$unrot_loadings), ref_uls_correct,
               tolerance = 1e-5, ignore_attr = TRUE)
})


test_that("both sandwich breads match a finite-difference reference (DWLS, ULS, ML)", {
  skip_on_cran()
  .efa_state$keep_gamma <- TRUE
  withr::defer(.efa_state$keep_gamma <- FALSE)

  # Two factors on polychoric correlations: the model does not fit these data exactly, so the
  # observed and the expected bread give different standard errors.
  dat <- DOSPERT_raw[, 1:8]
  rel_off <- function(M) max(abs(M[upper.tri(M)])) / max(abs(diag(M)))
  for (m in c("DWLS", "ULS", "ML")) {
    fits <- lapply(c(observed = "observed", expected = "expected"), function(b) {
      efa_fit(dat, n_factors = 2, cor_method = "poly", estimator = m, rotation = "none",
              se = "sandwich", estimate_control = estimate_control(sandwich_bread = b))
    })
    L <- unclass(fits$observed$unrot_loadings)
    psi <- 1 - rowSums(L^2)
    gauge <- if (rel_off(crossprod(L, L / psi)) < rel_off(crossprod(L))) "LtPiL" else "LtL"
    N <- fits$observed$settings$N
    G <- fits$observed$Gamma

    ref_obs <- .ref_sandwich_loading_se(L, G, N, m, gauge, R = unclass(fits$observed$orig_R))
    ref_exp <- .ref_sandwich_loading_se(L, G, N, m, gauge)
    expect_equal(unclass(fits$observed$SE$unrot_loadings), ref_obs, tolerance = 1e-5,
                 ignore_attr = TRUE, info = m)
    expect_equal(unclass(fits$expected$SE$unrot_loadings), ref_exp, tolerance = 1e-5,
                 ignore_attr = TRUE, info = m)
    expect_gt(max(abs(ref_obs / ref_exp - 1)), 1e-3)
  }
})


test_that("the observed-bread sandwich is the delta method of the estimator itself (ML, ULS)", {
  skip_on_cran()

  # The sandwich linearises the map from the correlations to the loadings. Take that map's
  # Jacobian J by refitting at perturbed correlations: J Gamma J' / (N - 1) must equal the
  # observed-bread covariance for any Gamma. This also checks that the loadings-only
  # parameterisation (psi = 1 - rowSums(Lambda^2)) describes the ML and ULS estimators. One
  # factor fitted to a two-factor population, so the residuals are large (about 0.18).
  p <- 6
  L2 <- matrix(0, p, 2)
  L2[1:3, 1] <- c(.8, .7, .6)
  L2[4:6, 2] <- c(.8, .7, .6)
  R0 <- L2 %*% matrix(c(1, .5, .5, 1), 2) %*% t(L2)
  diag(R0) <- 1
  dimnames(R0) <- list(paste0("V", 1:p), paste0("V", 1:p))
  pr <- utils::combn(p, 2)
  N <- 500
  Gamma <- EFAtools:::.normal_theory_gamma(R0, pr) / N
  fit_l <- function(R, m) {
    as.numeric(efa_fit(R, N = N, n_factors = 1, estimator = m, rotation = "none")$unrot_loadings)
  }

  h <- 1e-3
  for (m in c("ML", "ULS")) {
    L0 <- fit_l(R0, m)
    J <- matrix(0, p, ncol(pr))
    for (s in seq_len(ncol(pr))) {
      E <- matrix(0, p, p)
      E[pr[1, s], pr[2, s]] <- E[pr[2, s], pr[1, s]] <- h
      Lp <- fit_l(R0 + E, m)
      Lm <- fit_l(R0 - E, m)
      J[, s] <- (Lp * sign(sum(Lp * L0)) - Lm * sign(sum(Lm * L0))) / (2 * h)
    }
    se_j <- sqrt(diag(J %*% (N * Gamma) %*% t(J) / (N - 1)))
    fo <- list(unrot_loadings = matrix(L0, p, 1), orig_R = R0, fit_indices = list(df = 9))
    se_obs <- EFAtools:::.se_sandwich_core(fo, N, Gamma, m)$loadings_se
    se_exp <- EFAtools:::.se_sandwich_core(fo, N, Gamma, m, bread = "expected")$loadings_se
    # The finite-difference error (optimiser tolerance over h) is below 0.5 %; the expected
    # bread is off by about 13 % (ULS) and more (ML) at this misfit.
    expect_equal(as.numeric(se_obs), se_j, tolerance = 2e-2, info = m)
    expect_gt(max(abs(as.numeric(se_exp) / se_j - 1)), 0.1)
  }
})


test_that("the observed bread equals the expected bread when the residuals are zero", {
  L <- cbind(c(.7, .65, .6, .2, .1, .15), c(.15, .1, .2, .75, .7, .65))
  Sigma <- tcrossprod(L)
  diag(Sigma) <- 1
  G <- EFAtools:::.normal_theory_gamma(Sigma, utils::combn(6L, 2L))
  for (m in c("DWLS", "ULS", "ML")) {
    pieces <- EFAtools:::.offdiag_sandwich_pieces(L, m, Gamma = G)
    expect_equal(EFAtools:::.observed_bread(L, Sigma, pieces, m), pieces$Abread,
                 tolerance = 1e-10, info = m)
  }
})


test_that("the sandwich withholds standard errors when the observed bread is not positive definite", {
  # Small loadings against large correlations: these loadings are far from a minimum, so the
  # Hessian is indefinite and no Wald standard error is valid. The expected bread ignores the
  # residuals and stays positive definite.
  L <- matrix(rep(.1, 6), ncol = 1L)
  R <- matrix(.6, 6, 6)
  diag(R) <- 1
  Gamma <- EFAtools:::.normal_theory_gamma(R, utils::combn(6L, 2L)) / 300
  fit_out <- list(unrot_loadings = L, orig_R = R, fit_indices = list(df = 9))

  for (m in c("ULS", "ML")) {
    expect_warning(
      out <- EFAtools:::.se_sandwich_dispatch(fit_out, rot_info = NULL, N = 300, ci = 0.95,
                                              Gamma = Gamma, method = m),
      class = "efa_se_unreliable"
    )
    expect_true(all(is.na(out$SE$unrot_loadings)), info = m)
    core <- EFAtools:::.se_sandwich_core(fit_out, N = 300, Gamma = Gamma, method = m,
                                         bread = "expected")
    expect_true(core$reliable, info = m)

    # The two-stage FIML sandwich uses the same bread and withholds in the same way.
    fiml <- list(acov_cor = Gamma)
    core_fiml <- EFAtools:::.se_fiml_core(fit_out, fiml, N = 300, method = m)
    expect_false(core_fiml$bread_pd, info = m)
    expect_true(all(is.na(core_fiml$loadings_se)), info = m)
    expect_true(EFAtools:::.se_fiml_core(fit_out, fiml, N = 300, method = m,
                                         bread = "expected")$reliable, info = m)
  }

  # The rotated path reports the withheld bread with the same warning class and NA rotated SEs.
  L2 <- cbind(rep(.1, 6), rep(.05, 6))
  rot_info <- list(rotation = "oblimin", rotmat = diag(2), rot_loadings = L2, Phi = diag(2),
                   normalize = FALSE, crit_args = list())
  se0 <- list(vcov = matrix(NA_real_, 12, 12), loadings_se = matrix(NA_real_, 6, 2),
              uniquenesses_se = rep(NA_real_, 6), gauge_weak = c(FALSE, FALSE), bread_pd = FALSE)
  expect_warning(
    out <- EFAtools:::.se_information_rotated(list(unrot_loadings = L2), rot_info, N = 300,
                                              ci = 0.95, se0 = se0),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(out$SE$rot_loadings)))
})


test_that(".is_psd accepts PSD covariances and rejects non-PSD ones with a non-negative diagonal", {
  expect_true(EFAtools:::.is_psd(diag(3)))
  expect_true(EFAtools:::.is_psd(matrix(c(2, 1, 1, 2), 2)))
  # Positive diagonal with a round-off-level negative eigenvalue (eigenvalues ~ 2 and -1e-9): inside
  # the -1e-8 tolerance, so accepted. Exercises the eigenvalue gate, not just the diagonal.
  expect_true(EFAtools:::.is_psd(matrix(c(1, 1 + 1e-9, 1 + 1e-9, 1), 2)))
  # All diagonal entries are positive, but the matrix is indefinite (eigenvalues -1 and 3): the
  # diagonal-only gate would wrongly accept it.
  expect_false(EFAtools:::.is_psd(matrix(c(1, 2, 2, 1), 2)))
  expect_false(EFAtools:::.is_psd(matrix(c(1, NA, NA, 1), 2)))
  expect_false(EFAtools:::.is_psd(matrix(c(-1, 0, 0, 1), 2)))
})


test_that("the sandwich core degrades gracefully when the gauge is undefined or undetermined", {
  # Regression: an NA loading or a Heywood uniqueness (psi <= 0) makes the Lambda'Psi^-1 Lambda
  # orientation undefined. Gauge detection must rule it out and fall back to the Lambda'Lambda gauge
  # without erroring on the comparison, and must not abort the (gauge-invariant) rest of the
  # computation.
  G <- diag(3L)   # p = 3 -> p (p - 1) / 2 = 3 off-diagonal pairs

  # An NA loading propagates to psi and to the off-diagonal comparison; detection must coerce the
  # undefined gauge to the Lambda'Lambda fallback rather than raise "missing value where TRUE/FALSE
  # needed".
  fo_na <- list(unrot_loadings = matrix(c(0.7, NA, 0.6, 0.5, 0.4, 0.3), 3, 2),
                orig_R = diag(3), fit_indices = list(df = 1))
  expect_no_error(out_na <- EFAtools:::.se_sandwich_core(fo_na, N = 200, Gamma = G, method = "ML"))
  expect_false(out_na$reliable)
  expect_true(all(is.na(out_na$loadings_se)))

  # A communality above one drives psi[1] < 0; the core must not error.
  fo_hey <- list(unrot_loadings = matrix(c(0.95, 0.6, 0.5, 0.4, 0.3, 0.2), 3, 2),
                 orig_R = diag(3), fit_indices = list(df = 1))
  expect_no_error(EFAtools:::.se_sandwich_core(fo_hey, N = 200, Gamma = G, method = "ML"))

  # Homogeneous uniquenesses (Psi proportional to I) make BOTH orientations diagonal, so the gauge is
  # undetermined by the loadings and the detection takes the method tie-break branch. Build such a
  # solution -- an equal-norm simple structure rotated to introduce cross-loadings -- and confirm the
  # tie-break runs for either estimator without error (this construction is numerically degenerate at
  # the bordering step, so both return reliable = FALSE rather than a value).
  L0 <- matrix(0, 6L, 2L); L0[1:3, 1] <- 0.6; L0[4:6, 2] <- 0.6
  Q <- matrix(c(cos(pi / 6), -sin(pi / 6), sin(pi / 6), cos(pi / 6)), 2L)
  Sig_tie <- tcrossprod(L0 %*% Q); diag(Sig_tie) <- 1
  fo_tie <- list(unrot_loadings = L0 %*% Q, orig_R = Sig_tie, fit_indices = list(df = 4))
  G_tie <- diag(15L)   # p = 6 -> 15 off-diagonal pairs
  expect_no_error(EFAtools:::.se_sandwich_core(fo_tie, N = 300, Gamma = G_tie, method = "ML"))
  expect_no_error(EFAtools:::.se_sandwich_core(fo_tie, N = 300, Gamma = G_tie, method = "ULS"))
})


# A two-factor solution with variable 1's uniqueness pinned at the fitter's floor: the boundary an
# ML/ULS optimiser can actually reach, and strictly interior to the sandwich core's own `psi <= 0`
# gauge test. Shared by the two tests below so both exercise the same solution.
.boundary_loadings <- function() {
  L <- matrix(0, 6, 2)
  L[, 1] <- c(sqrt(1 - EFAtools:::.uniqueness_floor), 0.6, 0.5, 0.1, 0.15, 0.2)
  L[, 2] <- c(0.00, 0.05, 0.20, 0.70, 0.60, 0.55)
  L
}

test_that("a non-finite solution is withheld but is not described as a Heywood case", {
  # The gate the analytic paths withhold on fires on two quite different situations: a uniqueness
  # pinned at the fitter's floor, and a solution that is not finite at all. Both must withhold --
  # a Wald interval is invalid either way -- but only the first is a Heywood case, so only the
  # first may be described by the boundary hint. Asserting the two predicates directly pins that
  # split without pinning any wording.
  L_boundary <- .boundary_loadings()
  L_na <- L_boundary
  L_na[1, ] <- c(0.7, NA)
  L_interior <- L_boundary
  L_interior[1, 1] <- 0.7

  # withholding: the boundary and the non-finite solution alike
  expect_true(EFAtools:::.at_uniqueness_boundary(L_boundary))
  expect_true(EFAtools:::.at_uniqueness_boundary(L_na))
  expect_false(EFAtools:::.at_uniqueness_boundary(L_interior))

  # describing it as a Heywood case: the boundary only
  expect_true(EFAtools:::.se_boundary_hint_applies(L_boundary))
  expect_false(EFAtools:::.se_boundary_hint_applies(L_na))
  expect_false(EFAtools:::.se_boundary_hint_applies(L_interior))
})

test_that("the sandwich withholds standard errors at a uniqueness pinned at the fitter's floor", {
  # The robust path reports the same Wald quantities as the expected-information path, from a
  # different covariance, so it must withhold on the same boundary test: on the parameter-space
  # boundary the Wald approximation fails for every parameter regardless of how the covariance was
  # estimated.
  L <- .boundary_loadings()
  psi <- 1 - rowSums(L^2)
  expect_lte(min(psi), EFAtools:::.uniqueness_floor + sqrt(.Machine$double.eps))
  expect_gt(min(psi), 0)

  Sigma <- tcrossprod(L)
  diag(Sigma) <- 1
  Gamma <- EFAtools:::.normal_theory_gamma(Sigma, utils::combn(6L, 2L)) / 300
  fit_out <- list(unrot_loadings = L, orig_R = Sigma, fit_indices = list(df = 4))

  # Without the gate this covariance is perfectly usable, so what withholds the SEs below is the
  # boundary test and not a degenerate covariance.
  core <- EFAtools:::.se_sandwich_core(fit_out, N = 300, Gamma = Gamma, method = "ULS")
  expect_true(core$reliable)
  expect_true(all(is.finite(core$loadings_se)))

  expect_warning(
    out <- EFAtools:::.se_sandwich_dispatch(fit_out, rot_info = NULL, N = 300, ci = 0.95,
                                            Gamma = Gamma, method = "ULS"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(out$SE$unrot_loadings)))
  expect_true(all(is.na(out$SE$uniquenesses)))
  expect_true(all(is.na(out$SE$communalities)))
  expect_true(all(is.na(out$vcov_unrot_loadings)))
  expect_true(all(is.na(unlist(out$CI))))

  # The scaled chi-square is a discrepancy-function quantity, not a Wald one, so the boundary does
  # not invalidate it and it is deliberately kept when the standard errors are withheld.
  expect_false(is.null(out$scaled_test))
  expect_true(is.finite(out$scaled_test$chi))

  # Under a rotation the withholding has to reach the rotated quantities as well: they are
  # propagated from the same loading covariance, which the gate leaves unusable.
  rot_info <- list(rotation = "oblimin", rotmat = diag(2), rot_loadings = L,
                   Phi = diag(2), normalize = FALSE, crit_args = list(gam = 0, delta = 0.01))
  expect_warning(
    rot <- EFAtools:::.se_sandwich_dispatch(fit_out, rot_info, N = 300, ci = 0.95,
                                            Gamma = Gamma, method = "ULS"),
    class = "efa_se_unreliable"
  )
  expect_true(all(is.na(rot$SE$rot_loadings)))
  expect_true(all(is.na(rot$SE$Phi)))
  expect_true(all(is.na(rot$SE$Structure)))
  expect_true(all(is.na(rot$SE$communalities)))
  expect_true(all(is.na(rot$vcov_unrot_loadings)))
  expect_false(is.null(rot$scaled_test))
})


test_that("a Heywood case from an actual fit withholds the sandwich SEs but keeps the fit indices", {
  # The companion test above drives the dispatcher with a hand-built psi. Drive the public path on
  # data that fits an improper solution, so the gate is exercised against a uniqueness the fitter
  # actually produced -- the case a user meets, where the sandwich previously reported a standard
  # error of 0.42 for a uniqueness of 0.005.
  set.seed(2)
  Lh <- matrix(0, 6, 2)
  Lh[1:3, 1] <- c(.95, .55, .50)
  Lh[4:6, 2] <- c(.90, .50, .45)
  Rh <- tcrossprod(Lh)
  diag(Rh) <- 1
  x <- matrix(stats::rnorm(150 * 6), 150, 6) %*% chol(Rh)
  colnames(x) <- paste0("V", seq_len(6))

  fit <- suppressMessages(suppressWarnings(
    efa_fit(x, n_factors = 2, estimator = "ML", rotation = "none", se = "sandwich",
            cor_method = "pearson")
  ))
  skip_if(length(fit$heywood) == 0L, "this platform's optimiser did not land on the boundary")

  psi <- 1 - rowSums(unclass(fit$unrot_loadings)^2)
  expect_lte(min(psi), EFAtools:::.uniqueness_floor + sqrt(.Machine$double.eps))

  expect_true(all(is.na(fit$SE$unrot_loadings)))
  expect_true(all(is.na(fit$SE$uniquenesses)))
  expect_true(all(is.na(fit$SE$communalities)))
  expect_true(anyNA(fit$vcov_unrot_loadings))

  # The scaled statistic and everything derived from it survive the boundary: for a DWLS fit it is
  # the only chi-square block there is, so withholding it would take the fit indices down with the
  # standard errors.
  expect_identical(fit$fit_indices$chi_scaled_type, "scaled.shifted")
  expect_true(all(is.finite(c(fit$fit_indices$chi, fit$fit_indices$CFI,
                              fit$fit_indices$TLI, fit$fit_indices$RMSEA))))
})



test_that("the scaled chi-square does not need a positive semidefinite loading covariance", {
  # The test reads only the residual projector and Gamma, so a loading covariance that fails the
  # PSD check withholds the standard errors but keeps the test.
  L <- matrix(c(.7, .65, .6, .75, .55, .5), ncol = 1L)
  Sigma <- tcrossprod(L)
  diag(Sigma) <- 1
  Gamma <- EFAtools:::.normal_theory_gamma(Sigma, utils::combn(6L, 2L)) / 300
  fit_out <- list(unrot_loadings = L, orig_R = Sigma, fit_indices = list(df = 9))
  ref <- lapply(c(ML = "ML", ULS = "ULS"), function(m) {
    EFAtools:::.se_sandwich_core(fit_out, N = 300, Gamma = Gamma, method = m)$scaled_test
  })
  local_mocked_bindings(.is_psd = function(...) FALSE)

  for (m in c("ML", "ULS")) {
    core <- EFAtools:::.se_sandwich_core(fit_out, N = 300, Gamma = Gamma, method = m)
    expect_false(core$reliable, info = m)
    expect_true(all(is.na(core$loadings_se)), info = m)
    expect_equal(core$scaled_test, ref[[m]], info = m)
  }
})


test_that("a sandwich fit without a scaled chi-square reports the chi-square block as NA", {
  # The normal-theory statistic assumes the Wishart covariance of the correlations, which the
  # sandwich does not, so it must not stand in for the scaled test.
  dat <- .adf_fixture(N = 600, loadings = matrix(c(.7, .65, .6, .75, .55, .5, .45, .6), ncol = 1L),
                      seed = 1)
  local_mocked_bindings(.scaled_chisq = function(...) NULL)

  chi_block <- c("chi", "p_chi", "CFI", "TLI", "RMSEA", "RMSEA_LB", "RMSEA_UB", "AIC", "BIC",
                 "ECVI", "chi_null", "p_null")
  for (m in c("ML", "ULS")) {
    expect_warning(
      fit <- efa_fit(dat, n_factors = 1, estimator = m, rotation = "none", se = "sandwich"),
      class = "efa_scaled_chisq_unavailable"
    )
    fi <- fit$fit_indices
    expect_true(all(is.na(unlist(fi[chi_block]))), info = m)
    expect_null(fi$chi_scaled_type, info = m)
    expect_true(all(is.finite(c(fi$RMSR, fi$SRMR, fi$CAF, fi$df))), info = m)
    # The standard errors do not depend on the test.
    expect_true(all(is.finite(fit$SE$unrot_loadings)), info = m)
  }

  # DWLS has no normal-theory statistic, but it loses its only chi-square, so it warns too.
  expect_warning(
    fit_dwls <- efa_fit(DOSPERT_raw[1:400, 1:6], n_factors = 1, estimator = "DWLS",
                        cor_method = "poly", rotation = "none", se = "sandwich"),
    class = "efa_scaled_chisq_unavailable"
  )
  expect_true(all(is.na(unlist(fit_dwls$fit_indices[chi_block]))))

  # A just-identified model has no scaled test and no test to lose: the normal-theory model and
  # baseline statistics are withheld without the warning.
  dat3 <- .adf_fixture(N = 600, loadings = matrix(c(.7, .65, .6), ncol = 1L), seed = 1)
  expect_no_warning(fit0 <- withCallingHandlers(
    efa_fit(dat3, n_factors = 1, estimator = "ML", rotation = "none", se = "sandwich"),
    efa_just_identified = function(w) invokeRestart("muffleWarning")
  ))
  expect_equal(fit0$fit_indices$df, 0)
  expect_true(all(is.na(unlist(fit0$fit_indices[chi_block]))))
  expect_true(is.finite(fit0$fit_indices$SRMR))

  # The other SE methods keep the normal-theory statistic and give no warning.
  expect_no_warning(fit_inf <- efa_fit(dat, n_factors = 1, estimator = "ML", rotation = "none",
                                       se = "information"))
  expect_true(is.finite(fit_inf$fit_indices$chi))
})
