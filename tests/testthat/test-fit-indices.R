# Unit tests for the fit-index helpers in R/fit-indices.R: the variance-accounted
# table (.compute_vars), the goodness-of-fit block (.gof, including the CFI
# noncentrality truncation, the small-N Bartlett guard, and an unlocatable RMSEA
# bound), and the common-part accounted-for index (.compute_caf). The ML/ULS/PAF
# fixtures are fitted once at the top from a seeded random matrix so every .gof
# branch is exercised on the same solutions.

efa_temp <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "none")
efa_pro <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                   rotation = "promax")
test_that(".compute_vars works", {
  checkmate::expect_matrix(
    .compute_vars(efa_temp$unrot_loadings, efa_temp$unrot_loadings)
  )
  checkmate::expect_matrix(
    .compute_vars(L_unrot = efa_pro$unrot_loadings, L_rot = efa_pro$rot_loadings,
                  Phi = efa_pro$Phi)
  )
})

test_that(".compute_vars drops the cumulative rows for a single factor", {
  # The documented row set: the three cumulative/common-variance rows are defined only for
  # more than one factor, so the table has two rows at k = 1 and five otherwise. User code
  # that indexes a row by name depends on this, so it is part of the contract.
  five <- .compute_vars(efa_temp$unrot_loadings, efa_temp$unrot_loadings)
  expect_identical(rownames(five),
                   c("SS loadings", "Prop Tot Var", "Cum Prop Tot Var", "Prop Comm Var",
                     "Cum Prop Comm Var"))

  one <- .compute_vars(efa_temp$unrot_loadings[, 1, drop = FALSE],
                       efa_temp$unrot_loadings[, 1, drop = FALSE])
  expect_identical(rownames(one), c("SS loadings", "Prop Tot Var"))
})

withr::local_seed(42)
efa_ml <- suppressWarnings(efa_fit(cbind(rnorm(100), rnorm(100), rnorm(100), rnorm(100),
                                     rnorm(100), rnorm(100)), 3, n_obs = 500, estimator = "ML",
                                   rotation = "none"))
efa_uls <- suppressWarnings(efa_fit(cbind(rnorm(100), rnorm(100), rnorm(100), rnorm(100),
                                      rnorm(100), rnorm(100)), 3, estimator = "ULS",
                                    rotation = "none"))
efa_paf <- suppressWarnings(efa_fit(cbind(rnorm(100), rnorm(100), rnorm(100), rnorm(100),
                                      rnorm(100), rnorm(100)), 3, estimator = "PAF",
                                    rotation = "none"))

gof_ml <- .gof(efa_ml$unrot_loadings, efa_ml$orig_R, efa_ml$settings$N,
               "ML", efa_ml$fit_indices$Fm)
gof_uls <- .gof(efa_uls$unrot_loadings, efa_uls$orig_R, efa_uls$settings$N,
                "ULS", efa_uls$fit_indices$Fm)
gof_paf <- .gof(efa_paf$unrot_loadings, efa_paf$orig_R, efa_paf$settings$N,
                "PAF", NA)
m <- 6 # n variables
q <- 3 # n factors
test_that(".gof works", {
  # These near-null fixtures give a CAF near .5, or NA where the KMO of the residuals is
  # undefined.
  for (gof in list(gof_ml, gof_uls, gof_paf)) {
    expect_type(gof, "list")
    expect_named(gof,
                 c("chi", "df", "p_chi", "CAF", "RMSR", "SRMR", "CFI", "TLI",
                   "RMSEA", "RMSEA_LB", "RMSEA_UB", "AIC", "BIC", "ECVI", "Fm",
                   "chi_null", "df_null", "p_null"))
    expect_true(is.na(gof$p_chi))    # df == 0: the chi-square test is undefined
    expect_equal(gof$CFI, 1)
    expect_equal(gof$RMSEA, 0)
    expect_true(is.na(gof$CAF) || abs(gof$CAF - .5) < .1)
    expect_equal(gof$df, ((m - q)**2 - (m + q)) / 2)
    expect_false(is.na(gof$chi_null))
  }
})


test_that("the documented fit-index definitions are the ones computed", {
  # The help page states df, df_null, the ECVI formula, and the RMSR/SRMR scaling relation
  # explicitly; pin each so the documentation and the code cannot drift apart.
  R <- test_models$baseline$cormat
  p <- ncol(R)
  N <- 500
  fit <- suppressWarnings(suppressMessages(
    efa_fit(R, n_factors = 3, n_obs = N, estimator = "ML", rotation = "none")))
  fi <- fit$fit_indices

  # df = ((p - k)^2 - (p + k))/2, and the independence baseline df_null = p(p - 1)/2
  expect_equal(fi$df, ((p - 3)^2 - (p + 3)) / 2)
  expect_equal(fi$df_null, p * (p - 1) / 2)
  # chi_null is documented as Bartlett's test of sphericity, so it must be that statistic and
  # not merely some baseline that p_null happens to be a chi-square tail of.
  expect_equal(fi$chi_null, efa_bartlett(R, n_obs = N)$chisq)

  # ECVI = (chi^2 + 2q)/(N - 1) with q = p(p + 1)/2 - df free parameters, built on the
  # reported (Bartlett-corrected) chi-square rather than the uncorrected Browne-Cudeck one.
  n_params <- p * (p + 1) / 2 - fi$df
  expect_equal(fi$ECVI, (fi$chi + 2 * n_params) / (N - 1))

  # AIC and BIC are the chi-square-based forms, on the same corrected statistic
  expect_equal(fi$AIC, fi$chi - 2 * fi$df)
  expect_equal(fi$BIC, fi$chi - log(N) * fi$df)

  # SRMR = RMSR * sqrt((p - 1)/(p + 1)); psych's rms is RMSR/sqrt(2)
  expect_equal(fi$SRMR, fi$RMSR * sqrt((p - 1) / (p + 1)))
})


test_that(".gof CFI uses the Bentler noncentrality truncation (matches lavaan)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # Random near-uncorrelated data: a one-factor model barely improves on the
  # baseline, so the model noncentrality (chi - df) is negative. The Bentler
  # convention floors it at 0 (CFI = 1); the previous unfloored ratio deflated
  # CFI toward 0 (here it returned about 0.21).
  set.seed(1)
  X <- matrix(stats::rnorm(100 * 7), 100, 7)
  R <- stats::cor(X)
  colnames(R) <- rownames(R) <- paste0("V", seq_len(7))

  cfi_efa <- suppressWarnings(
    efa_fit(R, n_factors = 1, n_obs = 100, estimator = "ML", rotation = "none")
  )$fit_indices$CFI

  mod <- paste0("f =~ ", paste(colnames(R), collapse = " + "))
  fit_l <- lavaan::cfa(mod, sample.cov = R, sample.nobs = 100, std.lv = TRUE)
  cfi_lav <- unname(lavaan::fitMeasures(fit_l, "cfi"))

  expect_equal(cfi_efa, cfi_lav, tolerance = 1e-3)
  expect_equal(cfi_efa, 1)
})


test_that(".gof guards the Bartlett multiplier against tiny N (no negative chi)", {
  # For small N relative to the number of variables the model multiplier
  # N - 1 - (2m + 5)/6 - (2q)/3 turns non-positive (here N = 5, m = 6, q = 3).
  # The chi-square must then be NA, not a negative statistic masquerading as
  # perfect fit (p_chi -> 1, RMSEA floored to 0, CFI from a meaningless number).
  gof_tiny <- .gof(efa_ml$unrot_loadings, efa_ml$orig_R, N = 5, "ML",
                   efa_ml$fit_indices$Fm)
  expect_true(is.na(gof_tiny$chi))
  expect_true(is.na(gof_tiny$p_chi))
  expect_true(is.na(gof_tiny$CFI))
  expect_true(is.na(gof_tiny$RMSEA))

  # The null (baseline) multiplier N - 1 - (2p + 5)/6 is guarded the same way.
  expect_true(is.na(.null_chisq(efa_ml$orig_R, N = 3)))

  # A missing N must propagate NA, not crash the `if (mult <= 0)` guard with
  # if(NA), and an undefined chi-square has no RMSEA noncentrality bound.
  expect_true(is.na(.null_chisq(efa_ml$orig_R, N = NA_real_)))
  expect_true(is.na(.rmsea_lambda(NA_real_, df = 10, goal = .95)))
  # An undefined df has no bound either, and must not reach the `if (pchisq(NA) >= goal)`
  # comparison.
  expect_true(is.na(.rmsea_lambda(20, df = NA_real_, goal = .95)))
})


test_that("an unlocatable RMSEA noncentrality bound is NA, not an error", {
  # A statistic whose tail probability never crosses the target quantile leaves the
  # noncentrality root unbracketed even after extendInt: the bound is undefined, so it is
  # reported as NA rather than aborting the fit. chi = Inf makes goal - pchisq(Inf, df, ncp)
  # negative for every ncp, which is exactly that case.
  expect_true(is.na(.rmsea_lambda(Inf, df = 10, goal = .95)))

  # An undefined common-scale statistic must survive the caps in .chi_fit_indices() as NA
  # rather than failing an `if (NA > 1)` comparison, for the point estimate and both
  # bounds. The reported chi-square stays finite here, so only the RMSEA block is undefined.
  idx <- .chi_fit_indices(chi = 30, df = 10, chi_null = 300, df_null = 45, N = 200,
                          m = 10, ci = TRUE, chi_cfi = NA_real_, chi_null_cfi = 300)
  expect_true(is.na(idx$RMSEA))
  expect_true(is.na(idx$RMSEA_LB))
  expect_true(is.na(idx$RMSEA_UB))
  expect_true(is.finite(idx$p_chi))
})


test_that("the RMSEA noncentrality solve does not leak pchisq() warnings", {
  # stats::pchisq() stops converging when chi and the noncentrality are in the millions,
  # and then warns once per evaluation. The solver muffles these warnings. The mock warns
  # on every noncentral call, so the test does not depend on where base R stops
  # converging; the bound must not change.
  ref <- .rmsea_lambda(200, df = 102, goal = .95)
  pchisq_real <- stats::pchisq
  local_mocked_bindings(
    pchisq = function(q, df, ncp = 0, ...) {
      if (any(ncp > 0)) warning("pnchisq() did not converge")
      pchisq_real(q, df, ncp = ncp, ...)
    },
    .package = "stats"
  )
  expect_no_warning(lambda <- .rmsea_lambda(200, df = 102, goal = .95))
  expect_equal(lambda, ref)

  # ... and no such warning leaves an efa_fit() call.
  expect_no_warning(suppressMessages(
    efa_fit(test_models$baseline$cormat, n_factors = 1, n_obs = 500, estimator = "ML")))
})


test_that("an RMSEA interval that excludes its point estimate is reported as undefined", {
  # A solve that does not converge can give two bounds that collapse below the point
  # estimate. An interval that does not contain its own point estimate is not an interval,
  # so both bounds are NA and the point estimate is kept. The mock gives that collapse
  # (both bounds 0) at an ordinary chi-square.
  local_mocked_bindings(.rmsea_lambda = function(chi, df, goal) 0)
  idx <- .chi_fit_indices(chi = 200, df = 102, chi_null = 2000, df_null = 153, N = 500,
                          m = 18, ci = TRUE, chi_cfi = 200, chi_null_cfi = 2000)
  expect_true(is.na(idx$RMSEA_LB))
  expect_true(is.na(idx$RMSEA_UB))
  expect_true(is.finite(idx$RMSEA))

  # ... and efa_fit() reports the same.
  fit <- suppressMessages(
    efa_fit(test_models$baseline$cormat, n_factors = 1, n_obs = 500, estimator = "ML"))
  expect_true(is.finite(fit$fit_indices$RMSEA))
  expect_true(is.na(fit$fit_indices$RMSEA_LB))
  expect_true(is.na(fit$fit_indices$RMSEA_UB))
})


test_that("an ordinary RMSEA interval is preserved and brackets its point estimate", {
  idx <- .chi_fit_indices(chi = 200, df = 102, chi_null = 2000, df_null = 153, N = 500,
                          m = 18, ci = TRUE, chi_cfi = 200, chi_null_cfi = 2000)
  expect_true(is.finite(idx$RMSEA_LB))
  expect_true(is.finite(idx$RMSEA_UB))
  expect_lte(idx$RMSEA_LB, idx$RMSEA)
  expect_lte(idx$RMSEA, idx$RMSEA_UB)
  expect_gt(idx$RMSEA_UB, idx$RMSEA_LB)

  # ci = FALSE still returns no bounds at all, and a just-identified model still reports the
  # degenerate zero interval rather than being caught by the bracketing check.
  no_ci <- .chi_fit_indices(chi = 200, df = 102, chi_null = 2000, df_null = 153, N = 500,
                            m = 18, ci = FALSE, chi_cfi = 200, chi_null_cfi = 2000)
  expect_true(is.na(no_ci$RMSEA_LB))
  expect_true(is.na(no_ci$RMSEA_UB))

  just_id <- .chi_fit_indices(chi = 5, df = 0, chi_null = 2000, df_null = 153, N = 500,
                              m = 18, ci = TRUE, chi_cfi = 5, chi_null_cfi = 2000)
  expect_equal(just_id$RMSEA_LB, 0)
  expect_equal(just_id$RMSEA_UB, 0)
})


test_that("the shared unavailability wording names the block, the residuals, and the multiplier", {
  # One source for the sentences efa_fit(), efa_bartlett(), efa_screen() and their print
  # methods use, so a reader is told the same thing wherever the chi-square block goes away.
  expect_match(.fit_unavailable_text("chisq_block"), "CFI, TLI, RMSEA, AIC, BIC, ECVI",
               fixed = TRUE)
  expect_match(.fit_unavailable_text("residuals_kept"), "CAF, RMSR, SRMR", fixed = TRUE)
  expect_match(.fit_unavailable_text("residuals_not_identification"), "identified",
               fixed = TRUE)

  # The multiplier is named with the factor-count term only where there are factors, and
  # with the caller's numbers only where the caller has them.
  expect_match(.fit_unavailable_text("bartlett_mult", N = 8, p = 18, q = 3),
               "N - 1 - (2p + 5)/6 - 2q/3 is not positive for N = 8, p = 18, and q = 3",
               fixed = TRUE)
  expect_match(.fit_unavailable_text("bartlett_mult", N = 5, p = 18),
               "N - 1 - (2p + 5)/6 is not positive for N = 5 and p = 18", fixed = TRUE)
  expect_match(.fit_unavailable_text("bartlett_mult"), "N - 1 - (2p + 5)/6", fixed = TRUE)

  # A mistyped key is a caller bug, not a silently empty message.
  expect_error(.fit_unavailable_text("not_a_key"), class = "simpleError")
})


test_that("RMSR and SRMR keep their fixed relation, and both drop out together on an NA", {
  # Both summarise the same p(p - 1)/2 off-diagonal residuals and differ only in their
  # denominator, so SRMR = RMSR * sqrt((p - 1)/(p + 1)) exactly. That is the relation the
  # print methods rely on when they show only one of the two.
  set.seed(11)
  p <- 7
  E <- matrix(0, p, p)
  E[upper.tri(E)] <- stats::rnorm(p * (p - 1) / 2, sd = .05)
  E <- E + t(E)

  expect_equal(.srmr(E), .rmsr(E) * sqrt((p - 1) / (p + 1)))
  expect_equal(.rmsr(E), sqrt(sum(E[upper.tri(E)]^2) / (p * (p - 1) / 2)))

  # A residual that is not available makes the sum, and therefore both summaries, undefined.
  # Averaging RMSR over the surviving pairs would report a number describing fewer variable
  # pairs than it appears to, and would break the relation above.
  E_na <- E
  E_na[1, 3] <- E_na[3, 1] <- NA_real_
  expect_true(is.na(.rmsr(E_na)))
  expect_true(is.na(.srmr(E_na)))

  # An NA on the diagonal is not a residual and must not reach either summary.
  E_diag <- E
  diag(E_diag) <- NA_real_
  expect_equal(.rmsr(E_diag), .rmsr(E))
  expect_equal(.srmr(E_diag), .srmr(E))
})


test_that(".compute_caf returns NA, silently, when KMO is not computable", {
  # Hollow residual matrix: solve() succeeds but the inverse has a negative diagonal, so
  # KMO is NaN.
  delta_hat <- matrix(c(0, .5, .5, .5, 0, .5, .5, .5, 0), 3)
  expect_no_warning(caf <- .compute_caf(delta_hat))
  expect_identical(caf, NA_real_)
})

test_that("CAF equals 1 minus the psych KMO of the residual matrix with a unit diagonal", {
  skip_on_cran()
  skip_if_not_installed("psych")
  # CAF = 1 - KMO of the residual matrix (Lorenzo-Seva, Timmerman, & Kiers, 2011, Eq. 3).
  # EFA.MRFA::hullEFA() (Navarro-Gonzalez & Lorenzo-Seva) sets the diagonal of R - LL' to 1
  # and uses psych::KMO().
  R <- test_models$baseline$cormat
  for (est in c("PAF", "ML", "ULS")) {
    fit <- efa_fit(R, n_factors = 2, n_obs = 500, estimator = est, rotation = "none")
    resid <- R - tcrossprod(fit$unrot_loadings)
    diag(resid) <- 1
    expect_equal(fit$fit_indices$CAF, 1 - psych::KMO(resid)$MSA, tolerance = 1e-10)
  }
})


rm(efa_pro, efa_temp, efa_ml, efa_uls, efa_paf, gof_ml, gof_uls, gof_paf, m, q)
