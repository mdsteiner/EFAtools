# Goodness-of-fit indices for a fitted factor solution: explained-variance accounting,
# RMSR, the KMO-based CAF, and the chi-square / CFI / RMSEA / AIC / BIC block from `.gof()`.

# Explained variances per factor from the rotated loadings `L_rot`, with `Phi` for an oblique
# rotation (NULL otherwise). The total variance is the sum of the communalities and
# uniquenesses of `L_unrot`, which is the number of variables. Rows: sum of squared loadings,
# proportion of the total variance,
# its cumulative sum, proportion of the common variance, its cumulative sum. A single factor
# gets only the first two rows: the third row would repeat the second, and the last two would
# be 1.
.compute_vars <- function(L_unrot, L_rot, Phi = NULL) {

  if (is.null(Phi)) {
    # sum of squared loadings per factor; colSums() already returns the scalar for
    # a single-factor solution, so no special case is needed.
    vars <- colSums(L_rot^2)
  } else {
    # compute variance proportions
    vars <- diag(Phi %*% t(L_rot) %*% L_rot)
  }

  # Compute the explained variances. The code is based on the psych::fac() function
  # total variance (sum of communalities and uniquenesses)
  h2 <- rowSums(L_unrot^2)            # diag(L L'), without forming the full p x p product
  var_total <- sum(h2 + (1 - h2))
  vars_explained <- rbind(`SS loadings` = vars)
  vars_explained <- rbind(vars_explained, `Prop Tot Var` = vars / var_total)

  if (ncol(L_rot) > 1) {
    vars_explained <- rbind(vars_explained,
                            `Cum Prop Tot Var` = cumsum(vars / var_total))
    vars_explained <- rbind(vars_explained,
                            `Prop Comm Var` = vars / sum(vars))
    vars_explained <- rbind(vars_explained,
                            `Cum Prop Comm Var` = cumsum(vars / sum(vars)))
  }

  vars_explained
}

# RMSR (root mean square residual; Harman, 1976) from a residual matrix: the root mean square
# of the p(p - 1)/2 unique off-diagonal residuals. The diagonal carries no residual information
# for a correlation-structure model and is excluded. Note that psych's `rms` (psych:::fa.stats)
# divides that same one-per-pair sum by p(p - 1), the count of *both* triangles, and so reports
# this value divided by sqrt(2); the two are not directly comparable. Shared by .gof() and the
# multiple-imputation pooler.
# An unavailable residual propagates rather than being dropped: RMSR and SRMR are the same sum
# of squares over the same pairs and differ only by the fixed factor sqrt((p - 1)/(p + 1)),
# which holds only while both are computed over the full set. Averaging RMSR over the surviving
# pairs while .srmr() returns NA would break that relation, and would report a residual summary
# describing fewer variable pairs than it appears to.
.rmsr <- function(residuals) {
  E <- as.matrix(residuals)
  sqrt(mean(E[upper.tri(E, diag = FALSE)]^2))
}

# SRMR (standardized root mean square residual; Bentler, 1995) from a residual matrix whose
# model-implied diagonal is 1, so only the off-diagonal residuals contribute; the denominator
# is the count of non-redundant elements p(p + 1)/2. Distinct from .rmsr() (off-diagonal mean,
# p(p - 1)/2 denominator). Shared by .gof() and the multiple-imputation pooler. An unavailable
# residual propagates, as it does in .rmsr(); see the note there.
.srmr <- function(residuals) {
  E <- as.matrix(residuals)
  # The denominator counts the non-redundant elements of a p x p matrix, so a non-square
  # block would not match the elements upper.tri() selects.
  if (nrow(E) != ncol(E)) {
    cli::cli_abort("{.arg residuals} must be a square matrix.",
                   class = "efa_srmr_not_square")
  }
  sqrt(sum(E[upper.tri(E)]^2) / (nrow(E) * (nrow(E) + 1) / 2))
}

# CAF (common part accounted for; Lorenzo-Seva, Timmerman, & Kiers, 2011): 1 minus the KMO of
# the residual matrix. NA where that KMO is undefined (e.g. an over-factored solution on
# near-null data); efa_hull() counts such a solution as the worst fit.
.compute_caf <- function(delta_hat) {
  kmo <- tryCatch(.compute_kmo(delta_hat)$KMO, error = function(e) NA_real_)
  if (is.na(kmo)) NA_real_ else 1 - kmo
}

# Bartlett's (1951) small-sample multiplier for the ML/ULS discrepancy chi-square,
# N - 1 - (2p + 5)/6 - (2q)/3 with p variables and q factors. q = 0 gives the
# independence-model (sphericity) multiplier. Shared by the model chi-square in
# .gof(), the baseline chi-square in .null_chisq(), and efa_mi()'s pooled
# (N - 1) rescaling so all three use one definition.
.bartlett_mult <- function(N, p, q = 0) N - 1 - (2 * p + 5) / 6 - (2 * q) / 3

# Set the chi-square, the baseline chi-square, and all indices built on them to NA. The
# residual-based indices and the degrees of freedom stay.
.drop_chisq_block <- function(fit_indices) {
  fit_indices[c("chi", "p_chi", "CFI", "TLI", "RMSEA", "RMSEA_LB", "RMSEA_UB", "AIC", "BIC",
                "ECVI", "chi_null", "p_null")] <- NA_real_
  fit_indices
}

# The warning for a correlation without a valid normal-theory chi-square (.has_nt_chisq()).
.warn_no_nt_chisq <- function(cor_method) {
  cli::cli_warn(
    c(.fit_unavailable_text("no_nt_chisq"),
      "i" = .fit_unavailable_text("residuals_kept"),
      "i" = if (.is_poly_cor(cor_method)) {
        "For a valid test, use {.code estimator = \"DWLS\"}, or {.code se = \"sandwich\"} with
         {.val ML} or {.val ULS}, in {.fn efa_fit} or {.fn efa_mi}."
      } else {
        "For a chi-square test, use {.code cor_method = \"spearman\"} or {.val pearson}."
      }),
    class = "efa_scaled_chisq_unavailable"
  )
}

# Shared wording for the situations in which the chi-square-derived quantities are
# unavailable. efa_fit(), efa_bartlett(), and efa_screen() raise the warnings, and their print
# methods repeat the same fact, so the sentences live here once instead of being restated (and
# drifting) at six call sites. `what` selects the sentence; `N`, `p`, and `q` name the concrete
# numbers where the caller has them (the warnings) and are omitted where it does not (the print
# methods, which see only the resulting NA).
.fit_unavailable_text <- function(what = c("chisq_block", "residuals_kept",
                                           "residuals_not_identification", "bartlett_mult",
                                           "no_nt_chisq"),
                                  N = NULL, p = NULL, q = NULL) {
  what <- match.arg(what)
  switch(
    what,
    # What becomes unavailable: the chi-square test itself and every index built on it.
    chisq_block = paste("the chi-square test and the fit indices derived from it (CFI, TLI,",
                        "RMSEA, AIC, BIC, ECVI) are not available"),
    # A correlation whose sampling covariance is not the one the chi-square assumes.
    no_nt_chisq = paste0("The normal-theory chi-square is not valid for polychoric, tetrachoric, ",
                         "and Kendall correlations, so ", .fit_unavailable_text("chisq_block"),
                         "."),
    # What is still there, so a reader does not conclude that nothing was computed. Says
    # "in the returned object" rather than "reported", because the print methods suppress
    # the fit and residual sections in exactly the cases that use this sentence.
    residuals_kept = paste("The residual summaries (CAF, RMSR, SRMR) and the degrees of freedom",
                           "are still present in the returned object."),
    # ... and what those residuals cannot settle.
    residuals_not_identification = paste("Residual size does not establish that a model is",
                                         "identified; with negative degrees of freedom a small",
                                         "residual is an artefact of over-parameterisation."),
    # Bartlett's (1951) small-sample multiplier, the reason a valid but small N leaves the
    # statistic undefined. `q` is omitted for the sphericity (0-factor) multiplier.
    bartlett_mult = {
      form <- if (is.null(q)) "N - 1 - (2p + 5)/6" else "N - 1 - (2p + 5)/6 - 2q/3"
      if (is.null(N) || is.null(p)) {
        paste0("The Bartlett multiplier ", form, " is not positive for a sample this small ",
               "relative to the number of variables.")
      } else {
        nums <- if (is.null(q)) {
          paste0("N = ", N, " and p = ", p)
        } else {
          paste0("N = ", N, ", p = ", p, ", and q = ", q)
        }
        paste0("The Bartlett multiplier ", form, " is not positive for ", nums, ".")
      }
    }
  )
}

# Report why .null_chisq() left Bartlett's test of sphericity undefined, for the callers that
# expose that statistic to the user (efa_bartlett(), efa_screen()). N relative to p is the only
# actionable fact behind the NA, and it is otherwise visible only as a missing value in the
# returned list. Raises nothing when the multiplier is positive: the NA then came from the other
# route (a non-positive-definite log-determinant) and would be misdescribed by this reason.
.warn_bartlett_n_too_small <- function(N, p) {
  if (!isTRUE(.bartlett_mult(N, p) <= 0)) return(invisible(NULL))
  mult_note <- .fit_unavailable_text("bartlett_mult", N = N, p = p)
  cli::cli_warn(
    c("Bartlett's test of sphericity could not be computed; the sample size is too small relative
       to the number of variables.",
      "i" = "{mult_note}"),
    class = "efa_bartlett_n_too_small"
  )
  invisible(NULL)
}

# Independence-model (baseline) chi-square of the null model (model-implied matrix =
# identity), -log|R| * mult. With `corrected = TRUE` (default) mult is the Bartlett
# multiplier N - 1 - (2p + 5)/6: this is Bartlett's test of sphericity, the reported
# baseline statistic shared with efa_bartlett(). It is not the CFI/TLI baseline -- .gof() builds
# that one at (N - 1) directly (see chi_null_cfi there). With
# `corrected = FALSE` mult is (N - 1), the uncorrected discrepancy scale on which the
# RMSEA noncentrality is built (the 0-factor reference in efa_hull() and the null model in
# efa_smt()).
.null_chisq <- function(R, N, ld = determinant(R, logarithm = TRUE),
                        corrected = TRUE) {
  p <- ncol(R)
  # Use the log-determinant directly: det(R) underflows to 0 for large,
  # near-singular (but still positive-definite) matrices, which would otherwise
  # turn the statistic into NA and propagate into .gof(), efa_smt(), and efa_bartlett().
  # `ld` defaults to that decomposition; callers that already have it (e.g. .gof()
  # for the model chi-square) pass it in to avoid recomputing determinant(R).
  if (ld$sign <= 0 || !is.finite(ld$modulus)) return(NA_real_)
  # Guard the multiplier: for small N relative to p the Bartlett multiplier turns
  # non-positive, which would flip the baseline chi-square sign and propagate a
  # spurious statistic into .gof(), efa_smt(), and efa_bartlett().
  mult <- if (corrected) .bartlett_mult(N, p) else N - 1
  if (is.na(mult) || mult <= 0) return(NA_real_)
  -as.numeric(ld$modulus) * mult
}

# Noncentrality parameter for an RMSEA confidence bound: solve pchisq(chi, df, ncp) = goal
# for ncp via stats::uniroot (the 90% CI lower bound uses goal = .95, the upper bound goal =
# .05; Browne & Cudeck, 1992). Returns 0 when the model chi-square already lies below the
# target quantile, so the bound collapses to 0. Shared by .gof(), efa_smt(), and the pooled
# .efa_pooled_rmsea_ci(), so the inversion lives in one place.
.rmsea_lambda <- function(chi, df, goal) {
  # An undefined chi-square or df (e.g. the null model for a tiny N, where .null_chisq()
  # returns NA) has no noncentrality bound; propagate NA rather than failing the
  # `if (pchisq(NA) >= goal)` test with "missing value where TRUE/FALSE needed".
  if (!is.finite(chi) || !is.finite(df)) return(NA_real_)
  if (stats::pchisq(chi, df = df, ncp = 0) >= goal) {
    p_chi_fun <- function(x, val, df, goal) goal - stats::pchisq(val, df, ncp = x)
    # Defensive: for the finite inputs the guard above admits, a sign change always
    # exists -- the gate forces f(0) <= 0 and pchisq(chi, df, ncp) -> 0 as ncp -> Inf --
    # and extendInt = "upX" locates it (verified up to chi = 1e8). Should a root
    # nonetheless prove unbracketable, the bound is undefined rather than an estimation
    # failure, so report NA instead of aborting the whole fit. Callers must therefore keep
    # NA out of `if` conditions (see the min() caps in .chi_fit_indices()).
    # stats::pchisq() stops converging for very large noncentralities (chi in the millions)
    # and emits one base warning per evaluation, so a single fit could leak dozens of them.
    # Muffle them here: the resulting bound is unreliable rather than absent, and the callers
    # detect that from the bound itself (the bracketing checks in .chi_fit_indices() and
    # .efa_pooled_rmsea_ci()). The handler is unconditional, so uniroot()'s own
    # "_NOT_ converged" warning is muffled with them -- selecting on the message is not an
    # option, since both texts are translated -- and those bracketing checks are therefore
    # the only signal that a bound is untrustworthy.
    withCallingHandlers(
      tryCatch(
        stats::uniroot(f = p_chi_fun, interval = c(1e-10, 10000), val = chi, df = df,
                       goal = goal, extendInt = "upX", maxiter = 100L)$root,
        error = function(e) NA_real_
      ),
      warning = function(w) invokeRestart("muffleWarning")
    )
  } else {
    0
  }
}

# RMSEA point estimate from a model chi-square on the (N - 1) noncentrality scale: the
# self-consistent Browne & Cudeck (1992) quantity sqrt(max(0, chi_cfi - df) / (df * (N - 1))).
# Callers guard df > 0 and N > 1 (a positive divisor); the cap at 1, where wanted, is applied by
# the caller. Shared by .chi_fit_indices(), efa_hull(), and the efa_mi() D2 pooler so the RMSEA
# convention lives in one place.
.rmsea_point <- function(chi_cfi, df, N) {
  sqrt(max(0, chi_cfi - df) / (df * (N - 1)))
}

# TRUE when an RMSEA interval contains the point estimate reported beside it. A noncentrality
# solve that did not converge (a chi in the millions, where stats::pchisq() stops converging)
# can return bounds that collapse below the point estimate; callers withhold such an interval
# rather than report it as a range. isTRUE() makes the test NA-safe, so a bound that is already
# undefined is left alone instead of failing the comparison. Shared by .chi_fit_indices() and
# .efa_pooled_rmsea_ci() so the single-fit and pooled paths apply one rule.
.rmsea_ci_contains <- function(lower, upper, point) {
  !isTRUE(lower > point || point > upper)
}

# CFI (Bentler, 1990) and TLI (Tucker & Lewis, 1973) from model and baseline
# noncentralities on a common scaling constant: chi_cfi and chi_null_cfi, each with
# its df subtracted and floored at 0 so an over-fitting model cannot deflate the
# index and it stays in [0, 1] (matches lavaan::fitMeasures()). Returns NA for both
# when either statistic is undefined. Called from .chi_fit_indices() (the per-model
# path); efa_mi() reports the average of the per-imputation indices this produces
# rather than calling it on pooled statistics.
.incremental_fit <- function(chi_cfi, df, chi_null_cfi, df_null) {
  if (is.na(chi_cfi) || is.na(chi_null_cfi)) {
    return(list(CFI = NA_real_, TLI = NA_real_))
  }
  d_m <- max(chi_cfi - df, 0)
  d_null <- max(chi_null_cfi - df_null, 0)
  CFI <- if (df == 0 || max(d_m, d_null) == 0) 1 else 1 - d_m / max(d_m, d_null)
  if (df == 0) {
    TLI <- 1
  } else {
    ratio_null <- chi_null_cfi / df_null
    # ratio_null == 1 leaves the index undefined (0/0); report a perfect 1.
    TLI <- if (ratio_null == 1) 1 else (ratio_null - chi_cfi / df) / (ratio_null - 1)
  }
  list(CFI = CFI, TLI = TLI)
}

# Chi-square-derived fit indices: the p-values, CFI (Bentler, 1990), TLI/NNFI (Tucker &
# Lewis, 1973), RMSEA with its analytic 90% bounds (Browne & Cudeck, 1992), AIC, BIC, and
# ECVI (Browne & Cudeck, 1989). Computed from a model chi-square and an independence-
# baseline chi-square with their degrees of freedom; `m` is the number of variables, `ci`
# toggles the (uniroot-solved) RMSEA bounds. Returns NA throughout when the model chi-
# square is undefined. Used by .gof() (the ML/ULS discrepancy chi-square); the scaled path
# (.apply_scaled_test()) builds the robust CFI/TLI/RMSEA from the same primitives
# (.incremental_fit(), .rmsea_lambda()). `chi_cfi` / `chi_null_cfi` are the
# model and baseline statistics on the common (N - 1) noncentrality scale used for CFI/TLI/RMSEA;
# they are required (not defaulted to `chi`/`chi_null`) so a caller cannot silently report those
# approximation indices off the Bartlett-corrected test scale.
.chi_fit_indices <- function(chi, df, chi_null, df_null, N, m, ci,
                             chi_cfi, chi_null_cfi) {

  if (is.na(chi)) {
    return(list(p_chi = NA_real_, CFI = NA_real_, TLI = NA_real_, RMSEA = NA_real_,
                RMSEA_LB = NA_real_, RMSEA_UB = NA_real_, AIC = NA_real_,
                BIC = NA_real_, ECVI = NA_real_, p_null = NA_real_))
  }

  p_null <- stats::pchisq(chi_null, df_null, lower.tail = FALSE)
  # A just-identified model (df = 0) has no chi-square test: pchisq(chi, 0) returns 0 for
  # any chi > 0, i.e. a spurious "p < .001". Report the p-value as undefined instead,
  # matching the df == 0 handling of CFI/TLI/RMSEA below.
  p_chi <- if (df == 0) NA_real_ else stats::pchisq(chi, df, lower.tail = FALSE)

  # CFI and TLI compare the model and baseline noncentralities, which their definitions
  # (Bentler, 1990; Tucker & Lewis, 1973) require on a single scaling constant. `chi_cfi`
  # and `chi_null_cfi` carry the model and baseline statistics on that common scale (.gof()
  # passes the ML/ULS discrepancy on the (N - 1) noncentrality scale). When the baseline is
  # undefined, CFI/TLI are NA while the model-only RMSEA/AIC/BIC/p remain computable.
  inc <- .incremental_fit(chi_cfi, df, chi_null_cfi, df_null)
  CFI <- inc$CFI
  TLI <- inc$TLI

  if (df != 0) {

    # RMSEA point estimate and bounds (Steiger & Lind, 1980; Browne & Cudeck, 1992).
    # The noncentrality estimate chi_cfi - df and its divisor df * (N - 1) are both on the
    # uncorrected (N - 1) discrepancy scale, so the RMSEA is the self-consistent
    # Browne-Cudeck quantity and shares one noncentrality scale with CFI/TLI. The Bartlett
    # small-sample multiplier is applied only to the reported model chi-square test (matching
    # stats::factanal), not to this approximation index, for which it has no role.
    # Capped at 1 with min(), so an undefined statistic propagates as NA instead of
    # failing the comparison (see the bounds below).
    RMSEA <- min(.rmsea_point(chi_cfi, df, N), 1)

    if (isTRUE(ci)) {

      # Analytic 90% RMSEA confidence bounds via the noncentrality solver (Browne &
      # Cudeck, 1992); skipped when ci = FALSE (e.g. per-replicate bootstrap fits).
      lambda_l <- .rmsea_lambda(chi_cfi, df, .95)
      lambda_u <- .rmsea_lambda(chi_cfi, df, .05)

      # Capped at 1 with min(), which passes an undefined bound through: .rmsea_lambda()
      # returns NA when the noncentrality root cannot be located.
      RMSEA_LB <- min(sqrt(lambda_l / (df * (N - 1))), 1)
      RMSEA_UB <- min(sqrt(lambda_u / (df * (N - 1))), 1)

      # At chi around 4e6 both bounds collapse onto the same value below the point estimate.
      # That is not an interval, so report it as undefined rather than clip or reorder it
      # into something that looks usable.
      if (!.rmsea_ci_contains(RMSEA_LB, RMSEA_UB, RMSEA)) {
        RMSEA_LB <- NA_real_
        RMSEA_UB <- NA_real_
      }

    } else {

      RMSEA_LB <- NA_real_
      RMSEA_UB <- NA_real_

    }

  } else {

    RMSEA <- 0
    RMSEA_LB <- 0
    RMSEA_UB <- 0

  }

  AIC <- chi - 2 * df
  BIC <- chi - log(N) * df
  n_params <- m * (m + 1) / 2 - df
  ECVI <- (chi + 2 * n_params) / (N - 1)

  list(p_chi = p_chi, CFI = CFI, TLI = TLI, RMSEA = RMSEA, RMSEA_LB = RMSEA_LB,
       RMSEA_UB = RMSEA_UB, AIC = AIC, BIC = BIC, ECVI = ECVI, p_null = p_null)
}

# Degrees of freedom of an EFA solution with `m` variables and `q` factors, ((m - q)^2 -
# (m + q)) / 2 (equivalently factanal's 0.5 * ((m - q)^2 - m - q)). Shared so the model
# fit and the identification check use one formula.
.efa_df <- function(m, q) ((m - q)^2 - (m + q)) / 2

# Maximum-likelihood (Wishart) discrepancy F(Sigma, R) = tr(Sigma^-1 R) - log|Sigma^-1 R| - m
# between a model-implied matrix `Sigma` (unit diagonal) and an observed/population matrix `R`
# with `m` variables. Computed via a determinant split (log|Sigma^-1 R| = log|R| - log|Sigma|)
# to avoid forming the explicit inverse and to stay stable for ill-conditioned Sigma; the
# caller may pass a precomputed `ldR = determinant(R, logarithm = TRUE)` when it also needs it
# elsewhere. Returns the discrepancy clamped at 0 (a (near-)perfect fit is floating-point dust),
# or NA when Sigma or R is not positive definite or the trace is non-finite. Shared by .gof()
# (the model chi-square) and .efa_population_fit() so simulation and fitting use one formula.
.ml_discrepancy <- function(Sigma, R, m = ncol(R),
                            ldR = determinant(R, logarithm = TRUE)) {
  tryCatch({
    ldSigma <- determinant(Sigma, logarithm = TRUE)
    val <- sum(diag(solve(Sigma, R))) +
      as.numeric(ldSigma$modulus) - as.numeric(ldR$modulus) - m
    if (!is.finite(val) || ldSigma$sign <= 0 || ldR$sign <= 0) {
      NA_real_
    } else {
      max(0, val)
    }
  }, error = function(e) NA_real_)
}

# Population-limit fit of a fixed `q`-factor model (loadings `L`, p by q) to a population
# correlation matrix `R_pop`: the RMSEA, CFI, and TLI of THIS model, in the N -> infinity,
# no-Bartlett-multiplier limit, reusing the same formulas as the fitting side (.ml_discrepancy,
# .efa_df, .chi_fit_indices) rather than reimplementing them. It reports the misfit of the given
# `L`; pass the best-fitting loadings to get the population RMSEA (.min_discrepancy_fit).
# In that limit the noncentrality parameter equals the discrepancy F per unit (N - 1), so passing
# chi = df + F with N = 2 (N - 1 = 1) makes .chi_fit_indices() return RMSEA = sqrt(F / df),
# CFI = 1 - F / max(F, F_null) (the floor-at-0 CFI from .incremental_fit(); equals 1 - F / F_null
# in the intended regime F <= F_null, which holds for the best-fitting L, since L = 0 gives F_null), and
# TLI on the exact population scale (the sampling correction and the Bartlett multiplier both drop
# out). The model-implied matrix is LL' with unit diagonal (as in
# .gof()); the independence baseline discrepancy is F_null = -log|R_pop| (as in .null_chisq()).
.efa_population_fit <- function(L, R_pop) {
  m <- nrow(L)
  q <- ncol(L)
  df <- .efa_df(m, q)
  Sigma_model <- tcrossprod(L)
  diag(Sigma_model) <- 1
  ldR <- determinant(R_pop, logarithm = TRUE)
  Fval <- .ml_discrepancy(Sigma_model, R_pop, m, ldR)
  F_null <- -as.numeric(ldR$modulus)
  df_null <- m * (m - 1) / 2
  idx <- .chi_fit_indices(chi = df + Fval, df = df,
                          chi_null = df_null + F_null, df_null = df_null,
                          N = 2, m = m, ci = FALSE,
                          chi_cfi = df + Fval, chi_null_cfi = df_null + F_null)
  list(rmsea = idx$RMSEA, cfi = idx$CFI, tli = idx$TLI, df = df, Fval = Fval)
}

# Two-stage / full-information ML likelihood-ratio chi-square for cor_method = "fiml". The EM
# moments `fiml` (the saturated mean `mu`, covariance `sigma`, and saturated observed-data
# log-likelihood `logl`, plus the raw `data`) come from .prepare_cor_input(); the analysed
# correlation R is cov2cor(sigma). The model-implied correlation R_model = LL' + diag(1 - h2)
# has a unit diagonal (diag(LL') = rowSums(L^2) = h2), so it is the model-implied LL' (the `LLt`
# .gof() already formed) with the diagonal set to 1; put it back on the covariance scale with the
# Stage-1 variances d = diag(sigma) as
# Sigma_model = D^(1/2) R_model D^(1/2). The model leaves the mean unrestricted (mu_model = mu),
# so chi = 2 (logl_sat - logl_model) and df = ((p - q)^2 - (p + q))/2 are unchanged (the mean
# and variance parameters are shared with the saturated model and cancel). The independence
# baseline (free means + free variances, zero covariances) factorises under MAR, so its MLE is
# each variable's available-case mean and ML (/n_j) variance; chi_null = 2 (logl_sat - logl_null)
# with df_null = p(p - 1)/2. No Bartlett correction applies to a likelihood-ratio statistic, so
# the CFI/TLI/RMSEA noncentrality scale uses the same statistics (chi_cfi = chi, chi_null_cfi =
# chi_null). This helper returns the plain two-stage likelihood-ratio statistic; `.gof()` reports
# the Satorra-Bentler-corrected two-stage statistic (.fiml_scaled_test()) in its place, and the
# plain LRT here stands only as the fallback when that correction cannot be formed -- referenced to
# chi^2(df) it is only approximate under the two-stage estimator (Yuan, Marshall, & Bentler, 2002,
# Psychometrika 67:95-121). Returns NA throughout for an estimator other than ML or ULS (.gof()
# passes PAF as ULS), missing N, underidentified df, or a non-positive-definite Sigma_model (e.g.
# a Heywood case), matching how the discrepancy block leaves those undefined.
.gof_fiml_chisq <- function(LLt, N, method, df, m, fiml) {

  if (!(method %in% c("ML", "ULS")) || is.na(N) || df < 0) {
    return(list(chi = NA_real_, chi_null = NA_real_, df_null = NA_real_,
                chi_cfi = NA_real_, chi_null_cfi = NA_real_))
  }

  # The saturated log-likelihood was accumulated by the EM over rows with at least one observed
  # value; re-apply the same filter and share one missingness-pattern grouping across the model
  # and baseline log-likelihoods so all three use the identical row set. The filter matters on
  # the point-estimate path, where fiml$data is the user's raw data and may keep a fully-missing
  # row the EM dropped when forming logl_sat (the bootstrap resample pool already excludes such
  # rows).
  data <- as.matrix(fiml$data)         # efa_fit() accepts a data frame; match .fiml_loglik()
  obs <- !is.na(data)
  keep <- rowSums(obs) > 0L
  data <- data[keep, , drop = FALSE]
  patterns <- .fiml_patterns(obs[keep, , drop = FALSE])
  logl_sat <- fiml$logl

  d <- diag(fiml$sigma)
  R_model <- LLt                       # the p x p product .gof() already formed
  diag(R_model) <- 1
  Sigma_model <- R_model * tcrossprod(sqrt(d))
  logl_model <- tryCatch(.fiml_loglik(data, fiml$mu, Sigma_model, patterns = patterns),
                         error = function(e) NA_real_)
  # A non-positive-definite Sigma_model (e.g. a Heywood case) leaves the model deviance
  # undefined; NA the whole chi-square block together, matching how the ML/ULS discrepancy path
  # NAs the model and baseline in lockstep when the discrepancy is undefined.
  if (is.na(logl_model)) {
    return(list(chi = NA_real_, chi_null = NA_real_, df_null = NA_real_,
                chi_cfi = NA_real_, chi_null_cfi = NA_real_))
  }
  chi <- max(0, 2 * (logl_sat - logl_model))

  # Independence baseline: per-variable available-case mean and ML (/n_j) variance. A diagonal
  # Sigma makes the joint observed-data log-likelihood equal the sum of the univariate marginals,
  # so this is the exact independence-model FIML log-likelihood.
  mu_null <- colMeans(data, na.rm = TRUE)
  var_null <- colMeans(sweep(data, 2L, mu_null, "-")^2, na.rm = TRUE)
  logl_null <- tryCatch(
    .fiml_loglik(data, mu_null, diag(var_null, nrow = m), patterns = patterns),
    error = function(e) NA_real_)
  chi_null <- if (is.na(logl_null)) NA_real_ else max(0, 2 * (logl_sat - logl_null))
  df_null <- m * (m - 1) / 2

  list(chi = chi, chi_null = chi_null, df_null = df_null,
       chi_cfi = chi, chi_null_cfi = chi_null)
}

.gof <- function(L, # The loading/ pattern matrix
                 R, # The correlation matrix
                 N, # The number of cases
                 method, # The estimation method
                 Fm, # Minimized error
                 ci = TRUE, # Compute the analytic RMSEA confidence bounds
                 fiml = NULL) { # EM moments + raw data for the FIML LRT (cor_method = "fiml")
  m <- nrow(L)
  q <- ncol(L)

  # dfs
  df <- .efa_df(m, q)

  # Model-implied (no-uniqueness) correlations LL'; reused for the residual indices
  # below and the chi-square's Sigma, so form the p x p product once.
  LLt <- L %*% t(L)

  ### compute CAF
  delta_hat <- R - LLt
  diag(delta_hat) <- 1
  CAF <- .compute_caf(delta_hat)

  ### compute RMSR
  RMSR <- .rmsr(delta_hat)

  ### compute SRMR (standardized root mean square residual; Bentler, 1995)
  SRMR <- .srmr(delta_hat)

  # Model and baseline chi-square. For cor_method = "fiml" both are likelihood-ratio statistics
  # computed from the EM moments and the raw data (.gof_fiml_chisq); otherwise the Bartlett-
  # corrected ML/ULS discrepancy below. Either way the residual indices above and the shared
  # .chi_fit_indices() call below stay the single source of the rest of the block.
  if (is.null(fiml)) {

    # Model chi-square: the Bartlett-corrected (Bartlett, 1951) ML discrepancy
    # F = tr(Sigma^-1 R) - log|Sigma^-1 R| - p, evaluated at the model-implied correlation
    # matrix Sigma = LL' (unit diagonal), times (N - 1 - (2p + 5)/6 - (2q)/3). For ML this
    # equals the ML objective times the Bartlett multiplier (matching stats::factanal); for
    # ULS and PAF the same ML/Wishart discrepancy is evaluated at the fitted Sigma (matching
    # psych::fa(fm = "uls"/"pa")). A converged PAF solution is a stationary point of the ULS
    # criterion (Joreskog & van Thillo, 1971), so the two get the same statistic. Its
    # chi-square reference distribution is asymptotically exact under ML and is the
    # conventional approximation for ULS and PAF. NA for missing N, underidentified df, or a
    # non-PD model-implied matrix (e.g. Heywood cases), where the discrepancy is undefined.
    # DWLS is excluded: the ML discrepancy is not its fit function -- the appropriate
    # categorical statistic is the scaled chi-square from the full asymptotic covariance -- so
    # the chi-square-derived block is left undefined here rather than reported on an
    # inapplicable scale.
    # The Bartlett multiplier goes non-positive for small N relative to the number of
    # variables, which would turn the discrepancy into a negative (meaningless) chi-square;
    # guard it here so the statistic falls through to the chi NA branch below.
    mult <- .bartlett_mult(N, m, q)
    if (method != "DWLS" && !is.na(N) && df >= 0 && mult > 0) {
      Sigma <- LLt
      diag(Sigma) <- 1
      # log|R|, reused for the discrepancy below and the CFI/TLI/baseline scale further down.
      ldR <- determinant(R, logarithm = TRUE)
      # discrepancy F (>= 0, clamped); the reported chi-square is F * mult.
      Fchi <- .ml_discrepancy(Sigma, R, m, ldR)
      chi <- Fchi * mult
    } else {
      chi <- NA_real_
      Fchi <- NA_real_
    }

    # null model: reuse the log-determinant already computed for the model chi-square above
    # instead of letting .null_chisq() recompute determinant(R). Undefined (NA) chi-square
    # leaves the whole chi-derived block NA.
    if (is.na(chi)) {
      # chi is already NA_real_ here; NA out the baseline and common-scale quantities to
      # match, so the whole undefined chi-square block is reported as a numeric (NA_real_) NA.
      chi_null <- NA_real_
      df_null <- NA_real_
      chi_cfi <- NA_real_
      chi_null_cfi <- NA_real_
    } else {
      chi_null <- .null_chisq(R, N, ld = ldR)
      df_null <- (m**2 - m) / 2
      # CFI/TLI compare the model and baseline noncentralities and so need both on one
      # scaling constant (Bentler, 1990; Tucker & Lewis, 1973). The reported model and
      # baseline chi-squares keep their own Bartlett corrections (the model matching
      # factanal, the baseline being Bartlett's test of sphericity), but the factor-count
      # term (2q)/3 sits only in the model multiplier and would bias the ratio. Put both on
      # the common (N - 1) scale -- the noncentrality scale RMSEA also uses -- for CFI/TLI.
      chi_cfi <- Fchi * (N - 1)
      chi_null_cfi <- -as.numeric(ldR$modulus) * (N - 1)
    }

  } else {

    # A converged PAF solution is a stationary point of the ULS criterion, so the two-stage
    # statistics use the ULS weight for it.
    if (method == "PAF") method <- "ULS"
    fc <- .gof_fiml_chisq(LLt, N, method, df, m, fiml)
    chi <- fc$chi
    chi_null <- fc$chi_null
    df_null <- fc$df_null
    chi_cfi <- fc$chi_cfi
    chi_null_cfi <- fc$chi_null_cfi

  }

  # CFI/TLI/RMSEA/AIC/BIC/ECVI and the p-values. A scaled statistic replaces this block later
  # (.apply_scaled_test()).
  idx <- .chi_fit_indices(chi, df, chi_null, df_null, N, m, ci,
                          chi_cfi = chi_cfi, chi_null_cfi = chi_null_cfi)

  out <- list(
    chi = chi,
    df = df,
    p_chi = idx$p_chi,
    CAF = CAF,
    RMSR = RMSR,
    SRMR = SRMR,
    CFI = idx$CFI,
    TLI = idx$TLI,
    RMSEA = idx$RMSEA,
    RMSEA_LB = idx$RMSEA_LB,
    RMSEA_UB = idx$RMSEA_UB,
    AIC = idx$AIC,
    BIC = idx$BIC,
    ECVI = idx$ECVI,
    Fm = Fm,
    chi_null = chi_null,
    df_null = df_null,
    p_null = idx$p_null
  )

  # cor_method = "fiml": replace the plain two-stage likelihood-ratio chi-square (computed above)
  # with the asymptotically-correct Satorra-Bentler-corrected two-stage statistic (Yuan, Marshall,
  # & Bentler, 2002), built on the saturated FIML asymptotic covariance, and the CFI/TLI/RMSEA with
  # the robust indices from the same covariance (two-stage; Zhang & Savalei, 2023). The plain LRT is
  # referenced to chi^2(df), which is not the two-stage estimator's reference distribution, so the
  # p-value and the noncentrality-based CFI/TLI/RMSEA are biased. Applied to every FIML fit,
  # independent of `se`; .fiml_scaled_test() returns NULL (a just/under-identified model, or a
  # degenerate/non-PD saturated covariance), where the NA / likelihood-ratio block above stands.
  if (!is.null(fiml)) {
    # AIC/BIC/ECVI are likelihood-ratio information criteria with no standard interpretation under
    # the corrected two-stage statistic; leave them NA for every FIML fit. .apply_scaled_test() also
    # NAs them on the scaled path, but it does not run on the plain-LRT and just-identified (df == 0)
    # fallbacks, so NA them here too rather than ship a chi-square-derived value the two-stage
    # estimator cannot support.
    out$AIC <- NA_real_
    out$BIC <- NA_real_
    out$ECVI <- NA_real_
    st <- .fiml_scaled_test(L, R, N, method, df, fiml)
    if (!is.null(st)) {
      # Thread `ci` on: the scaled block replaces the whole chi-square-derived block, so it must
      # honour the caller's request not to solve the RMSEA bounds.
      out <- .apply_scaled_test(out, st, N, ci = ci)
    } else if (method %in% c("ML", "ULS") && !is.na(df) && df > 0 && !is.na(out$chi)) {
      # The correction could not be formed although the model has a testable chi-square: the
      # saturated FIML covariance is degenerate, which happens on small, heavily incomplete or
      # near-collinear samples. Keep the plain two-stage likelihood-ratio statistic -- it is
      # informative, and NA-ing the whole block would discard a usable (if approximate) test --
      # but tag it, so the reported statistic is never read as the corrected one. Every consumer
      # of the chi-square block branches on this tag: the print method labels the line from it,
      # and the multiple-imputation pooler reads the withheld AIC alongside it. `chi_scaling`,
      # `chi_shift` and the alternative scaled statistics are absent here, because no scaling was
      # applied. The just-identified (df == 0) case is deliberately excluded: it has no
      # chi-square test to mislabel.
      out$chi_scaled_type <- "uncorrected.lrt"
      cli::cli_warn(
        c("The corrected two-stage chi-square could not be formed; the plain two-stage
           likelihood-ratio statistic is reported instead.",
          "i" = "Referenced to a chi-square({df}) distribution it is only approximate under the
                 two-stage estimator, so read the p-value, CFI, TLI, and RMSEA as indicative.",
          "i" = "This follows a degenerate saturated covariance, usually from a small sample with
                 a high proportion of missing values, or from near-collinear variables.",
          "i" = "The reported statistic is identified by {.code fit_indices$chi_scaled_type ==
                 \"uncorrected.lrt\"}."),
        class = "efa_fiml_uncorrected_chisq"
      )
    }
  }

  out

}
