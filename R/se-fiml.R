# Corrected two-stage standard errors and the corrected (Satorra-Bentler) two-stage chi-square for
# cor_method = "fiml". The factor model is fitted to the EM-estimated saturated correlation R
# (Stage 1), so the naive Stage-2 standard errors -- which treat R as if it were complete raw data
# -- are inconsistent under missingness. The corrected covariance is the two-stage sandwich
#   Omega_tilde = B^- D' H Omega_delta H D B^-,
# with D = d sigma_offdiag / d vec(Lambda) the model derivative, H the Stage-2 weight at the
# solution (the normal-theory ML weight for ML, the identity for ULS), Omega_delta the
# correlation-scale asymptotic covariance of the saturated FIML estimates
# (.fiml_saturated_acov()$cor), and B the bread: by default the full Hessian of the Stage-2
# discrepancy (`.observed_bread()`), which stays consistent when the model does not fit exactly,
# or the expected bread D' H D of Savalei & Bentler (2009). H is evaluated at the model-implied
# Sigma-hat, as in Savalei & Bentler (2009); lavaan's missing = "two.stage" evaluates it at the EM
# covariance instead, so its standard errors differ by a small amount. Likewise the plain two-stage
# likelihood-ratio chi-square is not asymptotically chi-square(df) under the two-stage estimator;
# it is rescaled by the Satorra-Bentler correction built from the same H and Omega_delta.
# Two-stage standard errors / rescaled statistic: Yuan & Bentler (2000); Savalei & Bentler (2009,
# SEM); Yuan, Marshall & Bentler (2002, Psychometrika 67:95-121). MAR/ignorability: Little & Rubin
# (2002). The construction shares its geometry with the ordinal/continuous robust sandwich -- both
# take D, H, the bordered bread and the gauge constraint from `.offdiag_sandwich_pieces()` -- and
# differs only in the meat, which here is the FIML saturated covariance.

# Robust two-stage loading covariance V_AA (p*k x p*k), the unrotated loading/uniqueness SEs, and
# the reliability flags, from the fitted loadings and the FIML moments. The model Jacobian, the
# Stage-2 weight (the normal-theory ML weight for ML, the identity for ULS), the bordered bread and
# the gauge constraint come from `.offdiag_sandwich_pieces()`, shared with the polychoric/ADF
# sandwich; only the meat differs. Returns NA SEs (reliable = FALSE) at a
# singular bordered system, a degenerate saturated covariance, a non-PSD V_AA, or an observed bread
# that is not positive definite. `bread` is "observed" or "expected".
.se_fiml_core <- function(fit_out, fiml, N, method, bread = "observed") {

  L <- unclass(fit_out$unrot_loadings)
  p <- nrow(L)
  k <- ncol(L)

  pieces <- .offdiag_sandwich_pieces(L, method)
  if (is.null(pieces)) return(.se_na_core(p, k))

  # Stage-1 saturated correlation asymptotic covariance Omega_delta (the meat).
  Omega <- .fiml_omega(fiml, p)
  if (is.null(Omega)) return(.se_na_core(p, k))

  # Two-stage sandwich V = B^- (V D)' Omega_delta (V D) B^- / (N - 1). Omega_delta is the covariance
  # of the saturated estimates (the inverse observed information, so on the variance scale
  # Var(r-hat)); it is put on the unit asymptotic-variance scale by N and the covariance divided by
  # N - 1, exactly as the polychoric/ADF sandwich and the expected information do. That N - 1 is the
  # package-wide small-sample convention (it is also the scale `.gof()` and `.fiml_scaled_test()`
  # work on), and it makes the complete-data limit of this sandwich agree with the Pearson path
  # instead of differing from it by a systematic factor of N / (N - 1).
  VD <- pieces$VD
  Sbread <- if (bread == "expected") {
    pieces$Abread
  } else {
    .observed_bread(L, fit_out$orig_R, pieces, method)
  }
  if (is.null(Sbread)) return(c(.se_na_core(p, k), list(bread_pd = FALSE)))
  meat <- .vd_t_gamma(L, N * Omega, pieces$pairs, pieces$vdiag, pieces$P) %*% VD
  V_AA <- Sbread %*% meat %*% Sbread / (N - 1)
  .se_core(L, (V_AA + t(V_AA)) / 2)
}

# Saturated FIML correlation asymptotic covariance Omega_delta on the variance scale Var(r-hat),
# in utils::combn() order, or NULL when it is unavailable or degenerate. Reuses the cached
# `acov_cor` when efa_fit() built it on the point-estimate analytic-SE path; else builds it here
# (se = "none"/"np-boot" omit the cache).
.fiml_omega <- function(fiml, p) {
  Omega <- fiml$acov_cor
  if (is.null(Omega)) {
    Omega <- tryCatch(.fiml_saturated_acov(fiml$data, fiml$mu, fiml$sigma)$cor,
                      error = function(e) NULL)
  }
  if (is.null(Omega) || anyNA(Omega) || nrow(Omega) != p * (p - 1L) / 2L) NULL else Omega
}

# Corrected two-stage SE/CI for cor_method = "fiml" (se = "information" / "sandwich" both route
# here -- the naive Stage-2 information SE is never shipped). Fills the standard analytic SE/CI
# schema through `.se_from_core()`, as every other analytic path (so promax/simplimax stay
# bootstrap-only). NA-fills with the classed efa_se_unreliable warning at a Heywood case / non-PSD
# covariance. The corrected chi-square is built in `.gof()`, not here.
.se_fiml <- function(fit_out, rot_info, N, ci, fiml, method, bread = "observed") {
  .se_from_core(fit_out, rot_info, .se_fiml_core(fit_out, fiml, N, method, bread), ci)
}

# Satorra-Bentler-corrected two-stage chi-square block for cor_method = "fiml", in the schema
# .apply_scaled_test() consumes. The factor model is fitted to the saturated EM correlation R, so
# the corrected statistic is the two-stage statistic on the off-diagonal correlation structure:
# N * F_ML (ULS: its least-squares statistic) rescaled by the saturated FIML covariance
# Omega_delta (the meat), as lavaan's missing = "two.stage" does (Savalei & Bentler, 2009) --
# exactly the .scaled_chisq() machinery the robust (sandwich) path uses,
# with the FIML covariance in place of the polychoric/ADF Gamma. Returns NULL for an estimator
# other than ML or ULS (.gof() passes PAF as ULS), a just/under-identified model, a missing N, or
# a degenerate/non-PD saturated covariance, where the plain likelihood-ratio / NA fallback is
# reported instead.
.fiml_scaled_test <- function(L, R, N, method, df, fiml) {

  if (!(method %in% c("ML", "ULS")) || is.na(N) ||
      is.null(df) || is.na(df) || df <= 0) {
    return(NULL)
  }

  L <- unclass(L)
  p <- nrow(L)

  pieces <- .offdiag_sandwich_pieces(L, method)
  if (is.null(pieces)) return(NULL)

  Omega <- .fiml_omega(fiml, p)
  if (is.null(Omega)) return(NULL)

  # .scaled_chisq() takes Gamma on the unit asymptotic-variance scale (N * Var(rho-hat); = lavaan's
  # NACOV), so scale the variance-scale FIML covariance by N, exactly as the polychoric/ADF path
  # does. The minimal fit_out shape supplies the loadings, the analysis correlation, and df.
  fo <- list(unrot_loadings = L, orig_R = R, fit_indices = list(df = df))
  .scaled_chisq(fo, N * Omega, pieces$pairs, pieces$vdiag, pieces$Abread, N, method)
}
