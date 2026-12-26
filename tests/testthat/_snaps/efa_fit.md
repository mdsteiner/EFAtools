# a whole retention object as n_factors names the component that holds the counts

    Code
      cat(bad_n_factors(ret))
    Output
      `n_factors` must be a single count, not an <efa_retain> object.
      i Its `$n_factors` holds 3 suggested counts; supply one of them.

---

    Code
      cat(bad_n_factors(suppressMessages(efa_ekc(cm, n_obs = 500))))
    Output
      `n_factors` must be a single count, not an <efa_retention> object.
      i Its `$n_factors` holds 1 suggested count; supply it.

# print.efa output is stable (PAF, promax)

    Code
      print(efa_psych)
    Output
      
      EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).
      
      -- Rotated Loadings ------------------------------------------------------------
      
             F1     F2     F3    h2    u2
      V1 <num> <num> <num> <num> <num>
      V2 <num> <num> <num> <num> <num>
      V3 <num> <num> <num> <num> <num>
      V4 <num> <num> <num> <num> <num>
      V5 <num> <num> <num> <num> <num>
      V6 <num> <num> <num> <num> <num>
      V7 <num> <num> <num> <num> <num>
      V8 <num> <num> <num> <num> <num>
      V9 <num> <num> <num> <num> <num>
      V10 <num> <num> <num> <num> <num>
      V11 <num> <num> <num> <num> <num>
      V12 <num> <num> <num> <num> <num>
      V13 <num> <num> <num> <num> <num>
      V14 <num> <num> <num> <num> <num>
      V15 <num> <num> <num> <num> <num>
      V16 <num> <num> <num> <num> <num>
      V17 <num> <num> <num> <num> <num>
      V18 <num> <num> <num> <num> <num>
      
      -- Factor Intercorrelations ----------------------------------------------------
      
            F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      -- Variances Accounted for -----------------------------------------------------
      
                           F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Cum Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      Cum Prop Comm Var <num> <num> <num>
      
      -- Model Fit -------------------------------------------------------------------
      
      χ²(102) = <num>, p = <num>
      CFI: <num>
      TLI: <num>
      RMSEA [90% CI]: <num> [ <num>; <num>]
      SRMR: <num>

# print.efa output is stable (ML, promax)

    Code
      print(efa_ml_moderate)
    Output
      
      EFA performed with estimator = 'ML' and rotation = 'promax' (N = 500).
      
      -- Rotated Loadings ------------------------------------------------------------
      
            F1    F2    F3    h2    u2
      V1 <num> <num> <num> <num> <num>
      V2 <num> <num> <num> <num> <num>
      V3 <num> <num> <num> <num> <num>
      V4 <num> <num> <num> <num> <num>
      V5 <num> <num> <num> <num> <num>
      V6 <num> <num> <num> <num> <num>
      V7 <num> <num> <num> <num> <num>
      V8 <num> <num> <num> <num> <num>
      V9 <num> <num> <num> <num> <num>
      V10 <num> <num> <num> <num> <num>
      V11 <num> <num> <num> <num> <num>
      V12 <num> <num> <num> <num> <num>
      V13 <num> <num> <num> <num> <num>
      V14 <num> <num> <num> <num> <num>
      V15 <num> <num> <num> <num> <num>
      V16 <num> <num> <num> <num> <num>
      V17 <num> <num> <num> <num> <num>
      V18 <num> <num> <num> <num> <num>
      
      -- Factor Intercorrelations ----------------------------------------------------
      
            F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      -- Variances Accounted for -----------------------------------------------------
      
                           F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Cum Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      Cum Prop Comm Var <num> <num> <num>
      
      -- Model Fit -------------------------------------------------------------------
      
      χ²(102) = <num>, p = <num>
      CFI: <num>
      TLI: <num>
      RMSEA [90% CI]: <num> [ <num>; <num>]
      SRMR: <num>

# summary.efa output is stable (PAF, promax)

    Code
      print(summary(efa_psych))
    Output
      
      EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).
      
      -- Model Diagnostics -----------------------------------------------------------
      
      N: 500
      Heywood cases: 0
      Factor intercorrelations > <num>: none
      
      -- Rotated Loadings ------------------------------------------------------------
      
             F1     F2     F3    h2    u2
      V1 <num> <num> <num> <num> <num>
      V2 <num> <num> <num> <num> <num>
      V3 <num> <num> <num> <num> <num>
      V4 <num> <num> <num> <num> <num>
      V5 <num> <num> <num> <num> <num>
      V6 <num> <num> <num> <num> <num>
      V7 <num> <num> <num> <num> <num>
      V8 <num> <num> <num> <num> <num>
      V9 <num> <num> <num> <num> <num>
      V10 <num> <num> <num> <num> <num>
      V11 <num> <num> <num> <num> <num>
      V12 <num> <num> <num> <num> <num>
      V13 <num> <num> <num> <num> <num>
      V14 <num> <num> <num> <num> <num>
      V15 <num> <num> <num> <num> <num>
      V16 <num> <num> <num> <num> <num>
      V17 <num> <num> <num> <num> <num>
      V18 <num> <num> <num> <num> <num>
      
      -- Factor Intercorrelations ----------------------------------------------------
      
            F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      -- Structure Matrix ------------------------------------------------------------
      
            F1 F2 F3
      V1 <num> <num> <num>
      V2 <num> <num> <num>
      V3 <num> <num> <num>
      V4 <num> <num> <num>
      V5 <num> <num> <num>
      V6 <num> <num> <num>
      V7 <num> <num> <num>
      V8 <num> <num> <num>
      V9 <num> <num> <num>
      V10 <num> <num> <num>
      V11 <num> <num> <num>
      V12 <num> <num> <num>
      V13 <num> <num> <num>
      V14 <num> <num> <num>
      V15 <num> <num> <num>
      V16 <num> <num> <num>
      V17 <num> <num> <num>
      V18 <num> <num> <num>
      
      -- Simple Structure Diagnostics ------------------------------------------------
      
      Items with primary-loading gap < <num>:
      * V11: F2 = <num>, F3 = <num>
      
      
      -- Variances Accounted for -----------------------------------------------------
      
                           F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Cum Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      Cum Prop Comm Var <num> <num> <num>
      
      -- Model Fit -------------------------------------------------------------------
      
      χ²(102) = <num>, p = <num>
      CFI: <num>
      TLI: <num>
      RMSEA [90% CI]: <num> [ <num>; <num>]
      SRMR: <num>
      AIC: <num>
      BIC: <num>
      ECVI: <num>
      
      -- Residual Diagnostics --------------------------------------------------------
      
      Residual cutoff: |r| > <num>
      Number of large residuals: 0
      Largest absolute residual: <num>
      
      No absolute residuals > <num> occurred.
      
      Inspect the residual matrix for details (e.g., with residuals()).

# summary.efa output is stable (ML, promax)

    Code
      print(summary(efa_ml_moderate))
    Output
      
      EFA performed with estimator = 'ML' and rotation = 'promax' (N = 500).
      
      -- Model Diagnostics -----------------------------------------------------------
      
      N: 500
      Heywood cases: 0
      Factor intercorrelations > <num>: none
      
      -- Rotated Loadings ------------------------------------------------------------
      
            F1    F2    F3    h2    u2
      V1 <num> <num> <num> <num> <num>
      V2 <num> <num> <num> <num> <num>
      V3 <num> <num> <num> <num> <num>
      V4 <num> <num> <num> <num> <num>
      V5 <num> <num> <num> <num> <num>
      V6 <num> <num> <num> <num> <num>
      V7 <num> <num> <num> <num> <num>
      V8 <num> <num> <num> <num> <num>
      V9 <num> <num> <num> <num> <num>
      V10 <num> <num> <num> <num> <num>
      V11 <num> <num> <num> <num> <num>
      V12 <num> <num> <num> <num> <num>
      V13 <num> <num> <num> <num> <num>
      V14 <num> <num> <num> <num> <num>
      V15 <num> <num> <num> <num> <num>
      V16 <num> <num> <num> <num> <num>
      V17 <num> <num> <num> <num> <num>
      V18 <num> <num> <num> <num> <num>
      
      -- Factor Intercorrelations ----------------------------------------------------
      
            F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      -- Structure Matrix ------------------------------------------------------------
      
            F1 F2 F3
      V1 <num> <num> <num>
      V2 <num> <num> <num>
      V3 <num> <num> <num>
      V4 <num> <num> <num>
      V5 <num> <num> <num>
      V6 <num> <num> <num>
      V7 <num> <num> <num>
      V8 <num> <num> <num>
      V9 <num> <num> <num>
      V10 <num> <num> <num>
      V11 <num> <num> <num>
      V12 <num> <num> <num>
      V13 <num> <num> <num>
      V14 <num> <num> <num>
      V15 <num> <num> <num>
      V16 <num> <num> <num>
      V17 <num> <num> <num>
      V18 <num> <num> <num>
      
      -- Simple Structure Diagnostics ------------------------------------------------
      
      All items have a salient loading (|loading| >= <num>) and no cross-loading
      (|loading| >= <num>), all primary-loading gaps are at least <num>, and all
      factors have at least 3 salient indicators.
      
      -- Variances Accounted for -----------------------------------------------------
      
                           F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Cum Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      Cum Prop Comm Var <num> <num> <num>
      
      -- Model Fit -------------------------------------------------------------------
      
      χ²(102) = <num>, p = <num>
      CFI: <num>
      TLI: <num>
      RMSEA [90% CI]: <num> [ <num>; <num>]
      SRMR: <num>
      AIC: <num>
      BIC: <num>
      ECVI: <num>
      
      -- Residual Diagnostics --------------------------------------------------------
      
      Residual cutoff: |r| > <num>
      Number of large residuals: 0
      Largest absolute residual: <num>
      
      No absolute residuals > <num> occurred.
      
      Inspect the residual matrix for details (e.g., with residuals()).

# print/summary.efa omit the inapplicable tables for a rotated single factor

    Code
      print(efa_1fac)
    Output
      
      EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).
      
      -- Rotated Loadings ------------------------------------------------------------
      
            F1    h2    u2
      V1 <num> <num> <num>
      V2 <num> <num> <num>
      V3 <num> <num> <num>
      V4 <num> <num> <num>
      V5 <num> <num> <num>
      V6 <num> <num> <num>
      V7 <num> <num> <num>
      V8 <num> <num> <num>
      V9 <num> <num> <num>
      V10 <num> <num> <num>
      V11 <num> <num> <num>
      V12 <num> <num> <num>
      V13 <num> <num> <num>
      V14 <num> <num> <num>
      V15 <num> <num> <num>
      V16 <num> <num> <num>
      V17 <num> <num> <num>
      V18 <num> <num> <num>
      
      -- Variances Accounted for -----------------------------------------------------
      
      No variance-accounted table available.
      
      -- Model Fit -------------------------------------------------------------------
      
      χ²(135) = <num>, p < <num>
      CFI: <num>
      TLI: <num>
      RMSEA [90% CI]: <num> [ <num>; <num>]
      SRMR: <num>

---

    Code
      print(summary(efa_1fac))
    Output
      
      EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).
      
      -- Model Diagnostics -----------------------------------------------------------
      
      N: 500
      Heywood cases: 0
      
      -- Rotated Loadings ------------------------------------------------------------
      
            F1    h2    u2
      V1 <num> <num> <num>
      V2 <num> <num> <num>
      V3 <num> <num> <num>
      V4 <num> <num> <num>
      V5 <num> <num> <num>
      V6 <num> <num> <num>
      V7 <num> <num> <num>
      V8 <num> <num> <num>
      V9 <num> <num> <num>
      V10 <num> <num> <num>
      V11 <num> <num> <num>
      V12 <num> <num> <num>
      V13 <num> <num> <num>
      V14 <num> <num> <num>
      V15 <num> <num> <num>
      V16 <num> <num> <num>
      V17 <num> <num> <num>
      V18 <num> <num> <num>
      
      -- Simple Structure Diagnostics ------------------------------------------------
      
      All items have a salient loading (|loading| >= <num>) and no cross-loading
      (|loading| >= <num>), all primary-loading gaps are at least <num>, and all
      factors have at least 3 salient indicators.
      
      -- Variances Accounted for -----------------------------------------------------
      
      No variance-accounted table available.
      
      -- Model Fit -------------------------------------------------------------------
      
      χ²(135) = <num>, p < <num>
      CFI: <num>
      TLI: <num>
      RMSEA [90% CI]: <num> [ <num>; <num>]
      SRMR: <num>
      AIC: <num>
      BIC: <num>
      ECVI: <num>
      
      -- Residual Diagnostics --------------------------------------------------------
      
      Residual cutoff: |r| > <num>
      Number of large residuals: 9
      Largest absolute residual: <num>
      
      Largest residuals:
      * V10 ~~ V12: <num>
      * V1 ~~ V6: <num>
      * V9 ~~ V10: <num>
      * V14 ~~ V17: <num>
      * V8 ~~ V10: <num>
      * V1 ~~ V4: <num>
      * V13 ~~ V17: <num>
      * V17 ~~ V18: <num>
      * V4 ~~ V5: <num>
      
      Inspect the residual matrix for details (e.g., with residuals()).

# the Heywood warning names the affected variables

    Code
      for (est in c("ML", "ULS")) {
        cat("--", est, "--\n")
        withCallingHandlers(efa_fit(R_bnd, 1, n_obs = 200, estimator = est),
        efa_heywood = function(w) cat(conditionMessage(w), "\n"), warning = function(
          w) invokeRestart("muffleWarning"))
      }
    Output
      -- ML --
      Heywood case detected for "item1": a communality of 1 or more, or an estimated uniqueness at its lower bound (0.005).
      i Interpret the affected loadings and uniquenesses with caution. 
      -- ULS --
      Heywood case detected for "item1": a communality of 1 or more, or an estimated uniqueness at its lower bound (0.005).
      i Interpret the affected loadings and uniquenesses with caution. 

# with a correlation matrix, the errors on se say which standard errors are possible

    Code
      se_error(estimator = "PAF", rotation = "oblimin", se = "information")
    Condition
      Error in `efa_fit()`:
      ! `se = "information"` is only available for `estimator = "ML"`.
      x You requested `estimator = "PAF"`.
      i With a correlation matrix, the only standard errors are `se = "information"`. They need `estimator = "ML"`, Pearson correlations, `n_obs`, and a rotation other than promax or simplimax. For all other standard errors, supply the raw data.
    Code
      se_error(estimator = "PAF", rotation = "oblimin", se = "sandwich")
    Condition
      Error in `efa_fit()`:
      ! `se = "sandwich"` needs raw data, not a correlation matrix.
      x The sandwich estimates the covariance of the correlations from the cases.
      i With a correlation matrix, the only standard errors are `se = "information"`. They need `estimator = "ML"`, Pearson correlations, `n_obs`, and a rotation other than promax or simplimax. For all other standard errors, supply the raw data.
    Code
      se_error(estimator = "ML", rotation = "promax", se = "information")
    Condition
      Error in `efa_fit()`:
      ! `se = "information"` is not available with `rotation = "promax"`.
      i With a correlation matrix, the only standard errors are `se = "information"`. They need `estimator = "ML"`, Pearson correlations, `n_obs`, and a rotation other than promax or simplimax. For all other standard errors, supply the raw data.
    Code
      se_error(estimator = "ML", rotation = "oblimin", se = "np-boot")
    Condition
      Error in `efa_fit()`:
      ! `se = "np-boot"` needs raw data, not a correlation matrix.
      x A correlation matrix has no cases to resample.
      i With a correlation matrix, the only standard errors are `se = "information"`. They need `estimator = "ML"`, Pearson correlations, `n_obs`, and a rotation other than promax or simplimax. For all other standard errors, supply the raw data.

