# print output is stable

    Code
      print(efa_def, plot = FALSE)
    Output
      
      Averaging method: mean. Varied settings: init_comm, criterion_type, k_promax,
      p_type, and varimax_type.
      
      All 72 EFAs were averaged. Admissible (at least two salient loadings on each
      factor): <n>.
      
      == Indicator-to-Factor Correspondences =========================================
      
      All averaged solutions have the same salient loadings (absolute value of at
      least <num>).
      
      == Loadings ====================================================================
      
      -- Mean ------------------------------------------------------------------------
      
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
      
      -- Range (max − min) -----------------------------------------------------------
      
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
      
      == Factor Intercorrelations from Oblique Solutions =============================
      
      -- Mean ------------------------------------------------------------------------
      
            F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      -- Range (max − min) -----------------------------------------------------------
      
           F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      == Variances Accounted for =====================================================
      
      -- Mean ------------------------------------------------------------------------
      
                       F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      -- Range (max − min) -----------------------------------------------------------
      
                      F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      == Model Fit ===================================================================
      
      Each value is the mean of the fit indices of the solutions, not the fit of the
      averaged loadings.
      
             M (SD) [Min; Max]
      χ²: <num> ( <num>) [ <num>; <num>]
      df: 102
      p: <num> ( <num>) [ <num>; <num>]
      CFI: <num> ( <num>) [ <num>; <num>]
      TLI: <num> ( <num>) [ <num>; <num>]
      RMSEA: <num> ( <num>) [ <num>; <num>]
      AIC: <num> ( <num>) [ <num>; <num>]
      BIC: <num> ( <num>) [ <num>; <num>]
      ECVI: <num> ( <num>) [ <num>; <num>]
      CAF: <num> ( <num>) [ <num>; <num>]
      RMSR: <num> ( <num>) [ <num>; <num>]
      SRMR: <num> ( <num>) [ <num>; <num>]

---

    Code
      print(efa_all_none, stat = c("average", "sd", "min", "max"), plot = FALSE)
    Output
      
      Averaging method: mean. Varied settings: estimator, init_comm, criterion_type,
      abs_eigen, max_iter, and start_method.
      
      All 12 EFAs were averaged. Admissible (at least two salient loadings on each
      factor): <n>.
      
      == Indicator-to-Factor Correspondences =========================================
      
      All averaged solutions have the same salient loadings (absolute value of at
      least <num>).
      
      == Loadings ====================================================================
      
      -- Mean ------------------------------------------------------------------------
      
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
      
      -- Standard Deviation ----------------------------------------------------------
      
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
      
      -- Minimum ---------------------------------------------------------------------
      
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
      
      -- Maximum ---------------------------------------------------------------------
      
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
      
      == Variances Accounted for =====================================================
      
      -- Mean ------------------------------------------------------------------------
      
                       F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      -- Standard Deviation ----------------------------------------------------------
      
                      F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      -- Minimum ---------------------------------------------------------------------
      
                       F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      -- Maximum ---------------------------------------------------------------------
      
                       F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      == Model Fit ===================================================================
      
      Each value is the mean of the fit indices of the solutions, not the fit of the
      averaged loadings.
      
             M (SD) [Min; Max]
      χ²: <num> ( <num>) [ <num>; <num>]
      df: 102
      p: <num> ( <num>) [ <num>; <num>]
      CFI: <num> ( <num>) [ <num>; <num>]
      TLI: <num> ( <num>) [ <num>; <num>]
      RMSEA: <num> ( <num>) [ <num>; <num>]
      AIC: <num> ( <num>) [ <num>; <num>]
      BIC: <num> ( <num>) [ <num>; <num>]
      ECVI: <num> ( <num>) [ <num>; <num>]
      CAF: <num> ( <num>) [ <num>; <num>]
      RMSR: <num> ( <num>) [ <num>; <num>]
      SRMR: <num> ( <num>) [ <num>; <num>]

---

    Code
      print(efa_all_md, plot = FALSE)
    Output
      
      Averaging method: median. Varied settings: estimator, init_comm,
      criterion_type, abs_eigen, max_iter, start_method, rotation, k_promax,
      normalize, p_type, and varimax_type.
      
      All 181 EFAs were averaged. Admissible (at least two salient loadings on each
      factor): <n>.
      
      == Indicator-to-Factor Correspondences =========================================
      
      The proportion of solutions in which each loading is salient (absolute value of
      at least <num>).
      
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
      
      == Loadings ====================================================================
      
      -- Median ----------------------------------------------------------------------
      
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
      
      -- Range (max − min) -----------------------------------------------------------
      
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
      
      == Factor Intercorrelations from Oblique Solutions =============================
      
      -- Median ----------------------------------------------------------------------
      
            F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      -- Range (max − min) -----------------------------------------------------------
      
           F1 F2 F3
      F1 <num>
      F2 <num> <num>
      F3 <num> <num> <num>
      
      == Variances Accounted for =====================================================
      
      -- Median ----------------------------------------------------------------------
      
                       F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      -- Range (max − min) -----------------------------------------------------------
      
                      F1 F2 F3
      SS loadings <num> <num> <num>
      Prop Tot Var <num> <num> <num>
      Prop Comm Var <num> <num> <num>
      
      == Model Fit ===================================================================
      
      Each value is the median of the fit indices of the solutions, not the fit of
      the averaged loadings.
      
             Md (SD) [Min; Max]
      χ²: <num> ( <num>) [ <num>; <num>]
      df: 102
      p: <num> ( <num>) [ <num>; <num>]
      CFI: <num> ( <num>) [ <num>; <num>]
      TLI: <num> ( <num>) [ <num>; <num>]
      RMSEA: <num> ( <num>) [ <num>; <num>]
      AIC: <num> ( <num>) [ <num>; <num>]
      BIC: <num> ( <num>) [ <num>; <num>]
      ECVI: <num> ( <num>) [ <num>; <num>]
      CAF: <num> ( <num>) [ <num>; <num>]
      RMSR: <num> ( <num>) [ <num>; <num>]
      SRMR: <num> ( <num>) [ <num>; <num>]

