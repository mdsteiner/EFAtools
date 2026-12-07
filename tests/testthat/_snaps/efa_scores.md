# classed conditions fire as expected

    Code
      efa_scores(efa_ob, GRiPS_raw)
    Condition
      Error in `efa_scores()`:
      ! `x` must be a correlation matrix or a data frame/matrix of raw data.
      x You supplied an <efa> object.
      i Give the data first and the model second: `efa_scores(data, f = fit)`.

# FIML fits give regression scores from the observed variables of a case

    Code
      print(fs)
    Output
      
      -- Factor scores (regression) --------------------------------------------------
      
      Scored 299 of 300 observations on 2 factors (see `$scores`).
      80 of them have missing values and were scored from the observed variables
      only.
      
      -- Score determinacy -----------------------------------------------------------
      
           rho  rho2  guttman
      F1 <num> <num> <num>
      F2 <num> <num> <num>

---

    Code
      print(fs1)
    Output
      
      -- Factor scores (regression) --------------------------------------------------
      
      Scored 299 of 300 observations on 2 factors (see `$scores`).
      1 of them has missing values and was scored from the observed variables only.
      
      -- Score determinacy -----------------------------------------------------------
      
           rho  rho2  guttman
      F1 <num> <num> <num>
      F2 <num> <num> <num>

# print and summary output are stable

    Code
      print(fs_grips)
    Output
      
      -- Factor scores (Bartlett) ----------------------------------------------------
      
      Scored 810 of 810 observations on 1 factor (see `$scores`).
      
      -- Score determinacy -----------------------------------------------------------
      
           rho  rho2  guttman
      F1 <num> <num> <num>

---

    Code
      print(fs_ob_cor)
    Output
      
      -- Factor scores (regression) --------------------------------------------------
      
      Weights and diagnostics only (correlation-matrix input; no scores).
      
      -- Score determinacy -----------------------------------------------------------
      
           rho  rho2  guttman
      F1 <num> <num> <num>
      F2 <num> <num> <num>
      F3 <num> <num> <num>

---

    Code
      print(summary(fs_ob_cor))
    Output
      
      -- Factor scores (regression) --------------------------------------------------
      
      Weights and diagnostics only (correlation-matrix input; no scores).
      
      -- Score determinacy -----------------------------------------------------------
      
           rho  rho2  guttman
      F1 <num> <num> <num>
      F2 <num> <num> <num>
      F3 <num> <num> <num>
      
      -- Factor weights --------------------------------------------------------------
      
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
      
      -- Score validity and univocality ----------------------------------------------
      
      Diagonal: validity (score-factor correlation). Off-diagonal: univocality.
      
           F1 F2 F3
      F1 <num> <num> <num>
      F2 <num> <num> <num>
      F3 <num> <num> <num>
      
      -- Score intercorrelations -----------------------------------------------------
      
            F1 F2 F3
      F1 <num> <num> <num>
      F2 <num> <num> <num>
      F3 <num> <num> <num>

# the f error names the averaged matrix an efa_average object carries

    Code
      cat(conditionMessage(e))
    Output
      `f` must be an <efa> object (from `efa_fit()`), a matrix, or an <efa_loadings> object.
      i From an <efa_average> object, use the averaged loading matrix in `$loadings$average`, with the averaged factor correlations in `$Phi$average` for an oblique solution.

