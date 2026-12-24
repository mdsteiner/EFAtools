# classed conditions fire as expected

    Code
      efa_scores(efa_ob, GRiPS_raw)
    Condition
      Error in `efa_scores()`:
      ! `x` must be a correlation matrix or a data frame/matrix of raw data.
      x You supplied an <efa> object.
      i Give the data first and the model second: `efa_scores(data, f = fit)`.

# a non-Pearson EFA on raw data warns, also with rho

    Code
      text(fits$spearman)
    Output
      The loadings of `f` come from "spearman" correlations, but the scores come from the standardized data.
      i The real determinacies and score correlations can differ from the reported ones.

---

    Code
      text(fits$poly)
    Output
      The loadings of `f` come from "poly" correlations, so the determinacies and score correlations refer to the latent responses behind the items.
      i The scores come from the observed answers and usually correlate less with the factor than the determinacy shows.

# a solution without stored moments uses the moments of x

    Code
      suppressMessages(efa_scores(x[1, ], f = L, rho = efa_grips$orig_R))
    Condition
      Error in `efa_scores()`:
      ! Model variables "fun", "friends", "enjoy", "hurt", "part", and 3 more cannot be scored from `x`.
      x They have fewer than two observed values, so their spread is undefined.
      i Correct the affected values, or drop them from the factor model.
      i To score a few new cases, give an `efa_fit()` solution from raw data in `f`: it keeps the means and standard deviations of its sample.

# only the model variables must be numeric, and the error names them

    Code
      efa_scores(as_ordered, f = efa_grips)
    Condition
      Error in `efa_scores()`:
      ! The model variables in `x` must be numeric or logical.
      x Not numeric: "friends" and "hurt".
      i Supply factors as the numeric codes that the fit used. If the data of the fit had the same factors with the same levels, `data.matrix(x)` gives these codes.

---

    Code
      efa_scores(as.matrix(extra), f = efa_grips)
    Condition
      Error in `efa_scores()`:
      ! The model variables in `x` must be numeric or logical.
      x Not numeric: "fun", "friends", "enjoy", "hurt", "part", and 3 more.
      i A matrix with one text column stores all columns as text. Supply a data frame.

---

    Code
      suppressWarnings(shifted <- efa_scores(x, f = fit_ord), classes = "efa_scores_cor_method")
    Condition
      Warning:
      Variables "fun", "friends", "enjoy", "hurt", "part", and 3 more have values in `x` that are lower or higher than all category codes in the data of the fit.
      ! If `x` has another coding than the data of the fit, the scores are wrong.
      i Ordered factors in the data of the fit were read as the codes 1, 2, and so on; `data.matrix()` gives these codes. See `f$item_moments` for the lowest and highest code.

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

