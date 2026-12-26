# one reversed variable of a group factor warns and is named

    Code
      cat(conditionMessage(warned[[1]]))
    Output
      The variables of a group factor are not all keyed in the same direction.
      x Group factor "F2": check "i8".
      i The coefficients describe the unit-weighted sum of the variables as supplied, in which the reversed variables cancel rather than add.
      i Reverse-code them, then compute the coefficients again (Flora, 2020).

# a solution of polychoric correlations describes the latent responses

    Code
      print(res)
    Output
      
      -- Reliability coefficients: sum of latent responses ---------------------------
      
               tot  alpha    H
      F1 (6) <num> <num> <num>
      
      tot = omega total, (n) = number of variables.
      
      These coefficients describe the continuous responses behind the ordinal
      answers. They are not the reliability of the sum of the item scores; for that,
      use `efa_item_analysis()` with the raw data.

# print output is stable

    Code
      print(efa_reliability(sl_mod, factor_map = fc))
    Output
      
      -- Reliability coefficients: sum of standardized scores ------------------------
      
               tot  hier   sub  alpha    H
      g (18) <num> <num> <num> <num> <num>
      F1 (6) <num> <num> <num> <num> <num>
      F2 (6) <num> <num> <num> <num> <num>
      F3 (6) <num> <num> <num> <num> <num>
      
      -- Common-variance indices -----------------------------------------------------
      
          ECV   PUC
      g <num> <num>
      
      tot = omega total, hier = omega hierarchical (general factor), sub = omega
      subscale (group factors), (n) = number of variables.

---

    Code
      print(efa_reliability(sl_mod, factor_map = fc, coefficients = c("omega_total",
        "alpha")))
    Output
      
      -- Reliability coefficients: sum of standardized scores ------------------------
      
               tot  alpha
      g (18) <num> <num>
      F1 (6) <num> <num>
      F2 (6) <num> <num>
      F3 (6) <num> <num>
      
      tot = omega total, (n) = number of variables.

---

    Code
      print(efa_reliability(efa_mod))
    Output
      
      -- Reliability coefficients: sum of standardized scores ------------------------
      
                   tot  alpha    H
      total (18) <num> <num>
      F1 (6) <num> <num> <num>
      F2 (6) <num> <num> <num>
      F3 (6) <num> <num> <num>
      
      tot = omega total, (n) = number of variables.

# the model error names the averaged matrix an efa_average object carries

    Code
      cat(conditionMessage(e))
    Output
      Invalid `model`.
      i Enter an `efa_fit()`, `efa_schmid_leiman()`, `psych::schmid()`, or <lavaan> solution, or a loading matrix.
      i From an <efa_average> object, use the averaged loading matrix in `$loadings$average`, with `$Phi$average` as `phi` and `$orig_R` as `cormat`.

# raw data give a note if the one-factor model of a scale fits poorly

    Code
      print(one)
    Output
      
      -- Reliability coefficients: sum of raw scores ---------------------------------
      
                   tot  alpha    H
      scale (12) <num> <num> <num>
      
      tot = omega total, (n) = number of variables.
      
      ! The model fits poorly, so omega can be wrong. Check if the scale has more
      than one factor, for example with efa_retain().
    Code
      print(two)
    Output
      
      -- Reliability coefficients: sum of raw scores ---------------------------------
      
                  tot  alpha    H
      risk (12) <num> <num> <num>
      grips (8) <num> <num> <num>
      
      tot = omega total, (n) = number of variables.
      
      ! The one-factor model fits poorly for risk, so omega can be wrong. Check if
      the scale has more than one factor, for example with efa_retain().
    Code
      print(efa_reliability(x, scales = scales, coefficients = "alpha"))
    Output
      
      -- Reliability coefficients: sum of raw scores ---------------------------------
      
                 alpha
      risk (12) <num>
      grips (8) <num>
      
      (n) = number of variables.

# b_boot with a factor solution names the function that gives intervals

    Code
      rel <- efa_reliability(fit, b_boot = 100)
    Condition
      Warning:
      `b_boot` is not used for this input.
      i `b_boot` needs raw data in a data frame.
      i For intervals of the scales of this solution, use `efa_item_analysis(fit, data, b_boot = ...)`.

---

    Code
      rel <- efa_reliability(bif, b_boot = 100)
    Condition
      Warning:
      `b_boot` is not used for this input.
      i `b_boot` needs raw data in a data frame.

