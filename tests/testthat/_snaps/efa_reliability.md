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
      
      tot = omega total, hier = omega hierarchical, sub = omega subscale, (n) =
      number of variables.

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

