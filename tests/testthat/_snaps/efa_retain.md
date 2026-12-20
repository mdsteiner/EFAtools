# an argument name in the wrong case is refused

    Code
      efa_retain(test_models$baseline$cormat, criteria = "MAP", alpha_cd = 0.2,
      n_pop = 10)
    Condition
      Error in `efa_retain()`:
      ! `alpha_cd` and `n_pop` are not arguments of `efa_retain()` or `efa_fit()`.
      i Did you mean `alpha_CD` and `N_pop`?
      i Check for a misspelled argument name.

