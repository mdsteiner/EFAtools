# empty categories are reported with a warning

    Code
      invisible(efa_simulate(n_obs = 3, cormat = R_vm[1, 1, drop = FALSE],
      categories = 5, seed = 1))
    Condition
      Warning:
      Variable "V1" did not fill every requested category.
      i Empty or near-empty categories destabilize the polychoric correlation and the factor analysis; increase `n_obs` or request fewer categories.

---

    Code
      invisible(efa_simulate(n_obs = 3, cormat = R_vm, categories = 5, n_datasets = 2,
        seed = 1))
    Condition
      Warning:
      2 of 2 datasets have an empty category. Variables with an empty category: "V1", "V2", "V3", "V4", "V5", and "V6".
      i Empty or near-empty categories destabilize the polychoric correlation and the factor analysis; increase `n_obs` or request fewer categories.

# model-error arguments are validated and gated

    Code
      efa_simulate(n_obs = 10, lambda = Lambda_me, phi = Phi_me, force_pd = TRUE,
        model_error = "TKL", target_rmsea = 0.05)
    Condition
      Error in `efa_simulate()`:
      ! `force_pd` only applies when `marginals` is "VM" or "empirical".
      x You set `force_pd = TRUE` with `marginals = "normal"`.
      i Model error does not use `force_pd`; remove it.

# print.efa_simulated summarises the object

    Code
      print(sim)
    Output
      -- Simulated data --------------------------------------------------------------
      
      100 cases by 18 variables (continuous).
      Marginals: normal.
      
      Model error: CB
        RMSEA: target <num>, achieved <num>
        CFI:   target --, achieved <num>

---

    Code
      print(rp)
    Output
      -- Simulated data --------------------------------------------------------------
      
      Population correlation matrix only (18 variables); no data drawn.
      Marginals: normal.
      
      Model error: none (exact population).

---

    Code
      print(ord)
    Output
      -- Simulated data --------------------------------------------------------------
      
      100 cases by 18 variables (ordinal, 4 categories).
      Marginals: normal.
      
      Model error: none (exact population).

---

    Code
      print(ord_mixed)
    Output
      -- Simulated data --------------------------------------------------------------
      
      2 datasets of 100 cases by 18 variables (ordinal, 2 to 4 categories).
      Marginals: normal.
      
      Model error: none (exact population).

