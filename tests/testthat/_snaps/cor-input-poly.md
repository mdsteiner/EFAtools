# the degenerate-variance warning reads correctly for one and for several pairs

    Code
      cat(degenerate_msg(c(`v1-v2` = 0.01, `v1-v3` = -1)))
    Output
      The polychoric asymptotic covariance is unavailable for variable pair "v1-v3".
      x This pair was either estimated with a continuity correction for a response combination that never occurs -- which repairs the correlation but leaves it without a variance -- or is not identified well enough to have a usable one (e.g. a perfectly ordered or near-empty response table).
      i Any robust/sandwich standard error involving it is withheld. A DWLS fit refuses the data outright when the variance is missing or non-positive, and down-weights it out of the solution when it is merely far too large.
      i Fitting with `estimator = "ULS"` avoids the weights entirely; collapsing rare response categories in the variables involved resolves the under-identified cases.

---

    Code
      cat(degenerate_msg(c(`v1-v2` = NA_real_, `v1-v3` = -1)))
    Output
      The polychoric asymptotic covariance is unavailable for variable pairs "v1-v2" and "v1-v3".
      x These pairs were either estimated with a continuity correction for a response combination that never occurs -- which repairs the correlation but leaves it without a variance -- or are not identified well enough to have a usable one (e.g. a perfectly ordered or near-empty response table).
      i Any robust/sandwich standard error involving them is withheld. A DWLS fit refuses the data outright when the variance is missing or non-positive, and down-weights them out of the solution when it is merely far too large.
      i Fitting with `estimator = "ULS"` avoids the weights entirely; collapsing rare response categories in the variables involved resolves the under-identified cases.

# the print says why the chi-square is missing

    Code
      fit_section(quiet(efa_fit(.chi_items, n_factors = 1, cor_method = "poly")))
    Output
      -- Model Fit -------------------------------------------------------------------
      
      SRMR: <num>
      df: 9
      
      Note: The normal-theory chi-square is not valid for polychoric, tetrachoric,
      and Kendall correlations, so the chi-square test and the fit indices derived
      from it (CFI, TLI, RMSEA, AIC, BIC, ECVI) are not available.
    Code
      fit_section(quiet(efa_average(.chi_items, n_factors = 1, estimator = c("PAF",
        "ULS"), rotation = "none", type = "EFAtools", cor_method = "kendall",
      show_progress = FALSE)))
    Output
      == Model Fit ===================================================================
      
      Each value is the mean of the fit indices of the solutions, not the fit of the
      averaged loadings.
      The normal-theory chi-square is not valid for polychoric, tetrachoric, and
      Kendall correlations, so the chi-square test and the fit indices derived from
      it (CFI, TLI, RMSEA, AIC, BIC, ECVI) are not available.
      
             M (SD) [Min; Max]
      CAF: <num> ( <num>) [ <num>; <num>]
      RMSR: <num> ( <num>) [ <num>; <num>]
      SRMR: <num> ( <num>) [ <num>; <num>]
      df:   9
    Code
      x <- efa_fit(.chi_items, n_factors = 1, cor_method = "poly")
    Condition
      Warning:
      The normal-theory chi-square is not valid for polychoric, tetrachoric, and Kendall correlations, so the chi-square test and the fit indices derived from it (CFI, TLI, RMSEA, AIC, BIC, ECVI) are not available.
      i The residual summaries (CAF, RMSR, SRMR) and the degrees of freedom are still present in the returned object.
      i For a valid test, use `estimator = "DWLS"`, or `se = "sandwich"` with "ML" or "ULS", in `efa_fit()` or `efa_mi()`.
    Code
      x <- efa_fit(.chi_items, n_factors = 1, cor_method = "kendall")
    Condition
      Warning:
      The normal-theory chi-square is not valid for polychoric, tetrachoric, and Kendall correlations, so the chi-square test and the fit indices derived from it (CFI, TLI, RMSEA, AIC, BIC, ECVI) are not available.
      i The residual summaries (CAF, RMSR, SRMR) and the degrees of freedom are still present in the returned object.
      i For a chi-square test, use `cor_method = "spearman"` or "pearson".

