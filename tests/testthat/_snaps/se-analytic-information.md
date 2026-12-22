# a refused information request names a supported route

    Code
      efa_fit(x, 2, estimator = "ML", se = "information", cor_method = "spearman")
    Condition
      Error in `efa_fit()`:
      ! `se = "information"` requires `cor_method = "pearson"` or "fiml".
      x You requested `cor_method = "spearman"`.
      i The expected information assumes the normal-theory sampling behaviour of Pearson correlations.
      i Use `se = "np-boot"` instead.

---

    Code
      efa_fit(stats::cor(x, method = "kendall"), 2, n_obs = 300, estimator = "ML",
      se = "information", cor_method = "kendall")
    Condition
      Error in `efa_fit()`:
      ! `se = "information"` requires `cor_method = "pearson"` or "fiml".
      x You requested `cor_method = "kendall"`.
      i The expected information assumes the normal-theory sampling behaviour of Pearson correlations.
      i Supply the raw data and use `se = "np-boot"`.

---

    Code
      efa_fit(x, 2, estimator = "MINRES", se = "information")
    Condition
      Error in `efa_fit()`:
      ! `se = "information"` is only available for `estimator = "ML"`.
      x You requested `estimator = "MINRES"`.
      i Use `se = "np-boot"` instead.

