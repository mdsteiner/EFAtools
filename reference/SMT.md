# Sequential model tests

**\[superseded\]**

`SMT()` has been superseded by
[`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md),
which is the recommended interface going forward. It remains available
and unchanged so existing code keeps working.

## Usage

``` r
SMT(
  x,
  N = NA,
  use = c("pairwise.complete.obs", "all.obs", "complete.obs", "everything",
    "na.or.complete"),
  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra")
)
```

## Arguments

- x:

  data.frame or matrix. Raw data or a correlation matrix.

- N:

  numeric. The number of observations; passed to
  [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md)
  as `n_obs`.

- use:

  character. Passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) for raw data.
  Default is `"pairwise.complete.obs"`.

- cor_method:

  character. One of `"pearson"`, `"spearman"`, or `"kendall"`, passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). Default is
  `"pearson"`. `"poly"` and `"tetra"` are not supported because the
  sequential model test rests on a normal-theory chi-square test that is
  not valid for polychoric / tetrachoric correlations. With `"kendall"`,
  the tests can suggest too few factors and give a warning: the
  chi-square holds for Pearson correlations, but Kendall's tau is closer
  to 0 and varies less from sample to sample.

## Value

An object of class `efa_retention`, identical to the value of
[`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md);
see there for the components.

## See also

[`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md)
