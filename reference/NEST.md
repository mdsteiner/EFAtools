# Next eigenvalue sufficiency test

**\[superseded\]**

`NEST()` has been superseded by
[`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
which is the recommended interface going forward. It remains available
and unchanged so existing code keeps working.

## Usage

``` r
NEST(
  x,
  N = NA,
  alpha = 0.05,
  use = c("pairwise.complete.obs", "all.obs", "complete.obs", "everything",
    "na.or.complete"),
  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
  n_datasets = 1000,
  ...
)
```

## Arguments

- x:

  data.frame or matrix. Raw data or a correlation matrix.

- N:

  numeric. The number of observations; passed to
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md)
  as `n_obs`.

- alpha:

  numeric. The alpha level to use (i.e., 1-alpha percentile of
  eigenvalues is used for reference values).

- use:

  character. Passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) for raw data.
  Default is `"pairwise.complete.obs"`.

- cor_method:

  character. One of `"pearson"`, `"spearman"`, or `"kendall"`, passed to
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html). Default is
  `"pearson"`. `"poly"` and `"tetra"` are not supported because NEST
  compares the data against simulated continuous reference data. With
  `"kendall"`, NEST can suggest too few factors and gives a warning: the
  reference eigenvalues hold for Pearson correlations, but Kendall's tau
  is closer to 0 and varies less from sample to sample.

- n_datasets:

  numeric. The number of reference correlation matrices to simulate.
  Default is 1000.

- ...:

  Further arguments passed on to the
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  fits. For example, `estimator`, to change the estimator (PAF is
  default), or one of the estimation tuning knobs (`type`, `init_comm`,
  `criterion`, `criterion_type`, `max_iter`, `abs_eigen`,
  `start_method`), which are repacked into an
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  object so that they tune the fits exactly as they always did.

## Value

An object of class `efa_retention`, identical to the value of
[`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md);
see there for the components.

## See also

[`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md)
