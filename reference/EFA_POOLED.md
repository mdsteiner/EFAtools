# Exploratory factor analysis on multiple data imputations

**\[superseded\]**

`EFA_POOLED()` has been superseded by
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
which is the recommended interface going forward. It remains available
and unchanged so existing code keeps working.

## Usage

``` r
EFA_POOLED(
  data_list,
  p = 0.05,
  target_method = c("first_target", "consensus"),
  align_unrotated = c("signed_tucker_congruence", "none", "procrustes"),
  fit_pool_method = c("D2"),
  consensus_args = list(),
  procrustes_args = list(),
  rmsea_ci_level = 0.9,
  rmsr_upper = TRUE,
  ...
)
```

## Arguments

- data_list:

  A list of two or more imputed datasets: data frames or matrices of raw
  data, or correlation matrices (see argument `x` of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)).
  Raw data must not contain missing values (also no SPSS user-missing
  values), except with `cor_method = "fiml"`. A `mids` object from mice
  gives its completed data sets.

- p:

  Numeric in (0, 1). One minus the confidence level of the pooled
  intervals.

- target_method, consensus_args, fit_pool_method, rmsea_ci_level,
  rmsr_upper:

  Kept for compatibility and ignored; see
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md).

- align_unrotated:

  How the unrotated solutions are aligned: `"signed_tucker_congruence"`
  (the default) matches them to the medoid imputation by factor order
  and sign, `"procrustes"` rotates them to the first imputation, and
  `"none"` does not align them. `"procrustes"` can be more accurate when
  the unrotated factors explain almost the same variance; `"none"` is
  correct only when all imputations give the same factor order and
  signs.

- procrustes_args:

  A list of
  [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md)
  controls for the alignment of the rotated solutions, for example
  `oblique_maxit`.

- ...:

  Additional arguments passed to
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  and from there to
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  in the flat form of the former interface (e.g. `method`, `rotation`,
  `type`, `max_iter`, or the extras of the selected rotation such as
  `gam`). Names that the former interface could not use are ignored.

## Value

The value of
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
normally a list of class `c("efa_mi", "EFA_POOLED", "efa", "EFA")`; see
there for the components.

## See also

[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
