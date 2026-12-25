# Plot a multigroup factor analysis

Two views of an
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)
result, selected by `type`:

## Usage

``` r
# S3 method for class 'efa_group'
plot(x, type = c("congruence", "differences"), ...)
```

## Arguments

- x:

  An object of class `efa_group` (output from
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)).

- type:

  character. Which plot to draw: `"congruence"` (per-factor congruence
  with confidence intervals) or `"differences"` (a per-item
  loading-difference heatmap).

- ...:

  Not used; for consistency with the generic.

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

- `"congruence"` (the default) plots the matched Tucker congruence of
  each factor between every group pair, with a bootstrap confidence
  interval when one was computed (`b_boot > 0`). The Lorenzo-Seva and
  ten Berge (2006) reference bands (`.95` "equal", `.85` "fair") are
  drawn so a factor's cross-group similarity can be read against them at
  a glance.

- `"differences"` draws a heatmap of the signed cross-group loading
  differences (first group minus second group; item by factor, one panel
  per group pair). The flagged cells (see
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md))
  are outlined.

## References

Lorenzo-Seva, U., and ten Berge, J. M. F. (2006). Tucker's congruence
coefficient as a meaningful index of factor similarity. *Methodology*,
2, 57-64. doi: 10.1027/1614-2241.2.2.57

## See also

Other factor analysis:
[`coef.efa()`](https://mdsteiner.github.io/EFAtools/reference/coef.efa.md),
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
[`print.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_group.md)

## Examples

``` r
g <- rep(c("g1", "g2"), length.out = nrow(GRiPS_raw))
mg <- efa_group(GRiPS_raw, groups = g, n_factors = 1)

# Per-factor congruence against the Lorenzo-Seva & ten Berge bands
plot(mg)


# Per-item cross-group loading-difference heatmap
plot(mg, type = "differences")
```
