# Print and format a multigroup factor analysis

[`print()`](https://rdrr.io/r/base/print.html) shows an
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)
result as a report in sections: a header with the groups, the common
number of factors, the estimator, the rotation, and the alignment; the
matched Tucker congruences per group pair (with bootstrap confidence
intervals when a bootstrap was run); a per-pair summary of the loading
differences and the largest flagged cells; and, when
`invariance = TRUE`, the similarity verdicts.
[`format()`](https://rdrr.io/r/base/format.html) returns the same report
as a character vector; [`print()`](https://rdrr.io/r/base/print.html) is
`cat(format(x), sep = "\n")`. The lines follow the active console theme,
so they are plain when colours are disabled.
[`print()`](https://rdrr.io/r/base/print.html) does not draw a plot; use
[`plot.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_group.md).

## Usage

``` r
# S3 method for class 'efa_group'
print(x, digits = 3, ...)

# S3 method for class 'efa_group'
format(x, digits = 3, ...)
```

## Arguments

- x:

  An object of class `efa_group` (output from
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)).

- digits:

  Integer. The number of decimal places the reported values are rounded
  to. Default is 3.

- ...:

  Not used; for consistency with the generic.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns its argument `x`
invisibly. [`format()`](https://rdrr.io/r/base/format.html) returns a
character vector with the report lines.

## See also

Other factor analysis:
[`coef.efa()`](https://mdsteiner.github.io/EFAtools/reference/coef.efa.md),
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
[`plot.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_group.md)

## Examples

``` r
g <- rep(c("g1", "g2"), length.out = nrow(GRiPS_raw))
mg <- efa_group(GRiPS_raw, groups = g, n_factors = 1)
mg
#> ── Multigroup exploratory factor analysis ──────────────────────────────────────
#> 
#> 2 groups (g1, g2) · 1 factor · PAF extraction · unrotated
#> Aligned to a symmetric consensus target.
#> N: g1 = 405, g2 = 405
#> 
#> ── Factor congruence ───────────────────────────────────────────────────────────
#> 
#> Tucker's congruence between the aligned group loadings (matched factors):
#> 
#>            F1
#> g1 vs g2  .999
#> 
#> ── Loading differences ─────────────────────────────────────────────────────────
#> 
#> Absolute loading differences by group pair:
#> 
#>           mean   max  rmse  flagged
#> g1 vs g2  .025  .075  .033      0/8
#> 
#> No cell is flagged (|Δ| ≥ .1).

# format() returns the same lines as a character vector:
writeLines(format(mg))
#> ── Multigroup exploratory factor analysis ──────────────────────────────────────
#> 
#> 2 groups (g1, g2) · 1 factor · PAF extraction · unrotated
#> Aligned to a symmetric consensus target.
#> N: g1 = 405, g2 = 405
#> 
#> ── Factor congruence ───────────────────────────────────────────────────────────
#> 
#> Tucker's congruence between the aligned group loadings (matched factors):
#> 
#>            F1
#> g1 vs g2  .999
#> 
#> ── Loading differences ─────────────────────────────────────────────────────────
#> 
#> Absolute loading differences by group pair:
#> 
#>           mean   max  rmse  flagged
#> g1 vs g2  .025  .075  .033      0/8
#> 
#> No cell is flagged (|Δ| ≥ .1).
```
