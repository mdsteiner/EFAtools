# Print, format, and summarize an item analysis

[`print()`](https://rdrr.io/r/base/print.html) shows the reliability,
the model fit, and the item table of each scale (see
[`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md)).
[`summary()`](https://rdrr.io/r/base/summary.html) adds the chi-square
test, the largest residual correlation, the standardized alpha, and for
each item the number of values and the share of missing values.
[`format()`](https://rdrr.io/r/base/format.html) returns the same lines
as a character vector.

## Usage

``` r
# S3 method for class 'efa_item_analysis'
print(x, digits = 2, ...)

# S3 method for class 'efa_item_analysis'
format(x, digits = 2, ...)

# S3 method for class 'efa_item_analysis'
summary(object, ...)

# S3 method for class 'summary.efa_item_analysis'
print(x, digits = 2, ...)

# S3 method for class 'summary.efa_item_analysis'
format(x, digits = 2, ...)
```

## Arguments

- x:

  An `efa_item_analysis` object (a `summary.efa_item_analysis` object
  for the methods of the summary).

- digits:

  Integer. The number of decimal places. Default is 2. Omega, alpha, and
  their values if an item is deleted get one more decimal place, so that
  small differences show.

- ...:

  Not used; for consistency with the generic.

- object:

  An object of class `efa_item_analysis`.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns its argument `x`
invisibly. [`format()`](https://rdrr.io/r/base/format.html) returns a
character vector with the report lines.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.efa_item_analysis`, which prints the full report.

## See also

Other reliability coefficients:
[`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md),
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md),
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
[`print.efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_reliability.md)

## Examples

``` r
set.seed(1)
f <- rnorm(200)
items <- sapply(c(.8, .7, .6, .5), function(l) round(3 + l * f + rnorm(200, sd = .7)))
colnames(items) <- paste0("i", 1:4)
ia <- efa_item_analysis(items)
ia
#> 
#> ── Item analysis ───────────────────────────────────────────────────────────────
#> 
#> 4 items, N = 200. No missing values.
#> One-factor model (ML): CFI 1.00, RMSEA .00, SRMR .01.
#> 
#> Reliability of the sum of raw scores: omega .714, alpha .708
#> 
#>     mean   sd   loading  item-rest  omega_del  alpha_del
#> i1  3.08  1.04      .72        .56       .605       .601
#> i2  2.96  1.04      .63        .51       .648       .637
#> i3  2.90  1.01      .57        .47       .673       .660
#> i4  3.02  0.90      .54        .44       .678       .676
#> 
#> omega_del, alpha_del: omega and alpha of the scale without the item.
summary(ia)
#> 
#> ── Item analysis ───────────────────────────────────────────────────────────────
#> 
#> 4 items, N = 200. No missing values.
#> One-factor model (ML): CFI 1.00, RMSEA .00, SRMR .01.
#> Chi-square = 0.33, df = 2, p = .848; TLI 1.04.
#> Largest residual correlation: -.02 (i2, i4).
#> 
#> Reliability of the sum of raw scores: omega .714, alpha .708
#> Alpha of the sum of standardized scores: .707
#> 
#>      n   mean   sd   loading  item-rest  omega_del  alpha_del
#> i1  200  3.08  1.04      .72        .56       .605       .601
#> i2  200  2.96  1.04      .63        .51       .648       .637
#> i3  200  2.90  1.01      .57        .47       .673       .660
#> i4  200  3.02  0.90      .54        .44       .678       .676
#> 
#> item-rest: the correlation of the item with the sum of the other items.
#> omega_del, alpha_del: omega and alpha of the scale without the item.
```
