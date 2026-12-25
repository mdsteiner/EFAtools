# Print and format an efa_compare object

[`print()`](https://rdrr.io/r/base/print.html) shows a summarised output
of the
[`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
function: the mean (with its range), median, and root mean squared
distance (RMSE) of the differences, the number of decimals to which all
numbers agree, the minimum number of decimals provided, and (for
matrices) the number of differing indicator-to-factor correspondences,
followed (optionally) by the table of elementwise differences.
[`format()`](https://rdrr.io/r/base/format.html) assembles the same
report and returns it as a character vector;
[`print()`](https://rdrr.io/r/base/print.html) is
`cat(format(x), sep = "\n")`.

## Usage

``` r
# S3 method for class 'efa_compare'
print(x, ...)

# S3 method for class 'efa_compare'
format(
  x,
  digits = NULL,
  m_red = NULL,
  range_red = NULL,
  round_red = NULL,
  print_diff = NULL,
  ...
)
```

## Arguments

- x:

  An object of class `efa_compare` (output from
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)).

- ...:

  Passed from [`print()`](https://rdrr.io/r/base/print.html) to
  [`format()`](https://rdrr.io/r/base/format.html); not otherwise used.

- digits, m_red, range_red, round_red, print_diff:

  Display controls, documented in
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md).
  Each defaults to `NULL`, meaning the value
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
  recorded in `x$settings` is used; supplying one overrides it for this
  call only, so the comparison need not be recomputed to change the
  printed report.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns its argument `x`
invisibly. [`format()`](https://rdrr.io/r/base/format.html) returns a
character vector with the report lines.

## Details

The line reporting the minimum number of decimals provided is shown only
when it carries information: two ordinary double matrices carry the full
double precision, for which the count is uninformative and the line is
omitted.

The summary statistics are absolute differences, so they carry no
direction. The elementwise differences are signed, and the table is
headed by the direction of the subtraction, named with the `x_labels`
recorded by
[`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
(`"x"` and `"y"` by default): a negative cell means the first solution
is the lower of the two there.

## Examples

``` r
# A type SPSS EFA to mimick the SPSS implementation
EFA_SPSS <- efa_fit(IDS2_R, n_factors = 3, n_obs = 1991, rotation = "promax",
                    estimate_control = estimate_control(type = "SPSS"),
                    rotate_control = rotate_control(type = "SPSS"))

# A type psych EFA to mimick the psych::fa() implementation
EFA_psych <- efa_fit(IDS2_R, n_factors = 3, n_obs = 1991, rotation = "promax",
                     estimate_control = estimate_control(type = "psych"),
                     rotate_control = rotate_control(type = "psych"))

# compare the two
comp <- efa_compare(EFA_SPSS$rot_loadings, EFA_psych$rot_loadings,
                    x_labels = c("SPSS", "psych"))
comp
#> 
#> ── Summary statistics ──────────────────────────────────────────────────────────
#> 
#> Mean [min, max] absolute difference:  .0329 [ .0050,  .1043]
#> Median absolute difference:  .0191
#> Root mean squared distance (RMSE):  .0442
#> Max decimals where all numbers agree in absolute value: 0
#> Differing indicator-to-factor correspondences: 0 (highest loading),
#>   0 (all |loadings| >= 0.3)
#> 
#> ── Elementwise differences ─────────────────────────────────────────────────────
#> 
#> Differences: SPSS - psych.
#> 
#>        F1      F2      F3
#> GS   -.0273   .0357  .0122
#> PL   -.0199   .0260  .0094
#> TC   -.0754   .0843  .0126
#> CB   -.0941   .1043  .0132
#> NL    .0165  -.0337  .0128
#> NLM   .0242  -.0402  .0107
#> GF   -.0142   .0190  .0098
#> RGF  -.0186   .0245  .0113
#> CM   -.0230   .0325  .0126
#> EP   -.0050   .0129  .0109
#> CA    .0893  -.0769  .0107
#> OP    .0952  -.0838  .0109
#> RS    .0673  -.0545  .0106
#> DP    .0191  -.0093  .0077

# format() returns the same lines as a character vector:
writeLines(format(comp))
#> 
#> ── Summary statistics ──────────────────────────────────────────────────────────
#> 
#> Mean [min, max] absolute difference:  .0329 [ .0050,  .1043]
#> Median absolute difference:  .0191
#> Root mean squared distance (RMSE):  .0442
#> Max decimals where all numbers agree in absolute value: 0
#> Differing indicator-to-factor correspondences: 0 (highest loading),
#>   0 (all |loadings| >= 0.3)
#> 
#> ── Elementwise differences ─────────────────────────────────────────────────────
#> 
#> Differences: SPSS - psych.
#> 
#>        F1      F2      F3
#> GS   -.0273   .0357  .0122
#> PL   -.0199   .0260  .0094
#> TC   -.0754   .0843  .0126
#> CB   -.0941   .1043  .0132
#> NL    .0165  -.0337  .0128
#> NLM   .0242  -.0402  .0107
#> GF   -.0142   .0190  .0098
#> RGF  -.0186   .0245  .0113
#> CM   -.0230   .0325  .0126
#> EP   -.0050   .0129  .0109
#> CA    .0893  -.0769  .0107
#> OP    .0952  -.0838  .0109
#> RS    .0673  -.0545  .0106
#> DP    .0191  -.0093  .0077

# the display settings can be changed without recomputing the comparison:
print(comp, digits = 2, print_diff = FALSE)
#> 
#> ── Summary statistics ──────────────────────────────────────────────────────────
#> 
#> Mean [min, max] absolute difference:  .03 [ .00,  .10]
#> Median absolute difference:  .02
#> Root mean squared distance (RMSE):  .04
#> Max decimals where all numbers agree in absolute value: 0
#> Differing indicator-to-factor correspondences: 0 (highest loading),
#>   0 (all |loadings| >= 0.3)
```
