# Print a loading matrix or convert it to a data frame

Print a loading matrix or convert it to a data frame

## Usage

``` r
# S3 method for class 'efa_loadings'
print(x, ...)

# S3 method for class 'efa_loadings'
format(
  x,
  cutoff = 0.3,
  digits = 3,
  max_name_length = NULL,
  h2 = NULL,
  color = TRUE,
  name_style = c("truncate", "abbreviate", "full"),
  max_factor_name_length = NULL,
  max_factors_per_block = NULL,
  sort_loadings = c("none", "primary", "clustered"),
  legend = FALSE,
  heywood = NULL,
  ...
)

# S3 method for class 'efa_loadings'
as.data.frame(x, ...)
```

## Arguments

- x:

  a loading matrix of class `efa_loadings` (or the legacy `LOADINGS`).

- ...:

  additional arguments passed to print or format, or to the matrix
  method of
  [`base::as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)

- cutoff:

  numeric. The value at or above which loadings are emphasized; default
  is .3. The emphasis is a console style: in plain output (for example,
  R Markdown or a log file), all loadings look the same.

- digits:

  numeric. Passed to `round`. Number of digits to round the loadings to
  (default is 3).

- max_name_length:

  numeric or `NULL`. The maximum length of the variable names to
  display. If `NULL` (default), a third of the console width, but at
  least 10 characters. Everything beyond this will be cut from the right
  unless `name_style = "abbreviate"` or `name_style = "full"` is used.
  Cutting never leaves two variables sharing a row label: if it would
  (as for items with a long common prefix), the names are abbreviated
  instead, and numbered if needed.

- h2:

  numeric. Vector of communalities to print. If named and `x` has row
  names, names are used to align communalities to rows.

- color:

  logical. Whether to apply console styling using cli. Default is
  `TRUE`.

- name_style:

  character. How to shorten variable names longer than
  `max_name_length`. `"truncate"` cuts names from the right,
  `"abbreviate"` uses
  [`base::abbreviate()`](https://rdrr.io/r/base/abbreviate.html), and
  `"full"` prints full names.

- max_factor_name_length:

  numeric or `NULL`. Optional maximum length of factor names. If `NULL`,
  factor names are not shortened.

- max_factors_per_block:

  numeric or `NULL`. Maximum number of factor columns to print per
  block. If `NULL`, the number is chosen from the console width.

- sort_loadings:

  character. Optional row sorting. `"none"` preserves the input order,
  `"primary"` groups rows by the factor with the largest absolute
  loading, and `"clustered"` additionally sorts within each factor by
  the size of the primary loading.

- legend:

  logical. Whether to append a short explanation of the styling. Default
  is `FALSE` for standalone loading matrices. The legend is only printed
  when the styling it describes is actually rendered (`color = TRUE` and
  a colour-capable console); in plain output it is omitted and this
  argument has no effect.

- heywood:

  numeric or character vector, or `NULL` (default). The rows of `x` with
  a Heywood case, as positions before sorting or as row names, for
  example the `heywood` element of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).
  Their `h2` and `u2` are red, also when `h2` is below 1. It has no
  effect without `h2`.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns its argument `x`
invisibly; it is `cat(format(x, ...), sep = "\n")` followed by a blank
line for console spacing.
[`format()`](https://rdrr.io/r/base/format.html) returns a character
vector with the table lines (styled to the active console theme; plain
when colours are disabled).
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns a
data frame with the variables in the rows and the factors in the
columns.

## Details

The method prints a loading matrix in a compact, console-oriented table.
Loadings with absolute value greater than or equal to `cutoff` are
emphasized, smaller loadings are de-emphasized, and Heywood-relevant
communality/ uniqueness values are marked when `h2` is supplied. Long
variable names can be truncated, abbreviated, or printed in full. If the
matrix has many factor columns, the table is split into column blocks so
that the output remains readable in narrower consoles.

If `h2` is named and `x` has row names, `h2` is matched to the row names
of `x` before any optional row sorting is applied. If `x` has no row
names, a named `h2` vector is used in the supplied order.

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives one
column per factor, for example to export the loadings.

## Examples

``` r
EFAtools_PAF <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                        estimator = "PAF", rotation = "promax")
EFAtools_PAF
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>        F1     F2     F3    h2    u2
#> V1   -.048   .035   .613  .367  .633
#> V2   -.001   .067   .482  .277  .723
#> V3    .060   .056   .453  .283  .717
#> V4    .101  -.009   .551  .378  .622
#> V5    .157  -.018   .438  .293  .707
#> V6   -.072  -.049   .704  .399  .601
#> V7    .001   .533   .093  .357  .643
#> V8   -.016   .581   .030  .349  .651
#> V9    .038   .550  -.001  .330  .670
#> V10  -.021   .674  -.071  .383  .617
#> V11   .015   .356   .232  .297  .703
#> V12   .020   .651  -.010  .432  .568
#> V13   .614   .086  -.067  .394  .606
#> V14   .548  -.068   .088  .322  .678
#> V15   .561   .128  -.070  .363  .637
#> V16   .555  -.050   .091  .344  .656
#> V17   .664  -.037  -.027  .390  .610
#> V18   .555   .004   .050  .350  .650
#> 
#> Legend:
#>   bold = |loading| >= .300
#>   grey = below cutoff
#>   red h2/u2 = Heywood-relevant value
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .617  1.000
#> F3   .648   .632  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.199  2.074  2.034
#> Prop Tot Var        .122   .115   .113
#> Cum Prop Tot Var    .122   .237   .350
#> Prop Comm Var       .349   .329   .323
#> Cum Prop Comm Var   .349   .677  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(102) = 123.92, p = .069
#> CFI: .99
#> TLI: .98
#> RMSEA [90% CI]: .02 [.00; .03]
#> SRMR: .02

# format() returns the same lines as a character vector:
writeLines(format(EFAtools_PAF$rot_loadings))
#>        F1     F2     F3
#> V1   -.048   .035   .613
#> V2   -.001   .067   .482
#> V3    .060   .056   .453
#> V4    .101  -.009   .551
#> V5    .157  -.018   .438
#> V6   -.072  -.049   .704
#> V7    .001   .533   .093
#> V8   -.016   .581   .030
#> V9    .038   .550  -.001
#> V10  -.021   .674  -.071
#> V11   .015   .356   .232
#> V12   .020   .651  -.010
#> V13   .614   .086  -.067
#> V14   .548  -.068   .088
#> V15   .561   .128  -.070
#> V16   .555  -.050   .091
#> V17   .664  -.037  -.027
#> V18   .555   .004   .050

# A data frame with one column per factor:
as.data.frame(EFAtools_PAF$rot_loadings)
#>               F1           F2            F3
#> V1  -0.048099575  0.035448450  0.6133730475
#> V2  -0.001144701  0.067056268  0.4821717268
#> V3   0.059775733  0.055601168  0.4529250638
#> V4   0.100851124 -0.008535263  0.5506130615
#> V5   0.157356658 -0.018228309  0.4380757106
#> V6  -0.072399734 -0.048607775  0.7044958319
#> V7   0.001375067  0.533031997  0.0930225390
#> V8  -0.015826864  0.580833590  0.0303626338
#> V9   0.038316479  0.550417936 -0.0006500673
#> V10 -0.021497164  0.674053417 -0.0710931017
#> V11  0.014739856  0.356234999  0.2322413547
#> V12  0.020193426  0.651193118 -0.0103115608
#> V13  0.614372160  0.086405983 -0.0667277282
#> V14  0.548058687 -0.067610770  0.0878116091
#> V15  0.560942719  0.128411881 -0.0700462030
#> V16  0.554611499 -0.050310084  0.0909385319
#> V17  0.663804280 -0.037264088 -0.0272717039
#> V18  0.554987126  0.004479157  0.0496054289
```
