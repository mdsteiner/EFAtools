# Print and summarise an efa object

[`print()`](https://rdrr.io/r/base/print.html) shows a concise overview
of an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
or
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
solution: a model header, the loading matrix (with the factor
intercorrelations for oblique solutions), the variances accounted for,
and the main fit indices (chi-square, CFI, TLI, RMSEA, and SRMR).
[`summary()`](https://rdrr.io/r/base/summary.html) returns a
`summary.efa` object whose print method adds the full diagnostics: model
and simple-structure diagnostics, confidence-interval tables, the
structure matrix, the information criteria (AIC, BIC, and ECVI),
multiple-imputation uncertainty (for pooled objects), and residual
diagnostics. With `se = "np-boot"`, CFI and TLI also show their
bootstrap interval where it is available (see *Standard errors* in
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)).
[`format()`](https://rdrr.io/r/base/format.html) assembles the same
report and returns it as a character vector;
[`print()`](https://rdrr.io/r/base/print.html) is
`cat(format(x), sep = "\n")`. The lines follow the active console theme,
so they are plain when colours are disabled (for example when captured
into a file or stripped with
[`cli::ansi_strip()`](https://cli.r-lib.org/reference/ansi_strip.html)).

## Usage

``` r
# S3 method for class 'efa'
print(x, ...)

# S3 method for class 'efa_mi'
print(x, ...)

# S3 method for class 'efa'
format(
  x,
  cutoff = 0.3,
  digits = 3,
  max_name_length = NULL,
  sort_loadings = c("none", "primary", "clustered"),
  show_loading_legend = TRUE,
  max_factors_per_block = NULL,
  ...
)

# S3 method for class 'efa_mi'
format(x, ...)

# S3 method for class 'efa'
summary(
  object,
  cutoff = 0.3,
  digits = 3,
  max_name_length = NULL,
  ci = c("auto", "none"),
  ci_filter = c("salient", "all", "nonzero"),
  diagnostics_top_n = 10,
  residual_cutoff = 0.1,
  residual_top_n = 10,
  show_structure = TRUE,
  sort_loadings = c("none", "primary", "clustered"),
  show_loading_legend = TRUE,
  cross_loading_cutoff = cutoff,
  min_primary_gap = 0.2,
  min_salient_per_factor = 3,
  max_factors_per_block = NULL,
  show_mi_diagnostics = NULL,
  ...
)

# S3 method for class 'efa_mi'
summary(object, ...)

# S3 method for class 'summary.efa'
print(x, ...)

# S3 method for class 'summary.efa'
format(x, ...)
```

## Arguments

- x, object:

  An object of class `efa` (from
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md))
  or `efa_mi` (from
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md));
  for the `summary.efa` methods, the object returned by
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  Further arguments passed to
  [`print.efa_loadings()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_loadings.md).

- cutoff:

  numeric. The absolute value at or above which loadings are emphasised
  in the loading table. Default is .3. The emphasis is a console style:
  in plain output (for example, R Markdown or a log file), all loadings
  look the same.

- digits:

  numeric. Number of decimal places for the printed tables. Default is
  3.

- max_name_length:

  numeric or `NULL`. Maximum length of the variable names to display. If
  `NULL` (default), a third of the console width, but at least 10
  characters. Longer names are cut from the right, or abbreviated where
  cutting would give two variables the same label. Applies to every
  table that names variables. `name_style` (see
  [`print.efa_loadings()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_loadings.md))
  can be passed through `...` to choose the shortening explicitly, but
  it reaches the loading table only; the confidence-interval and
  simple-structure tables always shorten by cutting.

- sort_loadings:

  character. Optional row sorting for the loading table. See
  [`print.efa_loadings()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_loadings.md).

- show_loading_legend:

  logical. Whether to print a short legend for the loading-table
  styling. Default is `TRUE`. The legend is only printed when that
  styling is actually rendered (a colour-capable console); in plain
  output it is omitted and this argument has no effect.

- max_factors_per_block:

  numeric or `NULL`. Maximum number of factor columns per loading-table
  block. If `NULL`, chosen from the console width.

- ci:

  character. Whether [`summary()`](https://rdrr.io/r/base/summary.html)
  shows the confidence-interval tables: `"auto"` (default) shows them
  when CIs were computed; `"none"` suppresses them. The deprecated
  `"separate"` gives the same output as `"auto"`.

- ci_filter:

  character. Which loading CIs
  [`summary()`](https://rdrr.io/r/base/summary.html) prints: `"salient"`
  (default), `"all"`, or `"nonzero"`; see Details.

- diagnostics_top_n:

  numeric. Maximum number of item-level entries
  [`summary()`](https://rdrr.io/r/base/summary.html) prints per
  simple-structure diagnostic.

- residual_cutoff:

  numeric. Absolute residual cutoff for the residual diagnostics in
  [`summary()`](https://rdrr.io/r/base/summary.html). Default is .1.

- residual_top_n:

  numeric. Maximum number of residuals
  [`summary()`](https://rdrr.io/r/base/summary.html) prints. Use `Inf`
  to print all residuals above `residual_cutoff`.

- show_structure:

  logical. Whether [`summary()`](https://rdrr.io/r/base/summary.html)
  prints the structure matrix for oblique solutions when available.
  Default is `TRUE`.

- cross_loading_cutoff:

  numeric. Cutoff for counting cross-loadings in the
  [`summary()`](https://rdrr.io/r/base/summary.html) diagnostics.
  Defaults to `cutoff`.

- min_primary_gap:

  numeric. Minimum desired absolute difference between the largest and
  second-largest absolute loading of an item, used in the
  [`summary()`](https://rdrr.io/r/base/summary.html) diagnostics.

- min_salient_per_factor:

  numeric. Minimum number of salient indicators per factor used in the
  [`summary()`](https://rdrr.io/r/base/summary.html) diagnostics.
  Default is 3.

- show_mi_diagnostics:

  logical or `NULL`. Whether
  [`summary()`](https://rdrr.io/r/base/summary.html) prints a
  multiple-imputation uncertainty summary for pooled EFAs. `NULL` shows
  it for pooled objects.

## Value

[`print()`](https://rdrr.io/r/base/print.html) and the print method for
`summary.efa` objects return their argument invisibly.
[`format()`](https://rdrr.io/r/base/format.html) returns a character
vector with the report lines.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.efa`.

## Details

The methods are shared by single-imputation `efa` objects and pooled
`efa_mi` objects. For `efa_mi` objects the header reports the number of
imputations, and [`summary()`](https://rdrr.io/r/base/summary.html)
reports the pooling settings; confidence intervals and a
multiple-imputation uncertainty summary are shown by
[`summary()`](https://rdrr.io/r/base/summary.html) when the pooled
object carries bootstrap/MI quantities.

In [`summary()`](https://rdrr.io/r/base/summary.html), `ci_filter`
controls which loading intervals are shown: `"salient"` reports
intervals for loadings whose absolute point estimate is at least
`cutoff`, `"nonzero"` reports intervals excluding zero, and `"all"`
reports every finite interval.

## Examples

``` r
mod <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3, estimator = "PAF",
               rotation = "promax")
mod
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 3123).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .013   .528   .105  .325  .675
#> ethR_2   .070   .496   .024  .291  .709
#> ethR_3   .010   .749  -.012  .564  .436
#> ethR_4  -.064   .589  -.023  .312  .688
#> ethR_5   .004   .520  -.006  .271  .729
#> ethR_6  -.018   .634  -.083  .375  .625
#> finR_1   .849   .004  -.012  .715  .285
#> finR_2  -.089  -.071   .713  .447  .553
#> finR_3   .863  -.006  -.011  .731  .269
#> finR_4   .048   .045   .748  .613  .387
#> finR_5   .882  -.006   .002  .775  .225
#> finR_6   .041   .019   .755  .607  .393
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
#> F2   .461  1.000
#> F3   .441   .241  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.263  2.113  1.650
#> Prop Tot Var        .189   .176   .138
#> Cum Prop Tot Var    .189   .365   .502
#> Prop Comm Var       .376   .351   .274
#> Cum Prop Comm Var   .376   .726  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(33) = 88.02, p < .001
#> CFI: 1.00
#> TLI: .99
#> RMSEA [90% CI]: .02 [.02; .03]
#> SRMR: .01

# The full diagnostics, CI tables, and residual diagnostics:
summary(mod)
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 3123).
#> 
#> ── Model Diagnostics ───────────────────────────────────────────────────────────
#> 
#> N: 3123
#> Heywood cases: 0
#> Factor intercorrelations > .85: none
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .013   .528   .105  .325  .675
#> ethR_2   .070   .496   .024  .291  .709
#> ethR_3   .010   .749  -.012  .564  .436
#> ethR_4  -.064   .589  -.023  .312  .688
#> ethR_5   .004   .520  -.006  .271  .729
#> ethR_6  -.018   .634  -.083  .375  .625
#> finR_1   .849   .004  -.012  .715  .285
#> finR_2  -.089  -.071   .713  .447  .553
#> finR_3   .863  -.006  -.011  .731  .269
#> finR_4   .048   .045   .748  .613  .387
#> finR_5   .882  -.006   .002  .775  .225
#> finR_6   .041   .019   .755  .607  .393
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
#> F2   .461  1.000
#> F3   .441   .241  1.000
#> 
#> ── Structure Matrix ────────────────────────────────────────────────────────────
#> 
#>          F1    F2    F3
#> ethR_1  .303  .560  .239
#> ethR_2  .309  .534  .174
#> ethR_3  .351  .751  .174
#> ethR_4  .198  .554  .091
#> ethR_5  .242  .521  .122
#> ethR_6  .238  .606  .062
#> finR_1  .846  .393  .364
#> finR_2  .193  .060  .657
#> finR_3  .855  .389  .368
#> finR_4  .398  .248  .780
#> finR_5  .880  .401  .390
#> finR_6  .382  .220  .778
#> 
#> ── Simple Structure Diagnostics ────────────────────────────────────────────────
#> 
#> All items have a salient loading (|loading| >= .300) and no cross-loading
#> (|loading| >= .300), all primary-loading gaps are at least .200, and all
#> factors have at least 3 salient indicators.
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.263  2.113  1.650
#> Prop Tot Var        .189   .176   .138
#> Cum Prop Tot Var    .189   .365   .502
#> Prop Comm Var       .376   .351   .274
#> Cum Prop Comm Var   .376   .726  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(33) = 88.02, p < .001
#> CFI: 1.00
#> TLI: .99
#> RMSEA [90% CI]: .02 [.02; .03]
#> SRMR: .01
#> AIC: 22.02
#> BIC: -177.51
#> ECVI: 0.06
#> 
#> ── Residual Diagnostics ────────────────────────────────────────────────────────
#> 
#> Residual cutoff: |r| > .100
#> Number of large residuals: 0
#> Largest absolute residual: .027
#> 
#> No absolute residuals > .100 occurred.
#> 
#> Inspect the residual matrix for details (e.g., with residuals()).

# format() returns the same lines as a character vector, e.g. for a report file:
writeLines(format(mod))
#> 
#> EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 3123).
#> 
#> ── Rotated Loadings ────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3    h2    u2
#> ethR_1   .013   .528   .105  .325  .675
#> ethR_2   .070   .496   .024  .291  .709
#> ethR_3   .010   .749  -.012  .564  .436
#> ethR_4  -.064   .589  -.023  .312  .688
#> ethR_5   .004   .520  -.006  .271  .729
#> ethR_6  -.018   .634  -.083  .375  .625
#> finR_1   .849   .004  -.012  .715  .285
#> finR_2  -.089  -.071   .713  .447  .553
#> finR_3   .863  -.006  -.011  .731  .269
#> finR_4   .048   .045   .748  .613  .387
#> finR_5   .882  -.006   .002  .775  .225
#> finR_6   .041   .019   .755  .607  .393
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
#> F2   .461  1.000
#> F3   .441   .241  1.000
#> 
#> ── Variances Accounted for ─────────────────────────────────────────────────────
#> 
#>                      F1     F2     F3
#> SS loadings        2.263  2.113  1.650
#> Prop Tot Var        .189   .176   .138
#> Cum Prop Tot Var    .189   .365   .502
#> Prop Comm Var       .376   .351   .274
#> Cum Prop Comm Var   .376   .726  1.000
#> 
#> ── Model Fit ───────────────────────────────────────────────────────────────────
#> 
#> χ²(33) = 88.02, p < .001
#> CFI: 1.00
#> TLI: .99
#> RMSEA [90% CI]: .02 [.02; .03]
#> SRMR: .01
```
