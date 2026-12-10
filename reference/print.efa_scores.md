# Print and format an efa_scores object

[`print()`](https://rdrr.io/r/base/print.html) shows a concise overview
of an
[`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
result: a header naming the method and whether factor scores were
computed, and the per-factor determinacy table (determinacy, squared
determinacy, and Guttman index).
[`summary()`](https://rdrr.io/r/base/summary.html) returns a
`summary.efa_scores` object whose print method adds the full
factor-weight matrix, the score validity/univocality matrix, and the
score intercorrelations.
[`format()`](https://rdrr.io/r/base/format.html) assembles the same
report and returns it as a character vector;
[`print()`](https://rdrr.io/r/base/print.html) is
`cat(format(x), sep = "\n")`. The lines follow the active console theme,
so they are plain when colours are disabled (for example when captured
into a file or stripped with
[`cli::ansi_strip()`](https://cli.r-lib.org/reference/ansi_strip.html)).

## Usage

``` r
# S3 method for class 'efa_scores'
print(x, digits = 3, ...)

# S3 method for class 'efa_scores'
format(x, digits = 3, ...)

# S3 method for class 'efa_scores'
summary(object, digits = 3, ...)

# S3 method for class 'summary.efa_scores'
print(x, ...)

# S3 method for class 'summary.efa_scores'
format(x, digits = x$opts$digits, ...)
```

## Arguments

- x, object:

  An object of class `efa_scores`; for the `summary.efa_scores` methods,
  the object returned by
  [`summary()`](https://rdrr.io/r/base/summary.html).

- digits:

  numeric. Number of decimal places for the printed tables. Default is
  3.

- ...:

  Not used; for consistency with the generics.

## Value

[`print()`](https://rdrr.io/r/base/print.html) and the print method for
`summary.efa_scores` objects return their argument invisibly.
[`format()`](https://rdrr.io/r/base/format.html) returns a character
vector with the report lines.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.efa_scores`.

## See also

Other factor scoring:
[`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)

## Examples

``` r
dospert <- DOSPERT_raw[, 1:12]
efa <- efa_fit(dospert, n_factors = 3, estimator = "PAF", rotation = "oblimin")
fs <- efa_scores(dospert, f = efa)
fs
#> 
#> ── Factor scores (regression) ──────────────────────────────────────────────────
#> 
#> Scored 3123 of 3123 observations on 3 factors (see `$scores`).
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .949  .901     .801
#> F2  .889  .791     .581
#> F3  .892  .796     .593
summary(fs)
#> 
#> ── Factor scores (regression) ──────────────────────────────────────────────────
#> 
#> Scored 3123 of 3123 observations on 3 factors.
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .949  .901     .801
#> F2  .889  .791     .581
#> F3  .892  .796     .593
#> 
#> ── Factor weights ──────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3
#> ethR_1   .013   .165   .031
#> ethR_2   .017   .143   .007
#> ethR_3   .023   .360  -.011
#> ethR_4  -.002   .172  -.007
#> ethR_5   .007   .150   .000
#> ethR_6   .006   .216  -.030
#> finR_1   .294   .030   .018
#> finR_2  -.006  -.022   .258
#> finR_3   .317   .032   .016
#> finR_4   .028   .025   .387
#> finR_5   .387   .040   .028
#> finR_6   .027   .012   .386
#> 
#> ── Score validity and univocality ──────────────────────────────────────────────
#> 
#> Diagonal: validity (score-factor correlation). Off-diagonal: univocality.
#> 
#>      F1    F2    F3
#> F1  .949  .462  .419
#> F2  .493  .889  .226
#> F3  .445  .225  .892
#> 
#> ── Score intercorrelations ─────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000   .519   .469
#> F2   .519  1.000   .253
#> F3   .469   .253  1.000

# format() returns the same lines as a character vector:
writeLines(format(fs))
#> 
#> ── Factor scores (regression) ──────────────────────────────────────────────────
#> 
#> Scored 3123 of 3123 observations on 3 factors (see `$scores`).
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .949  .901     .801
#> F2  .889  .791     .581
#> F3  .892  .796     .593
```
