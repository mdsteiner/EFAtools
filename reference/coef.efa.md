# Loadings of an efa solution

[`coef()`](https://rdrr.io/r/stats/coef.html) gives the loading matrix
of an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
or
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
solution: the rotated loadings, or the unrotated loadings if the
solution has no rotation. There is no plot of an `efa` solution;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) gives an error.

## Usage

``` r
# S3 method for class 'efa'
coef(object, ...)

# S3 method for class 'efa'
plot(x, ...)
```

## Arguments

- object, x:

  An object of class `efa` (from
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  or
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)).

- ...:

  Not used.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the loadings as a
numeric matrix (variables by factors).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns
nothing: it gives an error of class `efa_plot_unsupported`.

## See also

Other factor analysis:
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
[`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
[`plot.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/plot.efa_group.md),
[`print.efa_group()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_group.md)

## Examples

``` r
mod <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3)
coef(mod)
#>                  F1           F2            F3
#> ethR_1  0.020246447  0.527717963  0.1090026220
#> ethR_2  0.074027148  0.494149748  0.0290231386
#> ethR_3  0.016090692  0.744612580 -0.0041219999
#> ethR_4 -0.059135074  0.585107421 -0.0172185750
#> ethR_5  0.008511206  0.517140524 -0.0002135534
#> ethR_6 -0.014566761  0.628330958 -0.0755155442
#> finR_1  0.843809442  0.007493732 -0.0035266978
#> finR_2 -0.070428931 -0.054816991  0.7001157636
#> finR_3  0.857410927 -0.002414478 -0.0030721549
#> finR_4  0.067160161  0.062622341  0.7368559953
#> finR_5  0.877022057 -0.002200425  0.0102266363
#> finR_6  0.060218489  0.036110679  0.7440529174

# A table for a report: the loadings and the communalities
round(data.frame(coef(mod), h2 = mod$h2), 2)
#>           F1    F2    F3   h2
#> ethR_1  0.02  0.53  0.11 0.32
#> ethR_2  0.07  0.49  0.03 0.29
#> ethR_3  0.02  0.74  0.00 0.56
#> ethR_4 -0.06  0.59 -0.02 0.31
#> ethR_5  0.01  0.52  0.00 0.27
#> ethR_6 -0.01  0.63 -0.08 0.37
#> finR_1  0.84  0.01  0.00 0.72
#> finR_2 -0.07 -0.05  0.70 0.45
#> finR_3  0.86  0.00  0.00 0.73
#> finR_4  0.07  0.06  0.74 0.61
#> finR_5  0.88  0.00  0.01 0.77
#> finR_6  0.06  0.04  0.74 0.61
```
