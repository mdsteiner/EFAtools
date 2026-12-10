# Extract residuals from an efa object

Returns the residual correlation matrix of an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
or
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
solution. Residuals are a pure extractor here; their diagnostics and a
formatted display are part of
[`summary.efa()`](https://mdsteiner.github.io/EFAtools/reference/print.efa.md).

## Usage

``` r
# S3 method for class 'efa'
residuals(object, type = c("raw", "standardized"), ...)
```

## Arguments

- object:

  a list of class `efa`. Output from
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  or
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md).

- type:

  character. Which residuals to return. `"raw"` (default) returns
  `orig_R - model_implied_R`; `"standardized"` returns the standardized
  residuals (residuals divided by their standard errors), available only
  when the object was fitted with bootstrap standard errors.

- ...:

  Further arguments (currently unused).

## Value

A numeric matrix of residual correlations.

## Examples

``` r
efa <- efa_fit(DOSPERT_raw[, 1:12], n_factors = 3)
residuals(efa)
#>               ethR_1        ethR_2       ethR_3       ethR_4        ethR_5
#> ethR_1  0.000000e+00  4.219305e-05 -0.010724209 -0.025164119  2.343761e-02
#> ethR_2  4.219305e-05  0.000000e+00  0.012403958 -0.026578378 -1.265863e-02
#> ethR_3 -1.072421e-02  1.240396e-02  0.000000000  0.027453327 -4.977734e-03
#> ethR_4 -2.516412e-02 -2.657838e-02  0.027453327  0.000000000  9.477365e-03
#> ethR_5  2.343761e-02 -1.265863e-02 -0.004977734  0.009477365  0.000000e+00
#> ethR_6  1.801807e-02  2.072153e-02 -0.024107070  0.003716080 -1.036637e-02
#> finR_1  7.533009e-03 -8.225231e-03  0.011930420  0.002122465 -1.456763e-04
#> finR_2  7.554015e-03 -5.971991e-04 -0.014563828  0.015507289  1.484577e-02
#> finR_3  4.442310e-03  4.496732e-03 -0.003253208  0.003759046 -9.874544e-05
#> finR_4 -9.398288e-03 -8.823755e-03  0.008952447 -0.004910502 -2.350112e-04
#> finR_5 -1.194514e-02  1.845796e-03 -0.009737009 -0.001496588  3.739532e-03
#> finR_6  3.596605e-03  1.079945e-02  0.004286054 -0.004425530 -1.758901e-02
#>              ethR_6        finR_1        finR_2        finR_3        finR_4
#> ethR_1  0.018018067  7.533009e-03  0.0075540149  4.442310e-03 -9.398288e-03
#> ethR_2  0.020721526 -8.225231e-03 -0.0005971991  4.496732e-03 -8.823755e-03
#> ethR_3 -0.024107070  1.193042e-02 -0.0145638277 -3.253208e-03  8.952447e-03
#> ethR_4  0.003716080  2.122465e-03  0.0155072891  3.759046e-03 -4.910502e-03
#> ethR_5 -0.010366373 -1.456763e-04  0.0148457656 -9.874544e-05 -2.350112e-04
#> ethR_6  0.000000000 -1.486661e-02 -0.0151584614 -6.824642e-03  8.898294e-03
#> finR_1 -0.014866609  0.000000e+00  0.0061144715  7.088764e-05  8.904835e-05
#> finR_2 -0.015158461  6.114471e-03  0.0000000000 -2.384814e-03  2.257688e-04
#> finR_3 -0.006824642  7.088764e-05 -0.0023848145  0.000000e+00 -6.165819e-03
#> finR_4  0.008898294  8.904835e-05  0.0002257688 -6.165819e-03  0.000000e+00
#> finR_5  0.017595866  9.115430e-04 -0.0025157005 -5.313267e-04  6.427395e-03
#> finR_6  0.001624437 -8.028988e-03 -0.0030789579  6.907854e-03  2.687174e-03
#>               finR_5        finR_6
#> ethR_1 -0.0119451400  0.0035966049
#> ethR_2  0.0018457965  0.0107994453
#> ethR_3 -0.0097370091  0.0042860535
#> ethR_4 -0.0014965879 -0.0044255298
#> ethR_5  0.0037395317 -0.0175890077
#> ethR_6  0.0175958661  0.0016244371
#> finR_1  0.0009115430 -0.0080289878
#> finR_2 -0.0025157005 -0.0030789579
#> finR_3 -0.0005313267  0.0069078537
#> finR_4  0.0064273953  0.0026871740
#> finR_5  0.0000000000 -0.0006120236
#> finR_6 -0.0006120236  0.0000000000
```
