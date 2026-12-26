# Control objects for estimation and rotation settings

`estimate_control()` and `rotate_control()` collect the settings of the
estimation and the rotation of a factor analysis in two objects. The
settings are checked when you create the object, and you can use one
object for many fits.

## Usage

``` r
estimate_control(
  type = c("EFAtools", "psych", "SPSS", "none"),
  init_comm = NA,
  criterion = NA,
  criterion_type = NA,
  max_iter = NA,
  abs_eigen = NA,
  start_method = "psych",
  fiml_max_iter = 500,
  fiml_tol = 1e-05,
  sandwich_bread = c("observed", "expected")
)

rotate_control(
  type = c("EFAtools", "psych", "SPSS", "none"),
  normalize = NA,
  precision = 1e-05,
  order_type = NA,
  varimax_type = NA,
  p_type = NA,
  k = NA,
  random_starts = 100,
  ...
)
```

## Source

Grieder, S., & Steiner, M. D. (2022). Algorithmic jingle jungle: A
comparison of implementations of principal axis factoring and promax
rotation in R and SPSS. Behavior Research Methods, 54, 54–74. doi:
10.3758/s13428-021-01581-x

Muthén, B., du Toit, S. H. C., & Spisic, D. (1997). Robust inference
using weighted least squares and quadratic estimating equations in
latent variable modeling with categorical and continuous outcomes.
Unpublished manuscript.

Savalei, V., & Bentler, P. M. (2009). A two-stage approach to missing
data: Theory and application to auxiliary variables. Structural Equation
Modeling, 16, 477–497. doi: 10.1080/10705510903008238

White, H. (1982). Maximum likelihood estimation of misspecified models.
Econometrica, 50, 1–25. doi: 10.2307/1912526

Yuan, K.-H., & Hayashi, K. (2006). Standard errors in covariance
structure models: Asymptotics versus bootstrap. British Journal of
Mathematical and Statistical Psychology, 59, 397–417. doi:
10.1348/000711005X85896

## Arguments

- type:

  character. One of `"EFAtools"` (default), `"psych"`, `"SPSS"`, or
  `"none"`. Selects the preset that fills the `NA`-defaulted knobs below
  when the control is used to fit a model (see *The type presets*).

- init_comm:

  character. Method for the initial communalities in principal axis
  factoring: `"smc"` (squared multiple correlations), `"mac"` (maximum
  absolute correlations), or `"unity"`. `NA` (default) resolves from
  `type`.

- criterion:

  numeric. The convergence criterion for principal axis factoring:
  iteration stops once the change in communalities falls below it. A
  single number greater than 0 and smaller than 1; `NA` (default)
  resolves from `type`.

- criterion_type:

  character. The convergence criterion type for principal axis
  factoring: `"max_individual"` (the largest change in any communality,
  as in SPSS) or `"sum"` (the change in the summed communalities, as in
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html)). `NA`
  (default) resolves from `type`.

- max_iter:

  numeric. The maximum number of principal-axis-factoring iterations
  before the procedure is halted with a warning. A single whole number
  of at least 1; `NA` (default) resolves from `type`.

- abs_eigen:

  logical. Which algorithm the principal-axis-factoring iterations use:
  `FALSE` computes the loadings from the eigenvalues (as in
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html)); `TRUE` uses
  the absolute eigenvalues (as in SPSS). `NA` (default) resolves from
  `type`.

- start_method:

  character. Starting values for the maximum-likelihood optimiser:
  `"psych"` (default, the
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) starts) or
  `"factanal"` (the
  [`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) starts);
  abbreviations are matched. Not governed by `type`. Only maximum
  likelihood uses it, so `NA` leaves it unset and is rejected only by a
  fit that is actually run with `estimator = "ML"`.

- fiml_max_iter:

  numeric. The maximum number of EM iterations used to estimate the
  two-stage full-information maximum-likelihood moments from raw data
  with missing values (`cor_method = "fiml"`); the last iterate is
  returned, with a warning, if the cap is reached. A single whole number
  of at least 1; default `500`. Not governed by `type`, and unused by
  every other correlation method. The EM converges linearly and needs
  more iterations the larger the fraction of missing information, so
  raise it when a fit reports that the moments did not converge.

- fiml_tol:

  numeric. The convergence tolerance of that EM: iteration stops when
  the largest change in the standardized means, the log-variances, and
  the correlations is smaller than this value, so it does not depend on
  the units of the variables. A single number greater than 0 and smaller
  than 1; default `1e-5`. Not governed by `type`.

- sandwich_bread:

  character. The information matrix in the outer part ("bread") of the
  sandwich standard errors: `se = "sandwich"`, and both analytic `se`
  methods with `cor_method = "fiml"`. `"observed"` (default) uses the
  full Hessian of the discrepancy function. For ML and ULS, these
  standard errors stay valid when the model does not fit exactly (White,
  1982; Yuan & Hayashi, 2006). For DWLS, they ignore the variability of
  the estimated weights, as lavaan does. If the Hessian is not positive
  definite, the standard errors are `NA`, with a warning of class
  `efa_se_unreliable`. `"expected"` uses the expected information
  (Muthén, du Toit, & Spisic, 1997; Savalei & Bentler, 2009). These
  standard errors are valid only when the model fits exactly. The two
  options give the same standard errors when the residual correlations
  are zero. The difference increases with the misfit. Not governed by
  `type`. No effect on the point estimates or the test statistics.

- normalize:

  logical. If `TRUE`, a Kaiser normalization is done before the
  rotation. `NA` (default) resolves from `type` (`TRUE` for `"none"`).
  Normalized and unnormalized rotations give different solutions. To
  compare with lavaan, which does not normalize geomin or oblimin, set
  `FALSE`.

- precision:

  numeric. The convergence tolerance of the rotation procedure. A single
  number greater than 0 and at most 1; default `1e-5`. Each rotation
  stage monitors its own quantity, so the same number is not the same
  tolerance everywhere: `varimax_type = "kaiser"` stops on the
  *absolute* change in the varimax simplicity criterion, which is an
  average over variables (and so does not scale with how many there are)
  but rises with the number of factors, roughly toward
  `1 - 1 / n_factors`, so a fixed value is a relatively weaker tolerance
  the more factors are extracted; `varimax_type = "svd"` stops on the
  *relative* change in the singular values (as in
  [`stats::varimax()`](https://rdrr.io/r/stats/varimax.html)); and the
  criterion rotations fitted by gradient projection stop when the
  *projected-gradient norm* falls below it. Promax inherits whichever of
  the two varimax tests its `varimax_type` selects, because it rotates a
  varimax base. With the default, varimax and promax can stop before
  they have fully converged. The loadings then usually differ from the
  converged solution only in the third decimal, but the difference can
  be larger if the criterion is flat, mostly with many factors (in the
  WJ IV data, .02 in some fits with five to seven factors and .25 in one
  fit with six). To check a solution, fit it again with
  `precision = 1e-8`.

- order_type:

  character. How the factors are ordered: `"eigen"` (by descending sum
  of squared loadings, as in
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html)) or
  `"ss_factors"` (by descending unweighted sum of squared loadings).
  `NA` (default) resolves from `type`. After `"bifactorT"` and
  `"bifactorQ"`, the general factor is always the first factor, and the
  order applies to the group factors.

- varimax_type:

  character. The varimax variant used (for the varimax and promax
  rotations): `"svd"` (as in
  [`stats::varimax()`](https://rdrr.io/r/stats/varimax.html)) or
  `"kaiser"` (the SPSS / Kaiser (1958) procedure). `NA` (default)
  resolves from `type`.

- p_type:

  character. How the promax target matrix is computed: `"unnorm"` (the
  unnormalized target of Hendrickson & White (1964), also used by psych
  and stats) or `"norm"` (the normalized target used by SPSS). `NA`
  (default) resolves from `type`.

- k:

  numeric. The promax power (for the target matrix) or the number of
  near-zero loadings for simplimax. A single number greater than 0; `NA`
  (default) leaves it to the fit (the `type`-dependent promax value, or
  `nrow(loadings)` for simplimax). Simplimax counts loadings, so a fit
  using it additionally requires a whole number no larger than the
  number of loadings in the solution; promax's power has no such
  restriction.

- random_starts:

  numeric. The number of random starts used by the criterion-based
  rotations to guard against local minima. A single whole number of at
  least 0, where `0` runs the rotation from its warm start only; default
  `100`. Each start is fully optimized, so the run time grows with this
  number. `simplimax` stays start-dependent at the default, so raise it
  there (see the *Rotations* section of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)).

- ...:

  Additional arguments forwarded to the rotation engine. Only the names
  a rotation engine can consume are accepted: `maxit` (a whole number of
  at least 0 bounding a *single* gradient-projection optimization – the
  multi-start search runs several of them and each is bounded
  separately, so it is not a budget for the run as a whole; varimax and
  promax have no such stage and take only `precision`), and the
  criterion parameters `gam` (oblimin; `gam = 0` is the recommended
  default, and larger values increasingly reward correlated factors and
  can drive the solution toward factor collapse, so inspect `Phi` before
  interpreting a fit with `gam > 0`) and `delta` (geomin; a positive
  number, default `0.01`); anything else is rejected as a misspelling.
  They are stored in `extra_args` and passed on to the rotation engine
  when the control is used to fit a model; an extra a given fit's
  rotation does not consume is ignored by that fit, so one control can
  serve fits with different rotations. An estimation knob (which belongs
  in `estimate_control()`) or one of the former spellings `P_type` and
  `randomStarts` is likewise rejected here, because the fit would
  silently drop it.

## Value

`estimate_control()` returns a list of class `efa_estimate_control` with
the components `type`, `init_comm`, `criterion`, `criterion_type`,
`max_iter`, `abs_eigen`, `start_method`, `fiml_max_iter`, `fiml_tol`,
and `sandwich_bread`. `rotate_control()` returns a list of class
`efa_rotate_control` with the components `type`, `normalize`,
`precision`, `order_type`, `varimax_type`, `p_type`, `k`,
`random_starts`, and `extra_args` (a named list of any additional
arguments forwarded to the rotation engine).

## Details

The arguments that a `type` preset sets have the default `NA`: the
preset of `"EFAtools"`, `"psych"`, or `"SPSS"` then gives the value. A
value that you set takes precedence over the preset. With
`type = "none"`, you must give the values that the fit needs
(`normalize` is `TRUE` if you do not set it). The preset is applied when
the model is fitted, because it depends on the estimator and the
rotation.

## The type presets

`"EFAtools"` is the default and the recommended type. It has the
settings that performed best on average in the simulations of Grieder
and Steiner (2022), with more iterations for PAF.

**\[superseded\]** `"psych"` and `"SPSS"` are the settings of the two
programs in that study (psych 2.0.12 and SPSS 27). Use them to reproduce
an earlier analysis. They stay available, but they do not follow later
changes in these programs.

The types set these values:

|                      |                  |               |                    |
|----------------------|------------------|---------------|--------------------|
| **Setting**          | **`"EFAtools"`** | **`"psych"`** | **`"SPSS"`**       |
| *PAF*                |                  |               |                    |
| `init_comm`          | `"smc"`          | `"smc"`       | `"smc"`            |
| `criterion`          | 0.001            | 0.001         | 0.001              |
| `criterion_type`     | `"sum"`          | `"sum"`       | `"max_individual"` |
| `max_iter`           | 300              | 50            | 25                 |
| `abs_eigen`          | `TRUE`           | `FALSE`       | `TRUE`             |
| *Varimax and promax* |                  |               |                    |
| `normalize`          | `TRUE`           | `TRUE`        | `TRUE`             |
| `varimax_type`       | `"kaiser"`       | `"svd"`       | `"kaiser"`         |
| `order_type`         | `"eigen"`        | `"eigen"`     | `"ss_factors"`     |
| `p_type` (promax)    | `"norm"`         | `"unnorm"`    | `"norm"`           |
| `k` (promax)         | 4                | 4             | 4                  |
| *Other rotations*    |                  |               |                    |
| `normalize`          | `TRUE`           | `FALSE`       | `TRUE`             |
| `order_type`         | `"eigen"`        | `"eigen"`     | `"ss_factors"`     |

Also, an estimation with `"SPSS"` stops if the correlation matrix is not
positive definite, and PAF with `"psych"` accepts a singular matrix.

The study used only PAF, varimax, and promax. The values for the other
rotations are not from the study; `"psych"` does not normalize there
because [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) does not.

For promax, the current
[`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) gives other
results than `"psych"`. With `rotate = "Promax"`, it does not apply a
Kaiser normalization; set `normalize = FALSE` to get its solution. Its
`rotate = "promax"` is a different algorithm, which EFAtools does not
have.

## See also

[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
which takes both controls;
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
the retention criteria, and
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
which take an `estimate_control` for the fits they run;
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
which uses some fields of both controls.

Other Control functions:
[`print.efa_control`](https://mdsteiner.github.io/EFAtools/reference/print.efa_control.md)

## Examples

``` r
# Estimation knobs taken entirely from a preset:
estimate_control(type = "SPSS")
#> Estimation control (type: "SPSS")
#> 
#> init_comm: <from type preset>
#> criterion: <from type preset>
#> criterion_type: <from type preset>
#> max_iter: <from type preset>
#> abs_eigen: <from type preset>
#> start_method: psych
#> fiml_max_iter: 500
#> fiml_tol: 0.00001
#> sandwich_bread: observed

# A preset with one knob pinned to a non-preset value:
estimate_control(type = "EFAtools", max_iter = 500)
#> Estimation control (type: "EFAtools")
#> 
#> init_comm: <from type preset>
#> criterion: <from type preset>
#> criterion_type: <from type preset>
#> max_iter: 500
#> abs_eigen: <from type preset>
#> start_method: psych
#> fiml_max_iter: 500
#> fiml_tol: 0.00001
#> sandwich_bread: observed

# Every knob supplied explicitly (type = "none"):
estimate_control(type = "none", init_comm = "smc", criterion = 1e-3,
                 criterion_type = "sum", max_iter = 300, abs_eigen = TRUE)
#> Estimation control (type: "none")
#> 
#> init_comm: smc
#> criterion: 0.001
#> criterion_type: sum
#> max_iter: 300
#> abs_eigen: TRUE
#> start_method: psych
#> fiml_max_iter: 500
#> fiml_tol: 0.00001
#> sandwich_bread: observed


# Rotation knobs taken from a preset:
rotate_control(type = "psych")
#> Rotation control (type: "psych")
#> 
#> normalize: <from type preset>
#> precision: 0.00001
#> order_type: <from type preset>
#> varimax_type: <from type preset>
#> p_type: <from type preset>
#> k: <from type preset>
#> random_starts: 100

# A criterion-specific extra argument, forwarded to the rotation engine:
rotate_control(type = "EFAtools", k = 3, gam = 0.5)
#> Rotation control (type: "EFAtools")
#> 
#> normalize: <from type preset>
#> precision: 0.00001
#> order_type: <from type preset>
#> varimax_type: <from type preset>
#> p_type: <from type preset>
#> k: 3
#> random_starts: 100
#> extra_args: gam = 0.5
```
