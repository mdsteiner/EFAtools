# Rotate a loading matrix to a target using Procrustes alignment

`efa_procrustes()` aligns one loading matrix to a target loading matrix
with the same dimensions. It is used internally by
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
but can also be used directly when factor columns must be brought into a
common orientation before averaging or comparing solutions.

## Usage

``` r
efa_procrustes(
  a,
  target,
  rotation = c("orthogonal", "oblique"),
  s = NULL,
  t_init = NULL,
  oblique_eps = 1e-05,
  oblique_maxit = 1000,
  oblique_max_line_search = 10,
  oblique_step0 = 1,
  oblique_normalize = FALSE,
  oblique_random_starts = 0,
  oblique_screen_keep = 2,
  oblique_triage_maxit = 25,
  oblique_triage_improve_tol = 0,
  ...
)
```

## Arguments

- a:

  Numeric loading matrix to be aligned. Its factors must be
  uncorrelated: give unrotated or orthogonally rotated loadings, not an
  oblique pattern matrix.

- target:

  Numeric target matrix with the same dimensions, and the items in the
  same order, as `a`.

- rotation:

  Character string, either `"orthogonal"` or `"oblique"`.

- s:

  Optional `k x k` cross-product matrix `crossprod(a)`. Omitting it
  gives the same result. It enters both the oblique criterion and its
  gradient, so it must agree with `crossprod(a)` up to a relative
  tolerance of `1e-8`. `s` is used, and checked, only on the oblique
  path with more than one factor and `oblique_normalize = FALSE`; under
  Kaiser normalization it is ignored.

- t_init:

  Optional `k x k` starting transformation matrix for the oblique
  solver. Its columns are normalized internally, and the normalized
  matrix must be well enough conditioned to define a proper factor
  correlation matrix: its smallest singular value must be at least
  `1e-4`, the same floor the solver applies to every candidate it
  evaluates. If `NULL` (the default), the oblique solver is warm-started
  from the closed-form orthogonal Procrustes solution.

- oblique_eps:

  Positive convergence tolerance for the projected-gradient norm in the
  oblique solver.

- oblique_maxit:

  Non-negative integer. Maximum number of projected-gradient updates in
  the full oblique solver.

- oblique_max_line_search:

  Non-negative integer. Maximum number of step-halving attempts after
  the initial line-search step.

- oblique_step0:

  Positive initial step size for the oblique solver.

- oblique_normalize:

  Logical; if `TRUE`, apply Kaiser row normalization to the loadings
  (only) in the oblique solver and back-transform the aligned loadings
  afterwards, leaving the target matrix unnormalized (as in
  `GPArotation::targetQ(normalize = TRUE)`).

- oblique_random_starts:

  Non-negative integer. Number of additional random starts used by the
  oblique solver.

- oblique_screen_keep:

  Non-negative integer. Number of random starts retained after cheap
  objective screening and sent to triage optimization.

- oblique_triage_maxit:

  Non-negative integer. Number of short optimization iterations used in
  the triage stage.

- oblique_triage_improve_tol:

  Non-negative scalar. Relative improvement required for a triaged start
  to be promoted to full optimization.

- ...:

  Only for the former argument names `A`, `Target`, `S`, and `T_init`,
  which still work. Any other argument is an error.

## Value

A list of class `efa_procrustes` (see
[`print.efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_procrustes.md)).
Every path returns the following components:

- loadings:

  Aligned loading matrix.

- T:

  Transformation matrix.

- Phi:

  Factor intercorrelation matrix; the identity for orthogonal and
  one-factor alignment.

- value:

  Target criterion at the returned solution.

- convergence:

  Logical; `TRUE` for the closed-form orthogonal solution.

- valid:

  Logical; whether the transformation defines an admissible `Phi`.

- iterations:

  Number of solver iterations; `0` for the closed-form orthogonal
  solution.

- kappa_T:

  Condition number of `T`; a constant `1` on the orthogonal path.

- Table:

  Iteration history with columns `iter`, `f`, `log10_s`, and `step`; a
  single placeholder row on the orthogonal path.

- method:

  `"orthogonal_procrustes"`, `"oblique_procrustes"`, or
  `"single_factor_procrustes"` for a one-factor oblique request.

- line_search_failed:

  Logical line-search diagnostic.

- best_start_index, all_start_indices, all_values, all_converged,
  all_iterations:

  Multi-start summary of the starts that were fully optimized; each has
  a single entry when no random starts were used.

For an oblique alignment of two or more factors, the list also has
`screen_start_indices` and `screen_values` (the starts kept by the
screening and their criterion values) and the counts `n_random_starts`,
`n_screened`, `n_triaged`, and `n_fully_optimized`.

Row and column names are preserved where possible. When
`oblique_normalize = TRUE` the returned `loadings` are back-transformed
to the original scale, but `value` is the criterion on the
Kaiser-normalized loadings, so it is not
`0.5 * sum((loadings - target)^2)`.

## Details

`a` must have uncorrelated factors: give unrotated loadings (for example
the `unrot_loadings` of an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
solution) or loadings after an orthogonal rotation. Do not give the
pattern matrix of an oblique rotation (for example the `rot_loadings`
after the default oblimin rotation). The function cannot detect such
input, and then the results are wrong.

The rows of `a` and `target` are compared by position. If both name the
same items in a different order, the function stops with an error of
class `efa_item_order`.

For `rotation = "orthogonal"`, the function solves the closed-form
orthogonal Procrustes problem

\$\$\min_T \frac{1}{2}\\A T - B\\\_F^2 \quad \textrm{subject to}\quad
T'T = I,\$\$

where \\A\\ is the loading matrix `a` and \\B\\ is `target`.

For `rotation = "oblique"`, the function calls the compiled
`.oblique_procrustes()` optimizer. The oblique convention is the same as
in
[`GPArotation::targetQ()`](https://rdrr.io/pkg/GPArotation/man/rotations.html):

\$\$L = A T^{-T}, \qquad \Phi = T'T, \qquad diag(\Phi) = 1.\$\$

By default the oblique solver is warm-started from the closed-form
orthogonal Procrustes solution, which resolves the factor permutation
and sign indeterminacy and avoids the poor local minima an identity
start can fall into. Supply `t_init` to override this start. Random
starts are only used for oblique alignment. For one-factor models,
oblique and orthogonal alignment are equivalent, so the function uses
the stable one-factor orthogonal solution instead of calling the oblique
optimizer.

## See also

Other factor rotation:
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)

## Examples

``` r
## Align an estimated loading matrix to a known target pattern: fit an
## unrotated three-factor model, then rotate its loadings toward the true
## population pattern.
efa_mod <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3,
                   estimator = "PAF", rotation = "none")
target <- population_models$loadings$baseline

## Orthogonal target rotation (rigid rotation/reflection):
efa_procrustes(efa_mod$unrot_loadings, target, rotation = "orthogonal")
#> 
#> ── Procrustes rotation ─────────────────────────────────────────────────────────
#> 
#> Method: orthogonal
#> Target criterion: 0.782
#> 
#> ── Aligned loadings ────────────────────────────────────────────────────────────
#> 
#>       F1    F2    F3
#> V1   .545  .217  .151
#> V2   .451  .217  .164
#> V3   .441  .215  .207
#> V4   .523  .200  .254
#> V5   .438  .171  .269
#> V6   .596  .163  .132
#> V7   .231  .518  .185
#> V8   .183  .537  .165
#> V9   .164  .515  .196
#> V10  .116  .588  .156
#> V11  .311  .406  .187
#> V12  .177  .599  .206
#> V13  .158  .236  .560
#> V14  .233  .126  .502
#> V15  .149  .258  .523
#> V16  .242  .144  .514
#> V17  .174  .150  .581
#> V18  .221  .181  .518

## Oblique target rotation (lets the aligned factors correlate):
efa_procrustes(efa_mod$unrot_loadings, target, rotation = "oblique")
#> 
#> ── Procrustes rotation ─────────────────────────────────────────────────────────
#> 
#> Method: oblique
#> Target criterion: 0.173
#> ✔ Converged after 10 iterations.
#> 
#> ── Aligned loadings ────────────────────────────────────────────────────────────
#> 
#>        F1     F2     F3
#> V1    .619   .052  -.074
#> V2    .486   .080  -.021
#> V3    .457   .067   .041
#> V4    .558   .003   .079
#> V5    .445  -.011   .140
#> V6    .713  -.031  -.102
#> V7    .080   .546  -.005
#> V8    .016   .593  -.020
#> V9   -.015   .560   .036
#> V10  -.090   .686  -.022
#> V11   .226   .369   .004
#> V12  -.027   .663   .018
#> V13  -.064   .076   .620
#> V14   .095  -.076   .547
#> V15  -.069   .120   .566
#> V16   .098  -.058   .554
#> V17  -.021  -.049   .668
#> V18   .055  -.003   .555
#> 
#> ── Factor Intercorrelations ────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000
#> F2   .643  1.000
#> F3   .666   .635  1.000
```
