# Migrating to the efa\_\* interface

`EFAtools` exposes its functionality through a set of lowercase `efa_*`
functions:
[`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
and so on. Earlier releases used uppercase names instead
([`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md),
[`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md),
[`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md),
…). The uppercase names have **not** been removed — they still work —
but the `efa_*` functions are now the recommended interface. This
vignette explains the change, gives the full old-to-new mapping, and
walks through the migration with the largest change to the argument
list: [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)
to
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).
If you compare results with psych, lavaan, or Mplus, see [Comparing
Results with Other Software](#comparing-results-with-other-software).

``` r

library(EFAtools)
```

## Why the efa\_\* Interface

The `efa_*` names are the interface we recommend for new code. They read
consistently, share a common prefix that groups them in tab-completion
and the documentation index, and they are where the package’s
development now happens.

The uppercase names are **superseded**, not deprecated. In practice that
means:

- They keep working with their **original arguments**, and calling them
  emits **no warning or message**. Existing scripts continue to run
  without changes.
- Their argument lists are **frozen**. New capabilities are added only
  to the `efa_*` functions, so an uppercase name will never grow a new
  argument.

So there is no urgency to rewrite working code. Migrate a script when
you want the new functions’ additional features (or simply for
consistency); until then the old calls remain valid.

## The Old-to-New Mapping

Every uppercase function has a lowercase counterpart. Some arguments
also have a new name (see [Argument Names](#argument-names)).

| Old name | Recommended name |
|----|----|
| [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) | [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md) |
| [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md) | [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md) |
| [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md) | [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md) |
| [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md) | [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md) |
| [`COMPARE()`](https://mdsteiner.github.io/EFAtools/reference/COMPARE.md) | [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md) |
| [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md) | [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md) |
| [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md) | [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md) |
| [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md) | [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md) |
| [`PROCRUSTES()`](https://mdsteiner.github.io/EFAtools/reference/PROCRUSTES.md) | [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md) |
| [`BARTLETT()`](https://mdsteiner.github.io/EFAtools/reference/BARTLETT.md) | [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md) |
| [`KMO()`](https://mdsteiner.github.io/EFAtools/reference/KMO.md) | [`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md) |
| [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md) | [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md) |
| [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md) | [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md) |
| [`KGC()`](https://mdsteiner.github.io/EFAtools/reference/KGC.md) | [`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md) |
| [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md) | [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md) |
| [`SCREE()`](https://mdsteiner.github.io/EFAtools/reference/SCREE.md) | [`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md) |
| [`MAP()`](https://mdsteiner.github.io/EFAtools/reference/MAP.md) | [`efa_map()`](https://mdsteiner.github.io/EFAtools/reference/efa_map.md) |
| [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md) | [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md) |
| [`SMT()`](https://mdsteiner.github.io/EFAtools/reference/SMT.md) | [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md) |
| [`CD()`](https://mdsteiner.github.io/EFAtools/reference/CD.md) | [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md) |

[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
and
[`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
are broader than the
[`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md) and
[`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
they replace, but they cover the same use cases and are the recommended
way to obtain those quantities going forward.

Some defaults are also different. In
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
the parallel analysis, the Kaiser-Guttman criterion, and the scree plot
use PCA eigenvalues, and the Hull method uses the CAF and the 95th
percentile in its parallel analysis by default. Thus, its results can
differ from those of
[`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md),
which keeps its own defaults. In the same way,
[`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md)
uses ML, the CAF, and PCA eigenvalues with the 95th percentile by
default, but
[`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md) keeps
PAF, all three indices, and SMC eigenvalues with the mean rule. The
parallel analysis in
[`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
and
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
compares the first eigenvalue with the 95th percentile and the later
ones with the mean (`decision_rule = "crawford"`), but
[`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md)
and
[`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
keep the mean rule.
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)
fits the second-order factor with the estimator of the first-order
solution, but
[`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md) keeps
PAF.

Alongside the renamed functions, the package ships tools that have **no
uppercase predecessor** — they are new, and available only under the
`efa_*` interface (and the two control constructors):

| New function | Purpose |
|----|----|
| [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md) | Data screening and factorability diagnostics in one report |
| [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md) | Multigroup EFA with factor congruence |
| [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md) | Simulate data from a factor model |
| [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md) | Power analysis for EFA |
| [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md) | Bundle the estimation tuning knobs (see below) |
| [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md) | Bundle the rotation tuning knobs (see below) |

If no argument has a new name, only the function name changes. For
example, the Kaiser-Meyer-Olkin criterion:

``` r

cor_mat <- test_models$baseline$cormat

# Recommended name -- exactly the same arguments as KMO():
efa_kmo(cor_mat)
#> 
#> ── Kaiser-Meyer-Olkin criterion (KMO) ──────────────────────────────────────────
#> 
#> ✔ The overall KMO value for your data is marvellous.
#> These data are probably suitable for factor analysis.
#> 
#> Overall: 0.916
#> 
#> For each variable:
#>    V1    V2    V3    V4    V5    V6    V7    V8    V9   V10   V11   V12   V13 
#> 0.900 0.914 0.924 0.932 0.923 0.891 0.928 0.919 0.916 0.892 0.928 0.908 0.922 
#>   V14   V15   V16   V17   V18 
#> 0.905 0.924 0.934 0.907 0.923

# The old name still works and returns the same result:
identical(KMO(cor_mat)$KMO, efa_kmo(cor_mat)$KMO)
#> [1] TRUE
```

## Argument Names

All arguments of the `efa_*` functions have lower-case names. The
uppercase functions keep the former names, and so do result elements
such as `fit$Phi` and `settings$N`.

| Former name | Current name | Functions |
|----|----|----|
| `N` | `n_obs` | [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md), [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md), [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md), [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md), [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md), [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md), [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md), [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md), [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md), [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md), [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md), [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md), [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md); also when [`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md), [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md), or [`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md) pass it to [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md) |
| `Phi` | `phi` | [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md), [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md), [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md), [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md), [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md) |
| `Lambda`, `Psi`, `R` | `lambda`, `psi`, `cormat` | [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md), [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md) |
| `p`, `k` | `n_vars`, `n_factors` | [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md) |
| `A`, `Target`, `S`, `T_init` | `a`, `target`, `s`, `t_init` | [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md) |
| `N_pop`, `N_samples` | `n_pop`, `n_samples` | [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md), [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md) |
| `alpha`, `max_iter_CD`, `eigen_type_HULL` | `alpha_cd`, `max_iter_cd`, `eigen_type_hull` | [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md) |
| `P_type` | `p_type` | [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md) |

The former names in this table still work in the `efa_*` functions. A
message gives the current name, once per session. `alpha` gives no
message.

The uppercase functions select the estimator with `method`. The `efa_*`
functions use `estimator` and do not accept `method`. In
[`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
and
[`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md),
`method` is the method for the factor scores; `"Thurstone"` is now
`"regression"`.

[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
does not have the arguments `type`, `add_ind`, and `factor_corres` of
[`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md).
Use `coefficients` to select the coefficients, and `factor_map` to
assign the variables to the group factors.

Do not abbreviate argument names. For example, `efa_fit(x, n = 3)` is an
error, because `n` matches `n_factors` and `n_obs`.

## Migrating from `EFA()` to `efa_fit()`

[`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) exposed
every estimation and rotation setting as a flat argument, which made for
a long and somewhat unwieldy signature.
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
keeps the **primary** choices — the data, factor count, sample size,
estimator, rotation, and a few others — as top-level arguments (see
[`?efa_fit`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
for the full list), and collects the **tuning** knobs into two small
control objects built by
[`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
and
[`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).

Each flat
[`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) tuning
argument now lives in one of the two controls:

| Control object | Arguments it holds |
|----|----|
| [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md) | `type`, `init_comm`, `criterion`, `criterion_type`, `max_iter`, `abs_eigen`, `start_method` |
| [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md) | `type`, `normalize`, `precision`, `order_type`, `varimax_type`, `p_type`, `k`, `random_starts` |

A few points make the translation mechanical:

- **The `type` preset feeds both controls.**
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) had a
  single `type` (`"EFAtools"`, `"psych"`, `"SPSS"`, or `"none"`) that
  governed both estimation and rotation. Pass the same `type` to each
  constructor to reproduce it. Because the two controls are independent,
  you *can* now give them different presets, but you do not have to.
- **Four arguments have a new name.** `N` is now `n_obs`, `method` is
  now `estimator`, `P_type` is now `p_type`, and `randomStarts` is now
  `random_starts`.
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)
  accepts the former names without a message.
- **Rotation-engine extras** — the criterion-specific arguments a
  rotation may take, such as `maxit`, `gam` (oblimin), or `delta`
  (geomin) — are passed through
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)’s
  `...`. It validates the names: an extra that no rotation engine can
  consume (for example `gamma`, a misspelling of oblimin’s `gam`) is
  rejected with an error, where
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)
  silently ignores it.
- **The default rotation differs.**
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  and
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  use an oblimin rotation unless you set `rotation`, while
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) and
  [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md)
  keep no rotation as their default.

The two calls below use the settings of SPSS. The old flat call and the
new control-based call give identical results:

``` r

# Old flat interface
efa_old <- EFA(cor_mat, n_factors = 3, N = 500, rotation = "promax", type = "SPSS")

# New interface: the SPSS preset travels through the two control objects
efa_new <- efa_fit(cor_mat, n_factors = 3, n_obs = 500, rotation = "promax",
                   estimate_control = estimate_control(type = "SPSS"),
                   rotate_control = rotate_control(type = "SPSS"))

# Identical numerical result
all.equal(efa_old$rot_loadings, efa_new$rot_loadings)
#> [1] TRUE
```

An individual knob is set on the control it belongs to. A flat
`EFA(..., type = "SPSS", max_iter = 500, k = 3)` becomes:

``` r

efa_fit(cor_mat, n_factors = 3, n_obs = 500, rotation = "promax",
        estimate_control = estimate_control(type = "SPSS", max_iter = 500),
        rotate_control   = rotate_control(type = "SPSS", k = 3))
```

[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
has no argument for a tuning knob, so a knob passed directly is an
error, not silently ignored:

``` r

efa_fit(cor_mat, n_factors = 3, n_obs = 500, max_iter = 500)
#> Error:
#> ! `max_iter` cannot be passed to `efa_fit()` directly.
#> ℹ The estimation and rotation tuning knobs live in `estimate_control()` and
#>   `rotate_control()`.
#> ℹ For example: `efa_fit(x, ..., estimate_control = estimate_control(max_iter = 500))`.
```

The same move — collecting flat estimation knobs into
[`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
— applies to the other functions that fit a model internally:
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
and the retention criteria that fit a model or use EFA-based eigenvalues
—
[`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
[`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md),
[`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md),
[`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
[`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
and
[`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md).
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)
is the exception: it keeps its flat estimation and rotation arguments.

## What the `type` Presets Are

`"EFAtools"`, the default, has the settings that performed best on
average in the simulations of [Grieder and Steiner
(2022)](https://doi.org/10.3758/s13428-021-01581-x). Use it for new
analyses.

`"psych"` and `"SPSS"` are the settings of principal axis factoring,
varimax, and promax in the two programs of that study (psych 2.0.12 and
SPSS 27). They are superseded: they stay available, so that you can
reproduce an earlier analysis, but they do not follow later changes in
these programs. The current
[`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) gives other
results for promax. With `rotate = "Promax"`, it does not apply a Kaiser
normalization; to get its solution, set `normalize = FALSE`:

``` r

efa_fit(cor_mat, n_factors = 3, n_obs = 500, rotation = "promax",
        estimate_control = estimate_control(type = "psych"),
        rotate_control   = rotate_control(type = "psych", normalize = FALSE))
```

A small difference stays, from the convergence tolerances of the two
implementations. With `rotate = "promax"`,
[`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) uses a different
algorithm, which EFAtools does not have.
[`?estimate_control`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
lists the values of all types.

## Comparing Results with Other Software

[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
reports some statistics on a different scale, or with a different
formula, than other programs. Check these points before you compare
numbers:

- **Model chi-square.** It is the Bartlett-corrected maximum-likelihood
  discrepancy, as in
  [`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) for ML
  and [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) for ULS and
  PAF. It is not the least-squares statistic that lavaan reports as its
  standard ULS test, so the two are not comparable.
- **CFI, TLI, and RMSEA.** On the unscaled paths they use the
  uncorrected (N - 1) scale, not the Bartlett-corrected chi-square, so
  you cannot recompute them by hand from the reported `chi`. On the
  scaled (sandwich) and FIML paths they are the robust indices
  ([Savalei, 2018](https://doi.org/10.1080/00273171.2018.1455142);
  [Savalei, 2021](https://doi.org/10.1080/00273171.2020.1717922)), built
  from the ML discrepancy at the fitted solution for every estimator,
  not from `chi`. Compare them with `cfi.robust`, `tli.robust`, and
  `rmsea.robust` of lavaan, not with its `.scaled` indices or with
  Mplus, which put the scaled chi-square into the usual formulas. With
  ML and Pearson correlations, the scaled chi-square and the RMSEA
  interval equal those of lavaan before version 0.7-3 with
  `estimator = "MLMV"` and `correlation = TRUE`. From version 0.7-3,
  lavaan fits ML correlation-structure models in the covariance metric,
  so its scaled chi-square, robust CFI, TLI, and RMSEA, and the RMSEA
  interval differ, mostly when the model fits badly. For polychoric
  correlations and for FIML, lavaan computes the interval from the
  mean-adjusted statistic, and
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  from the scaled and shifted one, so the bounds differ slightly. For
  FIML, compare with lavaan `missing = "two.stage"`. lavaan fits the
  covariance matrix, not the correlation matrix, so the values differ
  slightly. lavaan `missing = "ml"` uses a different correction (FIML-C;
  [Zhang & Savalei, 2023](https://doi.org/10.1037/met0000445)), so its
  values differ more.
- **ECVI, AIC, and BIC.** ECVI is built on the Bartlett-corrected
  chi-square plus a non-negative penalty, so it cannot be negative, and
  it differs slightly from the uncorrected Browne-Cudeck form in lavaan
  and Mplus. The AIC and BIC of lavaan and Mplus come from the
  log-likelihood with a different formula, so they are not comparable
  with those of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  which come from the chi-square.
- **RMSR and SRMR.** RMSR is the root mean square of the off-diagonal
  residuals; SRMR rescales it by a factor that depends only on the
  number of variables. The `rms` of psych uses a different divisor and
  equals RMSR / sqrt(2).
- **DWLS scaled chi-square.** It is a two-stage correction applied to
  the polychoric correlation residuals ([Browne,
  1984](https://doi.org/10.1111/j.2044-8317.1984.tb00789.x)). It is not
  identical to the WLSMV test of lavaan or Mplus, which also corrects
  for the response thresholds.
- **Unrotated loading standard errors.** They depend on the orientation
  of the unrotated solution, so a program with a different orientation
  reports different values for the same fit. The rotated loadings,
  `Phi`, the structure coefficients, the uniquenesses, and the
  communalities do not depend on it, so their standard errors are
  comparable across programs.

## Returned Objects Keep Their Legacy Classes

Migrating a call does not break code that inspects or dispatches on the
result. The renamed functions attach the **legacy class alongside the
new one**, so [`inherits()`](https://rdrr.io/r/base/class.html) checks
and S3 methods written against the old classes keep working — including
on objects saved from earlier sessions.

``` r

class(efa_new)
#> [1] "efa" "EFA"
inherits(efa_new, "EFA")
#> [1] TRUE
```

The same holds for the other direct renames:
[`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
objects still inherit `"N_FACTORS"`,
[`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md)
still inherits `"BARTLETT"`, and likewise for
[`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md),
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
[`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md),
[`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
and
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md).
The retention criteria
([`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
[`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md),
and the rest) all share the single `efa_retention` class they have
returned since EFAtools 0.8.0. And the uppercase functions themselves
keep working unchanged: an
[`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) call
returns the same result as before, now additionally classed `efa` so
that it picks up the shared methods —
[`inherits()`](https://rdrr.io/r/base/class.html) checks against `"EFA"`
are unaffected.

## Where to Next

That is the whole migration: rename the function, use the current
argument names, and move the tuning knobs into
[`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
and
[`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).
For an overview of the full analysis workflow under the `efa_*`
interface, see the
[EFAtools](https://mdsteiner.github.io/EFAtools/articles/EFAtools.md)
vignette; the individual help pages document each function’s arguments
in full.
