# Changelog

## EFAtools 1.1.0.9000

### Breaking changes

Code written for version 1.1.0 can give different numbers, stop with an
error, or read a changed result element. The section “Condition classes”
at the end lists the most important renamed and removed condition
classes.

#### New defaults

- [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
  and the recovery fits of
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  use `rotation = "oblimin"`.
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) and
  [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md)
  keep no rotation.
- [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
  [`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md),
  and
  [`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md)
  use only PCA eigenvalues; use `eigen_type = c("PCA", "SMC", "EFA")`
  for all three.
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md),
  [`KGC()`](https://mdsteiner.github.io/EFAtools/reference/KGC.md), and
  [`SCREE()`](https://mdsteiner.github.io/EFAtools/reference/SCREE.md)
  keep all three types.
- [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
  and the parallel analysis of
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  and
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md),
  use `decision_rule = "crawford"`, not `"means"`: the 95th percentile
  of the simulated eigenvalues for the first factor and the mean for the
  later factors (based on Crawford et al., 2010). If the variables have
  no common factor, `"means"` suggests one or more factors in about half
  of the samples, but `"crawford"` in only about 5%. With small samples
  and weak factors, `"crawford"` can suggest 0 factors where `"means"`
  finds a factor. Use `decision_rule = "means"` for the earlier results.
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md)
  and
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  keep `"means"`.
- [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  uses PCA eigenvalues for parallel analysis, the Hull method, the
  Kaiser-Guttman criterion, and the scree plot, not SMC, which often
  retains too many factors (Lim & Jahng, 2019). Its Hull method uses
  only the CAF and the 95th percentile of the parallel analysis (new
  argument `decision_rule_hull`; Lorenzo-Seva et al., 2011), and
  `decision_rule` applies only to `PARALLEL`.
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md)
  has the same defaults and the ML estimator.
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  and [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md)
  keep the earlier defaults.
- [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  with `cor_method = "poly"` or `"tetra"`: the default criteria no
  longer include `"EKC"`, which can suggest too many factors for these
  correlations, and now include `"PARALLEL"` for raw data (see the
  section
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)).
  Name `"EKC"` in `criteria` to run it.
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  keeps `"EKC"`, and also runs `"PARALLEL"`.
- [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md):
  the coefficients describe the sum of the raw scores when the input
  gives the standard deviations of the variables (`metric = "raw"`). Use
  `metric = "standardized"` for the earlier values.
- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  uses `mcd_alpha = 0.75`, not 0.5.
- [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)
  fits the second-order factor with the estimator of the first-order
  solution, as
  [`psych::schmid()`](https://rdrr.io/pkg/psych/man/schmid.html) does
  (`estimator = NULL`). Before, it always used PAF. With four or more
  first-order factors from ML or ULS, the general-factor loadings change
  (up to .05 in the package data).
  [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md) and
  `estimate_control(type = "SPSS")` keep PAF.
- `rotate_control(type = "psych")`, `EFA(type = "psych")`, and
  `efa_average(type = "psych")` do not apply a Kaiser normalization to
  the rotations other than varimax and promax, as in
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html). Before, they
  did, so the rotated loadings did not agree with psych (up to .5 for
  quartimax in the package data). The new default `normalize = NA` takes
  the value of the type. Set `normalize = TRUE` for the earlier results.
  The types `"EFAtools"`, `"SPSS"`, and `"none"` do not change.

#### Changed results

- The rotations `"bifactorT"` and `"bifactorQ"` always give the general
  factor as the first factor (F1). Before, the factors were in the order
  of their sums of squared loadings, so a strong group factor could come
  first. The loadings of each factor do not change, but the columns of
  `rot_loadings`, `Phi`, `Structure`, `rotmat`, and the variances can
  have another order. The functions that use these rotations change too:
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
  and [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md).
  If you saved a bifactor solution from an earlier version, compute it
  again before you print it or give it to
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md).
  For these rotations, [`print()`](https://rdrr.io/r/base/print.html)
  now says that F1 is the general factor.
- [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
  and the fits of
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md):
  with `cor_method = "poly"`, `"tetra"`, or `"kendall"` and the
  estimator PAF, ML, or ULS, the chi-square and the indices built on it
  (CFI, TLI, RMSEA, AIC, BIC, and ECVI) are `NA`, with the warning
  `efa_scaled_chisq_unavailable` (no warning in
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)).
  The normal-theory chi-square is not valid for these correlations: in a
  simulation, it rejected a correct model in 100% (tetrachoric), 33%
  (polychoric, five categories), and 0% (Kendall) of the samples. For
  polychoric and tetrachoric correlations, use `estimator = "DWLS"`, or
  ML or ULS with `se = "sandwich"`.
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md),
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md),
  and
  [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md)
  change too.
- Raw data in all functions: SPSS user-missing values (class
  `haven_labelled_spss`, from `haven::read_sav(user_na = TRUE)`) are
  missing values. Before, codes such as 99 were analyzed as scores. In
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  this also applies to the grouping variable.
- The numbers also change in these functions; see their sections:
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
  [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md),
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  (criterion rotations, fit indices, and standard errors),
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
  [`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md),
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md),
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md),
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md),
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
  [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
  [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md),
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
  and
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md).
- [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md),
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
  and
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md):
  with `cor_method = "poly"` or `"tetra"` and raw data, Bartlett’s test
  uses the Pearson correlations, and
  [`print()`](https://rdrr.io/r/base/print.html) says so. The chi-square
  of the test is not valid for polychoric correlations: in a simulation
  with independent items, the test was significant in 21% (five
  symmetric categories) to 100% (binary items) of the samples, but with
  Pearson correlations in 3 to 7%. If the matrix of the Pearson
  correlations is singular,
  [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md)
  gives an error, and in the other two functions only this test has no
  result. The new element `settings$cor_method_used` of
  [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md)
  gives the correlation that the test used.
  [`BARTLETT()`](https://mdsteiner.github.io/EFAtools/reference/BARTLETT.md)
  and
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  change too.

#### Argument names

- The arguments of the `efa_*()` functions now have lower-case names:
  - All functions with the argument `N`: `N` is now `n_obs`.
  - All functions with the argument `Phi`: `Phi` is now `phi`.
  - [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
    and
    [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md):
    `Lambda`, `Psi`, and `R` are now `lambda`, `psi`, and `cormat`.
  - [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md):
    `p` and `k` are now `n_vars` and `n_factors`.
  - [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md):
    `A`, `Target`, `S`, and `T_init` are now `a`, `target`, `s`, and
    `t_init`.
  - [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md)
    and
    [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md):
    `N_pop` and `N_samples` are now `n_pop` and `n_samples`.
  - [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md):
    `alpha`, `max_iter_CD`, and `eigen_type_HULL` are now `alpha_cd`,
    `max_iter_cd`, and `eigen_type_hull`.
- The former names still work. A message gives the current names, once
  per session. `P_type` in
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)
  (use `p_type`) now gives this message too; `alpha` in
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  gives no message. The former and the current name in one call give an
  error.
- The superseded uppercase functions
  ([`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md),
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md),
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md),
  …) keep the former names and give no message. Result elements such as
  `fit$Phi` and `settings$N` also keep their names.
- Some abbreviated argument names can now match more than one argument,
  and R then stops with an error. These are `n` and `n_` in
  [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md),
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md),
  and
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md);
  `n_` in
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md);
  `c` in
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  and
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md);
  and `m`, `p`, and `s` in
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md).
  Write the full names. The former names are not in
  [`formals()`](https://rdrr.io/r/base/formals.html): for example,
  `Vectorize(efa_power, "N")` is now `Vectorize(efa_power, "n_obs")`.

#### New errors and changed result elements

- [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md):
  `se = "np-boot"` with a correlation matrix gives the error
  `efa_boot_cormat`. `se = "sandwich"` with `use = "all.obs"` or
  `"everything"` and missing values gives the error `efa_cor_na`;
  before, the rows were dropped. A sandwich fit no longer returns
  `Gamma`. With `se = "np-boot"`, `SE`, `CI`, and `replicates` keep
  `fit_indices` only for RMSEA, CFI, and TLI, and only under the
  conditions given in the
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  section.
- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md):
  `gam`, `delta`, or `maxit` in `...` gives the error `efa_unused_dots`;
  give them to
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).
  In
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  `gam` or `maxit` in `...` gives this error (its own `delta` is the
  flag threshold; set the geomin `delta` with
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)).
  [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md):
  any argument in `...` gives this error; give the settings of the
  second-order EFA in
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).
- [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md):
  if all fits fail, the error is `efa_avg_all_failed`; before, the
  result was empty.
- [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md):
  without `reference_group`, `$alignment` keeps only `converged`,
  `iterations`, `loss`, `target`, `aligned_loadings`, `start`, and
  `procrustes`.
- [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
  and
  [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md):
  if both objects have the same item names in a different order, the
  function stops with the error `efa_item_order`. Before, the rows were
  compared by position without a message, so the differences and the
  rotated loadings were wrong. This also applies to the elements of
  named vectors in
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md),
  except with `reorder = "names"`, which matches them.
  [`COMPARE()`](https://mdsteiner.github.io/EFAtools/reference/COMPARE.md)
  and
  [`PROCRUSTES()`](https://mdsteiner.github.io/EFAtools/reference/PROCRUSTES.md)
  change too.
- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md):
  `mi_diagnostics` has new names (`F`, `df1`, `df2`, `F_null`, …), and
  `D2_chi_asymptotic` was removed. `rmsea_ci_level` is ignored (the
  RMSEA interval is a 90% interval).
- [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md):
  `settings` uses `n_vars` and `n_factors`, and `settings$has_recovery`
  was removed. An argument of the other mode gives the error
  `efa_power_wrong_mode`, and `eps0` and `eps1` in the wrong order give
  `efa_power_wrong_side` (also in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)). In
  simulation mode, an `n_obs` not larger than the number of variables
  gives the error `efa_power_input`, and the criterion variants are
  `KGC_PCA`, `PARALLEL_PCA`, and `HULL_CAF`. `n_factors` not smaller
  than `n_vars` gives the error `efa_power_bad_df`; before, for example,
  5 variables and 20 factors gave a power. A `df` that does not agree
  with `n_vars` and `n_factors` gives the error
  `efa_power_overdetermined`; before, `n_vars` and `n_factors` were
  ignored. With model error, `model_error` keeps only `method`, the
  targets, `rmsea`, `cfi`, and `df`.
- [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  refuses a `"bifactorQ"` solution (`efa_reliability_bifactor_oblique`)
  and raw data in a matrix (`efa_reliability_raw_matrix`). A `lavaan`
  fit with a negative path between latent variables in addition to the
  second-order loadings gives `efa_reliability_higher_order`; before, it
  was scored.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md):
  an invalid argument gives an error before any criterion runs; before,
  it gave a warning.
- [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)
  refuses a `"bifactorQ"` solution, and a `lavaan` solution with more
  than one second-order factor, other paths between latent variables, or
  correlated disturbances; before, it ignored these parts. A
  multiple-group `lavaan` fit gives `efa_sl_multigroup`. `L2` is a plain
  matrix with the column `"g"`, and `settings` keeps only the
  second-order EFA settings.
- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md):
  `normality$hz` and `settings$seed` were removed.
- [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md):
  with `marginals = "empirical"`, an unattainable correlation gives the
  error `efa_simulate_unattainable_cor`. With `model_error = "CB"`, a
  target RMSEA that cannot be reached always gives the error
  `efa_simulate_model_error`; before, `force_pd = TRUE` gave a
  near-singular population with a smaller RMSEA. `force_pd = TRUE` now
  needs `marginals = "VM"` or `"empirical"`. `match` is ignored, so
  `settings$match` was removed. A `phi` that is not a correlation matrix
  (the diagonal is not 1, or an eigenvalue is negative, for example
  because of a correlation of 1.2) gives the error `efa_simulate_input`,
  also in
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md);
  before, it was used.
- Input errors: a symmetric matrix with a unit diagonal and an entry
  outside \[-1, 1\] gives the error `efa_cormat_out_of_range`; before,
  it was read as raw data. An infinite value in raw data gives the error
  `efa_cor_uncomputable`. This applies to every `cor_method`, to
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md),
  and to
  [`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md).
  Before, some of them accepted the value or gave an error with a wrong
  cause.
  [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md)
  with fewer than two complete rows gives the error
  `efa_cor_no_complete_cases`; before, it said that every variable was
  constant.
- [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
  [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md),
  [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md),
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
  and
  [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md):
  raw data with missing values and pairwise deletion (the default) give
  the warning `efa_pairwise_n`. The sample size is the number of rows,
  which is larger than the number of cases behind the correlations, so
  the criteria can suggest too many factors, and Bartlett’s test can be
  significant too often. In a simulation with three factors, 15
  variables with loadings of .6, 250 cases, and 25% missing values, the
  hit rate of
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md)
  was .42 (.99 without missing values). The results do not change. The
  warning gives the smallest number of cases; as a check, use it as
  `n_obs` together with the pairwise correlation matrix.
  `settings$n_pair` of
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  and
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  gives the smallest and the largest number of cases. The uppercase
  functions change too.
- [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
  [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md),
  [`efa_map()`](https://mdsteiner.github.io/EFAtools/reference/efa_map.md),
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
  [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md),
  and
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md)
  with the CFI or RMSEA: raw data with `cor_method = "kendall"` give the
  warning `efa_kendall_reference`, because these criteria can suggest
  too few factors. They are made for Pearson correlations, but Kendall’s
  tau is closer to 0 and varies less from sample to sample. The results
  do not change. The uppercase functions change too.
- [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md)
  and the criterion `"EKC"` of
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md):
  raw data with `cor_method = "poly"` or `"tetra"` give the warning
  `efa_poly_reference`, because the empirical Kaiser criterion can
  suggest too many factors. Its reference values are made for Pearson
  correlations, but polychoric and tetrachoric correlations vary more
  from sample to sample. In a simulation with 500 cases and 15 binary
  items (15% of the answers in one category) without a common factor, it
  suggested 7 factors on average. The results do not change.
  [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md) and
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  change too.
- `cor_method = "poly"` and `"tetra"`: if one variable of a pair is
  constant in the cases with values on both (for example, a question
  asked only after one of the answers to another question), the function
  stops with the error `efa_cor_na`, as with Pearson correlations.
  Before, this correlation was about 0 or almost 1, depending on the
  order of the columns, and no message named the pair. With
  `se = "np-boot"`, a bootstrap sample with such a pair is dropped.
- Pearson, Spearman, and Kendall correlations: raw data with missing
  values and a column that is not numeric, is constant, or has no
  observed values give the error `efa_cor_uncomputable`, which names the
  column. Before, the error was `efa_cor_na`, which gave only the
  missing values as the cause. `efa_cor_na` now names the variable pairs
  without a correlation.
- A correlation matrix with row names but no column names keeps its item
  names. Before, the items were named `V1`, `V2`, and so on.
- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  and
  [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md):
  a data set with missing values gives the error
  `efa_pooled_incomplete_data`, except with `cor_method = "fiml"`.
  Before, the fit deleted the missing values (pairwise by default).
- [`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md)
  and
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  with raw data: a one-factor fit that fails gives the error
  `efa_reliability_scale_fit`, which names the scale. The error of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  is its parent.

### New functions

- [`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md)
  gives the reliability of scale scores and the item statistics from raw
  item data. It fits a one-factor ML model to each scale and gives omega
  and alpha of the sum score, and for each item omega and alpha if the
  item is deleted (Raykov, 2007). With `b_boot`, omega and alpha of each
  scale get bootstrap confidence intervals. The scales come from
  `scales` or from an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution. Missing values are handled with two-stage FIML by default.

### efa_average()

- The function excludes a solution whose rotation did not converge
  (column `rot_converged` of `implementations_grid`). Before, it
  averaged this solution.
- `rotation = "oblique"` and `"orthogonal"` no longer include the
  bifactor rotations. A mix of bifactor and other rotations gives the
  warning `efa_avg_bifactor_mixed`.
- `rotation = "oblique"` no longer includes quartimin. Quartimin is the
  same as oblimin with the default `gam = 0`, so this solution was
  counted twice, and the averages change. You can still give
  `"quartimin"` by name.
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  changes too.
- `se` gives the error `efa_se_unsupported`; before, it was taken as
  `seed`.
- New arguments `estimate_control` and `rotate_control` for the settings
  that are the same in all fits: `fiml_max_iter` and `fiml_tol` for
  `cor_method = "fiml"`, and `random_starts` and the rotation engine
  extras `maxit`, `gam`, and `delta`. The settings that change between
  the fits stay arguments of
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md).
  A control object that changes another field gives the error
  `efa_control_input`. `settings` records `fiml_max_iter`, `fiml_tol`,
  `random_starts`, and `extra_args`. The abbreviations `est` and `rot`
  now match two arguments each; write `estimator` and `rotation`.

### efa_cd()

- The data get the same checks as in the other criteria (errors
  `efa_cor_uncomputable` and `efa_cor_singular`). In `rmse_eigenvalues`,
  untested factor counts are `NA`, not 0.
- The function generates the populations faster. The results for a given
  seed are different.

### efa_fit()

- The criterion rotations (all except varimax and promax) optimize every
  random start. Before, only the five starts (ten for geominQ) with the
  lowest criterion at the start point were optimized, so a fit could
  return a worse local optimum. `rotation_diagnostics$n_optimized` now
  equals `n_starts_total`. These rotations are slower; decrease
  `random_starts` in
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  for speed. All functions that use these rotations change.
- With a scaled chi-square (`se = "sandwich"`, `cor_method = "fiml"`,
  and the pooled sandwich fit of
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)),
  CFI, TLI, and RMSEA are the robust indices (Brosseau-Liard, Savalei, &
  Li, 2012; Brosseau-Liard & Savalei, 2014; Savalei, 2018, 2021). They
  use the ML discrepancy for every estimator. They equal `cfi.robust`,
  `tli.robust`, and `rmsea.robust` of lavaan before version 0.7-3 for ML
  on Pearson correlations, and of lavaan for ULS and DWLS on polychoric
  correlations. The earlier indices (as in Mplus and the `.scaled`
  indices of lavaan) change with the non-normality of the data, so they
  do not estimate the population values. The values can change much, in
  either direction.
- With ML and a scaled chi-square, the correction applies to N times the
  ML discrepancy, as in lavaan and Mplus. Before, it applied to a
  quadratic approximation, which was up to about 70% too large for the
  baseline model. Also, `chi_unscaled` was half and `chi_scaling` double
  the correct value. The standard errors do not change.
- The sandwich standard errors (`se = "sandwich"`, and the two-stage
  standard errors with `cor_method = "fiml"`) now use the observed
  information (the Hessian of the discrepancy function) in the outer
  part of the sandwich. Before, they used the expected information,
  which is valid only when the model fits exactly. For ML and ULS, the
  new standard errors stay valid when the model does not fit exactly
  (White, 1982; Yuan & Hayashi, 2006). For DWLS, they ignore the
  variability of the estimated weights, as lavaan does. For a model that
  fits well, the standard errors change a little (for one factor on six
  DOSPERT items, up to 0.4% for DWLS and ULS and up to 1.6% for ML). For
  a model that fits badly, they change more. If the observed information
  is not positive definite, the standard errors are `NA`, with a warning
  of class `efa_se_unreliable`. The point estimates and the test
  statistics do not change.
  `estimate_control(sandwich_bread = "expected")` gives the earlier
  values. For DWLS and ULS on polychoric correlations, the standard
  errors equal those of lavaan 0.7-3 or later with `se = "robust.sem"`,
  multiplied by (N - 1)/N.
- The analytic standard errors of the unrotated loadings
  (`se = "information"` or `"sandwich"`) are `NA` only for the factors
  whose orientation is weakly determined: two factors with canonical
  variances that are close for the sample size, so that the standard
  deviation of their rotation angle is more than 0.2 radians. Before, a
  fixed gap between the canonical variances made all unrotated standard
  errors `NA`, independent of the sample size. As a result, large
  samples lost standard errors that were reliable, and small samples
  kept standard errors that were not. Without a rotation, the warning
  `efa_se_unreliable` names the factors. With a rotation, there is no
  warning, because the rotated loadings, `Phi`, and the communalities do
  not depend on that orientation. Before, this warning also showed with
  a rotation. `se = "np-boot"` applies the same rule to the covariance
  of its replicates: the bootstrap does not make these standard errors
  reliable. Thus the docs and the warning no longer recommend it for
  unrotated loadings.
- With `se = "np-boot"`, the intervals of the unrotated loadings are
  normal intervals (estimate +/- z \* SE). Near a weakly determined
  orientation, their percentile intervals moved away from the true
  values of the main loadings.
- With `se = "np-boot"`, each replicate is rotated with the requested
  rotation and matched to the sample solution. Before, it was rotated to
  the sample solution as a target, which removed the variability of the
  rotation, so the standard errors of the rotated solution were often
  too small. The rotated loadings, `Phi`, and the structure coefficients
  also get normal intervals, not percentile intervals. All these
  standard errors, intervals, and `replicates` change; the estimates do
  not. In simulations with 500 cases, the coverage of the 95% intervals
  changed from .92 to .95 for the loadings and from .86 to .91 for `Phi`
  (oblimin, factor correlations of .4), and from .80 to .95 for the
  loadings of `bifactorT`. If the factors correlate highly (.7), the
  coverage for `Phi` with oblimin stays low (.56, before .05), because
  the estimate has a bias toward zero; see
  [`?efa_fit`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).
- If `se = "sandwich"` cannot form the scaled chi-square, the chi-square
  and the indices built on it are `NA` with the warning
  `efa_scaled_chisq_unavailable` (not with `cor_method = "fiml"`).
  Before, ML and ULS kept the normal-theory values, and DWLS gave `NA`,
  both without a warning. A just-identified (df = 0) sandwich fit also
  gives `NA` for these values, but no warning.
- DWLS gives the scaled chi-square and the robust CFI, TLI, and RMSEA
  also without `se = "sandwich"`; before, they were `NA`. The fit uses
  the full covariance of the polychoric correlations, so a fit with many
  variables takes longer and needs more memory (for 90 variables and
  1000 cases, about 20 seconds and 1 GB of memory).
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  with DWLS pools these statistics with D2.
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)
  changes too.
- With many variables, `se = "sandwich"` is faster and needs less
  memory. For example, an ML fit of 90 variables and 1000 cases on
  polychoric correlations takes about 25 seconds. The results do not
  change.
- With many variables, `se = "information"` is much faster. The results
  do not change.
- `se = "np-boot"` now does more work (see the entries on the rotation
  of the replicates and on the intervals of RMSEA, CFI, and TLI). With
  Pearson correlations and complete data, a fit without a rotation takes
  about as long as before. A fit with a rotation such as `"oblimin"` or
  `"geominQ"` can take longer: for 12 variables, 500 cases, and 1000
  bootstrap samples, about 2 seconds instead of 1.4.
- You can interrupt the computation of the asymptotic covariance of
  polychoric correlations (`estimator = "DWLS"` or `se = "sandwich"`),
  which can take long with many variables or cases.
- Polychoric and tetrachoric correlations are computed more accurately,
  and those between -.5 and .5 also much faster. All functions with
  `cor_method = "poly"` or `"tetra"` change. Most correlations change by
  less than .0001, and chi-square values by about 0.001%. If a category
  is very rare, the changes can be larger: in an example with 20,000
  cases and only 2 of them in a category, a correlation changed from
  .601 to .639. The asymptotic covariance (`se = "sandwich"` and the
  weights of `estimator = "DWLS"`) can then change much more: in another
  such example, the standard error of a correlation was .004, and the
  correct value is .112.
- When an asymptotic covariance (`estimator = "DWLS"` or
  `se = "sandwich"`) drops rows with missing values, the condition
  `efa_acov_listwise` is a warning, not a message.
- PAF gives the chi-square-based fit indices, computed as for ULS,
  because a converged PAF solution is a stationary point of the ULS
  criterion (Jöreskog & van Thillo, 1971).
- With `se = "np-boot"`, the intervals of RMSEA, CFI, and TLI come from
  cases transformed to the estimated misfit (Yuan, Hayashi, &
  Yanagihara, 2007); the earlier intervals moved toward worse fit. They
  need Pearson correlations, no missing values in the analysed cases,
  and df \> 0. The other fit indices get no bootstrap intervals.
- With `se = "np-boot"`, each resample gets the checks and smoothing of
  the sample, and a resample that the sample analysis would refuse is
  dropped. Before, polychoric or pairwise correlations made ML stop or
  keep few replicates. The parallel workers also compute the resample
  correlations.
- With `cor_method = "fiml"`, the results no longer depend on the units
  or the means of the variables. Before, very different units gave `NA`
  standard errors. Correlations can change in about the fifth decimal.
- Pairwise deletion gives the warning `efa_pairwise_n`, because `N`
  overstates the cases behind each correlation.
- Raw data give the new element `item_moments`, the means and standard
  deviations of the variables in the cases that the correlations use
  (with FIML, from the EM algorithm). With polychoric or tetrachoric
  correlations, it also has the lowest and highest category codes. With
  FIML or complete-case Pearson correlations, the new element `item_sd`
  gives the standard deviations for
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md).
- With `type = "psych"`, PAF on a singular or nearly singular
  correlation matrix (condition number above about 10^8) sets the
  initial communality of a variable that is a linear combination of the
  other variables to 1, its squared multiple correlation. Before,
  [`psych::smc()`](https://rdrr.io/pkg/psych/man/smc.html) gave these
  variables values below 1, often 0, so PAF can now give results that
  are different from
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html). The message
  `efa_smc_adjusted` names these variables; the bootstrap gives one
  summary message.
- `...` is deprecated; give `gam`, `delta`, and `maxit` to
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).
  `summary(ci = "separate")` is deprecated; it does the same as
  `"auto"`.
- [`print()`](https://rdrr.io/r/base/print.html) shows chi-square, CFI,
  TLI, RMSEA, and SRMR;
  [`summary()`](https://rdrr.io/r/base/summary.html) adds AIC, BIC, and
  ECVI. CAF is not printed, because a correct model gives about 0.5, and
  is `NA` when it cannot be computed. The Heywood warning states the
  rule for ML and ULS (a uniqueness at its lower bound).

### efa_group()

- An oblique rotation uses the symmetric consensus target (Lorenzo-Seva,
  Kiers, & ten Berge, 2002), and each group keeps its own factor
  correlations. Before, the first group was the reference, so the result
  changed with the order of the groups.
- The intervals of the congruences are basic bootstrap intervals
  (Davison & Hinkley, 1997). The 95% percentile intervals were too low
  (coverage 35% in a simulation).
- The `invariance` verdict uses the congruence, not the lower limit of
  its interval (new column `phi_upper`). A congruence below .85 is
  “below fair”, not “incongruent”.
- With a bootstrap, a cell is flagged only when its difference is at
  least `delta` and its Benjamini-Hochberg adjusted p-value is below
  `1 - ci` (new columns `p_value` and `p_adjusted`). Before, about 40%
  of the cells were flagged for equal populations.
- `groups` can be a column name of `x`.
- The consensus target is now the best result from one start per group.
  Before, the iteration started only from the first group (in version
  1.1.0 for orthogonal and unrotated solutions) and could stop at a
  worse target, so the result could still change with the order of the
  groups. In a simulation with four groups of 100 cases, this occurred
  in 3 of 60 data sets, and a congruence changed by up to .47
  (`varimax`). `alignment$start` and `settings$alignment_start` give the
  group whose start was used.
- [`print()`](https://rdrr.io/r/base/print.html) says that a difference
  is the first group minus the second group, that flags without a
  bootstrap do not take the sampling error into account, and, when it
  occurs, why an interval lies above its estimate.
- An `NA` level in `groups` (from
  [`addNA()`](https://rdrr.io/r/base/factor.html)) is a missing group
  value: the rows are dropped with a warning. Before, the function
  stopped with an error.
- Duplicated item names get unique labels (`item`, `item.1`) in `flags`
  and in the plot of the differences. Before, this plot drew these items
  in one row. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  of an
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)
  result does the same; before, it stopped with an error.

### efa_hull()

- With `cor_method = "spearman"` or `"kendall"`, the internal parallel
  analysis uses these correlations for its reference data, as
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  and
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
  do. Before, it used Pearson correlations, so the function could search
  too few factors, and its result could differ from that of
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md).
  With `"kendall"`, the function is now slow: 1000 datasets can take
  several minutes; use a smaller `n_datasets`.
  [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md)
  changes too.

### efa_kgc()

- For `eigen_type = "SMC"` and `"EFA"`, the cutoff is 0, not 1, because
  these eigenvalues come from the reduced correlation matrix (Guttman,
  1954). These types now suggest more factors.
  [`KGC()`](https://mdsteiner.github.io/EFAtools/reference/KGC.md) and
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  change too, and so does
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  with `eigen_type_other = "SMC"` or `"EFA"`.

### efa_mi()

- With ML on Pearson correlations, the chi-square is pooled with D4
  (Chan & Meng, 2022), not D2, which can give much too large p-values.
  `fit_indices$pool_method` gives the method.
- The rotated solutions are aligned to the medoid imputation, not to the
  first, so the order of `data_list` has no effect.
- `ci` sets the level of the pooled intervals; `p` is deprecated.
  `target_method`, `consensus_args`, `fit_pool_method`, and
  `rmsea_ci_level` are deprecated and ignored.
- `seed` seeds the whole call once. Before, all imputations drew the
  same bootstrap samples. With `se = "np-boot"`, each imputation draws
  200 bootstrap samples unless `b_boot` is given.
- With FIML component fits, RMSEA is the mean of the robust values of
  the imputations, without an interval, and
  [`print()`](https://rdrr.io/r/base/print.html) marks the averaged
  indices as robust.
- A warning from the component fits is given once, with the imputations
  that gave it. With `se = "sandwich"`, a component warning about
  standard errors (`efa_se_unreliable`) is not given, because only the
  standard errors of the pooled fit are reported, and the pooled fit
  gives its own warning.
- The warning `efa_pooled_unrotated_se_unreliable` shows only without a
  rotation, as in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).
  It also shows when an imputation has only some `NA` unrotated loading
  standard errors (see
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)).
  Before, it showed only when all of them were `NA`, also with a
  rotation.
- With `se = "np-boot"`, the pooled unrotated loading standard errors
  are `NA` where a component fit gave `NA`, as with
  `se = "information"`. Before, the pooled replicates gave finite values
  for factors whose orientation is weakly determined. If the alignment
  of the unrotated solutions mixes the factors (the default alignment
  and `"procrustes"`), all pooled unrotated loading standard errors are
  then `NA`; with `align_unrotated = "none"`, only those of the affected
  factors.
- With `se = "np-boot"` and a rotation, the bootstrap samples are
  rotated with the requested rotation, as in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md).
  Before, they were rotated to one common target, which removed the
  variability of the rotation, so the standard errors of the rotated
  solution were often too small. The standard errors, intervals, `MI`
  values, and `replicates` of the rotated loadings, `Phi`, and the
  structure coefficients change. In simulations with 500 cases and 25%
  missing values, the coverage of the 95% intervals of the loadings
  changed from .92 to .94 (`oblimin`), from .89 to .98 (`bifactorT`),
  and from .75 to .95 (`simplimax`).
- With a rotation, the mean of the aligned solutions is rotated once
  more with the requested rotation. Before, the pooled solution kept the
  rotation of one imputation (the medoid), with its sampling error. The
  rotated loadings, `Phi`, and the structure coefficients change, and
  their intervals are centered on the new estimates. This rotation has
  no effect on the communalities, the residuals, the fit indices, the
  standard errors, and the results with `se = "sandwich"`. In
  simulations with 500 cases and 25% missing values, the root mean
  square error of `Phi` was 10 to 30% smaller. The coverage of the 95%
  intervals of `Phi` (`oblimin`, `se = "np-boot"`) changed from about
  .84 to .89 with moderate factor correlations, and from .30 to .61 with
  factor correlations of .7. It stays low there, because the estimate
  has a bias toward zero; see
  [`?efa_mi`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md).
- With `se = "np-boot"`, the elements of `MI` have the shape and the
  names of the estimates, as with `se = "information"`. Before, they
  were vectors without names. The diagonals of `Phi` and of the
  residuals are fixed, so their values are now `NA`; before, they
  entered the median FMI and RIV in the output of
  [`summary()`](https://rdrr.io/r/base/summary.html) as 0.
- `data_list` can be a `mids` object from `mice`. Before, it gave the
  error `efa_pooled_mids_input`.

### efa_nest()

- A reference model with a Heywood case gives the warning
  `efa_nest_heywood`, and the function suggests the number of factors
  that it accepted before (Achim, 2017). Before, it stopped with an
  error.
  [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md) and
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  change too.

### efa_parallel()

- `cor_method = "poly"` and `"tetra"` now work with raw data; before,
  they gave an error. The reference data are the observed data with the
  values of each variable in a random order (Garrido, Abad, & Ponsoda,
  2013; Timmerman & Lorenzo-Seva, 2011). If items are skewed in opposite
  directions, Pearson correlations often give too many factors, and
  polychoric correlations prevent this. With highly correlated factors
  and items skewed in the same direction, Pearson correlations are the
  better choice; see the details of the help page.
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md),
  and
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  change too. A correlation matrix or no data still give the error
  `efa_cor_method_unsupported`.
- `decision_rule = "crawford"` always uses the 95th percentile for the
  first factor. Before, with a `percent` other than 95, it used the
  means and gave a warning. The result then contains, and the plot
  shows, both percentiles.
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
  and the uppercase functions change too.
- [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
  (Pearson correlations) and
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md)
  draw the simulated correlation matrices from their exact distribution,
  so they are much faster for large samples. The results for a given
  seed are different, also in
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md)
  and
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md).

### efa_power()

- `lambda` or `cormat` without `mode` selects simulation mode.
- `lambda` can be an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution, as in
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md).
- With `group > 1`, the noncentrality parameter uses N - group (Steiger,
  1998), not N - 1, and the `df` from `n_vars` and `n_factors` is
  `group` times the single-group value. Before, the power was too large
  or too small.
- Above a noncentrality of 1e5, the approximation of Pearson (1959) is
  used, because
  [`stats::qchisq()`](https://rdrr.io/r/stats/Chisquare.html) is not
  accurate there.
- The warning `efa_power_small_n` shows when the sample size per group
  is not larger than `n_vars` (MacCallum, Browne, & Sugawara, 1996).
- The print of a required sample size says that it is for the RMSEA test
  only, and points to simulation mode for the recovery of the loadings
  or of the number of factors.
- In simulation mode, the hit-rate and the recovery rates are
  proportions of all replicates; a failed replicate is a miss. Before,
  the rates were too high. `hits` has the new column `mcse`.
- In simulation mode with `target_rmsea` or `target_cfi`, each dataset
  has its own model error. Before, all datasets had the same one, so the
  rates depended on one random draw, and the Monte Carlo standard error
  did not show this. For example, with 18 variables, three factors, 300
  cases, 100 datasets, and a target RMSEA of .05, the hit-rate of `EKC`
  was between .00 and .62 for 16 seeds; it is now between .11 and .22.
  The rates are now averages over the model errors, so they change, and
  the function is slower, mainly with both targets. `model_error` gives
  the mean RMSEA and CFI of the populations, and `replicates` has the
  new elements `pop_rmsea` and `pop_cfi`. Results without a target do
  not change.
- In simulation mode, recovery uses the loadings of the standardized
  variables. Before, `lambda` and `psi` of variables with different
  variances gave a recovery that was too low, for example 0 instead of
  1.

### efa_procrustes()

- The result has the class `efa_procrustes` and a short
  [`print()`](https://rdrr.io/r/base/print.html). The help page states
  that `a` must have uncorrelated factors (unrotated or orthogonal
  loadings).

### efa_reliability()

- With `metric = "raw"`, omega uses the loadings multiplied by the
  standard deviations, and alpha is the raw alpha. This changes the
  results for raw-data
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  and
  [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)
  solutions with `item_sd`, and for `lavaan` fits of continuous
  variables.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  does not change.
- Raw item data in a data frame are accepted, as in
  [`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md)
  (new arguments `scales` and `missing`). With the new argument
  `b_boot`, omega total and alpha of raw data get bootstrap confidence
  intervals of the level `ci`.
- Orthogonal and `"bifactorT"` solutions of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  are accepted.
- The warning about reversed variables (`efa_reliability_mixed_keying`)
  also applies to the variables of each group factor, and it names the
  group factor and the variables. Before, one reversed variable in a
  subscale often gave no warning, although it can decrease the omega of
  the subscale from .81 to .59.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- For an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution with `cor_method = "poly"` or `"tetra"`, a Schmid-Leiman
  solution of it, and a `lavaan` fit with ordered items, the printed
  title is “sum of latent responses”, and `settings$metric` is
  `"latent"`. Before, the title said that the coefficients describe the
  sum of the standardized scores.
- Alpha of a `lavaan` fit comes from the sample covariance matrix.
  Before, it came from the model-implied matrix, so it changed with the
  fit of the model (for the visual scale of `HolzingerSwineford1939`,
  .607, now .626).
- `phi` is matched to the loadings by the factor names, and `factor_map`
  by the variable names. Before, a matrix in another order gave wrong
  coefficients without a warning. If the names in `phi` are not the
  factor names, the function gives the error
  `efa_reliability_phi_names`. If only some row names of `factor_map`
  are variable names, it gives `efa_reliability_map_names`.
- The result has the new column `n_items`, the number of variables in
  each sum. [`print()`](https://rdrr.io/r/base/print.html) shows this
  number and explains the names of the omega columns.
- For raw data, [`print()`](https://rdrr.io/r/base/print.html) shows a
  note if the one-factor model of a scale fits poorly, as
  [`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md)
  does. `settings$poor_fit` names these scales.
- Without `factor_map`, the function assigns each variable to the group
  factor with its largest loading, unless most variables have an exact
  zero group loading. A variable without a group loading no longer goes
  to the first group factor. The result has the new attribute
  `factor_map`.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- `lavaan` fits with cross-loadings and ESEM fits are accepted. A
  Heywood case of a variable in a `lavaan` fit gives a warning, not an
  error.
- `lavaan` fits with observed covariates (for example, `g ~ age`) or
  outcomes of the factors are scored without these variables. Before,
  they gave a false error, or the variable was scored as an item. These
  models give `efa_reliability_covariate`: a bifactor or second-order
  fit with a path from a covariate to a factor other than the general
  factor, and any fit in which an item has a regression path or a
  covariance with a covariate. With `conditional.x = TRUE`, the
  model-implied variances include the share of the covariates.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- In a `lavaan` fit, a residual variance that the model fixes at 0 (for
  example, of a single indicator) is not a Heywood case. Before, it gave
  the error `efa_reliability_heywood`. If such a variable has a loading
  of 1, the H index of its factor is 1. A factor variance fixed at 0
  gives `efa_reliability_na_loadings`; before, it gave an unclassed
  error.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- The whole-scale omega subscale counts all group-factor loadings, so
  omega total is omega hierarchical plus omega subscale.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- A correlated-factors solution gives no omega subscale (Rodriguez et
  al., 2016).
- `g_load`, `s_load`, `var_names`, and `pattern` are deprecated; give
  one matrix in `model`.

### efa_retain()

- With `cor_method = "poly"` or `"tetra"`, `CD` uses Pearson
  correlations (Ruscio & Roche, 2012).
- All skipped criteria share one warning, and all failed criteria share
  one more.
- [`print()`](https://rdrr.io/r/base/print.html) shows the notes of the
  criteria, for example the decision rule of the parallel analysis, or
  the Heywood case that stopped `NEST`. Before, only the print of the
  single criterion showed them.
- `show_progress` defaults to
  [`rlang::is_interactive()`](https://rlang.r-lib.org/reference/is_interactive.html),
  so the running criterion shows in an interactive session.

### efa_schmid_leiman()

- Direct loadings of the general factor of a `lavaan` solution are kept.
  Before, they were dropped.
- The group factors keep the order and the names of the input solution.
  [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md) changes
  too.
- The result of an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution, or of a `lavaan` fit with ordered items, has the new element
  `cor_method_used`, the type of the correlations.
- For a `lavaan` solution, `g_name` defaults to `NULL` (the factor that
  loads on the other factors), and `orig_R` is the correlation matrix of
  the fit.
  [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md) keeps
  `g_name = "g"`.
- With two first-order factors, the two second-order loadings have the
  same absolute value, and their product is the factor correlation, as
  in [`psych::schmid()`](https://rdrr.io/pkg/psych/man/schmid.html).
- A `lavaan` solution with observed covariates of the general factor
  (for example, `g ~ age`) or observed outcomes of the factors is
  transformed. Before, it gave a false Heywood error. An observed
  variable that covaries only with an item is not part of the solution.
  Other paths of observed variables give `efa_sl_covariate`.
- In a `lavaan` solution, a residual variance that the model fixes at 0
  (for example, of a single indicator) is not a Heywood case. Before, it
  gave `efa_sl_heywood`. A negative factor variance gives
  `efa_sl_heywood`, not `efa_sl_na_loadings`. A factor variance fixed at
  0 gives `efa_sl_na_loadings`; before, it gave an unclassed error.

### efa_scores()

- For an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution from raw data, new data are standardized with the means and
  standard deviations of the fitted sample, not with their own. Before,
  the scores of each new data set had a mean of 0, also for a selected
  group, such as the cases with the highest values. One new case can now
  be scored, and a constant or empty variable in new data is no longer
  an error. For the data of the fit itself, the scores do not change,
  except with missing values and listwise deletion, `se = "sandwich"`,
  or DWLS: the means and standard deviations now come from the complete
  cases. A loading matrix, a fit from a correlation matrix, an
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  solution, or a fit saved by an earlier version still uses the mean and
  standard deviation of `x`.
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  changes too.
- The variables in `x` must therefore have the units and the category
  codes of the data of the fit. Before, a different unit or coding had
  no effect. For a polychoric or tetrachoric fit, category codes outside
  the range of the fit give the warning `efa_scores_coding`, for example
  if the fit used ordered factors with the labels 0, 1, 2 (codes 1,
  2, 3) and `x` has the labels.
- Extra columns of `x` can have any type, for example a text ID. The
  error `efa_scores_bad_x` names the model variables that are not
  numeric. A wrong number of columns without names gives the error
  `efa_scores_x_dim`.
- The warning `efa_scores_cor_method` now says that the determinacies of
  a polychoric or tetrachoric fit refer to the latent responses, not to
  the returned scores. It is also given with `rho`; before, it told you
  to use `rho`, which does not solve the problem.
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  changes too.
- The help page has new advice for scores in a later linear regression:
  regression scores if the factors are the only predictors, and Bartlett
  scores if a factor is the outcome (Skrondal & Laake, 2001). Before, it
  recommended Bartlett scores for both.
- For a fit with `cor_method = "fiml"`, regression scores are also given
  for cases with missing values, from their observed variables. The
  means and standard deviations of the fit are the FIML estimates, as in
  `lavaan::lavPredict(newdata)`, so the scores of complete cases also
  change a little, and the warning `efa_scores_cor_method` no longer
  occurs for such a fit. `settings$n_partial` counts the cases scored
  from their observed variables only.
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  changes too.
- `method = "Harman"` uses Harman’s (1976) weights,
  `Lambda (Lambda' Lambda)^-1`, not `Sigma^-1 Lambda` (as in
  [`psych::factor.scores()`](https://rdrr.io/pkg/psych/man/factor.scores.html)),
  which can give negative score correlations for correlated factors. The
  `guttman` index uses the regression determinacy for every `method`.
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  changes too.

### efa_screen()

- The function detects outliers with the deterministic DetMCD algorithm;
  `seed` is deprecated. If a variable has fewer than ten distinct
  values, no case is flagged.
- `$per_item` and the printed table give the skewness and the excess
  kurtosis of each variable (`skewness` and `kurtosis`; 0 for a normal
  distribution). They are the values of `psych::describe(type = 2)`.
- The Henze-Zirkler test was removed. With `cor_method = "poly"` or
  `"tetra"`, the normality tests are skipped.
- The recommendations give the percentage of missing values, the number
  of complete rows, and, with pairwise deletion, the number of cases
  behind each correlation. Before, data without any complete row could
  get only the line that they are suitable.
- The recommendation to check the coding of a variable comes first, and
  it says that codes for missing values, such as -99, must be `NA`.
- Variables with a near linear dependency are no longer called variables
  with little shared variance. The multicollinearity recommendation
  names them.
- The multicollinearity recommendation names the variables, and the
  report is shorter.

### efa_simulate()

- With `marginals = "empirical"`, each dataset is a new draw of
  independent cases (Cario & Nelson, 1997). Before, the datasets varied
  less than samples do, so recovery looked too good. `n_factors` is
  deprecated.
- With model error, the achieved RMSEA and CFI in `model_error` are
  those of the best-fitting factor model (the minimum ML discrepancy,
  Browne & Cudeck, 1992), which an ML EFA estimates. Before, `"TKL"` and
  `"WB"` gave the misfit of the specified model, which is larger.
  `"TKL"` now gives the target RMSEA or CFI for the best-fitting model.
  Thus, the populations for a given seed change, and the results of
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  change too. `"WB"` now gives values near the target.
- `match` is deprecated and ignored, because the simulated data do not
  depend on it. Before, `match = "polychoric"` with non-normal marginals
  gave an error. Polychoric correlations reproduce the population only
  with `marginals = "normal"`.
- With `marginals = "IG"` and `categories`, the warning
  `efa_simulate_threshold_fallback` says that the category proportions
  can be different from the requested ones (for example, .56 instead of
  .50). The data do not change.
- The printed summary shows the number of categories of ordinal data.
  The empty-category warning shows the number of datasets with an empty
  category.
- `lambda` can be an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution: its rotated loadings (unrotated without a rotation), and its
  factor correlations unless `phi` is given.

### Other changes

- The presets `type = "psych"` and `type = "SPSS"` are superseded. They
  stay available without a warning, but they do not follow later changes
  in psych and SPSS.
  [`?estimate_control`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  lists their values.
- Printed output uses fixed notation, a “.” decimal mark, and the usual
  number of decimals, also if `options(scipen)` is negative,
  `options(OutDec)` is not “.”, or `options(digits)` is not 7.
- The line with Bartlett’s test
  ([`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md))
  and the lines with Mardia’s tests
  ([`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md))
  wrap on a narrow console. A line break does not occur in a statistic
  or a p-value. A p-value below .05 that rounds to .05 shows as “\<
  .05”.
- The loading tables no longer show loadings above 1 in red; `h2` and
  `u2` are red for a Heywood case (new argument `heywood` of
  [`format()`](https://rdrr.io/r/base/format.html)).
- Spearman correlations of data without missing values are much faster.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html) of a loading
  matrix (for example, `fit$rot_loadings`, or the `sl` element of
  [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md))
  give one column per factor, and
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) accepts
  the matrix. Before, all loadings were in one column, and
  [`write.csv()`](https://rdrr.io/r/utils/write.table.html) of this data
  frame gave an error.
- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md),
  and
  [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md)
  print p-values with three decimals and without the leading zero, as
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  does (`p = .050`, before `p = 0.05`).
- The errors for two argument names of
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html) name the cause:
  `rotate = "oblimin"` in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
  and
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  (use `rotation`), and `nfactors` in
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  (use `n_factors`).
- Plots of the eigenvalues label only some of the factors if the labels
  would overlap, and the legend of
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
  says “95th percentile”, not “95 Percentile”. The plot of
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
  has no x-axis title; before, it was “Compared Variables”.
- [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
  accepts
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solutions and compares their loadings.
  [`coef()`](https://rdrr.io/r/stats/coef.html) gives the loadings of an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution; [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  gives the error `efa_plot_unsupported`.
- Raw data no longer give the message that the correlations are computed
  from them
  ([`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md),
  [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md),
  and the retention criteria).
- Loading tables show variable names up to a third of the console width,
  at least 10 characters (`max_name_length = NULL`); before, 10
  characters.
- Loading tables also abbreviate long variable names with non-ASCII
  characters, such as umlauts, if the cut names would be equal. Before,
  these names were cut and numbered, so the end of the name was not
  visible. Names in a script without lower-case letters, such as
  Chinese, are still cut and numbered, and so are names with too many
  words for the width. `name_style = "abbreviate"` no longer gives a
  warning for them.
- If the sample has no more cases than variables, the singular-matrix
  error now says so also in
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md),
  [`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md),
  and the retention criteria.
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  refuses raw data in a matrix also with no more rows than columns.
- `efa_compare(na.rm = TRUE)` matches the columns by congruence on the
  rows without missing values, if there are more such rows than columns;
  before, a missing value gave an error.
- Clearer errors:
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  with `se = "information"` and Spearman or Kendall correlations tells
  you to use `se = "np-boot"`, and names `"MINRES"` if you gave it. With
  a correlation matrix, the errors on `se` say which standard errors are
  possible.
  [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
  with a fit as the first argument tells you the order of the arguments.
- If you give an
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md)
  result to a function that needs data, the error tells you to use its
  `data` or `population` element.
- psych is no longer a hard dependency (it moved to Suggests). The
  results do not change, except for PAF with `type = "psych"` on a
  singular or nearly singular correlation matrix (see the
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  section).
- The help page of `WJIV_ages_3_5` names the variable `PHNPRO`
  (Phonological Processing). Before, it called this variable `LETPAT`.

### Condition classes

This section is for code that handles errors, warnings, or messages by
their class.

- Argument errors have the class `efa_invalid_argument`.
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  checks `gam`, `delta`, and `maxit` (error `efa_rotation_arg`).
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  `criterion = 1` gives the error `efa_control_input`, not
  `efa_criterion_too_large`.
- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md):
  the error `efa_pooled_bad_p` is now `efa_pooled_bad_ci`.
- [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md):
  an unrotated solution with two or more factors gives
  `efa_reliability_not_rotated`, not `efa_reliability_not_oblique`. A
  negative variance of a factor, or a free one estimated at 0, gives
  `efa_reliability_factor_heywood`, not `efa_reliability_heywood`, which
  is now a warning.
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  changes too.
- [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md):
  an invalid `phi` gives the errors `efa_sl_phi_dim`,
  `efa_sl_phi_nonfinite`, `efa_sl_phi_names`, `efa_sl_phi_symmetric`,
  and `efa_sl_phi_correlation`, not `efa_scores_matrix_*`.
- These errors were removed, because the arguments are ignored:
  `efa_pooled_bad_ci_level` and `efa_simulate_match_conflict`.
- These warnings and messages were removed: `efa_caf_failed`,
  `efa_cor_from_data`, `efa_cor_sparse_cells`,
  `efa_group_delta_ambiguous`, `efa_group_oblique_reference`,
  `efa_hull_min_factors`, `efa_map_truncated`, `efa_pooled_ci_ignored`,
  `efa_reliability_few_loadings`, `efa_reliability_g_second_order`,
  `efa_reliability_no_general_factor`, `efa_reliability_single_factor`,
  `efa_screen_mcd_fallback`, `efa_screen_no_hz`, `efa_sl_phi_specified`,
  `efa_sl_second_order_loadings`, `efa_suitability_no_n`, and
  `efa_type_override`.

## EFAtools 1.1.0

CRAN release: 2026-08-21

### Comparing and Averaging Solutions

- [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
  now saves [`print()`](https://rdrr.io/r/base/print.html),
  [`format()`](https://rdrr.io/r/base/format.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) display
  settings, and reuses them.

- [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)’s
  `are_equal` now returns `NA`, not `0`, when the compared values differ
  before the decimal point.

- [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)’s
  elementwise differences are now signed.

- `efa_compare(reorder = "congruence")` now also matches the sign of
  single-factor solutions.

- Fixed
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)’s
  handling of missing loadings. This previously inflated `diff_corres`
  and `diff_corres_cross`.

- Fixed a bug that could trigger spurious warnings from
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)’s
  progress bar.

### Data Screening and Simulation

- Fixed two bugs in
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)’s
  outlier detection. Both could give an incorrect or less robust result.

- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)’s
  multicollinearity verdict is now based on the condition index alone,
  following Belsley (1991).

- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  now withholds an uninformative Henze-Zirkler p-value instead of
  reporting an exact 0 or 1.

- Mardia’s skewness and kurtosis in
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  now use small-sample corrections.

- [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md)
  gains `missing_vars`, to restrict missingness to selected variables.

- Fixed
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md)’s
  reported `population` under `marginals = "VM"` and `force_pd = TRUE`.

### Factor Retention

- The `type` argument of
  [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md)
  and `ekc_type` of
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  no longer have any effect: the empirical Kaiser criterion now always
  follows Braeken and van Assen (2017). Suggested factor counts can
  differ from earlier results.

- [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md)
  results can now be plotted.

- [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
  now shares simulated reference data between `"PCA"` and `"SMC"`,
  roughly halving simulation time. Results for a given seed can differ
  from before.

### Input Validation and Correlation Handling

- `efa_*` arguments with fixed choices are now case-insensitive and
  accept unambiguous abbreviations.

- Correlation matrices supplied as data frames are now recognised and
  analysed correctly.

- Correlation-matrix smoothing now consistently returns a
  positive-definite matrix.

### Missing Data and Multiple Imputation

- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)’s
  `rmsr_upper` argument is deprecated and no longer used.

- With `target_method = "consensus"`,
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)’s
  pooled result no longer depends on the order of `data_list`. Results
  can differ from earlier versions.

- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)’s
  pooled RMSEA is now capped at 1, and its confidence interval is
  withheld when it excludes the point estimate.

- An
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  solution now reports the Heywood status of each imputation, in
  `mi_admissibility`.

- A `cor_method = "fiml"` fit with analytic standard errors now
  withholds loading standard errors when the rotation is weakly
  determined, matching the other standard-error methods.

### Model Estimation

- The `"uls"` estimator now minimises the full residual, including the
  diagonal, matching its analytic gradient. Results can shift for
  over-factored models.

- Starting values for the `"paf"`, `"ml"`, and `"uls"` estimators are
  now kept within \[0, 1\], matching
  [`psych::smc()`](https://rdrr.io/pkg/psych/man/smc.html).

- [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  gains `fiml_max_iter` and `fiml_tol`, to control the FIML algorithm.

- A `cor_method = "fiml"` fit now reports its convergence status in a
  new `fiml` component, and warns if it does not converge.

- An RMSEA confidence interval that cannot be computed is now reported
  as `NA`, instead of stopping the fit.

### Ordinal Correlations

- Perfectly ordered polychoric or tetrachoric pairs are now reported as
  `0.9999`/`-0.9999`, with a warning.

- Binary pairs with an empty response cell now use a margin-preserving
  continuity correction.

- Unavailable asymptotic variances for polychoric or tetrachoric pairs
  are now reported as `NA`, and affected robust standard errors are
  withheld.

- Rare response patterns in strongly correlated pairs are now handled
  more accurately. They less often block `DWLS` or robust standard
  errors.

### Power Analysis

- [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  with `group > 1` now always solves for a whole-number sample size per
  group.

- In simulation mode,
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  now reports `NA`, not a misleading hit rate, when a retention
  criterion never gives a suggestion.

- In simulation mode,
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  now rejects a `p` that disagrees with the population model, instead of
  silently replacing it.

### Printed Output

- Truncated variable names that would collide in loading tables are now
  abbreviated and numbered, so they stay distinguishable.

- [`print()`](https://rdrr.io/r/base/print.html)/[`format()`](https://rdrr.io/r/base/format.html)
  for Schmid-Leiman loading matrices now honour `max_name_length`,
  `name_style`, `sort_loadings`, and `max_factors_per_block`.

### Reliability and Factor Scores

- [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  and
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  now compute every omega total from the model’s full implied common
  variance, including cross-loadings and contributions from other group
  factors. Results can change for solutions with cross-loadings.

- The whole-scale row of a correlated-factors solution is now labelled
  `"total"`, not `"g"`/`"general"`, which implied a general factor such
  solutions do not have.

- [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  now recognises several solution types correctly, including
  Schmid-Leiman tables and single-factor solutions, which were
  previously misclassified, mislabeled, or refused.

- [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
  and
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  with `method = "Bartlett"` or `"Anderson"` now stop on a communality
  at or above 1, instead of returning unusable weights.

- [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
  and
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  now reject scoring data with a constant, infinite, or too-short
  variable, instead of silently returning `NaN` scores.

### Rotation

- Oblique rotations, including
  [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md),
  now refuse a nearly singular transformation matrix at every step.
  Results can differ for near-degenerate solutions.

- A gradient-projection rotation is now reported as converged only when
  its projected gradient meets tolerance. Convergence flags can differ
  from before.

### Standard Errors

- `efa_fit(se = "sandwich")` now withholds standard errors and
  confidence intervals when a Heywood case occurs.

- Bootstrap output now reports the number of usable replicates when
  fewer than requested are available.

- Analytic standard-error output now includes factor and variable names
  in `SE$Phi` and `vcov_unrot_loadings`.

## EFAtools 1.0.0

CRAN release: 2026-07-23

### New Interface

- The recommended interface now consists of lowercase `efa_*` functions,
  with estimation and rotation settings defined through
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  and
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).

- The existing uppercase functions remain available without warnings, so
  current scripts continue to work, but new features will generally be
  added only to the `efa_*` interface.

- Estimators, rotations, retention criteria, scoring methods, and
  presets can now be specified without matching capitalization exactly,
  while results continue to store and display the standard spelling.

### Changes When Using the `efa_*` Interface

- The `efa_*` functions now report an error for unused, misspelled, or
  misplaced arguments instead of silently ignoring them.

- Estimation and rotation options such as convergence settings,
  iteration limits, and rotation parameters should now be supplied
  through
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  or
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).

- Factor-retention functions always fit unrotated models and therefore
  reject rotation settings that would not affect the retention result.

- The estimator argument is now named `estimator` rather than `method`,
  and rotation arguments use the names `p_type` and `random_starts`
  rather than `P_type` and `randomStarts`.

- [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  requires the full argument name `max_iter_CD`, because the shorter
  form `max_iter` is no longer matched automatically.

- The second-order estimation preset for
  [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)
  is now specified with `estimate_control(type = ...)`.

- Control objects are validated when they are created, allowing invalid
  settings to be detected before a model is fitted.

### Reproducibility

- A supplied `seed` now controls the complete analysis, including random
  rotation starts, bootstrap samples, group-specific fits, and model
  averaging where applicable.

- [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)
  now has a `seed` argument and produces the same result regardless of
  the number of parallel workers.

- Seeded results from
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md)
  and
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md)
  no longer depend on the parallel-processing setup.

- Because random-number handling and several calculations were
  corrected, the same seed may produce different results than in earlier
  versions for
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md),
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md),
  and some
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md)
  settings.

### Standard Errors and Fit Statistics

- `efa_fit(se = "information")` now returns `NA` with an
  `efa_se_unreliable` warning when standard errors for unrotated
  loadings cannot be estimated reliably, such as for Heywood cases or
  poorly distinguished factors.

- Information-based standard errors are now calculated for correlation
  matrices rather than covariance matrices, improving their accuracy and
  agreement with sandwich and bootstrap estimates.

- Information-based standard errors are now supported only with Pearson
  correlations and FIML; use `se = "sandwich"` for polychoric,
  tetrachoric, or rank correlations.

- FIML-based analytic standard errors now use the same small-sample
  scaling as the package’s other standard errors and fit statistics.

- [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  no longer reports AIC, BIC, or ECVI when these measures are not
  meaningful for the underlying fitted models.

### Multiple Imputation and Group Comparisons

- The pooled unrotated solution from
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  no longer depends on the order of the imputed datasets.

- Pooled unrotated loadings from
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  now use the same orientation conventions as a regular
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  result, making the two easier to compare.

- These changes can affect unrotated loadings, their standard errors,
  and statistics derived from them, but rotated solutions and their fit
  indices remain unchanged.

- Consensus results from
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)
  no longer depend on the order in which groups are supplied, so
  congruences, loading differences, salience classifications, and
  invariance conclusions are now stable across group orderings.

### Factor Retention and Rotation

- Fixed a regression in the revised MAP criterion, which could
  previously suggest an incorrect number of factors.

- [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md)
  now rejects polychoric and tetrachoric correlations because its tests
  and fit measures are not valid for these inputs.

- Rotated factors are now labelled `F1`, `F2`, and so forth according to
  the variance they explain, rather than inheriting labels that could
  change with the random seed.

- Rotation diagnostics now distinguish between the total number of
  starting solutions and the number that were fully optimized; code
  using `n_starts` should use `n_starts_total` or `n_optimized` instead.

- Criterion-based rotations now respect the specified `maxit` limit
  during every stage of the optimization.

### Model Averaging

- [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)
  no longer prints `NaN%` when no models converge and now clearly states
  which fitted models are included in each reported rate.

- Named presets such as `"SPSS"`, `"psych"`, and `"EFAtools"` now use
  their intended iteration limits, so models that exceed those limits
  are marked as non-converged and excluded from the average.

### Data Simulation

- Cudeck–Browne model-error simulations are now reproducible across
  computing platforms and numerical libraries, although a given seed
  will produce different populations than in earlier versions.

- With `marginals = "VM"`, categorized data now reproduce the requested
  category proportions more accurately, with a warning when the
  requested thresholds cannot be transformed safely.

- The documentation now clarifies that `match = "thresholds"` and
  `match = "polychoric"` produce the same data for normal marginals, and
  the selected value is now stored in the result settings.

- The documentation now explains the missing-data mechanism produced by
  `missing = "MAR"` and the residual bias it may create for analyses
  based only on the observed data.

- The documentation now explains that `model_error = "WB"` generally
  produces a larger RMSEA for the generating model than the requested
  target.

### Input Validation and Correlation Handling

- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  now handles collinear or nearly collinear variables without failing
  during its outlier checks.

- Polychoric covariance calculations now handle sparse or nearly
  perfectly associated response tables more consistently, allowing DWLS
  analyses to continue while warning about problematic variable pairs.

- Covariance matrices supplied where raw data or a correlation matrix is
  expected are now rejected with a message suggesting
  [`cov2cor()`](https://rdrr.io/r/stats/cor.html).

- Polychoric and tetrachoric correlations now require ordered factors or
  numeric response codes, preventing character or unordered-factor
  levels from being interpreted in alphabetical order.

### Power Analysis and Factor Scores

- [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  now clearly documents that `N` is the total sample size across groups
  and returns the corresponding sample size per group in `N_per_group`.

- Simulation-based power summaries now distinguish structure-recovery
  rates from the underlying Tucker congruence values.

- The documentation for
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  now correctly describes `R2` as squared factor-score determinacy.

## EFAtools 0.8.0

CRAN release: 2026-07-07

### New Functions

- [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)
  performs multi-group EFA.
- [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md)
  to conduct power analysis (analytic power based on RMSEA and
  simulation based power analysis).
- [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  to calculate various reliability indices.
- [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  to screen data for multivariate normality and suitability for factor
  analysis.
- [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md)
  to simulate data with various distributions and missing data
  mechanisms.

### Changes to Functions

- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  - gains `cor_method = "fiml"` for raw data with missing values.
  - gains `se = "sandwich"` and `se = "information"`.
  - renamed the top-level fields `boot.SE`, `boot.CI`, and `boot.arrays`
    on `EFA` objects to `SE`, `CI`, and `replicates`, as the old names
    are no longer accurate given the additional SE implementations.
  - All criterion-based rotations are now computed by a built-in
    gradient-projection rotation engine instead of the `GPArotation`
    package. The rotated solutions are numerically equivalent but
    implemented in C++ for speed to allow high numbers of random starts.
  - The default number of random starts for the rotation in
    [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)
    (`randomStarts`) has been raised from 10 to 100, making local minima
    less likely for the rotation criteria that are prone to them.
  - additionally reports the Tucker-Lewis index (TLI, also called the
    non-normed fit index), the expected cross-validation index (ECVI),
    and the standardized root mean square residual (SRMR)
  - gains a `seed` argument and now fits the non-parametric bootstrap
    replicates (`se = "np-boot"`) in parallel across replicates via the
    `future` framework.
  - now has a [`summary()`](https://rdrr.io/r/base/summary.html) method
    that prints the full, detailed solution (loadings with communalities
    and uniquenesses, explained variances, fit indices, and residuals);
    [`print()`](https://rdrr.io/r/base/print.html) now gives a more
    compact overview.
- [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  gains `cor_method = "fiml"` (passed to
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)).
- [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md):
  - now dispatches its multiple-imputation standard-error pooling
    automatically by the standard-error method of its component fits:
    Rubin’s rules for the information method (with Wald confidence
    intervals), the two-stage pooled-inputs (MI2S) approach for the
    sandwich method, and the existing bootstrap pooling for the
    non-parametric bootstrap method.
  - Renamed the top-level field `boot.MI` to `MI`.
  - now defaults to `target_method = "first_target"`, which aligns every
    imputation to the first imputation’s rotated solution with a single
    Procrustes rotation. For orthogonal rotations this reaches the same
    pooled estimate as `"consensus"` with substantially less work.
    `"consensus"` (Generalized Procrustes Analysis of the
    imputation-specific rotated loadings) is still available as an
    opt-in for orthogonal rotations, and now raises a classed condition
    (`efa_consensus_oblique_unsupported`) when combined with an oblique
    rotation, because the iterated-oblique-Procrustes centroid can drift
    to degenerate targets.
- `cor_method` now accepts `"poly"` and `"tetra"` to compute polychoric
  and tetrachoric correlations from raw ordinal (respectively binary)
  data, using a two-step estimator with no empty-cell continuity
  correction. Supported by
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md)
  (including its non-parametric bootstrap),
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md),
  the suitability tests
  [`KMO()`](https://mdsteiner.github.io/EFAtools/reference/KMO.md) and
  [`BARTLETT()`](https://mdsteiner.github.io/EFAtools/reference/BARTLETT.md),
  and the retention criteria
  [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md),
  [`KGC()`](https://mdsteiner.github.io/EFAtools/reference/KGC.md),
  [`MAP()`](https://mdsteiner.github.io/EFAtools/reference/MAP.md),
  [`SCREE()`](https://mdsteiner.github.io/EFAtools/reference/SCREE.md),
  [`SMT()`](https://mdsteiner.github.io/EFAtools/reference/SMT.md), and
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md).
  The criteria that compare the data against simulated continuous
  reference data
  ([`CD()`](https://mdsteiner.github.io/EFAtools/reference/CD.md),
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md),
  [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md),
  and
  [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md)) do
  not support `"poly"` / `"tetra"` and signal an error.
- The factor-retention functions
  [`CD()`](https://mdsteiner.github.io/EFAtools/reference/CD.md),
  [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md),
  [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md),
  [`KGC()`](https://mdsteiner.github.io/EFAtools/reference/KGC.md),
  [`MAP()`](https://mdsteiner.github.io/EFAtools/reference/MAP.md),
  [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md),
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md),
  [`SCREE()`](https://mdsteiner.github.io/EFAtools/reference/SCREE.md),
  and [`SMT()`](https://mdsteiner.github.io/EFAtools/reference/SMT.md)
  now return objects of a common `efa_retention` class with shared
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
- [`COMPARE()`](https://mdsteiner.github.io/EFAtools/reference/COMPARE.md)
  objects now have a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method that
  returns a `ggplot` object. The plot is no longer drawn as a side
  effect of [`print()`](https://rdrr.io/r/base/print.html).
- Console output (the `print`, `summary`, and `format` methods) is now
  produced with the `cli` package, and the messages, warnings, and
  errors emitted across the package are now S3-classed conditions, which
  makes them easier to handle programmatically.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md),
  [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md), and
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  now accept `method = "MINRES"` as a synonym for `method = "ULS"`.
  Minimum residual and unweighted least squares are two names for the
  same estimator and return identical results.

### Bug Fixes

- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) and
  [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md):
  The comparative fit index (CFI) now floors the model and baseline
  noncentralities at zero before taking their ratio (Bentler, 1990), so
  it is no longer deflated toward zero when the baseline (independence)
  model fits comparatively well. The value is unchanged for well-fitting
  models and now matches `lavaan`. CFI can change for solutions in which
  the baseline model does not misfit much.
- [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md):
  Corrected and extended the pooled chi-square-based model-fit indices.
  The D2 average relative increase in variance is now centred on the
  mean of the square-root statistics (Li, Meng, Raghunathan & Rubin,
  1991), removing a one-sided inflation of the pooled chi-square, RMSEA,
  and CFI. Bootstrap/MI confidence intervals for the pooled fit indices
  are now the Rubin-Wald multiple-imputation summaries; a miscalibrated
  bootstrap-percentile interval (obtained by re-running the pooling
  algorithm over matched replicate indices) was removed, as was a
  mislabeled pooled `Fm`.
- [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md):
  When every averaged solution fails (all runs error, fail to converge,
  or are Heywood cases), the function now returns an empty (`NA`)
  averaged result instead of erroring or averaging an empty set.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md) with
  `method = "PAF"`: the reported number of iterations (`iter`) is now
  the number of iterations actually performed; it was previously one too
  high. The loadings, communalities, and convergence status are
  unchanged.
- `ULS` extraction: the minimised objective is now the sum of squared
  off-diagonal residuals, consistent with its analytic gradient and the
  reported minimum (`Fm`). The diagonal residuals were previously
  included in the objective but not in its gradient. The fitted loadings
  are unchanged to within optimiser tolerance.
- [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md) and
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  A failed eigendecomposition of a degenerate simulated matrix now
  raises a clear error instead of resulting in undefined behaviour.
- The chi-square model-fit statistic is now the Bartlett-corrected
  maximum likelihood discrepancy evaluated at the model-implied
  correlation matrix, for both `ML` and `ULS` extraction. For
  `method = "ML"` this matches
  [`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) and
  [`psych::fa()`](https://rdrr.io/pkg/psych/man/fa.html); the
  small-sample Bartlett correction was previously omitted. For
  `method = "ULS"` it is now a proper chi-square-distributed statistic
  matching `psych::fa(fm = "minres")`; previously the least-squares
  residual sum of squares was multiplied by `N - 1` and read as if it
  were Wishart-distributed, which produced an invalid p-value. The
  independence (baseline) model used for the CFI is rescaled onto the
  same discrepancy scale. Consequently the p-value, CFI, RMSEA (and its
  confidence interval), AIC, and BIC change for ML and ULS solutions,
  and the number of factors suggested by
  [`SMT()`](https://mdsteiner.github.io/EFAtools/reference/SMT.md) and
  [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md) may
  change for these methods.
- [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  The percentile reference eigenvalues are now computed with
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html),
  correcting a slight off-by-one in the previous indexing.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md): For
  oblique rotations, the factor intercorrelations (`Phi`), the structure
  matrix, and the explained variances are now reflected and reordered
  consistently with the rotated loadings. Previously, when a factor was
  reflected to a positive orientation the factor intercorrelations were
  not sign-adjusted (so the structure matrix and reported correlations
  did not match the loadings), and with `order_type = "ss_factors"` the
  factor intercorrelations were not reordered at all.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md): The
  returned rotation matrix (`rotmat`) is now reflected and reordered
  consistently with the rotated loadings, for both orthogonal and
  oblique rotations, so that the rotated loadings can be reconstructed
  from the unrotated loadings and `rotmat`. Previously the sign
  reflection was not applied to it and its factors were left in a
  different order, so this reconstruction did not hold whenever a factor
  was reflected or reordered.
- [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md):
  The convex-hull elimination now tests every triplet of adjacent
  solutions, including the one formed by the last interior solution.
  Previously this final triplet was skipped, so a solution lying below
  the line connecting its neighbours could remain on the hull. This can
  change the number of factors suggested by
  [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md)
  (and hence by
  [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)).
- [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md):
  When the test accepts every eigenvalue it examines (no empirical
  eigenvalue falls at or below its reference within the search range),
  it now retains that last accepted model rather than the model with one
  fewer factor. The search range is also bounded so that the reference
  model fitted at each step stays over-identified.
- [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  When every real eigenvalue exceeds its reference, so the decision rule
  finds no crossing, the suggested number of factors is now all retained
  components, reported with a warning, instead of a silent `NA`
  (matching the convention used by
  [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md)).
- `EFA(se = "np-boot")`: The non-parametric bootstrap no longer repeats
  per-replicate warnings (about arguments pinned alongside `type`, and
  about the iterative fit reaching its maximum number of iterations)
  once per replicate. They are now suppressed during resampling, and
  non-convergence across replicates is reported once as a summary.
- [`COMPARE()`](https://mdsteiner.github.io/EFAtools/reference/COMPARE.md):
  With `reorder = "congruence"`, the columns of `y` are now matched to
  those of `x` by an optimal one-to-one assignment that maximizes the
  total Tucker congruence, rather than by an independent per-factor best
  match. The greedy match could assign two factors of `x` to the same
  column of `y`, duplicating that column and dropping another, which
  corrupted the reported differences, factor correspondences, and root
  mean squared distance. The result is unchanged whenever the greedy
  match was already one-to-one.

## EFAtools 0.7.1

CRAN release: 2026-05-08

### Changes to Functions

- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  Added `randomStarts` argument passed to GPArotation functions, as
  suggested by Coen Bernaards.
- [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md):
  Added `rho` argument, thanks to Andreas Soteriades.
- [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md):
  Fixed issue that could lead to averaged Phi not being symmetric.

## EFAtools 0.7.0

CRAN release: 2026-04-30

### New Functions

- [`MAP()`](https://mdsteiner.github.io/EFAtools/reference/MAP.md)
  computes the Velicer MAP criterion (both TR2 and TR4).
- [`PROCRUSTES()`](https://mdsteiner.github.io/EFAtools/reference/PROCRUSTES.md)
  to perform orthogonal and oblique Procrustes / target rotation.
- `CONSENSUS_PROCRUSTES()` to perform Procrustes on a list of targets to
  obtain a common target.
- `residuals.EFA()` to extract and print residuals and, if computed,
  standardized residuals.
- [`EFA_POOLED()`](https://mdsteiner.github.io/EFAtools/reference/EFA_POOLED.md)
  to run EFA on a list of multiple imputated datasets and pool the
  results. Thanks to Andreas Soteriades for the suggestion and first
  implementation.
- `print.EFA_POOLED()`, print method adapted from `print.EFA()`

### Changes to Functions

- [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md)
  can also compute the MAP criterion.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  - Now returns and prints residuals and, if SEs are computed,
    standardized residuals.
  - Calculates and prints RMSR.
  - Can calculate bootstrap standard errors and CIs of parameters and
    fit indices.
- `print.EFA()` now prints more information.

### Bug Fixes

- Fixed a bug in
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  that led to incorrect omega, H, and ECV values for `lavaan` bifactor
  models. Tnanks to Christopher D. King for bug report and suggested
  fix.
- Small fix in the documentation of
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md).
- Fixed incorrect calculation of RMSEA in
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md).

## EFAtools 0.6.1

CRAN release: 2025-07-30

### Changes to Functions

- [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md): Now
  correctly returns the number of factors based on the first time the
  eigenvalues drop below the references values.

## EFAtools 0.6.0

CRAN release: 2025-06-19

### New Functions

- Added
  [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md) to
  perform the Next Eigenvalue Sufficiency Test (Achim, 2017).

### Changes to Functions

- [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md): The
  implementation based on Auerswald and Moshagen (2019) used in previous
  versions differed from the original implementation by Braeken and van
  Assen (2017). Now both versions are implemented and can be selected
  with the new `type` argument. Thanks to Luis Eduardo Garrido for
  pointing this out and to Johan Braeken for sharing sample code, based
  on which the original version is now implemented.
- [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md):
  - Updated default settings to only use often used and well performing
    factor retention methods (others, like the Kaiser Guttman criterion
    can still be used).
  - Added NEST as additional factor retention method.
  - New arguments: `ekc_type`, `alpha_nest`, and `n_datasets_nest` to
    account for the changes in
    [`EKC()`](https://mdsteiner.github.io/EFAtools/reference/EKC.md) and
    to control
    [`NEST()`](https://mdsteiner.github.io/EFAtools/reference/NEST.md).

## EFAtools 0.5.0

CRAN release: 2025-05-23

### Changes to Functions

- `print.EFA()`:
  - Now returns explained variance from rotated, rather than unrotated
    solution, if a rotation was performed.
  - Now prints communalities and uniquenesses in loading/pattern matrix
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  Calculate and return model implied correlation matrix.

## EFAtools 0.4.6

CRAN release: 2025-03-21

### General

- Small change in test of `.gof()`: Changed some tests to take care of
  the ATLAS issue when using R-devel on x86_64 Fedora 34 Linux with
  alternative BLAS/LAPACK.

## EFAtools 0.4.5

CRAN release: 2024-12-22

### Bug Fixes

- Updated
  [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  to accommodate changes in the upcoming version of
  [`psych::schmid()`](https://rdrr.io/pkg/psych/man/schmid.html)

## EFAtools 0.4.4

CRAN release: 2023-01-06

### Changes to Functions

- `print.EFA()`: Added arguments `cutoff`, `digits` and
  `max_name_length` that are passed to `print.LOADINGS()`.
- `print.LOADINGS()`: New Argument `max_name_length` to control the
  maximum length of the displayed variable names (names longer than this
  will be cut on the right side). Previously, this was fixed to 10
  (which is now the default).

### Misc

- Updated a test of a helper function (`.gof()`) that threw an error
  when using R-devel on x86_64 Fedora 36 Linux with alternative
  BLAS/LAPACK.
- added `dontrun` to examples of
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  and its print and plot methods as these were causing issues on
  R-oldrel which were not directly related to EFAtools and thus could
  not be fixed from within the package.

## EFAtools 0.4.3

CRAN release: 2022-10-02

### Changes to Functions

- `.gof()`: Changed the helper function to take care of the MKL issue
  when using R-devel on x86_64 Fedora 34 Linux with alternative
  BLAS/LAPACK.

## EFAtools 0.4.2

CRAN release: 2022-09-27

### Changes to Functions

- `.is_cormat()`: Changed the helper function to better detect wheter a
  matrix is a correlation matrix.
- [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  Added a check, testing whether N \> n_vars and throw an error if this
  is not the case.

### Bug Fixes

- Fixed some tests due to upcoming changes in the psych package which
  EFAtools depends on.

## EFAtools 0.4.1

CRAN release: 2022-04-24

### Bug Fixes

- Minor fixes in tests to solve problems on macOS m1.

## EFAtools 0.4.0

CRAN release: 2022-03-21

### Changes to Functions

- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  Changed error to warning when model is underidentified. This allows
  the Schmid-Leiman transformation to be performed on a two-factor
  solution.
- [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md):
  Added calculation of additional indices of interpretive relevance (H
  index, explained common variance \[ECV\], and percent of
  uncontaminated correlations \[PUC\]). This is optional and can be
  avoided by setting `add_ind = FALSE`.

### Bug Fixes

- [`CD()`](https://mdsteiner.github.io/EFAtools/reference/CD.md): Added
  [`na.omit()`](https://rdrr.io/r/stats/na.fail.html) to remove missing
  values from raw data to avoid an error in the comparison-data
  procedure.

## EFAtools 0.3.1

CRAN release: 2021-03-27

### General

- When testing for whether a matrix is singular and thus smoothing
  should be done, test against .Machine\$double.eps^.6 instead of 0, as
  suggested by Florian Scharf.

### Changes to Functions

- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  - Added warnings if `type = "SPSS"` was used with `method = "ML"` or
    `method = "ULS"`, or with a rotation other than `none`, `varimax` or
    `promax`.
  - Avoided smoothing of non-positive definite correlation matrices if
    `type = "SPSS"` is used.
  - Use Moore-Penrose Pseudo Inverse in computation of SMCs if
    `type = "psych"` is used, by calling
    [`psych::smc()`](https://rdrr.io/pkg/psych/man/smc.html).
  - Use `varimax_type = "kaiser"` if `type = "EFAtools"` is used with
    `varimax` or `promax`.

### Bug Fixes

- [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md):
  - Added `future.seed = TRUE` to call to
    [`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
    to prevent warnings.
  - Fixed test for Heywood cases from testing whether a communality or
    loading is greater than .998, to only test whether communalities
    exceed 1 + .Machine\$double.eps
- `print.EFA()`: Fixed test for Heywood cases from testing whether a
  communality or loading is greater than .998, to only test whether
  communalities exceed 1 + .Machine\$double.eps
- [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md):
  Small bugfix when `lavaan` second-order model is given as input

## EFAtools 0.3.0

CRAN release: 2020-11-04

### General

- Added examples for
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  to readme and the EFAtools vignette
- Updated examples in readme and vignettes according to the updated
  `OMEGA` function

### New Functions

- Added function
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  and respective print and plot methods, to allow running many EFAs
  across different implementations to obtain an average solution and
  test the stability of the results.

### Changes to Functions

- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  Defaults that were previously set to `NULL` are now mostly set to
  `NA`. This was necessary for
  [`EFA_AVERAGE()`](https://mdsteiner.github.io/EFAtools/reference/EFA_AVERAGE-superseded.md)
  to work correctly.
- [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  Rewrote the generation of random data based eigenvalues to be more
  stable when SMCs are used.
- [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md):
  Changed expected input for argument `factor_corres` from vector to
  matrix. Can now be a logical matrix or a numeric matrix with 0’s and
  1’s of the same dimensions as the matrix of group factor loadings.
  This is more flexible and allows for cross-loadings.

## EFAtools 0.2.0

CRAN release: 2020-09-17

### General

- Created new vignette *Replicate_SPSS_psych* to show replication of
  original `psych` and `SPSS` EFA solutions with `EFAtools`.

### New Functions

- Added function
  [`FACTOR_SCORES()`](https://mdsteiner.github.io/EFAtools/reference/FACTOR_SCORES.md)
  to calculate factor scores from a solution from
  [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md). This
  is just a wrapper for the
  [`psych::factor.scores`](https://rdrr.io/pkg/psych/man/factor.scores.html)
  function.
- Added function
  [`SCREE()`](https://mdsteiner.github.io/EFAtools/reference/SCREE.md)
  that does a scree plot. Also added respective print and plot methods.

### Changes to Functions

- [`CD()`](https://mdsteiner.github.io/EFAtools/reference/CD.md): Added
  check for whether entered data is a tibble, and if so, convert to
  vanilla data.frame to avoid breaking the procedure.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  - Updated the EFAtools type in PAF and Promax.
  - Added p value for chi square value in output (calculated for ML and
    ULS fitting methods).
  - Updated the SPSS varimax implementation to fit SPSS results more
    closely.
  - Created an argument “varimax_type” that is set according to the
    specified type, but that can also be specified individually. With
    type R psych and EFAtools, the stats::varimax is called by default
    (`varimax_type = "svd"`), with type SPSS, the reproduced SPSS
    varimax implementation is used (`varimax_type = "kaiser"`).
  - Renamed the `kaiser` argument (controls if a Kaiser normalization is
    done or not) into `normalize` to avoid confusion with the
    `varimax_type` argument specifications.
- `ML()`: Changed default start method to “psych”.
- [`N_FACTORS()`](https://mdsteiner.github.io/EFAtools/reference/N_FACTORS.md):
  - Added option to do a scree plot if “SCREE” is included in the
    `criteria` argument.
  - Added a progress bar.
- [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md):
  Now also works with a lavaan second-order solution as input. In this
  case, it does a Schmid-Leiman transformation based on the first- and
  second-order loadings first and computes omegas based on this
  Schmid-Leiman solution.
- [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md): Now
  also works with a lavaan second-order solution as input (first- and
  second-order loadings taken directly from lavaan output).

### Bug Fixes

- `.get_compare_matrix()`: Fixed a bug that occurred when names of data
  were longer than n_char
- [`COMPARE()`](https://mdsteiner.github.io/EFAtools/reference/COMPARE.md):
  Fixed a bug that occurred when using `reorder = "names"`.
- [`EFA()`](https://mdsteiner.github.io/EFAtools/reference/EFA.md):
  RMSEA is now set to 1 if it is \> 1.
- [`HULL()`](https://mdsteiner.github.io/EFAtools/reference/HULL.md):
  Fixed a bug that occurred when no factors are located on the HULL
- [`KMO()`](https://mdsteiner.github.io/EFAtools/reference/KMO.md):
  Fixed a bug that the inverse of the correlation matrix was not taken
  anew after smoothing was necessary.
- [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  - Fixed a bug that occurred when using `decision_rule = "percentile"`
  - Relocated error messages that were not evaluated if no data were
    entered (and should be)
- `print.COMPARE()`: Fixed a bug that occurred when using
  `print_diff = FALSE` in
  [`COMPARE()`](https://mdsteiner.github.io/EFAtools/reference/COMPARE.md).
- `print.KMO()`: Fixed a bug that printed two statements instead of one,
  when the KMO value was \< .6.

### Minor Changes

- [`OMEGA()`](https://mdsteiner.github.io/EFAtools/reference/OMEGA.md)
  and [`SL()`](https://mdsteiner.github.io/EFAtools/reference/SL.md):
  Added an error message if the entered term in `g_name` is invalid
  (i.e., it cannnot be found among the factor names of the entered
  lavaan solution).

## EFAtools 0.1.1

CRAN release: 2020-07-13

### Minor Changes

- Added an error message in
  [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md)
  if no solution has been found after 25 tries.

### Bug Fixes

- Updated different tests

- Deleted no longer used packages from Imports and Suggests in
  DESCRIPTION

- [`PARALLEL()`](https://mdsteiner.github.io/EFAtools/reference/PARALLEL.md):
  fixed a bug in indexing if method `"EFA"` was used.

## EFAtools 0.1.0

CRAN release: 2020-07-07

- Added a `NEWS.md` file to track changes to the package.
- Initial CRAN submission
