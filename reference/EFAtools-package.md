# EFAtools: Fast and Flexible Implementations of Exploratory Factor Analysis Tools

Provides a complete workflow for exploratory factor analysis (EFA). It
covers data screening and factorability checks, a suite of factor
retention criteria for choosing the number of factors, and factor
extraction by principal axis factoring, maximum likelihood, unweighted
least squares, or diagonally weighted least squares from Pearson,
Spearman, Kendall, polychoric, tetrachoric, or two-stage
full-information maximum likelihood correlations. A built-in rotation
engine offers a range of orthogonal and oblique rotations, and standard
errors for loadings and related quantities can be obtained by analytic,
robust, or bootstrap methods. Further tools support model averaging
across analytic choices, multigroup EFA with factor congruence, EFA on
multiply imputed data, Schmid-Leiman transformation, reliability
coefficients (including McDonald's omegas), factor score estimation,
data simulation, and power analysis. Computationally intensive
procedures are implemented in 'C++' for speed.

## Where to start

Most functions accept raw data or a correlation matrix. With a
correlation matrix, many functions also need the sample size, `n_obs`.
The functions follow the stages of an analysis:

- **Screening**:
  [`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
  checks if the data are suitable for factor analysis.
  [`efa_kmo()`](https://mdsteiner.github.io/EFAtools/reference/efa_kmo.md)
  and
  [`efa_bartlett()`](https://mdsteiner.github.io/EFAtools/reference/efa_bartlett.md)
  give the two classic tests alone.

- **Number of factors**:
  [`efa_retain()`](https://mdsteiner.github.io/EFAtools/reference/efa_retain.md)
  runs several retention criteria in one call. Each criterion is also
  available alone:
  [`efa_cd()`](https://mdsteiner.github.io/EFAtools/reference/efa_cd.md),
  [`efa_ekc()`](https://mdsteiner.github.io/EFAtools/reference/efa_ekc.md),
  [`efa_hull()`](https://mdsteiner.github.io/EFAtools/reference/efa_hull.md),
  [`efa_kgc()`](https://mdsteiner.github.io/EFAtools/reference/efa_kgc.md),
  [`efa_map()`](https://mdsteiner.github.io/EFAtools/reference/efa_map.md),
  [`efa_nest()`](https://mdsteiner.github.io/EFAtools/reference/efa_nest.md),
  [`efa_parallel()`](https://mdsteiner.github.io/EFAtools/reference/efa_parallel.md),
  [`efa_scree()`](https://mdsteiner.github.io/EFAtools/reference/efa_scree.md),
  and
  [`efa_smt()`](https://mdsteiner.github.io/EFAtools/reference/efa_smt.md).

- **Fitting**:
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  extracts and rotates the factors.
  [`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  and
  [`rotate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md)
  set the details.
  [`summary.efa()`](https://mdsteiner.github.io/EFAtools/reference/print.efa.md)
  and
  [`residuals.efa()`](https://mdsteiner.github.io/EFAtools/reference/residuals.efa.md)
  help you check the fit.

- **After the fit**:
  [`efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/efa_scores.md)
  (factor scores),
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  (omegas and related coefficients),
  [`efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/efa_item_analysis.md)
  (item statistics per scale),
  [`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md)
  (general factor),
  [`efa_procrustes()`](https://mdsteiner.github.io/EFAtools/reference/efa_procrustes.md)
  (rotation to a target),
  [`efa_compare()`](https://mdsteiner.github.io/EFAtools/reference/efa_compare.md)
  (compares two solutions), and
  [`efa_average()`](https://mdsteiner.github.io/EFAtools/reference/efa_average.md)
  (averages over many analytic choices).

- **Ordinal and missing data**: the `cor_method` argument of
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  (for example `"poly"` or `"fiml"`) and
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
  (multiply imputed data).

- **Groups**:
  [`efa_group()`](https://mdsteiner.github.io/EFAtools/reference/efa_group.md)
  fits and compares a solution for each group.

- **Simulation and power**:
  [`efa_simulate()`](https://mdsteiner.github.io/EFAtools/reference/efa_simulate.md)
  and
  [`efa_power()`](https://mdsteiner.github.io/EFAtools/reference/efa_power.md).

The vignettes show the full workflow:
[`vignette("EFAtools", package = "EFAtools")`](https://mdsteiner.github.io/EFAtools/articles/EFAtools.md),
[`vignette("Ordinal_and_missing_data", package = "EFAtools")`](https://mdsteiner.github.io/EFAtools/articles/Ordinal_and_missing_data.md),
and
[`vignette("Migrating_to_efa", package = "EFAtools")`](https://mdsteiner.github.io/EFAtools/articles/Migrating_to_efa.md)
for code that uses the earlier uppercase functions.

## See also

Useful links:

- <https://github.com/mdsteiner/EFAtools>

- <https://mdsteiner.github.io/EFAtools/>

- Report bugs at <https://github.com/mdsteiner/EFAtools/issues>

## Author

**Maintainer**: Markus Steiner <markus.d.steiner@gmail.com>
([ORCID](https://orcid.org/0000-0002-8126-0757))

Authors:

- Markus Steiner <markus.d.steiner@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-8126-0757))

- Silvia Steiner <silvia.steiner.grieder@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-0118-7722))

Other contributors:

- William Revelle \[contributor\]

- Max Auerswald \[contributor\]

- Morten Moshagen \[contributor\]

- John Ruscio \[contributor\]

- Brendan Roche \[contributor\]

- Urbano Lorenzo-Seva \[contributor\]

- David Navarro-Gonzalez \[contributor\]

- Johan Braeken \[contributor\]

- Andreas Soteriades \[contributor\]
