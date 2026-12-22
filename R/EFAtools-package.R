#' @section Where to start:
#' Most functions accept raw data or a correlation matrix. With a correlation matrix, many
#' functions also need the sample size, `n_obs`. The functions follow the stages of an analysis:
#'
#' - **Screening**: [efa_screen()] checks if the data are suitable for factor analysis.
#'   [efa_kmo()] and [efa_bartlett()] give the two classic tests alone.
#' - **Number of factors**: [efa_retain()] runs several retention criteria in one call. Each
#'   criterion is also available alone: [efa_cd()], [efa_ekc()], [efa_hull()], [efa_kgc()],
#'   [efa_map()], [efa_nest()], [efa_parallel()], [efa_scree()], and [efa_smt()].
#' - **Fitting**: [efa_fit()] extracts and rotates the factors. [estimate_control()] and
#'   [rotate_control()] set the details. [summary.efa()] and [residuals.efa()] help you check
#'   the fit.
#' - **After the fit**: [efa_scores()] (factor scores), [efa_reliability()] (omegas and
#'   related coefficients), [efa_item_analysis()] (item statistics per scale),
#'   [efa_schmid_leiman()] (general factor), [efa_procrustes()] (rotation to a target),
#'   [efa_compare()] (compares two solutions), and [efa_average()] (averages over many
#'   analytic choices).
#' - **Ordinal and missing data**: the `cor_method` argument of [efa_fit()] (for example
#'   `"poly"` or `"fiml"`) and [efa_mi()] (multiply imputed data).
#' - **Groups**: [efa_group()] fits and compares a solution for each group.
#' - **Simulation and power**: [efa_simulate()] and [efa_power()].
#'
#' The vignettes show the full workflow: `vignette("EFAtools", package = "EFAtools")`,
#' `vignette("Ordinal_and_missing_data", package = "EFAtools")`, and
#' `vignette("Migrating_to_efa", package = "EFAtools")` for code that uses the earlier
#' uppercase functions.
#'
#' @keywords internal
#' @useDynLib EFAtools, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom utils modifyList
## `lifecycle` is a run-time dependency, not a documentation-only one: `EFA()`,
## `efa_average()` and `efa_mi()` give their legacy arguments
## `lifecycle::deprecated()` defaults and resolve them with
## `lifecycle::is_present()` / `lifecycle::deprecate_warn()`. It is additionally
## used at documentation build time by the `lifecycle::badge()` calls that mark the
## superseded functions and the deprecated argument. Every call is qualified, so no
## import is declared.
"_PACKAGE"
