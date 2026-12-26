# Superseded functions
# =====================
#
# The UPPERCASE names superseded by the lowercase `efa_*` functions. Each old name is a
# silent bridge to its `efa_*` implementation: no message, no warning. Most forward their
# arguments; the ones whose dots reach a fit first repack the old flat tuning knobs into the
# control objects.
#
# Rules for every wrapper here (they freeze the contract, not the implementation):
#
#   * The argument list of an old name is frozen. New capabilities arrive only as new
#     `efa_*` arguments or control knobs. The wrappers that forward `...` (PARALLEL, KGC,
#     HULL, SCREE, NEST, N_FACTORS, SL, EFA_POOLED) can reach a new named `efa_*` formal
#     through their dots: when you add one, decide whether the old name may reach it, and
#     intercept it here if not.
#   * A `...` that reaches a fit is repacked with `.repack_flat_dots()` before it is
#     forwarded. No fitting function has a formal for a flat knob (`type`, `max_iter`, `k`,
#     ...), so a knob forwarded as is would be dropped and the fit would run the default
#     preset. SL also repacks its frozen `type` argument.
#   * A repacking wrapper has its own `@param ...`. Do not let `@inheritParams` supply it:
#     the successor pages say that estimation knobs do not go in `...`, which is false for
#     a repacking wrapper.
#   * Bug fixes in shared internals reach the wrapper; this is why it forwards and does not
#     copy.
#   * For each deliberate change of behaviour on a shared path, decide whether it reaches
#     the old name or is pinned in the wrapper, and record the decision below.
#
# Recorded decisions:
#
#   * EFA() maps `P_type` / `randomStarts` to `p_type` / `random_starts` with silent
#     lifecycle::deprecated() catchers.
#   * The old names keep their argument names (`N`, `Phi`, `N_pop`, ...) and forward them under
#     the current ones, so they give no message about a renamed argument. A frozen `...` can
#     carry `N` (see .repack_flat_dots()). A current name in the dots next to its former name
#     as a formal aborts (.reject_current_dot()).
#   * An abbreviated knob name in forwarded dots (e.g. `max_it`, `typ`) aborts with
#     `efa_unused_dots`; see .drop_unknown_frozen_dots().
#   * Refused: `se` / `b_boot` / `ci` / `seed` in the dots of the retention wrappers abort
#     (.reject_inference_dots()). They have no effect on that path, so no numeric result
#     changes silently; a call that names them aborts.
#   * Let through: the estimation control that N_FACTORS() repacks reaches its NEST and SMT
#     criteria. Under poly/tetra, its CD and Bartlett's test use Pearson correlations, its
#     skip and failure warnings are aggregated, and an invalid argument aborts before any
#     criterion runs.
#   * Let through: with "poly" or "tetra" and raw data, BARTLETT() tests the Pearson
#     correlations, because the test of the polychoric ones is not valid.
#   * Let through: the retention wrappers give the warnings on `cor_method` (for example
#     `efa_poly_reference`). The results do not change.
#   * Let through: with "poly" or "tetra" and raw data, PARALLEL() gives a result (before, an
#     error) and N_FACTORS() runs its PARALLEL criterion (before, skipped). N_FACTORS() keeps the
#     EKC, because it names its default criteria in the call.
#   * Let through: `EKC(type)` and `N_FACTORS(ekc_type)` warn (deprecated on the
#     successors) and can give a different number of factors; `EKC(...)$settings$type` is
#     NULL. A silent change of the result would be the one outcome a caller cannot detect,
#     so the change is let through with a warning. Both formals keep the lifecycle sentinel as default, so a call that does not
#     name them stays silent. The warning names the successor (`efa_ekc(type)`): naming the
#     wrapper would need a second statement in its body, and the frozen-signature test
#     requires the body to be one forwarding call.
#   * Pinned: N_FACTORS() and HULL() forward their own frozen defaults. They keep the SMC
#     eigenvalues, all three Hull goodness-of-fit indices (which efa_retain() and efa_hull()
#     do not use by default), and the mean rule in the parallel
#     analysis that bounds the Hull method; HULL() keeps PAF. PARALLEL() and N_FACTORS()
#     keep the mean rule for parallel analysis (efa_parallel() uses "crawford").

# Reject the successor-only `estimator` name when it lands in a wrapper's `...`: the
# wrappers with a frozen `method` formal splice their own `estimator = method` translation
# into the do.call, so a caller's `estimator` dot would collide as an opaque base
# "matched by multiple actual arguments" error instead of naming the mistake.
.reject_estimator_dot <- function(nms, fn, successor) {
  if (!"estimator" %in% nms) return(invisible(NULL))
  cli::cli_abort(
    c("{.arg estimator} is not an argument of {.fn {fn}}.",
      "i" = "{.fn {fn}} selects the estimator with {.arg method}; {.arg estimator} is the
             {.fn {successor}} argument."),
    class = "efa_renamed_arg"
  )
}

# Reject the current names `new` in the dots of a wrapper that has the former names `old` as
# formals. They would collide with the forwarded arguments or be dropped without a message.
.reject_current_dot <- function(nms, fn, successor, new = "n_obs", old = "N") {
  given <- new %in% nms
  if (!any(given)) return(invisible(NULL))
  new <- new[given]
  old <- old[given]
  cli::cli_abort(
    c("{.arg {new}} {?is/are} not {?an argument/arguments} of {.fn {fn}}.",
      "i" = "Use {.arg {old}}; {.arg {new}} {?is an argument/are arguments} of
             {.fn {successor}}."),
    class = "efa_renamed_arg"
  )
}

#' Bartlett's test of sphericity
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `BARTLETT()` has been superseded by [efa_bartlett()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_bartlett
#' @param N numeric. The number of observations; passed to [efa_bartlett()] as `n_obs`.
#'
#' @returns A list of class `c("efa_bartlett", "BARTLETT")`, identical to the value
#'   of [efa_bartlett()]; see there for the components.
#'
#' @seealso [efa_bartlett()]
#'
#' @export
BARTLETT <- function(x, N = NA, use = c("pairwise.complete.obs", "all.obs",
                                        "complete.obs", "everything",
                                        "na.or.complete"),
                     cor_method = c("pearson", "spearman", "kendall", "poly", "tetra")) {
  efa_bartlett(x, n_obs = N, use = use, cor_method = cor_method)
}

#' Kaiser-Meyer-Olkin criterion
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `KMO()` has been superseded by [efa_kmo()], which is the recommended interface
#' going forward. It remains available and unchanged so existing code keeps working.
#'
#' @inheritParams efa_kmo
#'
#' @returns A list of class `c("efa_kmo", "KMO")`, identical to the value of
#'   [efa_kmo()]; see there for the components.
#'
#' @seealso [efa_kmo()]
#'
#' @export
KMO <- function(x, use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                           "everything", "na.or.complete"),
                cor_method = c("pearson", "spearman", "kendall", "poly", "tetra")) {
  efa_kmo(x, use = use, cor_method = cor_method)
}

#' Parallel analysis
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `PARALLEL()` has been superseded by [efa_parallel()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_parallel
#' @param N numeric. The number of observations; passed to [efa_parallel()] as `n_obs`.
#' @param eigen_type character. One or more of `"PCA"`, `"SMC"`, and `"EFA"` (see
#'  [efa_parallel()]). Default is all three.
#' @param decision_rule character. Which rule to use to determine the number of factors to
#'  retain. Default is `"means"`, which uses the average simulated eigenvalues.
#'  `"percentile"` uses the percentile specified in `percent`. `"crawford"` uses the 95th
#'  percentile for the first factor and the mean afterwards (based on Crawford et al., 2010).
#' @param ... Further arguments passed on to the [efa_fit()] fits. For example,
#'  `estimator`, to change the estimator (default is "PAF"; PAF is more robust, but it
#'  will take longer compared to "ML" and "ULS"), or one of the estimation tuning knobs
#'  (`type`, `init_comm`, `criterion`, `criterion_type`, `max_iter`, `abs_eigen`,
#'  `start_method`), which are repacked into an [estimate_control()] object so that they
#'  tune the fits exactly as they always did.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_parallel()]; see there for the components.
#'
#' @seealso [efa_parallel()]
#'
#' @export
PARALLEL <- function(x = NULL,
                     N = NA,
                     n_vars = NA,
                     n_datasets = 1000,
                     percent = 95,
                     eigen_type = c("PCA", "SMC", "EFA"),
                     use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                             "everything", "na.or.complete"),
                     cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                     decision_rule = c("means", "percentile", "crawford"),
                     n_factors = 1,
                     ...) {
  .local_fixed_notation()
  .reject_current_dot(...names(), "PARALLEL", "efa_parallel")
  # resolved here: efa_parallel() lists these choices in another order, with "crawford" first
  decision_rule <- .match_arg_ci(decision_rule)
  do.call(efa_parallel,
          c(list(x, n_obs = N, n_vars = n_vars, n_datasets = n_datasets,
                 percent = percent, eigen_type = eigen_type, use = use,
                 cor_method = cor_method, decision_rule = decision_rule,
                 n_factors = n_factors),
            .repack_flat_dots(.drop_unknown_frozen_dots(list(...)))))
}

#' Empirical Kaiser criterion
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `EKC()` has been superseded by [efa_ekc()], which is the recommended interface
#' going forward. It remains available and unchanged so existing code keeps working.
#'
#' @inheritParams efa_ekc
#' @param N numeric. The number of observations; passed to [efa_ekc()] as `n_obs`.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_ekc()]; see there for the components.
#'
#' @seealso [efa_ekc()]
#'
#' @export
EKC <- function(x, N = NA,
                use = c("pairwise.complete.obs", "all.obs",
                           "complete.obs", "everything",
                           "na.or.complete"),
                cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                type = lifecycle::deprecated()) {
  efa_ekc(x, n_obs = N, use = use, cor_method = cor_method, type = type)
}

#' Kaiser-Guttman criterion
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `KGC()` has been superseded by [efa_kgc()], which is the recommended interface
#' going forward. It remains available and unchanged so existing code keeps working.
#'
#' @inheritParams efa_kgc
#' @param eigen_type character. One or more of `"PCA"`, `"SMC"`, and `"EFA"` (see
#'  [efa_kgc()]). Default is all three.
#' @param ... Further arguments passed on to the [efa_fit()] fit. For example,
#'  `estimator`, to change the estimator (PAF is default), or one of the estimation
#'  tuning knobs (`type`, `init_comm`, `criterion`, `criterion_type`, `max_iter`,
#'  `abs_eigen`, `start_method`), which are repacked into an [estimate_control()]
#'  object so that they tune the fit exactly as they always did.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_kgc()]; see there for the components.
#'
#' @seealso [efa_kgc()]
#'
#' @export
KGC <- function(x, eigen_type = c("PCA", "SMC", "EFA"),
                use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                        "everything", "na.or.complete"),
                cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                n_factors = 1, ...) {
  do.call(efa_kgc,
          c(list(x, eigen_type = eigen_type, use = use, cor_method = cor_method,
                 n_factors = n_factors),
            .repack_flat_dots(.drop_unknown_frozen_dots(list(...)))))
}

#' Hull method
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `HULL()` has been superseded by [efa_hull()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_hull
#' @param N numeric. The number of observations; passed to [efa_hull()] as `n_obs`.
#' @param method character. The estimator to use; passed to [efa_hull()] as its
#'   `estimator` argument. One of `"PAF"` (default), `"ULS"`, or `"ML"`.
#' @param gof character. Passed to [efa_hull()]. The goodness of fit index to use:
#'   `"CAF"`, `"CFI"`, or `"RMSEA"`, or any combination of them. Default is all three.
#'   With the `"PAF"` method, the Hull method uses only the CAF (see [efa_hull()]).
#' @param eigen_type character. Passed to [efa_parallel()] in [efa_hull()]. One of
#'   `"SMC"` (default), `"PCA"`, or `"EFA"`.
#' @param decision_rule character. Passed to [efa_parallel()] in [efa_hull()]. Which rule
#'   to use to determine the number of factors to retain. Default is `"means"`, which uses
#'   the average simulated eigenvalues. `"percentile"` uses the percentiles specified in
#'   `percent`. `"crawford"` uses the 95th percentile for the first factor and the mean
#'   afterwards (based on Crawford et al., 2010).
#' @param ... Further arguments passed on to the [efa_fit()] fits, including the
#'  estimation tuning knobs (`type`, `init_comm`, `criterion`, `criterion_type`,
#'  `max_iter`, `abs_eigen`, `start_method`), which are repacked into an
#'  [estimate_control()] object so that they tune the fits exactly as they always did.
#'  The estimator is selected with `method`.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_hull()]; see there for the components.
#'
#' @seealso [efa_hull()]
#'
#' @export
HULL <- function(x, N = NA, n_fac_theor = NA,
                 method = c("PAF", "ULS", "ML"), gof = c("CAF", "CFI", "RMSEA"),
                 eigen_type = c("SMC", "PCA", "EFA"),
                 use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                         "everything", "na.or.complete"),
                 cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                 n_datasets = 1000, percent = 95,
                 decision_rule = c("means", "percentile", "crawford"),
                 n_factors = 1, ...) {
  .local_fixed_notation()
  .reject_estimator_dot(...names(), "HULL", "efa_hull")
  .reject_current_dot(...names(), "HULL", "efa_hull")
  # resolved here: efa_hull() lists these choices in another order, with "ML", "PCA", and
  # "percentile" first
  method <- .match_arg_ci(method)
  eigen_type <- .match_arg_ci(eigen_type)
  decision_rule <- .match_arg_ci(decision_rule)
  do.call(efa_hull,
          c(list(x, n_obs = N, n_fac_theor = n_fac_theor, estimator = method, gof = gof,
                 eigen_type = eigen_type, use = use, cor_method = cor_method,
                 n_datasets = n_datasets, percent = percent,
                 decision_rule = decision_rule, n_factors = n_factors),
            .repack_flat_dots(.drop_unknown_frozen_dots(list(...)))))
}

#' Scree plot
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `SCREE()` has been superseded by [efa_scree()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_scree
#' @param eigen_type character. One or more of `"PCA"`, `"SMC"`, and `"EFA"` (see
#'  [efa_scree()]). Default is all three.
#' @param ... Further arguments passed on to the [efa_fit()] fit. For example,
#'  `estimator`, to change the estimator (PAF is default), or one of the estimation
#'  tuning knobs (`type`, `init_comm`, `criterion`, `criterion_type`, `max_iter`,
#'  `abs_eigen`, `start_method`), which are repacked into an [estimate_control()]
#'  object so that they tune the fit exactly as they always did.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_scree()]; see there for the components.
#'
#' @seealso [efa_scree()]
#'
#' @export
SCREE <- function(x, eigen_type = c("PCA", "SMC", "EFA"),
                  use = c("pairwise.complete.obs", "all.obs", "complete.obs",
                        "everything", "na.or.complete"),
                  cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                  n_factors = 1, ...) {
  do.call(efa_scree,
          c(list(x, eigen_type = eigen_type, use = use, cor_method = cor_method,
                 n_factors = n_factors),
            .repack_flat_dots(.drop_unknown_frozen_dots(list(...)))))
}

#' Minimum average partial
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `MAP()` has been superseded by [efa_map()], which is the recommended interface
#' going forward. It remains available and unchanged so existing code keeps working.
#'
#' @inheritParams efa_map
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_map()]; see there for the components.
#'
#' @seealso [efa_map()]
#'
#' @export
MAP <- function(x,
                use = c("pairwise.complete.obs", "all.obs",
                        "complete.obs", "everything",
                        "na.or.complete"),
                cor_method = c("pearson", "spearman", "kendall", "poly", "tetra")) {
  efa_map(x, use = use, cor_method = cor_method)
}

#' Next eigenvalue sufficiency test
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `NEST()` has been superseded by [efa_nest()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_nest
#' @param N numeric. The number of observations; passed to [efa_nest()] as `n_obs`.
#' @param ... Further arguments passed on to the [efa_fit()] fits. For example,
#'  `estimator`, to change the estimator (PAF is default), or one of the estimation
#'  tuning knobs (`type`, `init_comm`, `criterion`, `criterion_type`, `max_iter`,
#'  `abs_eigen`, `start_method`), which are repacked into an [estimate_control()]
#'  object so that they tune the fits exactly as they always did.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_nest()]; see there for the components.
#'
#' @seealso [efa_nest()]
#'
#' @export
NEST <- function(x, N = NA,
                 alpha = .05,
                 use = c("pairwise.complete.obs", "all.obs",
                         "complete.obs", "everything",
                         "na.or.complete"),
                 cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                 n_datasets = 1000,
                 ...) {
  .local_fixed_notation()
  .reject_current_dot(...names(), "NEST", "efa_nest")
  do.call(efa_nest,
          c(list(x, n_obs = N, alpha = alpha, use = use, cor_method = cor_method,
                 n_datasets = n_datasets),
            .repack_flat_dots(.drop_unknown_frozen_dots(list(...)))))
}

#' Sequential model tests
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `SMT()` has been superseded by [efa_smt()], which is the recommended interface
#' going forward. It remains available and unchanged so existing code keeps working.
#'
#' @inheritParams efa_smt
#' @param N numeric. The number of observations; passed to [efa_smt()] as `n_obs`.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_smt()]; see there for the components.
#'
#' @seealso [efa_smt()]
#'
#' @export
SMT <- function(x, N = NA, use = c("pairwise.complete.obs", "all.obs",
                                   "complete.obs", "everything",
                                   "na.or.complete"),
                cor_method = c("pearson", "spearman", "kendall", "poly", "tetra")) {
  efa_smt(x, n_obs = N, use = use, cor_method = cor_method)
}

#' Comparison data
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `CD()` has been superseded by [efa_cd()], which is the recommended interface
#' going forward. It remains available and unchanged so existing code keeps working.
#'
#' @inheritParams efa_cd
#' @param N_pop numeric. Size of finite populations of comparison data; passed to [efa_cd()]
#'   as `n_pop`. Default is 10000.
#' @param N_samples numeric. Number of samples drawn from each population; passed to
#'   [efa_cd()] as `n_samples`. Default is 500.
#'
#' @returns An object of class `efa_retention`, identical to the value of
#'   [efa_cd()]; see there for the components.
#'
#' @seealso [efa_cd()]
#'
#' @export
CD <- function(x, n_factors_max = NA, N_pop = 10000, N_samples = 500, alpha = .30,
               cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
               max_iter = 50) {
  efa_cd(x, n_factors_max = n_factors_max, n_pop = N_pop, n_samples = N_samples,
         alpha = alpha, cor_method = cor_method, max_iter = max_iter)
}

#' Various factor retention criteria
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `N_FACTORS()` has been superseded by [efa_retain()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_retain
#' @param N numeric. The number of observations; passed to [efa_retain()] as `n_obs`.
#' @param N_pop,N_samples,max_iter_CD numeric. Settings of [efa_cd()]: the size of the finite
#'   populations of comparison data, the number of samples drawn from each population, and
#'   the maximum number of PAF iterations.
#' @param show_progress logical. Whether the name of each criterion is shown in the
#'   console while it runs. Default is FALSE.
#' @param criteria character. A vector with the factor retention methods to
#'   perform. Possible inputs are: `"CD"`, `"EKC"`, `"HULL"`, `"KGC"`, `"MAP"`,
#'   `"NEST"`, `"PARALLEL"`, `"SCREE"`, and `"SMT"` (see the details in
#'   [efa_retain()]). By default, a subset of often used, well-performing
#'   methods are performed.
#' @param alpha numeric. Passed to [efa_retain()] as `alpha_cd`. The alpha level used to
#'   test the significance of the improvement added by an additional factor. Default is
#'   .30.
#' @param method character. The estimator to use in the criteria that fit EFA models;
#'   passed to [efa_retain()] as its `estimator` argument. One of `"ML"`, `"PAF"`, or
#'   `"ULS"`.
#' @param gof character. Passed to [efa_hull()]. The goodness of fit index to use:
#'   `"CAF"`, `"CFI"`, or `"RMSEA"`, or any combination of them. Default is all three.
#'   With the `"PAF"` method, the Hull method uses only the CAF (see [efa_hull()]).
#' @param eigen_type_HULL character. Passed to [efa_parallel()] in [efa_hull()]. One of
#'   `"SMC"` (default), `"PCA"`, or `"EFA"`.
#' @param eigen_type_other character. Passed to [efa_kgc()], [efa_scree()], and
#'   [efa_parallel()]. One or more of `"PCA"`, `"SMC"`, and `"EFA"`. Default is `"SMC"`.
#' @param decision_rule character. Passed to [efa_parallel()] (also within
#'  [efa_hull()]). Which rule to use to determine the number of factors to retain.
#'  Default is `"means"`, which uses the average simulated eigenvalues. `"percentile"`
#'  uses the percentiles specified in `percent`. `"crawford"` uses the 95th percentile
#'  for the first factor and the mean afterwards (based on Crawford et al., 2010).
#' @param n_datasets_nest numeric. Passed to [efa_nest()] as `n_datasets`. The number of
#'   reference correlation matrices to simulate. Default is 1000.
#' @param alpha_nest numeric. Passed to [efa_nest()] as `alpha`. The alpha level to use.
#'   The reference values are the eigenvalues at the (1 - alpha_nest)
#'   percentile. Default is .05.
#' @param ... Further arguments passed on to the [efa_fit()] fits, including the
#'  estimation tuning knobs (`type`, `init_comm`, `criterion`, `criterion_type`,
#'  `abs_eigen`, `start_method`), which are repacked into an [estimate_control()] object
#'  so that they tune the fits exactly as they always did. The estimator is selected with
#'  `method`; `max_iter` is taken by the `max_iter_CD` argument (R matches an abbreviated
#'  name against the arguments before `...`) and so does not reach the fits.
#'
#' @returns A list of class `c("efa_retain", "N_FACTORS")`, identical to the
#'   value of [efa_retain()]; see there for the components.
#'
#' @seealso [efa_retain()]
#'
#' @export
N_FACTORS <- function(x, criteria = c("CD", "EKC", "HULL", "MAP", "NEST", "PARALLEL"),
                      suitability = TRUE, N = NA,
                      use = c("pairwise.complete.obs", "all.obs",
                              "complete.obs", "everything", "na.or.complete"),
                      cor_method = c("pearson", "spearman", "kendall", "poly", "tetra"),
                      n_factors_max = NA, N_pop = 10000, N_samples = 500,
                      alpha = .30, max_iter_CD = 50, n_fac_theor = NA,
                      method = c("ML", "PAF", "ULS"),
                      gof = c("CAF", "CFI", "RMSEA"),
                      eigen_type_HULL = c("SMC", "PCA", "EFA"),
                      eigen_type_other = c("SMC"),
                      n_factors = 1, n_datasets = 1000,
                      percent = 95,
                      decision_rule = c("means", "percentile", "crawford"),
                      ekc_type = lifecycle::deprecated(),
                      n_datasets_nest = 1000, alpha_nest = .05,
                      show_progress = FALSE,
                      ...) {
  .local_fixed_notation()
  .reject_estimator_dot(...names(), "N_FACTORS", "efa_retain")
  current <- c(.former_args$efa_retain, alpha = "alpha_cd")
  .reject_current_dot(...names(), "N_FACTORS", "efa_retain", new = current, old = names(current))
  # resolved here: efa_retain() lists these choices in another order, with "PCA" first,
  # and the Hull method keeps the rule of `decision_rule`
  eigen_type_HULL <- .match_arg_ci(eigen_type_HULL)
  decision_rule <- .match_arg_ci(decision_rule)
  do.call(efa_retain,
          c(list(x, criteria = criteria, suitability = suitability, n_obs = N,
                 use = use, cor_method = cor_method, n_factors_max = n_factors_max,
                 n_pop = N_pop, n_samples = N_samples, alpha_cd = alpha,
                 max_iter_cd = max_iter_CD, n_fac_theor = n_fac_theor,
                 estimator = method, gof = gof, eigen_type_hull = eigen_type_HULL,
                 decision_rule_hull = decision_rule,
                 eigen_type_other = eigen_type_other, n_factors = n_factors,
                 n_datasets = n_datasets, percent = percent,
                 decision_rule = decision_rule, ekc_type = ekc_type,
                 n_datasets_nest = n_datasets_nest, alpha_nest = alpha_nest,
                 show_progress = show_progress),
            .repack_flat_dots(.drop_unknown_frozen_dots(list(...)))))
}

#' Schmid-Leiman transformation
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `SL()` has been superseded by [efa_schmid_leiman()], which is the recommended
#' interface going forward. It remains available so existing code keeps working.
#'
#' @inheritParams efa_schmid_leiman
#' @param Phi matrix. The factor intercorrelations of the pattern matrix in `x`; passed to
#'   [efa_schmid_leiman()] as `phi`.
#' @param type character. One of "EFAtools" (default), "psych", "SPSS", or "none". This is
#'  used to control the procedure of the second-order factor analysis (see *The type
#'  presets* in [estimate_control()]). In [efa_schmid_leiman()] it is set
#'  through the `type` of the [estimate_control()] object.
#' @param method character. The estimator for the second-order factor analysis; passed to
#'  [efa_schmid_leiman()] as its `estimator` argument. One of `"PAF"`, `"ML"`, `"ULS"`, or
#'  `"MINRES"`.
#' @param g_name character. The name of the general factor of a `lavaan` second-order
#'  solution. Default is `"g"`.
#' @param ... The estimation tuning knobs of the second-order [efa_fit()] (`init_comm`,
#'  `criterion`, `criterion_type`, `max_iter`, `abs_eigen`, `start_method`). They are
#'  repacked, together with `type`, into an [estimate_control()] object, so that they tune
#'  that fit exactly as they always did. Other [efa_fit()] arguments have no effect, and
#'  `se`, `b_boot`, `ci`, and `seed` give an error. The estimator is selected with `method`.
#'
#' @returns A list of class `c("efa_schmid_leiman", "SL")`, identical to the value
#'   of [efa_schmid_leiman()]; see there for the components.
#'
#' @seealso [efa_schmid_leiman()]
#'
#' @export
SL <- function(x, Phi = NULL, type = c("EFAtools", "psych", "SPSS", "none"),
               method = c("PAF", "ML", "ULS", "MINRES"), g_name = "g", ...) {
  .local_fixed_notation()
  .reject_estimator_dot(...names(), "SL", "efa_schmid_leiman")
  .reject_current_dot(...names(), "SL", "efa_schmid_leiman", new = "phi", old = "Phi")
  # Reject the successor-only control objects in the frozen dots: with a control present,
  # .repack_flat_dots() translates nothing, so the wrapper's own `type` argument and any flat
  # knob would be discarded and the second-order fit would run the control's preset. EFA()
  # applies the same rule.
  new_only <- intersect(...names(), c("estimate_control", "rotate_control"))
  if (length(new_only) > 0L) {
    cli::cli_abort(
      c("{.arg {new_only}} {?is/are} not {?an argument/arguments} of {.fn SL}.",
        "i" = "{.fn SL} takes the tuning knobs flat and selects the preset with
               {.arg type}; the control objects belong to {.fn efa_schmid_leiman}."),
      class = "efa_renamed_arg"
    )
  }
  # Resolve `type` once so the frozen preset argument, and any flat knob the dots carry, reach
  # the second-order fit through the estimation control it now takes. The second-order fit is
  # always unrotated, so the frozen filter's retention defaults apply.
  type <- match.arg(type)
  args <- .repack_flat_dots(.drop_unknown_frozen_dots(list(...)), type = type)
  # efa_schmid_leiman() takes no other efa_fit() argument: an inference argument, or an
  # abbreviation that R would have partial-matched to an efa_fit() argument, is refused, and
  # any other efa_fit() argument had no effect on the internal fit.
  .reject_unknown_fit_dots(names(args), fn = "SL", unrotated = TRUE)
  efa_schmid_leiman(x, phi = Phi, estimator = method, g_name = g_name,
                    estimate_control = args[["estimate_control"]])
}

#' Compare two vectors or matrices (communalities or loadings)
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `COMPARE()` has been superseded by [efa_compare()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_compare
#'
#' @returns A list of class `c("efa_compare", "COMPARE")`, identical to the value
#'   of [efa_compare()]; see there for the components.
#'
#' @seealso [efa_compare()]
#'
#' @export
COMPARE <- function(x,
                    y,
                    reorder = c("congruence", "names", "none"),
                    corres = TRUE,
                    thresh = .3,
                    digits = 4,
                    m_red = .001,
                    range_red = .001,
                    round_red = 3,
                    print_diff = TRUE,
                    na.rm = FALSE,
                    x_labels = c("x", "y"),
                    plot = TRUE,
                    plot_red = .01) {
  efa_compare(x, y = y, reorder = reorder, corres = corres, thresh = thresh,
              digits = digits, m_red = m_red, range_red = range_red,
              round_red = round_red, print_diff = print_diff, na.rm = na.rm,
              x_labels = x_labels, plot = plot, plot_red = plot_red)
}

#' Rotate a loading matrix to a target using Procrustes alignment
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `PROCRUSTES()` has been superseded by [efa_procrustes()], which is the
#' recommended interface going forward. It remains available so existing code
#' keeps working.
#'
#' @inheritParams efa_procrustes
#' @param A,Target,S,T_init The loading matrix, the target matrix, the optional cross-product
#'   matrix `crossprod(A)`, and the optional starting transformation matrix; passed to
#'   [efa_procrustes()] as `a`, `target`, `s`, and `t_init`.
#'
#' @returns A list identical to the value of [efa_procrustes()]; see there for the
#'   components.
#'
#' @seealso [efa_procrustes()]
#'
#' @export
PROCRUSTES <- function(A,
                       Target,
                       rotation = c("orthogonal", "oblique"),
                       S = NULL,
                       T_init = NULL,
                       oblique_eps = 1e-5,
                       oblique_maxit = 1000,
                       oblique_max_line_search = 10,
                       oblique_step0 = 1,
                       oblique_normalize = FALSE,
                       oblique_random_starts = 0,
                       oblique_screen_keep = 2,
                       oblique_triage_maxit = 25,
                       oblique_triage_improve_tol = 0) {
  efa_procrustes(A, target = Target, rotation = rotation, s = S,
                 t_init = T_init, oblique_eps = oblique_eps,
                 oblique_maxit = oblique_maxit,
                 oblique_max_line_search = oblique_max_line_search,
                 oblique_step0 = oblique_step0,
                 oblique_normalize = oblique_normalize,
                 oblique_random_starts = oblique_random_starts,
                 oblique_screen_keep = oblique_screen_keep,
                 oblique_triage_maxit = oblique_triage_maxit,
                 oblique_triage_improve_tol = oblique_triage_improve_tol)
}

# `EFA_AVERAGE` and `efa_average` differ only in case, so the two topics cannot both be
# written to `man/`: file names that differ only in case are not portable. `@rdname` moves
# this wrapper's topic aside; `?EFA_AVERAGE` still resolves through the alias.

#' Model averaging across different EFA methods and types
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `EFA_AVERAGE()` has been superseded by [efa_average()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_average
#' @param N numeric. The number of observations; passed to [efa_average()] as `n_obs`.
#'
#' @param method character vector. Any combination of `"PAF"`, `"ML"`, and `"ULS"`,
#'   the estimators to average across; passed to [efa_average()] as its `estimator`
#'   argument. Default is `"PAF"`.
#' @param P_type character vector. Any combination of `"norm"` and `"unnorm"`.
#'   How the promax target matrix P is computed if `"none"` is among the specified
#'   types and `"promax"` or `"oblique"` is among the specified rotations:
#'   `"unnorm"` uses the unnormalized target matrix of Hendrickson and White
#'   (1964), `"norm"` a normalized one. This frozen argument keeps its original
#'   name; [efa_average()] takes the same setting as `p_type`. Default is
#'   `c("norm", "unnorm")`.
#'
#' @returns The value of [efa_average()], normally a list of class
#'   `c("efa_average", "EFA_AVERAGE")`; see there for the components.
#'
#' @seealso [efa_average()]
#'
#' @rdname EFA_AVERAGE-superseded
#' @export
EFA_AVERAGE <- function(x, n_factors, N = NA, method = "PAF", rotation = "promax",
                        type = "none", averaging = c("mean", "median"), trim = 0,
                        salience_threshold = .3,
                        max_iter = 1e4,
                        init_comm = c("smc", "mac", "unity"),
                        criterion = c(1e-3),
                        criterion_type = c("sum", "max_individual"),
                        abs_eigen = c(TRUE),
                        varimax_type = c("svd", "kaiser"),
                        normalize = TRUE,
                        k_promax = 2:4, k_simplimax = ncol(x),
                        P_type = c("norm", "unnorm"), precision = 1e-5,
                        start_method = c("psych", "factanal"),
                        use = c("pairwise.complete.obs", "all.obs",
                                "complete.obs", "everything", "na.or.complete"),
                        cor_method = c("pearson", "spearman", "kendall", "poly",
                                       "tetra", "fiml"),
                        show_progress = TRUE) {
  efa_average(x, n_factors = n_factors, n_obs = N, estimator = method,
              rotation = rotation, type = type, averaging = averaging,
              trim = trim, salience_threshold = salience_threshold,
              max_iter = max_iter, init_comm = init_comm, criterion = criterion,
              criterion_type = criterion_type, abs_eigen = abs_eigen,
              varimax_type = varimax_type, normalize = normalize,
              k_promax = k_promax, k_simplimax = k_simplimax, p_type = P_type,
              precision = precision, start_method = start_method, use = use,
              cor_method = cor_method, show_progress = show_progress)
}

# `EFA()` is a translating wrapper, not a pure forwarder: `efa_fit()` collects the
# estimation and rotation tuning knobs into two control objects, so the frozen flat
# argument list is repacked into `estimate_control()` / `rotate_control()` here. This is
# why `EFA()` is exempt from the static one-line-forwarder contract the plain forwarders meet;
# its behaviour is pinned by a byte-identical `EFA()` == `efa_fit()` regression test instead.

#' Exploratory factor analysis (EFA)
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `EFA()` has been superseded by [efa_fit()], which is the recommended interface going
#' forward. `efa_fit()` keeps the primary choices (data, factors, estimator, rotation,
#' standard errors) as top-level arguments and collects the estimation and rotation tuning
#' knobs into two control objects, [estimate_control()] and [rotate_control()]. `EFA()`
#' remains available and unchanged -- its full flat argument list still works exactly as
#' before -- so existing code keeps running.
#'
#' @inheritParams efa_fit
#' @param N numeric. The number of observations; passed to [efa_fit()] as `n_obs`.
#' @param method character. The estimator used to fit the EFA; passed to [efa_fit()]
#'  as its `estimator` argument. One of "PAF", "ML", "ULS", "MINRES" (an accepted
#'  alias of "ULS"), or "DWLS"; see the [efa_fit()] documentation for their
#'  properties and data requirements.
#' @param rotation character. Either perform no rotation ("none"; default), an orthogonal
#'  rotation ("varimax", "equamax", "quartimax", "geominT", "bentlerT", or "bifactorT"), or
#'  an oblique rotation ("promax", "oblimin", "quartimin", "simplimax", "bentlerQ",
#'  "geominQ", or "bifactorQ"). See the [efa_fit()] documentation for their properties.
#' @param type character. If one of "EFAtools" (default), "psych", or "SPSS" is
#'  used, and the following arguments with default NA are left with
#'  NA, the type gives their values: the settings that performed best in Grieder &
#'  Steiner (2022; "EFAtools"), or the settings of the program in that study ("psych" and
#'  "SPSS"; see *The type presets* in [estimate_control()]). Individual
#'  properties can be adapted using one of the three types and specifying some of the
#'  following arguments. If set to "none" additional arguments must be specified depending on the `method`
#'  and `rotation` used (see details).
#' @param max_iter numeric. The maximum number of iterations to perform after which
#' the iterative PAF procedure is halted with a warning. If `type` is one of
#' "EFAtools", "SPSS", or "psych", this is automatically specified if `max_iter` is
#' left to be `NA`, but can be overridden by entering a number. Default is
#' `NA`.
#' @param init_comm character. The method to estimate the initial communalities
#' in `PAF`. "smc" will use squared multiple correlations, "mac" will use
#' maximum absolute correlations, "unity" will use 1s (see details).
#' Default is `NA`.
#' @param criterion numeric. The convergence criterion used for PAF.
#' If the change in communalities from one iteration to the next is smaller than
#' this criterion the solution is accepted and the procedure ends.
#' Default is `NA`.
#' @param criterion_type character. Type of convergence criterion used for
#' PAF. "max_individual" selects the maximum change in any of the
#' communalities from one iteration to the next and tests it against the
#' specified criterion. This is also used by SPSS. "sum" takes the difference of
#' the sum of all communalities in one iteration and the sum of all communalities
#' in the next iteration and tests this against the criterion. This procedure is
#' used by the [psych::fa()] function. Default is `NA`.
#' @param abs_eigen logical. Which algorithm to use in the PAF
#' iterations. If FALSE, the loadings are computed from the eigenvalues. This is
#' also used by the [psych::fa()] function. If TRUE the
#' loadings are computed with the absolute eigenvalues as done by SPSS.
#' Default is `NA`.
#' @param k numeric. Either the power used for computing the target matrix P in
#' the promax rotation or the number of 'close to zero loadings' for the simplimax
#' rotation. If left to `NA` (default), the value for promax depends on the specified type.
#' For simplimax, `nrow(L)`, where L is the matrix of unrotated loadings,
#' is used by default.
#' @param normalize logical. If `TRUE`, a kaiser normalization is
#' performed before the specified rotation. If left to `NA` (default), the value
#' depends on the specified type (see [rotate_control()]).
#' @param p_type character. This specifies how the target
#' matrix P is computed in promax rotation. If "unnorm" it will use the
#' unnormalized target matrix as originally done in Hendrickson and White (1964).
#' This is also used in the psych and stats packages. If "norm" it will use the
#' normalized target matrix as used in SPSS. Default is `NA`.
#' @param precision numeric. The tolerance for stopping in the rotation
#' procedure. Default is 10^-5 for all rotation methods.
#' @param varimax_type character. The type of the varimax rotation performed.
#' If "svd", singular value decomposition is used, as [stats::varimax()] does. If
#' "kaiser", the varimax procedure performed in SPSS is used, following the original
#' procedure from Kaiser (1958) (see details). Default is `NA`.
#' @param order_type character. How to order the factors. "eigen" reorders the
#' factors by descending explained variance; "ss_factors" reorders the factors by
#' descending (unweighted) sum of squared factor loadings per factor. Default is `NA`.
#' @param start_method character. How to specify the starting values for the
#' optimization procedure for ML. Default is "psych" which takes the
#' starting values specified in [psych::fa()]. "factanal" takes the
#' starting values specified in the [stats::factanal()] function.
#' @param random_starts numeric. The number of random starts to use in the
#'  rotation to guard against local minima. Default is 100.
#' @param P_type,randomStarts `r lifecycle::badge("superseded")` Former names of
#'  `p_type` and `random_starts`. Still accepted (silently) for backwards
#'  compatibility; please use the new names.
#' @param ... Additional arguments passed to the rotation procedure (e.g., `maxit` for
#'  the maximum number of iterations).
#'
#' @returns The value of [efa_fit()], a list of class `c("efa", "EFA")`; see there for the
#'   components.
#'
#' @seealso [efa_fit()], [estimate_control()], [rotate_control()]
#'
#' @export
EFA <- function(x, n_factors, N = NA, method = c("PAF", "ML", "ULS", "MINRES", "DWLS"),
                rotation = c("none", "varimax", "equamax", "quartimax", "geominT",
                             "bentlerT", "bifactorT", "promax", "oblimin",
                             "quartimin", "simplimax", "bentlerQ", "geominQ",
                             "bifactorQ"),
                se = c("none", "information", "sandwich", "np-boot"),
                type = c("EFAtools", "psych", "SPSS", "none"), max_iter = NA,
                init_comm = NA, criterion = NA, criterion_type = NA,
                abs_eigen = NA, use = c("pairwise.complete.obs", "all.obs",
                                          "complete.obs", "everything",
                                          "na.or.complete"),
                varimax_type = NA,
                k = NA, normalize = NA, p_type = NA, precision = 1e-5,
                order_type = NA, start_method = "psych",
                cor_method = c("pearson", "spearman", "kendall", "poly", "tetra",
                               "fiml"),
                b_boot = 1000, ci = .95,
                random_starts = 100, seed = NULL,
                P_type = lifecycle::deprecated(),
                randomStarts = lifecycle::deprecated(),
                ...) {
  .local_fixed_notation()

  # Resolve the former argument spellings before translating to the control objects.
  if (lifecycle::is_present(P_type)) p_type <- P_type
  if (lifecycle::is_present(randomStarts)) random_starts <- randomStarts

  # Resolve `type` once so the estimation and rotation controls share one preset, as in the
  # flat interface. efa_fit() match.args the remaining choice
  # arguments and runs every input guard, so nothing else is resolved here.
  type <- match.arg(type)

  # Frozen contract: a `...` argument that the rotation engine cannot consume is ignored.
  # Drop those dots by the exact names the engines read and carry the rest to the engine in
  # the rotation control, the only route efa_fit() offers. With rotation = "none" no engine
  # runs, so all dots are dropped silently.
  #
  # `rotation` is resolved here so the lookup gets a canonical name. The wrapper keeps the
  # case-sensitive match.arg(); the case-insensitive `.match_arg_ci()` of efa_fit() is a
  # successor-only feature, and forwarding the canonical value keeps it away from the frozen
  # argument list.
  rotation <- match.arg(rotation)
  dots <- list(...)
  # Reject the successor-only arguments in the frozen dots: no rotation engine reads them,
  # so the ignore-unknown-dots contract would drop them silently and the fit would run the
  # flat defaults (`estimator` loses to the wrapper's `estimator = method`, the control
  # objects to the ones the wrapper builds below).
  .reject_current_dot(names(dots), "EFA", "efa_fit")
  new_only <- intersect(names(dots), c("estimator", "estimate_control", "rotate_control"))
  if (length(new_only) > 0L) {
    cli::cli_abort(
      c("{.arg {new_only}} {?is/are} not {?an argument/arguments} of {.fn EFA}.",
        "i" = "{.fn EFA} selects the estimator with {.arg method} and takes the tuning
               knobs flat; {.arg estimator} and the control objects belong to
               {.fn efa_fit}."),
      class = "efa_renamed_arg"
    )
  }
  dots <- dots[names(dots) %in% .rotation_dot_extras(rotation)]

  args <- list(x = x, n_obs = N, estimator = method, rotation = rotation,
               se = se, cor_method = cor_method, use = use, b_boot = b_boot, ci = ci,
               seed = seed,
               estimate_control = estimate_control(type = type, init_comm = init_comm,
                                                   criterion = criterion,
                                                   criterion_type = criterion_type,
                                                   max_iter = max_iter, abs_eigen = abs_eigen,
                                                   start_method = start_method),
               rotate_control = do.call(rotate_control,
                                        c(list(type = type, normalize = normalize,
                                               precision = precision, order_type = order_type,
                                               varimax_type = varimax_type, p_type = p_type,
                                               k = k, random_starts = random_starts),
                                          dots)))
  # `n_factors` has no default; do.call() would force it here and turn a call that omitted it
  # (e.g. `EFA(1:5)`) into an eager missing-argument error before efa_fit()'s input checks
  # run, so it is added only when supplied.
  if (!missing(n_factors)) args$n_factors <- n_factors
  do.call(efa_fit, args)
}

#' Exploratory factor analysis on multiple data imputations
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' `EFA_POOLED()` has been superseded by [efa_mi()], which is the recommended
#' interface going forward. It remains available and unchanged so existing code
#' keeps working.
#'
#' @inheritParams efa_mi
#' @param p Numeric in (0, 1). One minus the confidence level of the pooled intervals.
#' @param target_method,consensus_args,fit_pool_method,rmsea_ci_level,rmsr_upper Kept
#'   for compatibility and ignored; see [efa_mi()].
#' @param ... Additional arguments passed to [efa_mi()] and from there to [efa_fit()], in
#'  the flat form of the former interface (e.g. `method`, `rotation`, `type`, `max_iter`,
#'  or the extras of the selected rotation such as `gam`). Names that the former
#'  interface could not use are ignored.
#'
#' @returns The value of [efa_mi()], normally a list of class
#'   `c("efa_mi", "EFA_POOLED", "efa", "EFA")`; see there for the components.
#'
#' @seealso [efa_mi()]
#'
#' @export
EFA_POOLED <- function(data_list,
                       p = 0.05,
                       target_method = c("first_target", "consensus"),
                       align_unrotated = c("signed_tucker_congruence", "none", "procrustes"),
                       fit_pool_method = c("D2"),
                       consensus_args = list(),
                       procrustes_args = list(),
                       rmsea_ci_level = .90,
                       rmsr_upper = TRUE,
                       ...) {
  .local_fixed_notation()
  # The per-imputation fits are rotated, so the frozen filter keeps `rotation` and the
  # extras that the selected rotation's engine reads (the per-rotation contract of EFA()).
  # The rotation is read from the dots as given: the flat interface matched it
  # case-sensitively, and efa_mi() rejects an invalid value.
  dots <- list(...)
  rot <- if (is.character(dots$rotation) && length(dots$rotation) == 1L) {
    dots$rotation
  } else {
    "none"
  }
  # The frozen interface fitted unrotated solutions unless a rotation was given; efa_mi()
  # defaults to oblimin, so pass "none" on explicitly (an abbreviated name counts as given).
  nms <- as.character(names(dots))
  # `n` and `n_` are abbreviations of `n_factors` here; in efa_mi() they also match `n_obs`.
  short <- nms %in% c("n", "n_")
  if (sum(short) == 1L && !"n_factors" %in% nms) names(dots)[short] <- "n_factors"
  if (!any(nzchar(nms) & startsWith("rotation", nms))) dots$rotation <- "none"
  # The arguments that are deprecated on efa_mi() stay formals (the frozen signature) but
  # are not forwarded, so legacy calls give no deprecation warning; efa_mi() ignores them.
  # `p` reaches efa_mi() as its replacement `ci`, unless the call gives `ci` itself.
  if (is.null(dots$ci)) dots$ci <- 1 - p
  do.call(efa_mi,
          c(list(data_list, align_unrotated = align_unrotated,
                 procrustes_args = procrustes_args),
            .repack_flat_dots(.drop_unknown_frozen_dots(
              dots, extras = .rotation_dot_extras(rot), unrotated = FALSE))))
}
