#' Multigroup exploratory factor analysis
#'
#' Fit an exploratory factor analysis in each of several groups at a common
#' number of factors and bring the per-group solutions into one shared
#' orientation so their loadings can be compared. Each group is fitted with
#' [efa_fit()]; the solutions are then aligned either to a symmetric consensus target
#' or to a chosen reference group (see *Alignment*).
#'
#' @details
#' ## Input
#' Groups can be supplied in two ways: raw data together with a grouping vector or
#' column name (`x` a data frame or matrix, `groups` one value per row or the name of a
#' column of `x`), or a named list of per-group data sets in `x` (with `groups` left
#' `NULL`). The list may hold raw data frames or correlation matrices (supply `n_obs`), but
#' not a mix of the two. All groups must contain the same items in the same order; a
#' different item set or order is an error.
#'
#' Every group is fitted at the same `n_factors`. Extra arguments in `...` (for example
#' `estimator`, `rotation`, `cor_method`, or an [estimate_control()] / [rotate_control()])
#' are given unchanged to each [efa_fit()] call, so the estimator and rotation are common to
#' all groups. The `n_factors`-factor model must be identified (non-negative degrees of
#' freedom) for the shared items; otherwise `efa_group()` gives an error.
#'
#' ## Alignment
#' A factor solution is identified only up to a rotation of its factors, so the
#' per-group solutions must be brought into a common orientation before their
#' loadings can be compared. Two strategies are available:
#'
#' - **Consensus** (the default): `efa_group()` builds a symmetric target from all groups
#'   by Generalized Procrustes Analysis of their unrotated loadings (Gower, 1975). Then it
#'   applies the requested rotation criterion to this target (Lorenzo-Seva et al., 2002).
#'   For an orthogonal rotation, every group gets the same orthogonal transform. For an
#'   oblique rotation, every group gets an oblique Procrustes rotation to the target
#'   (Browne, 1972), so each group keeps its own factor intercorrelations. An unrotated
#'   solution, and a two-factor bifactor rotation, use the principal axes of the target.
#'   The iteration starts once from each group, and the target with the smallest loss is
#'   used, so the result does not depend on the order of the groups.
#' - **Reference**: when `reference_group` is given, every group's loadings are aligned
#'   by Procrustes rotation to the loadings of that group, which are kept fixed.
#'
#' In both cases the returned per-group loadings share the column order and sign
#' of the returned `target`.
#'
#' ## Comparing the aligned loadings
#' Because the per-group loadings share one orientation, they can be compared cell by
#' cell. `diffs` summarises the differences per group pair and `flags` gives them per item
#' and factor. A cell is flagged when its absolute difference is at least `delta`. With a
#' bootstrap (`b_boot > 0`), a flagged cell must also have a significant difference. Its
#' p-value comes from the bootstrap standard error. After the Benjamini-Hochberg (1995)
#' adjustment over all cells, it must be below `1 - ci`. The adjustment is necessary because
#' many cells are tested at the same time. With `invariance = TRUE`, each factor and group
#' pair also gets a similarity verdict from the matched Tucker congruence (see *Value*).
#'
#' @param x A data frame or matrix of raw data (with `groups`), or a named list
#'   of per-group data sets -- either raw data frames/matrices or correlation
#'   matrices (all of one kind).
#' @param groups A vector with one value per row of `x`, or the name of the column of `x`
#'   that holds the groups (this column is then not analysed). Only used when `x` is a
#'   single raw data set; leave `NULL` when `x` is a list. Rows with a missing group value
#'   (also an SPSS user-missing value or an `NA` factor level) are dropped with a warning.
#' @param n_factors numeric. The common number of factors extracted in every
#'   group.
#' @param n_obs numeric. The number of observations per group, used only for
#'   correlation-matrix input: either a single value applied to all groups or one
#'   value per group. Ignored for raw data, where the sample size is taken from each group's
#'   data. Default is `NA`.
#' @param reference_group The group to align the others to (a group name or an
#'   integer index). If `NULL` (default), the groups are aligned to the symmetric
#'   consensus target.
#' @param b_boot numeric. The number of non-parametric bootstrap replicates used for the
#'   confidence intervals of the congruences and the loading differences, and for the
#'   p-values of the loading differences. `0` (the default) skips the bootstrap.
#'   Bootstrapping requires raw data; it is skipped with a warning for correlation-matrix
#'   input.
#' @param ci numeric. The confidence level of the bootstrap intervals, a single value in
#'   `(0, 1)`. `1 - ci` is also the significance level of the adjusted p-values that
#'   flag a loading difference. Default is `0.95`.
#' @param seed numeric or `NULL`. An optional seed that makes the analysis reproducible,
#'   also for rotations with random starts. With a seed, the result does not depend on the
#'   number of parallel bootstrap workers ([future_lapply()][future.apply::future_lapply],
#'   set with [future::plan()]). The random-number stream of the caller is restored
#'   afterwards. Default is `NULL`.
#' @param delta numeric. The salience threshold of the loading-difference flags: a cell is
#'   flagged for a group pair only when the absolute difference of the aligned loadings is
#'   at least `delta` (pattern coefficients for an oblique rotation). `0` removes this
#'   condition. Default is `0.1`. To set the geomin criterion parameter, which has the same
#'   name, use `rotate_control(delta = ...)`.
#' @param invariance logical. Whether to add a similarity verdict per factor and group
#'   pair from the Lorenzo-Seva and ten Berge (2006) congruence bands (see *Value*).
#'   Default is `FALSE`.
#' @param se Not used. `efa_group()` sets the standard-error method of the per-group
#'   [efa_fit()] calls itself, so a supplied value is dropped with a warning. Use `b_boot`
#'   for bootstrap intervals. Default is `NULL`.
#' @param ... Additional arguments passed to [efa_fit()] for every group (for
#'   example `estimator`, `rotation`, `cor_method`, `estimate_control`, or
#'   `rotate_control`). A name that is not an [efa_fit()] argument is an error.
#'   The former name `N` of `n_obs` still works.
#'
#' @returns An object of class `efa_group`, a list containing:
#' \item{loadings}{A named list of the aligned per-group loading matrices. Their
#'   columns match the columns of `target` in order and sign.}
#' \item{target}{The alignment target: the symmetric consensus target, or the
#'   reference group's own loadings.}
#' \item{Phi}{A named list of the aligned per-group factor intercorrelations for
#'   an oblique rotation; `NULL` otherwise.}
#' \item{congruence}{Tucker congruence between the aligned group loadings, a list
#'   with: `matrices`, a nested list whose `[[g]][[h]]` element is the
#'   factor-by-factor congruence matrix between groups `g` and `h`; `matched`, a
#'   groups-by-groups-by-factors array of the matched-factor congruences (the diagonal of
#'   each pairwise matrix); and `degenerate`, a groups-by-groups logical matrix flagging
#'   pairs whose congruence is undefined (for example, a near-zero factor), for which the
#'   entries are `NA`. With a bootstrap (`b_boot > 0`, raw data), also: `matched_se`, the
#'   bootstrap standard error of each matched congruence; `matched_ci`, a list of `lower`
#'   and `upper` basic bootstrap confidence limits (Davison & Hinkley, 1997), each a
#'   groups-by-groups-by-factors array; and `n_boot`, the number of bootstrap replicates
#'   that aligned in every group. The replicate congruences are lower than the estimate,
#'   and the basic interval corrects for this. Thus, the interval can lie above the
#'   estimate, and its upper limit is often 1.}
#' \item{diffs}{A data frame with one row per group pair summarising the differences
#'   between their aligned loadings: the mean, median, minimum, and maximum absolute
#'   difference, the root-mean-square difference (`rmse`), and `n_flagged`, the number of
#'   flagged cells.}
#' \item{flags}{A data frame with one row per group pair, item, and factor giving the signed
#'   loading difference (`diff`, the loading in `group_1` minus the loading in `group_2`),
#'   its absolute value (`abs_diff`), and whether it is `flagged`. With a bootstrap,
#'   `ci_lower` and `ci_upper` give the percentile confidence interval of the difference,
#'   `ci_excludes_0` whether it excludes zero, `p_value` the two-sided p-value of the
#'   difference from its bootstrap standard error (normal approximation; Efron & Tibshirani,
#'   1993), and `p_adjusted` the Benjamini-Hochberg adjusted p-value over all rows;
#'   otherwise these are `NA`. The interval and the p-value use different approximations, so
#'   near the limit they can disagree.}
#' \item{invariance}{When `invariance = TRUE`, a data frame with one row per group pair and
#'   factor giving the matched Tucker congruence (`phi`), its bootstrap confidence limits
#'   (`phi_lower`, `phi_upper`; `NA` without a bootstrap), and a `verdict` from the
#'   Lorenzo-Seva and ten Berge (2006) bands of `phi`: "equal" for `phi >= 0.95`, "fair"
#'   for `[0.85, 0.95)`, and "below fair" for `phi < 0.85`. The bands describe the size of
#'   the congruence; they are not a test. Tucker's congruence does not change when a
#'   factor's loadings are multiplied by a constant, so a factor can be "equal" even when
#'   one group's loadings on it are uniformly stronger; read the verdict together with
#'   `diffs`. `NULL` when `invariance = FALSE`.}
#' \item{efa}{The named list of per-group [efa_fit()] objects (each keeps its own
#'   diagnostics, e.g. `heywood`).}
#' \item{alignment}{The alignment result. On the consensus path, a list with `converged`,
#'   `iterations`, `loss` (the mean over the groups of the sum of squared differences from
#'   the consensus target), `target`, `aligned_loadings`, and `start` (the index of the
#'   group whose start gave the smallest loss; the first such group if several did). Its
#'   `target` and `aligned_loadings` have the orientation before the rotation criterion. For
#'   an oblique rotation, its `procrustes` element holds the oblique Procrustes result of
#'   each group. On the reference path, this is a list with the reference group, the target,
#'   and the Procrustes result of each group. Use `target` and `loadings` above for
#'   comparisons.}
#' \item{settings}{A list of the settings used, including the per-group `N`, the
#'   alignment method, the name of the group in `alignment$start`
#'   (`alignment_start`, `NULL` on the reference path), the orientation of the consensus
#'   target (`gauge`: the rotation's own name, `"principal_axes"`, or `"identity"` for a
#'   single factor; `NULL` on the reference path), the rotation, the estimator, the
#'   input type, whether a bootstrap is available (`can_bootstrap`), and `seed`.}
#'
#' @references
#' Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical
#' and powerful approach to multiple testing. *Journal of the Royal Statistical Society:
#' Series B*, 57, 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x
#'
#' Browne, M. W. (1972). Oblique rotation to a partially specified target. *British
#' Journal of Mathematical and Statistical Psychology*, 25, 207-212.
#' doi: 10.1111/j.2044-8317.1972.tb00492.x
#'
#' Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their Application*.
#' Cambridge University Press.
#'
#' Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*.
#' Chapman & Hall.
#'
#' Gower, J. C. (1975). Generalized Procrustes analysis. *Psychometrika*, 40,
#' 33-51. doi: 10.1007/BF02291478
#'
#' Lorenzo-Seva, U., Kiers, H. A. L., & ten Berge, J. M. F. (2002). Techniques for
#' oblique factor rotation of two or more loading matrices to a mixture of simple
#' structure and optimal agreement. *British Journal of Mathematical and Statistical
#' Psychology*, 55, 337-360. doi: 10.1348/000711002760554624
#'
#' Lorenzo-Seva, U., and ten Berge, J. M. F. (2006). Tucker's congruence coefficient as a
#' meaningful index of factor similarity. *Methodology*, 2, 57-64.
#' doi: 10.1027/1614-2241.2.2.57
#'
#' @family factor analysis
#'
#' @export
#'
#' @examples
#' # Raw data split by a grouping vector
#' g <- rep(c("g1", "g2"), length.out = nrow(GRiPS_raw))
#' mg <- efa_group(GRiPS_raw, groups = g, n_factors = 1)
#' mg
#'
#' # Per-pair difference summary and the per-item flag table
#' mg$diffs
#' head(mg$flags)
#'
#' \donttest{
#' # Bootstrap confidence intervals and adjusted p-values, with a similarity verdict
#' mg_ci <- efa_group(GRiPS_raw, groups = g, n_factors = 1, b_boot = 100, seed = 42,
#'                    invariance = TRUE)
#' mg_ci
#'
#' # A named list of correlation matrices sharing the same items, with the default
#' # oblique rotation
#' bands <- list(age_6_8 = WJIV_ages_6_8$cormat, age_14_19 = WJIV_ages_14_19$cormat)
#' Ns <- c(WJIV_ages_6_8$N, WJIV_ages_14_19$N)
#' efa_group(bands, n_factors = 3, n_obs = Ns)
#'
#' # Align to a reference group instead
#' efa_group(bands, n_factors = 3, n_obs = Ns, reference_group = "age_6_8")
#' }
#'
efa_group <- function(x, groups = NULL, n_factors, n_obs = NA,
                      reference_group = NULL, b_boot = 0L, ci = 0.95,
                      seed = NULL, delta = 0.1, invariance = FALSE, se = NULL, ...) {
  .local_fixed_notation()
  if (.has_former_arg(...names(), "efa_group")) return(.recall_renamed("efa_group"))

  # The per-group fits re-label their errors as a failure of one group, so reject a bad
  # name in the dots here, where the message can name it.
  .reject_flat_knobs(...names(), fn = "efa_group")
  .reject_unknown_fit_dots(...names(), fn = "efa_group")
  efa_args <- list(...)
  .assert_args({
    checkmate::assert_count(n_factors, positive = TRUE)
    checkmate::assert_count(b_boot)
  })
  b_boot <- as.integer(b_boot)
  if (b_boot == 1L) {
    cli::cli_abort(
      c("{.arg b_boot} must be 0 (no bootstrap) or at least 2.",
        "x" = "You supplied {.arg b_boot} = {b_boot}.",
        "i" = "A bootstrap confidence interval is built from the spread across replicates and is
               undefined below two of them."),
      class = "efa_group_bad_b_boot"
    )
  }
  if (!checkmate::test_number(ci) || ci <= 0 || ci >= 1) {
    cli::cli_abort("{.arg ci} must be a single number strictly between 0 and 1.",
                   class = "efa_group_bad_ci")
  }
  .assert_args({
    checkmate::assert_number(seed, finite = TRUE, null.ok = TRUE)
    checkmate::assert_number(delta, lower = 0, finite = TRUE)
    checkmate::assert_flag(invariance)
  })

  resolved <- .efa_group_resolve_input(x, groups)
  group_data <- resolved$group_data
  group_names <- names(group_data)
  input_type <- resolved$input_type
  m <- length(group_data)

  # Correlation matrices carry no cases to resample.
  do_boot <- b_boot > 0L && input_type == "raw"
  if (b_boot > 0L && input_type != "raw") {
    cli::cli_warn(
      c("Bootstrap confidence intervals for the congruences need raw data.",
        "i" = "{.arg x} holds correlation matrices, which carry no cases to resample; the point estimates are returned without intervals."),
      class = "efa_group_boot_unavailable"
    )
  }

  if (m < 2L) {
    cli::cli_abort(
      c("{.fn efa_group} needs at least two groups.",
        "x" = "Found {m} group{?s}."),
      class = "efa_group_too_few_groups"
    )
  }

  .efa_group_check_items(group_data)
  p <- ncol(group_data[[1L]])

  ref_requested <- !is.null(reference_group)
  ref_idx <- if (ref_requested) .efa_group_resolve_reference(reference_group, group_names)

  # Non-negative EFA degrees of freedom (the Ledermann bound); this also rules out k >= p.
  df <- .efa_df(p, n_factors)
  if (df < 0) {
    cli::cli_abort(
      c("The {n_factors}-factor model is under-identified for {p} variable{?s}.",
        "x" = "It has {df} degree{?s} of freedom; a non-negative value is required.",
        "i" = "Extract fewer factors or include more variables."),
      class = "efa_group_under_identified"
    )
  }

  Ns_in <- .efa_group_resolve_N(n_obs, m, input_type)

  # One seeded stream for the whole call, restored on exit. The per-group fits get
  # seed = NULL so that they continue this stream; keep the loop serial for this reason.
  .set_local_seed(seed)

  # `se` is a formal only so that R does not partially match it to `seed`.
  if (!is.null(se)) {
    cli::cli_warn(
      "{.arg se} is ignored by {.fn efa_group}; use {.arg b_boot} for congruence confidence intervals.",
      class = "efa_group_se_ignored"
    )
  }
  boot_cubes <- if (do_boot) stats::setNames(vector("list", m), group_names)

  # The fits give the same warning once per group; collect them and give each kind once,
  # with the groups that raised it. The missing-N and the missing-chi-square warnings concern
  # fit indices, which efa_group() does not report, and efa_group() reports failed replicates
  # itself.
  muffled <- c("efa_fit_na_n", "efa_scaled_chisq_unavailable", "efa_boot_replicate_failed",
               "efa_se_unreliable")
  fit_warnings <- list()
  fits <- stats::setNames(vector("list", m), group_names)
  for (g in seq_len(m)) {
    # Only the unrotated replicates are read, so the other bootstraps are skipped.
    fit_args <- c(list(x = group_data[[g]], n_factors = n_factors, n_obs = Ns_in[[g]]),
                  efa_args, list(unrot_boot_only = TRUE))
    if (do_boot) {
      fit_args <- c(fit_args,
                    list(se = "np-boot", b_boot = b_boot, ci = ci, seed = NULL))
    }
    fit_g <- withCallingHandlers(
      tryCatch(do.call(.efa_fit, fit_args), error = function(e) e),
      warning = function(w) {
        if (!inherits(w, muffled)) {
          fit_warnings[[length(fit_warnings) + 1L]] <<- list(w = w, d = group_names[[g]])
        }
        invokeRestart("muffleWarning")
      }
    )
    if (inherits(fit_g, "error")) {
      .rethrow_fit_warnings(fit_warnings, m, unit = "group")
      cli::cli_abort(
        "The {.fn efa_fit} fit failed for group {.val {group_names[[g]]}}.",
        class = "efa_group_fit_failed", parent = fit_g
      )
    }
    if (do_boot) {
      boot_cubes[[g]] <- fit_g$replicates$unrot_loadings
      fit_g <- .efa_strip_boot(fit_g)
    }
    fits[[g]] <- fit_g
  }
  .rethrow_fit_warnings(fit_warnings, m, unit = "group")

  # The estimator and rotation are common to all groups.
  settings1 <- fits[[1L]]$settings
  rotation <- settings1$rotation
  rotation_type <- if (is.null(rotation)) "none" else .rotation_family(rotation)
  oblique <- rotation_type == "oblique" && n_factors >= 2L

  unrot_loadings <- lapply(fits, function(f) .change_class(f$unrot_loadings, "matrix"))
  rot_loadings <- if (rotation_type != "none") {
    lapply(fits, function(f) .change_class(f$rot_loadings, "matrix"))
  }

  if (ref_requested) {
    ref_loadings <- if (rotation_type == "none") {
      unrot_loadings[[ref_idx]]
    } else {
      rot_loadings[[ref_idx]]
    }
    ref_phi <- if (oblique) .change_class(fits[[ref_idx]]$Phi, "matrix")
    aligned <- .efa_group_align_reference(
      unrot_loadings = unrot_loadings, ref_loadings = ref_loadings,
      ref_idx = ref_idx, ref_phi = ref_phi, oblique = oblique,
      group_names = group_names
    )
  } else {
    # The criterion parameters the fits were rotated with (`gam`, `delta`) must also
    # reach the rotation of the consensus target; `maxit` is a solver budget, not part of
    # the criterion.
    rc <- efa_args$rotate_control
    rotation_args <- if (inherits(rc, "efa_rotate_control")) {
      crit_extras <- setdiff(.rotation_dot_extras(rotation), "maxit")
      rc$extra_args[intersect(names(rc$extra_args), crit_extras)]
    } else {
      list()
    }
    aligned <- .efa_group_align_consensus(
      unrot_loadings = unrot_loadings, rot_loadings = rot_loadings,
      rotation_type = rotation_type, oblique = oblique, group_names = group_names,
      rotation = rotation, rot_settings = settings1, rotation_args = rotation_args
    )
  }

  congruence <- .efa_group_congruence(aligned$loadings)

  # Each replicate is aligned to the frozen point-estimate target, as the point estimate is.
  if (do_boot) {
    boot <- .efa_group_boot(boot_cubes, aligned$target, oblique, ci,
                            matched = congruence$matched)
    congruence$matched_se <- boot$matched_se
    congruence$matched_ci <- boot$matched_ci
    congruence$n_boot <- boot$n_boot
  }

  diffs <- .efa_group_diffs(aligned$loadings, delta,
                            boot = if (do_boot) boot$diff, alpha = 1 - ci)

  invariance_tbl <- if (invariance) .efa_group_invariance(congruence)

  Ns_used <- vapply(fits, function(f) {
    n <- f$settings$N
    if (is.null(n)) NA_real_ else as.numeric(n)
  }, numeric(1L))
  names(Ns_used) <- group_names

  settings <- list(
    n_factors = n_factors,
    N = Ns_used,
    reference_group = if (ref_requested) group_names[[ref_idx]] else NULL,
    alignment = if (ref_requested) "reference" else "consensus",
    alignment_start = if (ref_requested) NULL else group_names[[aligned$alignment$start]],
    gauge = aligned$gauge,
    rotation = rotation,
    rotation_family = rotation_type,
    estimator = settings1$estimator,
    cor_method = settings1$cor_method,
    input_type = input_type,
    can_bootstrap = input_type == "raw",
    b_boot = if (do_boot) b_boot else 0L,
    ci = ci,
    delta = delta,
    invariance = invariance,
    seed = seed,
    groups = group_names,
    efa_args = efa_args
  )

  .new_efa_group(
    loadings = aligned$loadings,
    target = aligned$target,
    Phi = aligned$Phi,
    congruence = congruence,
    diffs = diffs$diffs,
    flags = diffs$flags,
    invariance = invariance_tbl,
    efa = fits,
    alignment = aligned$alignment,
    settings = settings
  )
}


# Assemble an efa_group object with its fixed field set and class.
.new_efa_group <- function(loadings, target, Phi, congruence, diffs, flags,
                           invariance, efa, alignment, settings) {
  structure(
    list(
      loadings = loadings,
      target = target,
      Phi = Phi,
      congruence = congruence,
      diffs = diffs,
      flags = flags,
      invariance = invariance,
      efa = efa,
      alignment = alignment,
      settings = settings
    ),
    class = "efa_group"
  )
}


# Resolve `x`/`groups` into a named list of per-group data plus the input type
# ("raw" or "cormat"). Single raw data are split by `groups` (a vector or a column name);
# a list is taken as already-split groups (all raw or all correlation matrices).
.efa_group_resolve_input <- function(x, groups, call = rlang::caller_env()) {

  if (is.data.frame(x) || is.matrix(x)) {
    if (.is_cormat(x)) {
      cli::cli_abort(
        c("A correlation matrix cannot be split into groups.",
          "x" = "{.arg x} looks like a correlation matrix, which carries no cases to split.",
          "i" = "Supply raw data with a {.arg groups} vector, or a named list of per-group correlation matrices."),
        class = "efa_group_cormat_needs_list", call = call
      )
    }
    if (is.null(groups)) {
      cli::cli_abort(
        c("A single data set needs a {.arg groups} vector.",
          "i" = "Supply {.arg groups} (one value per row of {.arg x}, or a column name), or pass a named list of per-group data sets."),
        class = "efa_group_needs_groups", call = call
      )
    }
    # Before the split, because subsetting can remove the attributes that define them.
    x <- .user_na_to_na(x)
    if (is.character(groups) && length(groups) == 1L && nrow(x) != 1L &&
        groups %in% colnames(x)) {
      col <- groups
      groups <- if (is.data.frame(x)) x[[col]] else x[, col]
      x <- x[, colnames(x) != col, drop = FALSE]
    }
    if (length(groups) != nrow(x)) {
      cli::cli_abort(
        c("{.arg groups} must have one value per row of {.arg x} or name a column of {.arg x}.",
          "x" = "{.arg x} has {nrow(x)} row{?s} but {.arg groups} has length {length(groups)}."),
        class = "efa_group_groups_length", call = call
      )
    }

    # factor() also turns an NA level (from addNA()) into missing values and drops empty
    # levels, so that they do not become zero-row groups.
    g <- factor(.user_na_to_na(groups))
    na_g <- is.na(g)
    if (any(na_g)) {
      cli::cli_warn(
        "{sum(na_g)} row{?s} with a missing group value {?was/were} dropped.",
        class = "efa_group_na_group", call = call
      )
      x <- x[!na_g, , drop = FALSE]
      g <- g[!na_g]
    }

    lv <- levels(g)
    group_data <- lapply(lv, function(l) x[g == l, , drop = FALSE])
    names(group_data) <- lv
    return(list(group_data = group_data, input_type = "raw"))
  }

  if (is.list(x) && !inherits(x, "efa_simulated")) {
    if (!is.null(groups)) {
      cli::cli_abort(
        c("{.arg groups} is only used with a single data set.",
          "i" = "When {.arg x} is a list of groups, drop {.arg groups}."),
        class = "efa_group_groups_with_list", call = call
      )
    }

    for (i in seq_along(x)) {
      if (!inherits(x[[i]], c("matrix", "data.frame"))) {
        cli::cli_abort(
          c("Every element of the group list must be a matrix or data frame.",
            "x" = "Element {i} is {.obj_type_friendly {x[[i]]}}."),
          class = "efa_group_input", call = call
        )
      }
    }

    is_cm <- vapply(x, .is_cormat, logical(1L))
    if (length(unique(is_cm)) > 1L) {
      cli::cli_abort(
        c("The group list mixes correlation matrices and raw data.",
          "i" = "Supply either all raw data sets or all correlation matrices."),
        class = "efa_group_mixed_input", call = call
      )
    }

    nm <- names(x)
    gen <- paste0("group", seq_along(x))
    if (is.null(nm)) {
      nm <- gen
    } else {
      nm[!nzchar(nm) | is.na(nm)] <- gen[!nzchar(nm) | is.na(nm)]
    }

    if (anyDuplicated(nm)) {
      dup <- unique(nm[duplicated(nm)])
      cli::cli_abort(
        c("The groups must have unique names.",
          "x" = "Duplicated group name{?s}: {.val {dup}}."),
        class = "efa_group_duplicate_groups", call = call
      )
    }

    # Item names given as row names only must be there for the comparison of the items.
    group_data <- if (is_cm[[1L]]) lapply(x, .assert_cor_input) else x
    names(group_data) <- nm
    return(list(group_data = group_data,
                input_type = if (isTRUE(is_cm[[1L]])) "cormat" else "raw"))
  }

  # An efa_simulate() result holds its data sets in `data`.
  hint <- if (inherits(x, "efa_simulated")) {
    if (is.null(x$data)) {
      "It contains no data ({.code return_pop = TRUE}). Simulate data with {.code return_pop = FALSE}."
    } else if (is.list(x$data)) {
      "Use its data sets as the groups: {.code x$data}."
    } else {
      "Use its data, {.code x$data}, with a {.arg groups} vector."
    }
  }
  cli::cli_abort(
    c("{.arg x} must be raw data (with {.arg groups}) or a named list of per-group data sets.",
      "x" = "You supplied {.obj_type_friendly {x}}.", "i" = hint),
    class = "efa_group_input", call = call
  )
}


# Abort unless every group has the same items in the same order. Item identity is
# compared by column name when names are present, otherwise only the count.
.efa_group_check_items <- function(group_data) {
  ref_names <- colnames(group_data[[1L]])
  ref_p <- ncol(group_data[[1L]])

  for (i in seq_along(group_data)[-1L]) {
    gi <- group_data[[i]]
    if (ncol(gi) != ref_p) {
      cli::cli_abort(
        c("All groups must have the same items.",
          "x" = "Group {i} has {ncol(gi)} item{?s} but group 1 has {ref_p}."),
        class = "efa_group_unequal_items"
      )
    }
    ni <- colnames(gi)
    if (!identical(ni, ref_names)) {
      msg <- if (!is.null(ni) && !is.null(ref_names) && setequal(ni, ref_names)) {
        c("All groups must have their items in the same order.",
          "x" = "Group {i} has the same items as group 1 but in a different order.",
          "i" = "Reorder the columns so every group matches.")
      } else {
        c("All groups must have the same items.",
          "x" = "The item names in group {i} do not match group 1.")
      }
      cli::cli_abort(msg, class = "efa_group_unequal_items")
    }
  }
  invisible(TRUE)
}


# The N to pass to each efa_fit() call: NA for raw data (efa_fit() derives it from the data),
# a single value recycled or one value per group for correlation matrices.
.efa_group_resolve_N <- function(N, m, input_type) {
  if (input_type == "raw") {
    return(rep(list(NA), m))
  }
  if (length(N) == 1L) {
    return(rep(list(N), m))
  }
  if (length(N) != m) {
    cli::cli_abort(
      c("{.arg n_obs} must be a single value or one value per group.",
        "x" = "You supplied {length(N)} value{?s} for {m} group{?s}."),
      class = "efa_group_bad_n"
    )
  }
  as.list(N)
}


# Resolve `reference_group` (a group name or an integer index) to a group index.
.efa_group_resolve_reference <- function(reference_group, group_names) {
  m <- length(group_names)
  if (length(reference_group) != 1L) {
    cli::cli_abort("{.arg reference_group} must be a single group name or index.",
                   class = "efa_group_bad_reference")
  }
  if (is.character(reference_group)) {
    idx <- match(reference_group, group_names)
    if (is.na(idx)) {
      cli::cli_abort(
        c("{.arg reference_group} must name one of the groups.",
          "x" = "{.val {reference_group}} is not one of {.val {group_names}}."),
        class = "efa_group_bad_reference"
      )
    }
    return(idx)
  }
  if (is.numeric(reference_group) && is.finite(reference_group) &&
      reference_group == round(reference_group) &&
      reference_group >= 1L && reference_group <= m) {
    return(as.integer(reference_group))
  }
  cli::cli_abort(
    c("{.arg reference_group} must be a group name or an integer between 1 and {m}.",
      "x" = "You supplied {reference_group}."),
    class = "efa_group_bad_reference"
  )
}


# Consensus alignment: an orthogonal GPA consensus M of the unrotated loadings (Gower,
# 1975), put in the frame of the requested criterion by .consensus_gauge(). Orthogonal and
# unrotated solutions apply the gauge transform to every aligned group; oblique solutions
# rotate every group to the gauged target by oblique Procrustes rotation, so each group keeps
# its own factor intercorrelations (Browne, 1972; Lorenzo-Seva et al., 2002).
.efa_group_align_consensus <- function(unrot_loadings, rot_loadings, rotation_type,
                                       oblique, group_names, rotation, rot_settings,
                                       rotation_args) {
  # The iteration can stop at a local minimum that depends on its start. Start from every
  # group and keep the smallest loss. Starts that reach the same minimum differ only by
  # rounding; the first of them is used. A start with a zero factor cannot be matched to the
  # other solutions and is skipped.
  runs <- lapply(
    # Oblique pattern matrices are not orthogonal rotations of the unrotated loadings.
    if (rotation_type == "none" || oblique) unrot_loadings else rot_loadings,
    function(start) {
      tryCatch(.gpa_consensus_target(unrot_loadings, start = start),
               efa_zero_column = identity)
    }
  )
  loss <- vapply(runs, function(r) if (inherits(r, "condition")) Inf else r$loss, numeric(1L))
  if (all(is.infinite(loss))) rlang::cnd_signal(runs[[1L]])
  best <- which(loss - min(loss) < 1e-8)[[1L]]
  consensus <- runs[[best]]
  consensus$start <- best
  if (!consensus$converged) {
    cli::cli_warn(
      c("The consensus alignment did not meet its convergence criterion.",
        "i" = "Use {.arg reference_group} to align all groups to one group."),
      class = "efa_group_align_failed"
    )
  }

  M <- unname(consensus$target)
  gauged <- .consensus_gauge(M, rotation, rotation_type, rot_settings, rotation_args)
  target <- gauged$target
  ord <- .order_factors(colSums(target^2), general_first = .is_bifactor(gauged$gauge))
  D <- diag(.reflect_signs(target[, ord, drop = FALSE]), nrow = length(ord))
  target <- target[, ord, drop = FALSE] %*% D
  dimnames(target) <- dimnames(consensus$target)

  Phi <- NULL
  if (oblique) {
    pr <- .efa_group_procrustes(unrot_loadings, target, oblique = TRUE)
    consensus$procrustes <- pr
    loadings <- lapply(pr, function(r) {
      L <- r$loadings
      dimnames(L) <- dimnames(target)
      L
    })
    Phi <- lapply(pr, function(r) r$Phi)
  } else {
    loadings <- lapply(consensus$aligned_loadings, function(L) {
      Lg <- (unname(L) %*% gauged$Q)[, ord, drop = FALSE] %*% D
      dimnames(Lg) <- dimnames(target)
      Lg
    })
  }
  names(loadings) <- group_names

  list(loadings = loadings, target = target, Phi = Phi,
       alignment = consensus, gauge = gauged$gauge)
}


# Put the consensus frame M in the frame of the requested rotation criterion. Returns the
# gauged target, the orthogonal transform `Q` (NULL for an oblique criterion, whose groups
# are aligned to the target instead), and a `gauge` label.
#
# Every simple-structure criterion depends on the loadings alone, so rotating M Q0 gives the
# same optimum as rotating M: a different group order, which hands over M Q0, gives the same
# target. Two measures protect this against a solver that finds a local optimum: M is first
# put in its principal axes (exactly order-invariant), and the solver runs at a tolerance of
# 1e-10 with a fixed 100 random starts, independent of `random_starts`. Kaiser
# normalization and the criterion parameters are taken from the fits, because they change
# what the criterion optimizes. The principal axes are used when no criterion identifies a
# frame -- an unrotated solution, or a bifactor rotation with two factors, whose criterion is
# then zero for every rotation -- and, with a warning, when the rotation fails.
.consensus_gauge <- function(M, rotation, rotation_type, rot_settings = list(),
                             rotation_args = list()) {

  if (ncol(M) < 2L) return(list(Q = diag(1), target = M, gauge = "identity"))

  V <- eigen(crossprod(M), symmetric = TRUE)$vectors
  P <- V %*% diag(.reflect_signs(M %*% V), nrow = ncol(M))
  Mc <- M %*% P
  orthogonal <- rotation_type == "orthogonal"
  principal_axes <- list(Q = if (orthogonal || rotation_type == "none") P,
                         target = Mc, gauge = "principal_axes")
  if (rotation_type == "none" ||
      (.is_bifactor(rotation) && ncol(M) < 3L)) {
    return(principal_axes)
  }

  normalize <- rot_settings$normalize %||% TRUE
  strong <- list(eps = 1e-10, normalize = normalize, randomStarts = 100L)
  err <- NULL
  res <- tryCatch(
    withCallingHandlers(
      if (rotation == "varimax") {
        # .VARIMAX_SPSS and stats::varimax optimize the same criterion, so `varimax_type`
        # is not needed; the floored Kaiser weights keep a zero row from aborting.
        list(Th = .varimax_svd(Mc, normalize = normalize, precision = 1e-10)$rotmat)
      } else if (rotation == "promax") {
        list(loadings = .rotate_promax(Mc, normalize = normalize,
                                       P_type = rot_settings$P_type, precision = 1e-10,
                                       order_type = rot_settings$order_type,
                                       varimax_type = rot_settings$varimax_type,
                                       k = rot_settings$k)$rot_loadings)
      } else if (orthogonal) {
        do.call(.orth_engines[[rotation]], c(list(Mc), strong, rotation_args))
      } else {
        do.call(.oblq_engines[[rotation]],
                c(list(Mc, k = rot_settings$k), strong, rotation_args))
      },
      # The fits have already reported their own convergence.
      efa_rotation_no_convergence = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) {
      err <<- e
      NULL
    }
  )

  out <- if (orthogonal) res$Th else res$loadings
  if (!is.matrix(out) || !all(is.finite(out))) {
    cli::cli_warn(
      c("The {.val {rotation}} rotation of the consensus target failed;
         its principal-axes orientation is reported instead.",
        "i" = "The group alignment itself succeeded; see {.code settings$gauge}."),
      class = "efa_group_gauge_failed", parent = err
    )
    return(principal_axes)
  }
  if (orthogonal) {
    Q <- P %*% out
    list(Q = Q, target = M %*% Q, gauge = rotation)
  } else {
    list(Q = NULL, target = unclass(out), gauge = rotation)
  }
}


# Procrustes-rotate the unrotated loadings of the groups `idx` to `target` (orthogonally,
# or obliquely for an oblique rotation); warn when a group has no valid rotation.
.efa_group_procrustes <- function(unrot_loadings, target, oblique,
                                  idx = seq_along(unrot_loadings)) {
  rotation <- if (oblique) "oblique" else "orthogonal"
  pr <- lapply(unrot_loadings[idx], function(A) {
    efa_procrustes(a = A, target = target, rotation = rotation)
  })
  if (!all(vapply(pr, function(r) isTRUE(r$valid), logical(1L)))) {
    cli::cli_warn(
      c("At least one group could not be aligned to a valid rotation.",
        "i" = "Inspect {.code alignment$procrustes}; the best available alignment is used."),
      class = "efa_group_align_failed"
    )
  }
  pr
}


# Reference alignment: keep the reference group's loadings fixed and Procrustes-rotate
# every other group's unrotated loadings to them.
.efa_group_align_reference <- function(unrot_loadings, ref_loadings, ref_idx,
                                       ref_phi, oblique, group_names) {
  m <- length(unrot_loadings)
  others <- seq_len(m)[-ref_idx]
  pr <- .efa_group_procrustes(unrot_loadings, ref_loadings, oblique, idx = others)

  loadings <- stats::setNames(vector("list", m), group_names)
  loadings[[ref_idx]] <- ref_loadings
  loadings[others] <- lapply(pr, function(r) r$loadings)
  phis <- NULL
  if (oblique) {
    phis <- stats::setNames(vector("list", m), group_names)
    phis[[ref_idx]] <- ref_phi
    phis[others] <- lapply(pr, function(r) r$Phi)
  }
  procrustes <- stats::setNames(vector("list", m), group_names)
  procrustes[others] <- pr
  valid <- rep(TRUE, m)
  valid[others] <- vapply(pr, function(r) isTRUE(r$valid), logical(1L))

  alignment <- list(
    method = "reference",
    reference = group_names[[ref_idx]],
    reference_index = ref_idx,
    target = ref_loadings,
    procrustes = procrustes,
    valid = stats::setNames(valid, group_names)
  )

  list(loadings = loadings, target = ref_loadings, Phi = phis, alignment = alignment)
}


# Pairwise Tucker congruence between the aligned group loadings: the full factor-by-factor
# matrix for every pair, the matched-factor congruences (each diagonal) as a groups-by-
# groups-by-factors array, and a flag for pairs whose congruence is undefined (a near-zero
# factor), which are NA rather than an error.
.efa_group_congruence <- function(loadings) {
  m <- length(loadings)
  group_names <- names(loadings)
  k <- ncol(loadings[[1L]])

  fac_names <- colnames(loadings[[1L]])
  if (is.null(fac_names)) fac_names <- paste0("F", seq_len(k))

  na_mat <- matrix(NA_real_, k, k, dimnames = list(fac_names, fac_names))

  matrices <- stats::setNames(vector("list", m), group_names)
  for (g in seq_len(m)) {
    matrices[[g]] <- stats::setNames(vector("list", m), group_names)
  }

  matched <- array(
    NA_real_, dim = c(m, m, k),
    dimnames = list(group_names, group_names, fac_names)
  )
  degenerate <- matrix(FALSE, m, m, dimnames = list(group_names, group_names))

  # Upper triangle and diagonal; the reverse pair is the transpose.
  for (i in seq_len(m)) {
    for (j in i:m) {
      cij <- tryCatch(
        .tucker_congruence(loadings[[i]], loadings[[j]]),
        efa_zero_column = function(e) NULL,
        efa_undefined_congruence = function(e) NULL
      )

      if (is.null(cij)) {
        matrices[[i]][[j]] <- na_mat
        degenerate[i, j] <- TRUE
        if (i != j) {
          matrices[[j]][[i]] <- na_mat
          degenerate[j, i] <- TRUE
        }
        next
      }

      dimnames(cij) <- list(fac_names, fac_names)
      d <- diag(cij)
      matrices[[i]][[j]] <- cij
      matched[i, j, ] <- d
      if (i != j) {
        matrices[[j]][[i]] <- t(cij)
        matched[j, i, ] <- d
      }
    }
  }

  list(matrices = matrices, matched = matched, degenerate = degenerate)
}


# Drop the bootstrap payload from a group fit, so the stored fit has the same shape with
# or without a bootstrap (the replicate cube is kept separately before this).
.efa_strip_boot <- function(fit) {
  fit$SE <- NULL
  fit$CI <- NULL
  fit$replicates <- NULL
  fit$standardized_residuals <- NULL
  fit$settings$se <- "none"
  fit
}


# Bootstrap of the matched congruences and the loading differences. `boot_cubes` holds one
# p x k x b cube of replicate unrotated loadings per group. Every replicate is aligned to the
# frozen point-estimate `target` by Procrustes rotation, as the point estimate is; a replicate
# is used only when every group aligned in it. The congruence gets the replicate SD as its
# standard error and the basic bootstrap limits 2 est - q(1 - a/2), 2 est - q(a/2), kept in
# [-1, 1] (Davison & Hinkley, 1997, eq. 5.6): the replicates have sampling error in both
# groups, so their congruences are lower than the estimate by about the bias of the estimate
# itself, and the reflection corrects for this. At a true congruence of exactly 1, no
# interval type contains it. The differences get percentile limits and the replicate SD as
# their standard error.
.efa_group_boot <- function(boot_cubes, target, oblique, ci, matched) {
  m <- length(boot_cubes)
  group_names <- names(boot_cubes)
  b <- dim(boot_cubes[[1L]])[3L]
  rotation <- if (oblique) "oblique" else "orthogonal"

  target <- as.matrix(target)
  p <- nrow(target)
  k <- ncol(target)
  fac_names <- dimnames(matched)[[3L]]
  item_names <- rownames(target)
  if (is.null(item_names)) item_names <- paste0("V", seq_len(p))

  # The oblique solver is left at random_starts = 0: warm-started from the orthogonal
  # solution it draws no random numbers, which keeps the result worker-count-independent.
  aligned <- vector("list", m)
  valid <- matrix(FALSE, nrow = m, ncol = b)
  for (g in seq_len(m)) {
    cube <- boot_cubes[[g]]
    ag <- array(NA_real_, dim = c(p, k, b))
    for (i in seq_len(b)) {
      Li <- cube[, , i]
      if (!all(is.finite(Li))) next
      pr <- tryCatch(
        efa_procrustes(a = Li, target = target, rotation = rotation),
        error = function(e) NULL
      )
      if (is.null(pr) || !isTRUE(pr$valid)) next
      ag[, , i] <- pr$loadings
      valid[g, i] <- TRUE
    }
    aligned[[g]] <- ag
  }

  comp <- which(apply(valid, 2L, all))
  n_valid <- length(comp)
  if (n_valid == 0L) {
    cli::cli_abort(
      c("All {b} bootstrap replicate{?s} failed; no congruence confidence intervals could be computed.",
        "i" = "The resampled correlation matrices may be degenerate; try more observations or fewer factors."),
      class = "efa_group_boot_all_failed"
    )
  }
  if (n_valid < b) {
    n_failed <- b - n_valid
    cli::cli_warn(
      c("{n_failed} bootstrap replicate{?s} failed and {?was/were} excluded.",
        "i" = "The bootstrap results are based on {n_valid} replicate{?s}."),
      class = "efa_group_boot_failed"
    )
  }

  l_ci <- (1 - ci) / 2
  probs <- c(l_ci, ci + l_ci)
  dn3 <- list(group_names, group_names, fac_names)
  matched_se <- array(NA_real_, dim = c(m, m, k), dimnames = dn3)
  matched_lower <- matched_se
  matched_upper <- matched_se
  dn4 <- list(group_names, group_names, item_names, fac_names)
  diff_lower <- array(NA_real_, dim = c(m, m, p, k), dimnames = dn4)
  diff_upper <- diff_lower
  diff_se <- diff_lower
  # A group is exactly congruent with itself.
  for (a in seq_len(m)) {
    matched_se[a, a, ] <- 0
    matched_lower[a, a, ] <- matched_upper[a, a, ] <- matched[a, a, ]
  }

  for (a in seq_len(m - 1L)) {
    for (h in (a + 1L):m) {
      # Matched congruence per usable replicate; a degenerate replicate is NA.
      cong <- vapply(comp, function(i) {
        tryCatch(
          diag(.tucker_congruence(aligned[[a]][, , i], aligned[[h]][, , i])),
          efa_zero_column = function(e) rep(NA_real_, k),
          efa_undefined_congruence = function(e) rep(NA_real_, k)
        )
      }, numeric(k))
      agg <- .array_se_ci(matrix(cong, nrow = k), probs, M = 1L)
      est <- matched[a, h, ]
      matched_se[a, h, ] <- matched_se[h, a, ] <- agg$se
      # Both reflected limits can lie outside the range of a congruence.
      matched_lower[a, h, ] <- matched_lower[h, a, ] <-
        pmin(pmax(2 * est - agg$ci$upper, -1), 1)
      matched_upper[a, h, ] <- matched_upper[h, a, ] <-
        pmin(pmax(2 * est - agg$ci$lower, -1), 1)

      # Both groups share the frozen target, so cell (v, f) of one matches cell (v, f) of
      # the other. Only the pairs a < h are used.
      dab <- aligned[[a]][, , comp, drop = FALSE] - aligned[[h]][, , comp, drop = FALSE]
      agg <- .array_se_ci(dab, probs)
      diff_lower[a, h, , ] <- agg$ci$lower
      diff_upper[a, h, , ] <- agg$ci$upper
      diff_se[a, h, , ] <- agg$se
    }
  }

  list(matched_se = matched_se,
       matched_ci = list(lower = matched_lower, upper = matched_upper),
       n_boot = n_valid,
       diff = list(lower = diff_lower, upper = diff_upper, se = diff_se))
}


# Cross-group loading differences on the aligned loadings: a per-pair summary and a
# per-item, per-factor flag table. A cell is flagged when |diff| >= `delta`; with the
# bootstrap results in `boot`, also when its Benjamini-Hochberg adjusted p-value over all
# cells is below `alpha` (Benjamini & Hochberg, 1995). The p-value is the normal
# approximation 2 Phi(-|diff| / SE) with the bootstrap SE (Efron & Tibshirani, 1993,
# ch. 16). A p-value counted from the replicates cannot be smaller than 2 / (b + 1), which
# after the adjustment over many cells would leave no cell flaggable at usual b.
.efa_group_diffs <- function(loadings, delta, boot = NULL, alpha = 0.05) {
  m <- length(loadings)
  group_names <- names(loadings)
  p <- nrow(loadings[[1L]])
  k <- ncol(loadings[[1L]])

  item_names <- rownames(loadings[[1L]])
  if (is.null(item_names)) item_names <- paste0("V", seq_len(p))
  item_names <- make.unique(item_names)
  fac_names <- colnames(loadings[[1L]])
  if (is.null(fac_names)) fac_names <- paste0("F", seq_len(k))

  n_pairs <- m * (m - 1L) / 2L
  diffs_rows <- vector("list", n_pairs)
  flags_rows <- vector("list", n_pairs)
  r <- 0L
  for (g in seq_len(m - 1L)) {
    for (h in (g + 1L):m) {
      r <- r + 1L
      # decimals = FALSE skips the decimal-agreement scan, which only efa_compare() prints.
      cmp <- .compare_loadings(loadings[[g]], loadings[[h]], corres = FALSE,
                               decimals = FALSE)
      d <- as.vector(cmp$diff)
      ad <- abs(d)
      na <- rep(NA_real_, p * k)
      lo <- if (is.null(boot)) na else as.vector(boot$lower[g, h, , ])
      up <- if (is.null(boot)) na else as.vector(boot$upper[g, h, , ])

      # Column-major labels (item within factor), as as.vector() of a p x k matrix.
      flags_rows[[r]] <- data.frame(
        group_1 = group_names[g],
        group_2 = group_names[h],
        indicator = rep(item_names, times = k),
        factor = rep(fac_names, each = p),
        diff = d,
        abs_diff = ad,
        flagged = ad >= delta,
        ci_lower = lo,
        ci_upper = up,
        ci_excludes_0 = (lo > 0) | (up < 0),
        p_value = if (is.null(boot)) na else 2 * stats::pnorm(-ad / as.vector(boot$se[g, h, , ])),
        p_adjusted = na,
        stringsAsFactors = FALSE
      )

      diffs_rows[[r]] <- data.frame(
        group_1 = group_names[g],
        group_2 = group_names[h],
        mean_abs_diff = cmp$mean_abs_diff,
        median_abs_diff = cmp$median_abs_diff,
        min_abs_diff = cmp$min_abs_diff,
        max_abs_diff = cmp$max_abs_diff,
        rmse = cmp$g,
        n_flagged = NA_integer_,
        stringsAsFactors = FALSE
      )
    }
  }

  flags <- do.call(rbind, flags_rows)
  diffs <- do.call(rbind, diffs_rows)
  if (!is.null(boot)) {
    flags$p_adjusted <- stats::p.adjust(flags$p_value, method = "BH")
    flags$flagged <- flags$flagged & !is.na(flags$p_adjusted) & flags$p_adjusted < alpha
  }
  pair <- rep(seq_len(n_pairs), each = p * k)
  diffs$n_flagged <- vapply(seq_len(n_pairs), function(i) sum(flags$flagged[pair == i]),
                            integer(1L))

  list(diffs = diffs, flags = flags)
}


# Similarity bands for a Tucker congruence (Lorenzo-Seva & ten Berge, 2006): phi >= .95
# "equal", [.85, .95) "fair"; the authors name no band below .85. An NA stays NA.
.invariance_band <- function(phi) {
  out <- rep(NA_character_, length(phi))
  ok <- !is.na(phi)
  out[ok & phi >= 0.95] <- "equal"
  out[ok & phi >= 0.85 & phi < 0.95] <- "fair"
  out[ok & phi < 0.85] <- "below fair"
  out
}


# Similarity verdict per group pair and factor, from the matched congruences, with their
# bootstrap limits when a bootstrap was run.
.efa_group_invariance <- function(congruence) {
  matched <- congruence$matched
  dn <- dimnames(matched)
  group_names <- dn[[1L]]
  fac_names <- dn[[3L]]
  m <- dim(matched)[1L]
  ci <- congruence$matched_ci

  rows <- vector("list", m * (m - 1L) / 2L)
  r <- 0L
  for (g in seq_len(m - 1L)) {
    for (h in (g + 1L):m) {
      r <- r + 1L
      phi <- matched[g, h, ]
      rows[[r]] <- data.frame(
        group_1 = group_names[g],
        group_2 = group_names[h],
        factor = fac_names,
        phi = unname(phi),
        phi_lower = if (is.null(ci)) NA_real_ else unname(ci$lower[g, h, ]),
        phi_upper = if (is.null(ci)) NA_real_ else unname(ci$upper[g, h, ]),
        verdict = .invariance_band(phi),
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
