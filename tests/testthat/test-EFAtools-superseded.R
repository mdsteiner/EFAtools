# The superseded UPPERCASE names must be thin, silent bridges to their efa_*
# implementations: identical result, no added condition, and the old class string kept so
# `inherits(x, "OLD")` and old S3 dispatch still resolve.

# The comparisons below use expect_equal() with an explicit tolerance rather than
# expect_identical(). The wrapper contract is that the old name runs the SAME fit, not that a
# fit is reproducible bit for bit: a threaded BLAS (Apple's Accelerate, for one) is free to
# vary its reduction order between two calls, so two invocations of one function on one input
# can differ in the last ulp, and an iterative oblique rotation carries that into the reported
# loadings. waldo still compares S3 classes, names, attributes and structure exactly, so only
# numeric values are given slack -- a wrapper that reached a different fit moves loadings in
# the second or third decimal and still fails loudly. The tolerance is deliberately not
# tightened further: `rotation_diagnostics$criterion_spread` is O(1e-12), and below the
# tolerance all.equal() compares such values absolutely rather than relatively.
fp_tol <- 1e-8

# `EFA()` is the *translating* wrapper of record: efa_fit() collects the estimation and
# rotation tuning knobs into estimate_control() / rotate_control(), so EFA() repacks its frozen
# flat argument list into those objects rather than forwarding it verbatim. It is therefore not
# part of the static `superseded_contract` below; its contract is that the old flat call and
# the new control-object call return the same fit, across several type / method /
# rotation combinations, and that EFA() adds no condition of its own. A shared seed pins the
# random-start rotations so the two calls draw from the same RNG state.
#
# The wrappers whose `...` reaches a fit (PARALLEL, KGC, HULL, SCREE, NEST, SL, N_FACTORS,
# EFA_POOLED) translate for the same reason -- the flat knobs a legacy call passes through
# their dots would otherwise match no efa_fit() formal and be dropped -- so the static contract
# pins only their frozen signature and the knob-forwarding tests at the end of this file pin
# their behaviour.

test_that("EFA() and efa_fit() return the same fit", {
  skip_on_cran()
  cormat <- test_models$baseline$cormat
  combos <- expand.grid(
    estimator = c("PAF", "ML", "ULS"),
    rotation = c("none", "varimax", "promax", "oblimin"),
    type = c("EFAtools", "psych", "SPSS"),
    stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(combos))) {
    m <- combos$estimator[i]
    r <- combos$rotation[i]
    ty <- combos$type[i]
    set.seed(42L)
    old <- suppressWarnings(EFA(cormat, n_factors = 3, N = 500, method = m,
                                rotation = r, type = ty))
    set.seed(42L)
    new <- suppressWarnings(efa_fit(cormat, n_factors = 3, n_obs = 500, estimator = m,
                                    rotation = r,
                                    estimate_control = estimate_control(type = ty),
                                    rotate_control = rotate_control(type = ty)))
    expect_equal(old, new, tolerance = fp_tol,
                 info = paste("estimator =", m, "; rotation =", r, "; type =", ty))
  }
})

test_that("efa_fit() carries the new classes and its methods dispatch", {
  mod <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                 rotation = "promax")

  expect_identical(class(mod), c("efa", "EFA"))
  expect_identical(class(mod$unrot_loadings), c("efa_loadings", "LOADINGS"))
  expect_identical(class(mod$rot_loadings), c("efa_loadings", "LOADINGS"))
  expect_true(inherits(mod, "EFA"))

  # the renamed S3 methods resolve on the new class
  expect_s3_class(summary(mod), "summary.efa")
  expect_type(residuals(mod), "double")
  expect_no_error(invisible(format(mod)))
})

test_that("a caller that forwards its dots to efa_fit() rejects a former flat knob", {
  withr::local_seed(1)
  cm <- test_models$baseline$cormat

  # A knob that moved into the control objects (`k`, `type`, `max_iter`, ...) is not an
  # efa_fit() argument; efa_group surfaces a classed error that names the control object
  # owning the knob, rather than ignoring the knob
  expect_error(
    suppressWarnings(efa_group(list(a = cm, b = cm), n_factors = 2, type = "SPSS")),
    class = "efa_flat_knob_in_dots"
  )
  # and the control objects ride through those same dots to reach the fit
  expect_s3_class(
    suppressWarnings(efa_group(list(a = cm, b = cm), n_factors = 2,
                               estimate_control = estimate_control(type = "SPSS"),
                               rotate_control = rotate_control(type = "SPSS"))),
    "efa_group"
  )
})

test_that("EFA() keeps silently ignoring a rotation extra its engine cannot consume", {
  cm <- test_models$baseline$cormat

  # the flat interface froze the silent-ignore contract: promax consumes no engine extras,
  # so the call still runs through EFA() -- and runs identically to the call without the
  # extra
  set.seed(1)
  with_extra <- EFA(cm, n_factors = 3, N = 500, rotation = "promax", maxit = 100)
  set.seed(1)
  without_extra <- EFA(cm, n_factors = 3, N = 500, rotation = "promax")
  expect_equal(with_extra$rot_loadings, without_extra$rot_loadings, tolerance = fp_tol)

  # a consumable extra still reaches the engine through EFA()'s dots
  set.seed(1)
  old <- EFA(cm, n_factors = 3, N = 500, rotation = "oblimin", maxit = 750)
  set.seed(1)
  new <- efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "oblimin",
                 rotate_control = rotate_control(maxit = 750))
  expect_equal(old$rot_loadings, new$rot_loadings, tolerance = fp_tol)

  # rotation = "none" -- EFA()'s own default -- runs no engine, so the flat interface
  # consumed no extra there either and simply ignored it; the extra is still dropped
  # silently, and the fit is the one the call without it returns
  expect_no_condition(with_bogus <- EFA(cm, n_factors = 3, N = 500, bogus = 1))
  expect_equal(with_bogus, EFA(cm, n_factors = 3, N = 500), tolerance = fp_tol)
  expect_no_condition(EFA(cm, n_factors = 3, N = 500, rotation = "none", maxit = 500))
})

test_that("the retention wrappers keep silently ignoring an unknown dot", {
  cm <- test_models$baseline$cormat

  # the flat interface always dropped a `...` name its fits could never consume; the
  # successor functions reject such a name (see test-efa_retention-controls.R), the frozen
  # names must not -- and the result is the one the call without the extra returns
  expect_no_condition(kgc_bogus <- KGC(cm, eigen_type = "PCA", bogus = 1))
  expect_equal(kgc_bogus, KGC(cm, eigen_type = "PCA"), tolerance = fp_tol)
  expect_no_condition(SCREE(cm, eigen_type = "PCA", cor_methd = "poly"))
  set.seed(1)
  par_bogus <- PARALLEL(N = 500, n_vars = 18, n_datasets = 2, eigen_type = "PCA",
                        bogus = 1)
  set.seed(1)
  par_plain <- PARALLEL(N = 500, n_vars = 18, n_datasets = 2, eigen_type = "PCA")
  expect_equal(par_bogus, par_plain, tolerance = fp_tol)
  expect_no_condition(
    nf_bogus <- N_FACTORS(cm, criteria = "EKC", N = 500, suitability = FALSE,
                          bogus = 1))
  expect_equal(nf_bogus,
               N_FACTORS(cm, criteria = "EKC", N = 500, suitability = FALSE),
               tolerance = fp_tol)

  # a rotation setting and the rotation-engine extras (maxit/gam/delta) were equally inert
  # on the flat interface -- the criterion fits are always unrotated, so EFA() consumed
  # neither -- and keep being dropped silently, where the successors refuse or reject them.
  # efa_fit()'s inference arguments (se/b_boot/ci/seed) are the one DELIBERATE exception to
  # this rule rather than another instance of it: the flat EFA() took all four, so they are
  # not junk, but they were inert on this path (it computed a standard error the criterion
  # discarded, and never reached its seeding branch at all for a correlation matrix) and are
  # now refused at the old names too -- see .drop_unknown_frozen_dots() and
  # .reject_inference_dots() in R/control.R
  expect_no_condition(N_FACTORS(cm, criteria = "EKC", N = 500, suitability = FALSE,
                                rotation = "promax"))
  expect_no_condition(N_FACTORS(cm, criteria = "EKC", N = 500, suitability = FALSE,
                                maxit = 500))
  # the drop also holds when a criterion fit actually runs (efa_fit() would hard-reject
  # `maxit` under its unrotated per-rotation whitelist)
  kgc_extra <- suppressWarnings(suppressMessages(
    KGC(cm, eigen_type = "EFA", maxit = 10)))
  kgc_noextra <- suppressWarnings(suppressMessages(KGC(cm, eigen_type = "EFA")))
  expect_equal(kgc_extra, kgc_noextra, tolerance = fp_tol)

  # a junk value under a successor-only name is NOT dropped: no pre-rename code could have
  # used the name, so the successor's loud classed validation is the right outcome (the
  # same rule EFA() applies to the successor-only names)
  expect_error(N_FACTORS(cm, criteria = "EKC", N = 500, suitability = FALSE,
                         rotate_control = "SPSS"),
               class = "efa_unused_dots")

  # An ABBREVIATED name is not junk: the flat interface reached its target through
  # do.call(), where R partial-matched it against the formals ahead of `...`, so dropping
  # it would silently run a different fit. It travels on and fails loudly instead.
  expect_error(KGC(cm, eigen_type = "EFA", meth = "ML"), class = "efa_unused_dots")
  expect_error(N_FACTORS(cm, criteria = "EKC", N = 500, suitability = FALSE,
                         estimat = "ML"),
               class = "efa_unused_dots")
})

test_that("HULL(), NEST(), and EFA_POOLED() keep silently ignoring an unknown dot", {
  skip_on_cran()
  cm <- test_models$baseline$cormat

  # both forward their dots into fits that reject unknown names (efa_hull by its own new
  # guard, efa_nest through efa_fit's), so the frozen filter has to drop the junk first
  set.seed(1)
  hull_bogus <- suppressWarnings(suppressMessages(
    HULL(cm, N = 500, n_datasets = 2, bogus = 1)))
  set.seed(1)
  hull_plain <- suppressWarnings(suppressMessages(
    HULL(cm, N = 500, n_datasets = 2)))
  expect_equal(hull_bogus, hull_plain, tolerance = fp_tol)

  # method = "ULS" rides through the repack alongside the dropped junk name (with the PAF
  # default and so few reference datasets the NEST walk runs deep enough to Heywood)
  set.seed(1)
  nest_bogus <- suppressWarnings(suppressMessages(
    NEST(cm, N = 500, n_datasets = 50, method = "ULS", bogus = 1)))
  set.seed(1)
  nest_plain <- suppressWarnings(suppressMessages(
    NEST(cm, N = 500, n_datasets = 50, method = "ULS")))
  expect_equal(nest_bogus, nest_plain, tolerance = fp_tol)

  # EFA_POOLED()'s fits are rotated, so its filter is rotation-aware like EFA()'s: a junk
  # name is dropped, and an extra its selected rotation consumes still reaches the engine
  cm_list <- list(cm, cm)
  pooled_bogus <- suppressWarnings(suppressMessages(
    EFA_POOLED(cm_list, n_factors = 3, N = 500, bogus = 1)))
  pooled_plain <- suppressWarnings(suppressMessages(
    EFA_POOLED(cm_list, n_factors = 3, N = 500)))
  expect_equal(pooled_bogus, pooled_plain, tolerance = fp_tol)
})

test_that("SL() keeps silently ignoring an unknown dot and rejects the control objects", {
  cm <- test_models$baseline$cormat
  efa_prom <- suppressWarnings(suppressMessages(
    efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "promax")))

  # the flat interface's second-order EFA silently ignored an unconsumable dot
  sl_bogus <- suppressWarnings(suppressMessages(SL(efa_prom, bogus = 1)))
  sl_plain <- suppressWarnings(suppressMessages(SL(efa_prom)))
  expect_equal(sl_bogus, sl_plain, tolerance = fp_tol)

  # a control object alongside the frozen `type` would silently win over it (the repack
  # translates nothing when a control is present), so the successor-only names are
  # rejected outright, as EFA() rejects them
  expect_error(SL(efa_prom, type = "psych", estimate_control = estimate_control()),
               class = "efa_renamed_arg")
  expect_error(SL(efa_prom, rotate_control = rotate_control()),
               class = "efa_renamed_arg")
})

test_that("EFA() stays transparent to efa_fit()'s conditions", {
  # no condition of its own on a clean correlation-matrix path
  expect_no_condition(EFA(test_models$baseline$cormat, n_factors = 3, N = 500))

  # it neither swallows nor adds to efa_fit()'s conditions: an invalid input still gives
  # efa_fit()'s classed error
  expect_no_condition(EFA(GRiPS_raw, n_factors = 1))
  expect_error(EFA(test_models$baseline$cormat, n_factors = 3, N = 500, se = "np-boot"),
               class = "efa_boot_cormat")
})

test_that("BARTLETT() forwards to efa_bartlett() identically", {
  old <- BARTLETT(test_models$baseline$cormat, N = 500)
  new <- efa_bartlett(test_models$baseline$cormat, n_obs = 500)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_bartlett", "BARTLETT"))
  expect_true(inherits(old, "BARTLETT"))
})

test_that("BARTLETT() adds no condition and stays transparent", {
  # no deprecation signal (or any other condition) on a clean path
  expect_no_condition(BARTLETT(test_models$baseline$cormat, N = 500))

  # but it neither swallows nor adds to the conditions efa_bartlett() itself raises
  expect_no_message(BARTLETT(GRiPS_raw))
  expect_warning(BARTLETT(GRiPS_raw, N = 20), class = "efa_n_from_data")
})

test_that("KMO() forwards to efa_kmo() identically", {
  old <- KMO(test_models$baseline$cormat)
  new <- efa_kmo(test_models$baseline$cormat)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_kmo", "KMO"))
  expect_true(inherits(old, "KMO"))
})

test_that("KMO() adds no condition and stays transparent", {
  expect_no_condition(KMO(test_models$baseline$cormat))
  expect_no_message(KMO(GRiPS_raw))
})

# The retention criteria share the lowercase `efa_retention` class and gain no
# extra class string on the old name, so the wrapper must return the same
# object with that single class and raise no condition of its own. EKC and MAP
# stand in for the family.

test_that("EKC() forwards to efa_ekc() identically", {
  old <- EKC(test_models$baseline$cormat, N = 500)
  new <- efa_ekc(test_models$baseline$cormat, n_obs = 500)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), "efa_retention")
})

test_that("EKC() adds no condition and stays transparent", {
  expect_no_condition(EKC(test_models$baseline$cormat, N = 500))
  expect_no_message(EKC(GRiPS_raw))
  expect_warning(EKC(GRiPS_raw, N = 20), class = "efa_n_from_data")
})

test_that("MAP() forwards to efa_map() identically", {
  old <- MAP(test_models$baseline$cormat)
  new <- efa_map(test_models$baseline$cormat)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), "efa_retention")
})

test_that("MAP() adds no condition and stays transparent", {
  expect_no_condition(MAP(test_models$baseline$cormat))
  expect_no_message(MAP(GRiPS_raw))
})

# The retention orchestrator keeps the dual class its efa_retain() successor
# carries (so both `inherits(x, "N_FACTORS")` and the new S3 dispatch resolve),
# forwards the same result, and raises no condition of its own. EKC and MAP
# stand in for the criteria it runs.

test_that("N_FACTORS() forwards to efa_retain() identically", {
  old <- N_FACTORS(test_models$baseline$cormat, N = 500, suitability = FALSE,
                   criteria = c("EKC", "MAP"))
  # the wrapper keeps its own frozen defaults for these, which efa_retain() does not use
  new <- efa_retain(test_models$baseline$cormat, n_obs = 500, suitability = FALSE,
                    criteria = c("EKC", "MAP"), gof = c("CAF", "CFI", "RMSEA"),
                    eigen_type_hull = "SMC", eigen_type_other = "SMC",
                    decision_rule = "means", decision_rule_hull = "means")

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_retain", "N_FACTORS"))
  expect_true(inherits(old, "N_FACTORS"))

  # `decision_rule` sets the rule of both parallel analyses, as it always did
  nf <- N_FACTORS(test_models$baseline$cormat, N = 500, suitability = FALSE,
                  criteria = "EKC", decision_rule = "percentile")
  expect_identical(nf$settings$decision_rule, "percentile")
  expect_identical(nf$settings$decision_rule_hull, "percentile")
})

test_that("HULL() keeps its own defaults: PAF, all three indices, SMC, and the mean rule", {
  skip_on_cran()
  cm <- test_models$baseline$cormat
  # PAF reduces the three indices to the CAF, as it always did
  set.seed(1)
  expect_message(old <- HULL(cm, N = 500, n_datasets = 20), class = "efa_hull_gof_caf")
  set.seed(1)
  new <- suppressMessages(efa_hull(cm, n_obs = 500, n_datasets = 20, estimator = "PAF",
                                   gof = c("CAF", "CFI", "RMSEA"), eigen_type = "SMC",
                                   decision_rule = "means"))

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(old$settings$eigen_type, "SMC")
})

test_that("N_FACTORS() adds no condition and stays transparent", {
  expect_no_condition(N_FACTORS(test_models$baseline$cormat, N = 500,
                                suitability = FALSE, criteria = c("EKC", "MAP")))
})

# The Schmid-Leiman transformation keeps the dual class on the returned list and
# on the nested loading matrix, so `inherits(x, "SL")`, `inherits(x$sl,
# "SLLOADINGS")`, and the OMEGA() / efa_reliability() input branches keyed on them
# all still resolve. An oblique EFA is the input every Schmid-Leiman path needs.

# Every path below is handed the same fit: promax rotates outside the random-start engines,
# so this is deterministic and no site that reads it can be told apart from one that fitted
# its own copy.
oblique_efa <- EFA(test_models$baseline$cormat, N = 500, n_factors = 3,
                   type = "EFAtools", method = "PAF", rotation = "promax")

test_that("SL() forwards to efa_schmid_leiman() identically", {
  efa_mod <- oblique_efa
  old <- SL(efa_mod, type = "EFAtools", method = "PAF")
  new <- efa_schmid_leiman(efa_mod, estimator = "PAF",
                           estimate_control = estimate_control(type = "EFAtools"))

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_schmid_leiman", "SL"))
  expect_identical(class(old$sl), c("efa_sl_loadings", "SLLOADINGS"))
})

test_that("SL() adds no condition and stays transparent", {
  efa_mod <- oblique_efa

  expect_no_condition(SL(efa_mod, type = "EFAtools", method = "PAF"))

  # it neither swallows nor adds to the conditions efa_schmid_leiman() raises:
  # two first-order factors still warn
  L2 <- matrix(0, 4, 2)
  L2[1:2, 1] <- L2[3:4, 2] <- .7
  expect_warning(SL(L2, Phi = matrix(c(1, .5, .5, 1), 2), type = "EFAtools", method = "PAF"),
                 class = "efa_sl_underidentified")
})

# OMEGA() and FACTOR_SCORES() carry the superseded badge but keep their own
# implementation, output shape, and class. The supersession itself must add no runtime
# signal -- the statistical diagnostics they share with their successors through the
# reliability and scoring engines are pinned in test-OMEGA.R and test-FACTOR_SCORES.R.

test_that("OMEGA() adds no condition and keeps its class", {
  sl_mod <- efa_schmid_leiman(oblique_efa, estimator = "PAF",
                              estimate_control = estimate_control(type = "EFAtools"))
  fc <- sl_mod$sl[, c("F1", "F2", "F3")] >= .2

  expect_no_condition(om <- OMEGA(sl_mod, type = "EFAtools", factor_corres = fc))
  expect_s3_class(om, "OMEGA")
})

test_that("FACTOR_SCORES() adds no condition and keeps its class", {
  efa_mod <- oblique_efa

  # the correlation-matrix path signals that only weights can be returned; the
  # wrapper neither swallows that message nor adds one of its own
  expect_message(FACTOR_SCORES(test_models$baseline$cormat, f = efa_mod),
                 class = "efa_scores_needs_raw")

  fs <- suppressMessages(FACTOR_SCORES(test_models$baseline$cormat, f = efa_mod))
  expect_s3_class(fs, "FACTOR_SCORES")
})

# The comparison helper keeps the dual class its efa_compare() successor carries, so
# `inherits(x, "COMPARE")` and the old print / format / plot dispatch all still resolve.

test_that("COMPARE() forwards to efa_compare() identically", {
  old <- COMPARE(matrix(c(1, 1, 1, 2), ncol = 2), matrix(c(1, 1, 1, 1), ncol = 2))
  new <- efa_compare(matrix(c(1, 1, 1, 2), ncol = 2), matrix(c(1, 1, 1, 1), ncol = 2))

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_compare", "COMPARE"))
  expect_true(inherits(old, "COMPARE"))
})

test_that("COMPARE() adds no condition and stays transparent", {
  expect_no_condition(COMPARE(matrix(c(1, 1, 1, 2), ncol = 2),
                              matrix(c(1, 1, 1, 1), ncol = 2)))

  # it neither swallows nor adds to the conditions efa_compare() itself raises: a
  # vector under the default congruence reordering still warns that it cannot be
  # reordered, named or not
  expect_warning(COMPARE(c(a = 1, b = 2, c = 4), c(a = 1, b = 2, c = 4)),
                 class = "efa_compare_reorder_vectors")
  expect_warning(COMPARE(1:10, 1:10), class = "efa_compare_reorder_vectors")
})

# The Procrustes alignment returns a plain, unclassed list, so the old name has no class
# string to preserve -- only the frozen signature and the silent pass-through.

# A fixed loading matrix and a quarter-turn rotation of it. The default orthogonal solver
# recovers that rotation exactly whatever the loadings are, so the two tests below need no
# random draw (and leave the RNG stream untouched for whatever runs next).
procrustes_A <- matrix(c(0.8, 0.7, 0.6, 0.1, 0.2, 0.1,
                         0.1, 0.2, 0.1, 0.8, 0.7, 0.6), ncol = 2)
procrustes_target <- procrustes_A %*% matrix(c(0, 1, -1, 0), ncol = 2)

test_that("PROCRUSTES() forwards to efa_procrustes() identically", {
  old <- PROCRUSTES(procrustes_A, Target = procrustes_target)
  new <- efa_procrustes(procrustes_A, target = procrustes_target)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), "efa_procrustes")
})

test_that("PROCRUSTES() adds no condition and stays transparent", {
  expect_no_condition(PROCRUSTES(procrustes_A, Target = procrustes_target))

  # the dimension check efa_procrustes() performs still reaches the caller
  expect_error(PROCRUSTES(procrustes_A, Target = procrustes_target[, 1, drop = FALSE]),
               class = "efa_dim_mismatch")
})

# Model averaging keeps the dual class its efa_average() successor carries, so
# `inherits(x, "EFA_AVERAGE")` and the old print / format / plot dispatch all still
# resolve. Two grid cells (PAF and ML, both the EFAtools implementation) are enough to
# average over.

# The frozen wrapper still takes `N` and selects the estimators with `method`; the successor
# takes `n_obs` and `estimator`, so the helper places the values under the caller's argument
# names.
average_grid <- function(f, estimator_arg = "estimator", n_arg = "n_obs") {
  args <- list(test_models$baseline$cormat, n_factors = 3,
               type = "EFAtools", start_method = "psych", show_progress = FALSE)
  args[[n_arg]] <- 500
  args[[estimator_arg]] <- c("PAF", "ML")
  do.call(f, args)
}

# Averaging a grid is the most expensive wrapper check in this file, so the silence
# assertion rides along with the identity one rather than fitting the grid a third time.
test_that("EFA_AVERAGE() forwards identically without user-facing conditions", {
  withr::local_seed(1)
  expect_no_warning(
    expect_no_message(
      old <- average_grid(EFA_AVERAGE, estimator_arg = "method", n_arg = "N")
    )
  )
  new <- average_grid(efa_average)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_average", "EFA_AVERAGE"))
  expect_true(inherits(old, "EFA_AVERAGE"))
})

test_that("EFA_AVERAGE() stays transparent to efa_average()'s conditions", {
  # it neither swallows nor adds to the conditions efa_average() itself raises: a grid
  # that collapses to a single EFA still warns and returns that EFA
  expect_warning(EFA_AVERAGE(test_models$baseline$cormat, n_factors = 3, N = 500,
                             method = "PAF", type = "EFAtools", show_progress = FALSE),
                 class = "efa_avg_single_combination")
})

# EFA_POOLED() keeps the dual class its efa_mi() successor carries (so both
# `inherits(x, "EFA_POOLED")` and the new S3 dispatch resolve), forwards
# faithfully, and raises no condition of its own. A two-imputation list of
# identical correlation matrices needs no resampling here (se = "none").

test_that("EFA_POOLED() forwards to efa_mi() identically and adds no condition", {
  imps <- list(test_models$baseline$cormat, test_models$baseline$cormat)

  expect_no_condition(
    old <- EFA_POOLED(imps, n_factors = 3, N = 500, method = "PAF", rotation = "promax")
  )
  new <- efa_mi(imps, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax")

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), c("efa_mi", "EFA_POOLED", "efa", "EFA"))
  expect_true(inherits(old, "EFA_POOLED"))
})

test_that("EFA_POOLED() keeps `n` as an abbreviation of `n_factors`", {
  imps <- list(GRiPS_raw[1:400, ], GRiPS_raw[401:800, ])
  expect_equal(EFA_POOLED(imps, n = 1), EFA_POOLED(imps, n_factors = 1))
})

# Each old name is frozen: its argument list may never change. That half is checked
# statically for all seventeen names below. `OMEGA()` and `FACTOR_SCORES()` are superseded
# too, but they reshape their successor's output rather than forwarding to it, so -- like
# `EFA()` -- they are pinned behaviourally (`test-OMEGA.R`, `test-FACTOR_SCORES.R`) instead
# of statically, which is why twenty exported uppercase names yield seventeen table entries.
#
# A name marked `translating` also repacks the old flat tuning knobs its `...` may carry into
# the control objects the fit now takes (`.repack_flat_dots()`), so it is not a one-line
# forwarder and only its signature is pinned here; that its knobs still reach the fit is
# pinned behaviourally further down. Every other name forwards each of its arguments,
# unchanged, to the parameter of its efa_* successor with the same name, or with the name that
# `renamed` gives (frozen name = current name) -- checked statically on the wrapper's own body, so a dropped, renamed, or mis-mapped argument is caught even for the
# simulation-heavy criteria that are too expensive to run twice in an identity test.
superseded_contract <- list(
  BARTLETT = list(
    callee = "efa_bartlett",
    renamed = c(N = "n_obs"),
    formals = c("x", "N", "use", "cor_method")),
  KMO = list(
    callee = "efa_kmo",
    formals = c("x", "use", "cor_method")),
  PARALLEL = list(
    callee = "efa_parallel",
    translating = TRUE,
    formals = c("x", "N", "n_vars", "n_datasets", "percent", "eigen_type", "use",
                "cor_method", "decision_rule", "n_factors", "...")),
  EKC = list(
    callee = "efa_ekc",
    renamed = c(N = "n_obs"),
    formals = c("x", "N", "use", "cor_method", "type")),
  KGC = list(
    callee = "efa_kgc",
    translating = TRUE,
    formals = c("x", "eigen_type", "use", "cor_method", "n_factors", "...")),
  HULL = list(
    callee = "efa_hull",
    translating = TRUE,
    formals = c("x", "N", "n_fac_theor", "method", "gof", "eigen_type", "use",
                "cor_method", "n_datasets", "percent", "decision_rule",
                "n_factors", "...")),
  SCREE = list(
    callee = "efa_scree",
    translating = TRUE,
    formals = c("x", "eigen_type", "use", "cor_method", "n_factors", "...")),
  MAP = list(
    callee = "efa_map",
    formals = c("x", "use", "cor_method")),
  NEST = list(
    callee = "efa_nest",
    translating = TRUE,
    formals = c("x", "N", "alpha", "use", "cor_method", "n_datasets", "...")),
  SMT = list(
    callee = "efa_smt",
    renamed = c(N = "n_obs"),
    formals = c("x", "N", "use", "cor_method")),
  CD = list(
    callee = "efa_cd",
    renamed = c(N_pop = "n_pop", N_samples = "n_samples"),
    formals = c("x", "n_factors_max", "N_pop", "N_samples", "alpha", "cor_method",
                "max_iter")),
  N_FACTORS = list(
    callee = "efa_retain",
    translating = TRUE,
    formals = c("x", "criteria", "suitability", "N", "use", "cor_method",
                "n_factors_max", "N_pop", "N_samples", "alpha", "max_iter_CD",
                "n_fac_theor", "method", "gof", "eigen_type_HULL",
                "eigen_type_other", "n_factors", "n_datasets", "percent",
                "decision_rule", "ekc_type", "n_datasets_nest", "alpha_nest",
                "show_progress", "...")),
  SL = list(
    callee = "efa_schmid_leiman",
    # `type` is frozen here but is not a bare formal of the successor: it is repacked
    # into the estimation control alongside any flat knob the dots carry.
    translating = TRUE,
    formals = c("x", "Phi", "type", "method", "g_name", "...")),
  COMPARE = list(
    callee = "efa_compare",
    formals = c("x", "y", "reorder", "corres", "thresh", "digits", "m_red",
                "range_red", "round_red", "print_diff", "na.rm", "x_labels",
                "plot", "plot_red")),
  EFA_AVERAGE = list(
    callee = "efa_average",
    renamed = c(N = "n_obs", method = "estimator", P_type = "p_type"),
    formals = c("x", "n_factors", "N", "method", "rotation", "type", "averaging",
                "trim", "salience_threshold", "max_iter", "init_comm", "criterion",
                "criterion_type", "abs_eigen", "varimax_type", "normalize",
                "k_promax", "k_simplimax", "P_type", "precision", "start_method",
                "use", "cor_method", "show_progress")),
  PROCRUSTES = list(
    callee = "efa_procrustes",
    renamed = c(Target = "target", S = "s", T_init = "t_init"),
    formals = c("A", "Target", "rotation", "S", "T_init", "oblique_eps",
                "oblique_maxit", "oblique_max_line_search", "oblique_step0",
                "oblique_normalize", "oblique_random_starts",
                "oblique_screen_keep", "oblique_triage_maxit",
                "oblique_triage_improve_tol")),
  EFA_POOLED = list(
    callee = "efa_mi",
    translating = TRUE,
    formals = c("data_list", "p", "target_method", "align_unrotated",
                "fit_pool_method", "consensus_args", "procrustes_args",
                "rmsea_ci_level", "rmsr_upper", "..."))
)

test_that("every superseded wrapper keeps a frozen signature and forwards it whole", {
  # covr instruments function bodies with counters, so their source structure
  # cannot be inspected meaningfully during a coverage run.
  skip_on_covr()

  for (old_name in names(superseded_contract)) {
    spec <- superseded_contract[[old_name]]
    wrapper <- get(old_name)

    expect_identical(names(formals(wrapper)), spec$formals)

    # a translating wrapper repacks the flat tuning knobs out of its `...` first, so it is not
    # a one-line forwarder; the frozen signature above is the static half of its contract, and
    # the knob-forwarding tests below are the behavioural half.
    if (isTRUE(spec$translating)) next

    # the body is `{ efa_*(<forwarded arguments>) }`: exactly one call, to the
    # successor and to nothing else
    b <- body(wrapper)
    expect_identical(as.character(b[[1]]), "{")
    expect_length(b, 2L)

    fwd <- b[[2]]
    expect_identical(as.character(fwd[[1]]), spec$callee)

    # the first formal (`x` for every name but PROCRUSTES, whose data argument is
    # `A`) passed positionally first, `...` positionally last, and every other
    # formal passed by name to the parameter of the same name
    args <- as.list(fwd)[-1]
    arg_names <- names(args)
    if (is.null(arg_names)) arg_names <- rep("", length(args))
    passed <- vapply(seq_along(args), function(i) {
      value <- paste(deparse(args[[i]]), collapse = "")
      if (nzchar(arg_names[i])) paste0(arg_names[i], " = ", value) else value
    }, character(1))

    positional <- spec$formals[[1]]
    forwarded <- setdiff(spec$formals, c(positional, "..."))
    # a renamed argument forwards `<successor param> = <frozen formal>`; every
    # other formal forwards unchanged as `<formal> = <formal>`.
    callee_param <- forwarded
    if (!is.null(spec$renamed)) {
      hit <- forwarded %in% names(spec$renamed)
      callee_param[hit] <- spec$renamed[forwarded[hit]]
    }
    expected <- c(positional, paste0(callee_param, " = ", forwarded))
    if ("..." %in% spec$formals) expected <- c(expected, "...")
    expect_identical(passed, expected)
  }
})

# The `...`-forwarding wrappers translate rather than forward verbatim: the old flat tuning
# knobs their dots may carry are repacked into the control objects the fit now takes. Forwarded
# bare, `type` (and every other moved knob) would match no `efa_fit()` formal and be dropped,
# and the fit would quietly run the default preset instead of the requested one.

test_that(".repack_flat_dots() splits the flat knobs into the two controls", {
  out <- .repack_flat_dots(list(type = "SPSS", max_iter = 42, k = 3, maxit = 900))

  expect_s3_class(out$estimate_control, "efa_estimate_control")
  expect_s3_class(out$rotate_control, "efa_rotate_control")
  expect_identical(out$estimate_control$type, "SPSS")
  expect_identical(out$rotate_control$type, "SPSS")
  expect_equal(out$estimate_control$max_iter, 42)
  expect_equal(out$rotate_control$k, 3)
  # a rotation extra travels in the rotation control, the only route efa_fit() offers
  expect_equal(out$rotate_control$extra_args$maxit, 900)
  expect_false("maxit" %in% names(out))

  # an unnamed dot rides on too: the leftovers are kept by position, not by name
  pos <- .repack_flat_dots(list(42, max_iter = 5))
  expect_identical(pos[[3]], 42)
  expect_identical(names(pos), c("estimate_control", "rotate_control", ""))

  # the former argument spellings land on the current names
  ren <- .repack_flat_dots(list(P_type = "norm", randomStarts = 7))
  expect_identical(ren$rotate_control$p_type, "norm")
  expect_equal(ren$rotate_control$random_starts, 7)

  # the former `method` argument lands on `estimator`, even alongside an explicit
  # control object (it is a renamed argument, not a knob a control could carry)
  expect_identical(.repack_flat_dots(list(method = "ML")), list(estimator = "ML"))
  with_ctl <- .repack_flat_dots(list(method = "ML",
                                     estimate_control = estimate_control()))
  expect_identical(with_ctl$estimator, "ML")
  expect_false("method" %in% names(with_ctl))

  # a knob named without a `type` resolves against the preset the flat interface defaulted to
  expect_identical(.repack_flat_dots(list(k = 2))$rotate_control$type, "EFAtools")

  # an extra alone is translated too
  expect_equal(.repack_flat_dots(list(maxit = 5))$rotate_control$extra_args$maxit, 5)

  # nothing to translate: the dots are handed on exactly as they came in
  expect_identical(.repack_flat_dots(list(n_factors = 5)), list(n_factors = 5))

  # dots without any name stay without a name
  expect_identical(.repack_flat_dots(list(42)), list(42))

  # `N` lands on `n_obs`, also alongside a control object
  expect_identical(.repack_flat_dots(list(N = 5)), list(n_obs = 5))
  expect_identical(
    .repack_flat_dots(list(N = 5, estimate_control = estimate_control()))$n_obs, 5)

  # an explicit control object is the current interface and is never second-guessed
  ctl <- list(estimate_control = estimate_control(type = "psych"), type = "SPSS")
  expect_identical(.repack_flat_dots(ctl), ctl)
})

test_that("EFA_POOLED() still tunes the fit through its dots", {
  imps <- list(test_models$baseline$cormat, test_models$baseline$cormat)
  # the frozen interface still takes `N` and `method`; the successor takes `n_obs` and
  # `estimator`
  args_old <- list(n_factors = 3, N = 500, method = "PAF", rotation = "promax")
  args_new <- list(n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax")

  old <- do.call(EFA_POOLED, c(list(imps), args_old, list(type = "psych")))
  new <- do.call(efa_mi, c(list(imps), args_new,
                           list(estimate_control = estimate_control(type = "psych"),
                                rotate_control = rotate_control(type = "psych"))))
  expect_equal(old$rot_loadings, new$rot_loadings)

  # the knob is honoured, not merely ignored in both calls: psych is not the default preset
  default <- do.call(efa_mi, c(list(imps), args_new))
  expect_false(isTRUE(all.equal(old$rot_loadings, default$rot_loadings)))
})

test_that("PARALLEL() still tunes the EFA eigenvalues through its dots", {
  cormat <- test_models$baseline$cormat
  args <- list(eigen_type = "EFA", n_datasets = 2)

  set.seed(42L)
  old <- suppressWarnings(do.call(PARALLEL, c(list(cormat, N = 500), args,
                                                 list(type = "psych"))))
  set.seed(42L)
  new <- suppressWarnings(do.call(
    efa_parallel, c(list(cormat, n_obs = 500), args,
                    list(estimate_control = estimate_control(type = "psych"),
                         rotate_control = rotate_control(type = "psych")))))
  expect_equal(old$eigenvalues, new$eigenvalues)
})

test_that("SL() still routes a non-default `type` into the second-order fit", {
  efa_mod <- oblique_efa

  # `efa_schmid_leiman()` has no `type` formal, so the frozen argument only reaches the
  # second-order fit if the wrapper repacks it into the estimation control. A default-valued
  # `type` would pass either way, so the preset pinned here has to be a non-default one.
  # The second-order fit is the only place the preset and the estimator take effect, so
  # its note that only PAF is validated against SPSS is what tells the user that this
  # combination is untested -- through the frozen wrapper and its successor alike.
  expect_warning(old <- SL(efa_mod, type = "SPSS", method = "ULS"),
                 class = "efa_spss_method_untested")
  expect_warning(
    new <- efa_schmid_leiman(efa_mod, estimator = "ULS",
                             estimate_control = estimate_control(type = "SPSS")),
    class = "efa_spss_method_untested")
  expect_equal(old, new, tolerance = fp_tol)

  # and it is honoured, not merely accepted: SPSS is not the preset the fit defaults to
  default <- efa_schmid_leiman(efa_mod, estimator = "ULS")
  expect_false(isTRUE(all.equal(old$settings, default$settings)))
})

test_that("SL() can still supply the PAF knobs that type = 'none' requires", {
  efa_mod <- oblique_efa

  # forwarded bare these knobs were dropped, leaving type = "none" with nothing to resolve
  expect_no_error(
    sl <- SL(efa_mod, type = "none", method = "PAF", init_comm = "smc",
             criterion = 1e-3, criterion_type = "sum", max_iter = 300, abs_eigen = TRUE)
  )
  expect_s3_class(sl, "efa_schmid_leiman")
})

test_that("HULL() still tunes the fit through its dots", {
  withr::local_seed(1)
  skip_on_cran()
  cormat <- test_models$baseline$cormat
  # the frozen wrapper still takes `N` and `method`; the successor takes `n_obs` and
  # `estimator`. HULL() keeps the SMC eigenvalues and the mean rule, so the successor call
  # names them.
  args_old <- list(N = 500, method = "PAF", gof = "CAF")
  args_new <- list(n_obs = 500, estimator = "PAF", gof = "CAF", eigen_type = "SMC",
                   decision_rule = "means")

  # HULL() fits every 1..J model through the estimation engine, so a flat knob passed
  # through its dots has to reach that fit. It is repacked into the control objects, and
  # efa_hull() must be able to take the controls it is handed.
  old <- do.call(HULL, c(list(cormat), args_old, list(type = "psych")))
  new <- do.call(efa_hull, c(list(cormat), args_new,
                             list(estimate_control = estimate_control(type = "psych"),
                                  rotate_control = rotate_control(type = "psych"))))
  expect_equal(old, new, tolerance = fp_tol)

  # the knob is honoured, not merely accepted: max_iter = 1 halts PAF after a single
  # iteration, so the goodness-of-fit values the hull is built from must change
  pinned <- suppressWarnings(
    do.call(efa_hull, c(list(cormat), args_new,
                        list(estimate_control = estimate_control(max_iter = 1)))))
  default <- do.call(efa_hull, c(list(cormat), args_new))
  expect_false(isTRUE(all.equal(pinned$results, default$results)))
})

# Silence: a superseded name must add no condition of its own. The criteria below take a
# correlation matrix, so nothing is emitted about deriving one from raw data.

test_that("the retention criteria wrappers add no condition", {
  withr::local_seed(1)
  skip_on_cran()
  cormat <- test_models$baseline$cormat

  expect_no_condition(PARALLEL(cormat, N = 500, n_datasets = 2))
  expect_no_condition(KGC(cormat))
  expect_no_condition(SCREE(cormat))
  expect_no_condition(SMT(cormat, N = 500))
  # With very few reference datasets, an unlucky draw can carry the search past the three
  # factors of this model to a reference model with a Heywood case, where NEST aborts by
  # design (for a few percent of seeds at n_datasets = 2). With 50 datasets, the search
  # stops at three factors.
  set.seed(803)
  expect_no_condition(NEST(cormat, N = 500, n_datasets = 50))
  expect_no_condition(HULL(cormat, N = 500, method = "ML", gof = "CAF"))
})

test_that("CD() adds no condition and stays transparent", {
  # Comparison data is the most expensive call in this file, so the silence assertion is
  # made on the very run whose result is then compared rather than on a second one.
  set.seed(42L)
  expect_no_condition(old <- CD(GRiPS_raw, N_pop = 500, N_samples = 50))
  set.seed(42L)
  new <- efa_cd(GRiPS_raw, n_pop = 500, n_samples = 50)

  expect_equal(old, new, tolerance = fp_tol)
  expect_identical(class(old), "efa_retention")
})

# A flat tuning knob has no efa_fit() argument. The functions that forward their dots to a
# fit reject it with a classed error, and the superseded names (which repack it into the
# controls) keep working.

test_that("the functions that forward their dots reject a flat tuning knob", {
  withr::local_seed(1)
  skip_on_cran()
  cormat <- test_models$baseline$cormat

  # a classed error, rather than an opaque "criterion could not be run"
  expect_error(efa_retain(cormat, n_obs = 500, criteria = "HULL", type = "psych"),
               class = "efa_flat_knob_in_dots")
  expect_error(efa_hull(cormat, n_obs = 500, estimator = "PAF", gof = "CAF", max_iter = 500),
               class = "efa_flat_knob_in_dots")
  expect_error(efa_kgc(cormat, eigen_type = "EFA", init_comm = "mac"),
               class = "efa_flat_knob_in_dots")
  expect_error(efa_mi(list(cormat, cormat), n_factors = 2, type = "psych"),
               class = "efa_flat_knob_in_dots")

  # arguments that really are efa_fit() formals still pass through the same dots
  expect_no_error(suppressWarnings(
    efa_retain(cormat, n_obs = 500, criteria = "HULL", estimator = "PAF")))

  # and the control objects remain the supported route
  expect_no_error(
    efa_fit(cormat, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax",
            estimate_control = estimate_control(type = "SPSS", max_iter = 500)))
})

test_that("the former `method` argument is rejected with a pointer to `estimator`", {
  cormat <- test_models$baseline$cormat

  # Forwarded bare, `method` would travel into the per-criterion fits and surface as an
  # opaque failure (efa_retain); the error names the rename instead.
  expect_error(efa_retain(cormat, n_obs = 500, criteria = "EKC", method = "ML"),
               class = "efa_renamed_arg")
  # the functions that fit through their dots reject it at their own boundary, so the
  # message names the function the user called (not efa_fit, and in efa_group's case not
  # a spurious per-group fit failure)
  expect_error(efa_mi(list(cormat, cormat), n_factors = 2, method = "ML"),
               class = "efa_renamed_arg")
  expect_error(efa_group(list(a = cormat, b = cormat), n_factors = 2, n_obs = 500,
                         method = "ML"),
               class = "efa_renamed_arg")

  # the superseded names keep selecting the estimator with `method`
  expect_no_error(suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, method = "ML", rotation = "none")))
})

test_that("the successor-only names are rejected in the superseded wrappers' dots", {
  cormat <- test_models$baseline$cormat

  # `estimator` (and the control objects, for EFA()) would either collide with the
  # wrapper's own translation as an opaque base duplicate-argument error, or -- for EFA(),
  # under its frozen ignore-unknown-dots contract -- be silently dropped so the fit quietly
  # runs the defaults. Rejected with a pointer to the frozen names.
  expect_error(EFA(cormat, n_factors = 3, N = 500, rotation = "promax",
                   estimator = "ML"),
               class = "efa_renamed_arg")
  expect_error(EFA(cormat, n_factors = 3, N = 500, rotation = "none",
                   estimate_control = estimate_control(type = "psych")),
               class = "efa_renamed_arg")
  expect_error(HULL(cormat, N = 500, estimator = "ML"), class = "efa_renamed_arg")
  expect_error(N_FACTORS(cormat, N = 500, criteria = "EKC", estimator = "ML"),
               class = "efa_renamed_arg")
  expect_error(SL(oblique_efa, estimator = "PAF"), class = "efa_renamed_arg")

  # the same for `n_obs` in the wrappers with a frozen `N`
  expect_error(EFA(cormat, n_factors = 3, n_obs = 500), class = "efa_renamed_arg")
  expect_error(PARALLEL(cormat, n_obs = 500), class = "efa_renamed_arg")
  expect_error(HULL(cormat, n_obs = 500), class = "efa_renamed_arg")
  expect_error(NEST(cormat, n_obs = 500), class = "efa_renamed_arg")
  expect_error(N_FACTORS(cormat, n_obs = 500, criteria = "EKC"), class = "efa_renamed_arg")
  for (arg in c(.former_args$efa_retain, "alpha_cd")) {
    expect_error(do.call(N_FACTORS, c(list(cormat, N = 500, criteria = "EKC"),
                                      stats::setNames(list(1), arg))),
                 class = "efa_renamed_arg", label = arg)
  }
  # and for `phi` in SL(), which would be dropped without a message
  expect_error(SL(unclass(oblique_efa$rot_loadings), phi = oblique_efa$Phi),
               class = "efa_renamed_arg")

  # both spellings at once through a repacking wrapper is a half-migrated call; neither
  # may silently win
  expect_error(.repack_flat_dots(list(method = "ML", estimator = "ULS")),
               class = "efa_renamed_arg")
})

test_that("the superseded names still tune the fit despite the flat-knob guard", {
  withr::local_seed(1)
  cormat <- test_models$baseline$cormat

  # EFA() repacks its frozen flat arguments into the controls, so the guard never sees them
  expect_no_error(old <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, method = "PAF", rotation = "promax",
        type = "SPSS", max_iter = 500)))
  new <- suppressWarnings(
    efa_fit(cormat, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax",
            estimate_control = estimate_control(type = "SPSS", max_iter = 500),
            rotate_control = rotate_control(type = "SPSS")))
  expect_equal(old$rot_loadings, new$rot_loadings, tolerance = fp_tol)

  # the same holds for the wrappers whose dots reach a fit
  expect_no_error(HULL(cormat, N = 500, method = "PAF", gof = "CAF", max_iter = 500))
  expect_no_error(N_FACTORS(cormat, N = 500, criteria = "EKC", type = "psych"))
})

test_that("N_FACTORS() keeps partial-matching `max_iter` to its frozen `max_iter_CD`", {
  cormat <- test_models$baseline$cormat

  # `max_iter` is a unique prefix of the frozen `max_iter_CD` formal, so R has always matched it
  # there rather than passing it on through the dots. efa_retain() now rejects that spelling --
  # the tuning knob it looks like belongs in estimate_control() -- but the old name is frozen,
  # so the argument keeps the meaning every existing script gave it.
  nf <- suppressWarnings(suppressMessages(
    N_FACTORS(cormat, N = 500, suitability = FALSE, criteria = "EKC", max_iter = 5)))
  expect_identical(nf$settings$max_iter_CD, 5)

  expect_error(efa_retain(cormat, n_obs = 500, criteria = "EKC", max_iter = 5),
               class = "efa_flat_knob_in_dots")
})

test_that("EFA_POOLED() keeps no rotation as its default", {
  # efa_mi() follows efa_fit()'s oblimin default; the frozen wrapper keeps unrotated fits.
  imps <- list(test_models$baseline$cormat, test_models$baseline$cormat)
  old <- suppressWarnings(EFA_POOLED(imps, n_factors = 3, N = 500))
  expect_identical(old$settings$rotation, "none")
})

# The tuning arguments `P_type` and `randomStarts` were renamed to the snake_case
# `p_type` and `random_starts`, and the estimator argument `method` was renamed to
# `estimator`. The old tuning spellings must keep working silently in EFA() and
# EFA_AVERAGE(), and the returned object must keep its old settings field names (for the
# estimator, as a `method` entry duplicating `estimator`).

test_that("EFA() maps the old randomStarts onto random_starts identically", {
  cormat <- test_models$baseline$cormat

  # The rotation random starts draw from the ambient RNG, so fix it identically before
  # each call (passing `seed` to both calls would do the same).
  set.seed(1)
  new <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "oblimin", type = "EFAtools",
        random_starts = 20))
  set.seed(1)
  old <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "oblimin", type = "EFAtools",
        randomStarts = 20))
  expect_equal(new$rot_loadings, old$rot_loadings)
  expect_equal(new$settings$randomStarts, old$settings$randomStarts)
  expect_equal(new$settings$randomStarts, 20)
})

test_that("EFA() maps the old P_type onto p_type identically", {
  cormat <- test_models$baseline$cormat

  new <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "promax", type = "none",
        init_comm = "smc", criterion = 1e-3, criterion_type = "sum",
        max_iter = 300, abs_eigen = TRUE, normalize = TRUE, order_type = "eigen",
        varimax_type = "kaiser", k = 4, p_type = "norm"))
  old <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "promax", type = "none",
        init_comm = "smc", criterion = 1e-3, criterion_type = "sum",
        max_iter = 300, abs_eigen = TRUE, normalize = TRUE, order_type = "eigen",
        varimax_type = "kaiser", k = 4, P_type = "norm"))
  expect_equal(new$rot_loadings, old$rot_loadings)
  expect_equal(new$settings$P_type, old$settings$P_type)
  expect_equal(new$settings$P_type, "norm")
})

test_that("the old spellings add no warning of their own", {
  cormat <- test_models$baseline$cormat

  # Comparing the emitted warnings isolates any deprecation warning from the
  # data-dependent warnings both calls share.
  set.seed(1)
  w_new <- capture_warnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "oblimin", type = "EFAtools",
        random_starts = 15))
  set.seed(1)
  w_old <- capture_warnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "oblimin", type = "EFAtools",
        randomStarts = 15))
  expect_equal(w_old, w_new)
})

test_that("EFA() keeps the old settings field names in its output", {
  withr::local_seed(1)
  cormat <- test_models$baseline$cormat

  m_promax <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "promax", type = "EFAtools"))
  expect_true("P_type" %in% names(m_promax$settings))
  # the estimator keeps its former field name alongside the current one
  expect_identical(m_promax$settings$method, m_promax$settings$estimator)
  expect_identical(m_promax$settings$method, "PAF")

  m_oblq <- suppressWarnings(
    EFA(cormat, n_factors = 3, N = 500, rotation = "oblimin", type = "EFAtools"))
  expect_true("randomStarts" %in% names(m_oblq$settings))
})

test_that("efa_average(p_type) and EFA_AVERAGE(P_type) give the same result", {
  cormat <- test_models$baseline$cormat

  # A single-combination grid returns a plain EFA output, keeping the test fast. The
  # frozen wrapper still takes `N` and `method`; the successor takes `n_obs` and
  # `estimator`.
  args <- list(cormat, n_factors = 3, rotation = "promax",
               type = "none", init_comm = "smc", criterion = 1e-3,
               criterion_type = "sum", abs_eigen = TRUE, varimax_type = "kaiser",
               normalize = TRUE, k_promax = 4, start_method = "psych")
  args_new <- c(args, list(n_obs = 500, estimator = "PAF"))
  args_old <- c(args, list(N = 500, method = "PAF"))

  avg_new <- suppressWarnings(do.call(efa_average, c(args_new, list(p_type = "norm"))))
  ea_old  <- suppressWarnings(do.call(EFA_AVERAGE, c(args_old, list(P_type = "norm"))))

  expect_equal(avg_new$rot_loadings, ea_old$rot_loadings)
  # the output settings keep the old P_type field name.
  expect_true("P_type" %in% names(avg_new$settings))
  expect_equal(avg_new$settings$P_type, "norm")
})

test_that("the superseded uppercase functions keep matching their choices exactly", {
  # These four are frozen on the pre-rename behaviour (see R/EFAtools-superseded.R), so a
  # flipped spelling must still be refused there even though the successors accept it.
  cmat <- test_models$baseline$cormat
  efa <- EFA(cmat, n_factors = 3, N = 500, rotation = "promax")

  # A bare expect_error() would also be satisfied by the successors' own condition, which is
  # exactly what must not appear here, so assert the class the frozen path may never raise.
  refuses_exactly <- function(expr) {
    cnd <- tryCatch({expr; NULL}, error = function(e) e)
    !is.null(cnd) && !inherits(cnd, "efa_bad_choice")
  }

  expect_true(refuses_exactly(EFA(cmat, n_factors = 3, N = 500, type = "efatools")))
  expect_true(refuses_exactly(EFA(cmat, n_factors = 3, N = 500, rotation = "Promax")))
  expect_true(refuses_exactly(SL(efa, n_factors = 3, type = "efatools")))
  expect_true(refuses_exactly(OMEGA(efa, type = "efatools")))
  expect_true(refuses_exactly(FACTOR_SCORES(cmat, f = efa, method = "Regression")))
})

test_that("the superseded functions give no message for their own argument names", {
  skip_on_cran()
  withr::local_seed(1)
  withr::local_options(rlib_message_verbosity = "verbose")
  R <- test_models$baseline$cormat
  L <- population_models$loadings$baseline
  P <- population_models$phis_3$moderate
  calls <- list(
    quote(EFA(R, n_factors = 3, N = 500)),
    quote(BARTLETT(R, N = 500)),
    quote(PARALLEL(R, N = 500, n_datasets = 5)),
    quote(KGC(R, eigen_type = "EFA", N = 500)),
    quote(HULL(R, N = 500, n_fac_theor = 3)),
    quote(CD(GRiPS_raw, n_factors_max = 1, N_pop = 200, N_samples = 5)),
    quote(N_FACTORS(GRiPS_raw, criteria = "CD", n_factors_max = 1, N_pop = 200, N_samples = 5,
                    max_iter_CD = 40)),
    quote(EFA_POOLED(list(R, R), n_factors = 3, N = 500)),
    quote(SL(L, Phi = P)),
    quote(PROCRUSTES(A = unclass(oblique_efa$unrot_loadings), Target = L, S = NULL,
                     T_init = NULL)),
    quote(FACTOR_SCORES(R, f = L, Phi = P))
  )
  for (call in calls) {
    suppressMessages(expect_no_message(suppressWarnings(eval(call)),
                                       class = "efa_renamed_arg_note"))
  }
})

test_that("N_FACTORS() tunes the criteria its dots claim to reach", {
  cormat <- test_models$baseline$cormat

  # The repacked control must reach NEST and SMT too, or a call of the superseded name runs
  # the default preset there without a message. A coarse `criterion` ends the PAF
  # iterations almost at once; unlike `max_iter`, which R partial-matches to the frozen
  # `max_iter_CD` formal, it really does travel through the wrapper's dots.
  # the frozen wrapper still takes `N` and `method`; the successor takes `n_obs` and
  # `estimator`
  args <- list(cormat, suitability = FALSE, criteria = "NEST", n_datasets_nest = 2)
  args_old <- c(args, list(N = 500, method = "PAF"))
  args_new <- c(args, list(n_obs = 500, estimator = "PAF"))

  set.seed(42L)
  old <- suppressWarnings(suppressMessages(
    do.call(N_FACTORS, c(args_old, list(criterion = 0.5)))))
  set.seed(42L)
  new <- suppressWarnings(suppressMessages(
    do.call(efa_retain, c(args_new, list(estimate_control = estimate_control(criterion = 0.5))))))
  set.seed(42L)
  default <- suppressWarnings(suppressMessages(do.call(efa_retain, args_new)))

  expect_equal(old$outputs$NEST$results, new$outputs$NEST$results)
  expect_false(isTRUE(all.equal(old$outputs$NEST$results,
                                default$outputs$NEST$results)))
})

test_that("the retention wrappers refuse efa_fit()'s inference arguments in their dots", {
  cormat <- test_models$baseline$cormat

  # The frozen wrappers forward their dots into the successors, so the refusal reaches the old
  # names too. The flat interface did take all four, but they were inert on this path (a
  # correlation matrix never reached EFA()'s seeding branch, and a computed standard error was
  # discarded by the criterion), so refusing them changes no legacy result.
  expect_error(PARALLEL(cormat, N = 500, eigen_type = "PCA", n_datasets = 2, seed = 42),
               class = "efa_unused_dots")
  expect_error(N_FACTORS(cormat, N = 500, criteria = "PARALLEL", n_datasets = 2, seed = 42),
               class = "efa_unused_dots")
})

test_that("SL() refuses efa_fit()'s inference arguments in its dots", {
  # The frozen wrapper keeps its dots, and refuses the inference arguments there, also as an
  # abbreviation that R would partial-match to them.
  expect_error(SL(oblique_efa, type = "EFAtools", method = "ML", se = "information"),
               class = "efa_unused_dots")
  expect_error(SL(oblique_efa, type = "EFAtools", method = "ML", seed = 42),
               class = "efa_unused_dots")
  expect_error(SL(oblique_efa, type = "EFAtools", method = "ML", b_b = 10),
               class = "efa_unused_dots")

  # any other efa_fit() argument had no effect on the internal EFA and is not used
  expect_equal(SL(oblique_efa, type = "EFAtools", method = "ML", use = "complete.obs"),
               SL(oblique_efa, type = "EFAtools", method = "ML"))
})

test_that("the deprecated EKC(type) and N_FACTORS(ekc_type) warn and are ignored", {
  cmat <- test_models$baseline$cormat

  # both wrappers keep the argument, and a call that does not name it stays silent
  expect_no_condition(EKC(cmat, N = 500))
  expect_warning(EKC(cmat, N = 500, type = "AM2019"),
                 class = "lifecycle_warning_deprecated")
  expect_no_condition(N_FACTORS(cmat, N = 500, criteria = "EKC", suitability = FALSE))
  expect_warning(N_FACTORS(cmat, N = 500, criteria = "EKC", suitability = FALSE,
                           ekc_type = "AM2019"),
                 class = "lifecycle_warning_deprecated")

  # a wrapper that warns but still forwards a value would pass every assertion above, so
  # pin what the wrappers return as well
  expect_equal(suppressWarnings(EKC(cmat, N = 500, type = "AM2019")),
               EKC(cmat, N = 500))
  expect_equal(
    suppressWarnings(N_FACTORS(cmat, N = 500, criteria = "EKC", suitability = FALSE,
                               ekc_type = "AM2019"))$n_factors,
    N_FACTORS(cmat, N = 500, criteria = "EKC", suitability = FALSE)$n_factors
  )
})

test_that("EFA() and KMO() accept a correlation matrix supplied as a data frame", {
  cormat <- test_models$baseline$cormat
  cormat_df <- as.data.frame(cormat)
  expect_equal(EFA(cormat_df, n_factors = 3, N = 500), EFA(cormat, n_factors = 3, N = 500))
  expect_equal(KMO(cormat_df), KMO(cormat))
})

test_that("SL() and EFA_AVERAGE() accept method = 'MINRES'", {
  withr::local_seed(1)
  expect_no_error(suppressWarnings(SL(oblique_efa, method = "MINRES")))
  expect_no_error(suppressWarnings(
    EFA_AVERAGE(test_models$baseline$cormat, n_factors = 3, N = 500,
                method = "MINRES", show_progress = FALSE)))
})

test_that("EFA_POOLED() accepts the arguments that efa_mi() deprecated without a warning", {
  imps <- list(test_models$baseline$cormat, test_models$baseline$cormat)
  expect_no_warning(
    legacy <- EFA_POOLED(imps, n_factors = 3, N = 500, method = "PAF", rotation = "promax",
                         rmsr_upper = TRUE, p = .1, fit_pool_method = "D2",
                         rmsea_ci_level = .9)
  )
  # they are ignored, except `p`, which sets the level of the intervals
  new <- efa_mi(imps, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax",
                ci = .9)
  expect_equal(legacy, new, tolerance = fp_tol)
})

# EFA() and EFA_POOLED() rename their arguments and pack the flat knobs into the control
# objects. A mocked successor returns what it gets, so an argument that a wrapper drops or
# changes is visible without a fit.

test_that("EFA() passes every argument on to efa_fit()", {
  testthat::local_mocked_bindings(efa_fit = function(...) list(...))
  cormat <- test_models$baseline$cormat

  passed <- EFA(cormat, n_factors = 2, N = 400, method = "ULS", rotation = "promax",
                se = "np-boot", type = "psych", max_iter = 20, init_comm = "mac",
                criterion = .01, criterion_type = "max_individual", abs_eigen = TRUE,
                use = "complete.obs", varimax_type = "kaiser", k = 3, normalize = FALSE,
                p_type = "norm", precision = 1e-4, order_type = "ss_factors",
                start_method = "factanal", cor_method = "spearman", b_boot = 50, ci = .9,
                random_starts = 7, seed = 5)
  expect_mapequal(passed, list(
    x = cormat, n_factors = 2, n_obs = 400, estimator = "ULS", rotation = "promax",
    se = "np-boot", use = "complete.obs", cor_method = "spearman", b_boot = 50, ci = .9,
    seed = 5,
    estimate_control = estimate_control(type = "psych", max_iter = 20, init_comm = "mac",
                                        criterion = .01, criterion_type = "max_individual",
                                        abs_eigen = TRUE, start_method = "factanal"),
    rotate_control = rotate_control(type = "psych", varimax_type = "kaiser", k = 3,
                                    normalize = FALSE, p_type = "norm", precision = 1e-4,
                                    order_type = "ss_factors", random_starts = 7)
  ))
})

test_that("EFA() without n_factors gives the input errors of efa_fit()", {
  expect_error(EFA(1:5), class = "efa_input_not_matrix")
  expect_error(EFA(test_models$baseline$cormat, N = 500), class = "efa_missing_n_factors")
})

test_that("EFA_POOLED() passes the arguments in its dots on to efa_mi()", {
  testthat::local_mocked_bindings(efa_mi = function(...) list(...))
  imps <- list(test_models$baseline$cormat, test_models$baseline$cormat)

  passed <- EFA_POOLED(imps, n_factors = 2, N = 400, method = "ML", rotation = "promax",
                       se = "np-boot", cor_method = "spearman", b_boot = 50, seed = 5)
  expect_identical(passed[c("n_factors", "n_obs", "estimator", "rotation", "se", "cor_method",
                            "b_boot", "seed", "ci")],
                   list(n_factors = 2, n_obs = 400, estimator = "ML", rotation = "promax",
                        se = "np-boot", cor_method = "spearman", b_boot = 50, seed = 5,
                        ci = .95))
})

test_that("KGC(), SCREE(), and PARALLEL() keep their former defaults", {
  cormat <- test_models$baseline$cormat
  all_types <- c("PCA", "SMC", "EFA")

  expect_equal(KGC(cormat), efa_kgc(cormat, eigen_type = all_types), tolerance = fp_tol)
  expect_equal(SCREE(cormat), efa_scree(cormat, eigen_type = all_types), tolerance = fp_tol)
  set.seed(1)
  old <- PARALLEL(cormat, N = 500, n_datasets = 2)
  set.seed(1)
  new <- efa_parallel(cormat, n_obs = 500, n_datasets = 2, eigen_type = all_types,
                      decision_rule = "means")
  expect_equal(old, new, tolerance = fp_tol)
})
