# Unit tests for the estimate_control() / rotate_control() control constructors.

test_that("constructors return classed lists with the documented fields", {
  ec <- estimate_control()
  expect_s3_class(ec, "efa_estimate_control")
  expect_equal(ec$type, "EFAtools")
  expect_true(is.na(ec$init_comm))
  expect_true(is.na(ec$criterion))
  expect_true(is.na(ec$abs_eigen))
  expect_equal(ec$start_method, "psych")
  # The two FIML knobs are not preset-driven, so they carry the EM's own defaults rather
  # than the NA "resolve from the type preset" sentinel.
  expect_equal(ec$fiml_max_iter, 500)
  expect_equal(ec$fiml_tol, 1e-5)
  expect_equal(ec$sandwich_bread, "observed")
  expect_named(ec, c("type", "init_comm", "criterion", "criterion_type",
                     "max_iter", "abs_eigen", "start_method",
                     "fiml_max_iter", "fiml_tol", "sandwich_bread"))

  rc <- rotate_control()
  expect_s3_class(rc, "efa_rotate_control")
  expect_equal(rc$type, "EFAtools")
  expect_true(is.na(rc$normalize))
  expect_equal(rc$precision, 1e-5)
  expect_true(is.na(rc$p_type))
  expect_equal(rc$random_starts, 100)
  expect_type(rc$extra_args, "list")
  expect_length(rc$extra_args, 0)
  expect_named(rc, c("type", "normalize", "precision", "order_type",
                     "varimax_type", "p_type", "k", "random_starts", "extra_args"))
})

test_that("rotate_control captures criterion-specific extras in extra_args", {
  rc <- rotate_control(type = "EFAtools", k = 3, gam = 0.5, delta = 0.02)
  expect_equal(rc$k, 3)
  expect_equal(rc$extra_args$gam, 0.5)
  expect_equal(rc$extra_args$delta, 0.02)
})

test_that("rotate_control rejects a misplaced tuning knob among its extras", {
  # the fit drops an extra whose name collides with one of its formals, so a knob
  # smuggled in here would be silently ignored -- refuse it at construction instead
  expect_error(rotate_control(max_iter = 2), class = "efa_control_input")
  expect_error(rotate_control(criterion = 1e-4), class = "efa_control_input")
  expect_error(rotate_control(P_type = "norm"), class = "efa_control_input")
  expect_error(rotate_control(randomStarts = 7), class = "efa_control_input")
})

test_that("bad estimate_control inputs abort with a classed condition", {
  expect_error(estimate_control(init_comm = "xyz"), class = "efa_control_input")
  expect_error(estimate_control(sandwich_bread = "hessian"), class = "efa_control_input")
  expect_error(estimate_control(sandwich_bread = NA), class = "efa_control_input")
  expect_equal(estimate_control(sandwich_bread = "EXP")$sandwich_bread, "expected")
  expect_error(estimate_control(criterion = -1), class = "efa_control_input")
  expect_error(estimate_control(criterion = 0), class = "efa_control_input")
  expect_error(estimate_control(criterion_type = "foo"), class = "efa_control_input")
  expect_error(estimate_control(max_iter = 0), class = "efa_control_input")
  expect_error(estimate_control(max_iter = 2.5), class = "efa_control_input")
  expect_error(estimate_control(abs_eigen = "yes"), class = "efa_control_input")
  expect_error(estimate_control(start_method = "bad"), class = "efa_control_input")
  # NaN is not the unset sentinel; it must be rejected, not stored.
  expect_error(estimate_control(criterion = NaN), class = "efa_control_input")
  expect_error(estimate_control(init_comm = NaN), class = "efa_control_input")
  expect_error(estimate_control(abs_eigen = NaN), class = "efa_control_input")
  # a criterion at or above 1 is not a convergence tolerance; the bound matches the one the
  # fit enforces, so a control can never carry a value the fit would go on to reject.
  expect_error(estimate_control(criterion = 5), class = "efa_control_input")
  expect_error(estimate_control(criterion = 1), class = "efa_control_input")
  # the bound is exclusive at 1 only: anything below it is a legitimate tolerance
  expect_s3_class(estimate_control(criterion = 0.999), "efa_estimate_control")
  # an invalid `type` is rejected with the same class as the other knobs
  expect_error(estimate_control(type = "bogus"), class = "efa_control_input")
  expect_error(rotate_control(type = "bogus"), class = "efa_control_input")
  # the FIML EM knobs mirror the bounds the EM itself enforces, and -- not being
  # preset-driven -- do not accept the NA sentinel either
  expect_error(estimate_control(fiml_max_iter = 0), class = "efa_control_input")
  expect_error(estimate_control(fiml_max_iter = 2.5), class = "efa_control_input")
  expect_error(estimate_control(fiml_max_iter = NA), class = "efa_control_input")
  expect_error(estimate_control(fiml_tol = 0), class = "efa_control_input")
  expect_error(estimate_control(fiml_tol = -1e-4), class = "efa_control_input")
  expect_error(estimate_control(fiml_tol = NA), class = "efa_control_input")
  # A tolerance at or above 1 is met on the first EM iteration, which would return the
  # starting moments while reporting convergence; the EM itself only demands tol > 0, so the
  # control is the only place that can refuse it (as it does for `criterion`).
  expect_error(estimate_control(fiml_tol = 1), class = "efa_control_input")
  expect_error(estimate_control(fiml_tol = 5), class = "efa_control_input")
  expect_s3_class(estimate_control(fiml_max_iter = 2000, fiml_tol = 0.999),
                  "efa_estimate_control")
})

test_that("rotation extras reach the engine through rotate_control()", {
  withr::local_seed(1)
  cm <- test_models$baseline$cormat

  # oblimin's gam changes the criterion. gam = 0.5 rewards correlated factors strongly
  # enough to trip the extreme-Phi check on this fixture, which is beside the point here.
  fit_default <- efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "oblimin", seed = 1)
  fit_gam <- suppressWarnings(
    efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "oblimin",
            rotate_control = rotate_control(gam = 0.5), seed = 1))
  expect_false(identical(fit_default$rot_loadings, fit_gam$rot_loadings))
  expect_no_error(efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "geominQ",
                          rotate_control = rotate_control(delta = 0.05)))

  # a control-carried extra stays lenient per rotation: one control may serve fits whose
  # rotation never consumes it (efa_average() carries maxit across its whole grid)
  expect_no_error(efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "varimax",
                          rotate_control = rotate_control(maxit = 5e4)))
  expect_no_error(efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "none",
                          rotate_control = rotate_control(maxit = 5e4)))
})

test_that("the precision of rotate_control() reaches the rotation", {
  fit <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "varimax",
                 rotate_control = rotate_control(precision = 1e-3))
  expect_identical(fit$settings$precision, 1e-3)
})

test_that("a control object without sandwich_bread gives the default bread", {
  # estimate_control() of an earlier version did not have this setting.
  ec <- estimate_control()
  ec$sandwich_bread <- NULL
  fit <- efa_fit(GRiPS_raw, n_factors = 1, estimator = "ML", se = "sandwich",
                 estimate_control = ec)
  expect_identical(fit$settings$sandwich_bread, "observed")
})

test_that("efa_fit() still forwards rotation extras in `...`, with a deprecation warning", {
  cm <- test_models$baseline$cormat
  fit_rc <- efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "geominQ",
                    rotate_control = rotate_control(delta = 0.05), seed = 1)
  expect_warning(
    fit_dots <- efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "geominQ", delta = 0.05,
                        seed = 1),
    class = "lifecycle_warning_deprecated")
  expect_equal(fit_dots$rot_loadings, fit_rc$rot_loadings, tolerance = 1e-10)
  # as before, the dots win over the control on a name clash
  fit_clash <- suppressWarnings(
    efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "geominQ", delta = 0.05,
            rotate_control = rotate_control(delta = 0.01), seed = 1))
  expect_equal(fit_clash$rot_loadings, fit_rc$rot_loadings, tolerance = 1e-10)

  # any other argument is an error, with the class of its mistake: also an extra that the
  # selected rotation does not read, and a NULL extra
  expect_error(efa_fit(cm, n_factors = 3, n_obs = 500, gamma = 0.5), class = "efa_unused_dots")
  expect_error(efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "varimax", gam = 0.5),
               class = "efa_unused_dots")
  expect_error(efa_fit(cm, n_factors = 1, n_obs = 500, gam = 0.5), class = "efa_unused_dots")
  expect_error(efa_fit(cm, n_factors = 3, n_obs = 500, rotation = "oblimin", gam = NULL),
               class = "efa_rotation_arg")
  expect_error(efa_fit(cm, 3, 500, "PAF", "oblimin", "none", "pearson",
                       "pairwise.complete.obs", NULL, NULL, 1000, .95, 1, 0.5),
               class = "efa_unused_dots")
  expect_error(efa_fit(cm, n_factors = 3, n_obs = 500, method = "ML"), class = "efa_renamed_arg")
  expect_error(efa_fit(cm, n_factors = 3, n_obs = 500, max_iter = 10),
               class = "efa_flat_knob_in_dots")
})

test_that("rotate_control() checks the values of the engine extras", {
  expect_error(rotate_control(gam = "a"), class = "efa_rotation_arg")
  expect_error(rotate_control(gam = Inf), class = "efa_rotation_arg")
  expect_error(rotate_control(delta = 0), class = "efa_rotation_arg")
  expect_error(rotate_control(maxit = 1.5), class = "efa_rotation_arg")
  expect_error(rotate_control(maxit = -1), class = "efa_rotation_arg")
  expect_error(rotate_control(maxit = NULL), class = "efa_rotation_arg")
  expect_no_error(rotate_control(gam = 0.5, delta = 0.02, maxit = 100))
})

test_that("efa_fit's argument assertions abort with a classed condition", {
  cm <- test_models$baseline$cormat

  expect_error(efa_fit(cm, n_factors = 3, n_obs = -5), class = "efa_invalid_argument")
  expect_error(efa_fit(cm, n_factors = -1, n_obs = 500), class = "efa_invalid_argument")
})

test_that("estimate_control accepts the start_method spellings the flat interface took", {
  # start_method only governs the ML optimiser, so NA ("not needed here") is admissible; the
  # fit rejects it, and only when the estimator really is ML.
  expect_true(is.na(estimate_control(start_method = NA)$start_method))
  # abbreviations resolve, as checkmate::matchArg() did for the flat interface
  expect_identical(estimate_control(start_method = "fact")$start_method, "factanal")
  expect_identical(estimate_control(start_method = "psy")$start_method, "psych")
  expect_error(estimate_control(start_method = "bad"), class = "efa_control_input")
})

test_that("bad rotate_control inputs abort with a classed condition", {
  # an extra no rotation engine can consume is a misspelling; refuse to store it
  expect_error(rotate_control(gamma = 0.5), class = "efa_control_input")
  expect_error(rotate_control(eps = 1e-6), class = "efa_control_input")
  expect_error(rotate_control(order_type = "x"), class = "efa_control_input")
  expect_error(rotate_control(varimax_type = "x"), class = "efa_control_input")
  expect_error(rotate_control(p_type = "x"), class = "efa_control_input")
  expect_error(rotate_control(k = -1), class = "efa_control_input")
  expect_error(rotate_control(precision = 0), class = "efa_control_input")
  expect_error(rotate_control(random_starts = -1), class = "efa_control_input")
  expect_error(rotate_control(random_starts = 2.5), class = "efa_control_input")
  expect_error(rotate_control(k = NaN), class = "efa_control_input")
  expect_error(rotate_control(p_type = NaN), class = "efa_control_input")
  # a rotation tolerance above 1 is not a tolerance; the bound matches the fit's.
  expect_error(rotate_control(precision = 2), class = "efa_control_input")
  # precision and random_starts have no NA state; normalize must be a single logical.
  expect_error(rotate_control(normalize = "yes"), class = "efa_control_input")
  expect_error(rotate_control(precision = NA), class = "efa_control_input")
})

test_that("rotate_control accepts random_starts = 0 (warm start only)", {
  # 0 is a meaningful setting, not a missing one: it runs the rotation from its warm start
  # with no random restarts, which the flat interface always allowed.
  expect_equal(rotate_control(random_starts = 0)$random_starts, 0)
})

test_that("NA-defaulted knobs are accepted (they resolve from the preset later)", {
  expect_s3_class(estimate_control(init_comm = NA, criterion = NA,
                                   criterion_type = NA, max_iter = NA,
                                   abs_eigen = NA),
                  "efa_estimate_control")
  expect_s3_class(rotate_control(order_type = NA, varimax_type = NA,
                                 p_type = NA, k = NA),
                  "efa_rotate_control")
})

# The core requirement: a control object built from a given type resolves (through
# the same resolver the fitting cores use) to the same settings efa_fit() would use.

test_that("estimate_control(type) resolves to the settings efa_fit() uses for PAF", {
  fields <- c("init_comm", "criterion", "criterion_type", "max_iter", "abs_eigen")
  for (ty in c("EFAtools", "psych", "SPSS")) {
    ec <- estimate_control(type = ty)
    resolved <- .resolve_settings(
      type = ty,
      user = list(init_comm = ec$init_comm, criterion = ec$criterion,
                  criterion_type = ec$criterion_type, max_iter = ec$max_iter,
                  abs_eigen = ec$abs_eigen),
      preset = .efa_presets$PAF
    )
    efa <- suppressWarnings(
      efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "PAF",
              rotation = "none", estimate_control = estimate_control(type = ty)))
    for (nm in fields) expect_equal(resolved[[nm]], efa$settings[[nm]])
  }
})

test_that("rotate_control(type) resolves to the settings efa_fit() uses per rotation", {
  withr::local_seed(1)
  cormat <- test_models$baseline$cormat

  for (ty in c("EFAtools", "psych", "SPSS")) {
    rc <- rotate_control(type = ty)

    # promax: the richest preset (normalize, P_type, order_type, varimax_type, k).
    resolved_p <- .resolve_settings(
      type = ty,
      user = list(normalize = rc$normalize, P_type = rc$p_type,
                  order_type = rc$order_type, varimax_type = rc$varimax_type,
                  k = rc$k),
      preset = .efa_presets$PROMAX
    )
    efa_p <- suppressWarnings(
      efa_fit(cormat, n_factors = 3, n_obs = 500, rotation = "promax",
              estimate_control = estimate_control(type = ty),
              rotate_control = rotate_control(type = ty)))
    for (nm in c("normalize", "P_type", "order_type", "varimax_type", "k")) {
      expect_equal(resolved_p[[nm]], efa_p$settings[[nm]])
    }

    # varimax: normalize, order_type, varimax_type.
    resolved_v <- .resolve_settings(
      type = ty,
      user = list(normalize = rc$normalize, order_type = rc$order_type,
                  varimax_type = rc$varimax_type),
      preset = .efa_presets$VARIMAX
    )
    efa_v <- suppressWarnings(
      efa_fit(cormat, n_factors = 3, n_obs = 500, rotation = "varimax",
              estimate_control = estimate_control(type = ty),
              rotate_control = rotate_control(type = ty)))
    for (nm in c("normalize", "order_type", "varimax_type")) {
      expect_equal(resolved_v[[nm]], efa_v$settings[[nm]])
    }

    # oblimin: only normalize and order_type are preset-driven.
    resolved_o <- .resolve_settings(
      type = ty,
      user = list(normalize = rc$normalize, order_type = rc$order_type),
      preset = .efa_presets$ROTATE_OBLQ
    )
    efa_o <- suppressWarnings(
      efa_fit(cormat, n_factors = 3, n_obs = 500, rotation = "oblimin",
              estimate_control = estimate_control(type = ty),
              rotate_control = rotate_control(type = ty)))
    for (nm in c("normalize", "order_type")) {
      expect_equal(resolved_o[[nm]], efa_o$settings[[nm]])
    }
  }
})

test_that("a knob pinned alongside a type is carried through and wins over the preset", {
  ec <- estimate_control(type = "SPSS", max_iter = 10)
  expect_equal(ec$max_iter, 10)

  resolved <- suppressWarnings(.resolve_settings(
    type = "SPSS",
    user = list(init_comm = ec$init_comm, criterion = ec$criterion,
                criterion_type = ec$criterion_type, max_iter = ec$max_iter,
                abs_eigen = ec$abs_eigen),
    preset = .efa_presets$PAF
  ))
  expect_equal(resolved$max_iter, 10)
  # the SPSS preset default (25) is overridden by the pin.
  expect_equal(resolved$criterion_type, "max_individual")
})

test_that("control objects print", {
  expect_snapshot(print(estimate_control(type = "SPSS")))
  expect_snapshot(print(estimate_control(type = "none", init_comm = "smc",
                                         criterion = 1e-3, criterion_type = "sum",
                                         max_iter = 300, abs_eigen = TRUE)))
  expect_snapshot(print(rotate_control(type = "psych")))
  expect_snapshot(print(rotate_control(type = "none", normalize = FALSE,
                                       order_type = "eigen", varimax_type = "kaiser",
                                       p_type = "norm", k = 4, random_starts = 50,
                                       gam = 0.5)))
})
