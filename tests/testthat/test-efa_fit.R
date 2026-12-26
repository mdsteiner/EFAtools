withr::local_seed(1)
efa_cor <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "none")
efa_raw <- efa_fit(GRiPS_raw, n_factors = 1, rotation = "none")

# different types
efa_psych <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                     rotation = "promax", estimate_control = estimate_control(type = "psych"),
                     rotate_control = rotate_control(type = "psych"))
efa_spss <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                    rotation = "promax", estimate_control = estimate_control(type = "SPSS"),
                    rotate_control = rotate_control(type = "SPSS"))

# different methods
efa_ml <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "ML",
                  rotation = "none")
efa_uls <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "ULS",
                   rotation = "none")

# different rotation methods from GPA rotation package (orthogonal and oblique)
efa_equa <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                    rotation = "equamax")
efa_quart <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                     rotation = "quartimin")

# PAF with promax rotation without a specified type
efa_none <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "PAF",
                    rotation = "promax",
                    estimate_control = estimate_control(type = "none", max_iter = 500,
                                                        init_comm = "unity", criterion = 1e-4,
                                                        criterion_type = "sum",
                                                        abs_eigen = FALSE),
                    rotate_control = rotate_control(type = "none", k = 3, p_type = "unnorm",
                                                    precision = 1e-5, order_type = "eigen",
                                                    varimax_type = "svd"))

efa_fits <- list(cor = efa_cor, raw = efa_raw, psych = efa_psych, spss = efa_spss,
                 ml = efa_ml, uls = efa_uls, equa = efa_equa, quart = efa_quart,
                 none = efa_none)

# correlation matrix of a population model
cormat_moderate <- population_models$loadings$baseline %*% population_models$phis_3$moderate %*% t(population_models$loadings$baseline)
diag(cormat_moderate) <- 1

efa_ml_moderate <- efa_fit(cormat_moderate, 3, n_obs = 500, estimator = "ML",
                           rotation = "promax")


test_that("output class and dimensions are correct", {
  # Objects carry the `efa` class first and the `EFA` class of the superseded name for
  # inherits(); the loading matrices are dual-classed the same way.
  expect_identical(class(efa_cor), c("efa", "EFA"))
  expect_identical(class(efa_cor$unrot_loadings), c("efa_loadings", "LOADINGS"))
  expect_identical(class(efa_psych$rot_loadings), c("efa_loadings", "LOADINGS"))

  rotated <- c("psych", "spss", "equa", "quart", "none")
  expect_identical(
    vapply(efa_fits, \(f) c(efa = inherits(f, "EFA"),
                            unrot = inherits(f$unrot_loadings, "LOADINGS"),
                            rot = inherits(f$rot_loadings, "LOADINGS")), logical(3)),
    rbind(efa = TRUE, unrot = TRUE,
          rot = setNames(names(efa_fits) %in% rotated, names(efa_fits)))
  )

  # the slots of each extraction (PAF adds the initial communalities and eigenvalues),
  # followed by those of an oblique or an orthogonal rotation
  paf <- c("orig_R", "h2_init", "h2", "orig_eigen", "init_eigen", "final_eigen", "iter",
           "convergence", "heywood", "unrot_loadings", "vars_accounted", "fit_indices",
           "model_implied_R", "residuals")
  opt <- setdiff(paf, c("h2_init", "init_eigen"))
  oblq <- c("rot_loadings", "Phi", "Structure", "rotmat", "vars_accounted_rot")
  orth <- c("rot_loadings", "rotmat", "vars_accounted_rot")
  last <- c("settings", "vcov_unrot_loadings")
  expect_identical(lapply(efa_fits, names),
                   list(cor = c(paf, last), raw = c(paf, last, "item_moments", "item_sd"), psych = c(paf, oblq, last),
                        spss = c(paf, oblq, last), ml = c(opt, last), uls = c(opt, last),
                        equa = c(paf, orth, last), quart = c(paf, oblq, last),
                        none = c(paf, oblq, last)))
})

test_that("settings are returned correctly", {
  common <- c("estimator", "method", "rotation", "type", "n_factors", "N", "use",
              "cor_method", "input_type", "cor_method_used", "se", "sandwich_bread",
              "b_boot", "ci", "seed")
  paf <- c("max_iter", "init_comm", "criterion", "criterion_type", "abs_eigen")
  promax <- c("normalize", "P_type", "precision", "order_type", "varimax_type", "k")
  gpa <- c("normalize", "precision", "order_type")
  gpa_end <- c("randomStarts", "rotation_diagnostics")
  expect_identical(lapply(efa_fits, \(f) names(f$settings)),
                   list(cor = c(common, paf), raw = c(common, paf),
                        psych = c(common, paf, promax), spss = c(common, paf, promax),
                        ml = c(common, "start_method"), uls = common,
                        equa = c(common, paf, gpa, gpa_end),
                        quart = c(common, paf, gpa, "k", gpa_end),
                        none = c(common, paf, promax)))

  setting <- function(fits, name, type) vapply(fits, \(f) f$settings[[name]], type)

  # the analysis that each fit records
  expect_equal(setting(efa_fits, "estimator", ""),
               c(cor = "PAF", raw = "PAF", psych = "PAF", spss = "PAF", ml = "ML",
                 uls = "ULS", equa = "PAF", quart = "PAF", none = "PAF"))
  expect_equal(setting(efa_fits, "rotation", ""),
               c(cor = "none", raw = "none", psych = "promax", spss = "promax", ml = "none",
                 uls = "none", equa = "equamax", quart = "quartimin", none = "promax"))
  expect_equal(setting(efa_fits, "type", ""),
               c(cor = "EFAtools", raw = "EFAtools", psych = "psych", spss = "SPSS",
                 ml = "EFAtools", uls = "EFAtools", equa = "EFAtools", quart = "EFAtools",
                 none = "none"))
  expect_equal(efa_cor$settings$n_factors, 3)
  expect_equal(efa_raw$settings$n_factors, 1)
  expect_equal(efa_cor$settings$N, 500)
  expect_equal(efa_raw$settings$N, 810)
  expect_equal(efa_cor$settings$use, "pairwise.complete.obs")
  expect_equal(efa_cor$settings$cor_method, "pearson")
  expect_equal(efa_ml$settings$start_method, "psych")

  # the PAF settings of each preset, and of the explicit settings with type = "none"
  presets <- efa_fits[c("cor", "psych", "spss", "none")]
  expect_equal(setting(presets, "max_iter", 1),
               c(cor = 300, psych = 50, spss = 25, none = 500))
  expect_equal(setting(presets, "init_comm", ""),
               c(cor = "smc", psych = "smc", spss = "smc", none = "unity"))
  expect_equal(setting(presets, "criterion", 1),
               c(cor = 0.001, psych = 0.001, spss = 0.001, none = 1e-4))
  expect_equal(setting(presets, "criterion_type", ""),
               c(cor = "sum", psych = "sum", spss = "max_individual", none = "sum"))
  expect_equal(setting(presets, "abs_eigen", TRUE),
               c(cor = TRUE, psych = FALSE, spss = TRUE, none = FALSE))

  # the rotation settings of each preset and rotation
  rotations <- efa_fits[c("psych", "spss", "equa", "quart", "none")]
  expect_equal(setting(rotations, "normalize", TRUE),
               c(psych = TRUE, spss = TRUE, equa = TRUE, quart = TRUE, none = TRUE))
  expect_equal(setting(rotations, "precision", 1),
               c(psych = 1e-05, spss = 1e-05, equa = 1e-05, quart = 1e-05, none = 1e-05))
  expect_equal(setting(rotations, "order_type", ""),
               c(psych = "eigen", spss = "ss_factors", equa = "eigen", quart = "eigen",
                 none = "eigen"))
  promaxes <- efa_fits[c("psych", "spss", "none")]
  expect_equal(setting(promaxes, "P_type", ""),
               c(psych = "unnorm", spss = "norm", none = "unnorm"))
  expect_equal(setting(promaxes, "varimax_type", ""),
               c(psych = "svd", spss = "kaiser", none = "svd"))
  expect_equal(setting(promaxes, "k", 1), c(psych = 4, spss = 4, none = 3))
})

test_that("settings record the seed and how the correlations were obtained", {
  withr::local_seed(1)
  cormat <- test_models$baseline$cormat

  # a correlation matrix consumes no correlation method, so the resolved record is NA
  # while the requested value is kept unchanged
  s_cor <- efa_fit(cormat, n_factors = 3, n_obs = 500)$settings
  expect_identical(s_cor$input_type, "correlation")
  expect_identical(s_cor$cor_method_used, NA_character_)
  expect_identical(s_cor$cor_method, "pearson")
  expect_null(s_cor$seed)

  # a method requested but never run is still echoed as requested, and still not
  # reported as the one that ran
  s_tetra <- efa_fit(cormat, n_factors = 3, n_obs = 500, cor_method = "tetra")$settings
  expect_identical(s_tetra$cor_method, "tetra")
  expect_identical(s_tetra$cor_method_used, NA_character_)

  # raw data records the method that actually produced the correlations, and the seed
  s_raw <- suppressMessages(
    efa_fit(GRiPS_raw, n_factors = 1, cor_method = "spearman", seed = 42))$settings
  expect_identical(s_raw$input_type, "raw")
  expect_identical(s_raw$cor_method_used, "spearman")
  expect_equal(s_raw$seed, 42)
})

test_that("errors are thrown correctly", {
  expect_error(efa_fit(1:5, rotation = "none"), class = "efa_input_not_matrix")
  expect_error(efa_fit(cor_nposdef, n_factors = 1, n_obs = 10, rotation = "none",
                       estimate_control = estimate_control(type = "SPSS")),
               class = "efa_cor_not_posdef")
  expect_warning(efa_fit(GRiPS_raw, n_obs = 20, n_factors = 1, rotation = "none"),
                 class = "efa_n_from_data")
  expect_error(efa_fit(sing_raw, n_factors = 1, rotation = "none"), class = "efa_cor_singular")
  expect_error(efa_fit(sing_cor, n_obs = sing_N, n_factors = 1, rotation = "none"),
               class = "efa_cor_singular")
  # A criterion of 1 is not a convergence tolerance. estimate_control() rejects it up front, so
  # the invalid call is caught at the argument rather than deep inside the fit.
  expect_error(efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                       estimator = "PAF", rotation = "none",
                       estimate_control = estimate_control(criterion = 1)),
               class = "efa_control_input")
  # Identification is a property of the dimensions, not of the values, but fitting a
  # 10 x 3 sample does depend on the draw: whether the extraction Heywoods or runs out of
  # iterations varies from one realization to the next. Seed the fixture and let those two
  # incidental conditions through, so the assertion stays about identification alone.
  set.seed(1)
  dat_ident <- matrix(rnorm(30), ncol = 3)
  expect_warning(efa_fit(dat_ident, n_factors = 2, rotation = "none"),
                 class = "efa_underidentified")
  expect_warning(
    suppressWarnings(
      efa_fit(dat_ident, n_factors = 1, rotation = "none"),
      classes = c("efa_heywood", "efa_paf_nonconvergence")
    ),
    class = "efa_just_identified"
  )
  expect_warning(efa_fit(test_models$baseline$cormat, n_factors = 3, estimator = "ML",
                         rotation = "none"),
                 class = "efa_fit_na_n")
  expect_warning(efa_fit(test_models$baseline$cormat, n_factors = 3, estimator = "ULS",
                         rotation = "none"),
                 class = "efa_fit_na_n")
  expect_warning(
    suppressWarnings(
      efa_fit(cor_nposdef, n_factors = 1, n_obs = 10, rotation = "none"),
      classes = c("efa_just_identified", "efa_heywood")
    ),
    class = "efa_cor_smoothed"
  )
  expect_warning(efa_fit(test_models$baseline$cormat, n_factors = 3, estimator = "ML",
                         n_obs = 500, rotation = "none",
                         estimate_control = estimate_control(type = "SPSS")),
                 class = "efa_spss_method_untested")
  expect_warning(efa_fit(test_models$baseline$cormat, n_factors = 3, estimator = "ULS",
                         n_obs = 500, rotation = "none",
                         estimate_control = estimate_control(type = "SPSS")),
                 class = "efa_spss_method_untested")
  expect_warning(efa_fit(test_models$baseline$cormat, n_factors = 3, rotation = "oblimin",
                         n_obs = 500, estimate_control = estimate_control(type = "SPSS"),
                         rotate_control = rotate_control(type = "SPSS")),
                 class = "efa_spss_rotation_untested")
  expect_warning(efa_fit(test_models$baseline$cormat, n_factors = 3, rotation = "quartimax",
                         n_obs = 500, estimate_control = estimate_control(type = "SPSS"),
                         rotate_control = rotate_control(type = "SPSS")),
                 class = "efa_spss_rotation_untested")
})

test_that("efa_fit() forwards to .efa_fit() with the same formals and its own error call", {
  internal <- c("keep_gamma", "unrot_boot_only", "error_call")
  expect_identical(as.list(formals(.efa_fit))[setdiff(names(formals(.efa_fit)), internal)],
                   as.list(formals(efa_fit)))
  cnd <- expect_error(efa_fit(GRiPS_raw), class = "efa_missing_n_factors")
  expect_identical(rlang::call_name(cnd$call), "efa_fit")
  expect_error(efa_fit(GRiPS_raw, 1, keep_gamma = TRUE), class = "efa_unused_dots")
  # A missing argument that a wrapper passes on stays missing.
  wrap <- function(dat, nf, rotation) efa_fit(dat, nf, rotation = rotation)
  expect_identical(wrap(GRiPS_raw, 1)$settings$rotation, "none")
  expect_error(wrap(GRiPS_raw), class = "efa_missing_n_factors")
})

test_that("argument names of psych::fa() give an error that names the cause", {
  # The class is that of the general error, so check the arguments that the text names.
  cnd <- expect_error(efa_fit(GRiPS_raw, nfactors = 1), class = "efa_missing_n_factors")
  expect_match(conditionMessage(cnd), "nfactors", fixed = TRUE)
  # a rotation extra is an accepted argument, so it is not named
  cnd <- expect_error(efa_fit(GRiPS_raw, gam = 0), class = "efa_missing_n_factors")
  expect_no_match(conditionMessage(cnd), "gam", fixed = TRUE)

  hint <- "rotation = \"oblimin\""
  cnd <- expect_error(efa_fit(DOSPERT_raw, 3, rotate = "oblimin"), class = "efa_control_input")
  expect_match(conditionMessage(cnd), hint, fixed = TRUE)
  expect_identical(rlang::call_name(cnd$call), "efa_fit")
  cnd <- expect_error(efa_average(DOSPERT_raw, 3, rotate = "oblimin"),
                      class = "efa_control_input")
  expect_match(conditionMessage(cnd), hint, fixed = TRUE)
  expect_identical(rlang::call_name(cnd$call), "efa_average")
  # another wrong value, or the name of a preset, is not a rotation name
  for (value in list(list(), "SPSS")) {
    cnd <- expect_error(efa_fit(DOSPERT_raw, 3, rotate_control = value),
                        class = "efa_control_input")
    expect_no_match(conditionMessage(cnd), hint, fixed = TRUE)
  }
})

test_that("an unusable N is rejected or reported, and never left silent", {
  withr::local_seed(1)
  R <- test_models$baseline$cormat

  # N = 0 is an impossible sample size, not an unknown one: it goes through the classed
  # argument-validation path. NA remains the supported way of saying "sample size unknown",
  # and still warns.
  expect_error(efa_fit(R, n_factors = 3, n_obs = 0, estimator = "ML"),
               class = "efa_invalid_argument")
  expect_warning(efa_fit(R, n_factors = 3, n_obs = NA, estimator = "ML"),
                 class = "efa_fit_na_n")

  # A valid but very small N relative to p turns Bartlett's small-sample multiplier
  # non-positive, so the chi-square block is undefined. The fit warns, and the residual
  # summaries and df stay populated.
  expect_warning(fit_small <- efa_fit(R, n_factors = 3, n_obs = 8, estimator = "ML"),
                 class = "efa_fit_indices_undefined")
  expect_true(is.na(fit_small$fit_indices$chi))
  expect_true(is.na(fit_small$fit_indices$CFI))
  expect_true(is.na(fit_small$fit_indices$RMSEA))
  expect_true(is.finite(fit_small$fit_indices$SRMR))
  expect_equal(fit_small$fit_indices$df, .efa_df(ncol(R), 3))

  # PAF reports the chi-square block of the ULS solution, so it loses the block in the same way.
  expect_warning(efa_fit(R, n_factors = 3, n_obs = 8, estimator = "PAF", rotation = "none"),
                 class = "efa_fit_indices_undefined")

  # An underidentified model leaves the same block undefined, and its warning must not claim
  # that no fit indices at all were computed: the residual summaries are returned, and are
  # exactly the numbers a reader would otherwise misread as a flawless solution.
  expect_warning(
    fit_ui <- suppressWarnings(efa_fit(R, n_factors = 17, n_obs = 500, estimator = "ML",
                                       rotation = "none"),
                               classes = c("efa_heywood", "efa_nonconvergence")),
    class = "efa_underidentified"
  )
  expect_lt(fit_ui$fit_indices$df, 0)
  expect_true(is.na(fit_ui$fit_indices$chi))
  expect_true(is.finite(fit_ui$fit_indices$SRMR))
  expect_true(is.finite(fit_ui$fit_indices$CAF))
})

test_that("a singular correlation matrix is rejected for every type except psych + PAF", {
  # The psych preset relaxes the singularity check because the PAF starting
  # communalities stay defined for a singular matrix. ML and ULS have no such
  # fallback -- they solve R for their starting values, and the ML discrepancy needs
  # log|R| -- so the check must stay on for them under every preset, and the abort
  # must be the package's classed one rather than a raw LAPACK error.
  for (ty in c("EFAtools", "psych", "SPSS")) {
    for (est in c("PAF", "ML", "ULS")) {
      if (ty == "psych" && est == "PAF") next
      expect_error(
        efa_fit(sing_cor, n_factors = 1, n_obs = sing_N, estimator = est,
                estimate_control = estimate_control(type = ty)),
        class = "efa_cor_singular"
      )
    }
  }

  # psych + PAF still fits. The variables of the linear dependency (x10 = x1 + x2) start
  # at their squared multiple correlation of 1, and a classed message says so.
  expect_message(
    fit <- suppressWarnings(
      efa_fit(sing_cor, n_factors = 1, n_obs = sing_N, estimator = "PAF",
              estimate_control = estimate_control(type = "psych"))
    ),
    class = "efa_smc_adjusted"
  )
  expect_equal(unname(fit$h2_init[c(1, 2, 10)]), c(1, 1, 1))
  expect_true(all(fit$h2_init[3:9] < 1))
})

test_that("efa_fit() rejects n_factors >= number of variables", {
  withr::local_seed(1)
  dat <- matrix(rnorm(30), ncol = 3)  # 3 variables

  # n_factors == n_variables: out of bounds for ML, degenerate for ULS/PAF
  expect_error(efa_fit(dat, n_factors = 3, estimator = "ML", rotation = "none"),
               class = "efa_too_many_factors")
  expect_error(efa_fit(dat, n_factors = 3, estimator = "ULS", rotation = "none"),
               class = "efa_too_many_factors")
  expect_error(efa_fit(dat, n_factors = 3, estimator = "PAF", rotation = "none"),
               class = "efa_too_many_factors")

  # n_factors > n_variables
  expect_error(efa_fit(dat, n_factors = 4, estimator = "ML", rotation = "none"),
               class = "efa_too_many_factors")

  # the bootstrap path reuses n_factors and is guarded before any resampling runs
  expect_error(efa_fit(dat, n_factors = 3, estimator = "ML", rotation = "none",
                       se = "np-boot"),
               class = "efa_too_many_factors")
})

test_that("efa_fit() rejects n_factors below 1 and a missing n_factors", {
  cm <- test_models$baseline$cormat

  # Several factor retention criteria legitimately return 0 ("no factor worth
  # extracting"), so the retain-then-fit idiom can hand efa_fit() a zero. It must
  # be rejected in R with a classed condition, not by the C++ bound check.
  for (est in c("PAF", "ML", "ULS")) {
    expect_error(efa_fit(cm, n_factors = 0, n_obs = 500, estimator = est),
                 class = "efa_too_few_factors")
  }

  # Omitting n_factors points at the function whose job is to answer it.
  expect_error(efa_fit(cm, n_obs = 500), class = "efa_missing_n_factors")
})

test_that("a whole retention object as n_factors names the component that holds the counts", {
  withr::local_seed(1)
  # The companion mistake to omitting n_factors. The shared argument assertion answered with
  # the class the value is not ("Must be of type 'count', not 'efa_retain/N_FACTORS'"), never
  # with the component to take the count from. Both retention classes reach the guard.
  cm <- test_models$baseline$cormat
  bad_n_factors <- function(nf) {
    e <- tryCatch(efa_fit(cm, n_factors = nf, n_obs = 500),
                  efa_n_factors_object = function(e) e)
    expect_s3_class(e, "efa_n_factors_object")
    conditionMessage(e)
  }

  ret <- suppressWarnings(suppressMessages(
    efa_retain(cm, n_obs = 500, criteria = c("EKC", "MAP"), suitability = FALSE)))

  # `$n_factors` carries one count per criterion (or per variant), so a single element of it
  # is the value the message asks for, and it is accepted.
  expect_s3_class(efa_fit(cm, n_factors = ret$n_factors[["MAP_TR4"]], n_obs = 500), "efa")

  expect_snapshot(cat(bad_n_factors(ret)))
  # A single criterion reporting a single variant is the singular branch of the count.
  expect_snapshot(cat(bad_n_factors(suppressMessages(efa_ekc(cm, n_obs = 500)))))
})

test_that("print.efa output is stable (PAF, promax)", {
  expect_snapshot(print(efa_psych), transform = scrub_num)
})

test_that("print.efa output is stable (ML, promax)", {
  expect_snapshot(print(efa_ml_moderate), transform = scrub_num)
})

test_that("format.efa is the source of truth and honours the colour state", {
  # print() is exactly cat(format(x), sep = "\n"), so the two agree line for line.
  expect_identical(utils::capture.output(print(efa_psych)), format(efa_psych))

  old <- options(cli.num_colors = 256)
  on.exit(options(old), add = TRUE)

  # With colours on the report embeds ANSI ...
  expect_true(any(grepl("\033", format(efa_psych), fixed = TRUE)))

  # ... and with colours off it is plain.
  options(cli.num_colors = 1)
  expect_false(any(grepl("\033", format(efa_psych), fixed = TRUE)))
})

test_that("the model header follows the console width", {
  skip_on_cran()
  # The header names the analysis and is emitted verbatim, so a "setting = 'value'" token is
  # never split; it is packed to the console around those tokens instead.
  header <- function(w, colors = 1) {
    out <- withr::with_options(list(cli.width = w, cli.num_colors = colors),
                               cli::ansi_strip(format(efa_psych)))
    wrapped_item(out, "^EFA performed")
  }

  for (w in c(120L, 80L, 60L)) {
    lines <- header(w)
    expect_true(all(cli::ansi_nchar(lines, type = "width") <= w))
    # wrapping moves the line break only: the same sentence, with both tokens intact
    expect_identical(paste(trimws(lines), collapse = " "),
                     "EFA performed with estimator = 'PAF' and rotation = 'promax' (N = 500).")
    expect_false(any(grepl("= '[^']*$", lines)))
  }

  # a narrow console does split the line, and does so identically with colours on
  expect_length(header(60L), 2L)
  expect_identical(header(60L), header(60L, colors = 256))
})

test_that("summary.efa output is stable (PAF, promax)", {
  expect_snapshot(print(summary(efa_psych)), transform = scrub_num)
})

test_that("summary.efa output is stable (ML, promax)", {
  expect_snapshot(print(summary(efa_ml_moderate)), transform = scrub_num)
})

test_that("format.summary.efa is the source of truth and honours the colour state", {
  s <- summary(efa_psych)

  # print() is exactly cat(format(x), sep = "\n"), so the two agree line for line.
  expect_identical(utils::capture.output(print(s)), format(s))

  old <- options(cli.num_colors = 256)
  on.exit(options(old), add = TRUE)

  # With colours on the report embeds ANSI ...
  expect_true(any(grepl("\033", format(s), fixed = TRUE)))

  # ... and with colours off it is plain.
  options(cli.num_colors = 1)
  expect_false(any(grepl("\033", format(s), fixed = TRUE)))
})
test_that("SRMR is the printed residual fit index while RMSR remains returned", {
  residuals <- matrix(c(0, .10, -.20,
                        .10, 0, .30,
                        -.20, .30, 0), nrow = 3, byrow = TRUE)
  p <- nrow(residuals)
  rmsr <- .rmsr(residuals)
  srmr <- sqrt(sum(residuals[upper.tri(residuals)]^2) / (p * (p + 1) / 2))

  expect_equal(srmr, rmsr * sqrt((p - 1) / (p + 1)))
  expect_lt(srmr, rmsr)

  expect_true(all(c("RMSR", "SRMR") %in% names(efa_ml$fit_indices)))
  out <- cli::ansi_strip(format(efa_ml))
  summary_out <- cli::ansi_strip(format(summary(efa_ml)))
  expect_false(any(grepl("^RMSR\\b", out)))
  expect_false(any(grepl("^RMSR\\b", summary_out)))
  expect_true(any(grepl("^SRMR:", out)))
  expect_true(any(grepl("^SRMR:", summary_out)))
})

test_that("print/summary.efa omit the inapplicable tables for a rotated single factor", {
  efa_1fac <- suppressWarnings(
    efa_fit(test_models$baseline$cormat, n_factors = 1, n_obs = 500, estimator = "PAF",
            rotation = "promax")
  )

  # A single factor cannot be rotated, so the rotation-only outputs are absent and
  # their print sections are skipped (rather than rendering a stray NA).
  expect_null(efa_1fac$Phi)
  expect_null(efa_1fac$vars_accounted_rot)

  # The variance table also drops the three cumulative/common-variance rows here: with one
  # factor they would only repeat the two above them. This shape is part of the documented
  # return, because user code indexing a row by name has to allow for it.
  expect_identical(rownames(efa_1fac$vars_accounted), c("SS loadings", "Prop Tot Var"))

  expect_snapshot(print(efa_1fac), transform = scrub_num)
  expect_snapshot(print(summary(efa_1fac)), transform = scrub_num)
})

test_that("efa_fit() records rotation diagnostics for multistart rotations", {
  withr::local_seed(1)
  # A native gradient-projection rotation records the per-start diagnostics.
  efa_geo <- suppressWarnings(
    efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "geominQ")
  )
  rd <- efa_geo$settings$rotation_diagnostics
  expect_type(rd, "list")
  expect_named(rd, c("converged", "n_starts_total", "n_optimized", "n_converged",
                     "n_distinct_minima", "criterion_spread", "criterion_best"))
  # the convergence status of the solution that is actually returned, so a saved fit can be
  # audited for it after the fact rather than only through the transient warning
  expect_true(rd$converged)
  # 100 random starts plus the rational (identity) start, and every one is optimized.
  expect_equal(rd$n_starts_total, 101L)
  expect_equal(rd$n_optimized, rd$n_starts_total)
  # The distinct-optima count is taken over the converged starts only, so it is at least
  # one (the rational start converges here) and never exceeds the converged count, which
  # in turn can never exceed the number of optimized starts.
  expect_gte(rd$n_converged, 1L)
  expect_lte(rd$n_converged, rd$n_optimized)
  expect_gte(rd$n_distinct_minima, 1L)
  expect_lte(rd$n_distinct_minima, rd$n_converged)
  expect_true(is.finite(rd$criterion_best))
  expect_gte(rd$criterion_spread, 0)

  # simplimax also records diagnostics.
  efa_simp <- suppressWarnings(
    efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "simplimax",
            rotate_control = rotate_control(random_starts = 20))
  )
  rd_simp <- efa_simp$settings$rotation_diagnostics
  expect_equal(rd_simp$n_starts_total, 21L)
  expect_equal(rd_simp$n_optimized, 21L)
  expect_true(is.finite(rd_simp$criterion_best))

  # Rotations that do not use random starts carry no diagnostics.
  expect_null(efa_psych$settings$rotation_diagnostics)   # promax
  expect_null(efa_cor$settings$rotation_diagnostics)     # rotation = "none"

  # summary() surfaces the diagnostic only for the multistart rotations.
  geo_summary <- utils::capture.output(print(summary(efa_geo)))
  expect_true(any(grepl("Rotation local optima", geo_summary, fixed = TRUE)))
  expect_true(any(grepl(
    paste0(rd$n_distinct_minima, " distinct from ", rd$n_starts_total, " starts"),
    geo_summary, fixed = TRUE)))
  promax_summary <- utils::capture.output(print(summary(efa_psych)))
  expect_false(any(grepl("Rotation local optima", promax_summary, fixed = TRUE)))
})

test_that("the rotation diagnostics record the returned solution's own convergence", {
  withr::local_seed(1)
  # The returned solution is the start with the lowest criterion value, which need not be a
  # converged one: a start that stopped short of the tolerance at a lower value beats a
  # converged start at a higher one. `converged` therefore has to be carried through from
  # the winning start rather than read off the aggregate count, or such a solution would be
  # presented as converged because its rivals were. Exercised on the helper so the
  # disagreement is deterministic instead of depending on which start a seed happens to win.
  rd <- .rotation_diagnostics(all_values = c(0.5, 0.1), all_converged = c(1L, 0L),
                              randomStarts = 1, converged = FALSE)
  expect_false(rd$converged)
  expect_equal(rd$n_converged, 1L)
  expect_equal(rd$criterion_best, 0.1)

  # end to end: with a one-iteration budget no start can converge, and the object records
  # that instead of leaving it in the transient warning only
  capped <- suppressWarnings(
    efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "geominQ",
            rotate_control = rotate_control(maxit = 1))
  )
  expect_false(capped$settings$rotation_diagnostics$converged)
})

test_that("residuals.efa is a pure extractor", {
  # returns the residual matrix with no printing side effect
  expect_output(residuals(efa_psych), NA)
  expect_identical(residuals(efa_psych), efa_psych$residuals)
  expect_identical(residuals(efa_psych, "raw"), efa_psych$residuals)

  # standardized residuals need bootstrap SEs, which efa_psych does not have
  expect_error(residuals(efa_psych, "standardized"),
               class = "efa_no_standardized_residuals")

  # an unknown type is rejected
  expect_error(residuals(efa_psych, "bogus"), class = "efa_bad_choice")
})

# A near-unit first loading pins item1's uniqueness at the ML/ULS estimation
# boundary, giving a genuine improper solution with every communality still below 1.
boundary_heywood_cormat <- function() {
  L <- c(.999, .7, .6, .5)
  R <- L %*% t(L)
  diag(R) <- 1
  dimnames(R) <- list(paste0("item", seq_along(L)), paste0("item", seq_along(L)))
  R
}

test_that("Heywood cases are detected, warned, and recorded", {
  # Over-extracting the baseline model with PAF yields a Heywood case (V14).
  expect_warning(
    suppressWarnings(
      efa_fit(test_models$baseline$cormat, 6, n_obs = 500, estimator = "PAF",
              rotation = "none"),
      classes = "efa_paf_nonconvergence"
    ),
    class = "efa_heywood"
  )

  efa_hey <- suppressWarnings(efa_fit(test_models$baseline$cormat, 6, n_obs = 500,
                                      estimator = "PAF", rotation = "none"))
  expect_gt(length(efa_hey$heywood), 0)
  expect_true(all(efa_hey$h2[efa_hey$heywood] >= 1))

  # A proper solution records no Heywood cases and emits no Heywood warning.
  efa_clean <- suppressWarnings(efa_fit(test_models$baseline$cormat, 3, n_obs = 500,
                                        estimator = "ML", rotation = "none"))
  expect_length(efa_clean$heywood, 0)
  # ... and it is still a named integer vector when empty, as documented
  expect_named(efa_clean$heywood)

  # ML/ULS constrain the uniquenesses to a lower bound, so an improper solution
  # keeps the communality just below 1 and instead pins a uniqueness at that
  # bound. A near-unit first loading forces this boundary case; it must be flagged
  # for both estimators even though no communality reaches 1.
  R_bnd <- boundary_heywood_cormat()

  for (m in c("ML", "ULS")) {
    expect_warning(efa_fit(R_bnd, 1, n_obs = 200, estimator = m, rotation = "none"),
                   class = "efa_heywood")
    efa_bnd <- suppressWarnings(efa_fit(R_bnd, 1, n_obs = 200, estimator = m,
                                        rotation = "none"))
    expect_gt(length(efa_bnd$heywood), 0)
    expect_true(all(efa_bnd$h2[efa_bnd$heywood] < 1))
    # heywood is documented as a *named* integer vector: the optimiser-based
    # fitters return the uniquenesses as a one-column matrix, whose dim attribute
    # would otherwise displace the variable names when the two criteria are
    # combined, leaving the warning below with nothing to name.
    expect_named(efa_bnd$heywood, "item1")
  }

  # The same matrix with a clearly proper structure is not flagged.
  L_ok <- c(.9, .7, .6, .5)
  R_ok <- L_ok %*% t(L_ok)
  diag(R_ok) <- 1
  expect_length(suppressWarnings(efa_fit(R_ok, 1, n_obs = 200, estimator = "ML",
                                         rotation = "none"))$heywood, 0)
})

test_that("the Heywood warning names the affected variables", {
  R_bnd <- boundary_heywood_cormat()

  # ML and ULS reach the Heywood case through a uniqueness pinned at the
  # estimation boundary; the message must name the variable rather than report a
  # bare count.
  expect_snapshot({
    for (est in c("ML", "ULS")) {
      cat("--", est, "--\n")
      withCallingHandlers(
        efa_fit(R_bnd, 1, n_obs = 200, estimator = est),
        efa_heywood = function(w) cat(conditionMessage(w), "\n"),
        warning = function(w) invokeRestart("muffleWarning")
      )
    }
  })
})

test_that("print() shows the h2 and u2 of a boundary Heywood case in red", {
  # At the lower bound of the uniqueness, h2 stays below 1, so only the detector marks the row.
  fit <- suppressWarnings(efa_fit(boundary_heywood_cormat(), 1, n_obs = 200, estimator = "ML"))
  withr::local_options(cli.num_colors = 256L)
  red_on <- sub("x.*", "", cli::col_red("x"))
  out <- format(fit)

  row <- out[startsWith(cli::ansi_strip(out), paste0(names(fit$heywood), " "))]
  expect_length(row, 1L)
  expect_identical(lengths(regmatches(row, gregexpr(red_on, row, fixed = TRUE))), 2L)
})

test_that("point-estimate non-convergence is surfaced for the iterative estimators", {
  R <- test_models$baseline$cormat

  # Force the convergence code via a mock so the assertions do not depend on the
  # well-behaved baseline fits actually converging. efa_fit() must warn on a non-zero
  # code and stay silent on a zero code, for ML, ULS, and DWLS. heywood is cleared
  # so the only candidate warning is the convergence one. Each mock is scoped to its
  # own local() frame.
  for (m in c("ML", "ULS")) {
    local({
      fit <- suppressWarnings(.estimate_model(R, method = m, n_factors = 3, N = 500,
                                              start_method = "psych"))
      fit$heywood <- integer(0)
      testthat::local_mocked_bindings(.estimate_model = function(...) fit)

      fit$convergence <- 1L
      expect_warning(efa_fit(R, 3, n_obs = 500, estimator = m, rotation = "none"),
                     class = "efa_nonconvergence")

      # A zero code must not warn (the mock makes this deterministic).
      fit$convergence <- 0L
      conv_classes <- character(0)
      withCallingHandlers(
        efa_fit(R, 3, n_obs = 500, estimator = m, rotation = "none"),
        warning = function(w) {
          conv_classes <<- c(conv_classes, class(w))
          invokeRestart("muffleWarning")
        }
      )
      expect_false("efa_nonconvergence" %in% conv_classes)
    })
  }

  # DWLS needs raw ordinal data with cor_method = "poly". The mocked fitter makes
  # the real estimation irrelevant, so a minimal fit carrying only the fields efa_fit()
  # reads after the fit suffices (the polychoric matrix is still built inside efa_fit()). The
  # minimal fit has no loadings for the scaled chi-square and not the slots of a result
  # object, so those two steps are mocked too.
  local({
    xo <- DOSPERT_raw[, 1:6]
    testthat::local_mocked_bindings(
      .estimate_model = function(...) list(convergence = 1L, heywood = integer(0)),
      .scaled_test_only = function(...) NULL,
      .new_efa = function(x, ...) x
    )
    expect_warning(efa_fit(xo, 2, estimator = "DWLS", rotation = "none", cor_method = "poly"),
                   class = "efa_nonconvergence")
  })

  # PAF surfaces non-convergence through its own warning class, never the
  # optimiser-estimator one.
  paf_classes <- character(0)
  withCallingHandlers(
    efa_fit(R, 3, n_obs = 500, estimator = "PAF", rotation = "none",
            estimate_control = estimate_control(type = "none", init_comm = "smc",
                                                criterion = 1e-3, criterion_type = "sum",
                                                abs_eigen = TRUE, max_iter = 1)),
    warning = function(w) {
      paf_classes <<- c(paf_classes, class(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true("efa_paf_nonconvergence" %in% paf_classes)
  expect_false("efa_nonconvergence" %in% paf_classes)
})

test_that("the non-convergence explanation is branched on the convergence code", {
  # Code 1 is the optimiser's iteration limit; 51 and 52 come from L-BFGS-B's line
  # search and mean something different, so they must not be explained as an iteration
  # limit. Anything else falls back to the generic explanation.
  cap <- .nonconvergence_cause(1L)
  line_search <- .nonconvergence_cause(52L)
  generic <- .nonconvergence_cause(10L)

  for (msg in list(cap, line_search, generic)) {
    expect_type(msg, "character")
    expect_length(msg, 1L)
    expect_true(nzchar(msg))
  }

  # the two L-BFGS-B line-search codes share one explanation, distinct from the others
  expect_identical(.nonconvergence_cause(51L), line_search)
  expect_false(identical(cap, line_search))
  expect_false(identical(cap, generic))
  expect_false(identical(line_search, generic))

  # the branch is what the warning carries: a mocked code-52 fit must not be explained
  # with the iteration-limit text. The message is compared with its line breaks
  # collapsed, so console wrapping cannot decide the assertion.
  squash <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))

  R <- test_models$baseline$cormat
  fit <- suppressWarnings(.estimate_model(R, method = "ULS", n_factors = 3, N = 500))
  fit$heywood <- integer(0)
  fit$convergence <- 52L
  testthat::local_mocked_bindings(.estimate_model = function(...) fit)

  w <- expect_warning(efa_fit(R, 3, n_obs = 500, estimator = "ULS", rotation = "none"),
                      class = "efa_nonconvergence")
  msg <- squash(conditionMessage(w))
  expect_true(grepl(squash(line_search), msg, fixed = TRUE))
  expect_false(grepl(squash(cap), msg, fixed = TRUE))
})

test_that("the print banner reports optimiser non-convergence", {
  R <- test_models$baseline$cormat
  efa <- suppressWarnings(efa_fit(R, 3, n_obs = 500, estimator = "ML", rotation = "none"))

  # Set the code explicitly so the assertions do not depend on the fixture's actual
  # convergence. A zero code shows no banner; a non-zero code shows the generic
  # optimiser banner for ML/ULS/DWLS.
  efa$convergence <- 0L
  expect_false(any(grepl("The optimiser did not converge", format(efa), fixed = TRUE)))
  efa$convergence <- 1L
  expect_true(any(grepl("The optimiser did not converge", format(efa), fixed = TRUE)))

  # PAF keeps its iteration-specific banner.
  paf <- suppressWarnings(
    efa_fit(R, 3, n_obs = 500, estimator = "PAF", rotation = "none",
            estimate_control = estimate_control(type = "none", init_comm = "smc",
                                                criterion = 1e-3, criterion_type = "sum",
                                                abs_eigen = TRUE, max_iter = 1))
  )
  expect_true(any(grepl("Maximum number of iterations reached without convergence",
                        format(paf), fixed = TRUE)))

  # An object carrying no convergence code (e.g. one saved by an older version) still
  # shows the banner via the iteration-count fallback (iter >= max_iter).
  paf$convergence <- NULL
  expect_true(any(grepl("Maximum number of iterations reached without convergence",
                        format(paf), fixed = TRUE)))
})

test_that("coef() gives the loadings and plot() a classed error", {
  fit_obl <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "promax")
  fit_none <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "none")
  expect_identical(coef(fit_obl), unclass(fit_obl$rot_loadings))
  expect_identical(coef(fit_none), unclass(fit_none$unrot_loadings))
  expect_error(plot(fit_obl), class = "efa_plot_unsupported")
})

rm(efa_cor, efa_raw, efa_psych, efa_spss, efa_ml, efa_uls, efa_equa, efa_quart,
   efa_none, efa_fits, cormat_moderate, efa_ml_moderate)

test_that("print.efa argument validators raise classed conditions", {
  efa <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, rotation = "none")

  expect_error(print(efa, cutoff = -1), class = "efa_print_invalid_cutoff")
  expect_error(print(efa, digits = 1.5), class = "efa_print_invalid_digits")
  expect_error(print(efa, max_name_length = 0),
               class = "efa_print_invalid_max_name_length")
  expect_error(print(efa, diagnostics_top_n = -1),
               class = "efa_print_invalid_diagnostics_top_n")
  expect_error(print(efa, residual_cutoff = -1),
               class = "efa_print_invalid_residual_cutoff")
  expect_error(print(efa, residual_top_n = 0),
               class = "efa_print_invalid_residual_top_n")
  expect_error(print(efa, show_structure = NA),
               class = "efa_print_invalid_show_structure")
  expect_error(print(efa, show_loading_legend = NA),
               class = "efa_print_invalid_show_loading_legend")
  expect_error(print(efa, cross_loading_cutoff = -1),
               class = "efa_print_invalid_cross_loading_cutoff")
  expect_error(print(efa, min_primary_gap = -1),
               class = "efa_print_invalid_min_primary_gap")
  expect_error(print(efa, min_salient_per_factor = 0),
               class = "efa_print_invalid_min_salient_per_factor")
  expect_error(print(efa, max_factors_per_block = 0),
               class = "efa_print_invalid_max_factors_per_block")
  expect_error(print(efa, show_mi_diagnostics = NA),
               class = "efa_print_invalid_show_mi_diagnostics")
})



test_that("efa_fit() rotates with oblimin by default, but not a single factor", {
  R <- test_models$baseline$cormat
  fit <- efa_fit(R, n_factors = 3, n_obs = 500, seed = 1)
  expect_identical(fit$settings$rotation, "oblimin")
  expect_false(is.null(fit$Phi))

  expect_no_warning(fit_1 <- efa_fit(R, n_factors = 1, n_obs = 500))
  expect_identical(fit_1$settings$rotation, "none")
  expect_warning(efa_fit(R, n_factors = 1, n_obs = 500, rotation = "oblimin"),
                 class = "efa_single_factor")
})

test_that("PAF reports the fit indices of the ULS solution it converges to", {
  R <- test_models$baseline$cormat
  paf <- efa_fit(R, n_factors = 3, n_obs = 500, rotation = "none",
                 estimate_control = estimate_control(criterion = 1e-10, max_iter = 10000))
  uls <- efa_fit(R, n_factors = 3, n_obs = 500, estimator = "ULS", rotation = "none")
  for (nm in c("chi", "CFI", "TLI", "RMSEA", "AIC", "BIC", "ECVI")) {
    expect_equal(paf$fit_indices[[nm]], uls$fit_indices[[nm]], tolerance = 1e-4)
  }
})

test_that("pairwise deletion of missing values warns that N overstates the cases", {
  x <- GRiPS_raw[1:300, ]
  x[cbind(1:60, rep(1:6, 10))] <- NA
  expect_warning(fit <- efa_fit(x, n_factors = 1), class = "efa_pairwise_n")
  expect_equal(fit$settings$N, 300)
  expect_no_warning(efa_fit(x, n_factors = 1, use = "complete.obs"), class = "efa_pairwise_n")
  expect_no_warning(efa_fit(GRiPS_raw, n_factors = 1), class = "efa_pairwise_n")
})

test_that("efa_fit() drops the covariance of the correlations from a sandwich fit", {
  fit <- efa_fit(GRiPS_raw, n_factors = 1, estimator = "ML", se = "sandwich")
  expect_false("Gamma" %in% names(fit))
  expect_false(is.null(fit$SE))
})

test_that("the header shows a large N in fixed notation", {
  fit <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 100000, rotation = "none")
  header <- paste(cli::ansi_strip(format(fit))[1:3], collapse = " ")
  expect_match(header, "N = 100000", fixed = TRUE)
})

test_that("with a correlation matrix, the errors on se say which standard errors are possible", {
  R <- test_models$baseline$cormat
  se_error <- function(...) {
    efa_fit(R, n_factors = 3, n_obs = 500, ...)
  }
  expect_snapshot(error = TRUE, {
    se_error(estimator = "PAF", rotation = "oblimin", se = "information")
    se_error(estimator = "PAF", rotation = "oblimin", se = "sandwich")
    se_error(estimator = "ML", rotation = "promax", se = "information")
    se_error(estimator = "ML", rotation = "oblimin", se = "np-boot")
  })
  # DWLS needs raw data, whatever `se` is
  for (se in c("none", "information", "sandwich", "np-boot")) {
    expect_error(se_error(estimator = "DWLS", rotation = "oblimin", se = se),
                 class = "efa_dwls_no_acov")
  }
  # the call that the errors suggest works
  fit <- se_error(estimator = "ML", rotation = "oblimin", se = "information")
  expect_true(all(is.finite(fit$SE$rot_loadings)))
})
