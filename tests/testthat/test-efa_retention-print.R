# Captured-output baselines for the print methods. test_that() makes the text plain
# (no ANSI colour) and fixes the width. Only methods whose printed output is integer
# factor counts or fixed text are snapshotted; computed decimals (e.g. KMO, Bartlett's
# chi-square) are omitted or masked with scrub_num(), since those digits can drift across
# BLAS and platforms and would make the baselines flaky.
#
# Only the criteria that simulate -- PARALLEL, NEST and HULL -- carry
# skip_if_not_slow(). They cost about an order of magnitude more than all the
# deterministic blocks together, which is what the gate is for. The rest run by
# default: gating a block that costs a tenth of a second only hides a baseline
# from the runs that would catch it drifting. Gate a new block here only if it
# simulates or otherwise joins the expensive group.

test_that("print.efa_retention output is stable for SMT", {
  smt <- efa_smt(test_models$baseline$cormat, n_obs = 500)
  expect_snapshot(print(smt))

  # Identity matrix: zero-factor solution.
  smt_id <- efa_smt(diag(5), n_obs = 500)
  expect_snapshot(print(smt_id))
})

test_that("print.efa_retention output is stable for SCREE", {
  scree <- efa_scree(test_models$baseline$cormat, eigen_type = c("PCA", "SMC", "EFA"))
  expect_snapshot(print(scree))

  scree_smc <- efa_scree(test_models$baseline$cormat, eigen_type = "SMC")
  expect_snapshot(print(scree_smc))
})

test_that("print.efa_retention output is stable for CD", {
  # CD is stochastic; seed and use a small simulation for a stable, fast snapshot
  set.seed(123)
  cd <- efa_cd(GRiPS_raw, n_pop = 1000, n_samples = 100)
  expect_snapshot(print(cd))
})

test_that("print.efa_retention output is stable for PARALLEL", {
  skip_if_not_slow()

  # seed the simulated eigenvalues so the printed suggestion cannot drift
  set.seed(123)
  pa <- efa_parallel(test_models$baseline$cormat, n_obs = 500, eigen_type = "PCA")
  expect_snapshot(print(pa))

  # without real data there is no numeric suggestion (visual output only)
  pa_nodat <- efa_parallel(n_obs = 20, n_vars = 5, eigen_type = c("PCA", "SMC", "EFA"))
  expect_snapshot(print(pa_nodat))
})

test_that("print.efa_retention output is stable for KGC", {
  kgc <- efa_kgc(test_models$baseline$cormat, eigen_type = c("PCA", "SMC", "EFA"))
  expect_snapshot(print(kgc))

  kgc_smc <- efa_kgc(test_models$baseline$cormat, eigen_type = "SMC")
  expect_snapshot(print(kgc_smc))
})

test_that("print.efa_retention output is stable for NEST", {
  withr::local_seed(1)
  skip_if_not_slow()

  nest <- efa_nest(test_models$baseline$cormat, n_obs = 500)
  expect_snapshot(print(nest))
})

test_that("print.efa_retention output is stable for EKC", {
  ekc <- efa_ekc(test_models$baseline$cormat, n_obs = 500)
  expect_snapshot(print(ekc))
})

test_that("print.efa_retention output is stable for HULL", {
  withr::local_seed(1)
  skip_if_not_slow()

  hull <- efa_hull(test_models$baseline$cormat, n_obs = 500, estimator = "ML",
                   gof = c("CAF", "CFI", "RMSEA"), eigen_type = "SMC", decision_rule = "means")
  expect_snapshot(print(hull))

  hull_paf <- suppressMessages(efa_hull(test_models$baseline$cormat, n_obs = 500,
                                        estimator = "PAF", gof = c("CAF", "CFI", "RMSEA"),
                                        eigen_type = "SMC", decision_rule = "means"))
  expect_snapshot(print(hull_paf))
})

test_that("print.efa_retention output is stable for MAP", {
  map <- efa_map(test_models$baseline$cormat)
  expect_snapshot(print(map))
})

test_that("print.efa_retain output is stable", {
  # deterministic criteria only (no simulations); suitability = FALSE keeps
  # BLAS-sensitive decimals (chi-square, KMO) out of the snapshot
  nf <- efa_retain(test_models$baseline$cormat, n_obs = 500, suitability = FALSE,
                   criteria = c("EKC", "KGC", "MAP", "SMT"),
                   eigen_type_other = c("PCA", "SMC"))
  expect_snapshot(print(nf))
})

test_that("print.efa_retain reports sampling adequacy and sphericity", {
  # the same lines as efa_screen(); scrub_num masks the KMO and chi-square decimals,
  # which can drift across BLAS implementations
  nf <- efa_retain(test_models$baseline$cormat, n_obs = 500, criteria = c("EKC", "MAP"))
  expect_snapshot(print(nf), transform = scrub_num)

  # without N, Bartlett's test is not computed
  nf_no_n <- efa_retain(test_models$baseline$cormat, criteria = "MAP")
  expect_snapshot(print(nf_no_n), transform = scrub_num)

  # with polychoric correlations, Bartlett's test uses the Pearson correlations
  expect_warning(
    nf_poly <- efa_retain(GRiPS_raw, cor_method = "poly", criteria = c("EKC", "MAP")),
    class = "efa_poly_reference")
  expect_snapshot(print(nf_poly), transform = scrub_num)
})

test_that("every print method is exactly cat(format(x), sep = \"\\n\")", {
  skip_on_cran()

  cm <- test_models$baseline$cormat
  fit <- efa_fit(cm, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax")
  fit_ml <- efa_fit(cm, n_factors = 3, n_obs = 500, estimator = "ML", rotation = "promax")
  sl <- efa_schmid_leiman(fit, estimator = "PAF")
  # correlation-matrix input, so efa_scores() notes that it returns weights only
  scores <- suppressMessages(efa_scores(cm, f = fit))

  # One object per printable class whose fixture is cheap to build. The three that are
  # not - efa_average, efa_group, and efa_mi - assert the same identity alongside their
  # own fixtures. The two loading tables print a trailing blank line for console spacing,
  # which is the only documented departure from the rule.
  fixtures <- list(
    efa                  = fit,
    summary.efa          = summary(fit),
    efa_loadings         = fit$rot_loadings,
    efa_sl_loadings      = sl$sl,
    efa_schmid_leiman    = sl,
    OMEGA                = OMEGA(sl, type = "EFAtools",
                                 factor_corres = sl$sl[, c("F1", "F2", "F3")] >= .2),
    efa_reliability      = efa_reliability(fit),
    efa_scores           = scores,
    summary.efa_scores   = summary(scores),
    efa_compare          = efa_compare(fit$unrot_loadings, fit_ml$unrot_loadings),
    efa_retention        = efa_ekc(cm, n_obs = 500),
    efa_retain           = efa_retain(cm, n_obs = 500, suitability = FALSE,
                                      criteria = c("EKC", "KGC")),
    efa_screen           = efa_screen(cm, n_obs = 500),
    efa_kmo              = efa_kmo(cm),
    efa_bartlett         = efa_bartlett(cm, n_obs = 500),
    efa_power            = efa_power(df = 100, n_obs = 200),
    efa_simulated        = efa_simulate(n_obs = 100, lambda = population_models$loadings$baseline,
                                        seed = 42),
    efa_estimate_control = estimate_control(type = "SPSS"),
    efa_rotate_control   = rotate_control(type = "SPSS")
  )
  # trailing blank line, see above
  spacer <- c("efa_loadings", "efa_sl_loadings")

  for (nm in names(fixtures)) {
    obj <- fixtures[[nm]]
    expected <- format(obj)
    if (nm %in% spacer) expected <- c(expected, "")
    expect_identical(utils::capture.output(print(obj)), expected, info = nm)
  }
})

test_that("print.efa_retain shows the notes of the criteria", {
  nf <- efa_retain(test_models$baseline$cormat, n_obs = 500, suitability = FALSE,
                   criteria = "PARALLEL", n_datasets = 5)
  expect_length(nf$outputs$PARALLEL$note, 1L)
  expect_match(gsub("\\s+", " ", paste(format(nf), collapse = " ")),
               nf$outputs$PARALLEL$note, fixed = TRUE)
})

test_that("print.efa_retain summarises the criteria's suggestions", {
  # A cheap deterministic set whose criteria disagree, pinning the summary line under
  # the section rule. The modal value is counted one vote per criterion: the empirical
  # Kaiser criterion and the Kaiser-Guttman criterion both suggest 3, while the
  # internally tied minimum average partial (1 and 3) is undecided and casts no vote
  # rather than casting two.
  nf <- efa_retain(test_models$baseline$cormat, n_obs = 500, suitability = FALSE,
                   criteria = c("EKC", "KGC", "MAP"), eigen_type_other = "PCA")
  expect_snapshot(print(nf))
})
