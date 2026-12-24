test_that("efa_retention plot methods return ggplot objects", {
  withr::local_seed(1)
  skip_if_not_slow()
  ekc <- efa_ekc(test_models$baseline$cormat, n_obs = 500)
  p_ekc <- plot(ekc)
  expect_s3_class(p_ekc, "ggplot")
  expect_equal(ekc$results[[1]]$plot_type, "eigen")

  hull <- efa_hull(test_models$baseline$cormat, n_obs = 500, estimator = "ML",
                   gof = c("CAF", "CFI", "RMSEA"), eigen_type = "SMC", decision_rule = "means")
  p_hull <- plot(hull)
  expect_s3_class(p_hull, "ggplot")
  expect_equal(hull$results[[1]]$plot_type, "hull")

  kgc <- efa_kgc(test_models$baseline$cormat, eigen_type = c("PCA", "SMC", "EFA"))
  p_kgc <- plot(kgc)
  expect_s3_class(p_kgc, "ggplot")
  expect_equal(.retention_record(kgc, "PCA")$plot_type, "eigen")

  # CD is stochastic, so only smoke-test that the plot builds with its custom
  # y-axis label (no vdiffr baseline)
  set.seed(123)
  cd <- efa_cd(GRiPS_raw, n_pop = 1000, n_samples = 100)
  p_cd <- plot(cd)
  expect_s3_class(p_cd, "ggplot")
  expect_equal(.retention_record(cd, "CD")$y_label, "RMSE eigenvalues")

  scree <- efa_scree(test_models$baseline$cormat, eigen_type = c("PCA", "SMC", "EFA"))
  p_scree <- plot(scree)
  expect_s3_class(p_scree, "ggplot")

  # PARALLEL: smoke-test only (no vdiffr baseline) because the simulated
  # reference lines vary with the RNG state and the future plan's chunking,
  # so an SVG baseline would not be portable
  pa <- efa_parallel(test_models$baseline$cormat, n_obs = 500, eigen_type = c("PCA", "SMC"))
  p_pa <- plot(pa)
  expect_s3_class(p_pa, "ggplot")

  # no real data: the plot shows only the dashed reference series
  pa_nodat <- efa_parallel(n_obs = 20, n_vars = 5, eigen_type = "PCA")
  expect_s3_class(plot(pa_nodat), "ggplot")
})

test_that("plot-less criteria return NULL with a message", {
  for (obj in list(efa_map(test_models$baseline$cormat),
                   efa_smt(test_models$baseline$cormat, n_obs = 500))) {
    expect_message(p <- plot(obj), class = "efa_no_plot")
    expect_null(p)
  }
})

test_that("NEST plots its empirical eigenvalues against the reference series", {
  # few simulated datasets: the plot only needs a well-formed record
  set.seed(42)
  nest <- efa_nest(test_models$baseline$cormat, n_obs = 500, n_datasets = 50)

  expect_s3_class(plot(nest), "ggplot")

  rec <- .retention_record(nest, "NEST")
  expect_equal(rec$plot_type, "eigen")
  # the shared eigenvalue plotter binds the series into one data frame, so the
  # reference has to be as long as the empirical eigenvalues
  expect_length(rec$reference, length(rec$y))
  # the retained solution is marked, as in the other eigenvalue plots (the record
  # carries no highlight when nothing is retained, so pin that there is one)
  expect_gte(nest$n_factors[["NEST"]], 1)
  expect_equal(rec$highlight, nest$n_factors[["NEST"]])
})

test_that("eigen plots label the factors without overlap and name the percentile", {
  eigen_plot <- function(p, panels, percent = 95) {
    refs <- stats::setNames(list(rep(1, p), rep(1.1, p)), c("Means", paste(percent, "Percentile")))
    rec <- function(id) list(name = id, label = id, n_factors = 1, plot_type = "eigen",
                             x = seq_len(p), y = p:1 / 2, references = refs, highlight = 1)
    plot(.new_efa_retention("PARALLEL", results = lapply(LETTERS[seq_len(panels)], rec),
                            settings = list()))
  }
  breaks <- function(...) eigen_plot(...)$scales$get_scales("x")$breaks
  expect_equal(breaks(20, 1), 1:20)
  expect_equal(breaks(6, 3), 1:6)
  # only existing factors get a label
  expect_equal(breaks(30, 1), seq(5, 30, 5))
  expect_equal(breaks(18, 3), c(5, 10, 15))

  series <- function(percent) {
    levels(ggplot2::ggplot_build(eigen_plot(6, 1, percent))$plot$layers[[4]]$data$series)
  }
  expect_identical(series(95), c("Means", "95th percentile"))
  expect_identical(series(97.5), c("Means", "97.5th percentile"))
  expect_identical(.percentile_label(paste(c(1, 11, 12, 13, 91, 92, 93, 100), "Percentile")),
                   paste(c("1st", "11th", "12th", "13th", "91st", "92nd", "93rd", "100th"),
                         "percentile"))
})

test_that("eigen plot of an empty record returns NULL with a message", {
  # e.g. CD on a tiny dataset that suggests 0 factors -> empty x/y record
  obj <- .new_efa_retention(
    "CD",
    results = list(list(name = "CD", label = "Suggested number of factors",
                        n_factors = 0, plot_type = "eigen",
                        x = integer(0), y = numeric(0))),
    settings = list()
  )
  expect_message(p <- plot(obj), class = "efa_no_plot")
  expect_null(p)
})

test_that("hull plot with no solution on the hull returns NULL with a message", {
  obj <- .new_efa_retention(
    "HULL",
    results = list(list(name = "CAF", label = "CAF", n_factors = NA, plot_type = "hull",
                        x = 1:2, y = c(.1, .2), on_hull = c(FALSE, FALSE))),
    settings = list()
  )
  expect_message(p <- plot(obj), class = "efa_no_plot")
  expect_null(p)
})

test_that("efa_retain reports when none of its criteria has a plot", {
  # plot.efa_retain() drops the per-criterion NULLs; with MAP and SMT the only
  # criteria run, nothing is left to return.
  nf <- efa_retain(test_models$baseline$cormat, n_obs = 500, suitability = FALSE,
                   criteria = c("MAP", "SMT"))
  expect_message(p <- plot(nf), class = "efa_no_plot")
  expect_null(p)
})

test_that("EKC eigen plot is visually stable", {
  skip_if_not_installed("vdiffr")

  ekc <- efa_ekc(test_models$baseline$cormat, n_obs = 500)
  vdiffr::expect_doppelganger("EKC eigen plot", plot(ekc))
})

test_that("HULL hull plot is visually stable", {
  withr::local_seed(1)
  skip_if_not_installed("vdiffr")

  hull <- efa_hull(test_models$baseline$cormat, n_obs = 500, estimator = "ML",
                   gof = c("CAF", "CFI", "RMSEA"), eigen_type = "SMC", decision_rule = "means")
  vdiffr::expect_doppelganger("HULL hull plot", plot(hull))
})

test_that("KGC eigen plot is visually stable", {
  skip_if_not_installed("vdiffr")

  kgc <- efa_kgc(test_models$baseline$cormat, eigen_type = c("PCA", "SMC", "EFA"))
  vdiffr::expect_doppelganger("KGC eigen plot", plot(kgc))
})

test_that("SCREE eigen plot is visually stable", {
  skip_if_not_installed("vdiffr")

  scree <- efa_scree(test_models$baseline$cormat, eigen_type = c("PCA", "SMC", "EFA"))
  vdiffr::expect_doppelganger("SCREE eigen plot", plot(scree))
})

test_that("plot.efa_retain's deterministic members are visually stable", {
  skip_if_not_installed("vdiffr")

  # plot.efa_retain() dispatches one plot per plottable criterion that was run. Only the
  # deterministic ones carry a baseline: CD, PARALLEL, and NEST simulate, so their
  # reference series depend on the RNG state and no SVG baseline would be portable.
  nf <- efa_retain(test_models$baseline$cormat, n_obs = 500, suitability = FALSE,
                   criteria = c("EKC", "KGC", "SCREE"), eigen_type_other = "PCA")
  p <- plot(nf)

  expect_named(p, c("EKC", "KGC", "SCREE"))
  for (id in names(p)) {
    vdiffr::expect_doppelganger(paste("efa_retain", id, "plot"), p[[id]])
  }
})
