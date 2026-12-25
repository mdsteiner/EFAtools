# Congeneric data with unequal item standard deviations, so that the coefficients of the raw
# and of the standardized sum differ.
raw_items <- function(n = 400, lambda = c(.8, .7, .6, .5, .6, .7),
                      sds = c(1, 2, .5, 1.5, 1, 3), seed = 21) {
  withr::with_seed(seed, {
    f <- stats::rnorm(n)
    x <- sapply(seq_along(lambda), function(i) {
      sds[i] * (lambda[i] * f + sqrt(1 - lambda[i]^2) * stats::rnorm(n))
    })
  })
  colnames(x) <- paste0("V", seq_along(lambda))
  as.data.frame(x)
}

get_coef <- function(res, coef, fac) {
  res$value[res$coefficient == coef & res$factor == fac]
}

test_that("raw data in a data frame give the coefficients of the item analysis", {
  x <- raw_items()
  res <- efa_reliability(x)
  expect_s3_class(res, "efa_reliability")
  expect_equal(res, efa_item_analysis(x)$reliability)
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))
  expect_identical(unique(res$factor), "scale")

  sc <- efa_reliability(x, scales = list(a = c("V1", "V2", "V3"), b = c("V4", "V5", "V6")))
  expect_identical(unique(sc$factor), c("a", "b"))
})

test_that("an efa_fit() solution of raw data gives the raw-score coefficients", {
  x <- raw_items()
  fit <- efa_fit(x, n_factors = 1, estimator = "ML")
  S <- stats::cov(x)
  expect_equal(fit$item_sd, apply(x, 2, stats::sd))

  res <- efa_reliability(fit)
  lam <- as.numeric(fit$unrot_loadings) * fit$item_sd
  expect_equal(get_coef(res, "omega_total", "F1"), sum(lam)^2 / sum(S))
  expect_equal(get_coef(res, "alpha", "F1"),
               6 / 5 * (1 - sum(diag(S)) / sum(S)))
  expect_identical(attr(res, "settings")$metric, "raw")

  # The standardized coefficients are those of the correlation matrix.
  std <- efa_reliability(fit, metric = "standardized")
  ref <- efa_reliability(efa_fit(stats::cor(x), n_obs = 400, n_factors = 1, estimator = "ML"))
  expect_equal(std$value, ref$value, tolerance = 1e-6)
  expect_identical(attr(std, "settings")$metric, "standardized")
  # The H index does not depend on the metric.
  expect_equal(get_coef(std, "H", "F1"), get_coef(res, "H", "F1"))
})

test_that("the raw metric weights every omega of a hierarchical solution", {
  # A general factor and three group factors of three items each.
  sds <- rep(c(1, 2, .7), 3)
  x <- withr::with_seed(5, {
    n <- 1000
    g <- stats::rnorm(n)
    s <- matrix(stats::rnorm(3 * n), n)
    sapply(1:9, function(i) {
      sds[i] * (.6 * g + .55 * s[, (i - 1) %/% 3 + 1] + sqrt(1 - .6^2 - .55^2) * stats::rnorm(n))
    })
  })
  colnames(x) <- paste0("V", 1:9)
  fit <- efa_fit(as.data.frame(x), n_factors = 3, rotation = "promax")
  sl <- efa_schmid_leiman(fit)
  expect_equal(sl$item_sd, fit$item_sd)

  res <- efa_reliability(sl)
  sds <- fit$item_sd
  S <- outer(sds, sds) * fit$orig_R
  g <- sl$sl[, "g"] * sds
  expect_equal(get_coef(res, "omega_hierarchical", "g"), sum(g)^2 / sum(S))
  grp <- sl$sl[, c("F1", "F2", "F3")] * sds
  expect_equal(get_coef(res, "omega_subscale", "g"), sum(tcrossprod(grp)) / sum(S))
  expect_equal(get_coef(res, "omega_total", "g"),
               (sum(g)^2 + sum(tcrossprod(grp))) / sum(S))
  # A group factor's omega subscale: its own loadings over the variance of its items.
  idx <- which(attr(res, "factor_map")[, "F1"])
  expect_equal(get_coef(res, "omega_subscale", "F1"),
               sum(grp[idx, "F1"])^2 / sum(S[idx, idx]))
  # ECV stays on the standardized loadings.
  std <- efa_reliability(sl, metric = "standardized")
  expect_equal(get_coef(res, "ECV", "g"), get_coef(std, "ECV", "g"))
})

test_that("efa_fit() keeps the standard deviations of the cases it correlates", {
  x <- raw_items()
  withr::with_seed(2, x[sample(nrow(x), 40), 2] <- NA)
  # Pairwise correlations have no common set of cases, so no standard deviations.
  fit_pw <- suppressWarnings(efa_fit(x, n_factors = 1))
  expect_null(fit_pw$item_sd)
  expect_equal(efa_fit(stats::na.omit(x), n_factors = 1)$item_sd,
               apply(stats::na.omit(x), 2, stats::sd))
  fit_lw <- efa_fit(x, n_factors = 1, use = "complete.obs")
  expect_equal(fit_lw$item_sd, apply(stats::na.omit(x), 2, stats::sd))
  fit_fiml <- efa_fit(x, n_factors = 1, cor_method = "fiml")
  expect_equal(fit_fiml$item_sd,
               sqrt(diag(.fiml_em_moments(as.matrix(x))$sigma)), ignore_attr = TRUE)
  expect_null(efa_fit(stats::cor(stats::na.omit(x)), n_obs = 360, n_factors = 1)$item_sd)
  expect_null(suppressWarnings(efa_fit(x, n_factors = 1, cor_method = "spearman"))$item_sd)
})

test_that("an input without standard deviations gives the standardized coefficients", {
  withr::local_seed(1)
  fit <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3)
  expect_no_message(res <- efa_reliability(fit))
  expect_identical(attr(res, "settings")$metric, "standardized")
  expect_message(res2 <- efa_reliability(fit, metric = "raw"),
                 class = "efa_reliability_metric_unavailable")
  expect_equal(res2, res)
})

test_that("a lavaan fit of raw data gives the unstandardized omega", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("semTools")
  x <- raw_items()
  m <- lavaan::cfa(paste("f =~", paste(names(x), collapse = " + ")), data = x, std.lv = TRUE)
  res <- efa_reliability(m)
  expect_identical(attr(res, "settings")$metric, "raw")
  # The lavaan route uses the model-implied variance of the sum.
  expect_equal(get_coef(res, "omega_total", "f"),
               unname(unlist(semTools::compRelSEM(m, obs.var = FALSE))), tolerance = 1e-6)
  std <- efa_reliability(m, metric = "standardized")
  expect_false(isTRUE(all.equal(get_coef(std, "omega_total", "f"),
                                get_coef(res, "omega_total", "f"))))
})

test_that("arguments that raw data do not use are reported", {
  x <- raw_items()
  expect_warning(efa_reliability(x, cormat = stats::cor(x)),
                 class = "efa_reliability_args_ignored")
  fit <- efa_fit(x, n_factors = 1)
  expect_warning(efa_reliability(fit, scales = list(a = c("V1", "V2"))),
                 class = "efa_reliability_args_ignored")
  # a fitted solution does not have the cases that the bootstrap needs
  expect_warning(res <- efa_reliability(fit, b_boot = 10),
                 class = "efa_reliability_args_ignored")
  expect_null(res$ci_lower)
})

test_that("a coefficient that a scale does not define is reported for that scale", {
  x <- raw_items()
  expect_message(
    res <- suppressMessages(
      efa_reliability(x, scales = list(a = c("V1", "V2"), b = c("V3", "V4", "V5")),
                      coefficients = "omega_total"),
      classes = "efa_reliability_two_items"),
    class = "efa_reliability_coef_undefined")
  expect_identical(res$factor, "b")
})

test_that("raw data in a matrix or a correlation data frame are refused", {
  x <- raw_items()
  expect_error(efa_reliability(as.matrix(x)), class = "efa_reliability_raw_matrix")
  binary <- matrix(rep(0:1, 200), 100, 4)
  expect_error(efa_reliability(binary), class = "efa_reliability_raw_matrix")
  # also with no more cases than items (square or wide)
  expect_error(efa_reliability(as.matrix(GRiPS_raw)[1:5, ]),
               class = "efa_reliability_raw_matrix")
  expect_error(efa_reliability(as.matrix(GRiPS_raw)[1:8, ]),
               class = "efa_reliability_raw_matrix")
  # a square correlation matrix is still named as such, not taken for raw data
  expect_error(efa_reliability(diag(4)), class = "efa_reliability_cormat_as_model")
  # an infinite value is named, not taken for a constant item
  x_inf <- x
  x_inf[3, 2] <- Inf
  expect_error(efa_reliability(x_inf), class = "efa_cor_uncomputable")
  expect_error(efa_item_analysis(x_inf), class = "efa_cor_uncomputable")
  expect_error(efa_reliability(data.frame(F1 = c(.7, .6, .5, .55), F2 = c(.1, .2, .3, .05))),
               class = "efa_reliability_not_raw")
  expect_error(efa_reliability(as.data.frame(stats::cor(x))),
               class = "efa_reliability_not_raw")
})
