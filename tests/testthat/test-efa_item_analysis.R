# Congeneric one-factor data with unequal item standard deviations, so that the coefficients of
# the raw and of the standardized sum differ. `flip` reverses the sign of some loadings.
ia_data <- function(n = 400, lambda = c(.8, .7, .6, .5, .6), sds = c(1, 2, .5, 1.5, 1),
                    flip = integer(0), seed = 11) {
  withr::with_seed(seed, {
    f <- stats::rnorm(n)
    lambda[flip] <- -lambda[flip]
    x <- sapply(seq_along(lambda), function(i) {
      3 + sds[i] * (lambda[i] * f + sqrt(1 - lambda[i]^2) * stats::rnorm(n))
    })
  })
  colnames(x) <- paste0("i", seq_along(lambda))
  as.data.frame(x)
}

# Set a share of the values missing at random positions.
ia_holes <- function(x, share = .1, seed = 12) {
  withr::with_seed(seed, {
    m <- as.matrix(x)
    m[sample(length(m), round(share * length(m)))] <- NA
  })
  as.data.frame(m)
}

ia_alpha <- function(S) {
  k <- ncol(S)
  k / (k - 1) * (1 - sum(diag(S)) / sum(S))
}

test_that("omega and alpha describe the sum of the raw scores", {
  x <- ia_data()
  ia <- efa_item_analysis(x)
  S <- stats::cov(x)
  fit <- efa_fit(x, n_factors = 1, estimator = "ML")
  lam <- as.numeric(fit$unrot_loadings) * sqrt(diag(S))
  get <- function(coef) ia$reliability$value[ia$reliability$coefficient == coef]

  expect_equal(get("omega_total"), sum(lam)^2 / sum(S))
  expect_equal(get("alpha"), ia_alpha(S))
  expect_equal(ia$scales$alpha_standardized, ia_alpha(stats::cor(x)))
  expect_identical(attr(ia$reliability, "settings")$metric, "raw")
  expect_identical(ia$scales$missing, "none")
  expect_identical(ia$scales$n, 400)
})

test_that("the item statistics follow their definitions", {
  x <- ia_data()
  ia <- efa_item_analysis(x)
  it <- ia$items
  S <- stats::cov(x)
  lam <- as.numeric(efa_fit(x, n_factors = 1, estimator = "ML")$unrot_loadings)

  expect_equal(it$mean, unname(colMeans(x)))
  expect_equal(it$sd, unname(apply(x, 2, stats::sd)))
  expect_equal(it$loading, lam)
  for (i in seq_len(ncol(x))) {
    expect_equal(it$item_rest[i], stats::cor(x[[i]], rowSums(x[-i])))
    # Raykov (2007, Eq. 15): the loadings of the whole scale, without a refit.
    lam_raw <- lam * sqrt(diag(S))
    expect_equal(it$omega_if_deleted[i], sum(lam_raw[-i])^2 / sum(S[-i, -i]))
    expect_equal(it$alpha_if_deleted[i], ia_alpha(S[-i, -i]))
  }
  expect_false(any(it$opposite))
})

test_that("the coefficients and item statistics match psych", {
  skip_on_cran()
  skip_if_not_installed("psych")
  x <- ia_data()
  ia <- efa_item_analysis(x)
  ps <- suppressMessages(psych::alpha(x))
  # Closed forms of the same covariance matrix: equal up to rounding.
  expect_equal(ia$reliability$value[ia$reliability$coefficient == "alpha"],
               ps$total$raw_alpha, tolerance = 1e-10)
  expect_equal(ia$scales$alpha_standardized, ps$total$std.alpha, tolerance = 1e-10)
  expect_equal(ia$items$item_rest, unname(ps$item.stats$r.drop), tolerance = 1e-10)
  expect_equal(ia$items$alpha_if_deleted, unname(ps$alpha.drop$raw_alpha),
               tolerance = 1e-10)
})

test_that("omega matches semTools for complete data and for FIML", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("semTools")

  omega_sem <- function(x, ...) {
    m <- lavaan::cfa(paste("f =~", paste(names(x), collapse = " + ")), data = x,
                     std.lv = TRUE, ...)
    unname(unlist(semTools::compRelSEM(m)))
  }
  get <- function(ia) ia$reliability$value[ia$reliability$coefficient == "omega_total"]

  # One-factor ML does not depend on the scale, so the two fits differ only by the
  # tolerance of the optimizers.
  x <- ia_data()
  expect_equal(get(efa_item_analysis(x)), omega_sem(x), tolerance = 1e-5)

  # Two-stage FIML: lavaan also fits the model to the EM moments (direct FIML differs).
  xm <- ia_holes(ia_data())
  expect_equal(get(efa_item_analysis(xm)), omega_sem(xm, missing = "two.stage"),
               tolerance = 1e-5)
})

test_that("a reverse-keyed item is flagged", {
  x <- ia_data(flip = 2)
  expect_warning(ia <- efa_item_analysis(x), class = "efa_reliability_mixed_keying")
  expect_identical(ia$items$opposite, c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_lt(ia$items$loading[2], 0)

  x[["i2"]] <- 6 - x[["i2"]]
  expect_no_warning(ia <- efa_item_analysis(x))
  expect_false(any(ia$items$opposite))

  # A loading near zero (above -.10) is no evidence of a reverse-keyed item.
  x <- ia_data(lambda = c(.8, .7, .6, .5, -.05), seed = 8)
  expect_no_warning(ia <- efa_item_analysis(x))
  expect_gt(ia$items$loading[5], -.10)
  expect_lt(ia$items$loading[5], 0)
  expect_false(any(ia$items$opposite))

  # Small negative loadings that cancel the positive ones: the warning names no item. The
  # data have exactly this one-factor correlation matrix.
  lam <- c(.45, .45, .45, -.09, -.09, -.09, -.09)
  sig <- tcrossprod(lam)
  diag(sig) <- 1
  z <- withr::with_seed(6, scale(matrix(stats::rnorm(300 * 7), 300)))
  z <- as.data.frame(z %*% solve(chol(stats::cor(z))) %*% chol(sig))
  expect_warning(ia <- efa_item_analysis(z), class = "efa_reliability_mixed_keying")
  expect_false(any(ia$items$opposite))

  # Two items: the same limit for their correlation (exactly -.05 here).
  withr::local_seed(4)
  a <- as.numeric(scale(stats::rnorm(200)))
  b <- as.numeric(scale(stats::residuals(stats::lm(stats::rnorm(200) ~ a))))
  two <- data.frame(a = a, b = -.05 * a + sqrt(1 - .05^2) * b)
  expect_no_warning(ia <- efa_item_analysis(two))
  expect_false(any(ia$items$opposite))
})

test_that("three items with missing values give no warning", {
  x <- ia_holes(ia_data()[1:3])
  # The EM runs once per scale: the moments come from the FIML fit.
  n_em <- 0L
  em_fun <- .fiml_em_moments
  local_mocked_bindings(.fiml_em_moments = function(...) {
    n_em <<- n_em + 1L
    em_fun(...)
  })
  expect_no_warning(ia <- efa_item_analysis(x))
  expect_identical(n_em, 1L)
  expect_identical(ia$scales$missing, "fiml")
  expect_identical(ia$scales$n_complete, as.numeric(sum(stats::complete.cases(x))))
  expect_equal(ia$items$missing, unname(colMeans(is.na(x))))
  # The FIML moments: EM means and the covariance matrix rescaled to the divisor n - 1.
  em <- .fiml_em_moments(as.matrix(x))
  expect_equal(ia$items$mean, unname(em$mu))
  expect_equal(ia$items$sd, unname(sqrt(diag(em$sigma) * em$n / (em$n - 1))))
})

test_that("listwise deletion uses the complete cases only", {
  x <- ia_holes(ia_data())
  ia <- efa_item_analysis(x, missing = "listwise")
  cc <- x[stats::complete.cases(x), ]
  ref <- efa_item_analysis(cc)
  expect_identical(ia$scales$missing, "listwise")
  expect_identical(ia$scales$n, as.numeric(nrow(cc)))
  expect_equal(ia$reliability$value, ref$reliability$value)
  expect_equal(ia$items$item_rest, ref$items$item_rest)
  expect_identical(ia$items$n, rep(as.numeric(nrow(cc)), 5))
})

test_that("a scale of two items gives alpha only", {
  x <- ia_data()[1:2]
  # The printout states this, so only efa_reliability() gives the message.
  expect_no_message(ia <- efa_item_analysis(x))
  expect_message(efa_reliability(x), class = "efa_reliability_two_items")
  expect_identical(ia$reliability$coefficient, "alpha")
  expect_equal(ia$reliability$value, ia_alpha(stats::cov(x)))
  expect_null(ia$fit$scale)
  expect_true(all(is.na(ia$items$loading)))
  expect_equal(ia$items$item_rest, rep(stats::cor(x)[1, 2], 2))

  # Standardized, alpha of two items is the Spearman-Brown coefficient.
  r <- stats::cor(x)[1, 2]
  res <- suppressMessages(efa_reliability(x, metric = "standardized"))
  expect_equal(res$value, 2 * r / (1 + r))

  x[[2]] <- -x[[2]]
  expect_warning(suppressMessages(ia <- efa_item_analysis(x)),
                 class = "efa_reliability_mixed_keying")
  expect_true(all(ia$items$opposite))
})

test_that("several scales are analysed separately", {
  x <- ia_data()
  ia <- efa_item_analysis(x, scales = list(a = c("i1", "i2", "i3"), b = c("i3", "i4", "i5")))
  expect_identical(ia$scales$scale, c("a", "b"))
  expect_identical(ia$items$scale, rep(c("a", "b"), each = 3))
  expect_identical(ia$items$item, c("i1", "i2", "i3", "i3", "i4", "i5"))
  single <- efa_item_analysis(x[c("i3", "i4", "i5")])
  expect_equal(ia$reliability$value[ia$reliability$factor == "b"],
               single$reliability$value)
  # The rows are ordered by coefficient, then by scale.
  expect_identical(ia$reliability$factor, rep(c("a", "b"), 3))

  unnamed <- efa_item_analysis(x, scales = list(c("i1", "i2", "i3"), c("i4", "i5", "i1")))
  expect_identical(unnamed$scales$scale, c("scale1", "scale2"))
})

test_that("invalid input is refused with a classed error", {
  x <- ia_data()
  expect_error(efa_item_analysis(x, scales = list(a = c("i1", "nope"))),
               class = "efa_reliability_bad_scales")
  expect_error(efa_item_analysis(x, scales = list(a = c("i1", "i1", "i2"))),
               class = "efa_reliability_bad_scales")
  expect_error(efa_item_analysis(x, scales = list(a = c("i1", "i2"), a = c("i3", "i4"))),
               class = "efa_reliability_bad_scales")
  expect_error(efa_item_analysis(x, scales = list(a = "i1")),
               class = "efa_reliability_few_items")
  expect_error(efa_item_analysis(x, scales = 1:3), class = "efa_reliability_bad_scales")

  y <- x
  y$i1 <- as.character(y$i1)
  expect_error(efa_item_analysis(y), class = "efa_reliability_raw_not_numeric")
  y <- x
  y$i1 <- 3
  expect_error(efa_item_analysis(y), class = "efa_reliability_constant_item")

  expect_error(efa_item_analysis(stats::cor(x)), class = "efa_reliability_not_raw")
  expect_error(efa_item_analysis(stats::cov(x)), class = "efa_reliability_not_raw")
  loadings <- data.frame(F1 = c(.7, .6, -.5, .55), F2 = c(.1, -.2, .3, .05))
  expect_error(efa_item_analysis(loadings), class = "efa_reliability_not_raw")

  expect_error(efa_item_analysis(x[1:4, ]), class = "efa_reliability_too_few_cases")
})

test_that("a failed one-factor fit names the scale", {
  x <- ia_data()
  x$i3 <- x$i1
  cnd <- expect_error(efa_item_analysis(x), class = "efa_reliability_scale_fit")
  expect_s3_class(cnd$parent, "efa_cor_singular")
  expect_error(efa_reliability(x), class = "efa_reliability_scale_fit")
})

test_that("an identifier column gives a warning", {
  x <- ia_data()
  x$id <- seq_len(nrow(x))
  expect_warning(efa_item_analysis(x), class = "efa_reliability_id_column")
})

test_that("cases without any value of a scale are not used for it", {
  x <- ia_data()
  x[1:20, ] <- NA
  x[21:40, 1] <- NA
  ia <- efa_item_analysis(x)
  expect_identical(ia$scales$n, 380)
  expect_equal(ia$items$missing[1], 20 / 380)
})

test_that("an item that is constant in the complete cases is refused with listwise deletion", {
  x <- ia_data()[1:3]
  x$i3 <- 2
  x$i3[1:5] <- c(1, 3, 1, 3, 1)
  x$i1[1:5] <- NA
  expect_error(efa_item_analysis(x, missing = "listwise"),
               class = "efa_reliability_constant_item")
})

test_that("a factor solution gives the scales by the largest loadings", {
  dospert <- DOSPERT_raw[1:600, 1:12]
  fit <- efa_fit(dospert, n_factors = 2, rotation = "promax")
  L <- unclass(fit$rot_loadings)
  primary <- apply(abs(L), 1, which.max)
  by_hand <- stats::setNames(lapply(1:2, function(j) rownames(L)[primary == j]),
                             colnames(L))

  ia <- efa_item_analysis(fit, dospert)
  expect_identical(ia$scales$scale, colnames(L))
  expect_equal(ia, efa_item_analysis(dospert, scales = by_hand))

  one <- efa_fit(dospert[1:6], n_factors = 1)
  expect_identical(efa_item_analysis(one, dospert)$scales$scale, "F1")
})

test_that("a factor solution needs the data and a usable structure", {
  withr::local_seed(1)
  dospert <- DOSPERT_raw[1:600, 1:12]
  fit <- efa_fit(dospert, n_factors = 2)
  expect_error(efa_item_analysis(fit), class = "efa_reliability_missing_data")
  expect_error(efa_item_analysis(fit, dospert[1:6]), class = "efa_reliability_bad_scales")
  expect_warning(efa_item_analysis(fit, dospert, scales = list(a = c("ethR_1", "ethR_2"))),
                 class = "efa_reliability_args_ignored")
  # A second argument with raw data in `x` is a misplaced argument.
  expect_error(efa_item_analysis(dospert[1:6], dospert),
               class = "efa_reliability_misplaced_data")
  expect_error(efa_item_analysis(dospert, list(e = paste0("ethR_", 1:6))),
               class = "efa_reliability_misplaced_data")
  expect_error(efa_item_analysis(dospert, fit), class = "efa_reliability_misplaced_data")
  expect_error(efa_item_analysis(list(a = 1:3)), class = "efa_reliability_invalid_input")
  # Raw data in a matrix with column names work as well.
  expect_equal(efa_item_analysis(fit, as.matrix(dospert))$reliability,
               efa_item_analysis(fit, dospert)$reliability)

  unrot <- efa_fit(dospert, n_factors = 2, rotation = "none")
  expect_error(efa_item_analysis(unrot, dospert), class = "efa_reliability_not_rotated")
  bif <- suppressWarnings(efa_fit(dospert, n_factors = 3, rotation = "bifactorT"))
  expect_error(efa_item_analysis(bif, dospert), class = "efa_reliability_bifactor_scales")
})

test_that("an efa_mi() solution gives the scales by its pooled loadings", {
  dospert <- DOSPERT_raw[1:600, 1:12]
  mi <- efa_mi(list(dospert, dospert[600:1, ]), n_factors = 2, rotation = "promax")
  L <- unclass(mi$rot_loadings)
  primary <- apply(abs(L), 1, which.max)
  by_hand <- stats::setNames(lapply(1:2, function(j) rownames(L)[primary == j]),
                             colnames(L))
  expect_equal(efa_item_analysis(mi, dospert),
               efa_item_analysis(dospert, scales = by_hand))
})

test_that("a factor with fewer than two items is refused", {
  L <- matrix(c(.7, .6, .7, .1, .1, .1, .1, .6), 4, 2,
              dimnames = list(c("a", "b", "c", "d"), c("F1", "F2")))
  fit <- structure(list(unrot_loadings = L, rot_loadings = L,
                        settings = list(rotation = "promax")), class = c("efa", "EFA"))
  expect_error(.rel_scales_from_fit(fit), class = "efa_reliability_few_items")
})

test_that("logical items are accepted", {
  withr::local_seed(3)
  f <- stats::rnorm(300)
  x <- as.data.frame(sapply(c(.8, .7, .6, .7), function(l) l * f + stats::rnorm(300) > 0))
  ia <- efa_item_analysis(x)
  expect_equal(ia$reliability$value[ia$reliability$coefficient == "alpha"],
               ia_alpha(stats::cov(x * 1)))
})

# The logit interval of the coefficient `est` from its bootstrap values.
ia_logit <- function(est, reps, ci = .95) {
  z <- stats::qnorm(1 - (1 - ci) / 2)
  stats::plogis(stats::qlogis(est) + c(-1, 1) * z * stats::sd(stats::qlogis(reps)))
}

test_that("the bootstrap intervals follow from refits of the resamples", {
  skip_on_cran()
  complete <- ia_data(n = 150)
  holes <- ia_holes(complete)
  scales <- list(a = c("i1", "i2", "i3", "i4"), b = c("i4", "i5"))
  settings <- list(
    list(x = complete, missing = "fiml", variance = "correlation", metric = "raw"),
    list(x = complete, missing = "fiml", variance = "sums_load", metric = "standardized"),
    list(x = holes, missing = "fiml", variance = "sums_load", metric = "raw"),
    list(x = holes, missing = "listwise", variance = "correlation", metric = "standardized"))
  for (s in settings) {
    # Some of the resamples are Heywood cases.
    score <- function(data, ...) {
      suppressWarnings(suppressMessages(
        efa_reliability(data, scales = scales, missing = s$missing, variance = s$variance,
                        metric = s$metric, ...)), classes = "efa_heywood")
    }
    res <- score(s$x, b_boot = 8, ci = .9, seed = 5)
    ref <- score(s$x)
    expect_equal(res$value, ref$value)

    # The whole package route on each resample of the cases.
    idx <- withr::with_seed(5, lapply(1:8, function(i) sample.int(150, replace = TRUE)))
    reps <- vapply(idx, function(i) {
      d <- s$x[i, ]
      rownames(d) <- NULL
      score(d)$value
    }, numeric(nrow(ref)))
    for (i in which(res$coefficient != "H")) {
      expect_equal(c(res$ci_lower[i], res$ci_upper[i]),
                   ia_logit(ref$value[i], reps[i, ], ci = .9))
    }
    expect_true(all(is.na(res$ci_lower[res$coefficient == "H"])))
  }
})

test_that("the intervals are optional and are the same in both functions", {
  x <- ia_data(n = 150)
  plain <- efa_item_analysis(x)
  expect_null(plain$reliability$ci_lower)

  set.seed(9)
  before <- .Random.seed
  ia <- efa_item_analysis(x, b_boot = 20, seed = 1)
  expect_identical(.Random.seed, before)
  expect_identical(ia$items, plain$items)
  expect_equal(ia$reliability, efa_reliability(x, b_boot = 20, seed = 1))
  expect_identical(attr(ia$reliability, "settings")[c("b_boot", "ci")],
                   list(b_boot = 20, ci = .95))

  # The interval of a scale does not depend on the other scales.
  one <- c("i1", "i2", "i3")
  two <- efa_item_analysis(x, scales = list(b = c("i4", "i5"), a = one), b_boot = 20, seed = 1)
  alone <- efa_item_analysis(x, scales = list(a = one), b_boot = 20, seed = 1)
  expect_equal(two$reliability$ci_lower[two$reliability$factor == "a"],
               alone$reliability$ci_lower)

  # A selection of the coefficients keeps the limits.
  expect_equal(efa_reliability(x, coefficients = "alpha", b_boot = 20, seed = 1)$ci_upper,
               ia$reliability$ci_upper[ia$reliability$coefficient == "alpha"])
  expect_warning(h <- efa_reliability(x, coefficients = "H", b_boot = 20),
                 class = "efa_reliability_args_ignored")
  expect_null(h$ci_lower)
})

test_that("a resample that cannot be analysed is dropped with a warning", {
  # Item i5 has a second value in two cases only, so some resamples have a constant item.
  x <- ia_data(n = 60)
  x$i5 <- 1
  x$i5[order(-x$i1)[1:2]] <- 2
  expect_warning(ia <- efa_item_analysis(x, b_boot = 40, seed = 2),
                 class = "efa_boot_replicate_failed")
  rel <- ia$reliability[ia$reliability$coefficient != "H", ]
  expect_false(anyNA(rel$ci_lower))
  expect_true(all(rel$valid_replicates < 40))
  # The printout gives the number of resamples used.
  expect_match(paste(format(ia), collapse = " "),
               paste(min(rel$valid_replicates), "of 40 resamples used"), fixed = TRUE)
  ec <- estimate_control()
  same <- data.matrix(x[rep(which(x$i5 == 1), length.out = 60), ])
  for (method in c("none", "fiml", "listwise")) {
    expect_identical(.rel_raw_coef(same, method, "correlation", "raw", ec), rep(NA_real_, 3))
  }
  # Two items with the same values make the correlation matrix singular.
  twin <- data.matrix(ia_data(n = 60))[, c(1, 2, 3, 3)]
  expect_identical(.rel_raw_coef(twin, "none", "correlation", "raw", ec), rep(NA_real_, 3))

  # With one usable replicate, the interval is not defined.
  local_mocked_bindings(.rel_raw_rep = function(ind, ...) {
    n_rep <<- n_rep + 1L
    matrix(if (n_rep == 1L) c(.7, .7, 0) else rep(NA_real_, 3), 3, 1)
  })
  n_rep <- 0L
  expect_warning(ia <- efa_item_analysis(ia_data(n = 60), b_boot = 5),
                 class = "efa_boot_replicate_failed")
  expect_true(all(is.na(ia$reliability$ci_lower)))
  expect_false(any(grepl("bootstrap", format(ia), fixed = TRUE)))
})

test_that("a replicate that does not converge gives a warning and is kept", {
  # The third value is the flag. The EM algorithm needs more than two iterations here.
  holes <- data.matrix(ia_holes(ia_data(n = 150)))
  short <- estimate_control(fiml_max_iter = 2)
  for (items in list(1:4, 1:2)) {
    coefs <- function(ec) {
      suppressWarnings(.rel_raw_coef(holes[, items], "fiml", "correlation", "raw", ec),
                       classes = "efa_fiml_em_nonconvergence")
    }
    expect_identical(coefs(short)[3], 1)
    expect_identical(coefs(estimate_control())[3], 0)
    expect_false(is.na(coefs(short)[2]))
  }

  local_mocked_bindings(.rel_raw_rep = function(ind, ...) {
    n_rep <<- n_rep + 1L
    matrix(c(.6 + n_rep / 100, .7, as.numeric(n_rep == 2L)), 3, 1)
  })
  n_rep <- 0L
  x <- ia_data(n = 60)
  expect_warning(ia <- efa_item_analysis(x, b_boot = 5), class = "efa_boot_nonconvergence")
  rel <- ia$reliability
  expect_equal(unlist(rel[1, c("ci_lower", "ci_upper")], use.names = FALSE),
               ia_logit(rel$value[1], .6 + 1:5 / 100))
})

test_that("a Heywood case and a reverse-keyed item are bootstrapped", {
  # The correlations .8, .8, and .5 need a loading above 1, so the uniqueness of the first item
  # is at its bound.
  R <- matrix(c(1, .8, .8, .8, 1, .5, .8, .5, 1), 3)
  x <- withr::with_seed(7, scale(matrix(stats::rnorm(240), 80)))
  x <- as.data.frame(x %*% solve(chol(stats::cor(x))) %*% chol(R))
  ia <- suppressWarnings(efa_item_analysis(x, b_boot = 20, seed = 1))
  expect_length(ia$fit$scale$heywood, 1L)
  rel <- ia$reliability[ia$reliability$coefficient != "H", ]
  expect_true(all(rel$ci_lower < rel$value & rel$value < rel$ci_upper))

  # Alpha is negative here, so its logit is not defined.
  x <- ia_data(n = 200, lambda = c(.8, .8, .3), sds = rep(1, 3), flip = 2)
  suppressWarnings(
    expect_warning(ia <- efa_item_analysis(x, b_boot = 20, seed = 1),
                   class = "efa_reliability_ci_undefined"),
    classes = c("efa_reliability_mixed_keying", "efa_boot_replicate_failed"))
  rel <- ia$reliability
  expect_lt(rel$value[rel$coefficient == "alpha"], 0)
  expect_true(is.na(rel$ci_lower[rel$coefficient == "alpha"]))
})

test_that("invalid bootstrap arguments are refused", {
  x <- ia_data(n = 60)
  for (fun in list(efa_item_analysis, efa_reliability)) {
    expect_error(fun(x, b_boot = 1), class = "efa_b_boot_too_small")
    expect_error(fun(x, b_boot = "a"), class = "efa_invalid_argument")
    expect_error(fun(x, b_boot = 10, ci = 95), class = "efa_ci_out_of_bounds")
    # also without the bootstrap, as in efa_fit()
    expect_error(fun(x, ci = 95), class = "efa_ci_out_of_bounds")
  }
})

test_that("print and summary output is stable", {
  x <- ia_holes(ia_data(flip = 5))
  x$i5 <- 6 - x$i5
  ia <- efa_item_analysis(x, scales = list(long = names(x), short = c("i1", "i2", "i3")))
  expect_snapshot(print(ia), transform = scrub_num)
  expect_snapshot(print(summary(ia)), transform = scrub_num)

  ib <- suppressWarnings(efa_item_analysis(ia_data(flip = c(2, 4))))
  expect_snapshot(print(ib), transform = scrub_num)
  ic <- suppressMessages(efa_item_analysis(ia_data()[1:2]))
  expect_snapshot(print(summary(ic)), transform = scrub_num)

  # Omega, alpha, and their values if an item is deleted get one more decimal place.
  x <- ia_data()
  ia <- efa_item_analysis(x)
  out <- format(ia, digits = 2)
  i1 <- strsplit(out[startsWith(out, "i1 ")], " +")[[1]]
  expect_identical(utils::tail(i1, 2),
                   .efa_num(unname(unlist(ia$items[1, c("omega_if_deleted", "alpha_if_deleted")])),
                            3, pad = FALSE))

  # One missing value in 400 cases is not "0%"; a Heywood case gets a line.
  x <- ia_data()
  x[1, 2] <- NA
  id <- efa_item_analysis(x)
  id$fit$scale$heywood <- c(i1 = 1L)
  expect_snapshot(print(id), transform = scrub_num)

  # Two correlated factors as one scale: the note of a poor fit.
  two <- withr::with_seed(5, {
    f <- matrix(stats::rnorm(800), 400)
    f[, 2] <- .4 * f[, 1] + sqrt(.84) * f[, 2]
    x <- cbind(f[, 1] %*% t(c(.8, .7, .7)), f[, 2] %*% t(c(.8, .7, .7))) +
      matrix(stats::rnorm(2400, sd = .6), 400)
    colnames(x) <- paste0("i", 1:6)
    as.data.frame(x)
  })
  expect_snapshot(print(efa_item_analysis(two)), transform = scrub_num)

  # The bootstrap intervals are next to their coefficients.
  ib <- efa_item_analysis(ia_data(), scales = list(long = paste0("i", 1:5), short = c("i1", "i2")),
                          b_boot = 20, ci = .9, seed = 1)
  expect_snapshot(print(ib), transform = scrub_num)
  expect_snapshot(print(ib$reliability), transform = scrub_num)
})
