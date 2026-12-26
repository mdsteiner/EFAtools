## Tests for the exported efa_reliability() front-end: adapter dispatch ->
## .reliability_core -> tidy long result, the coefficient selector, and errors.

efa_mod <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3, estimator = "PAF",
                   rotation = "promax")
sl_mod <- efa_schmid_leiman(efa_mod, estimate_control = estimate_control(type = "EFAtools"), estimator = "PAF")
fc <- sl_mod$sl[, c("F1", "F2", "F3")] >= .2

# The component arguments are deprecated. The tests of that route call it through this
# wrapper, which silences the deprecation warning; a dedicated test checks the warning.
rel_components <- function(...) {
  withr::with_options(list(lifecycle_verbosity = "quiet"), efa_reliability(...))
}

# The map efa_reliability derives when factor_map is omitted: each item on its highest
# |group loading|.
auto <- local({
  s <- sl_mod$sl[, c("F1", "F2", "F3")]
  m <- matrix(0, nrow(s), ncol(s))
  for (i in seq_len(nrow(s))) m[i, which.max(abs(s[i, ]))] <- 1
  m
})

# A population bifactor carrying two residual covariances, with the model syntaxes that
# reproduce it exactly. Shared by the residual-covariance blocks below: their cross-checks
# only compare like with like while they all describe one model. Pure algebra, so it costs
# nothing where lavaan is absent.
rc <- local({
  vn <- paste0("V", 1:18)
  g <- rep(.5, 18)
  S <- matrix(0, 18, 3)
  S[1:6, 1] <- .45; S[7:12, 2] <- .45; S[13:18, 3] <- .45
  common <- tcrossprod(g) + tcrossprod(S)
  Theta <- diag(1 - diag(common))
  Theta[1, 2] <- Theta[2, 1] <- .30
  Theta[3, 4] <- Theta[4, 3] <- .25
  Sigma <- common + Theta
  dimnames(Sigma) <- list(vn, vn)
  first_order <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
                  F2 =~ V7 + V8 + V9 + V10 + V11 + V12
                  F3 =~ V13 + V14 + V15 + V16 + V17 + V18'
  all_items <- paste(vn, collapse = " + ")
  list(common = common, Sigma = Sigma,
       correlated = first_order,
       bifactor = paste(first_order, paste("g =~", all_items), sep = "\n"),
       second_order = paste(first_order, "g =~ F1 + F2 + F3", sep = "\n"),
       single = paste("g =~", all_items))
})

# The residual covariance matrix of a standardized lavaan solution. lavaan reports the
# off-diagonal of `theta` as a residual correlation and its diagonal as a residual variance,
# so the two are put back in one metric before they are summed. Written out here rather than
# taken from the package, so the expected values below are derived independently of the code
# under test.
rc_theta <- function(theta) {
  d <- diag(theta)
  out <- theta * sqrt(outer(d, d))
  diag(out) <- d
  out
}

# Fitted once and shared by the blocks that read it: the correction and its semTools
# cross-check have to be statements about one and the same fit.
rc_fit_bifactor <- if (requireNamespace("lavaan", quietly = TRUE)) {
  suppressWarnings(lavaan::cfa(paste(rc$bifactor, "V1 ~~ V2", "V3 ~~ V4", sep = "\n"),
                               sample.cov = rc$Sigma, sample.nobs = 1000,
                               estimator = "ml", orthogonal = TRUE,
                               sample.cov.rescale = FALSE))
}

test_that("efa_reliability wires the SL adapter, core, and result builder together", {
  spec <- .rel_adapt_SL(sl_mod, factor_corres = fc)
  core <- .reliability_core(spec, "correlation", add_ind = TRUE, add_rel = TRUE)
  expected <- .reliability_result(core, settings = list(variance = "correlation",
                                                        no_general = FALSE,
                                                        metric = "standardized"),
                                  n_items = c(18L, colSums(fc)))

  res <- efa_reliability(sl_mod, factor_map = fc)
  expect_s3_class(res, "efa_reliability")
  expect_equal(res, expected, ignore_attr = "factor_map")
  # The map that was used is returned, labelled by variable and group factor.
  expect_identical(attr(res, "factor_map"), fc)
})

test_that("the component arguments are deprecated, and the matrix route replaces them", {
  sl <- unclass(sl_mod$sl)
  cm <- test_models$baseline$cormat
  withr::local_options(lifecycle_verbosity = "warning")
  expect_warning(
    res <- efa_reliability(var_names = rownames(sl), g_load = sl[, "g"],
                           s_load = sl[, c("F1", "F2", "F3")], u2 = sl[, "u2"],
                           cormat = cm, fac_names = c("F1", "F2", "F3")),
    class = "lifecycle_warning_deprecated")
  expect_equal(res, efa_reliability(sl[, c("g", "F1", "F2", "F3")], u2 = sl[, "u2"],
                                    cormat = cm))
  # Without a solution and without components, the call names `model`.
  expect_error(efa_reliability(), class = "efa_reliability_missing_args")
})

test_that("efa_reliability surfaces the full coefficient menu; CR/AVE never appear", {
  res <- efa_reliability(sl_mod, factor_map = fc)
  expect_setequal(res$coefficient,
                  c("omega_total", "omega_hierarchical", "omega_subscale",
                    "alpha", "H", "ECV", "PUC"))
  expect_false(any(c("CR", "AVE", "GLB", "beta") %in% res$coefficient))
})

test_that("the coefficients selector returns only the requested coefficients", {
  res <- efa_reliability(sl_mod, factor_map = fc,
                         coefficients = c("omega_total", "alpha"))
  expect_s3_class(res, "efa_reliability")
  expect_setequal(res$coefficient, c("omega_total", "alpha"))
  # The kind attribute is subset to match, and the values are unchanged.
  expect_setequal(names(attr(res, "kind")), c("omega_total", "alpha"))
  full <- efa_reliability(sl_mod, factor_map = fc)
  expect_equal(res$value[res$coefficient == "alpha"],
               full$value[full$coefficient == "alpha"])
})

test_that("selecting only common-variance indices drops the reliability rows", {
  res <- efa_reliability(sl_mod, factor_map = fc,
                         coefficients = c("ECV", "PUC"))
  expect_setequal(res$coefficient, c("ECV", "PUC"))
  expect_true(all(res$level == "general"))
})

test_that("an unknown coefficient is a classed error", {
  expect_error(
    efa_reliability(sl_mod, factor_map = fc, coefficients = "omega"),
    class = "efa_reliability_bad_coefficients")
})

test_that("invalid model and missing/malformed manual components are classed errors", {
  expect_error(efa_reliability(model = 1:5), class = "efa_reliability_invalid_model")
  expect_error(
    rel_components(model = NULL, var_names = rownames(sl_mod$sl),
                   s_load = sl_mod$sl[, c("F1", "F2", "F3")], u2 = sl_mod$sl[, "u2"],
                   factor_map = fc),
    class = "efa_reliability_missing_args")
  # A vector s_load must abort, not be silently coerced to a one-column matrix.
  expect_error(
    rel_components(model = NULL, var_names = rownames(sl_mod$sl),
                   g_load = sl_mod$sl[, "g"], s_load = as.numeric(sl_mod$sl[, "F1"]),
                   u2 = sl_mod$sl[, "u2"]),
    class = "efa_reliability_bad_s_load")
  # A non-numeric matrix model is rejected rather than failing deep in the algebra.
  expect_error(efa_reliability(matrix("a", 4, 2)), class = "efa_reliability_bad_matrix")
})

test_that("correlation mode without an available correlation matrix aborts (not silent NA)", {
  s <- matrix(0, 6, 2); s[1:3, 1] <- 0.4; s[4:6, 2] <- 0.4
  g <- rep(0.5, 6)
  u2 <- 1 - g^2 - rowSums(s^2)
  # Manual components with no cormat (and no pattern/Phi): correlation mode has no
  # denominator, so it aborts with an actionable message instead of returning NA omegas.
  expect_error(
    rel_components(model = NULL, var_names = paste0("V", 1:6), g_load = g,
                   s_load = s, u2 = u2),
    class = "efa_reliability_need_cormat")
  # The same input is fine under variance = "sums_load" (no correlation matrix needed).
  expect_s3_class(
    rel_components(model = NULL, var_names = paste0("V", 1:6), g_load = g,
                   s_load = s, u2 = u2, variance = "sums_load"),
    "efa_reliability")
})

test_that("manual components of mismatched length abort with a classed error", {
  s <- matrix(0, 5, 2); s[1:3, 1] <- 0.4; s[4:5, 2] <- 0.4
  expect_error(
    rel_components(model = NULL, var_names = paste0("V", 1:6), g_load = rep(0.5, 6),
                   s_load = s, u2 = rep(0.5, 6)),
    class = "efa_reliability_length_mismatch")
})

test_that("only correlation mode needs a correlation matrix, general factor or not", {
  s <- matrix(0, 6, 2); s[1:3, 1] <- 0.4; s[4:6, 2] <- 0.4
  u2 <- 1 - rowSums(s^2)
  args <- list(model = NULL, var_names = paste0("V", 1:6), s_load = s, u2 = u2)

  # Correlation mode has no denominator without one, with or without a general factor.
  # The uniquenesses follow each general column so the components stay standardized.
  for (g in list(rep(0, 6), rep(0.3, 6))) {
    expect_error(
      do.call(rel_components,
              c(args[setdiff(names(args), "u2")],
                list(g_load = g, u2 = 1 - g^2 - rowSums(s^2)))),
      class = "efa_reliability_need_cormat")
  }

  # The model-implied convention needs none: its denominator is the composite's common
  # variance plus the uniquenesses. An all-zero general column says the solution has no
  # general factor, not that a correlation matrix is required.
  res <- rel_components(model = NULL, var_names = paste0("V", 1:6), g_load = rep(0, 6),
                        s_load = s, u2 = u2, variance = "sums_load")
  tot <- res$value[res$coefficient == "omega_total" & res$factor == "total"]
  expect_equal(tot, sum(tcrossprod(s)) / (sum(tcrossprod(s)) + sum(u2)))
  expect_identical(attr(res, "settings"),
                   list(variance = "sums_load", no_general = TRUE, metric = "standardized"))
})

test_that("Phi without pattern makes manual components a correlated-factors solution", {
  # The defect this closes: the same solution scored through the components and through the
  # fitted object must return the same coefficients. Without Phi in the spec the numerator is
  # 1'LL'1, which describes an orthogonal model and falls short of 1'L Phi L'1.
  L <- matrix(0, 6, 2)
  L[1:3, 1] <- c(.75, .70, .65)
  L[4:6, 2] <- c(.60, .65, .70)
  rownames(L) <- paste0("V", 1:6)
  Phi <- matrix(c(1, .5, .5, 1), 2, 2)
  common <- L %*% Phi %*% t(L)
  u2 <- 1 - diag(common)
  R <- common + diag(u2)
  dimnames(R) <- list(rownames(L), rownames(L))
  manual <- function(...) rel_components(NULL, var_names = rownames(L),
                                         g_load = rep(0, 6), s_load = L, u2 = u2, ...)
  get <- function(x) x$value[x$coefficient == "omega_total" & x$factor == "total"]

  expect_equal(get(manual(cormat = R, phi = Phi)), sum(common) / sum(R))
  # Without it, the orthogonal reading -- materially different, so the test is not vacuous.
  expect_equal(get(manual(cormat = R)), sum(tcrossprod(L)) / sum(R))
  expect_gt(get(manual(cormat = R, phi = Phi)), get(manual(cormat = R)))

  # It needs no correlation matrix in the model-implied convention.
  expect_equal(get(manual(phi = Phi, variance = "sums_load")),
               sum(common) / (sum(common) + sum(u2)))

  # A pattern says Phi belongs to that separate solution, which is stated rather than assumed.
  expect_warning(res <- manual(phi = Phi, pattern = L),
                 class = "efa_reliability_phi_pattern")
  expect_equal(get(res), get(manual(cormat = R)))
})

test_that("missing and infinite components are rejected, not scored", {
  # Every check that might name them is blind to exactly these values -- the Heywood report
  # tests `u2 < eps` and skips NA, and the keying and standardization checks compare totals
  # that are themselves non-finite -- while the table that comes back looks ordinary: an
  # infinite uniqueness drives its composite's omega total to a flat 0, an infinite general
  # loading leaves a plausible coefficient, and a missing one silently drops rows. The
  # assertions come from checkmate, so unlike the other component checks they carry no
  # package class and can only be asserted as errors.
  L <- matrix(c(.7, .7, .7, 0, 0, 0, 0, 0, 0, .6, .6, .6), 6, 2)
  u2 <- 1 - rowSums(L^2)
  manual <- function(g = rep(0, 6), uniq = u2) {
    rel_components(NULL, var_names = paste0("V", 1:6), g_load = g, s_load = L,
                   u2 = uniq, variance = "sums_load")
  }

  s_bad <- function(bad) {
    rel_components(NULL, var_names = paste0("V", 1:6), g_load = rep(0, 6),
                   s_load = replace(L, 2, bad), u2 = u2, variance = "sums_load")
  }
  for (bad in list(NA_real_, Inf, -Inf)) {
    expect_error(manual(uniq = replace(u2, 2, bad)), class = "efa_invalid_argument")
    expect_error(manual(g = replace(rep(0.3, 6), 2, bad)), class = "efa_invalid_argument")
    expect_error(s_bad(bad), class = "efa_invalid_argument")
  }
  expect_error(manual(uniq = rep(Inf, 6)), class = "efa_invalid_argument")
  expect_error(manual(g = rep(NA_real_, 6)), class = "efa_invalid_argument")

  # Checking the group loadings numerically also rejects a matrix that is not numeric,
  # which the class test alone admits.
  expect_error(rel_components(NULL, var_names = paste0("V", 1:6), g_load = rep(0, 6),
                              s_load = matrix(as.character(L), 6, 2), u2 = u2,
                              variance = "sums_load"), class = "efa_invalid_argument")

  # The same components, complete and finite, are scored.
  expect_s3_class(manual(), "efa_reliability")
  expect_s3_class(manual(g = rep(0.3, 6), uniq = 1 - 0.09 - rowSums(L^2)),
                  "efa_reliability")

  # A bare bifactor loading matrix takes `u2` as an override of the uniquenesses it would
  # otherwise derive, so that route needs the same guard on its own account.
  Lb <- cbind(g = rep(.5, 6), L)
  rownames(Lb) <- paste0("V", 1:6)
  u2b <- 1 - rowSums(Lb^2)
  for (bad in list(NA_real_, Inf, -Inf)) {
    expect_error(efa_reliability(Lb, u2 = replace(u2b, 2, bad)), class = "efa_invalid_argument")
  }
  # Omitting it, so the adapter derives them, is untouched.
  expect_s3_class(efa_reliability(Lb, u2 = u2b), "efa_reliability")
  expect_s3_class(efa_reliability(Lb), "efa_reliability")
})

test_that("supplied uniquenesses are checked against the loadings they accompany", {
  # The printed Schmid-Leiman table ends in h2 and u2, and published tables often report
  # only h2, so passing communalities where uniquenesses belong is a one-column slip. It is
  # silent otherwise: u2 does not enter the coefficients under variance = "correlation"
  # with a correlation matrix, only in the model-implied convention a user without one is
  # sent to.
  sl <- unclass(sl_mod$sl)
  g <- sl[, "g"]
  s <- sl[, c("F1", "F2", "F3")]
  h2 <- sl[, "h2"]
  manual <- function(u2, ...) {
    rel_components(NULL, var_names = rownames(sl), g_load = g, s_load = s, u2 = u2,
                   variance = "sums_load", ...)
  }

  expect_warning(manual(u2 = h2), class = "efa_reliability_u2_not_standardized")
  expect_no_warning(manual(u2 = sl[, "u2"]),
                    class = "efa_reliability_u2_not_standardized")

  # A published table rounded to two decimals is a legitimate transcription and must not
  # trip it, so the tolerance has to clear ordinary rounding by a wide margin.
  expect_no_warning(manual(u2 = round(sl[, "u2"], 2)),
                    class = "efa_reliability_u2_not_standardized")

  # The bare bifactor matrix takes its own uniquenesses, and derives them when it is not
  # given any -- derived ones complete by construction and must stay silent.
  L <- cbind(g = g, s)
  expect_warning(efa_reliability(L, u2 = h2, cormat = test_models$baseline$cormat),
                 class = "efa_reliability_u2_not_standardized")
  expect_no_warning(efa_reliability(L, cormat = test_models$baseline$cormat),
                    class = "efa_reliability_u2_not_standardized")

  # It reads the factor correlations where the solution has them. That only shows on a
  # solution with cross-loadings: under exact simple structure the off-diagonal terms of
  # L Phi L' never reach the diagonal, so the Phi-aware and Phi-blind uniquenesses coincide
  # and no fixture built that way could tell the two apart.
  Lo <- matrix(0, 8, 2)
  Lo[1:4, 1] <- .70; Lo[1:4, 2] <- .30
  Lo[5:8, 2] <- .70; Lo[5:8, 1] <- .30
  Phi <- matrix(c(1, .5, .5, 1), 2, 2)
  aware <- 1 - diag(Lo %*% Phi %*% t(Lo))
  blind <- 1 - rowSums(Lo^2)
  expect_gt(max(abs(aware - blind)), .05)

  obl <- function(u2) rel_components(NULL, var_names = paste0("V", 1:8),
                                     g_load = rep(0, 8), s_load = Lo, u2 = u2,
                                     phi = Phi, variance = "sums_load")
  expect_no_warning(obl(aware), class = "efa_reliability_u2_not_standardized")
  expect_warning(obl(blind), class = "efa_reliability_u2_not_standardized")
})

test_that("a correlation matrix and a pattern to rebuild one are an either/or", {
  # Two ways to give one matrix. Taking both is ambiguous rather than redundant: the
  # reconstruction never runs when a cormat is in hand, so `pattern` is read by nothing --
  # yet its presence alone would decide whether `Phi` describes this solution or another.
  L <- matrix(0, 6, 2); L[1:3, 1] <- .7; L[4:6, 2] <- .6
  rownames(L) <- paste0("V", 1:6)
  Phi <- matrix(c(1, .5, .5, 1), 2, 2)
  u2 <- 1 - diag(L %*% Phi %*% t(L))
  R <- L %*% Phi %*% t(L) + diag(u2)
  dimnames(R) <- list(rownames(L), rownames(L))
  manual <- function(...) rel_components(NULL, var_names = rownames(L),
                                         g_load = rep(0, 6), s_load = L, u2 = u2, ...)

  expect_error(manual(cormat = R, pattern = L, phi = Phi),
               class = "efa_reliability_cormat_and_pattern")
  # A pattern with no Phi cannot reconstruct anything either, so it is the same clash.
  expect_error(manual(cormat = R, pattern = L),
               class = "efa_reliability_cormat_and_pattern")

  # Each on its own is fine, and Phi with a cormat is the correlated-factors call.
  expect_no_error(manual(cormat = R, phi = Phi))
  expect_no_error(suppressWarnings(manual(pattern = L, phi = Phi)))
})

test_that("Phi is rejected or reported where it cannot describe the group factors", {
  L <- matrix(c(.7, .7, .7, 0, 0, 0, 0, 0, 0, .6, .6, .6), 6, 2)
  u2 <- 1 - rowSums(L^2)
  manual <- function(...) rel_components(NULL, var_names = paste0("V", 1:6),
                                         s_load = L, u2 = u2, variance = "sums_load", ...)
  ok <- matrix(c(1, .5, .5, 1), 2, 2)

  # Correlated group factors and a general factor are not the decomposition these
  # coefficients report.
  expect_error(manual(g_load = rep(.5, 6), phi = ok),
               class = "efa_reliability_phi_with_general")

  # A Phi that is not a correlation matrix of the solution's group factors.
  for (bad in list(diag(3), diag(2, 2), matrix(c(1, .9, .1, 1), 2, 2),
                   matrix(c(1, NA, NA, 1), 2, 2), matrix(c(1, 1.4, 1.4, 1), 2, 2),
                   as.data.frame(ok), "nonsense")) {
    expect_error(manual(g_load = rep(0, 6), phi = bad),
                 class = "efa_reliability_bad_phi")
  }

  # A Phi paired with a pattern builds the correlation matrix every coefficient is divided
  # by, so it is checked on that reading too, against the pattern's own factor count.
  expect_error(manual(g_load = rep(0, 6), pattern = L, phi = diag(3)),
               class = "efa_reliability_bad_phi")
  expect_warning(manual(g_load = rep(0, 6), pattern = L, phi = ok),
                 class = "efa_reliability_phi_pattern")

  # A single group factor takes a 1 x 1 Phi, which must stay reachable.
  expect_no_error(rel_components(NULL, var_names = paste0("V", 1:6), g_load = rep(0, 6),
                                 s_load = matrix(.6, 6, 1), u2 = rep(.64, 6),
                                 phi = matrix(1, 1, 1), variance = "sums_load"))

  # A fitted solution carries its own components, so every argument that describes manually
  # supplied ones is reported rather than dropped -- not just the two that changed meaning.
  cls <- "efa_reliability_args_ignored"
  expect_warning(efa_reliability(sl_mod, factor_map = fc, phi = ok), class = cls)
  expect_warning(efa_reliability(sl_mod, factor_map = fc, pattern = L), class = cls)
  expect_warning(efa_reliability(sl_mod, factor_map = fc, u2 = rep(.5, 18)), class = cls)
  expect_warning(efa_reliability(sl_mod, factor_map = fc, g_load = rep(.5, 18)), class = cls)
  expect_warning(efa_reliability(sl_mod, factor_map = fc, var_names = paste0("z", 1:18)),
                 class = cls)
  # and the coefficients are untouched by any of them
  expect_equal(suppressWarnings(efa_reliability(sl_mod, factor_map = fc, phi = ok)),
               efa_reliability(sl_mod, factor_map = fc))
  expect_equal(suppressWarnings(efa_reliability(sl_mod, factor_map = fc,
                                                u2 = rep(.5, 18))),
               efa_reliability(sl_mod, factor_map = fc))

  # A bare loading matrix is the one `model` that does read `u2`, so it must not be
  # reported there -- but it must line up with the loadings.
  Lb <- cbind(g = rep(.5, 6), matrix(c(rep(.4, 3), rep(0, 6), rep(.4, 3)), 6, 2))
  rownames(Lb) <- paste0("V", 1:6)
  expect_no_warning(efa_reliability(Lb, u2 = 1 - rowSums(Lb^2)), class = cls)
  expect_error(efa_reliability(Lb, u2 = rep(.5, 4)), class = "efa_invalid_argument")

  # A lavaan fit reads neither the correspondences nor a correlation matrix, so those are
  # reported there too, and the remedy must not point the user back at them.
  skip_on_cran()
  skip_if_not_installed("lavaan")
  fit <- suppressWarnings(lavaan::cfa(
    paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6
           F2 =~ V7 + V8 + V9 + V10 + V11 + V12
           F3 =~ V13 + V14 + V15 + V16 + V17 + V18
           g =~', paste(paste0("V", 1:18), collapse = " + ")),
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml",
    orthogonal = TRUE))
  expect_warning(efa_reliability(fit, g_name = "g",
                                 cormat = test_models$baseline$cormat), class = cls)
  expect_warning(efa_reliability(fit, g_name = "g", factor_map = matrix(1, 18, 3)),
                 class = cls)
  # and they never moved a coefficient
  expect_equal(suppressWarnings(
    efa_reliability(fit, g_name = "g", cormat = test_models$baseline$cormat)),
    efa_reliability(fit, g_name = "g"))
})

test_that("a labelling argument is reported for an input that does not read it", {
  # Each is reported where it does not apply rather than dropped: `fac_names` for a lavaan
  # fit, whose factor labels come from the model syntax, and `group_names` for anything but a
  # lavaan multiple-group fit.
  cls <- "efa_reliability_arg_not_applicable"
  cls_ignored <- "efa_reliability_args_ignored"

  expect_warning(efa_reliability(sl_mod, factor_map = fc, group_names = c("a", "b")),
                 class = cls)
  Lb <- cbind(g = rep(.5, 6), F1 = c(rep(.4, 3), rep(0, 3)),
              F2 = c(rep(0, 3), rep(.4, 3)))
  rownames(Lb) <- paste0("V", 1:6)
  expect_warning(efa_reliability(Lb, group_names = c("a", "b"), variance = "sums_load"),
                 class = cls)
  # Manually supplied components read no `group_names` either, and are not covered by the
  # report for a fitted `model`, there being none.
  expect_warning(rel_components(NULL, var_names = rownames(Lb), g_load = Lb[, 1],
                                s_load = Lb[, -1], u2 = 1 - rowSums(Lb^2),
                                group_names = c("a", "b"), variance = "sums_load"),
                 class = cls)
  # and it never moved a coefficient
  expect_equal(suppressWarnings(
    efa_reliability(sl_mod, factor_map = fc, group_names = c("a", "b"))),
    efa_reliability(sl_mod, factor_map = fc))

  # `fac_names` is read on every non-lavaan route, so it stays silent there.
  expect_no_warning(efa_reliability(sl_mod, factor_map = fc,
                                    fac_names = c("A", "B", "C")), class = cls)

  skip_on_cran()
  skip_if_not_installed("lavaan")
  fit <- suppressWarnings(lavaan::cfa(
    paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6
           F2 =~ V7 + V8 + V9 + V10 + V11 + V12
           F3 =~ V13 + V14 + V15 + V16 + V17 + V18
           g =~', paste(paste0("V", 1:18), collapse = " + ")),
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml",
    orthogonal = TRUE))
  expect_warning(efa_reliability(fit, g_name = "g", fac_names = c("A", "B", "C")),
                 class = cls_ignored)
  # Including one of the wrong length, which the length check -- belonging to the routes
  # that read it -- does not refuse here.
  expect_warning(efa_reliability(fit, g_name = "g", fac_names = c("A", "B")),
                 class = cls_ignored)
  expect_equal(suppressWarnings(
    efa_reliability(fit, g_name = "g", fac_names = c("A", "B", "C"))),
    efa_reliability(fit, g_name = "g"))

  # A single-group lavaan fit is scored as one ungrouped solution and drops the labels
  # unread, exactly as the inputs above do, so it is reported too -- the report keys on the
  # group count, not on the class.
  expect_warning(efa_reliability(fit, g_name = "g", group_names = "one"), class = cls)
  expect_true(all(is.na(suppressWarnings(
    efa_reliability(fit, g_name = "g", group_names = "one"))$group)))

  # The mirror, and the one input that does read them: a multiple-group fit, whose blocks
  # the labels key. Without it an inverted guard would warn here and pass the suite.
  fit_gr <- suppressWarnings(lavaan::cfa(
    paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6
           F2 =~ V7 + V8 + V9 + V10 + V11 + V12
           F3 =~ V13 + V14 + V15 + V16 + V17 + V18
           g =~', paste(paste0("V", 1:18), collapse = " + ")),
    sample.cov = list(test_models$baseline$cormat, test_models$baseline$cormat),
    sample.nobs = c(500, 500), estimator = "ml", orthogonal = TRUE))
  expect_no_warning(efa_reliability(fit_gr, g_name = "g",
                                    group_names = c("Young", "Old")), class = cls)
})

test_that("omitting factor_map auto-maps each item to its highest-loading factor", {
  # No factor_map: each item is assigned to its highest |group loading|, so the
  # result matches supplying that same 0/1 assignment explicitly.
  expect_equal(efa_reliability(sl_mod), efa_reliability(sl_mod, factor_map = auto))
})

test_that("a factor_map whose columns are in the wrong order is flagged", {
  # The columns of factor_map are matched to the group factors by position, so a
  # permuted map assigns each factor the items of another one -- well-formed, but
  # meaningless. The items then hardly load on the factor they are mapped to while
  # loading substantially on another, which is what the check picks up.
  expect_warning(efa_reliability(sl_mod, factor_map = auto[, c(2, 3, 1)]),
                 class = "efa_reliability_implausible_map")
  # A sound map -- explicit or auto-derived -- stays silent.
  expect_no_warning(efa_reliability(sl_mod, factor_map = fc))
  expect_no_warning(efa_reliability(sl_mod, factor_map = auto))
  expect_no_warning(efa_reliability(sl_mod))
})

test_that("a bifactor loading matrix validates and checks a supplied factor_map", {
  L <- cbind(g = rep(0.5, 6),
             F1 = c(rep(0.5, 3), rep(0, 3)),
             F2 = c(rep(0, 3), rep(0.5, 3)))
  rownames(L) <- paste0("V", 1:6)
  map <- cbind(c(rep(1, 3), rep(0, 3)), c(rep(0, 3), rep(1, 3)))

  expect_no_warning(efa_reliability(L, factor_map = map))
  # Swapping the columns points each factor at the other one's items.
  expect_warning(efa_reliability(L, factor_map = map[, c(2, 1)]),
                 class = "efa_reliability_implausible_map")
  # A map that does not conform to the group loadings is an error, not coefficients
  # above 1 from a recycled map.
  expect_error(efa_reliability(L, factor_map = map[1:3, , drop = FALSE]),
               class = "efa_reliability_map_dim")
  expect_error(efa_reliability(L, factor_map = cbind(map, 0)),
               class = "efa_reliability_map_dim")
  # a map of the right shape that is not a matrix is rejected by the same check
  expect_error(efa_reliability(L, factor_map = as.data.frame(map)),
               class = "efa_reliability_map_dim")
})

test_that("an oblique EFA is scored as a correlated-factors model (no general factor)", {
  res <- efa_reliability(efa_mod)
  # No general factor: the bifactor indices omega hierarchical, ECV, and PUC are not
  # meaningful and are omitted.
  expect_false(any(res$coefficient == "omega_hierarchical"))
  expect_false(any(res$coefficient == "ECV"))
  expect_false(any(res$coefficient == "PUC"))
  # The first row is the composite of every variable, not a general factor the solution
  # does not have, so it is labelled for that and takes its own level. Labelled "g" at
  # level "general" it would state a general factor, and would collide with a group factor
  # a user names "g".
  expect_true(any(res$factor == "total" & res$level == "total"))
  expect_false(any(res$factor == "g"))
  expect_false(any(res$level == "general"))
  # Omega subscale is defined for uncorrelated factors only, so no row carries it. The
  # whole-scale row has no factor and so no H index; each factor keeps its own.
  expect_false(any(res$coefficient == "omega_subscale"))
  expect_false(any(res$coefficient == "H" & res$factor == "total"))
  expect_true(any(res$coefficient == "H" & res$factor != "total"))
  # The whole-scale omega total and alpha, and each group factor's omega/H, remain.
  expect_true(any(res$coefficient == "omega_total" & res$factor == "total"))
  expect_true(any(res$coefficient == "alpha" & res$factor == "total"))
  spec <- .rel_adapt_efa(efa_mod)
  expect_equal(res$value[res$coefficient == "omega_total" & res$factor == "total"],
               sum(spec$s_load %*% spec$Phi %*% t(spec$s_load)) / sum(spec$cormat))
})

test_that("omega hierarchical and subscale match psych::omega for the same Schmid-Leiman solution", {
  withr::local_seed(1)
  skip_on_cran()
  skip_if_not_installed("psych")
  skip_if_not_installed("GPArotation")
  # The input is psych's own Schmid-Leiman solution and the observed correlation matrix. The
  # test compares only the coefficient definitions. flip = FALSE keeps psych from reversing
  # variables in its solution but not in `R`. psych assigns each variable to the group
  # factor with its largest absolute loading, which is also the default factor map here.
  # psych's omega total uses its stored communalities, which differ from the row sums of the
  # squared loadings by up to 3e-4, so omega total is not compared.
  R <- test_models$baseline$cormat
  po <- suppressWarnings(suppressMessages(
    psych::omega(R, nfactors = 3, n.obs = 500, fm = "pa", rotate = "Promax", flip = FALSE,
                 plot = FALSE)))
  res <- efa_reliability(po$schmid, cormat = R)
  get <- function(coef) {
    v <- res$value[res$coefficient == coef]
    stats::setNames(v, res$factor[res$coefficient == coef])
  }
  grp <- rownames(po$omega.group)[-1]
  expect_equal(get("omega_subscale")[grp], stats::setNames(po$omega.group[grp, "group"], grp),
               tolerance = 1e-10)
  expect_equal(get("omega_hierarchical")[grp],
               stats::setNames(po$omega.group[grp, "general"], grp), tolerance = 1e-10)
  expect_equal(get("omega_hierarchical")[["g"]], po$omega_h, tolerance = 1e-10)

  # The whole-scale omega subscale differs by definition. psych sums only the loadings of the
  # variables assigned to each group factor. Here all loadings count, cross-loadings included.
  S <- unclass(po$schmid$sl)[, grp]
  map <- attr(res, "factor_map")
  expect_equal(po$omega.group["g", "group"], sum(colSums(S * map)^2) / sum(R),
               tolerance = 1e-10)
  expect_equal(get("omega_subscale")[["g"]], sum(colSums(S)^2) / sum(R), tolerance = 1e-10)
  expect_gt(get("omega_subscale")[["g"]] - po$omega.group["g", "group"], .005)
})

test_that("the correlated-factors group omega totals match psych::omega", {
  withr::local_seed(1)
  skip_on_cran()
  skip_if_not_installed("psych")
  skip_if_not_installed("GPArotation")
  # An external check on the composite common variance. psych scores the same data
  # through its own Schmid-Leiman solution and adds the general and own-group terms of
  # that solution, so its group totals sit a hair below ours, which count the
  # cross-loading terms too. Compared as sorted values, because the two packages order
  # their factors independently.
  res <- efa_reliability(efa_mod)
  ours <- res$value[res$coefficient == "omega_total" & res$level == "group"]
  po <- suppressWarnings(suppressMessages(
    psych::omega(test_models$baseline$cormat, nfactors = 3, n.obs = 500, fm = "pa",
                 rotate = "Promax", plot = FALSE)))
  theirs <- sort(unname(as.matrix(po$omega.group)[-1, "total"]))
  expect_equal(sort(ours), theirs, tolerance = 5e-3)
  # Agreement to three decimals is not the whole claim. The values must belong to the
  # factors they are reported for: each factor's total is its own composite's, not a
  # sorted set. Checked against the composite common variance of that factor's assigned
  # items -- the assertion that fails if the cross terms are dropped again, whatever the
  # numerical agreement with psych. The cross terms are also shown to matter here, so
  # the identity is not vacuous; their sign is not fixed in general, because
  # cs' Phi cs is a quadratic form and can fall either side of cs_j^2 depending on how
  # the other columns' sums line up with the factor correlations.
  spec <- .rel_adapt_efa(efa_mod)
  common <- spec$s_load %*% spec$Phi %*% t(spec$s_load)
  for (j in seq_len(ncol(spec$s_load))) {
    mem <- which(spec$map[, j] == 1)
    Vgr <- sum(spec$cormat[mem, mem])
    expect_equal(res$value[res$coefficient == "omega_total" &
                             res$factor == spec$fac_names[j]],
                 sum(common[mem, mem]) / Vgr)
    expect_gt(sum(common[mem, mem]) / Vgr, sum(spec$s_load[mem, j])^2 / Vgr)
  }
})

test_that("sums_load on an oblique EFA is scored, and accounts for the factor correlations", {
  # Both conventions are defined for a correlated-factors solution: they share the
  # composite's model-implied common variance, which reads the factor correlations, and
  # differ only in the denominator -- the observed total variance against the
  # model-implied one.
  expect_no_warning(efa_reliability(efa_mod))
  res <- efa_reliability(efa_mod, variance = "sums_load")
  expect_identical(attr(res, "settings"), list(variance = "sums_load",
                                               no_general = TRUE, metric = "standardized"))

  spec <- .rel_adapt_efa(efa_mod)
  common <- spec$s_load %*% spec$Phi %*% t(spec$s_load)
  tot <- res$value[res$coefficient == "omega_total" & res$factor == "total"]
  expect_equal(tot, sum(common) / (sum(common) + sum(spec$u2)))

  # The factor correlations are genuinely in there: ignoring them, as summing the squared
  # loading-column sums alone would, gives a materially different value.
  s <- colSums(spec$s_load)
  expect_false(isTRUE(all.equal(sum(common), sum(s^2))))

  # This solution reproduces its correlation matrix closely, so the two denominators --
  # and hence the two conventions -- nearly agree; they are not the same computation.
  expect_equal(tot, suppressWarnings(efa_reliability(efa_mod))$value[1],
               tolerance = 1e-4)
})

test_that("an explicitly requested but undefined coefficient is reported, not silent", {
  # omega hierarchical is not defined for a correlated-factors EFA.
  expect_message(efa_reliability(efa_mod, coefficients = "omega_hierarchical"),
                 class = "efa_reliability_coef_undefined")
  res <- suppressMessages(
    efa_reliability(efa_mod, coefficients = c("omega_total", "omega_hierarchical")))
  # The defined coefficient is still returned; the undefined one is dropped.
  expect_setequal(res$coefficient, "omega_total")
})

test_that("a correlation matrix is rejected, a square bifactor matrix is scored", {
  # Read as a bifactor matrix, a correlation matrix takes the first variable's
  # correlations for general-factor loadings and returns plausible but meaningless
  # coefficients. It carries no loading class, so nothing but its shape identifies it.
  expect_error(efa_reliability(test_models$baseline$cormat),
               class = "efa_reliability_cormat_as_model")
  expect_error(efa_reliability(stats::cov2cor(stats::cov(GRiPS_raw))),
               class = "efa_reliability_cormat_as_model")

  # The guard keys on the unit diagonal, not on squareness: a bifactor matrix of p
  # variables with a general factor and p - 1 group factors is square too, and is still
  # scored, because its diagonal holds loadings rather than ones.
  L <- matrix(c(0.60, 0.60, 0.60, 0.60,
                0.40, 0.40, 0.00, 0.00,
                0.00, 0.00, 0.40, 0.40,
                0.30, 0.00, 0.00, 0.30), nrow = 4)
  expect_s3_class(efa_reliability(L), "efa_reliability")

  # The manual route takes the group loadings separately, where a correlation matrix
  # passes the class and numeric checks and has one row per variable, so nothing else
  # would catch it.
  cm <- test_models$baseline$cormat
  p <- ncol(cm)
  expect_error(
    rel_components(var_names = colnames(cm), g_load = rep(0.5, p), s_load = cm,
                   u2 = rep(0.5, p), variance = "sums_load"),
    class = "efa_reliability_cormat_as_s_load")

  # The group loadings of a genuine bifactor solution are still accepted there.
  s <- L[, 2:3]
  expect_s3_class(
    rel_components(var_names = paste0("V", 1:4), g_load = L[, 1], s_load = s,
                   u2 = 1 - L[, 1]^2 - rowSums(s^2), variance = "sums_load"),
    "efa_reliability")

  # A missing value is reported as such: the correlation-matrix test aborts on one in
  # terms of its own argument, so it must not be the check that speaks first.
  s_na <- test_models$baseline$cormat
  s_na[2, 3] <- s_na[3, 2] <- NA
  expect_error(
    rel_components(var_names = colnames(s_na), g_load = rep(0.5, ncol(s_na)),
                   s_load = s_na, u2 = rep(0.5, ncol(s_na)), variance = "sums_load"),
    class = "efa_invalid_argument")
  # Likewise on the matrix route, where the guard sees an incomplete matrix at all.
  expect_error(efa_reliability(s_na), class = "efa_invalid_argument")
})

test_that("the whole Schmid-Leiman table is refused as s_load, its group columns are not", {
  # Passed whole, its h2 and u2 columns would be scored as two more group factors and its
  # general column as a third, on top of the g_load named separately.
  expect_error(
    rel_components(var_names = rownames(sl_mod$sl), g_load = sl_mod$sl[, "g"],
                   s_load = sl_mod$sl, u2 = sl_mod$sl[, "u2"], variance = "sums_load"),
    class = "efa_reliability_s_load_display_cols")

  # Either column alone is caught too, which also renders the singular message.
  for (nm in c("h2", "u2")) {
    s1 <- sl_mod$sl[, c(nm, "F2")]
    expect_error(
      rel_components(var_names = rownames(sl_mod$sl), g_load = sl_mod$sl[, "g"],
                     s_load = s1, u2 = sl_mod$sl[, "u2"], variance = "sums_load"),
      class = "efa_reliability_s_load_display_cols")
  }

  # The group-factor columns of that same table are the documented input and still score.
  expect_s3_class(
    rel_components(var_names = rownames(sl_mod$sl), g_load = sl_mod$sl[, "g"],
                   s_load = sl_mod$sl[, c("F1", "F2", "F3")], u2 = sl_mod$sl[, "u2"],
                   variance = "sums_load"),
    "efa_reliability")
})

test_that("a bare loading matrix with a missing or infinite loading is refused", {
  # With no u2 the adapter derives it as 1 - rowSums(loadings^2), so an unchecked loading
  # carries a missing or infinite uniqueness into the coefficients -- and the table it
  # produces looks ordinary. The manual route refuses the same components.
  L <- matrix(c(0.6, 0.6, 0.6, 0.6,
                0.5, 0.5, 0.0, 0.0,
                0.0, 0.0, 0.5, 0.5), nrow = 4)
  for (bad in list(NA_real_, Inf)) {
    L_bad <- L
    L_bad[2, 2] <- bad
    expect_error(efa_reliability(L_bad, variance = "sums_load"),
                 class = "efa_invalid_argument")
  }
  expect_s3_class(efa_reliability(L, variance = "sums_load"), "efa_reliability")
})

test_that("a factor_map holding values other than 0 and 1 is refused", {
  # The map states membership, and is read both as the set of assigned variables and as a
  # multiplier on the loadings and uniquenesses. A map of 2s names the same composites but
  # empties every one of them, returning NA coefficients under a plausible whole-scale row.
  L <- matrix(c(0.6, 0.6, 0.6, 0.6,
                0.5, 0.5, 0.0, 0.0,
                0.0, 0.0, 0.5, 0.5), nrow = 4)
  map <- matrix(c(1, 1, 0, 0, 0, 0, 1, 1), nrow = 4)
  expect_error(efa_reliability(L, factor_map = map * 2, variance = "sums_load"),
               class = "efa_reliability_map_values")
  # A missing entry is no more a membership statement than a 2 is.
  map_na <- map; map_na[1, 1] <- NA
  expect_error(efa_reliability(L, factor_map = map_na, variance = "sums_load"),
               class = "efa_reliability_map_values")
  # Several distinct offending values, so the message lists more than one of them.
  map_mixed <- matrix(c(1, 2, 3, 0, 0, 0, 1, 1), nrow = 4)
  expect_error(efa_reliability(L, factor_map = map_mixed, variance = "sums_load"),
               class = "efa_reliability_map_values")

  # 0/1 and the logical map that stands for it are both accepted, and agree.
  res <- efa_reliability(L, factor_map = map, variance = "sums_load")
  expect_s3_class(res, "efa_reliability")
  expect_equal(res, efa_reliability(L, factor_map = map == 1, variance = "sums_load"))
})

test_that("an ordinary loading matrix is rejected, a Schmid-Leiman table is scored", {
  # A pattern matrix read as a bifactor matrix takes its first factor for a general
  # factor and returns plausible but meaningless coefficients, so it is refused.
  expect_error(efa_reliability(efa_mod$rot_loadings),
               class = "efa_reliability_pattern_matrix")
  expect_error(efa_reliability(efa_mod$unrot_loadings),
               class = "efa_reliability_pattern_matrix")
  # A genuine bifactor matrix is still read as one once it carries no loading class.
  expect_s3_class(efa_reliability(unclass(efa_mod$rot_loadings)), "efa_reliability")

  # The Schmid-Leiman loading table is a bifactor matrix plus its h2/u2 display
  # columns: it is scored without them, and with its own uniquenesses, so it gives
  # exactly what the Schmid-Leiman object gives.
  res <- efa_reliability(sl_mod$sl, factor_map = fc,
                         cormat = test_models$baseline$cormat)
  expect_setequal(unique(res$factor), c("g", "F1", "F2", "F3"))
  expect_equal(res, efa_reliability(sl_mod, factor_map = fc))

  # With no factor_map the table gets the same auto-derived correspondences as the
  # object, and so does its bifactor matrix without the class: an estimated matrix has no
  # exact zeros, so each variable goes to its largest group loading.
  expect_equal(efa_reliability(sl_mod$sl, cormat = test_models$baseline$cormat),
               efa_reliability(sl_mod))
  sl <- unclass(sl_mod$sl)
  expect_equal(efa_reliability(sl[, c("g", "F1", "F2", "F3")], u2 = sl[, "u2"],
                               cormat = test_models$baseline$cormat),
               efa_reliability(sl_mod))
  # A table rounded for print has a few incidental zeros and is still estimated, so each
  # variable keeps one group factor.
  tab <- round(sl[, c("g", "F1", "F2", "F3")], 2)
  expect_gt(sum(tab[, -1] == 0), 0)
  map <- attr(efa_reliability(tab, cormat = test_models$baseline$cormat), "factor_map")
  expect_true(all(rowSums(map) == 1))

  # The h2/u2 columns are always the last two, so an unlabelled table is read off that
  # layout instead of scoring them as two more group factors (which puts omega total
  # above 1 and names a factor "5").
  unlabelled <- sl_mod$sl
  colnames(unlabelled) <- NULL
  res_bare <- efa_reliability(unlabelled, cormat = test_models$baseline$cormat)
  expect_length(unique(res_bare$factor), 4L)
  expect_true(all(res_bare$value[res_bare$coefficient == "omega_total"] <= 1))
  # Only the row labels differ from the labelled table, not the coefficients.
  expect_equal(res_bare$value, res$value)
})

test_that("an ordinary loading matrix with its Phi is scored as a correlated-factors solution", {
  # The same solution in three spellings -- the fitted object, its loading matrix with the
  # factor correlations, and the components one by one -- must give one result. The matrix
  # route is the object's own components read off the matrix, so this is an identity and
  # not an approximation.
  L <- efa_mod$rot_loadings
  Phi <- efa_mod$Phi
  cm <- test_models$baseline$cormat
  u2 <- 1 - diag(L %*% Phi %*% t(L))

  res <- efa_reliability(L, phi = Phi, cormat = cm)
  expect_s3_class(res, "efa_reliability")
  expect_equal(res, efa_reliability(efa_mod, cormat = cm))
  expect_equal(res, rel_components(NULL, var_names = rownames(L), g_load = rep(0, nrow(L)),
                                   s_load = unclass(L), u2 = u2, phi = Phi, cormat = cm,
                                   fac_names = colnames(L)))

  # It is the correlated-factors menu, not the bifactor one: the coefficients a solution
  # without a general factor does not define are omitted rather than returned as zeros.
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))
  expect_identical(attr(res, "settings"), list(variance = "correlation",
                                               no_general = TRUE, metric = "standardized"))
  # Labels come from the matrix itself.
  expect_setequal(unique(res$factor), c("total", "F1", "F2", "F3"))

  # Without Phi nothing says the columns are correlated factors, so the matrix is still
  # refused rather than read as a bifactor one.
  expect_error(efa_reliability(L, cormat = cm), class = "efa_reliability_pattern_matrix")
  # Phi is not reported as ignored on this route -- it is what the route reads.
  expect_no_warning(efa_reliability(L, phi = Phi, cormat = cm),
                    class = "efa_reliability_args_ignored")
  # Stripped of its class the same matrix is still the pattern it was: the class does not
  # survive subsetting the matrix or reordering its rows, while Phi does, and Phi is what
  # says the columns are correlated factors. Read as one, and so giving the same result,
  # under a warning, since the bifactor reading reports coefficients this one does not.
  expect_warning(bare <- efa_reliability(unclass(L), phi = Phi, cormat = cm),
                 class = "efa_reliability_phi_as_pattern")
  expect_equal(bare, res)

  # The uniquenesses are derived from the loadings under Phi, and a supplied set overrides
  # them, as on the bare bifactor matrix route. Shown in the model-implied convention,
  # which is the one they enter (with a correlation matrix in hand they do not).
  derived <- efa_reliability(L, phi = Phi, variance = "sums_load")
  expect_equal(efa_reliability(L, phi = Phi, variance = "sums_load", u2 = u2), derived)
  own <- suppressWarnings(efa_reliability(L, phi = Phi, variance = "sums_load",
                                          u2 = u2 / 2))
  expect_false(isTRUE(all.equal(own$value, derived$value)))
  # A malformed one is refused there too, rather than scored into a plausible table.
  expect_error(efa_reliability(L, phi = Phi, cormat = cm, u2 = replace(u2, 2, NA_real_)),
               class = "efa_invalid_argument")
  # A Phi that cannot be the correlation matrix of these columns is named as such.
  expect_error(efa_reliability(L, phi = diag(2), cormat = cm),
               class = "efa_reliability_bad_phi")

  # A target pattern with exact zeros keeps its pattern, cross-loading included.
  P <- matrix(0, 6, 2, dimnames = list(paste0("x", 1:6), c("F1", "F2")))
  P[1:3, 1] <- .7; P[4:6, 2] <- .7; P[3, 2] <- .3
  map <- attr(suppressWarnings(efa_reliability(P, phi = diag(2), variance = "sums_load")),
              "factor_map")
  expect_identical(unname(map[3, ]), c(TRUE, TRUE))
})

test_that("Phi settles the reading of a matrix that states none, and is refused where it is stated", {
  L <- unclass(efa_mod$rot_loadings)
  cm <- test_models$baseline$cormat
  Phi <- efa_mod$Phi
  Phi2 <- matrix(c(1, .4, .4, 1), 2, 2)
  cls <- "efa_reliability_phi_with_general"

  # A matrix that carries no loading class states nothing about its columns, and the class
  # is not evidence of a hierarchy: subsetting a pattern matrix or reordering its rows drops
  # it while Phi survives. Phi is the evidence, since the group factors of a hierarchy are
  # orthogonal and have no factor correlations to supply, so the matrix is read as the
  # pattern it can only be -- and the reading is reported, because the bifactor one defines
  # coefficients the correlated-factors one does not.
  expect_warning(res <- efa_reliability(L, phi = Phi, cormat = cm),
                 class = "efa_reliability_phi_as_pattern")
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))

  # A Phi that cannot be the correlation matrix of those columns is named on its own, not
  # under a warning about a reading that is then abandoned.
  expect_error(efa_reliability(L, phi = Phi2, cormat = cm),
               class = "efa_reliability_bad_phi")
  expect_no_warning(try(efa_reliability(L, phi = Phi2, cormat = cm), silent = TRUE),
                    class = "efa_reliability_phi_as_pattern")

  # The components route names its general factor, so there a general factor together with
  # correlated group factors is a contradiction the arguments state outright, and it stays
  # refused rather than reinterpreted.
  expect_error(rel_components(NULL, var_names = rownames(L), g_load = L[, 1],
                              s_load = L[, -1, drop = FALSE], u2 = 1 - rowSums(L^2),
                              phi = Phi2, variance = "sums_load"),
               class = cls)

  # The loading table of a Schmid-Leiman solution states that it is a hierarchy, so the
  # combination contradicts itself and takes the same refusal. Named for the reading rather
  # than for the shape of Phi: no Phi of any shape belongs with one.
  expect_error(efa_reliability(sl_mod$sl, phi = Phi, cormat = cm), class = cls)
  expect_error(efa_reliability(sl_mod$sl, phi = Phi2, cormat = cm), class = cls)

  # The refusal is the matrix routes only. A fitted solution carries its own factor
  # intercorrelations, so there Phi is still reported as ignored rather than refused.
  expect_warning(efa_reliability(sl_mod, factor_map = fc, phi = Phi2, cormat = cm),
                 class = "efa_reliability_args_ignored")

  # One column is one factor, not a hierarchy. The only correlation matrix its factor can
  # have is the 1 by 1 identity, which says nothing about the solution, so it is checked and
  # the same coefficients come back with it or without it, classed or not.
  one <- efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF")$unrot_loadings
  res <- efa_reliability(one, phi = matrix(1, 1, 1), cormat = cm)
  expect_identical(res, efa_reliability(unclass(one), phi = matrix(1, 1, 1), cormat = cm))
  expect_identical(res, efa_reliability(unclass(one), cormat = cm))
  # A Phi that cannot be that identity is still named on the unclassed route.
  expect_error(efa_reliability(unclass(one), phi = matrix(2, 1, 1), cormat = cm),
               class = "efa_reliability_bad_phi")
})

test_that("the matrix route carries the factor correlations into the coefficients", {
  # Not a wiring test: the whole-scale omega total is the Phi-aware common variance over
  # the observed variance, and the Phi-blind reading is materially different.
  L <- efa_mod$rot_loadings
  Phi <- efa_mod$Phi
  cm <- test_models$baseline$cormat
  res <- efa_reliability(L, phi = Phi, cormat = cm)
  tot <- res$value[res$coefficient == "omega_total" & res$factor == "total"]
  common <- unclass(L) %*% Phi %*% t(unclass(L))

  expect_equal(tot, sum(common) / sum(cm))
  expect_false(isTRUE(all.equal(tot, sum(tcrossprod(unclass(L))) / sum(cm))))

  # Model-implied variances need no correlation matrix; correlation mode does, and says so
  # rather than dividing by nothing.
  expect_s3_class(efa_reliability(L, phi = Phi, variance = "sums_load"),
                  "efa_reliability")
  expect_error(efa_reliability(L, phi = Phi), class = "efa_reliability_need_cormat")
})

test_that("a supplied cormat must hold the solution's variables", {
  cm <- test_models$baseline$cormat

  # The same variables in another order are reordered to the solution, so the
  # coefficients are the ones of the correctly ordered matrix rather than silently
  # wrong subscale values.
  expect_equal(efa_reliability(sl_mod, factor_map = fc, cormat = cm[18:1, 18:1]),
               efa_reliability(sl_mod, factor_map = fc, cormat = cm))
  # A different number of variables, or different ones, cannot be matched.
  expect_error(efa_reliability(sl_mod, factor_map = fc, cormat = cm[1:6, 1:6]),
               class = "efa_reliability_cormat_dim")
  other <- cm
  dimnames(other) <- list(paste0("X", 1:18), paste0("X", 1:18))
  expect_error(efa_reliability(sl_mod, factor_map = fc, cormat = other),
               class = "efa_reliability_cormat_names")
  # An unlabelled matrix of the right size is still matched by position.
  bare <- unname(cm)
  expect_equal(efa_reliability(sl_mod, factor_map = fc, cormat = bare),
               efa_reliability(sl_mod, factor_map = fc, cormat = cm))
})

test_that("a raw bifactor loading matrix is accepted", {
  L <- cbind(g = rep(0.5, 6), matrix(c(rep(0.4, 3), rep(0, 6), rep(0.4, 3)), 6, 2))
  colnames(L) <- c("g", "F1", "F2")
  rownames(L) <- paste0("V", 1:6)
  res <- efa_reliability(L)
  expect_s3_class(res, "efa_reliability")
  expect_setequal(unique(res$factor), c("g", "F1", "F2"))
})

## lavaan paths --------------------------------------------------------------

test_that("a lavaan bifactor fit matches OMEGA and yields one block", {
  skip_if_not_installed("lavaan")
  mod <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
          F3 =~ V13 + V14 + V15 + V16 + V17 + V18
          g =~ V1 + V2 + V3 + V4 + V5 + V6 + V7 + V8 + V9 + V10 + V11 + V12 +
               V13 + V14 + V15 + V16 + V17 + V18'
  fit <- suppressWarnings(lavaan::cfa(mod, sample.cov = test_models$baseline$cormat,
                                      sample.nobs = 500, estimator = "ml",
                                      orthogonal = TRUE))
  res <- efa_reliability(fit, g_name = "g")
  om <- OMEGA(fit, g_name = "g")

  expect_true(all(is.na(res$group)))       # single ungrouped fit
  expect_identical(attr(res, "settings"), list(variance = "sums_load",
                                               no_general = FALSE, metric = "standardized"))
  get <- function(coef, fac) res$value[res$coefficient == coef & res$factor == fac]
  expect_equal(get("omega_total", "g"), unname(om["g", "tot"]))
  expect_equal(get("H", "F1"), unname(om["F1", "H"]))
})

test_that("a lavaan fit with correlated residuals counts them in the composite variance", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # A composite's model-implied variance is 1' (Lambda Psi Lambda' + Theta) 1, so a freed
  # residual covariance belongs in it. The uniquenesses are only the diagonal of Theta, and
  # summing those alone leaves it out. Scored on a population bifactor built with two
  # residual covariances and fitted by the model that generated it, so the fit is exact and
  # the right answer is known rather than reproduced from the same code.
  fit_rc <- rc_fit_bifactor
  std <- suppressWarnings(lavaan::lavInspect(fit_rc, "std"))
  lam <- std$lambda
  common <- tcrossprod(lam[, "g"]) + tcrossprod(lam[, c("F1", "F2", "F3")])
  d <- diag(std$theta)
  Th <- rc_theta(std$theta)

  res <- efa_reliability(fit_rc, g_name = "g")
  get <- function(x, coef, fac) x$value[x$coefficient == coef & x$factor == fac]
  i1 <- seq_len(6)

  expect_equal(get(res, "omega_total", "g"), sum(common) / (sum(common) + sum(Th)))
  expect_equal(get(res, "omega_total", "F1"),
               sum(common[i1, i1]) / (sum(common[i1, i1]) + sum(Th[i1, i1])))
  # Alpha comes from the sample correlations, which this fit of the population matrix
  # reproduces.
  expect_equal(get(res, "alpha", "g"), 18 / 17 * (1 - 18 / sum(common + Th)))
  expect_equal(get(res, "alpha", "F1"),
               6 / 5 * (1 - 6 / sum((common + Th)[i1, i1])))

  # Not an identity the uncorrected arithmetic also satisfies: dropping the off-diagonal
  # moves the subscale omega by more than .04 and the alpha by more than .01.
  expect_gt(abs(get(res, "omega_total", "F1") -
                sum(common[i1, i1]) / (sum(common[i1, i1]) + sum(diag(Th)[i1]))), 0.04)
  expect_gt(abs(get(res, "alpha", "F1") -
                6 / 5 * (1 - 6 / sum((common + diag(d))[i1, i1]))), 0.01)

  # The whole scale reproduces the population value the fit was built from.
  expect_equal(get(res, "omega_total", "g"), sum(rc$common) / sum(rc$Sigma),
               tolerance = 1e-6)

  # OMEGA() reaches the core through its own front end and is corrected with it.
  om <- OMEGA(fit_rc, g_name = "g")
  expect_equal(unname(om["g", "tot"]), get(res, "omega_total", "g"))
  expect_equal(unname(om["F1", "tot"]), get(res, "omega_total", "F1"))

  # A second-order fit reaches the same expression after the Schmid-Leiman transform.
  fit_ho <- suppressWarnings(lavaan::cfa(paste(rc$second_order, "V1 ~~ V2", sep = "\n"),
                                         sample.cov = rc$Sigma, sample.nobs = 1000,
                                         estimator = "ml", sample.cov.rescale = FALSE))
  res_ho <- efa_reliability(fit_ho, g_name = "g")
  sh <- suppressWarnings(lavaan::lavInspect(fit_ho, "std"))
  fo <- c("F1", "F2", "F3")
  L1 <- sh$lambda[, fo]
  # The Schmid-Leiman columns, written out rather than taken from the package's own helper,
  # so the expected value is derived independently of the code under test.
  sl <- tcrossprod(L1 %*% sh$beta[fo, "g"]) +
    tcrossprod(L1 %*% diag(sqrt(diag(sh$psi)[fo])))
  expect_equal(get(res_ho, "omega_total", "g"),
               sum(sl) / (sum(sl) + sum(rc_theta(sh$theta))))

  # Multiple groups are corrected per group, each from its own residual covariances.
  fit_gr <- suppressWarnings(lavaan::cfa(paste(rc$bifactor, "V1 ~~ V2", sep = "\n"),
                                         sample.cov = list(rc$Sigma, rc$Sigma),
                                         sample.nobs = c(1000, 1000), estimator = "ml",
                                         orthogonal = TRUE, sample.cov.rescale = FALSE))
  res_gr <- efa_reliability(fit_gr, g_name = "g")
  tot_gr <- res_gr$value[res_gr$coefficient == "omega_total" & res_gr$factor == "F1"]
  expect_length(tot_gr, 2L)
  # Each block against its own group's residual covariances, not against the other's: the
  # two groups are fitted separately, so their parameters agree only to optimizer tolerance.
  std_gr <- suppressWarnings(lavaan::lavInspect(fit_gr, "std",
                                                drop.list.single.group = FALSE))
  for (k in seq_along(std_gr)) {
    lam_k <- std_gr[[k]]$lambda
    common_k <- tcrossprod(lam_k[, "g"]) + tcrossprod(lam_k[, c("F1", "F2", "F3")])
    Th_k <- rc_theta(std_gr[[k]]$theta)
    expect_equal(tot_gr[k],
                 sum(common_k[i1, i1]) / (sum(common_k[i1, i1]) + sum(Th_k[i1, i1])))
    expect_gt(abs(tot_gr[k] - sum(common_k[i1, i1]) /
                    (sum(common_k[i1, i1]) + sum(diag(Th_k)[i1]))), 0.01)
  }

  # And the correction is confined to fits that have residual covariances: with a diagonal
  # Theta the composite variance stays the loading-and-uniqueness expression it always was.
  fit_plain <- suppressWarnings(lavaan::cfa(rc$bifactor, sample.cov = rc$Sigma,
                                            sample.nobs = 1000,
                                            estimator = "ml", orthogonal = TRUE,
                                            sample.cov.rescale = FALSE))
  sp <- suppressWarnings(lavaan::lavInspect(fit_plain, "std"))
  cp <- tcrossprod(sp$lambda[, "g"]) + tcrossprod(sp$lambda[, c("F1", "F2", "F3")])
  res_plain <- efa_reliability(fit_plain, g_name = "g")
  expect_equal(get(res_plain, "omega_total", "g"),
               sum(cp) / (sum(cp) + sum(diag(sp$theta))))
  expect_equal(get(res_plain, "omega_total", "F1"),
               sum(cp[i1, i1]) / (sum(cp[i1, i1]) + sum(diag(sp$theta)[i1])))
})

test_that("the residual-covariance correction reaches every lavaan spec shape", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # The lavaan adapter builds three spec shapes, and each has to carry the model-implied
  # correlation matrix. The block above covers the bifactor and second-order one; these are
  # the other two, built at their own sites.
  i1 <- seq_len(6)
  get <- function(x, coef, fac) x$value[x$coefficient == coef & x$factor == fac]

  cf <- suppressWarnings(lavaan::cfa(paste(rc$correlated, "V1 ~~ V2", sep = "\n"),
                                     sample.cov = rc$Sigma, sample.nobs = 1000,
                                     estimator = "ml", sample.cov.rescale = FALSE))
  s_cf <- suppressWarnings(lavaan::lavInspect(cf, "std"))
  common_cf <- s_cf$lambda %*% s_cf$psi %*% t(s_cf$lambda)
  Th_cf <- rc_theta(s_cf$theta)
  res_cf <- efa_reliability(cf)
  expect_equal(get(res_cf, "omega_total", "F1"),
               sum(common_cf[i1, i1]) / (sum(common_cf[i1, i1]) + sum(Th_cf[i1, i1])))
  expect_gt(abs(get(res_cf, "omega_total", "F1") - sum(common_cf[i1, i1]) /
                  (sum(common_cf[i1, i1]) + sum(diag(Th_cf)[i1]))), 0.02)

  # A single factor is normalized to its own spec, which rebuilds the list and so has to
  # carry the matrix over rather than drop it.
  sf <- suppressWarnings(lavaan::cfa(paste(rc$single, "V1 ~~ V2", sep = "\n"),
                                     sample.cov = rc$Sigma, sample.nobs = 1000,
                                     estimator = "ml", sample.cov.rescale = FALSE))
  s_sf <- suppressWarnings(lavaan::lavInspect(sf, "std"))
  common_sf <- tcrossprod(s_sf$lambda[, 1])
  Th_sf <- rc_theta(s_sf$theta)
  res_sf <- efa_reliability(sf)
  tot_sf <- res_sf$value[res_sf$coefficient == "omega_total"]
  expect_equal(tot_sf, sum(common_sf) / (sum(common_sf) + sum(Th_sf)))
  expect_gt(abs(tot_sf - sum(common_sf) / (sum(common_sf) + sum(diag(Th_sf)))), 0.005)
  # OMEGA()'s single-factor vector is corrected with it.
  expect_equal(unname(suppressMessages(OMEGA(sf))["Omega"]), tot_sf)
})

test_that("the correlated-residual coefficients match semTools", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("semTools")
  # An independent implementation of the same model-based omega. semTools::compRelSEM()
  # counts the residual covariances in the composite variance, which is the quantity under
  # test here; obs.var = FALSE selects the model-implied total variance it is defined on.
  res <- efa_reliability(rc_fit_bifactor, g_name = "g")
  ref <- unlist(semTools::compRelSEM(rc_fit_bifactor, obs.var = FALSE,
                                     return.total = TRUE))

  get <- function(fac) res$value[res$coefficient == "omega_total" & res$factor == fac]
  expect_equal(get("g"), unname(ref[".TOTAL."]), tolerance = 1e-6)
  for (f in c("F1", "F2", "F3")) {
    expect_equal(get(f), unname(ref[f]), tolerance = 1e-6)
  }
})

test_that("a lavaan correlated-factors fit is scored as the oblique solution it is", {
  skip_if_not_installed("lavaan")
  mod <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
          F3 =~ V13 + V14 + V15 + V16 + V17 + V18'
  fit <- suppressWarnings(lavaan::cfa(mod, sample.cov = test_models$baseline$cormat,
                                      sample.nobs = 500, estimator = "ml"))

  expect_no_message(res <- efa_reliability(fit))

  # The correlated-factors menu: the coefficients a solution with no general factor does
  # not define are omitted, not returned as the zeros the arithmetic would give.
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))
  expect_false(any(res$coefficient == "H" & res$factor == "total"))
  expect_true(all(is.na(res$group)))
  expect_identical(attr(res, "settings"), list(variance = "sums_load",
                                               no_general = TRUE, metric = "standardized"))

  # `g_name` names a general factor, which this fit has none of: it is read from the
  # structure, so naming one of the ordinary factors changes nothing.
  expect_equal(efa_reliability(fit, g_name = "F1"), res)

  # A multiple-group fit is scored per group, as the supported shapes are.
  fit_gr <- suppressWarnings(lavaan::cfa(mod, sample.cov =
    list(test_models$baseline$cormat, test_models$baseline$cormat),
    sample.nobs = c(500, 500), estimator = "ml"))
  res_gr <- efa_reliability(fit_gr, group_names = c("Young", "Old"))
  expect_identical(unique(res_gr$group), c("Young", "Old"))
  expect_setequal(res_gr$coefficient, c("omega_total", "alpha", "H"))

  # OMEGA() keeps its own surface: its wide per-factor output reports the general
  # factor's omega hierarchical, ECV, and PUC, which this fit does not define.
  expect_error(OMEGA(fit), class = "efa_reliability_invalid_lavaan")
  expect_error(OMEGA(fit, g_name = "F1"), class = "efa_reliability_invalid_lavaan")

  # The values are the model-implied ones, as for every lavaan input: the composite's
  # common variance Lambda Psi Lambda' over that variance plus the residual variances.
  skip_on_cran()
  std <- suppressWarnings(lavaan::lavInspect(fit, "std",
                                             drop.list.single.group = FALSE))[[1]]
  common <- std$lambda %*% std$psi %*% t(std$lambda)
  expect_equal(res$value[res$coefficient == "omega_total" & res$factor == "total"],
               sum(common) / (sum(common) + sum(diag(std$theta))))
  # Ignoring the factor correlations would give a materially different value, so the
  # identity above is not one the orthogonal reading would also satisfy.
  expect_false(isTRUE(all.equal(sum(common), sum(tcrossprod(std$lambda)))))
})

test_that("a correlated-factors fit with cross-loadings is scored, and matches semTools", {
  skip_if_not_installed("lavaan")
  # Without a factor named `g_name`, a variable on two factors is a cross-loading, not a
  # sign of a bifactor model. Each composite holds the variables that load on its factor.
  mod <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6 + V7
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
          F3 =~ V13 + V14 + V15 + V16 + V17 + V18'
  fit <- suppressWarnings(lavaan::cfa(mod, sample.cov = test_models$baseline$cormat,
                                      sample.nobs = 500, estimator = "ml"))
  res <- efa_reliability(fit)
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))
  expect_identical(sum(attr(res, "factor_map")[, "F1"]), 7L)

  skip_on_cran()
  skip_if_not_installed("semTools")
  # semTools counts all common factors as true score, as omega total does.
  ref <- unlist(semTools::compRelSEM(fit, obs.var = FALSE))
  for (f in c("F1", "F2", "F3")) {
    expect_equal(res$value[res$coefficient == "omega_total" & res$factor == f],
                 unname(ref[f]), tolerance = 1e-6)
  }
})

test_that("a bifactor fit needs its general factor named and uncorrelated factors", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  bi <- function(g, orthogonal) {
    suppressWarnings(lavaan::cfa(
      paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6
             F2 =~ V7 + V8 + V9 + V10 + V11 + V12
             F3 =~ V13 + V14 + V15 + V16 + V17 + V18\n', g, '=~',
            paste(paste0("V", 1:18), collapse = " + ")),
      sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml",
      orthogonal = orthogonal))
  }

  # A factor that loads on every variable, next to factors that do not, is a general factor
  # under another name, so the fit is refused rather than scored as correlated factors.
  fit_G <- bi("G", TRUE)
  expect_error(efa_reliability(fit_G), class = "efa_reliability_g_name")
  expect_true(any(efa_reliability(fit_G, g_name = "G")$coefficient == "omega_hierarchical"))

  # So is one that misses a variable but shares variables with every other factor, all of
  # them uncorrelated.
  fit_G17 <- suppressWarnings(lavaan::cfa(
    paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6
           F2 =~ V7 + V8 + V9 + V10 + V11 + V12
           F3 =~ V13 + V14 + V15 + V16 + V17 + V18
           G =~', paste(paste0("V", 1:17), collapse = " + ")),
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml",
    orthogonal = TRUE))
  expect_error(efa_reliability(fit_G17), class = "efa_reliability_g_name")

  # An ordinary factor named "g" in a correlated-factors model is not a general factor when
  # no variable loads on it and on another factor.
  fit_cf <- suppressWarnings(lavaan::cfa(
    'F1 =~ V1 + V2 + V3 + V4 + V5 + V6 + V13
     g =~ V7 + V8 + V9 + V10 + V11 + V12
     F3 =~ V13 + V14 + V15 + V16 + V17 + V18',
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml"))
  expect_setequal(efa_reliability(fit_cf)$coefficient, c("omega_total", "alpha", "H"))

  # A bifactor whose factors were left correlated does not partition a composite's
  # variance, and is refused.
  expect_error(efa_reliability(bi("g", FALSE), g_name = "g"),
               class = "efa_reliability_correlated_factors")
})

test_that("an ESEM fit is mapped by the largest loading of each variable", {
  withr::local_seed(1)
  skip_on_cran()
  skip_if_not_installed("lavaan", "0.6-13")
  # All loadings are free, so the non-zero pattern would put every variable in every
  # composite.
  fit <- suppressWarnings(lavaan::cfa(
    paste('efa("e")*F1 + efa("e")*F2 + efa("e")*F3 =~',
          paste(paste0("V", 1:18), collapse = " + ")),
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, rotation = "geomin"))
  res <- efa_reliability(fit)
  expect_true(all(rowSums(attr(res, "factor_map")) == 1))
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))

  # Next to a confirmatory factor, the block keeps its own rule and the factor its pattern.
  fit_mix <- suppressWarnings(lavaan::cfa(
    paste('efa("e")*F1 + efa("e")*F2 =~', paste(paste0("V", 1:12), collapse = " + "),
          '\nF3 =~', paste(paste0("V", 13:18), collapse = " + ")),
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, rotation = "geomin"))
  map <- attr(efa_reliability(fit_mix), "factor_map")
  expect_true(all(rowSums(map[1:12, c("F1", "F2")]) == 1))
  expect_identical(unname(map[, "F3"]), rep(c(FALSE, TRUE), c(12, 6)))
})

test_that("a lavaan Heywood case warns, and a non-positive factor variance is refused", {
  skip_if_not_installed("lavaan")
  items <- paste(paste0("V", 1:18), collapse = " + ")
  # A population whose first loading is above 1, so its residual variance is negative.
  lam <- c(1.03, rep(.6, 17))
  R <- tcrossprod(lam)
  diag(R) <- 1
  dimnames(R) <- list(paste0("V", 1:18), paste0("V", 1:18))
  hw <- suppressWarnings(lavaan::cfa(paste("F =~", items), sample.cov = R,
                                     sample.nobs = 500, estimator = "ml"))
  expect_warning(efa_reliability(hw), class = "efa_reliability_heywood")

  # Correlated group factors and cross-loadings next to a general factor drive a factor
  # variance below 0 on this fixture.
  neg <- suppressWarnings(lavaan::cfa(
    paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6 + V17
           F2 =~ V7 + V8 + V9 + V10 + V11 + V12 + V2
           F3 =~ V13 + V14 + V15 + V16 + V17 + V18 + V10
           g =~', items),
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml"))
  expect_error(efa_reliability(neg), class = "efa_reliability_factor_heywood")
})

test_that("a lavaan variance fixed at 0 is not taken as a Heywood case", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  fit2 <- function(model, ...) {
    suppressWarnings(lavaan::cfa(model, sample.cov = test_models$baseline$cormat,
                                 sample.nobs = 500, ...))
  }
  F12 <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
         '
  F3 <- 'F3 =~ V13 + V14 + V15 + V16 + V17 + V18
        '

  # A single indicator without measurement error: its composite has a reliability of 1.
  single <- fit2(paste(F12, 'F3 =~ V13\nV13 ~~ 0*V13\ng =~ F1 + F2 + F3'))
  expect_no_warning(rel <- efa_reliability(single), class = "efa_reliability_heywood")
  tot_F3 <- function(r) r$value[r$coefficient == "omega_total" & r$factor == "F3"]
  expect_equal(tot_F3(rel), 1, tolerance = 1e-8)
  bif <- fit2(paste('g =~', paste(paste0("V", 1:18), collapse = " + "), '\n', F12, F3,
                    'V5 ~~ 0*V5'), orthogonal = TRUE, std.lv = TRUE)
  expect_no_warning(efa_reliability(bif), class = "efa_reliability_heywood")
  # A factor with a variable free of error is measured without error: H is 1.
  one <- fit2('F =~ V1 + V2 + V3 + V4 + V5 + V6\nV1 ~~ 0*V1')
  rel <- efa_reliability(one)
  expect_equal(rel$value[rel$coefficient == "H"], 1, tolerance = 1e-8)

  # A first-order factor without a disturbance has an empty group factor, which has no rows.
  no_dist <- fit2(paste(F12, F3, 'F3 ~~ 0*F3\ng =~ F1 + F2 + F3'))
  expect_warning(rel <- efa_reliability(no_dist), class = "efa_omega_empty_factor")
  expect_length(tot_F3(rel), 0)

  # A fixed negative residual variance is still a Heywood case. A factor variance fixed at 0
  # (with fixed loadings and covariances, so that the model is identified) leaves no
  # standardized solution.
  expect_warning(efa_reliability(fit2(paste(F12, F3, 'V13 ~~ -0.01*V13\ng =~ F1 + F2 + F3'))),
                 class = "efa_reliability_heywood")
  zero_f3 <- fit2(paste(F12, 'F3 =~ 1*V13 + 1*V14 + 1*V15 + 1*V16 + 1*V17 + 1*V18
                               F3 ~~ 0*F3 + 0*F1 + 0*F2'))
  expect_error(efa_reliability(zero_f3), class = "efa_reliability_na_loadings")
})

test_that("a lavaan single-factor fit surfaces omega total, alpha, and H", {
  skip_if_not_installed("lavaan")
  fit <- suppressWarnings(lavaan::cfa(
    'g =~ V1 + V2 + V3 + V4 + V5 + V6 + V7 + V8 + V9 + V10 + V11 + V12 +
          V13 + V14 + V15 + V16 + V17 + V18',
    sample.cov = test_models$baseline$cormat, sample.nobs = 500,
    estimator = "ml", orthogonal = TRUE))

  expect_no_message(res <- efa_reliability(fit, g_name = "g"))
  expect_null(attr(res, "factor_map"))
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))
  expect_true(all(res$factor == "g"))
  get <- function(coef) res$value[res$coefficient == coef]

  # Alpha assumes essential tau-equivalence, which is nested in a one-factor model, so it
  # is defined here and requesting it returns it instead of reporting it undefined.
  expect_no_message(sel <- efa_reliability(fit, g_name = "g", coefficients = "alpha"))
  expect_identical(nrow(sel), 1L)
  expect_equal(sel$value, get("alpha"))

  # The coefficients a single factor genuinely does not define still report as undefined.
  expect_message(efa_reliability(fit, g_name = "g", coefficients = "omega_subscale"),
                 class = "efa_reliability_coef_undefined")

  # Omega total is the loading sum over that sum plus the residual variances, and the H index
  # is over the loadings. Alpha needs no model: it comes from the sample correlations.
  skip_on_cran()
  std <- suppressWarnings(lavaan::lavInspect(fit, "std",
                                             drop.list.single.group = FALSE))[[1]]
  lambda <- std$lambda[, 1]
  theta <- diag(std$theta)
  k <- length(lambda)
  R <- test_models$baseline$cormat
  expect_equal(get("omega_total"), sum(lambda)^2 / (sum(lambda)^2 + sum(theta)))
  expect_equal(get("alpha"), k / (k - 1) * (1 - k / sum(R)))
  expect_equal(get("H"), 1 / (1 + 1 / sum(lambda^2 / (1 - lambda^2))))
})

test_that("every input route scores one and the same one-factor solution alike", {
  skip_if_not_installed("lavaan")

  # One solution, handed in four ways. It is scored against its own model-implied
  # correlation matrix, which a one-factor model reproduces exactly: lavaan then recovers
  # the loadings the EFA already has, and the observed and model-implied total variances
  # coincide, so the input route is the only difference left between the four results.
  cm <- test_models$baseline$cormat
  vn <- rownames(cm)
  fit_efa <- efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF")
  L <- as.numeric(unclass(fit_efa$unrot_loadings))
  u2 <- 1 - L^2
  L_col <- matrix(L, ncol = 1, dimnames = list(vn, NULL))
  R_imp <- tcrossprod(L) + diag(u2)
  dimnames(R_imp) <- dimnames(cm)

  fit_lav <- suppressWarnings(lavaan::cfa(
    paste("g =~", paste(vn, collapse = " + ")),
    sample.cov = R_imp, sample.nobs = 500, estimator = "ml"))

  routes <- list(
    efa_fit = efa_reliability(fit_efa, cormat = R_imp),
    matrix  = efa_reliability(L_col, cormat = R_imp),
    manual  = rel_components(NULL, var_names = vn, g_load = rep(0, length(L)),
                             s_load = L_col, u2 = u2, phi = matrix(1, 1, 1),
                             cormat = R_imp),
    lavaan  = efa_reliability(fit_lav, g_name = "g"))

  # Every route reaches the same menu -- what one factor defines, and nothing else -- on the
  # one row a single-factor solution has, which is its general-factor row whatever the input
  # calls the factor.
  for (route in routes) {
    expect_setequal(route$coefficient, c("omega_total", "alpha", "H"))
    expect_true(all(route$level == "general"))
    expect_identical(length(unique(route$factor)), 1L)
  }

  # The label is the name the input gives the factor: the EFA's own column label, the name
  # lavaan's model syntax gives it, and -- for the two routes that name it nothing -- the
  # default first-factor label, which the EFA's happens to be as well. Not "g", which would
  # claim a general factor over group factors this solution has none of.
  expect_identical(unique(routes$efa_fit$factor),
                   colnames(unclass(fit_efa$unrot_loadings)))
  expect_identical(unique(routes$efa_fit$factor), "F1")
  expect_identical(unique(routes$matrix$factor), "F1")
  expect_identical(unique(routes$manual$factor), "F1")
  expect_identical(unique(routes$lavaan$factor), "g")   # the model calls it "g"

  # ... and the same values, not only the same coefficient names.
  vals <- function(x) stats::setNames(x$value, x$coefficient)
  expect_equal(vals(routes$matrix), vals(routes$efa_fit))
  expect_equal(vals(routes$manual), vals(routes$efa_fit))

  # The agreement is on the right numbers: each coefficient is what its definition gives
  # for this solution, so the routes that match do not share a bug.
  k <- length(L)
  expect_equal(vals(routes$efa_fit)[["omega_total"]], sum(L)^2 / (sum(L)^2 + sum(u2)))
  expect_equal(vals(routes$efa_fit)[["alpha"]],
               k / (k - 1) * (1 - sum(diag(R_imp)) / sum(R_imp)))
  expect_equal(vals(routes$efa_fit)[["H"]], 1 / (1 + 1 / sum(L^2 / (1 - L^2))))

  # lavaan re-estimates the solution rather than being handed it, so it agrees to the
  # precision of its own ML fit of a model this matrix satisfies exactly.
  skip_on_cran()
  expect_equal(vals(routes$lavaan), vals(routes$efa_fit), tolerance = 1e-6)
})

test_that("a one-column loading matrix is scored, not refused as a pattern matrix", {
  # The refusal of an ordinary loading matrix asks the caller either for the factor
  # intercorrelations or for a hierarchy, and a solution with one factor has neither to
  # give: one factor has no correlations with other factors, and one column is no
  # hierarchy for it to be mistaken for. So a one-column matrix is read as the single
  # factor it is, whether or not it carries the loading class of the solution it came
  # from -- which is what a one-factor `efa_fit()` object's loadings do carry.
  cm <- test_models$baseline$cormat
  fit <- efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF")
  L <- fit$unrot_loadings
  expect_s3_class(L, "efa_loadings")

  expect_no_message(res <- efa_reliability(L, cormat = cm))
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))
  expect_identical(unique(res$factor), "F1")

  # The class diverts nothing: the same matrix stripped of it takes the same route, and
  # the object the matrix came from reaches the same coefficients through its own adapter.
  expect_identical(res, efa_reliability(unclass(L), cormat = cm))
  expect_equal(res, efa_reliability(fit))
  # The superseded loading class is read the same way.
  L_old <- unclass(L)
  class(L_old) <- "LOADINGS"
  expect_identical(efa_reliability(L_old, cormat = cm), res)

  # Nor does it divert the model-implied correlation matrix the bare-matrix route falls
  # back to when `cormat` is absent, or either variance convention.
  expect_identical(efa_reliability(L),
                   efa_reliability(unclass(L)))
  expect_identical(efa_reliability(L, variance = "sums_load"),
                   efa_reliability(unclass(L), variance = "sums_load"))

  # A single factor's Phi can only be the 1 x 1 identity, which says nothing about the
  # solution, so the route that reads the matrix as a correlated-factors one lands on the
  # same single factor and the same coefficients.
  expect_equal(efa_reliability(L, phi = matrix(1, 1, 1), cormat = cm),
               res)

  # The exemption stops at one column: with two or more, nothing still says whether they
  # are a hierarchy or correlated factors, and the matrix is refused as before.
  two_col <- unclass(efa_mod$rot_loadings)[, 1:2, drop = FALSE]
  class(two_col) <- c("efa_loadings", "LOADINGS")
  expect_error(efa_reliability(two_col, cormat = cm),
               class = "efa_reliability_pattern_matrix")
})

test_that("a fac_names with the wrong number of names is refused", {
  # One label per factor. Too few or too many otherwise reach rownames() on the coefficient
  # matrix and fail there in base R's terms -- an error that names neither the argument nor
  # the count it needed, and that is localized on a non-English machine.
  expect_error(efa_reliability(sl_mod, factor_map = fc, fac_names = c("A", "B")),
               class = "efa_reliability_fac_names_length")
  expect_error(efa_reliability(sl_mod, factor_map = fc,
                               fac_names = c("A", "B", "C", "D")),
               class = "efa_reliability_fac_names_length")
  expect_error(efa_reliability(efa_mod, cormat = test_models$baseline$cormat,
                               fac_names = c("A", "B")),
               class = "efa_reliability_fac_names_length")
  # One name per group factor is what the solution has, so it is accepted and used.
  named <- efa_reliability(sl_mod, factor_map = fc, fac_names = c("A", "B", "C"))
  expect_setequal(unique(named$factor), c("g", "A", "B", "C"))

  # A single-factor solution has one factor to name, and the general-factor row is not one
  # of them -- so two names are as wrong here as they are above, and are refused rather
  # than dropped in favour of the default label.
  cm <- test_models$baseline$cormat
  fit1 <- efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF")
  expect_error(efa_reliability(fit1, fac_names = c("A", "B")),
               class = "efa_reliability_fac_names_length")
  expect_error(efa_reliability(fit1$unrot_loadings, cormat = cm,
                                                fac_names = character(0)),
               class = "efa_reliability_fac_names_length")
  expect_identical(unique(efa_reliability(fit1, fac_names = "Impulsivity")$factor), "Impulsivity")
})

test_that("fac_names labels the one factor of a single-factor solution", {
  cm <- test_models$baseline$cormat
  vn <- rownames(cm)
  L <- as.numeric(unclass(efa_fit(cm, n_obs = 500, n_factors = 1,
                                  estimator = "PAF")$unrot_loadings))
  L_col <- matrix(L, ncol = 1, dimnames = list(vn, NULL))
  manual <- function(...) rel_components(
    NULL, var_names = vn, g_load = rep(0, length(L)), s_load = L_col,
    u2 = 1 - L^2, cormat = cm, ...)

  named <- manual(fac_names = "Impulsivity")
  expect_identical(unique(named$factor), "Impulsivity")
  # Still the whole-scale row: there are no group factors for it to be distinguished from,
  # which is why omega subscale is not among the coefficients.
  expect_true(all(named$level == "general"))
  expect_setequal(named$coefficient, c("omega_total", "alpha", "H"))
  # Only the label changes with it.
  expect_equal(named$value, manual()$value)

  # Named nothing, the factor takes the default first-factor label rather than "g", which
  # would claim a general factor over group factors a single-factor solution has none of.
  # The manual route's own default is the bare column position, which is not a name.
  expect_identical(unique(manual()$factor), "F1")
  expect_identical(unique(efa_reliability(L_col, cormat = cm)$factor), "F1")
  # A name that happens to be a digit is still a name.
  expect_identical(unique(manual(fac_names = "1")$factor), "1")

  # A one-column matrix names its factor on the only column it has, which is read as the
  # general one; that name reaches the label, so the matrix and the components agree.
  named_col <- L_col
  colnames(named_col) <- "Impulsivity"
  expect_identical(
    unique(efa_reliability(named_col, cormat = cm)$factor),
    unique(named$factor))
})

test_that("a general factor with one group factor is two factors, not one", {
  # The single-factor reading keys on how many factors a solution has, not on how many
  # columns any one slot holds: a bifactor solution with a single group factor still has
  # two, and keeps the coefficients that decompose a composite into them.
  L <- cbind(g = rep(0.5, 6), F1 = c(rep(0.4, 3), rep(0, 3)))
  rownames(L) <- paste0("V", 1:6)
  expect_no_message(efa_reliability(L))
  res <- efa_reliability(L)
  expect_setequal(unique(res$factor), c("g", "F1"))
  expect_true(any(res$coefficient == "omega_hierarchical"))
  expect_true(any(res$coefficient == "omega_subscale"))
})

test_that("a one-factor efa_fit() is scored, whether or not a rotation was asked for", {
  cm <- test_models$baseline$cormat
  fit <- efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF")

  expect_no_message(res <- efa_reliability(fit))
  expect_setequal(res$coefficient, c("omega_total", "alpha", "H"))

  # A single factor cannot be rotated, so asking for a rotation changes neither the
  # solution nor its coefficients -- the unrotated loadings are read either way.
  rot <- suppressWarnings(suppressMessages(
    efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF", rotation = "promax")))
  expect_equal(efa_reliability(rot), res)

  # Scored against the object's own correlation matrix, as an oblique solution is.
  L <- as.numeric(unclass(fit$unrot_loadings))
  expect_equal(res$value[res$coefficient == "omega_total"],
               sum(tcrossprod(L)) / sum(cm))

})

test_that("an efa_fit() solution is scored per its rotation", {
  withr::local_seed(1)
  cm <- test_models$baseline$cormat
  fit <- function(rotation, k = 3) {
    efa_fit(cm, n_obs = 500, n_factors = k, estimator = "PAF", rotation = rotation)
  }
  tot <- function(x) x$value[x$coefficient == "omega_total" & x$level != "group"]

  # An orthogonal solution is a correlated-factors one with Phi = I. The whole-scale omega
  # total does not depend on the rotation, so it equals the oblique one.
  orth <- efa_reliability(fit("varimax"))
  obl <- efa_reliability(fit("promax"))
  expect_setequal(orth$coefficient, c("omega_total", "alpha", "H"))
  expect_equal(tot(orth), tot(obl), tolerance = 1e-8)

  # An orthogonal bifactor rotation is a bifactor solution: the bifactor menu, and the
  # same coefficients as its loading matrix.
  bif <- fit("bifactorT", 4)
  res_bif <- efa_reliability(bif)
  expect_true(all(c("omega_hierarchical", "ECV", "PUC") %in% res_bif$coefficient))
  expect_equal(res_bif, efa_reliability(unclass(bif$rot_loadings), cormat = cm))

  # The general factor is the first factor, also when a strong group factor has the larger
  # sum of squares.
  L <- matrix(0, 18, 4)
  L[, 1] <- .40
  L[1:6, 2] <- .75; L[7:12, 3] <- .30; L[13:18, 4] <- .30
  R <- tcrossprod(L)
  diag(R) <- 1
  dimnames(R) <- list(paste0("V", 1:18), paste0("V", 1:18))
  pop <- efa_fit(R, n_obs = 1000, n_factors = 4, estimator = "ML", rotation = "bifactorT", seed = 1)
  Lp <- unclass(pop$rot_loadings)
  expect_gt(max(colSums(Lp[, -1]^2)), sum(Lp[, 1]^2))
  h <- efa_reliability(pop)
  expect_equal(h$value[h$coefficient == "omega_hierarchical" & h$level == "general"],
               sum(Lp[, 1])^2 / sum(R))

  # A general factor without a loading on one variable is still the general factor.
  L <- cbind(c(0, rep(.6, 11)), kronecker(diag(3), rep(.5, 4)))
  S <- tcrossprod(L)
  diag(S) <- 1
  X <- withr::with_seed(21, matrix(stats::rnorm(500 * 12), 500) %*% chol(S))
  colnames(X) <- paste0("V", 1:12)
  h <- efa_reliability(efa_fit(X, n_factors = 4, estimator = "ULS", rotation = "bifactorT",
                               seed = 1))
  expect_equal(h$value[h$coefficient == "omega_hierarchical" & h$level == "general"],
               sum(L[, 1])^2 / sum(S), tolerance = .05)

  # Correlated group factors and an unrotated multi-factor solution are refused.
  expect_error(efa_reliability(fit("bifactorQ", 4)),
               class = "efa_reliability_bifactor_oblique")
  expect_error(efa_reliability(fit("none")), class = "efa_reliability_not_rotated")
})

test_that("the one-factor menu does not depend on the variance convention", {
  # The two conventions are two total-variance denominators, not two coefficient menus:
  # they move omega total and leave the set of coefficients a single factor defines alone.
  fit <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 1, estimator = "PAF")
  corr <- efa_reliability(fit, variance = "correlation")
  sums <- efa_reliability(fit, variance = "sums_load")

  expect_setequal(corr$coefficient, sums$coefficient)
  expect_setequal(corr$coefficient, c("omega_total", "alpha", "H"))
  # Not vacuous: the denominators genuinely differ, the solution not reproducing the
  # observed correlations exactly.
  expect_false(isTRUE(all.equal(corr$value[corr$coefficient == "omega_total"],
                                sums$value[sums$coefficient == "omega_total"])))
})

test_that("the single-factor alpha is standardized alpha", {
  # An external check of alpha in the single-factor menu: alpha is a closed-form function
  # of the correlation matrix, so psych needs no factor solution here.
  skip_on_cran()
  skip_if_not_installed("psych")
  cm <- test_models$baseline$cormat
  fit <- efa_fit(cm, n_obs = 500, n_factors = 1, estimator = "PAF")
  res <- efa_reliability(fit)
  expect_equal(res$value[res$coefficient == "alpha"],
               suppressWarnings(psych::alpha(cm, n.obs = 500))$total$std.alpha,
               tolerance = 1e-8)
})

test_that("a lavaan second-order fit is scored as its Schmid-Leiman solution", {
  skip_if_not_installed("lavaan")
  fit <- suppressWarnings(lavaan::cfa(
    'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
     F2 =~ V7 + V8 + V9 + V10 + V11 + V12
     F3 =~ V13 + V14 + V15 + V16 + V17 + V18
     g =~ F1 + F2 + F3',
    sample.cov = test_models$baseline$cormat, sample.nobs = 500, estimator = "ml"))
  expect_no_message(res <- efa_reliability(fit, g_name = "g"))
  expect_true(all(c("omega_hierarchical", "ECV", "PUC") %in% res$coefficient))
  om <- suppressMessages(OMEGA(fit, g_name = "g"))
  expect_equal(res$value[res$coefficient == "omega_hierarchical" & res$factor == "g"],
               unname(om["g", "hier"]))
  # Its general factor is found by name only.
  expect_error(efa_reliability(fit, g_name = "G"), class = "efa_reliability_g_name")
})

test_that("lavaan fits with observed covariates are scored without them", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  items <- paste0("x", 1:9)
  grp <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9"
  so <- paste(grp, "g =~ visual + textual + speed", sep = "\n")
  bf <- paste(grp, "g =~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9", sep = "\n")
  fit_with <- function(mod, extra, ...) {
    suppressWarnings(lavaan::cfa(paste(mod, extra, sep = "\n"),
                                 data = lavaan::HolzingerSwineford1939, std.lv = TRUE, ...))
  }
  # Whole-scale omega of the raw sum score from the unstandardized estimates and the total
  # model-implied covariances of the items (with `conditional.x = TRUE`, lavaan gives them
  # conditional on the covariates).
  oracle <- function(fit) {
    items <- lavaan::lavNames(fit, "ov.ind")
    est <- lavaan::lavInspect(fit, "est")
    m <- lavaan::lavInspect(fit, "implied")
    S <- if (is.null(m$res.cov)) m$cov else m$res.cov + m$res.slopes %*% m$cov.x %*% t(m$res.slopes)
    lv <- lavaan::lavNames(fit, "lv.regular")
    cov_lv <- lavaan::lavInspect(fit, "cov.lv")[lv, lv]
    L <- est$lambda[items, lv, drop = FALSE]
    fac <- setdiff(lv, "g")
    l_g <- if ("g" %in% lv) {
      L[, "g"] + if (is.null(est$beta)) 0 else L[, fac] %*% est$beta[fac, "g"]
    }
    c(omega_total = sum(L %*% cov_lv %*% t(L)),
      omega_hierarchical = if (!is.null(l_g)) sum(l_g)^2 * cov_lv["g", "g"]) /
      sum(S[items, items])
  }
  whole <- function(res) {
    w <- res[res$level %in% c("general", "total") &
               res$coefficient %in% c("omega_total", "omega_hierarchical"), ]
    stats::setNames(w$value, w$coefficient)
  }

  # Covariates of the general factor (also non-exogenous ones), outcomes of the factors, and
  # a covariance of an item with an observed variable; no false Heywood warning.
  for (extra in c("g ~ ageyr", "g ~ ageyr + grade\nageyr ~~ grade", "ageyr ~ g",
                  "ageyr ~ visual", "x1 ~~ ageyr")) {
    fit <- fit_with(so, extra)
    expect_no_warning(res <- efa_reliability(fit))
    expect_equal(whole(res), oracle(fit), tolerance = 1e-6, label = extra)
    expect_identical(rownames(attr(res, "factor_map")), items)
  }
  fit <- fit_with(so, "g ~ ageyr", conditional.x = TRUE)
  expect_equal(whole(efa_reliability(fit)), oracle(fit), tolerance = 1e-6)
  # With continuous items, `conditional.x = TRUE` gives the ML estimates of a fit that models
  # the covariate, here with a residual covariance (the implied correlations are used).
  # The two fits differ by about 4e-8; leaving out the covariate share changes omega by 1e-3.
  expect_equal(
    whole(efa_reliability(fit_with(so, "g ~ ageyr\nx7 ~~ x8", conditional.x = TRUE))),
    whole(efa_reliability(fit_with(so, "g ~ ageyr\nx7 ~~ x8", fixed.x = FALSE))),
    tolerance = 1e-5)
  # An ordered outcome does not change the metric of continuous items.
  hs <- lavaan::HolzingerSwineford1939
  hs$old <- as.integer(hs$ageyr > 13)
  fit <- suppressWarnings(lavaan::cfa(paste(so, "old ~ g", sep = "\n"), data = hs,
                                      std.lv = TRUE, ordered = "old"))
  res <- efa_reliability(fit)
  expect_identical(attr(res, "settings")$metric, "raw")
  expect_equal(whole(res), oracle(fit), tolerance = 1e-6)
  # HolzingerSwineford1939 gives the bifactor model a Heywood case of x1.
  for (extra in c("g ~ ageyr", "ageyr ~ g")) {
    fit <- fit_with(bf, extra, orthogonal = TRUE)
    res <- suppressWarnings(efa_reliability(fit))
    expect_equal(whole(res), oracle(fit), tolerance = 1e-6, label = extra)
  }
  # Without a general factor, the factor correlations include the share of the covariate.
  fit <- fit_with(grp, "visual ~ ageyr")
  expect_equal(whole(efa_reliability(fit)), oracle(fit), tolerance = 1e-6)
  fit <- fit_with("f =~ x1 + x2 + x3 + x4", "f ~ ageyr")
  expect_equal(whole(efa_reliability(fit))["omega_total"], oracle(fit)["omega_total"],
               tolerance = 1e-6)

  # The direct route and the Schmid-Leiman route agree on every omega.
  fit <- fit_with(so, "g ~ ageyr")
  direct <- efa_reliability(fit, metric = "standardized")
  via_sl <- efa_reliability(efa_schmid_leiman(fit), variance = "sums_load",
                            metric = "standardized")
  omega <- direct$coefficient != "alpha"
  expect_identical(via_sl$coefficient, direct$coefficient)
  expect_equal(via_sl$value[omega], direct$value[omega], tolerance = 1e-6)
  # By school, `g ~ ageyr` gives Pasteur a Heywood case: with `std.lv = TRUE`, the g loading
  # of textual increases without limit and lavaan convergence is not stable.
  expect_identical(unique(efa_reliability(fit_with(so, "g ~ sex", group = "school"))$group),
                   c("Pasteur", "Grant-White"))

  # Links that can correlate the factors, and regression paths of items, are refused.
  for (extra in c("visual ~ ageyr", "visual ~~ ageyr", "x1 ~ ageyr", "g ~ ageyr\nx1 ~~ ageyr")) {
    expect_error(efa_reliability(fit_with(so, extra)), class = "efa_reliability_covariate")
    expect_error(efa_reliability(fit_with(bf, extra, orthogonal = TRUE)),
                 class = "efa_reliability_covariate")
  }
  expect_error(efa_reliability(fit_with(so, "visual ~ ageyr", conditional.x = TRUE)),
               class = "efa_reliability_covariate")
  expect_error(efa_reliability(fit_with(grp, "x1 ~ ageyr")), class = "efa_reliability_covariate")
})

test_that("a lavaan multiple-group fit yields one labelled block per group", {
  skip_if_not_installed("lavaan")
  mod <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
          F3 =~ V13 + V14 + V15 + V16 + V17 + V18
          g =~ V1 + V2 + V3 + V4 + V5 + V6 + V7 + V8 + V9 + V10 + V11 + V12 +
               V13 + V14 + V15 + V16 + V17 + V18'
  fit <- suppressWarnings(lavaan::cfa(mod,
    sample.cov = list(test_models$baseline$cormat, test_models$baseline$cormat),
    sample.nobs = c(500, 500), estimator = "ml", orthogonal = TRUE))
  res <- efa_reliability(fit, g_name = "g", group_names = c("Young", "Old"))
  expect_identical(unique(res$group), c("Young", "Old"))

  # Duplicate labels would merge groups in the tidy output, so they abort.
  expect_error(efa_reliability(fit, g_name = "g", group_names = c("Dup", "Dup")),
               class = "efa_reliability_group_names")
})

test_that("every block of a multiple-group correlated-factors fit labels its own whole-scale row", {
  skip_if_not_installed("lavaan")
  # The whole-scale row is relabelled per block, so a fit with no general factor must
  # carry the correlated-factors labelling in every group and not only in the first.
  mod <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
          F3 =~ V13 + V14 + V15 + V16 + V17 + V18'
  fit <- suppressWarnings(lavaan::cfa(mod,
    sample.cov = list(test_models$baseline$cormat, test_models$baseline$cormat),
    sample.nobs = c(500, 500), estimator = "ml"))
  res <- efa_reliability(fit, group_names = c("Young", "Old"))

  for (grp in c("Young", "Old")) {
    block <- res[res$group == grp & res$coefficient == "omega_total", ]
    expect_identical(block$level, c("total", "group", "group", "group"))
    expect_identical(block$factor, c("total", "F1", "F2", "F3"))
  }
  # No block keeps the general-factor labelling of a solution that has one.
  expect_false(any(res$level == "general"))
  expect_false(any(res$factor == "g"))
})

test_that("a multiple-group single-factor fit yields one single-factor block per group", {
  skip_if_not_installed("lavaan")
  # The only path that assembles several single-factor matrices into one result: each block
  # has to be labelled, blanked, and scored on its own.
  cm <- test_models$baseline$cormat
  fit <- suppressWarnings(lavaan::cfa(
    paste("ability =~", paste(rownames(cm), collapse = " + ")),
    sample.cov = list(cm, cm), sample.nobs = c(500, 500), estimator = "ml"))

  res <- efa_reliability(fit, group_names = c("Young", "Old"))
  expect_null(attr(res, "factor_map"))

  expect_identical(unique(res$group), c("Young", "Old"))
  for (grp in c("Young", "Old")) {
    block <- res[res$group == grp, , drop = FALSE]
    expect_setequal(block$coefficient, c("omega_total", "alpha", "H"))
    # The factor's name in the model, on the whole-scale row.
    expect_true(all(block$factor == "ability"))
    expect_true(all(block$level == "general"))
  }
  # Identical groups, so the two blocks must agree coefficient by coefficient.
  skip_on_cran()
  expect_equal(res$value[res$group == "Young"], res$value[res$group == "Old"])
})

test_that("a bifactor with variables outside the general factor is scored without a note", {
  skip_if_not_installed("lavaan")
  # g loads on all items except V11/V12, so those load on a single factor. Such a model is
  # legitimate, so it gives no message.
  mod <- 'F1 =~ V1 + V2 + V3 + V4 + V5 + V6
          F2 =~ V7 + V8 + V9 + V10 + V11 + V12
          F3 =~ V13 + V14 + V15 + V16 + V17 + V18
          g =~ V1 + V2 + V3 + V4 + V5 + V6 + V7 + V8 + V9 + V10 +
               V13 + V14 + V15 + V16 + V17 + V18'
  fit <- suppressWarnings(lavaan::cfa(mod, sample.cov = test_models$baseline$cormat,
                                      sample.nobs = 500, estimator = "ml",
                                      orthogonal = TRUE))
  expect_no_message(res <- efa_reliability(fit, g_name = "g"))
  expect_true(any(res$coefficient == "omega_hierarchical"))
})

test_that("efa_reliability is invariant across the oblique rotations", {
  withr::local_seed(1)
  skip_if_not_installed("GPArotation")

  # The factor columns are reordered by the number in their labels. A rotation whose
  # labels are absent, or carry no number, must therefore fall back to the columns'
  # own order: an unguarded reorder subscripts the loadings down to zero columns, and
  # the whole-scale omega total then silently becomes a function of the correlation
  # matrix alone while every per-factor row disappears. The whole-scale omega total is
  # rotation-invariant, so all oblique rotations must reach the same one.
  ref <- efa_reliability(efa_mod)
  g_tot <- function(x) x$value[x$coefficient == "omega_total" & x$factor == "total"]

  # bifactorQ is refused, because its group factors are correlated.
  rotations <- setdiff(.oblq_rotations, "bifactorQ")
  res_list <- lapply(rotations, function(rot) {
    fit <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3,
                   estimator = "PAF", rotation = rot)
    # A rotation can leave a factor without assigned items on this fixture, which the
    # classed efa_omega_empty_factor warning reports and which is not under test here.
    withCallingHandlers(efa_reliability(fit),
                        efa_omega_empty_factor = function(w) invokeRestart("muffleWarning"))
  })
  names(res_list) <- rotations

  expect_true(all(vapply(res_list, nrow, integer(1)) > 2))
  expect_equal(vapply(res_list, g_tot, numeric(1)),
               stats::setNames(rep(g_tot(ref), length(res_list)), names(res_list)),
               tolerance = 1e-8)

  # An oblimin fit additionally keeps the full per-factor structure of a promax fit
  # of the same extraction.
  res_obl <- res_list[["oblimin"]]
  expect_setequal(res_obl$factor, c("total", "F1", "F2", "F3"))
  expect_setequal(res_obl$factor[res_obl$coefficient == "H"], c("F1", "F2", "F3"))
  expect_setequal(res_obl$coefficient, unique(ref$coefficient))
})

## keying -------------------------------------------------------------------

# One factor's block of variables reverse-coded, which is what a scale whose
# reverse-worded items were never reverse-coded looks like. It exercises both shapes the
# check has to cover at once: in a Schmid-Leiman solution the block's general-factor
# loadings turn negative, whereas the oblique solution reflects the factor column instead
# and comes back with positive loadings throughout and a negative factor correlation.
flip <- rep(1, 18)
flip[7:12] <- -1
cormat_flipped <- diag(flip) %*% test_models$baseline$cormat %*% diag(flip)
dimnames(cormat_flipped) <- dimnames(test_models$baseline$cormat)
efa_flipped <- suppressWarnings(efa_fit(cormat_flipped, n_obs = 500, n_factors = 3,
                                        estimator = "PAF", rotation = "promax"))
sl_flipped <- suppressWarnings(efa_schmid_leiman(
  efa_flipped, estimate_control = estimate_control(type = "EFAtools"),
  estimator = "PAF"))

test_that("the fixture really is mis-keyed in both of the shapes the check must cover", {
  # Guards the tests below: were the fixture to lose either shape, they would still pass
  # while covering only one of the two routes.
  expect_true(any(sl_flipped$sl[, 1] < 0))
  expect_true(any(efa_flipped$Phi[upper.tri(efa_flipped$Phi)] < 0))
})

test_that("variables keyed against each other warn on every non-lavaan input route", {
  withr::local_seed(1)
  cls <- "efa_reliability_mixed_keying"
  sl <- unclass(sl_flipped$sl)
  g <- sl[, 1]
  s <- sl[, 2:4, drop = FALSE]
  u2 <- sl[, "u2"]

  expect_warning(efa_reliability(sl_flipped), class = cls)
  # The reverse-keyed block also leaves one of this fixture's subscale composites with a
  # smaller observed variance than the loadings imply, which trips the independent
  # out-of-range guard; muffle it so this expectation is about the keying alone.
  expect_warning(
    withCallingHandlers(efa_reliability(efa_flipped),
                        efa_omega_out_of_range = function(w) invokeRestart("muffleWarning")),
    class = cls)
  expect_warning(efa_reliability(cbind(g = g, s), u2 = u2, cormat = cormat_flipped),
                 class = cls)
  expect_warning(rel_components(NULL, var_names = rownames(sl), g_load = g,
                                s_load = s, u2 = u2, cormat = cormat_flipped),
                 class = cls)

  skip_if_not_installed("psych")
  sm <- suppressWarnings(psych::schmid(cormat_flipped, nfactors = 3, fm = "minres",
                                       rotate = "promax"))
  expect_warning(efa_reliability(sm), class = cls)
})

test_that("a lavaan fit of mis-keyed variables warns, single-factor path included", {
  skip_if_not_installed("lavaan")
  cls <- "efa_reliability_mixed_keying"
  items <- paste0("V", 1:18)

  bi <- suppressWarnings(lavaan::cfa(
    paste('F1 =~ V1 + V2 + V3 + V4 + V5 + V6
           F2 =~ V7 + V8 + V9 + V10 + V11 + V12
           F3 =~ V13 + V14 + V15 + V16 + V17 + V18
           g =~', paste(items, collapse = " + ")),
    sample.cov = cormat_flipped, sample.nobs = 500, estimator = "ml",
    orthogonal = TRUE))
  expect_warning(efa_reliability(bi, g_name = "g"), class = cls)

  # The single-factor path reaches the core on a spec with no group factors, which no
  # other input to the check has, so it needs its own coverage.
  sf <- suppressWarnings(lavaan::cfa(paste("g =~", paste(items, collapse = " + ")),
                                     sample.cov = cormat_flipped, sample.nobs = 500,
                                     estimator = "ml"))
  expect_warning(efa_reliability(sf, g_name = "g"), class = cls)
})

test_that("a correctly keyed solution raises no keying warning", {
  cls <- "efa_reliability_mixed_keying"
  expect_no_warning(efa_reliability(sl_mod, factor_map = fc), class = cls)
  expect_no_warning(efa_reliability(efa_mod), class = cls)
  expect_no_warning(efa_reliability(sl_mod$sl), class = cls)

  skip_if_not_installed("lavaan")
  items <- paste0("V", 1:18)
  sf <- suppressWarnings(lavaan::cfa(paste("g =~", paste(items, collapse = " + ")),
                                     sample.cov = test_models$baseline$cormat,
                                     sample.nobs = 500, estimator = "ml"))
  expect_no_warning(efa_reliability(sf, g_name = "g"), class = cls)
})

test_that("one reversed variable of a group factor warns and is named", {
  # Three correlated factors with five variables each. The whole-scale sum hides the reversed
  # variable (its ratio stays above the cutoff), but it lowers the omega of its own factor.
  Phi <- matrix(.4, 3, 3)
  diag(Phi) <- 1
  L <- kronecker(diag(3), rep(.65, 5))
  dimnames(L) <- list(paste0("i", 1:15), paste0("F", 1:3))
  conds <- function(L) {
    R <- L %*% Phi %*% t(L)
    diag(R) <- 1
    out <- list()
    withCallingHandlers(efa_reliability(L, phi = Phi, cormat = R), warning = function(w) {
      if (inherits(w, "efa_reliability_mixed_keying")) out[[length(out) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
    out
  }
  expect_length(conds(L), 0)
  L["i8", ] <- -L["i8", ]
  warned <- conds(L)
  expect_length(warned, 1)
  expect_snapshot(cat(conditionMessage(warned[[1]])))
})

test_that("the keying warning changes no coefficient", {
  # The check is a diagnostic only; the mis-keyed solution's coefficients are still the
  # ones the definitions give.
  res <- suppressWarnings(efa_reliability(sl_flipped))
  get <- function(x, coef, fac) x$value[x$coefficient == coef & x$factor == fac]

  # The whole-scale omega total is still the composite's model-implied common variance
  # over its observed variance -- collapsed by the keying, not by the warning.
  spec <- .rel_adapt_SL(sl_flipped)
  L <- cbind(spec$g_load, spec$s_load)
  expect_equal(get(res, "omega_total", "g"), sum(tcrossprod(L)) / sum(spec$cormat))

  # The same solution scored through the core directly, which is where the check sits, is
  # identical to what the front end returns.
  core <- .reliability_result(
    suppressWarnings(.reliability_core(spec, "correlation", add_ind = TRUE,
                                       add_rel = TRUE, arg = "factor_map")),
    settings = list(variance = "correlation", no_general = FALSE, metric = "standardized"),
    n_items = c(18L, colSums(spec$map)))
  expect_equal(res, core, ignore_attr = "factor_map")
})

test_that("the whole-scale omega subscale counts every loading in both conventions", {
  # The whole-scale composite holds every variable, so cross-loadings belong to its group
  # variance, and omega total is omega hierarchical plus omega subscale there.
  get <- function(x, coef) x$value[x$coefficient == coef & x$factor == "g"]
  S <- unclass(sl_mod$sl)[, c("F1", "F2", "F3")]
  cm <- test_models$baseline$cormat
  for (v in c("correlation", "sums_load")) {
    res <- efa_reliability(sl_mod, variance = v)
    expect_equal(get(res, "omega_total"),
                 get(res, "omega_hierarchical") + get(res, "omega_subscale"))
  }
  res <- efa_reliability(sl_mod)
  expect_equal(get(res, "omega_subscale"), sum(colSums(S)^2) / sum(cm))
  # Not vacuous: the assigned loadings alone, as psych::omega uses, give less.
  map <- attr(res, "factor_map")
  expect_gt(get(res, "omega_subscale") - sum(colSums(S * map)^2) / sum(cm), 0.01)
})

test_that("an unreported omega subscale gives no out-of-range warning", {
  # Once the factors correlate, omega subscale is not a share of the variance and can exceed
  # 1 in a proper solution: here the negative cross-loadings take each composite's variance
  # below what its own factor contributes. It is not reported, so it must not warn.
  L <- matrix(0, 8, 2, dimnames = list(paste0("V", 1:8), c("F1", "F2")))
  L[1:4, 1] <- .85; L[1:4, 2] <- -.30
  L[5:8, 2] <- .85; L[5:8, 1] <- -.30
  Phi <- matrix(c(1, .6, .6, 1), 2)
  R <- L %*% Phi %*% t(L)
  diag(R) <- 1
  expect_gt(sum(L[1:4, 1])^2 / sum(R[1:4, 1:4]), 1)
  expect_no_warning(
    res <- withCallingHandlers(efa_reliability(L, phi = Phi, cormat = R),
                               efa_reliability_phi_as_pattern = function(w) invokeRestart("muffleWarning")))
  expect_false(any(res$coefficient == "omega_subscale"))
})

test_that("phi and the rows of factor_map are matched by name", {
  L <- unclass(efa_mod$rot_loadings)
  R <- efa_mod$orig_R
  Phi <- matrix(c(1, .7, .1, .7, 1, .3, .1, .3, 1), 3,
                dimnames = list(colnames(L), colnames(L)))
  o <- c(3, 1, 2)
  score <- function(phi, ...) suppressWarnings(efa_reliability(L, phi = phi, ...))
  # Not vacuous: the same matrix without names is another model.
  expect_false(isTRUE(all.equal(score(unname(Phi[o, o]), cormat = R), score(Phi, cormat = R))))
  expect_equal(score(Phi[o, o], cormat = R), score(Phi, cormat = R))
  expect_equal(score(Phi[o, o], variance = "sums_load"), score(Phi, variance = "sums_load"))
  # Names on one axis are sufficient.
  expect_equal(score(`rownames<-`(Phi[o, o], NULL), cormat = R), score(Phi, cormat = R))
  other <- Phi
  dimnames(other) <- list(c("A", "B", "C"), c("A", "B", "C"))
  expect_error(score(other, cormat = R), class = "efa_reliability_phi_names")

  map <- attr(efa_reliability(efa_mod), "factor_map")
  expect_equal(efa_reliability(efa_mod, factor_map = map[c(10:18, 1:9), ]),
               efa_reliability(efa_mod))
  # A misspelled name is an error, not a match by position.
  typo <- map
  rownames(typo)[18] <- "v18"
  expect_error(efa_reliability(efa_mod, factor_map = typo), class = "efa_reliability_map_names")
  # Other row names do not change the match by position.
  rownames(map) <- paste0("item", 1:18)
  expect_equal(efa_reliability(efa_mod, factor_map = map), efa_reliability(efa_mod))
})

test_that("a solution of polychoric correlations describes the latent responses", {
  skip_on_cran()
  ord <- withr::with_seed(2, {
    S <- matrix(.49, 6, 6)
    diag(S) <- 1
    z <- matrix(stats::rnorm(600 * 6), 600) %*% chol(S)
    as.data.frame(apply(z, 2, \(x) as.integer(cut(x, c(-Inf, 1, 1.8, Inf)))))
  })
  metric <- function(x) attr(x, "settings")$metric
  fit <- suppressWarnings(
    efa_fit(ord, n_factors = 1, estimator = "ULS", cor_method = "poly"))
  expect_no_message(res <- efa_reliability(fit))
  expect_identical(metric(res), "latent")
  expect_message(efa_reliability(fit, metric = "raw"),
                 class = "efa_reliability_metric_unavailable")
  expect_snapshot(print(res), transform = scrub_num)

  two <- suppressWarnings(efa_fit(ord, n_factors = 2, estimator = "ULS", cor_method = "poly",
                                  rotation = "oblimin", seed = 1))
  sl <- suppressWarnings(efa_schmid_leiman(two, estimator = "ULS"))
  expect_identical(metric(suppressWarnings(efa_reliability(sl))), "latent")
  # The common-variance indices alone get no note about reliability.
  ecv <- suppressWarnings(efa_reliability(sl, coefficients = "ECV"))
  expect_false(any(grepl("ordinal answers", format(ecv), fixed = TRUE)))
  # Pearson correlations of the same data describe the observed scores.
  expect_identical(metric(efa_reliability(efa_fit(ord, n_factors = 1, estimator = "ULS"))), "raw")

  skip_if_not_installed("lavaan")
  fit <- lavaan::cfa(paste("f =~", paste(names(ord), collapse = " + ")), ord, ordered = TRUE)
  expect_identical(metric(efa_reliability(fit)), "latent")
})

test_that("alpha of a lavaan fit comes from the sample covariances", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  hs <- lavaan::HolzingerSwineford1939
  items <- paste0("x", 1:9)
  mod <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9"
  alpha_of <- function(S) nrow(S) / (nrow(S) - 1) * (1 - sum(diag(S)) / sum(S))
  expected <- function(S) {
    c(alpha_of(S), vapply(list(1:3, 4:6, 7:9), \(i) alpha_of(S[i, i]), numeric(1)))
  }
  alpha <- function(fit, ...) efa_reliability(fit, coefficients = "alpha", ...)$value

  S <- stats::cov(hs[items])
  fit <- lavaan::cfa(mod, hs)
  expect_equal(alpha(fit), expected(S))
  expect_equal(alpha(fit, metric = "standardized"), expected(stats::cov2cor(S)))

  # A covariate, also with covariances that are conditional on it.
  for (cond in c(FALSE, TRUE)) {
    fit <- lavaan::cfa(paste0(mod, "\nvisual ~ ageyr"), hs, conditional.x = cond)
    expect_equal(alpha(fit), expected(S), label = paste("conditional.x", cond))
  }

  # Equal parameters across groups do not make the alphas equal.
  fit <- lavaan::cfa(mod, hs, group = "school",
                     group.equal = c("loadings", "residuals", "lv.variances", "lv.covariances"))
  by_school <- lapply(c("Pasteur", "Grant-White"),
                      \(g) expected(stats::cov(hs[hs$school == g, items])))
  expect_equal(alpha(fit), unlist(by_school))

  # FIML: from the saturated estimates of the covariances.
  hs$x1[1:40] <- NA
  fit <- lavaan::cfa(mod, hs, missing = "ml")
  sat <- lavaan::lavInspect(lavaan::lavCor(hs[items], missing = "ml", output = "fit"), "implied")
  expect_equal(alpha(fit), expected(unclass(sat$cov)), tolerance = 1e-5)
})

test_that("the result holds the number of variables of each sum", {
  res <- efa_reliability(sl_mod, factor_map = fc)
  expect_identical(unique(res$n_items[res$level == "general"]), 18L)
  expect_identical(unique(res$n_items[res$level == "group"]), 6L)
})

test_that("print output is stable", {
  # full menu, single group (reliability and common-variance blocks)
  expect_snapshot(print(efa_reliability(sl_mod, factor_map = fc)),
                  transform = scrub_num)

  # coefficient selector (only the requested columns)
  expect_snapshot(print(efa_reliability(sl_mod, factor_map = fc,
                                        coefficients = c("omega_total", "alpha"))),
                  transform = scrub_num)

  # oblique EFA (no general factor): the total row has no H, which prints blank rather
  # than as "NA".
  expect_snapshot(print(efa_reliability(efa_mod)), transform = scrub_num)
})

test_that("the model error names the averaged matrix an efa_average object carries", {
  withr::local_seed(1)
  # An efa_average object is rejected while "a bifactor loading matrix" is listed as
  # acceptable, and its averaged loadings are a matrix. The message says where they are.
  avg <- suppressWarnings(suppressMessages(
    efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                estimator = c("PAF", "ULS"), rotation = "promax", type = "EFAtools",
                start_method = "psych", show_progress = FALSE)))

  e <- tryCatch(efa_reliability(avg), efa_reliability_invalid_model = function(e) e)
  expect_s3_class(e, "efa_reliability_invalid_model")

  # The component the message names clears this gate: what it meets next is the content
  # check for a correlated-factors pattern, which names `Phi` and `cormat` itself.
  e2 <- tryCatch(efa_reliability(avg$loadings$average), error = function(e) e)
  expect_false(inherits(e2, "efa_reliability_invalid_model"))
  expect_s3_class(
    suppressWarnings(efa_reliability(avg$loadings$average, phi = avg$Phi$average,
                                     cormat = avg$orig_R)),
    "efa_reliability")

  expect_snapshot(cat(conditionMessage(e)))
})

rm(efa_mod, sl_mod, fc, auto, flip, cormat_flipped, efa_flipped, sl_flipped)

test_that("raw data give a note if the one-factor model of a scale fits poorly", {
  # twelve DOSPERT items of three factors are not one scale; the GRiPS items are
  x <- data.frame(DOSPERT_raw[1:500, 1:12], GRiPS_raw[1:500, ])
  scales <- list(risk = names(x)[1:12], grips = names(x)[13:20])
  one <- efa_reliability(x[1:12])
  two <- efa_reliability(x, scales = scales)
  expect_identical(attr(one, "settings")$poor_fit, "scale")
  expect_identical(attr(two, "settings")$poor_fit, "risk")
  expect_identical(attr(efa_reliability(x[13:20]), "settings")$poor_fit, character(0))

  expect_snapshot({
    print(one)
    print(two)
    # the note is about omega
    print(efa_reliability(x, scales = scales, coefficients = "alpha"))
  }, transform = scrub_num)

  # a scale name is text, not code
  names(scales) <- c("{risk}", "b")
  expect_true(any(grepl("poorly for {risk}", format(efa_reliability(x, scales = scales)),
                        fixed = TRUE)))
})

test_that("b_boot with a factor solution names the function that gives intervals", {
  fit <- efa_fit(DOSPERT_raw[1:500, 1:12], n_factors = 3, rotation = "oblimin")
  expect_snapshot(rel <- efa_reliability(fit, b_boot = 100))
  # that function cannot take the scales from a solution with a general factor
  bif <- efa_fit(DOSPERT_raw[1:500, 1:12], n_factors = 3, rotation = "bifactorT")
  expect_snapshot(rel <- efa_reliability(bif, b_boot = 100))
})
