# Fixtures: oblique and orthogonal EFA fits on a correlation matrix, plus a
# raw-data single-factor fit for the scores path.
withr::local_seed(1)
efa_ob <- suppressMessages(suppressWarnings(
  efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "PAF",
          rotation = "oblimin")))
efa_or <- suppressMessages(suppressWarnings(
  efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "PAF",
          rotation = "none")))
efa_grips <- suppressMessages(efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
                                      rotation = "none"))

fs_ob_cor  <- suppressMessages(efa_scores(test_models$baseline$cormat, f = efa_ob))
fs_grips   <- suppressMessages(efa_scores(GRiPS_raw, f = efa_grips, method = "Bartlett"))


test_that("output has the expected class, names, and shapes", {
  expect_s3_class(fs_ob_cor, "efa_scores")
  expect_s3_class(fs_grips, "efa_scores")

  expect_named(fs_ob_cor, c("weights", "scores", "r.scores", "score_cor",
                            "determinacy", "settings"))
  expect_named(fs_grips, c("weights", "scores", "r.scores", "score_cor",
                           "determinacy", "settings"))

  # Weights keep the variable rownames and carry factor labels; correlation input
  # returns no scores.
  L <- unclass(efa_ob$rot_loadings)
  expect_equal(dim(fs_ob_cor$weights), dim(L))
  expect_identical(rownames(fs_ob_cor$weights), rownames(L))
  expect_identical(colnames(fs_ob_cor$weights), c("F1", "F2", "F3"))
  expect_null(fs_ob_cor$scores)

  # Raw input returns one score row per observation, one column per factor.
  expect_equal(dim(fs_grips$scores), c(nrow(GRiPS_raw), 1L))
  expect_false(anyNA(fs_grips$scores))

  # Diagnostics matrices are m x m and share the factor names.
  m <- ncol(L)
  expect_equal(dim(fs_ob_cor$r.scores), c(m, m))
  expect_equal(dim(fs_ob_cor$score_cor), c(m, m))
  expect_identical(dimnames(fs_ob_cor$r.scores), dimnames(fs_ob_cor$score_cor))
})

test_that("the determinacy table is consistent with score_cor", {
  expect_s3_class(fs_ob_cor$determinacy, "data.frame")
  expect_named(fs_ob_cor$determinacy, c("rho", "rho2", "guttman"))
  expect_identical(rownames(fs_ob_cor$determinacy), colnames(fs_ob_cor$weights))

  # The determinacy is the score_cor diagonal and rho2 its square; for regression
  # scores, guttman is 2 rho^2 - 1.
  expect_equal(fs_ob_cor$determinacy$rho, diag(fs_ob_cor$score_cor),
               ignore_attr = TRUE)
  expect_equal(fs_ob_cor$determinacy$rho2, fs_ob_cor$determinacy$rho^2)
  expect_equal(fs_ob_cor$determinacy$guttman, 2 * fs_ob_cor$determinacy$rho^2 - 1)

  # guttman is a property of the model: other methods report the regression value.
  fs_bart <- suppressMessages(efa_scores(test_models$baseline$cormat, f = efa_ob,
                                         method = "Bartlett"))
  expect_equal(fs_bart$determinacy$guttman, fs_ob_cor$determinacy$guttman,
               tolerance = 1e-10)
})

test_that("settings record the resolved method and dimensions", {
  expect_equal(fs_grips$settings$method, "Bartlett")
  expect_equal(fs_ob_cor$settings$method, "regression")   # the default
  expect_equal(fs_ob_cor$settings$n_factors, 3L)
  expect_true(is.na(fs_ob_cor$settings$n_obs))            # correlation input
  expect_true(is.na(fs_ob_cor$settings$n_scored))
  # n_obs counts the supplied rows, n_scored the rows that could be scored; with
  # complete data the two agree.
  expect_equal(fs_grips$settings$n_obs, nrow(GRiPS_raw))
  expect_equal(fs_grips$settings$n_scored, nrow(GRiPS_raw))
})

test_that("a constant model variable in the scoring data is an error", {
  # A loading matrix has no stored moments, so `x` must give them.
  L <- efa_grips$unrot_loadings
  x_const <- as.matrix(GRiPS_raw)
  x_const[, 2] <- 3
  expect_error(
    suppressMessages(efa_scores(x_const, f = L, method = "Bartlett")),
    class = "efa_scores_constant_var")

  # A data.frame takes the same route, and two constant variables render the
  # plural branch of the message.
  df_const <- as.data.frame(GRiPS_raw)
  df_const[[1]] <- 2
  df_const[[3]] <- 5
  expect_error(
    suppressMessages(efa_scores(df_const, f = L, method = "Bartlett")),
    class = "efa_scores_constant_var")

  # A model variable that is entirely missing, or that carries an infinite value, has
  # no usable spread either; each renders its own cause in the same condition.
  x_all_na <- as.matrix(GRiPS_raw)
  x_all_na[, 3] <- NA_real_
  expect_error(
    suppressMessages(efa_scores(x_all_na, f = L, method = "Bartlett")),
    class = "efa_scores_constant_var")

  x_inf <- as.matrix(GRiPS_raw)
  x_inf[1, 4] <- Inf
  expect_error(
    suppressMessages(efa_scores(x_inf, f = efa_grips, method = "Bartlett")),
    class = "efa_scores_constant_var")

  # Unnamed input reports the column position instead of a name.
  x_unnamed <- unname(as.matrix(GRiPS_raw))
  x_unnamed[, 2] <- 3
  expect_error(
    suppressMessages(efa_scores(x_unnamed, f = L, method = "Bartlett")),
    class = "efa_scores_constant_var")

  # A constant column that is not a model variable is dropped by name alignment
  # and must not trip the guard.
  x_extra <- cbind(as.matrix(GRiPS_raw), constant_extra = 1)
  expect_no_error(
    suppressMessages(efa_scores(x_extra, f = L, method = "Bartlett")))
})

test_that("cases with a missing model variable are counted and reported", {
  x_na <- as.matrix(GRiPS_raw)
  x_na[1, 1] <- NA

  expect_warning(
    fs_one <- suppressMessages(efa_scores(x_na, f = efa_grips, method = "Bartlett")),
    class = "efa_scores_incomplete_cases")

  # n_obs stays the number of supplied rows; only n_scored drops.
  expect_equal(fs_one$settings$n_obs, nrow(GRiPS_raw))
  expect_equal(fs_one$settings$n_scored, nrow(GRiPS_raw) - 1L)
  expect_true(is.na(fs_one$scores[1, 1]))
  expect_false(anyNA(fs_one$scores[-1, , drop = FALSE]))

  # The plural branch of the message is a separate rendering.
  x_na[5, 2] <- NA
  x_na[9, 3] <- NA
  expect_warning(
    fs_many <- suppressMessages(efa_scores(x_na, f = efa_grips, method = "Bartlett")),
    class = "efa_scores_incomplete_cases")
  expect_equal(fs_many$settings$n_scored, nrow(GRiPS_raw) - 3L)
})

test_that("Phi supplied alongside an efa object is ignored with a warning", {
  expect_warning(
    fs <- suppressMessages(efa_scores(test_models$baseline$cormat, f = efa_ob,
                                      phi = diag(3))),
    class = "efa_scores_phi_ignored")
  expect_equal(fs$weights, fs_ob_cor$weights)
})

test_that("classed conditions fire as expected", {
  expect_error(efa_scores(1:5), class = "efa_input_not_matrix")
  # A fit given first gets a hint on the order of the arguments.
  expect_error(efa_scores(efa_ob, GRiPS_raw), class = "efa_input_not_matrix")
  expect_snapshot(error = TRUE, efa_scores(efa_ob, GRiPS_raw))
  expect_error(efa_scores(GRiPS_raw, f = 1:5), class = "efa_scores_bad_f")
  expect_message(efa_scores(test_models$baseline$cormat, f = efa_ob),
                 class = "efa_scores_needs_raw")
  # Raw input isolates the phi_null message (a correlation matrix would also emit
  # needs_raw).
  expect_message(efa_scores(GRiPS_raw, f = unclass(efa_grips$unrot_loadings)),
                 class = "efa_scores_phi_null")

  # Anderson-Rubin is undefined for a single factor.
  expect_error(efa_scores(GRiPS_raw, f = efa_grips, method = "Anderson"),
               class = "efa_scores_anderson_single")

  # Anderson-Rubin forces uncorrelated scores, so it is inappropriate for an oblique
  # solution: warn there, but not for an orthogonal one (whose Phi is the identity).
  expect_warning(
    suppressMessages(efa_scores(test_models$baseline$cormat, f = efa_ob,
                                method = "Anderson")),
    class = "efa_scores_anderson_oblique")
  expect_no_warning(
    suppressMessages(efa_scores(test_models$baseline$cormat, f = efa_or,
                                method = "Anderson")))
})

test_that("a correlation matrix in `x` is checked against the model it is scored with", {
  cm <- test_models$baseline$cormat

  # A fitted solution carries the correlations it was estimated from, so `x` is not read
  # for the weights. Unchecked, a matrix of any size and of entirely different variables
  # returned the fitted solution's weights as though it had produced them.
  five <- matrix(.2, 5, 5)
  diag(five) <- 1
  dimnames(five) <- list(paste0("X", 1:5), paste0("X", 1:5))
  expect_error(suppressMessages(efa_scores(five, f = efa_ob)),
               class = "efa_scores_matrix_dim")

  # The right size, but the variables of some other model.
  foreign <- cm
  dimnames(foreign) <- list(paste0("Q", 1:18), paste0("Q", 1:18))
  expect_error(suppressMessages(efa_scores(foreign, f = efa_ob)),
               class = "efa_scores_matrix_names")

  # Column names only identify neither by name nor by position: refused here as it is for
  # `rho`, not passed over. (Row names only are item names, as in efa_fit().)
  half <- cm
  rownames(half) <- NULL
  expect_error(suppressMessages(efa_scores(half, f = efa_ob)),
               class = "efa_scores_matrix_names")

  # Where `f` is a loading matrix the solution carries no correlations, so `x` is the
  # scoring matrix. Named for the model and aligned to it there, so a permuted matrix is
  # reordered rather than scored against the wrong variables. (With a fitted `f` the same
  # pair agrees whatever the order, `x` not being read, so the model axis is what this
  # can be asserted on.)
  L <- unclass(efa_ob$rot_loadings)
  p <- c(4:18, 1:3)
  expect_equal(suppressMessages(efa_scores(cm[p, p], f = L, phi = efa_ob$Phi)),
               suppressMessages(efa_scores(cm, f = L, phi = efa_ob$Phi)))

  # The inputs the check must not turn away: a data frame, which `x` is documented to
  # take, and a wholly unnamed matrix, which is matched by position.
  expect_equal(suppressMessages(efa_scores(as.data.frame(cm), f = efa_ob)),
               suppressMessages(efa_scores(cm, f = efa_ob)))
  unnamed <- cm
  dimnames(unnamed) <- NULL
  expect_s3_class(suppressMessages(efa_scores(unnamed, f = efa_ob)), "efa_scores")
})

test_that("loadings with missing or duplicate factor names are relabelled F1..Fm", {
  L <- unclass(efa_or$unrot_loadings)          # NULL colnames
  colnames(L) <- c("F1", "F1", "F2")           # duplicate factor labels

  # Must not abort with the opaque base-R "duplicate row.names" error.
  fs <- suppressMessages(efa_scores(test_models$baseline$cormat, f = L, phi = diag(3)))
  expect_identical(colnames(fs$weights), c("F1", "F2", "F3"))
  expect_identical(rownames(fs$determinacy), c("F1", "F2", "F3"))
})

test_that("a non-Pearson EFA on raw data warns, also with rho", {
  skip_on_cran()

  fits <- lapply(c(spearman = "spearman", poly = "poly"), function(cm) {
    suppressWarnings(efa_fit(GRiPS_raw, n_factors = 1, rotation = "none", cor_method = cm))
  })
  for (fit in fits) {
    expect_warning(efa_scores(GRiPS_raw, f = fit), class = "efa_scores_cor_method")
    # The scores come from the standardized data with every `rho`.
    expect_warning(efa_scores(GRiPS_raw, f = fit, rho = fit$orig_R),
                   class = "efa_scores_cor_method")
    expect_no_warning(suppressMessages(efa_scores(fit$orig_R, f = fit)))
  }
  text <- function(fit) {
    w <- tryCatch(efa_scores(GRiPS_raw, f = fit), efa_scores_cor_method = identity)
    cat(conditionMessage(w))
  }
  expect_snapshot(text(fits$spearman))
  expect_snapshot(text(fits$poly))
})

test_that("new data are standardized with the moments of the fitted sample", {
  withr::local_seed(4)
  L <- cbind(c(.7, .6, .7, 0, 0, 0), c(0, 0, 0, .6, .7, .6))
  S <- L %*% matrix(c(1, .3, .3, 1), 2) %*% t(L)
  diag(S) <- 1
  x <- matrix(stats::rnorm(300 * 6), 300, 6) %*% chol(S)
  x <- sweep(sweep(x, 2L, c(1, 2, 3, 1, 2, 3), "*"), 2L, 1:6, "+")
  colnames(x) <- paste0("V", 1:6)
  x_na <- x
  x_na[cbind(1:40, rep_len(1:6, 40))] <- NA
  x_ord <- apply(x, 2L, function(z) findInterval(z, stats::quantile(z, c(.4, .8))))

  # `cases` are the rows behind the correlations of each fit.
  check <- function(dat, cases = dat, ...) {
    fit <- suppressWarnings(efa_fit(dat, n_factors = 2, ...))
    m <- colMeans(cases, na.rm = TRUE)
    s <- apply(cases, 2L, stats::sd, na.rm = TRUE)
    expect_equal(fit$item_moments[, c("mean", "sd")], cbind(mean = m, sd = s))

    rows <- which(stats::complete.cases(dat))
    top <- rows[order(-rowSums(dat[rows, ]))][1:20]
    for (method in c("regression", "Bartlett")) {
      full <- suppressWarnings(efa_scores(dat, f = fit, method = method))
      new <- suppressWarnings(efa_scores(dat[top, ], f = fit, method = method))
      one <- suppressWarnings(efa_scores(as.data.frame(dat)[top[1], ], f = fit, method = method))
      by_hand <- t((t(dat[top, ]) - m) / s) %*% full$weights
      expect_equal(new$scores, by_hand, tolerance = 1e-10, ignore_attr = TRUE)
      expect_equal(new$scores, full$scores[top, ], tolerance = 1e-10, ignore_attr = TRUE)
      expect_equal(one$scores, new$scores[1, , drop = FALSE], tolerance = 1e-10,
                   ignore_attr = TRUE)
    }
  }
  check(x)
  check(x_na)
  check(x_na, stats::na.omit(x_na), use = "complete.obs")
  check(x_na, stats::na.omit(x_na), estimator = "ML", se = "sandwich")
  check(x, cor_method = "spearman")
  check(x_ord, cor_method = "poly")

  # The deletion for DWLS is listwise also with pairwise `use`.
  x_ord[1:30, 1] <- NA
  check(x_ord, stats::na.omit(x_ord), cor_method = "poly", estimator = "DWLS")
})

test_that("new data can have a constant or an empty variable", {
  fs <- efa_scores(GRiPS_raw, f = efa_grips)
  x <- as.matrix(GRiPS_raw)[1:10, ]
  x[, 2] <- 3
  z <- scale(x, efa_grips$item_moments[, "mean"], efa_grips$item_moments[, "sd"])
  expect_equal(efa_scores(x, f = efa_grips)$scores, z %*% fs$weights, ignore_attr = TRUE)

  x[, 2] <- NA
  expect_warning(empty <- efa_scores(x, f = efa_grips), class = "efa_scores_incomplete_cases")
  expect_true(all(is.na(empty$scores)))
})

test_that("a solution without stored moments uses the moments of x", {
  L <- efa_grips$unrot_loadings
  fit_cor <- efa_fit(stats::cor(GRiPS_raw), n_factors = 1, n_obs = nrow(GRiPS_raw))
  expect_null(fit_cor$item_moments)
  x <- GRiPS_raw[1:50, ]
  for (f in list(L, fit_cor)) {
    fs <- suppressMessages(efa_scores(x, f = f))
    expect_equal(fs$scores, scale(x) %*% fs$weights, tolerance = 1e-10, ignore_attr = TRUE)
    expect_error(suppressMessages(efa_scores(x[1, ], f = f, rho = efa_grips$orig_R)),
                 class = "efa_scores_constant_var")
  }
  expect_snapshot(error = TRUE,
                  suppressMessages(efa_scores(x[1, ], f = L, rho = efa_grips$orig_R)))
})

test_that("only the model variables must be numeric, and the error names them", {
  x <- as.data.frame(GRiPS_raw)
  fs <- efa_scores(x, f = efa_grips)
  extra <- cbind(id = paste0("p", seq_len(nrow(x))), x, group = factor("a"))
  expect_equal(efa_scores(extra, f = efa_grips)$scores, fs$scores)

  as_ordered <- x
  as_ordered[c(2, 4)] <- lapply(x[c(2, 4)], factor, ordered = TRUE)
  expect_error(efa_scores(as_ordered, f = efa_grips), class = "efa_scores_bad_x")
  expect_snapshot(error = TRUE, efa_scores(as_ordered, f = efa_grips))
  expect_snapshot(error = TRUE, efa_scores(as.matrix(extra), f = efa_grips))

  # The codes that the hint gives are those of a fit from the factors.
  ord <- as.data.frame(lapply(x, factor, ordered = TRUE))
  fit_ord <- suppressWarnings(efa_fit(ord, n_factors = 1, cor_method = "poly"))
  expect_equal(fit_ord$item_moments[, "mean"], colMeans(data.matrix(ord)))

  # The answers 0 to 5 have the codes 1 to 6 in that fit, so the numbers shift the scores.
  expect_identical(unname(fit_ord$item_moments[, "min"]), rep(1, 8))
  expect_warning(suppressWarnings(efa_scores(x, f = fit_ord), classes = "efa_scores_cor_method"),
                 class = "efa_scores_coding")
  expect_no_warning(suppressWarnings(efa_scores(data.matrix(ord), f = fit_ord),
                                     classes = "efa_scores_cor_method"))
  expect_snapshot(suppressWarnings(shifted <- efa_scores(x, f = fit_ord),
                                   classes = "efa_scores_cor_method"))
  expect_lt(mean(shifted$scores), -.5)

  # Logical variables are read as 0 and 1.
  binary <- as.data.frame(x > 3)
  expect_equal(suppressMessages(efa_scores(binary, f = efa_grips$unrot_loadings)),
               suppressMessages(efa_scores(binary * 1, f = efa_grips$unrot_loadings)))
})

test_that("raw-data columns are aligned to the model by name, not position", {
  # Reversing the column order must not change the scores or weights: efa_scores
  # aligns x to the variable names carried by the model, not by column position.
  rev_idx <- rev(seq_len(ncol(GRiPS_raw)))

  fs_ordered  <- suppressMessages(
    efa_scores(GRiPS_raw, f = efa_grips, method = "Bartlett"))
  fs_shuffled <- suppressMessages(
    efa_scores(GRiPS_raw[, rev_idx], f = efa_grips, method = "Bartlett"))

  expect_equal(fs_shuffled$scores, fs_ordered$scores)
  expect_equal(fs_shuffled$weights, fs_ordered$weights)

  # Guard against a positional regression: scoring the shuffled columns by position
  # (the pre-alignment behaviour) gives materially different scores.
  positional <- scale(as.matrix(GRiPS_raw[, rev_idx])) %*% fs_ordered$weights
  expect_gt(max(abs(positional - fs_shuffled$scores)), 0.1)
})

test_that("column name alignment handles missing, extra, and unnamed columns", {
  # A model variable missing from x cannot be scored.
  expect_error(
    suppressMessages(efa_scores(GRiPS_raw[, -1], f = efa_grips, method = "Bartlett")),
    class = "efa_scores_missing_vars")

  fs_plain <- suppressMessages(
    efa_scores(GRiPS_raw, f = efa_grips, method = "Bartlett"))

  # Extra, non-model columns are ignored (dropped by name alignment).
  x_extra <- cbind(as.matrix(GRiPS_raw), extra_col = 0)
  fs_extra <- suppressMessages(
    efa_scores(x_extra, f = efa_grips, method = "Bartlett"))
  expect_equal(fs_extra$scores, fs_plain$scores)
  expect_identical(rownames(fs_extra$weights), rownames(fs_plain$weights))

  # Unnamed data fall back to positional matching (order already matches the model).
  x_unnamed <- unname(as.matrix(GRiPS_raw))
  fs_unnamed <- suppressMessages(
    efa_scores(x_unnamed, f = efa_grips, method = "Bartlett"))
  expect_equal(fs_unnamed$scores, fs_plain$scores, ignore_attr = TRUE)
  expect_error(efa_scores(x_unnamed[, -1], f = efa_grips), class = "efa_scores_x_dim")
})

test_that("alignment holds for the loadings-matrix path and multiple factors", {
  withr::local_seed(1)
  # A bare loading matrix with more than one factor exercises the path where the
  # scoring correlation is cor(x), recomputed from x: the reorder must precede it
  # so the weights stay consistent. Two factors also check that the score columns
  # stay matched under a column reorder. Both the standardized (Bartlett) and the
  # uncentered (components) score multiplications are covered.
  efa2 <- suppressMessages(suppressWarnings(
    efa_fit(GRiPS_raw, n_factors = 2, estimator = "PAF", rotation = "oblimin")))
  L   <- unclass(efa2$rot_loadings)
  Phi <- efa2$Phi
  rev_idx <- rev(seq_len(ncol(GRiPS_raw)))

  for (m in c("Bartlett", "components")) {
    fs_ordered <- suppressMessages(suppressWarnings(
      efa_scores(GRiPS_raw, f = L, phi = Phi, method = m)))
    fs_shuffled <- suppressMessages(suppressWarnings(
      efa_scores(GRiPS_raw[, rev_idx], f = L, phi = Phi, method = m)))

    expect_equal(fs_shuffled$scores, fs_ordered$scores, info = m)
    expect_equal(fs_shuffled$weights, fs_ordered$weights, info = m)
    expect_equal(dim(fs_ordered$scores), c(nrow(GRiPS_raw), 2L), info = m)
  }
})

test_that("named scoring and factor correlations are aligned to the loadings", {
  L <- unclass(efa_ob$rot_loadings)
  R <- test_models$baseline$cormat
  Phi <- efa_ob$Phi

  base <- suppressMessages(efa_scores(R, f = L, phi = Phi))

  var_perm <- rev(seq_len(nrow(R)))
  R_perm <- R[var_perm, var_perm]
  from_permuted_R <- suppressMessages(efa_scores(R_perm, f = L, phi = Phi))
  expect_equal(from_permuted_R$weights, base$weights)
  expect_equal(from_permuted_R$score_cor, base$score_cor)

  # A correlation matrix must use the same variable order on its two labelled axes.
  col_perm <- c(seq.int(2L, ncol(R)), 1L)
  R_axis_perm <- R[var_perm, col_perm]
  expect_error(
    suppressMessages(efa_scores(R, f = L, phi = Phi, rho = R_axis_perm)),
    class = "efa_scores_matrix_names"
  )

  fac_perm <- c(3L, 1L, 2L)
  Phi_perm <- Phi[fac_perm, fac_perm]
  from_permuted_Phi <- suppressMessages(efa_scores(R, f = L, phi = Phi_perm))
  expect_equal(from_permuted_Phi$weights, base$weights)
  expect_equal(from_permuted_Phi$score_cor, base$score_cor)

  # rho follows the same name alignment when raw observations are scored.
  R_grips <- stats::cor(GRiPS_raw)
  rho_base <- suppressMessages(
    efa_scores(GRiPS_raw, f = efa_grips, rho = R_grips, method = "regression"))
  grips_perm <- rev(seq_len(nrow(R_grips)))
  rho_perm <- suppressMessages(
    efa_scores(GRiPS_raw, f = efa_grips,
               rho = R_grips[grips_perm, grips_perm],
               method = "regression"))
  expect_equal(rho_perm$weights, rho_base$weights)
  expect_equal(rho_perm$scores, rho_base$scores)
})

test_that("invalid scoring-correlation matrices fail before matrix algebra", {
  L <- unclass(efa_ob$rot_loadings)
  R <- test_models$baseline$cormat

  expect_error(
    suppressMessages(efa_scores(R, f = L, phi = efa_ob$Phi,
                                rho = diag(nrow(R) - 1L))),
    class = "efa_scores_matrix_dim")

  R_asym <- R
  R_asym[1, 2] <- R_asym[1, 2] + 0.1
  expect_error(
    suppressMessages(efa_scores(R, f = L, phi = efa_ob$Phi, rho = R_asym)),
    class = "efa_scores_matrix_symmetric")

  R_bad_names <- R
  dimnames(R_bad_names) <- list(paste0("bad", seq_len(nrow(R))),
                                paste0("bad", seq_len(ncol(R))))
  expect_error(
    suppressMessages(efa_scores(R_bad_names, f = L, phi = efa_ob$Phi)),
    class = "efa_scores_matrix_names")

  # Matching name sets do not excuse inconsistent labels on the two axes.
  R_bad_axes <- R
  colnames(R_bad_axes) <- rev(colnames(R_bad_axes))
  expect_error(
    suppressMessages(efa_scores(R_bad_axes, f = L, phi = efa_ob$Phi)),
    class = "efa_scores_matrix_names")
})

test_that("score labels and uniqueness inputs fail or fall back cleanly", {
  R2 <- diag(2)
  dimnames(R2) <- list(c("v1", "v2"), c("v1", "v2"))

  # Missing factor labels are not valid data-frame row names; replace the whole
  # factor axis with deterministic labels before diagnostics are constructed.
  L_bad_factor_names <- matrix(c(.6, .2, .1, .5), 2, 2,
                               dimnames = list(c("v1", "v2"), c("F1", NA)))
  relabelled <- suppressMessages(efa_scores(R2, f = L_bad_factor_names))
  expect_identical(colnames(relabelled$weights), c("F1", "F2"))

  # Named raw data can only be aligned when its labels identify columns uniquely.
  x_bad_names <- GRiPS_raw
  colnames(x_bad_names)[2] <- colnames(x_bad_names)[1]
  expect_error(
    suppressMessages(efa_scores(x_bad_names, f = efa_grips)),
    class = "efa_scores_x_names"
  )

  # Bartlett/Anderson uniqueness weighting is undefined at exactly zero; do not
  # continue into 1 / 0 and return non-finite weights or an eigensolver error.
  L_zero_u2 <- matrix(c(1, .5), 2, 1,
                      dimnames = list(c("v1", "v2"), "F1"))
  expect_error(
    suppressMessages(efa_scores(R2, f = L_zero_u2, method = "Bartlett")),
    class = "efa_scores_nonpositive_uniqueness"
  )

  expect_error(
    suppressMessages(efa_scores(R2, f = matrix("x", 2, 1))),
    class = "efa_scores_bad_loadings"
  )
  L_nonfinite <- matrix(c(.5, Inf), 2, 1)
  expect_error(
    suppressMessages(efa_scores(R2, f = L_nonfinite)),
    class = "efa_scores_bad_loadings"
  )
  expect_error(
    suppressMessages(efa_scores(matrix("x", 4, 2), f = L_zero_u2)),
    class = "efa_scores_bad_x"
  )
})

test_that("accepted correlation round-off is canonicalized", {
  R_near <- diag(3)
  R_near[1, 2] <- .2 + 1e-10
  R_near[2, 1] <- .2
  dimnames(R_near) <- list(letters[1:3], letters[1:3])
  out <- .align_correlation_axis(R_near, 3L, letters[1:3], "rho")
  expect_identical(out, t(out))
  expect_identical(unname(diag(out)), rep(1, 3))

  R_outside <- R_near
  R_outside[1, 2] <- R_outside[2, 1] <- 1 + 1e-12
  expect_error(
    .align_correlation_axis(R_outside, 3L, letters[1:3], "rho"),
    class = "efa_scores_matrix_correlation"
  )
})

test_that("component scores stay raw-scale while their diagnostics are standardized", {
  # method = "components" multiplies the raw, uncentered data by the loadings, but
  # r.scores / score_cor / determinacy are computed from W' R W, i.e. they describe
  # scale(x) %*% W. With unequal item variances the two diverge, which is what the
  # help page states; every other method returns standardized scores, where they agree.
  withr::local_seed(42)
  R <- test_models$baseline$cormat
  L <- unclass(efa_ob$rot_loadings)
  p <- ncol(R)
  x <- matrix(stats::rnorm(300 * p), 300, p) %*% chol(R)
  x <- sweep(x, 2L, seq(1, 10, length.out = p), "*")  # unequal variances
  x <- x + 10                                         # and non-zero means
  colnames(x) <- rownames(L)

  fs <- suppressMessages(suppressWarnings(
    efa_scores(x, f = L, phi = efa_ob$Phi, method = "components")))

  expect_equal(fs$scores, x %*% fs$weights, ignore_attr = TRUE)
  # Uncentered. Taken on the absolute mean because a rotated factor carries no fixed
  # sign, so a column of the solution may be negated on another platform.
  expect_gt(min(abs(colMeans(fs$scores))), 1)
  expect_equal(unname(fs$r.scores),
               unname(stats::cor(scale(x) %*% fs$weights)), tolerance = 1e-8)
  expect_gt(max(abs(fs$r.scores - stats::cor(fs$scores))), 0.01)

  fs_b <- suppressMessages(suppressWarnings(
    efa_scores(x, f = L, phi = efa_ob$Phi, method = "Bartlett")))
  expect_equal(unname(fs_b$r.scores), unname(stats::cor(fs_b$scores)),
               tolerance = 1e-8)
})

test_that("FIML fits give regression scores from the observed variables of a case", {
  withr::local_seed(11)
  L2 <- cbind(c(.7, .6, .7, 0, 0, 0), c(0, 0, 0, .6, .7, .6))
  S2 <- L2 %*% matrix(c(1, .3, .3, 1), 2) %*% t(L2)
  diag(S2) <- 1
  x <- matrix(stats::rnorm(300 * 6), 300, 6) %*% chol(S2)
  x <- sweep(x, 2L, c(1, 2, 3, 1, 2, 3), "*") + 5
  colnames(x) <- paste0("V", 1:6)
  x[matrix(stats::runif(length(x)) < .05, nrow(x))] <- NA
  x[1, ] <- NA                                      # nothing observed
  x[2, 1:3] <- NA; x[2, 4:6] <- c(5, 6, 7)          # only the second factor observed
  fit <- efa_fit(x, n_factors = 2, cor_method = "fiml", estimator = "ML")

  # No warning other than the one for the case with nothing observed.
  expect_no_warning(fs <- withCallingHandlers(
    efa_scores(x, f = fit),
    efa_scores_incomplete_cases = function(w) invokeRestart("muffleWarning")))
  cc <- stats::complete.cases(x)
  n_inc <- sum(!cc) - 1L
  expect_identical(fs$settings$n_partial, n_inc)
  expect_identical(fs$settings$n_scored, nrow(x) - 1L)
  expect_true(all(is.na(fs$scores[1, ])))
  expect_false(anyNA(fs$scores[-1, ]))

  # Complete cases: the full weights on data standardized with the FIML moments.
  em <- .fiml_em_moments(x)
  z <- sweep(sweep(x, 2L, em$mu), 2L, sqrt(diag(em$sigma)), "/")
  expect_equal(fs$scores[cc, ], z[cc, ] %*% fs$weights, tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_equal(fit$item_moments, cbind(mean = em$mu, sd = sqrt(diag(em$sigma))),
               ignore_attr = TRUE)
  expect_identical(rownames(fit$item_moments), colnames(x))

  # New data are standardized with the moments of the fit, so a case gets the same score as in
  # the fitted sample. Three cases are fewer than the variables: an EM of their own would fail.
  rows <- c(2L, which(cc)[1:2])
  fs_new <- efa_scores(x[rows, ], f = fit)
  expect_equal(fs_new$scores, fs$scores[rows, ], tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(fs_new$settings$n_partial, 1L)

  # A pooled efa_mi() solution keeps no moments: the EM of `x` gives them.
  mi <- efa_mi(list(x, x), n_factors = 2, cor_method = "fiml", estimator = "ML")
  fs_mi <- suppressWarnings(efa_scores(x, f = mi))
  expect_equal(fs_mi$scores[cc, ], z[cc, ] %*% fs_mi$weights, tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_identical(fs_mi$settings$n_partial, n_inc)

  # Only the case with nothing observed is not scored, and a warning is given.
  expect_warning(efa_scores(x, f = fit), class = "efa_scores_incomplete_cases")

  # Other methods keep NA for every incomplete case.
  fs_b <- suppressWarnings(efa_scores(x, f = fit, method = "Bartlett"))
  expect_identical(fs_b$settings$n_partial, 0L)
  expect_identical(fs_b$settings$n_scored, sum(cc))
  expect_warning(efa_scores(x, f = fit, method = "Bartlett"),
                 class = "efa_scores_incomplete_cases")

  expect_snapshot(print(fs), transform = scrub_num)
  fs1 <- fs
  fs1$settings$n_partial <- 1L   # the singular branch of the print line
  expect_snapshot(print(fs1), transform = scrub_num)

  # Oracle: lavaan's lavPredict() with missing = "ml" on a model with every parameter
  # fixed at the fitted values (covariance metric), scored against the model-implied
  # matrix that lavaan uses.
  skip_on_cran()
  skip_if_not_installed("lavaan")
  fs_imp <- suppressWarnings(efa_scores(x, f = fit, rho = fit$model_implied_R))
  sdv <- sqrt(diag(em$sigma))
  Lam <- unclass(fit$rot_loadings)
  mod <- c(
    vapply(1:2, function(j) paste0("F", j, " =~ ", paste0(
      sprintf("%.15g", Lam[, j] * sdv), "*", colnames(x), collapse = " + ")),
      character(1)),
    "F1 ~~ 1*F1", "F2 ~~ 1*F2", sprintf("F1 ~~ %.15g*F2", fit$Phi[1, 2]),
    sprintf("%s ~~ %.15g*%s", colnames(x), (1 - fit$h2) * sdv^2, colnames(x)),
    sprintf("%s ~ %.15g*1", colnames(x), em$mu))
  lf <- suppressWarnings(lavaan::lavaan(paste(mod, collapse = "\n"),
                                        data = as.data.frame(x), missing = "ml"))
  idx <- lavaan::lavInspect(lf, "case.idx")
  expect_equal(unname(fs_imp$scores[idx, ]), unname(lavaan::lavPredict(lf)),
               tolerance = 1e-6)
})

test_that("print and summary output are stable", {
  skip_on_cran()

  # The printed values are eigen- and inverse-derived, so their last digits can drift
  # across BLAS implementations; scrub_num pins the layout, headers, and wording instead.

  # Brief print, raw-data scores.
  expect_snapshot(print(fs_grips), transform = scrub_num)

  # Brief print, correlation input (weights only).
  expect_snapshot(print(fs_ob_cor), transform = scrub_num)

  # Full summary: weight matrix, validity/univocality, and score intercorrelations.
  expect_snapshot(print(summary(fs_ob_cor)), transform = scrub_num)
})


test_that("the f error names the averaged matrix an efa_average object carries", {
  withr::local_seed(1)
  # An efa_average object is rejected while "a matrix" is listed as acceptable, and its
  # averaged loadings are exactly that. The message says where they are.
  avg <- suppressWarnings(suppressMessages(
    efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                estimator = c("PAF", "ULS"), rotation = "promax", type = "EFAtools",
                start_method = "psych", show_progress = FALSE)))

  e <- tryCatch(efa_scores(GRiPS_raw, f = avg), efa_scores_bad_f = function(e) e)
  expect_s3_class(e, "efa_scores_bad_f")

  # The component the message names is accepted. Supplied on its own it carries no factor
  # correlations, which efa_scores() reports itself (efa_scores_phi_null), so the message
  # does not have to.
  expect_s3_class(
    suppressMessages(efa_scores(test_models$baseline$cormat, f = avg$loadings$average)),
    "efa_scores")

  expect_snapshot(cat(conditionMessage(e)))
})

rm(efa_ob, efa_or, efa_grips, fs_ob_cor, fs_grips)
