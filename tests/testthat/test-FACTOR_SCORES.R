withr::local_seed(1)
EFA_raw <- suppressMessages(efa_fit(DOSPERT_raw, n_factors = 10, estimator = "PAF",
                                    rotation = "oblimin"))
fac_scores_raw <- FACTOR_SCORES(DOSPERT_raw, f = EFA_raw, method = "Bartlett")

EFA_cor <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500, estimator = "PAF",
                   rotation = "oblimin")
fac_scores_cor <- suppressMessages(FACTOR_SCORES(test_models$baseline$cormat,
                                                 f = EFA_cor))

EFA_unrot <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                     estimator = "PAF", rotation = "none")
fac_scores_unrot <- suppressMessages(FACTOR_SCORES(test_models$baseline$cormat,
                                                   f = EFA_unrot))

fac_scores_man <- suppressMessages(FACTOR_SCORES(test_models$baseline$cormat,
                                                 f = unclass(EFA_unrot$unrot_loadings)))

fs_fits <- list(raw = fac_scores_raw, cor = fac_scores_cor, unrot = fac_scores_unrot,
                man = fac_scores_man)

test_that("output is correct", {
  expect_identical(vapply(fs_fits, \(f) inherits(f, "FACTOR_SCORES"), TRUE),
                   setNames(rep(TRUE, length(fs_fits)), names(fs_fits)))

  cor_slots <- c("scores", "weights", "r.scores", "R2", "settings")
  expect_identical(lapply(fs_fits, names),
                   list(raw = c("scores", "weights", "r.scores", "missing", "R2", "settings"),
                        cor = cor_slots, unrot = cor_slots, man = cor_slots))
})

test_that("factor scores have the expected shape and recover a known factor", {
  skip_on_cran()

  # raw-data scores: one row per observation, one column per factor (guards against
  # a transposed or weight-matrix mix-up in the returned object)
  expect_equal(dim(fac_scores_raw$scores), c(nrow(DOSPERT_raw), 10L))
  expect_false(anyNA(fac_scores_raw$scores))

  # On a strongly unidimensional scale the single estimated factor score must track
  # the factor it represents; the mean item response is a faithful proxy for that
  # latent factor, so the two correlate almost perfectly.
  efa_1f <- suppressMessages(efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
                                     rotation = "none"))
  fs_1f <- suppressMessages(FACTOR_SCORES(GRiPS_raw, f = efa_1f, method = "Bartlett"))
  expect_equal(dim(fs_1f$scores), c(nrow(GRiPS_raw), 1L))
  expect_gt(abs(stats::cor(fs_1f$scores[, 1], rowMeans(GRiPS_raw))), 0.95)
})

test_that("settings are returned correctly", {
  expect_identical(lapply(fs_fits, \(f) names(f$settings)),
                   setNames(rep(list("method"), length(fs_fits)), names(fs_fits)))

  expect_equal(fac_scores_raw$settings$method, "Bartlett")
  # the default method is echoed by the same code for every input type
  expect_equal(fac_scores_cor$settings$method, "Thurstone")
})


test_that("warnings and errors are thrown correctly", {
  expect_error(FACTOR_SCORES(1:5), class = "efa_input_not_matrix")
  expect_error(FACTOR_SCORES(DOSPERT_raw, f = 1:5), class = "efa_scores_bad_f")
  expect_message(FACTOR_SCORES(test_models$baseline$cormat, f = EFA_cor), class = "efa_scores_needs_raw")
  expect_message(
    expect_message(FACTOR_SCORES(test_models$baseline$cormat,
                                 f = unclass(EFA_unrot$unrot_loadings)),
                   class = "efa_scores_phi_null"),
    class = "efa_scores_needs_raw")

})


test_that("a non-Pearson EFA with rho = NULL on raw data warns", {
  skip_on_cran()

  # When rho is NULL, psych derives the score machinery from the Pearson cor(x):
  # for regression-based methods the weights/scores, and for every method the
  # score intercorrelations (r.scores), become inconsistent with a non-Pearson
  # fit; warn unless the matching matrix is supplied via rho.
  efa_sp <- suppressMessages(efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
                                     rotation = "none", cor_method = "spearman"))
  expect_warning(FACTOR_SCORES(GRiPS_raw, f = efa_sp, method = "Thurstone"),
                 class = "efa_scores_cor_method")

  # Supplying the matching correlation via rho silences the warning.
  rho_sp <- stats::cor(GRiPS_raw, method = "spearman")
  expect_no_warning(FACTOR_SCORES(GRiPS_raw, f = efa_sp, rho = rho_sp,
                                  method = "Thurstone"),
                    class = "efa_scores_cor_method")

  # Bartlett weights/scores are correlation-free, but psych still computes
  # r.scores from the Pearson cor(x), so the warning still fires for a
  # non-Pearson fit with rho = NULL.
  expect_warning(FACTOR_SCORES(GRiPS_raw, f = efa_sp, method = "Bartlett"),
                 class = "efa_scores_cor_method")
})

test_that("components scores work on a raw data.frame and Anderson guards single factor", {
  skip_on_cran()

  # A data.frame raw input must be coerced to a matrix before `x %*% w`.
  # EFA_raw (file top) is the matching 10-factor DOSPERT fit and is still in scope.
  fs_comp <- FACTOR_SCORES(DOSPERT_raw, f = EFA_raw, method = "components")
  expect_s3_class(fs_comp, "FACTOR_SCORES")
  expect_equal(dim(fs_comp$scores), c(nrow(DOSPERT_raw), 10L))
  expect_false(anyNA(fs_comp$scores))

  # Anderson-Rubin orthogonalisation is undefined for a single factor; the wrapper raises
  # a classed error.
  efa_1f <- suppressMessages(efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
                                     rotation = "none"))
  expect_error(FACTOR_SCORES(GRiPS_raw, f = efa_1f, method = "Anderson"),
               class = "efa_scores_anderson_single")
})


# FACTOR_SCORES() delegates to efa_scores(). Its weights/scores/r.scores must
# reproduce psych::factor.scores() bit-for-bit on the non-Heywood fixtures; only the
# R2 slot differs: it is the determinacy^2 diag(S' R^-1 S), which for oblique fits
# diverges from psych's rowSums(pattern^2) approximation.
test_that("FACTOR_SCORES reproduces the psych engine bit-for-bit", {
  skip_on_cran()
  skip_if_not_installed("psych")

  fixtures <- list(
    list(x = DOSPERT_raw, f = EFA_raw, method = "Bartlett"),
    list(x = test_models$baseline$cormat, f = EFA_cor, method = "Thurstone"),
    list(x = test_models$baseline$cormat, f = EFA_unrot, method = "Thurstone")
  )

  for (fx in fixtures) {
    lbl <- paste0(fx$method, "/", if (.is_cormat(fx$x)) "cor" else "raw")
    new <- suppressMessages(suppressWarnings(
      FACTOR_SCORES(fx$x, f = fx$f, method = fx$method)))

    rot <- fx$f$settings$rotation
    L <- unclass(if (!identical(rot, "none")) fx$f$rot_loadings else fx$f$unrot_loadings)
    ps <- psych::factor.scores(x = as.matrix(fx$x), f = L, Phi = fx$f$Phi,
                               method = fx$method)

    expect_equal(new$weights, ps$weights, tolerance = 1e-12,
                 ignore_attr = TRUE, info = lbl)
    expect_equal(new$r.scores, ps$r.scores, tolerance = 1e-12,
                 ignore_attr = TRUE, info = lbl)
    if (is.null(ps$scores)) {
      expect_null(new$scores, info = lbl)
    } else {
      expect_equal(new$scores, ps$scores, tolerance = 1e-12,
                   ignore_attr = TRUE, info = lbl)
    }

    # R2 is the corrected native determinacy^2; for regression it is diag(S' R^-1 S).
    es <- suppressMessages(suppressWarnings(
      efa_scores(fx$x, f = fx$f,
                 method = if (fx$method == "Thurstone") "regression" else fx$method)))
    expect_equal(unname(new$R2), unname(es$determinacy$rho2),
                 tolerance = 1e-12, info = lbl)
    if (fx$method == "Thurstone") {
      Phi <- if (is.null(fx$f$Phi)) diag(ncol(L)) else unclass(fx$f$Phi)
      S <- L %*% Phi
      Rr <- unclass(fx$f$orig_R)
      expect_equal(unname(new$R2), unname(diag(t(S) %*% solve(Rr, S))),
                   tolerance = 1e-10, info = lbl)
    }
  }
})

test_that("FACTOR_SCORES keeps its legacy output shape and Thurstone alias", {
  efa_grips <- suppressMessages(efa_fit(GRiPS_raw, n_factors = 1, estimator = "PAF",
                                        rotation = "none"))
  # Legacy names: raw carries `missing`, correlation input does not.
  fs_raw <- suppressMessages(suppressWarnings(
    FACTOR_SCORES(GRiPS_raw, f = efa_grips, method = "Bartlett")))
  fs_cor <- suppressMessages(FACTOR_SCORES(test_models$baseline$cormat, f = EFA_cor))

  expect_named(fs_raw, c("scores", "weights", "r.scores", "missing", "R2", "settings"))
  expect_named(fs_cor, c("scores", "weights", "r.scores", "R2", "settings"))
  expect_s3_class(fs_raw, "FACTOR_SCORES")

  # "Thurstone" maps to efa_scores' "regression": identical weights.
  fs_thu <- suppressMessages(FACTOR_SCORES(test_models$baseline$cormat, f = EFA_cor,
                                           method = "Thurstone"))
  es_reg <- suppressMessages(efa_scores(test_models$baseline$cormat, f = EFA_cor,
                                        method = "regression"))
  expect_equal(fs_thu$weights, es_reg$weights, ignore_attr = TRUE)
})

test_that("a correlation matrix that does not fit the model is refused", {
  # FACTOR_SCORES() forwards to the check of efa_scores()
  expect_error(suppressMessages(FACTOR_SCORES(diag(5), f = EFA_cor)),
               class = "efa_scores_matrix_dim")
})

rm(EFA_raw, fac_scores_raw, EFA_cor, fac_scores_cor, EFA_unrot, fac_scores_unrot,
   fac_scores_man, fs_fits)
