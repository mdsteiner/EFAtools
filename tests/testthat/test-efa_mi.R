# Tests for efa_mi(): structure of the returned object, pooling math,
# classed conditions, bootstrap/MI pooling, and the print/format methods.

cormat <- test_models$baseline$cormat
p_vars <- ncol(cormat)
cormat_list <- list(cormat, cormat, cormat)

pooled_obl <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                         rotation = "promax")
pooled_orth <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                          rotation = "varimax")

# The single-solution counterpart of `pooled_obl`: pooling identical imputations must
# reproduce it, so several blocks below compare against the same fit. PAF extraction and
# promax rotation are deterministic, so one fit serves all of them.
single_obl <- efa_fit(cormat, n_factors = 3, n_obs = 500, estimator = "PAF",
                      rotation = "promax")

withr::local_seed(42)
grips_list <- lapply(1:3, function(i) {
  GRiPS_raw[sample(seq_len(nrow(GRiPS_raw)), replace = TRUE), ]
})
pooled_none <- suppressMessages(
  efa_mi(grips_list, n_factors = 1, estimator = "ML")
)

test_that("efa_mi returns a well-formed pooled object", {
  expect_s3_class(pooled_obl, c("efa_mi", "EFA_POOLED", "efa", "EFA"), exact = TRUE)

  core <- c("h2", "unrot_loadings", "vars_accounted", "fit_indices",
            "model_implied_R", "residuals", "orig_R", "settings", "fits",
            "alignment", "mi_diagnostics", "rot_loadings",
            "vars_accounted_rot", "Phi", "Structure")
  expect_true(all(core %in% names(pooled_obl)))

  expect_type(pooled_obl$h2, "double")
  expect_length(pooled_obl$h2, p_vars)
  expect_named(pooled_obl$h2)

  expect_s3_class(pooled_obl$unrot_loadings, "LOADINGS")
  expect_s3_class(pooled_obl$rot_loadings, "LOADINGS")
  expect_s3_class(pooled_obl$Structure, "LOADINGS")
  expect_identical(dim(unclass(pooled_obl$rot_loadings)), c(p_vars, 3L))

  expect_identical(dim(pooled_obl$Phi), c(3L, 3L))
  expect_equal(pooled_obl$Phi, t(pooled_obl$Phi))

  expect_equal(unname(diag(pooled_obl$model_implied_R)), rep(1, p_vars))
  expect_equal(unname(diag(pooled_obl$residuals)), rep(0, p_vars))

  expect_length(pooled_obl$fits, 3)
  expect_true(all(vapply(pooled_obl$fits, inherits, logical(1), "EFA")))
  expect_true(isTRUE(pooled_obl$alignment$converged))

  expect_type(pooled_obl$fit_indices, "list")
  expect_true(is.finite(pooled_obl$fit_indices$CAF))
  expect_true(is.finite(pooled_obl$fit_indices$RMSR))
})

test_that("pooled CAF reproduces the single-solution CAF on identical imputations", {
  # Pooling identical correlation matrices reproduces the single EFA solution, so
  # the pooled CAF (computed on the residual matrix with a unit diagonal) must
  # equal the CAF that efa_fit() reports for that solution.
  expect_equal(pooled_obl$fit_indices$CAF, single_obl$fit_indices$CAF, tolerance = 1e-6)
  expect_gt(pooled_obl$fit_indices$CAF, 0)
  expect_lt(pooled_obl$fit_indices$CAF, 1)
})

test_that("efa_mi records the pooling settings", {
  s <- pooled_obl$settings
  expect_true(s$pooled)
  expect_identical(s$n_imputations, 3L)
  expect_identical(s$align_unrotated, "signed_tucker_congruence")
  expect_equal(s$ci, 0.95)
  expect_null(s$rotation_diagnostics)
  # promax has no random starts, so the fits record no optima.
  expect_null(pooled_obl$mi_admissibility$multiple_optima)
  # no bootstrap arrays were available, so the pooled object must not claim SEs;
  # neither the current names nor the historic flattened ones may appear.
  expect_identical(s$se, "none")
  expect_false(any(c("SE", "CI", "replicates", "MI",
                     "vcov_unrot_loadings", "Gamma",
                     "boot.SE", "boot.CI", "boot.arrays", "boot.MI") %in%
                     names(pooled_obl)))
})

test_that("efa_mi records the component fits' admissibility", {
  adm <- pooled_obl$mi_admissibility
  expect_identical(adm$m, 3L)
  expect_identical(adm$n_heywood_items, c(0L, 0L, 0L))
  expect_identical(adm$heywood_imputations, integer(0))
  expect_identical(adm$nonconverged, integer(0))
  expect_true(all(is.finite(adm$iter)))

  # The record is read off the component fits, so an inadmissible or non-converged
  # component is captured whatever the pooled matrix looks like.
  affected <- pooled_obl$fits
  affected[[1]]$heywood <- c(V1 = 1L, V5 = 5L)
  affected[[3]]$heywood <- c(V3 = 3L)
  affected[[3]]$convergence <- 1L
  adm_affected <- .efa_pooled_admissibility(affected)
  expect_identical(adm_affected$n_heywood_items, c(2L, 0L, 1L))
  expect_identical(adm_affected$heywood_imputations, c(1L, 3L))
  expect_identical(adm_affected$nonconverged, 3L)
})

test_that("summary() reports component Heywood cases behind a clean pooled count", {
  # Averaging aligned solutions pulls boundary communalities back inside the admissible
  # range, so a pool of improper solutions can have a proper pooled matrix. The pooled
  # count alone then reads as an all-clear for the analysis.

  affected <- pooled_obl
  affected$fits[[1]]$heywood <- c(V1 = 1L, V5 = 5L)
  affected$fits[[3]]$heywood <- c(V3 = 3L)
  affected$mi_admissibility <- .efa_pooled_admissibility(affected$fits)

  heywood_line <- function(x) {
    grep("^Heywood cases:", cli::ansi_strip(format(summary(x))), value = TRUE)
  }
  # Three flags, not three distinct variables: a variable flagged in two imputations
  # counts once per imputation.
  expect_identical(heywood_line(affected),
                   "Heywood cases: 0 pooled (3 flags across 2 of 3 imputations)")

  # A pool whose component fits were all proper keeps the unqualified count.
  expect_identical(heywood_line(pooled_obl), "Heywood cases: 0")
})

test_that("a pool of improper component fits does not report zero Heywood cases", {
  skip_on_cran()

  # One small imputation among larger ones: several component fits hit the uniqueness
  # boundary while their average stays well inside the admissible range.
  withr::local_seed(3)
  imps <- lapply(1:6, function(i) {
    n <- if (i == 1L) 45L else 300L
    UPPS_raw[sample.int(nrow(UPPS_raw), n, replace = TRUE), 1:12]
  })
  pooled <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 4, estimator = "ML", rotation = "varimax")
  ))

  # precondition: the components really are improper and the pooled matrix is not
  expect_gt(sum(pooled$mi_admissibility$n_heywood_items), 0)
  expect_lt(max(pooled$h2), 1)

  expect_match(
    grep("^Heywood cases:", cli::ansi_strip(format(summary(pooled))), value = TRUE),
    "imputations)", fixed = TRUE
  )
})

test_that("rotation variants include exactly the applicable components", {
  # orthogonal: rotated loadings but no factor intercorrelations
  expect_s3_class(pooled_orth$rot_loadings, "LOADINGS")
  expect_true(!is.null(pooled_orth$vars_accounted_rot))
  expect_null(pooled_orth$Phi)
  expect_null(pooled_orth$Structure)

  # unrotated: no rotated components at all
  expect_null(pooled_none$rot_loadings)
  expect_null(pooled_none$vars_accounted_rot)
  expect_null(pooled_none$Phi)
  expect_null(pooled_none$Structure)
  expect_null(pooled_none$alignment)
})

test_that("alignment variants produce well-formed pooled objects", {
  # The rotated solutions are aligned to the medoid imputation.
  expect_identical(pooled_obl$alignment$method, "medoid")
  expect_equal(unclass(pooled_obl$alignment$target),
               unclass(pooled_obl$fits[[pooled_obl$alignment$anchor]]$rot_loadings),
               tolerance = 1e-12)

  # align_unrotated = "procrustes": orthogonal Procrustes of the unrotated axes
  pr <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                   rotation = "none", align_unrotated = "procrustes")
  expect_identical(pr$settings$align_unrotated, "procrustes")
  expect_s3_class(pr$unrot_loadings, "LOADINGS")

  # align_unrotated = "none": average the unrotated loadings as returned. With
  # identical imputations the pooled result must equal the single fit.
  nn <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                   rotation = "none", align_unrotated = "none")
  expect_identical(nn$settings$align_unrotated, "none")
  single <- efa_fit(cormat, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "none")
  expect_equal(unclass(nn$unrot_loadings), unclass(single$unrot_loadings),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("the pooled oblique solution does not depend on the imputation order", {
  skip_on_cran()

  # One atypical imputation among larger ones, so that the reference decides the
  # pooled orientation.
  withr::local_seed(11)
  imps <- lapply(1:4, function(i) {
    n <- if (i == 1L) 60L else 250L
    GRiPS_raw[sample.int(nrow(GRiPS_raw), n, replace = TRUE), ]
  })
  fit_mi <- function(dl, ...) {
    suppressWarnings(efa_mi(dl, n_factors = 2, estimator = "ML", ...))
  }
  perm <- c(3L, 1L, 4L, 2L)

  pooled <- fit_mi(imps)
  pooled_perm <- fit_mi(imps[perm])
  # The oblique Procrustes rotations draw random starts, so the solutions agree to the
  # accuracy of that optimizer.
  expect_equal(unclass(pooled_perm$rot_loadings), unclass(pooled$rot_loadings),
               tolerance = 1e-5)
  expect_equal(pooled_perm$Phi, pooled$Phi, tolerance = 1e-5)
  expect_identical(perm[pooled_perm$alignment$anchor], pooled$alignment$anchor)

  # The former alignment arguments are deprecated and ignored.
  muffle <- function(w) invokeRestart("muffleWarning")
  expect_warning(
    old <- withCallingHandlers(
      efa_mi(imps, n_factors = 2, estimator = "ML", target_method = "consensus",
             consensus_args = list(start = 1)),
      efa_heywood = muffle, efa_pooled_unequal_n = muffle
    ),
    class = "lifecycle_warning_deprecated"
  )
  expect_equal(unclass(old$rot_loadings), unclass(pooled$rot_loadings), tolerance = 1e-5)
})

# The pooled solution is the mean of the aligned solutions, rotated once more.
rot_L <- kronecker(diag(3), c(.8, .7, .6, .5))
rot_R <- rot_L %*% (diag(.5, 3) + .5) %*% t(rot_L)
diag(rot_R) <- 1
rot_imps <- withr::with_seed(12, lapply(1:3, function(i) {
  X <- matrix(stats::rnorm(200 * 12), 200) %*% chol(rot_R)
  colnames(X) <- paste0("V", 1:12)
  X
}))
fit_rot_mi <- function(rotation, ..., estimator = "ML") {
  efa_mi(rot_imps, n_factors = 3, estimator = estimator, rotation = rotation, ..., seed = 1)
}
# Mean of the solutions that were aligned to the medoid, before the last rotation.
aligned_mean <- function(x) {
  s <- x$alignment$target_rotations
  a <- x$alignment$anchor
  s[[a]] <- list(loadings = x$alignment$target, Phi = x$fits[[a]]$Phi)
  Phi <- if (!is.null(x$Phi)) Reduce(`+`, lapply(s, `[[`, "Phi")) / length(s)
  list(L = Reduce(`+`, lapply(s, function(z) unclass(z$loadings))) / length(s), Phi = Phi)
}

test_that("the pooled rotated solution is an optimum of the requested rotation", {
  controls <- list(oblimin = rotate_control(), promax = rotate_control(k = 3, precision = 1e-10),
                   varimax = rotate_control(precision = 1e-10))
  for (rot in names(controls)) {
    pooled <- fit_rot_mi(rot, rotate_control = controls[[rot]])
    L <- unclass(pooled$rot_loadings)
    Phi <- pooled$Phi %||% diag(3)
    again <- .rotate_matched(L %*% t(chol(Phi)), L, function(x) {
      .rotate_from_control(x, rot, controls[[rot]], random_starts = 0)
    })
    expect_equal(again$loadings, L, tolerance = 1e-4, info = rot)
    if (rot != "varimax") expect_equal(again$Phi, Phi, tolerance = 1e-4, info = rot)

    # The mean before the last rotation is another solution with the same fit.
    before <- aligned_mean(pooled)
    expect_gt(max(abs(before$L - L)), 1e-3)
    common <- before$L %*% (before$Phi %||% diag(3)) %*% t(before$L)
    expect_equal(L %*% Phi %*% t(L), common, tolerance = 1e-8, info = rot)
    expect_equal(pooled$h2, diag(common), tolerance = 1e-8, info = rot)
  }
})

test_that("the pooled simplimax solution stays at the optimum of equal imputations", {
  skip_on_cran()
  x <- DOSPERT_raw[1:400, 1:12]
  pooled <- suppressWarnings(efa_mi(list(x, x), n_factors = 3, estimator = "ULS",
                                    rotation = "simplimax", seed = 1))
  expect_equal(unclass(pooled$rot_loadings), unclass(pooled$fits[[1]]$rot_loadings),
               tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(pooled$Phi, pooled$fits[[1]]$Phi, tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("the pooled bifactor solution has the general factor first", {
  # The first group factor explains more variance than the general factor.
  L <- cbind(.4, kronecker(diag(3), rep(1, 5)) %*% diag(c(.75, .6, .6)))
  L[c(6, 7), 2:3] <- cbind(c(.75, .75), 0)
  R <- tcrossprod(L)
  diag(R) <- 1
  imps <- withr::with_seed(3, lapply(1:3, function(i) {
    X <- matrix(stats::rnorm(1000 * 15), 1000) %*% chol(R)
    colnames(X) <- paste0("V", 1:15)
    X
  }))
  pooled <- efa_mi(imps, n_factors = 4, estimator = "ML", rotation = "bifactorT", seed = 1)
  congruence <- .tucker_congruence(L, unclass(pooled$rot_loadings))
  best <- apply(abs(congruence), 1, max)
  expect_identical(unname(which.max(abs(congruence[1, ]))), 1L)
  expect_gt(min(best), .95)
})

test_that("the pooled intervals of the rotated solution are centered on the estimates", {
  center <- function(ci) (ci$lower + ci$upper) / 2
  for (se in c("information", "np-boot")) {
    b_boot <- if (se == "np-boot") list(b_boot = 6)
    pooled <- do.call(fit_rot_mi, c(list("oblimin", se = se), b_boot))
    for (nm in c("rot_loadings", "Phi", "Structure")) {
      est <- unclass(pooled[[nm]])
      expect_equal(center(pooled$CI[[nm]]), est, tolerance = 1e-8, ignore_attr = TRUE,
                   info = paste(se, nm))
    }
  }
})

test_that("a pooled solution that cannot be rotated stays the mean of the aligned solutions", {
  local_mocked_bindings(.rotate_matched = function(...) stop("no rotation"))
  expect_warning(pooled <- fit_rot_mi("oblimin"), class = "efa_pooled_align_failed")
  before <- aligned_mean(pooled)
  expect_equal(unclass(pooled$rot_loadings), before$L, ignore_attr = TRUE)
  expect_equal(pooled$Phi, before$Phi, ignore_attr = TRUE)
})

test_that("the last rotation of the pooled solution gives its own warnings", {
  # Only this rotation has no random starts, so the component fits converge.
  rotate <- .rotate_from_control
  local_mocked_bindings(.rotate_from_control = function(L, rotation, rotate_control,
                                                        random_starts) {
    if (random_starts == 0) .warn_rotation_no_convergence(FALSE, 1000)
    rotate(L, rotation, rotate_control, random_starts)
  })
  expect_warning(pooled <- fit_rot_mi("oblimin"), class = "efa_rotation_no_convergence")
  expect_false(isTRUE(all.equal(unclass(pooled$rot_loadings), aligned_mean(pooled)$L,
                                check.attributes = FALSE)))
})

test_that("procrustes_args forwards algorithm controls and nothing else", {
  target <- matrix(0, p_vars, 3)
  reserved <- list(list(a = target), list(target = target),
                   list(rotation = "orthogonal"), list(s = diag(3)),
                   # partially spelled names are matched the way do.call() matches them
                   list(tar = target), list(A = target), list(Tar = target))
  for (args in reserved) {
    expect_error(
      efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
             rotation = "promax", procrustes_args = args),
      class = "efa_pooled_bad_procrustes_args"
    )
  }

  # An unknown name is rejected here rather than surfacing as an unused-argument error
  # from inside the alignment, and an unnamed element cannot be matched at all.
  expect_error(
    efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
           rotation = "promax", procrustes_args = list(oblique_maxitt = 5)),
    class = "efa_pooled_bad_procrustes_args"
  )
  expect_error(
    efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
           rotation = "promax", procrustes_args = list(50)),
    class = "efa_pooled_bad_procrustes_args"
  )

  # A genuine control reaches efa_procrustes(): capping the oblique solver at one
  # iteration stops the alignment exactly there.
  tuned <- suppressWarnings(efa_mi(
    cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "promax",
    procrustes_args = list(oblique_maxit = 1L)
  ))
  expect_identical(
    vapply(tuned$alignment$target_rotations[-1L],
           function(x) as.numeric(x$iterations), numeric(1)),
    rep(1, length(cormat_list) - 1L)
  )
  expect_false(tuned$alignment$converged)
})

test_that("pooling identical imputations reproduces the single fit", {
  # unrotated alignment is a pure sign/permutation step, so it must be exact
  expect_equal(unclass(pooled_obl$unrot_loadings),
               unclass(single_obl$unrot_loadings),
               tolerance = 1e-10, ignore_attr = TRUE)
  # the pooled solution is rotated again from another start, which recovers the promax
  # solution up to the tolerance of the rotation
  expect_equal(unclass(pooled_obl$rot_loadings),
               unclass(single_obl$rot_loadings),
               tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(pooled_obl$Phi, single_obl$Phi, tolerance = 1e-3,
               ignore_attr = TRUE)
  expect_equal(pooled_obl$orig_R, cormat, ignore_attr = TRUE)
})

test_that("pooled components are internally consistent", {
  L <- unclass(pooled_obl$rot_loadings)
  Phi <- pooled_obl$Phi

  expect_equal(unclass(pooled_obl$Structure), L %*% Phi, ignore_attr = TRUE)
  expect_equal(unname(pooled_obl$h2), unname(diag(L %*% Phi %*% t(L))))

  res <- pooled_obl$orig_R - pooled_obl$model_implied_R
  diag(res) <- 0
  expect_equal(pooled_obl$residuals, res, ignore_attr = TRUE)
})

test_that("RMSR is the root mean square of the unique off-diagonal residuals", {
  for (pooled in list(pooled_obl, pooled_orth, pooled_none)) {
    res <- pooled$residuals
    expect_equal(pooled$fit_indices$RMSR,
                 sqrt(mean(res[upper.tri(res)]^2)))
    # The pooled residual matrix is symmetric, which is why counting each residual
    # pair twice instead of once cannot change that mean square.
    expect_equal(res, t(res), ignore_attr = TRUE)
    expect_equal(pooled$fit_indices$RMSR,
                 sqrt(mean(res[row(res) != col(res)]^2)))
  }
})

test_that("the deprecated rmsr_upper is accepted, warned about, and ignored", {
  expect_warning(
    deprecated <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                         rotation = "promax", rmsr_upper = TRUE),
    class = "lifecycle_warning_deprecated"
  )
  expect_equal(deprecated$fit_indices$RMSR, pooled_obl$fit_indices$RMSR)

  expect_warning(
    flipped <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                      rotation = "promax", rmsr_upper = FALSE),
    class = "lifecycle_warning_deprecated"
  )
  expect_equal(flipped$fit_indices$RMSR, pooled_obl$fit_indices$RMSR)
  # The deprecated argument records no setting.
  expect_null(pooled_obl$settings$rmsr_upper)
})

test_that("pooled fit indices pool the imputation chi-squares", {
  fi <- pooled_none$fit_indices
  md <- pooled_none$mi_diagnostics
  expect_identical(fi$pool_method, "D4")
  # The reported names and their order are pinned by one shared definition, so a new
  # index cannot be added to the assembled list without also being placed there.
  expect_identical(names(fi), EFAtools:::.efa_pooled_fit_index_order)
  expect_equal(fi$df, pooled_none$fits[[1]]$fit_indices$df)
  expect_true(is.finite(fi$chi) && fi$chi >= 0)
  expect_true(is.finite(fi$p_chi))
  expect_true(is.finite(fi$RMSR))

  # The pooled set reports CFI/TLI as the average of the per-imputation indices
  # (kept in range and consistent with the component fits; verified in
  # test-efa_mi-cfi-scale.R). The separately pooled (N - 1)-scale model and
  # baseline noncentralities remain exposed via mi_diagnostics chi_cfi /
  # chi_null_cfi for reconciliation against lavaan.mi, while ECVI keeps the
  # reported pooled chi-square. No mislabeled Fm.
  expect_true(is.finite(fi$TLI))
  expect_true(is.finite(fi$ECVI))
  expect_null(fi$Fm)
  expect_true(is.finite(md$chi_cfi))
  expect_true(is.finite(md$chi_null_cfi))
  N_used <- pooled_none$settings$N
  n_vars <- ncol(pooled_none$orig_R)
  n_params <- n_vars * (n_vars + 1) / 2 - fi$df
  expect_equal(fi$ECVI, (fi$chi + 2 * n_params) / (N_used - 1))

  # The diagnostics live in the top-level slot only; `fit_indices` holds scalars, the
  # same shape a single efa_fit() returns.
  expect_null(fi$mi_diagnostics)
  expect_true(all(vapply(fi, function(v) {
    (is.numeric(v) || is.character(v)) && length(v) == 1L
  }, logical(1))))

  expect_identical(md$m, 3L)
  expect_gte(md$ARIV, 0)
  expect_gte(md$FMI, 0)
  expect_lte(md$FMI, 1)

  # the pooled observed correlation matrix is the mean across imputations
  R_mean <- Reduce(`+`, lapply(pooled_none$fits, function(f) f$orig_R)) / 3
  expect_equal(pooled_none$orig_R, R_mean, ignore_attr = TRUE)
})

test_that(".efa_pooled_D2 ARIV matches the Li et al. (1991) formula", {
  # The average relative increase in variance is the between-imputation variance
  # of the sqrt-transformed statistics, i.e. (1 + 1/M) * var(sqrt(chi^2)).
  chis <- c(30, 35, 50)
  d2 <- .efa_pooled_D2(chis, df = 20)
  expect_equal(d2$ARIV, (1 + 1 / length(chis)) * stats::var(sqrt(chis)))
  expect_equal(d2$FMI, d2$ARIV / (1 + d2$ARIV))
})

test_that("a negative D2 statistic is reported as such, and the pooled fit stays in range", {
  # The pooling statistic is returned unfloored, so it can go negative when the
  # between-imputation variability of the component statistics exceeds the pooled
  # discrepancy; that is a diagnostic of the pool. The fit it feeds must not inherit
  # it: the pooled chi-square is floored at zero and its p-value is 1.
  d2 <- .efa_pooled_D2(c(10, 20, 40, 60, 80), df = 33)
  expect_lt(d2$F, 0)
  expect_identical(d2$chi, 0)
  expect_identical(d2$p, 1)
  expect_gt(d2$ARIV, 0)

  # An ordinary pool keeps a positive statistic and a chi-square derived from it.
  ok <- .efa_pooled_D2(c(30, 35, 50), df = 20)
  expect_gt(ok$F, 0)
  expect_equal(ok$chi, ok$df1 * ok$F)
})

test_that(".efa_pooled_D4 follows Chan and Meng (2022)", {
  chis <- c(30, 35, 50)
  d4 <- .efa_pooled_D4(chis, chi_stack = 28, df = 20)
  ariv <- (3 + 1) / (20 * 2) * (mean(chis) - 28)
  expect_equal(d4$ARIV, ariv)
  expect_equal(d4$F, 28 / (20 * (1 + ariv)))
  expect_equal(d4$df2, 20 * 2 * (1 + 1 / ariv)^2)
  expect_equal(d4$p, stats::pf(d4$F, 20, d4$df2, lower.tail = FALSE))
  expect_equal(d4$chi, 20 * d4$F)

  # A stacked statistic above the mean gives no between-imputation variance.
  flat <- .efa_pooled_D4(chis, chi_stack = 60, df = 20)
  expect_identical(flat$ARIV, 0)
  expect_identical(flat$df2, Inf)
  expect_equal(flat$p, stats::pchisq(60, 20, lower.tail = FALSE))
})

test_that("ML pools with D4 and reproduces the single fit on identical imputations", {
  pooled_ml <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "ML",
                      rotation = "none")
  single_ml <- efa_fit(cormat, n_factors = 3, n_obs = 500, estimator = "ML",
                       rotation = "none")
  expect_identical(pooled_ml$fit_indices$pool_method, "D4")
  expect_equal(pooled_ml$mi_diagnostics$ARIV, 0, tolerance = 1e-6)
  expect_equal(pooled_ml$fit_indices$chi, single_ml$fit_indices$chi, tolerance = 1e-5)
  expect_equal(pooled_ml$fit_indices$RMSEA, single_ml$fit_indices$RMSEA, tolerance = 1e-5)

  # Estimators without a likelihood keep D2.
  expect_identical(pooled_obl$fit_indices$pool_method, "D2")

  # A mean correlation matrix that ML cannot fit leaves D4 for D2.
  bad <- cormat
  bad[1, 2] <- bad[2, 1] <- .999
  bad[1, 3] <- bad[3, 1] <- -.999
  expect_null(.efa_pooled_stacked_chis(pooled_ml$fits, bad, 500))
})

test_that("D4 agrees with lavaan.mi", {
  skip_on_cran()
  skip_if_not_installed("lavaan.mi")
  skip_if_not_installed("mice")

  withr::local_seed(5)
  d <- as.data.frame(GRiPS_raw[, 1:8])
  for (j in seq_along(d)) d[sample(nrow(d), round(.2 * nrow(d))), j] <- NA
  imps <- mice::complete(mice::mice(d, m = 5, method = "norm", printFlag = FALSE), "all")
  imps <- lapply(imps, function(x) as.data.frame(scale(x)))

  ours <- efa_mi(imps, n_factors = 1, estimator = "ML")
  fit <- suppressWarnings(lavaan.mi::cfa.mi(
    paste("f =~", paste(names(d), collapse = " + ")), data = imps, std.lv = TRUE
  ))
  lav <- lavaan.mi::lavTestLRT.mi(fit, test = "D4")
  # lavaan uses the N scale and one stacked mean and variance; efa_mi uses the (N - 1)
  # scale and standardizes each imputation, so the two differ by O(1/N).
  md <- ours$mi_diagnostics
  expect_equal(md$chi_cfi / ours$fit_indices$df, lav["fit", "F"], tolerance = .01)
  expect_equal(md$ARIV, lav["fit", "RIV"], tolerance = .02)
})

test_that("component warnings are given once per kind, with their class", {
  # Without N, every component fit warns that the chi-square fit indices are unavailable.
  classes <- character(0)
  withCallingHandlers(
    efa_mi(cormat_list, n_factors = 3, estimator = "PAF", rotation = "none"),
    warning = function(w) {
      classes <<- c(classes, class(w)[[1L]])
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(sum(classes == "efa_fit_na_n"), 1L)
})

test_that("p, fit_pool_method, and rmsea_ci_level are deprecated", {
  expect_warning(
    old <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
                  rotation = "promax", p = .1),
    class = "lifecycle_warning_deprecated"
  )
  expect_equal(old$settings$ci, .9)
  expect_warning(
    efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
           rotation = "promax", fit_pool_method = "D2"),
    class = "lifecycle_warning_deprecated"
  )
  expect_warning(
    efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF",
           rotation = "promax", rmsea_ci_level = .95),
    class = "lifecycle_warning_deprecated"
  )
})

test_that("ci sets the level of the pooled intervals", {
  # N = 20000 so that no unrotated SE is withheld (the orientation of factors 2 and 3 of the
  # baseline model is weakly determined at N = 500).
  narrow <- efa_mi(cormat_list, n_factors = 3, n_obs = 20000, estimator = "ML",
                   rotation = "none", se = "information", ci = .8)
  expect_equal(narrow$settings$ci, .8)
  wide <- efa_mi(cormat_list, n_factors = 3, n_obs = 20000, estimator = "ML",
                 rotation = "none", se = "information")
  width <- function(x) x$CI$unrot_loadings$upper - x$CI$unrot_loadings$lower
  expect_true(all(width(narrow) < width(wide)))
})

test_that("a weak orientation under a rotation gives no condition", {
  withr::local_seed(1)
  # The baseline model at N = 500 has a weakly determined orientation of factors 2 and 3.
  expect_no_warning(expect_no_message(
    pooled <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "ML", se = "information")
  ))
  expect_true(anyNA(pooled$SE$unrot_loadings))
  expect_false(anyNA(pooled$SE$rot_loadings))
})

test_that("the sandwich route gives the SE warning of the pooled fit only", {
  skip_on_cran()
  # The component SEs are not reported on this route, so their warnings are not passed on.
  U <- chol(cormat)
  imps <- lapply(1:3, function(i) {
    withr::with_seed(300 + i, matrix(stats::rnorm(500 * ncol(cormat)), 500) %*% U)
  })
  w <- character()
  withCallingHandlers(
    efa_mi(imps, n_factors = 3, estimator = "ML", se = "sandwich", rotation = "none"),
    warning = function(x) {
      w <<- c(w, class(x)[[1L]])
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(sum(w == "efa_se_unreliable"), 1L)
})

test_that("one seed gives each imputation its own bootstrap resamples", {
  skip_on_cran()

  withr::local_seed(20260812)
  d <- GRiPS_raw[sample(seq_len(nrow(GRiPS_raw)), 200, replace = TRUE), 1:5]
  # Identical imputations: equal bootstrap SEs would mean equal resamples.
  same <- suppressWarnings(
    efa_mi(list(d, d), n_factors = 1, estimator = "ML", se = "np-boot", b_boot = 20,
           seed = 3)
  )
  expect_false(isTRUE(all.equal(same$fits[[1]]$SE$unrot_loadings,
                                same$fits[[2]]$SE$unrot_loadings)))
  expect_equal(same$settings$seed, 3)

  # Without b_boot, each imputation draws 200 bootstrap samples, however `se` is spelled.
  default_b <- suppressWarnings(
    efa_mi(list(d, d), n_factors = 1, estimator = "ML", se = "NP", seed = 3)
  )
  expect_equal(default_b$fits[[1]]$settings$b_boot, 200)
})

test_that("seed and b_boot in the dots govern the whole pooled call", {
  skip_on_cran()

  withr::local_seed(20260812)
  boot_list <- lapply(1:2, function(i) {
    GRiPS_raw[sample(seq_len(nrow(GRiPS_raw)), 200, replace = TRUE), 1:5]
  })
  run <- function(seed) {
    suppressWarnings(suppressMessages(
      efa_mi(boot_list, n_factors = 1, estimator = "ML", se = "np-boot",
             b_boot = 4, seed = seed)
    ))
  }

  a <- run(99)
  b <- run(99)
  expect_identical(a$SE$unrot_loadings, b$SE$unrot_loadings)
  # b_boot is the per-imputation replicate count and is recorded as such
  expect_equal(a$settings$b_boot, 4)
  expect_identical(dim(a$replicates$unrot_loadings[[1]])[1], 4L)

  # A different seed moves the bootstrap SEs, so the reproducibility above is not
  # vacuous ...
  expect_false(isTRUE(all.equal(a$SE$unrot_loadings, run(100)$SE$unrot_loadings)))

  # ... and the caller's own random stream is left where it was.
  set.seed(7)
  expected <- stats::runif(1)
  set.seed(7)
  invisible(run(99))
  expect_identical(stats::runif(1), expected)
})

test_that("efa_mi validates its arguments with classed conditions", {
  expect_error(
    efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "PAF", ci = 1),
    class = "efa_pooled_bad_ci"
  )
  # A failed imputation still gives the warnings of the fits before it.
  bad_list <- list(cormat, cormat, cormat[1:2, 1:2])
  expect_warning(
    expect_error(efa_mi(bad_list, n_factors = 3, estimator = "PAF", rotation = "none"),
                 class = "efa_pooled_fit_failed"),
    class = "efa_fit_na_n"
  )
  # Too few imputations signals the documented condition class, not a bare
  # assertion error, and does so before any component fit is run.
  expect_error(
    efa_mi(list(cormat), n_factors = 3, n_obs = 500, estimator = "PAF",
               rotation = "none"),
    class = "efa_pooled_min_fits"
  )
  expect_error(
    efa_mi(list(), n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "none"),
    class = "efa_pooled_min_fits"
  )
})

test_that("a mids object gives its completed data sets", {
  skip_if_not_installed("mice")
  withr::local_seed(2)
  d <- as.data.frame(GRiPS_raw[1:300, ])
  for (j in seq_along(d)) d[sample(nrow(d), 15), j] <- NA
  imp <- mice::mice(d, m = 2, printFlag = FALSE, seed = 4)
  from_mids <- efa_mi(imp, n_factors = 1)
  from_list <- efa_mi(mice::complete(imp, "all"), n_factors = 1)
  expect_equal(from_mids$unrot_loadings, from_list$unrot_loadings, tolerance = 1e-12)
  expect_length(from_mids$fits, 2L)
})

test_that("an imputed data set with missing values is refused", {
  x <- as.matrix(GRiPS_raw)
  x_na <- x
  x_na[1, 1] <- NA
  expect_error(efa_mi(list(x, x_na), n_factors = 1), class = "efa_pooled_incomplete_data")
  expect_snapshot(error = TRUE, efa_mi(list(x, x_na), n_factors = 1))
  expect_snapshot(error = TRUE, efa_mi(list(x_na, x_na), n_factors = 1))
  # An SPSS user-missing value is a missing value.
  x_user <- as.data.frame(x)
  x_user[[1]] <- structure(c(99, x[-1, 1]), na_values = 99,
                           class = c("haven_labelled_spss", "haven_labelled"))
  expect_error(efa_mi(list(x_user, x_user), n_factors = 1), class = "efa_pooled_incomplete_data")
  # A correlation matrix with a missing value is refused the same way.
  R <- stats::cor(x)
  R_na <- R
  R_na[1, 2] <- R_na[2, 1] <- NA
  expect_error(efa_mi(list(R, R_na), n_factors = 1, n_obs = nrow(x)),
               class = "efa_pooled_incomplete_data")
  # FIML fits incomplete data; the value is matched as in efa_fit(), abbreviation included.
  x_small <- x_na[1:200, 1:4]
  expect_no_error(suppressWarnings(suppressMessages(
    efa_mi(list(x_small, x_small), n_factors = 1, cor_method = "FI"))),
    class = "efa_pooled_incomplete_data")
})

test_that("efa_mi uses efa_fit()'s oblimin default and refuses a bare rotation extra", {
  pooled <- suppressWarnings(efa_mi(grips_list, n_factors = 2, estimator = "ML", seed = 1))
  expect_identical(pooled$settings$rotation, "oblimin")
  expect_error(efa_mi(grips_list, n_factors = 1, gam = 0.5), class = "efa_unused_dots")
})

test_that("a number of factors given by position is not taken as the deprecated p", {
  # with a valid `ci`, only the check of `p` can give this class
  expect_error(efa_mi(grips_list, 1, ci = .9), class = "efa_pooled_bad_ci")
})

test_that("a failing component fit names its imputation and keeps the original condition", {
  withr::local_seed(1)
  mk <- function(seed) {
    set.seed(seed)
    f <- stats::rnorm(60)
    X <- outer(f, rep(0.7, 4)) + matrix(stats::rnorm(240, sd = 0.7), 60, 4)
    colnames(X) <- paste0("V", seq_len(4))
    X
  }
  raw <- lapply(1:3, mk)
  # A constant column in one imputation only: the pool is all-or-nothing, so the whole
  # call ends, and without the index the user has to bisect `data_list` by hand.
  raw[[2]][, 3] <- 1

  err <- expect_error(
    efa_mi(raw, n_factors = 1, estimator = "PAF", rotation = "none"),
    class = "efa_pooled_fit_failed"
  )
  # the component condition is chained, not replaced, so its own diagnosis survives
  expect_s3_class(err$parent, "efa_cor_uncomputable")

  expect_snapshot(
    error = TRUE,
    efa_mi(raw, n_factors = 1, estimator = "PAF", rotation = "none")
  )
})

test_that("efa_mi rejects non-conformable imputations", {
  expect_error(
    efa_mi(list(cormat, cormat[1:(p_vars - 1), 1:(p_vars - 1)]),
               n_factors = 3, n_obs = 500, estimator = "PAF", rotation = "none"),
    class = "efa_pooled_dim_mismatch"
  )

  renamed <- cormat
  dimnames(renamed) <- list(paste0("X", seq_len(p_vars)),
                            paste0("X", seq_len(p_vars)))
  expect_error(
    efa_mi(list(cormat, renamed), n_factors = 3, n_obs = 500, estimator = "PAF",
               rotation = "none"),
    class = "efa_pooled_var_mismatch"
  )
})

test_that("efa_mi warns when imputations have different N", {
  expect_warning(
    suppressMessages(
      efa_mi(list(GRiPS_raw[1:300, ], GRiPS_raw[1:400, ]), n_factors = 1,
                 estimator = "PAF", rotation = "none")
    ),
    class = "efa_pooled_unequal_n"
  )
})

test_that("efa_mi warns when N cannot be recovered", {
  # correlation-matrix input carries no N; a method that needs N for chi-square
  # fit cannot compute chi-square-based indices. The component ML fits also warn
  # about the missing N; muffle those so only the pooled class is asserted.
  suppressWarnings(
    expect_warning(
      suppressMessages(
        efa_mi(cormat_list, n_factors = 3, estimator = "ML", rotation = "none")
      ),
      class = "efa_pooled_no_n"
    )
  )

  # N recoverable for the raw-data imputation but not the correlation matrix (the
  # component fit without N warns too; muffle it)
  suppressWarnings(
    expect_warning(
      suppressMessages(
        efa_mi(list(GRiPS_raw, stats::cor(GRiPS_raw)), n_factors = 1,
               estimator = "PAF", rotation = "none")
      ),
      class = "efa_pooled_partial_n"
    )
  )
})

test_that("bootstrap arrays are pooled into MI SEs and CIs", {
  skip_on_cran()

  set.seed(1)
  boot_list <- lapply(1:2, function(i) {
    GRiPS_raw[sample(seq_len(nrow(GRiPS_raw)), 250, replace = TRUE), ]
  })
  pooled_boot <- suppressMessages(
    efa_mi(boot_list, n_factors = 1, estimator = "ML",
               se = "np-boot", b_boot = 6)
  )

  expect_true(all(c("SE", "CI", "replicates", "MI",
                    "standardized_residuals") %in% names(pooled_boot)))
  # the historic flattened slot names must not leak in alongside the new ones
  expect_false(any(c("boot.SE", "boot.CI", "boot.arrays", "boot.MI") %in%
                     names(pooled_boot)))

  L <- unclass(pooled_boot$unrot_loadings)
  se <- pooled_boot$SE$unrot_loadings
  expect_identical(dim(se), dim(L))
  # the SEs must actually be computed (finite), not silently all-NA, and the
  # bootstrap must have produced real variation (positive SE somewhere)
  expect_true(all(is.finite(se)))
  expect_true(all(se >= 0))
  expect_true(any(se > 0))

  # Wald-type MI intervals: finite, correctly ordered, and centred on the
  # pooled point estimate. The centring check is the real test (it fails if the
  # interval is built around the wrong quantity or the bounds are swapped);
  # asserting only lower <= L <= upper would hold for any symmetric interval.
  ci <- pooled_boot$CI$unrot_loadings
  expect_true(all(is.finite(ci$lower) & is.finite(ci$upper)))
  expect_true(all(ci$upper >= ci$lower))
  expect_equal((ci$lower + ci$upper) / 2, L, ignore_attr = TRUE)

  expect_equal(pooled_boot$settings$b_boot, 6)
  expect_identical(pooled_boot$settings$se, "np-boot")

  # Communality SEs/CIs use efa_fit()'s name on this route too, with `h2` kept as an
  # alias of it; the MI diagnostics carry the canonical name alone, so each family
  # enters the printed FMI/RIV summary once.
  expect_false(is.null(pooled_boot$SE$communalities))
  expect_identical(pooled_boot$SE$h2, pooled_boot$SE$communalities)
  expect_identical(pooled_boot$CI$h2, pooled_boot$CI$communalities)
  expect_false(is.null(pooled_boot$MI$communalities))
  expect_null(pooled_boot$MI$h2)

  # FMIs must be computed (at least some finite) and in [0, 1]; an all-NA vector
  # would pass a bare all(..., na.rm = TRUE) range check vacuously.
  fmi <- pooled_boot$MI$unrot_loadings$FMI
  expect_true(any(is.finite(fmi)))
  expect_true(all(fmi[is.finite(fmi)] >= 0 & fmi[is.finite(fmi)] <= 1))

  expect_identical(dim(pooled_boot$standardized_residuals),
                   dim(pooled_boot$residuals))

  # The component fits bootstrap RMSEA, CFI, and TLI only.
  fit_ci <- pooled_boot$CI$fit_indices_descriptive
  expect_setequal(names(fit_ci$lower), c("RMSEA", "CFI", "TLI"))
  expect_true(all(is.finite(c(fit_ci$lower, fit_ci$upper))))
  expect_true("RMSR" %in% names(pooled_boot$fit_indices))

  summary_lines <- cli::ansi_strip(format(summary(pooled_boot)))
  expect_false(any(grepl("^RMSR\\b", summary_lines)))
  # The pooled descriptive intervals of the fit indices are not printed; the incremental
  # indices keep their averaged-over-imputations label.
  expect_false(any(grepl("bootstrap/MI-CI", summary_lines, fixed = TRUE)))
  expect_true(any(grepl("^SRMR: ", summary_lines)))
  expect_true(any(grepl("^TLI \\(avg\\. over imputations\\): ", summary_lines)))

  # summary() additionally shows the MI uncertainty summary
  expect_snapshot(print(summary(pooled_boot)), transform = scrub_num)
})

test_that("oblique bootstrap pooling produces rotated SEs, CIs, and Phi", {
  skip_on_cran()

  set.seed(2)
  boot_list <- lapply(1:2, function(i) {
    GRiPS_raw[sample(seq_len(nrow(GRiPS_raw)), 250, replace = TRUE), ]
  })
  pooled_boot <- suppressWarnings(suppressMessages(
    efa_mi(boot_list, n_factors = 2, estimator = "PAF", rotation = "promax",
               se = "np-boot", b_boot = 6)
  ))

  # the oblique branch pools rotated loadings, factor correlations, and
  # structure coefficients in addition to the unrotated quantities
  for (comp in c("rot_loadings", "Phi", "Structure")) {
    se <- pooled_boot$SE[[comp]]
    ci <- pooled_boot$CI[[comp]]
    expect_false(is.null(se))
    expect_true(all(is.finite(se)))
    expect_true(all(se >= 0))
    expect_true(all(is.finite(ci$lower) & is.finite(ci$upper)))
    expect_true(all(ci$upper >= ci$lower))
  }

  expect_identical(dim(pooled_boot$SE$Phi), dim(as.matrix(pooled_boot$Phi)))
  expect_identical(dim(pooled_boot$SE$Structure),
                   dim(unclass(pooled_boot$Structure)))

  # The MI diagnostics have the shape and the names of the estimates.
  for (stat in c("RIV", "FMI", "df")) {
    for (comp in c("unrot_loadings", "rot_loadings", "Phi", "Structure", "residuals")) {
      expect_identical(dimnames(pooled_boot$MI[[comp]][[stat]]),
                       dimnames(unclass(pooled_boot[[comp]])), info = paste(comp, stat))
    }
    expect_named(pooled_boot$MI$communalities[[stat]], colnames(GRiPS_raw))
    # The diagonals of Phi and of the residuals are fixed, so they have no diagnostics.
    expect_true(all(is.na(diag(pooled_boot$MI$Phi[[stat]]))))
    expect_true(all(is.na(diag(pooled_boot$MI$residuals[[stat]]))))
  }
  # the off-diagonal cells keep their positions
  expect_equal(pooled_boot$MI$Phi$FMI, t(pooled_boot$MI$Phi$FMI))
  expect_equal(pooled_boot$MI$residuals$RIV, t(pooled_boot$MI$residuals$RIV))

  fmi <- pooled_boot$MI$Phi$FMI
  expect_true(any(is.finite(fmi)))
  expect_true(all(fmi[is.finite(fmi)] >= 0 & fmi[is.finite(fmi)] <= 1))
})

test_that("a failed bootstrap replicate is skipped, not fatal", {
  # A component EFA NA-fills a bootstrap replicate it could not fit; the pooled
  # bootstrap must skip that replicate (classed warning) and still produce finite
  # SEs from the valid ones, rather than aborting on the NA in the alignment step.
  withr::local_seed(1)
  p <- 3L; k <- 1L; B <- 4L; m <- 2L
  mk_arr <- function(na = NULL) {
    a <- array(stats::rnorm(p * k * B, 0.6, 0.05), dim = c(p, k, B))
    if (!is.null(na)) a[, , na] <- NA_real_
    a
  }
  mk_res <- function(na = NULL) {
    a <- array(stats::rnorm(p * p * B, 0, 0.02), dim = c(p, p, B))
    if (!is.null(na)) a[, , na] <- NA_real_
    a
  }
  # bootstrap fit-index arrays so the Rubin-Wald descriptive fit path also runs
  mk_fit <- function(na = NULL) {
    f <- matrix(stats::rnorm(B * 2, 1, 0.1), nrow = B,
                dimnames = list(NULL, c("chi", "CFI")))
    if (!is.null(na)) f[na, ] <- NA_real_
    f
  }
  L <- matrix(0.6, p, k)
  fits <- list(
    list(fit_indices = list(chi = 1, CFI = 1),
         replicates = list(unrot_loadings = mk_arr(na = 2), residuals = mk_res(na = 2),
                           fit_indices = mk_fit(na = 2))),
    list(fit_indices = list(chi = 1, CFI = 1),
         replicates = list(unrot_loadings = mk_arr(),       residuals = mk_res(),
                           fit_indices = mk_fit()))
  )
  orig_R <- replicate(m, { R <- matrix(0.4, p, p); diag(R) <- 1; R }, simplify = FALSE)
  args <- list(
    fits = fits, orig_R_list = orig_R,
    unrot_loadings_aligned = replicate(m, L, simplify = FALSE),
    mean_unrot_loadings = L, rotation_type = "none",
    align_unrotated = "signed_tucker_congruence",
    h2 = rep(0.36, p), residuals = matrix(0, p, p)
  )

  expect_warning(
    pooled <- do.call(.efa_pooled_bootstrap_pool, args),
    class = "efa_pooled_boot_failed"
  )
  expect_true(all(is.finite(pooled$SE$unrot_loadings)))
  # the Rubin-Wald descriptive fit path also ran (its failed replicate skipped,
  # not fatal) and produced finite fit-index SEs
  expect_false(is.null(pooled$SE$fit_indices_descriptive))
  expect_true(all(is.finite(pooled$SE$fit_indices_descriptive)))

  # The skipped (NA-filled) replicate is tallied as a source failure, and the
  # valid-rotation count subtracts it (not only rotation failures), so it never
  # overstates the replicates that entered the pool.
  expect_identical(pooled$MI$bootstrap_source_failures, c(1L, 0L))
  expect_identical(pooled$MI$bootstrap_rotation_failures, c(0L, 0L))
  expect_identical(pooled$MI$bootstrap_rotation_valid, c(B - 1L, B))

  # if an imputation is left with fewer than two valid replicates, no SEs can be
  # computed and the pooled bootstrap returns NULL (the existing "no SEs" path)
  fits_fail <- fits
  fits_fail[[1]]$replicates$unrot_loadings <- mk_arr(na = seq_len(B))
  args_fail <- args
  args_fail$fits <- fits_fail
  expect_warning(
    pooled_fail <- do.call(.efa_pooled_bootstrap_pool, args_fail),
    class = "efa_pooled_boot_insufficient"
  )
  expect_null(pooled_fail)
})

test_that("the pooled bootstrap sample count reports the usable replicates when they differ", {
  # A pooled fit records per-imputation FAILURE counts rather than a survivor count, so without a
  # fallback the printed sample count states the requested b_boot whatever the survival rate, a
  # claim of an unearned precision.
  spec <- list(b_boot = 4L, is_pooled = TRUE, np_boot = TRUE)
  x <- list(MI = list(bootstrap_source_failures = c(1L, 0L)),
            settings = list(b_boot = 4L))

  expect_identical(EFAtools:::.efa_valid_replicate_counts(x), c(3L, 4L))
  expect_identical(EFAtools:::.efa_usable_replicate_text(x, spec),
                   " (between 3 and 4 usable per imputation)")

  # A run in which every replicate survived, in either shape, says nothing extra.
  x_clean <- list(MI = list(bootstrap_source_failures = c(0L, 0L)),
                  settings = list(b_boot = 4L))
  expect_identical(EFAtools:::.efa_usable_replicate_text(x_clean, spec), "")
  expect_identical(
    EFAtools:::.efa_usable_replicate_text(list(SE = list(valid_replicates = 4L)), spec), "")

  # A single fit keeps the unqualified wording.
  expect_identical(
    EFAtools:::.efa_usable_replicate_text(list(SE = list(valid_replicates = 3L)),
                                          list(b_boot = 4L)),
    " (3 usable)")
})

test_that("print.efa_mi output is stable (PAF, promax)", {
  expect_snapshot(print(pooled_obl), transform = scrub_num)
})

test_that("print.efa_mi output is stable (ML, unrotated)", {
  expect_snapshot(print(pooled_none), transform = scrub_num)
})

test_that("summary.efa_mi output is stable (PAF, promax)", {
  expect_snapshot(print(summary(pooled_obl)), transform = scrub_num)
})

test_that("summary.efa_mi output is stable (ML, unrotated)", {
  expect_snapshot(print(summary(pooled_none)), transform = scrub_num)
})

test_that("the pooled header follows the console width", {
  # The header is emitted verbatim so a "setting = 'value'" token is never split, and it
  # therefore has to be packed to the console at the separators between those tokens.
  at_width <- function(x, w) withr::with_options(list(cli.width = w), cli::ansi_strip(format(x)))

  for (w in c(120L, 80L, 60L)) {
    lines <- wrapped_item(at_width(pooled_obl, w), "^Pooled EFA")
    expect_true(all(cli::ansi_nchar(lines, type = "width") <= w))
    expect_false(any(grepl("= '[^']*$", lines)))
    expect_true(any(grepl("estimator = 'PAF'", lines, fixed = TRUE)))
    expect_true(any(grepl("rotation = 'promax'", lines, fixed = TRUE)))
  }
  # The pooling method is reported in the summary only.
  expect_false(any(grepl("pooling", at_width(pooled_obl, 80L), ignore.case = TRUE)))
  expect_true(any(at_width(summary(pooled_obl), 80L) == "Chi-square pooling: D2"))
})

test_that("the wrapped pooled header keeps its styling when colours are on", {
  withr::local_options(cli.num_colors = 256, cli.width = 60)

  out <- format(pooled_obl)
  # the estimator/rotation values stay emphasised after the line is packed ...
  expect_true(cli::ansi_has_any(out[2L]) || cli::ansi_has_any(out[3L]))
  # ... and with colours off the same lines are plain text, wrapped identically
  withr::local_options(cli.num_colors = 1)
  plain <- format(pooled_obl)
  expect_false(cli::ansi_has_any(paste(plain[1:4], collapse = "")))
  expect_identical(cli::ansi_strip(out[1:4]), plain[1:4])
})

test_that("format.efa_mi matches the printed output", {
  expect_identical(format(pooled_obl),
                   utils::capture.output(print(pooled_obl)))
})

test_that("the averaged-index flag names only the indices that were reported", {
  inc_lines <- function(x) {
    lines <- cli::ansi_strip(format(x))
    lines[grepl("^CFI|^TLI", lines)]
  }

  # Both incremental indices defined: both are labelled.
  both <- inc_lines(pooled_none)
  expect_true(any(grepl("^CFI \\(avg\\. over imputations\\):", both)))
  expect_true(any(grepl("^TLI \\(avg\\. over imputations\\):", both)))

  # A degenerate baseline leaves TLI undefined: its line is dropped.
  one <- pooled_none
  one$fit_indices$TLI <- NA_real_
  one_lines <- inc_lines(one)
  expect_true(any(grepl("^CFI \\(avg\\. over imputations\\):", one_lines)))
  expect_false(any(grepl("^TLI", one_lines)))

  # Neither index defined: no label on the bare CFI line.
  none <- pooled_none
  none$fit_indices$CFI <- NA_real_
  none$fit_indices$TLI <- NA_real_
  none_lines <- cli::ansi_strip(format(none))
  expect_true(any(grepl("^CFI: ", none_lines)))
  expect_false(any(grepl("avg\\. over imputations", none_lines)))

  # The reference F of the pooled chi-square is named in the summary only.
  expect_false(any(grepl("reference F(", none_lines, fixed = TRUE)))
  expect_true(any(grepl("reference F(", cli::ansi_strip(format(summary(pooled_none))),
                        fixed = TRUE)))
})

# ---- Default unrotated alignment: medoid anchor and canonical gauge ---------

# These use resampled imputations on purpose. A `list(cormat, cormat, cormat)`
# fixture has no between-imputation variance, so the aligned solutions are
# identical, their average is still in the extraction's gauge, and neither the
# anchor choice nor the re-gauging can be detected.

make_resamples <- function(dat, n = 5, seed = 42) {
  withr::local_seed(seed)
  lapply(seq_len(n), function(i) {
    dat[sample.int(nrow(dat), replace = TRUE), , drop = FALSE]
  })
}

test_that("pooled unrotated loadings do not depend on the order of data_list", {
  # A weakly determined second factor makes the column matching ambiguous, which
  # is precisely when the anchor choice matters: with a first-imputation anchor
  # the pooled loadings move by up to 0.84 across orderings of this fixture.
  # Where the factors are well separated the matching is unambiguous and every
  # anchor already agrees, so such a fixture could not detect the difference.
  imps <- make_resamples(GRiPS_raw)
  base <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 2, estimator = "ML", rotation = "none")))

  set.seed(7)
  for (i in seq_len(3)) {
    permuted <- suppressWarnings(suppressMessages(
      efa_mi(imps[sample(length(imps))], n_factors = 2, estimator = "ML",
             rotation = "none")))
    expect_equal(unclass(permuted$unrot_loadings),
                 unclass(base$unrot_loadings), tolerance = 1e-8)
    expect_equal(as.numeric(permuted$h2), as.numeric(base$h2), tolerance = 1e-8)
    expect_equal(permuted$fit_indices$RMSR, base$fit_indices$RMSR,
                 tolerance = 1e-8)
  }
})

test_that("pooled unrotated loadings are returned in the extraction's gauge", {
  imps <- make_resamples(DOSPERT_raw)

  # ML identifies the unrotated solution by diagonal L' Psi^-1 L ...
  ml <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 3, estimator = "ML", rotation = "none")))
  L <- unclass(ml$unrot_loadings)
  A <- crossprod(L, L / pmax(1 - rowSums(L^2), 1e-6))
  expect_lt(sum(abs(A[upper.tri(A)])) / sum(abs(diag(A))), 1e-8)

  # ... a principal-axis extraction by diagonal L'L, and the pooled solution
  # must follow whichever its component fits use.
  paf <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 3, estimator = "PAF", rotation = "none")))
  Lp <- unclass(paf$unrot_loadings)
  G <- crossprod(Lp)
  expect_lt(sum(abs(G[upper.tri(G)])) / sum(abs(diag(G))), 1e-8)
})

test_that("the canonical re-gauging leaves gauge-invariant quantities alone", {
  withr::local_seed(1)
  imps <- make_resamples(DOSPERT_raw)
  fits <- lapply(imps, function(d) suppressWarnings(suppressMessages(
    efa_fit(d, n_factors = 3, estimator = "ML", rotation = NULL))))
  Ls <- lapply(fits, function(f) unclass(f$unrot_loadings))

  aligned <- .efa_pooled_align_unrotated_list(
    Ls, align_unrotated = "signed_tucker_congruence")
  C <- aligned$meta[[1]]$C
  expect_false(is.null(C))
  expect_equal(crossprod(C), diag(ncol(C)), tolerance = 1e-10)

  # Undo the common rotation to recover the pre-canonical average, then check
  # that the quantities a rotation cannot change are indeed unchanged.
  M <- .average_matrices(aligned$loadings)
  raw <- M %*% t(C)
  expect_equal(rowSums(M^2), rowSums(raw^2), tolerance = 1e-10)
  expect_equal(M %*% t(M), raw %*% t(raw), tolerance = 1e-10)
})

test_that("analytic SEs survive the column-mixing gauge rotation", {
  imps <- make_resamples(DOSPERT_raw)
  pooled <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 3, estimator = "ML", rotation = "none",
           se = "information")))

  se <- pooled$SE$unrot_loadings
  expect_false(is.null(se))
  expect_true(all(is.finite(as.matrix(se))))
  expect_true(all(as.matrix(se) > 0))

  # Wald intervals stay centred on the pooled estimate they belong to.
  est <- unclass(pooled$unrot_loadings)
  lo <- pooled$CI$unrot_loadings$lower
  hi <- pooled$CI$unrot_loadings$upper
  expect_equal(unname((lo + hi) / 2), unname(est), tolerance = 1e-8)
})

test_that("an unreliable per-imputation SE still blanks the pooled element", {
  # The re-gauging reads the full covariance block rather than the marginal SEs,
  # so the marginal NA mask has to be applied explicitly. Because the rotation
  # mixes columns, one NA contaminates its whole row.
  imps <- make_resamples(DOSPERT_raw)
  pooled <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 3, estimator = "ML", rotation = "none",
           se = "information")))

  fits <- pooled$fits
  fits[[3]]$SE$unrot_loadings[2, 1] <- NA_real_
  Ls <- lapply(fits, function(f) unclass(f$unrot_loadings))
  aligned <- .efa_pooled_align_unrotated_list(
    Ls, align_unrotated = "signed_tucker_congruence")
  # A single NA SE is reported, not only a fully NA-filled imputation.
  expect_warning(
    na_pool <- .efa_pooled_analytic_pool(
      fits = fits, unrot_loadings_aligned = aligned$loadings,
      align_meta = aligned$meta, ci = 0.95),
    class = "efa_pooled_unrotated_se_unreliable"
  )

  expect_true(all(is.na(na_pool$SE$unrot_loadings[2, ])))
  expect_true(all(is.finite(na_pool$SE$unrot_loadings[3, ])))
})

test_that("a missing gauge covariance is reported once, not by both unrotated warnings", {
  # Dropping the covariance block leaves that imputation's row all-NA, which is also
  # the shape the NA-filled-SE warning keys on. The two must not both fire for one
  # downgrade: the missing-covariance branch is the specific diagnosis.
  imps <- make_resamples(DOSPERT_raw)
  pooled <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 3, estimator = "ML", rotation = "none",
           se = "information")))

  fits <- pooled$fits
  fits[[2]]$vcov_unrot_loadings <- NULL
  Ls <- lapply(fits, function(f) unclass(f$unrot_loadings))
  aligned <- .efa_pooled_align_unrotated_list(
    Ls, align_unrotated = "signed_tucker_congruence")
  # precondition: the gauge rotation is active, so the covariance block is required
  expect_false(is.null(aligned$meta[[1]]$C))

  expect_warning(
    gauge_pool <- withCallingHandlers(
      .efa_pooled_analytic_pool(fits = fits,
                                unrot_loadings_aligned = aligned$loadings,
                                align_meta = aligned$meta, ci = 0.95),
      efa_pooled_unrotated_se_unreliable = function(w) {
        testthat::fail("the missing-covariance downgrade was reported twice")
      }
    ),
    class = "efa_pooled_gauge_vcov_missing"
  )
  expect_true(all(is.na(gauge_pool$SE$unrot_loadings)))
})

test_that("the medoid anchor is order-invariant with only two imputations", {
  # Two imputations are tied by construction -- each is exactly as far from the
  # other -- so the anchor has to be settled on the candidates' own content
  # rather than on list position, or the tie puts the order dependence back.
  set.seed(42)
  imps <- lapply(seq_len(2), function(i) {
    GRiPS_raw[sample.int(nrow(GRiPS_raw), replace = TRUE), , drop = FALSE]
  })
  a <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 2, estimator = "ML", rotation = "none")))
  b <- suppressWarnings(suppressMessages(
    efa_mi(rev(imps), n_factors = 2, estimator = "ML", rotation = "none")))

  expect_equal(unclass(a$unrot_loadings), unclass(b$unrot_loadings),
               tolerance = 1e-10)
  expect_equal(as.numeric(a$h2), as.numeric(b$h2), tolerance = 1e-10)

  Ls <- lapply(a$fits, function(x) unclass(x$unrot_loadings))
  expect_identical(.efa_pooled_medoid_anchor(Ls), 1L)
  expect_identical(.efa_pooled_medoid_anchor(rev(Ls)), 2L)
})

test_that("re-gauging stands down when the gauge is not identified", {
  withr::local_seed(1)
  Ls <- lapply(1:3, function(i) unclass(
    efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
            estimator = "ML", rotation = NULL)$unrot_loadings))

  # An improper average would enter Psi^-1 at the clamp and let one variable
  # decide the gauge, so it is left alone.
  heywood <- Ls[[1]]
  heywood[1, ] <- heywood[1, ] / sqrt(sum(heywood[1, ]^2)) * 1.05
  expect_identical(.efa_pooled_canonical_gauge(heywood, Ls[[1]]),
                   diag(ncol(heywood)))

  # So is one whose canonical values are tied, where any rotation inside the
  # tied subspace diagonalises equally well.
  tied <- matrix(0, 6, 2)
  tied[1:3, 1] <- 0.6
  tied[4:6, 2] <- 0.6
  expect_identical(.efa_pooled_canonical_gauge(tied, tied), diag(2))
})

test_that("re-gauging still fires when a uniqueness sits on the estimation floor", {
  # Psi is reconstructed from the pooled loadings, and maximum likelihood pins a
  # uniqueness at .uniqueness_floor. There 1 - rowSums(L^2) lands a whisker below
  # the value that actually diagonalised the fit, and Psi^-1 multiplies that gap
  # by ~1/floor. Reconstructing with a smaller floor pushes the measured defect
  # past the detection tolerance, which would silently switch the re-gauging off
  # for exactly the boundary solutions.
  set.seed(5)
  imps <- lapply(seq_len(5), function(i) {
    UPPS_raw[sample.int(nrow(UPPS_raw), 60, replace = TRUE), 1:12, drop = FALSE]
  })
  fits <- lapply(imps, function(d) suppressWarnings(suppressMessages(
    efa_fit(d, n_factors = 4, estimator = "ML", rotation = NULL))))

  # precondition: at least one fit really is on the floor, or the test is vacuous
  min_psi <- min(vapply(fits, function(f) min(1 - as.numeric(f$h2)), numeric(1)))
  expect_lte(min_psi, .uniqueness_floor + 1e-9)

  Ls <- lapply(fits, function(f) unclass(f$unrot_loadings))
  anchor <- Ls[[.efa_pooled_medoid_anchor(Ls)]]
  defect <- function(A) sum(abs(A[upper.tri(A)])) / sum(abs(diag(A)))
  wgram <- function(L, floor) crossprod(L, L / pmax(1 - rowSums(L^2), floor))

  # too small a floor makes the anchor look like it is in no recognised gauge ...
  expect_gt(defect(wgram(anchor, 1e-6)), 1e-4)
  # ... while the estimation floor recovers the constraint the fit satisfies
  expect_lt(defect(wgram(anchor, .uniqueness_floor)), 1e-4)

  # so detection must fire and the pooled matrix must come back canonical
  aligned <- .efa_pooled_align_unrotated_list(
    Ls, align_unrotated = "signed_tucker_congruence")
  expect_false(is.null(aligned$meta[[1]]$C))

  pooled <- suppressWarnings(suppressMessages(
    efa_mi(imps, n_factors = 4, estimator = "ML", rotation = "none")))
  L <- unclass(pooled$unrot_loadings)
  expect_lt(defect(wgram(L, .uniqueness_floor)), 1e-8)
})

test_that("pooled AIC/BIC/ECVI are withheld when the component fits are scaled", {
  withr::local_seed(1)
  # A missing-at-random fixture: column 1 is fully observed and drives the
  # missingness in the others, so cor_method = "fiml" fits a genuine two-stage
  # model and each component carries the corrected (scaled-shifted) statistic.
  imps <- lapply(1:3, function(i) {
    set.seed(100 + i)
    L <- matrix(0, 6, 2)
    L[1:3, 1] <- 0.7
    L[4:6, 2] <- 0.7
    S <- tcrossprod(L)
    diag(S) <- 1
    # Colour the deviates with the Cholesky factor, not an eigendecomposition: this population
    # covariance has repeated eigenvalues, whose eigenvector basis is undetermined and settled
    # by rounding, whereas chol() is unique for a positive definite matrix, so the seed above
    # reproduces the same imputation on every LAPACK build.
    X <- matrix(stats::rnorm(400 * 6), 400) %*% chol(S)
    colnames(X) <- paste0("V", seq_len(6))
    X[X[, 1] > 0.8, 2] <- NA
    X[X[, 1] < -0.8, 3] <- NA
    X[X[, 1] > 1.2, 4] <- NA
    X
  })

  pooled <- suppressMessages(suppressWarnings(
    efa_mi(imps, n_factors = 2, estimator = "ML", rotation = "none",
           cor_method = "fiml")
  ))

  # precondition: the components really are scaled and withhold the three indices
  expect_true(all(vapply(pooled$fits,
                         function(f) !is.null(f$fit_indices$chi_scaled_type),
                         logical(1))))
  expect_true(all(vapply(pooled$fits,
                         function(f) is.na(f$fit_indices$AIC), logical(1))))

  # so the D2 pool of those statistics must withhold them as well ...
  expect_true(is.na(pooled$fit_indices$AIC))
  expect_true(is.na(pooled$fit_indices$BIC))
  expect_true(is.na(pooled$fit_indices$ECVI))

  # ... while the pooled chi-square and the indices that remain interpretable stay
  expect_true(is.finite(pooled$fit_indices$chi))
  expect_true(is.finite(pooled$fit_indices$CFI))
  expect_true(is.finite(pooled$fit_indices$RMSEA))

  # The components' RMSEA is the robust one, which no pooled statistic gives, so the pooled RMSEA
  # is their mean, like CFI and TLI, without an interval, and the print says so.
  rmseas <- vapply(pooled$fits, function(f) f$fit_indices$RMSEA, numeric(1))
  expect_equal(pooled$fit_indices$RMSEA, mean(rmseas), tolerance = 1e-12)
  expect_true(is.na(pooled$fit_indices$RMSEA_LB))
  expect_true(is.na(pooled$fit_indices$RMSEA_UB))
  expect_true(pooled$mi_diagnostics$rmsea_averaged)
  expect_true(is.na(pooled$mi_diagnostics$chi_cfi))
  expect_true(is.na(pooled$mi_diagnostics$chi_null_cfi))
  # The averaged indices are robust, because every component is scaled.
  printed <- cli::ansi_strip(format(pooled))
  for (key in c("CFI", "RMSEA")) {
    expect_match(printed, paste0(key, " (robust, avg. over imputations): "), fixed = TRUE,
                 all = FALSE)
  }
  # A component without a chi-square adds nothing to the averages, so it does not remove the label.
  pooled$fits[[1]]$fit_indices$chi <- NA_real_
  pooled$fits[[1]]$fit_indices$chi_scaled_type <- NULL
  expect_match(cli::ansi_strip(format(pooled)), "CFI (robust, avg. over imputations): ",
               fixed = TRUE, all = FALSE)
})

test_that("pooled AIC/BIC/ECVI are withheld when the components fell back to the plain LRT", {
  withr::local_seed(1)
  # Same fixture as above, but with the Stage-1 saturated covariance forced to fail, so no
  # component can form its correction and each reports the tagged plain two-stage
  # likelihood-ratio statistic instead. The pooler takes the components' withholding
  # decision, so the three criteria must stay NA on this route too -- the tag tells a reader
  # which statistic was pooled, and it must never say "corrected" here.
  imps <- lapply(1:3, function(i) {
    set.seed(100 + i)
    L <- matrix(0, 6, 2)
    L[1:3, 1] <- 0.7
    L[4:6, 2] <- 0.7
    S <- tcrossprod(L)
    diag(S) <- 1
    X <- matrix(stats::rnorm(400 * 6), 400) %*% chol(S)
    colnames(X) <- paste0("V", seq_len(6))
    X[X[, 1] > 0.8, 2] <- NA
    X[X[, 1] < -0.8, 3] <- NA
    X[X[, 1] > 1.2, 4] <- NA
    X
  })

  testthat::local_mocked_bindings(
    .fiml_saturated_acov = function(...) {
      cli::cli_abort("forced degenerate saturated covariance",
                     class = "efa_fiml_singular_information")
    }
  )

  pooled <- suppressMessages(suppressWarnings(
    efa_mi(imps, n_factors = 2, estimator = "ML", rotation = "none",
           cor_method = "fiml")
  ))

  expect_true(all(vapply(
    pooled$fits,
    function(f) identical(f$fit_indices$chi_scaled_type, "uncorrected.lrt"),
    logical(1))))
  expect_true(all(vapply(pooled$fits,
                         function(f) is.na(f$fit_indices$AIC), logical(1))))
  # these components give no robust indices, so the print must not call the averages robust
  expect_no_match(cli::ansi_strip(format(pooled)), "robust", fixed = TRUE)

  expect_true(is.na(pooled$fit_indices$AIC))
  expect_true(is.na(pooled$fit_indices$BIC))
  expect_true(is.na(pooled$fit_indices$ECVI))
  expect_true(is.finite(pooled$fit_indices$chi))
})

test_that("pooled AIC/BIC/ECVI are reported on an unscaled ML pool", {
  # The guard is conditional, not a blanket suppression: with plain (unscaled)
  # component statistics the descriptive criteria are still returned.
  pooled_ml <- efa_mi(cormat_list, n_factors = 3, n_obs = 500, estimator = "ML",
                      rotation = "none")

  expect_true(all(vapply(pooled_ml$fits,
                         function(f) is.null(f$fit_indices$chi_scaled_type),
                         logical(1))))
  expect_true(is.finite(pooled_ml$fit_indices$AIC))
  expect_true(is.finite(pooled_ml$fit_indices$BIC))
  expect_true(is.finite(pooled_ml$fit_indices$ECVI))
})

test_that("a pooled RMSEA interval that misses its point estimate is reported as undefined", {
  # The same non-convergent noncentrality solve the single-fit path guards: at a chi in the
  # millions stats::pchisq() stops converging and both bounds can collapse below the point
  # estimate. An interval that does not contain the RMSEA reported beside it is not an
  # interval, so it is withheld rather than shipped as a usable range. The mock gives that
  # collapse (both bounds 0) at an ordinary chi-square.
  point_ok <- .rmsea_point(200, 102, 500)
  ci_collapsed <- with_mocked_bindings(
    .efa_pooled_rmsea_ci(200, df = 102, N = 500, point = point_ok),
    .rmsea_lambda = function(chi, df, goal) 0
  )
  expect_true(is.na(ci_collapsed[["lower"]]))
  expect_true(is.na(ci_collapsed[["upper"]]))

  # An ordinary pooled statistic keeps its interval, and that interval brackets the point
  # estimate the caller reports.
  ci_ok <- .efa_pooled_rmsea_ci(200, df = 102, N = 500, point = point_ok)
  expect_true(is.finite(ci_ok[["lower"]]))
  expect_true(is.finite(ci_ok[["upper"]]))
  expect_lte(ci_ok[["lower"]], point_ok)
  expect_lte(point_ok, ci_ok[["upper"]])

  # Containment is judged against the caller's point estimate, not one re-derived here from
  # chi and N: the two callers report estimates built on different statistics and scales.
  outside <- .efa_pooled_rmsea_ci(200, df = 102, N = 500,
                                  point = ci_ok[["upper"]] + .05)
  expect_true(is.na(outside[["lower"]]))
  expect_true(is.na(outside[["upper"]]))
})

test_that("np-boot pooling masks the unrotated SEs that a component fit withheld", {
  skip_on_cran()
  # Raw data from blocks of three items, one factor per block.
  block_raw <- function(blocks, n, seed) {
    L <- matrix(0, 3 * length(blocks), length(blocks))
    for (j in seq_along(blocks)) L[3 * j - (2:0), j] <- blocks[[j]]
    R <- tcrossprod(L)
    diag(R) <- 1
    X <- withr::with_seed(seed, matrix(stats::rnorm(n * nrow(L)), n) %*% chol(R))
    colnames(X) <- paste0("V", seq_len(nrow(L)))
    X
  }
  strong <- c(0.85, 0.80, 0.75)
  mid <- c(0.65, 0.60, 0.55)

  # Factors 2 and 3 have almost the same strength, so each component withholds their unrotated
  # SEs. Pooling the replicates must not report them.
  imps <- lapply(1:3, function(i) block_raw(list(strong, mid, mid * 0.98), 500, 40 + i))
  expect_warning(
    pooled <- suppressWarnings(efa_mi(imps, n_factors = 3, estimator = "ML", rotation = "none",
                                      se = "np-boot", b_boot = 50, seed = 1,
                                      align_unrotated = "none"),
                               classes = "efa_se_unreliable"),
    class = "efa_pooled_unrotated_se_unreliable"
  )
  se <- pooled$SE$unrot_loadings
  expect_true(all(is.finite(se[, 1])))
  expect_true(all(is.na(se[, 2:3])))
  expect_true(all(is.na(pooled$CI$unrot_loadings$lower[, 2:3])))

  # Under a rotation the unrotated SEs were not requested: no condition, and the rotated SEs stay.
  expect_no_warning(expect_no_message(
    pooled_rot <- efa_mi(imps, n_factors = 3, estimator = "ML", se = "np-boot", b_boot = 50,
                         seed = 1, align_unrotated = "none")
  ))
  expect_true(all(is.na(pooled_rot$SE$unrot_loadings[, 2:3])))
  expect_true(all(is.finite(pooled_rot$SE$rot_loadings)))

  # The default alignment rotates the pooled solution into a common orientation, which mixes the
  # columns, so the whole block is masked, as on the analytic route.
  pooled_default <- suppressWarnings(efa_mi(imps, n_factors = 3, estimator = "ML",
                                            rotation = "none", se = "np-boot", b_boot = 50,
                                            seed = 1))
  expect_true(all(is.na(pooled_default$SE$unrot_loadings)))

  # A determined orientation keeps every pooled SE.
  sep <- lapply(1:3, function(i) block_raw(list(strong, c(0.55, 0.50, 0.45)), 1000, 30 + i))
  expect_no_warning(
    pooled_sep <- efa_mi(sep, n_factors = 2, estimator = "ML", rotation = "none",
                         se = "np-boot", b_boot = 50, seed = 1)
  )
  expect_true(all(is.finite(pooled_sep$SE$unrot_loadings)))
})
