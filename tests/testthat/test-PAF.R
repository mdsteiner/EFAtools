paf_efatools <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                     max_iter = NA, type = "EFAtools", init_comm = NA,
                     criterion = NA, criterion_type = NA, abs_eigen = NA)
paf_psych <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                     max_iter = NA, type = "psych", init_comm = NA,
                     criterion = NA, criterion_type = NA, abs_eigen = NA)
paf_spss <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                  max_iter = NA, type = "SPSS", init_comm = NA,
                  criterion = NA, criterion_type = NA, abs_eigen = NA)
paf_none <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                 max_iter = 500, type = "none", init_comm = "unity",
                 criterion = 1e-4, criterion_type = "sum", abs_eigen = TRUE)
paf_mac_t <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                 max_iter = 500, type = "none", init_comm = "mac",
                 criterion = 1e-4, criterion_type = "max_individual", abs_eigen = TRUE)
paf_mac_f <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                  max_iter = 500, type = "none", init_comm = "mac",
                  criterion = 1e-4, criterion_type = "max_individual",
                  abs_eigen = FALSE)
paf_F1_t <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 1, N = 500,
                max_iter = 500, type = "none", init_comm = "mac",
                criterion = 1e-4, criterion_type = "max_individual", abs_eigen = TRUE)
paf_F1_f <- .estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 1, N = 500,
               max_iter = 500, type = "none", init_comm = "mac",
               criterion = 1e-4, criterion_type = "max_individual", abs_eigen = FALSE)

paf_fits <- list(EFAtools = paf_efatools, psych = paf_psych, SPSS = paf_spss,
                 none = paf_none, mac_t = paf_mac_t, mac_f = paf_mac_f,
                 F1_t = paf_F1_t, F1_f = paf_F1_f)
# one expected value per fixture, named so that a failure names the fixture
per_fit <- function(value) setNames(rep(value, length(paf_fits)), names(paf_fits))

test_that("output class and dimensions are correct", {
  expect_identical(vapply(paf_fits, \(f) inherits(f$unrot_loadings, "LOADINGS"), TRUE),
                   per_fit(TRUE))
  expect_identical(lengths(paf_fits), per_fit(15L))
})

test_that("original correlation matrix and eigenvalues are correct", {
  p <- ncol(test_models$baseline$cormat)

  # The initial eigenvalues are taken from the correlation matrix after its diagonal has
  # been replaced by the initial communalities, so their sum is the trace of the reduced
  # matrix. Every init_comm rule that estimates communalities (smc, mac) puts something
  # below 1 on the diagonal and the sum therefore falls short of p; init_comm = "unity"
  # leaves the unit diagonal in place, so there the sum is exactly p.
  for (nm in names(paf_fits)) {
    fit <- paf_fits[[nm]]
    expect_equal(fit$orig_R, test_models$baseline$cormat, info = nm)
    expect_equal(sum(fit$orig_eigen), p, info = nm)
    if (nm == "none") {
      expect_equal(sum(fit$init_eigen), p, info = nm)
    } else {
      expect_lt(sum(fit$init_eigen), p, label = paste(nm, "initial eigenvalue sum"))
    }
    expect_lt(sum(fit$final_eigen), p, label = paste(nm, "final eigenvalue sum"))
  }
})

test_that("the PAF kernel extracts the leading eigenpairs", {
  # One pass of the kernel must reproduce the R-side extraction: the n_fac largest
  # eigenvalues in descending order with their eigenvectors. Eigenvector signs are free,
  # so the comparison uses the reproduced matrix and the communalities it implies.
  R <- test_models$baseline$cormat
  h2 <- .smc_start(R)
  R_red <- R
  diag(R_red) <- h2
  ev <- eigen(R_red, symmetric = TRUE)

  for (k in c(1L, 3L)) {
    out <- .paf_iter(h2, 1e-3, R_red, k, TRUE, 2L, 1L)
    lam <- abs(ev$values[seq_len(k)])
    L_ref <- ev$vectors[, seq_len(k), drop = FALSE] %*% diag(sqrt(lam), nrow = k)

    expect_equal(tcrossprod(out$L), tcrossprod(L_ref), info = paste("k =", k))
    expect_equal(as.vector(out$h2), rowSums(L_ref^2), info = paste("k =", k))
  }
})

test_that("the SMCs of a singular matrix equal the regression R-squared", {
  # Each variable regressed on the others; x1, x2, and x10 are an exact linear dependency.
  r2 <- vapply(seq_len(ncol(sing_raw)), function(i) {
    res <- qr.resid(qr(cbind(1, sing_raw[, -i])), sing_raw[, i])
    1 - sum(res^2) / sum((sing_raw[, i] - mean(sing_raw[, i]))^2)
  }, numeric(1))
  smc <- .smc_singular(sing_cor)
  expect_identical(smc$dependent, seq_len(10) %in% c(1, 2, 10))
  expect_equal(smc$smc, r2, tolerance = 1e-8)
  # Whether the screen smooths an exactly singular R depends on the rounding of its smallest
  # eigenvalue. The smoothed matrix must give the same flags.
  expect_identical(.smc_singular(.project_cor_pd(sing_cor))$dependent, smc$dependent)

  # A non-singular matrix gives the SMCs of the inverse, and no dependent variable.
  R <- test_models$baseline$cormat
  smc_ns <- .smc_singular(R)
  expect_false(any(smc_ns$dependent))
  expect_equal(smc_ns$smc, .smc_start(R), tolerance = 1e-12)
})

test_that("the SMCs equal psych::smc() on a non-singular matrix", {
  skip_on_cran()
  skip_if_not_installed("psych")
  for (R in list(test_models$baseline$cormat, IDS2_R)) {
    expect_equal(.smc_singular(R)$smc, unname(psych::smc(R)), tolerance = 1e-12)
  }
})

test_that("fit indices are returned correctly", {
  # PAF converges to the ULS solution, so it gets the same ML-discrepancy chi-square block
  # (with N known); only its own objective value Fm is undefined.
  for (nm in names(paf_fits)) {
    fi <- paf_fits[[nm]]$fit_indices
    expect_identical(length(fi), 18L, info = nm)
    expect_true(all(is.finite(unlist(fi[c("chi", "CFI", "TLI", "RMSEA", "AIC", "BIC",
                                          "chi_null", "df_null")]))), info = nm)
    expect_identical(fi$Fm, NA_real_, info = nm)
    expect_identical(c(typeof(fi$df), typeof(fi$CAF)), c("double", "double"), info = nm)
  }
})

test_that("settings are returned correctly", {
  setting <- function(name, type) vapply(paf_fits, \(f) f$settings[[name]], type)

  expect_identical(lapply(paf_fits, \(f) names(f$settings)),
                   per_fit(list(c("max_iter", "init_comm", "criterion", "criterion_type",
                                  "abs_eigen"))))
  expect_equal(setting("max_iter", 1), setNames(c(300, 50, 25, rep(500, 5)), names(paf_fits)))
  expect_equal(setting("init_comm", ""),
               setNames(c(rep("smc", 3), "unity", rep("mac", 4)), names(paf_fits)))
  expect_equal(setting("criterion", 1),
               setNames(c(rep(0.001, 3), rep(1e-4, 5)), names(paf_fits)))
  expect_equal(setting("criterion_type", ""),
               setNames(c("sum", "sum", "max_individual", "sum", rep("max_individual", 4)),
                        names(paf_fits)))
  expect_equal(setting("abs_eigen", TRUE),
               setNames(c(TRUE, FALSE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE), names(paf_fits)))
})


test_that("warnings and errors are thrown correctly", {
  expect_error(.estimate_model(method = "PAF",test_models$baseline$cormat, n_factors = 3, N = 500,
                    max_iter = 500, type = "none", init_comm = "unity",
                    criterion = 1e-4, criterion_type = "sum"), class = "efa_type_none")
  # A knob supplied with a preset is used as given, without a warning.
  for (type in c("EFAtools", "psych", "SPSS")) {
    expect_no_warning(fit <- .estimate_model(method = "PAF", test_models$baseline$cormat,
                                             n_factors = 3, N = 500, type = type,
                                             init_comm = "mac", max_iter = 400))
    expect_identical(fit$settings$init_comm, "mac")
    expect_identical(fit$settings$max_iter, 400)
  }
  expect_error(.estimate_model(method = "PAF",IDS2_R, n_factors = 7, N = 1991, max_iter = 500, type = "none",
                    init_comm = "smc", criterion = 1e-4, criterion_type = "sum",
                    abs_eigen = FALSE), class = "efa_paf_negative_eigen")
  expect_error(.estimate_model(method = "PAF",IDS2_R, n_factors = 7, N = 1991, max_iter = 500, type = "none",
                    init_comm = "smc", criterion = 1e-4,
                    criterion_type = "max_individual",
                    abs_eigen = FALSE), class = "efa_paf_negative_eigen")
})

rm(paf_efatools, paf_psych, paf_spss, paf_none, paf_mac_t, paf_mac_f, paf_F1_t,
   paf_F1_f, paf_fits, per_fit)

