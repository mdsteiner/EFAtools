# CD is stochastic; seed and use a small simulation for a stable, fast test
withr::local_seed(123)
cd_grips <- efa_cd(GRiPS_raw, n_pop = 1000, n_samples = 100)

test_that("output class and dimensions are correct", {
  expect_s3_class(cd_grips, "efa_retention")
  expect_length(cd_grips, 6)
  expect_named(cd_grips$n_factors, "CD")

  rec <- .retention_record(cd_grips, "CD")
  expect_equal(rec$plot_type, "eigen")
  expect_equal(rec$y_label, "RMSE eigenvalues")
  checkmate::expect_matrix(rec$rmse_eigenvalues)
})

test_that("CD returns the correct values", {
  expect_equal(cd_grips$n_factors[["CD"]], 1)

  rec <- .retention_record(cd_grips, "CD")
  # the RMSE curve runs one factor beyond the retained number (the first count
  # whose lack of significant improvement stopped the search)
  expect_length(rec$y, cd_grips$n_factors[["CD"]] + 1)
  expect_length(rec$x, cd_grips$n_factors[["CD"]] + 1)
})

test_that("the comparison-data RMSE curve is unchanged (regression)", {
  # Regression pin on the comparison-data draw: CD generates its populations
  # through the Ruscio-Kaczetow kernel, so pin the mean RMSE-eigenvalue curve of
  # the seeded run to catch any drift.
  #
  # The kernel is a stochastic search whose accept-or-shrink step compares two
  # floating-point RMSEs. Once the search plateaus that comparison is decided by
  # rounding, so the trajectory -- and with it this curve -- is reproducible only
  # within one BLAS; the retained factor count the method exists to report is
  # stable regardless and is asserted above. The pin therefore runs where the
  # BLAS is known rather than across every check flavour.
  skip_on_cran()
  rec <- .retention_record(cd_grips, "CD")
  # Only the tested factor counts (1 and 2) are populated; later columns stay
  # NA because the search stops after the first factor.
  expect_equal(
    colMeans(rec$rmse_eigenvalues),
    c(0.030817030473080452, 0.037663179982433140, NA, NA),
    tolerance = 1e-6
  )
})

test_that("the one-factor comparison population equals the reference code of Ruscio", {
  skip_on_cran()
  # The literals are cor() of RGenData::GenDataPopulation(x, n.factors = 1, n.cases = 2000,
  # seed = 42) (RGenData 1.0, Ruscio & Kaczetow, 2008). Both draw the same random numbers
  # in the same order. The reference sorts the rows, so the comparison uses the correlations,
  # which do not depend on the row order. With more factors the populations differ: the sign
  # of the eigenvectors of factors 2 and higher is arbitrary and changes the generated data,
  # not their distribution.
  x <- as.matrix(GRiPS_raw[, 1:5])
  set.seed(42)
  pop <- .simulate_cfm_empirical(R = stats::cor(x), x = x, n_factors = 1, N = 2000,
                                 max_iter = 50)
  expect_equal(
    stats::cor(pop)[lower.tri(diag(5))],
    c(0.64353423889361305, 0.69911327706438964, 0.60542646789261256,
      0.64736911162305621, 0.74167744794760626, 0.65692849194293268,
      0.68870152266837137, 0.68546397619674537, 0.72720254158835307,
      0.61744360913244833),
    tolerance = 1e-10
  )
})

grips_na <- GRiPS_raw
grips_na[c(1,3,5), c(2, 4)] <- NA
test_that("errors etc. are thrown correctly", {
  withr::local_seed(1)
  expect_error(efa_cd(1:10), class = "efa_input_not_matrix")
  expect_error(efa_cd(test_models$baseline$cormat), class = "efa_cd_needs_raw")

  expect_warning(efa_cd(GRiPS_raw, n_factors_max = 5, n_pop = 500, n_samples = 20), class = "efa_cd_max_factors")
  expect_warning(efa_cd(grips_na, n_factors_max = 3, n_pop = 500, n_samples = 20), class = "efa_cd_missing_removed")

  # With three indicators the one-factor model is just identified (df = 0), so no
  # over-identified model exists to compare against and CD must abort rather than
  # silently return zero factors. The check runs before any data are generated.
  expect_error(efa_cd(GRiPS_raw[, 1:3]), class = "efa_cd_min_indicators")

  # A constant variable has no correlation, which would abort the eigenvalue
  # decomposition with a base-R error; it is reported as a classed condition instead.
  grips_const <- GRiPS_raw
  grips_const[, 2] <- 3
  expect_error(efa_cd(grips_const), class = "efa_cd_constant_variable")

  # The correlation matrix gets the checks of the other criteria, before any data are
  # generated: a non-numeric column and a duplicated column abort with their classes.
  grips_ord <- as.data.frame(GRiPS_raw)
  grips_ord[[1]] <- factor(grips_ord[[1]], ordered = TRUE)
  expect_error(efa_cd(grips_ord), class = "efa_cor_uncomputable")
  expect_error(efa_cd(cbind(GRiPS_raw, dup = GRiPS_raw[, 1])), class = "efa_cor_singular")
  # Listwise deletion can be what leaves a variable constant, so the check runs on the
  # complete cases: here only the rows kept below are non-constant in column 2.
  grips_late <- GRiPS_raw
  grips_late[, 2] <- c(1, rep(3, nrow(GRiPS_raw) - 1L))
  grips_late[1, 3] <- NA
  expect_error(suppressWarnings(efa_cd(grips_late)),
               class = "efa_cd_constant_variable")
  # Without two complete rows the missing values are the cause, not constant variables:
  # an all-missing column, or missing values spread over every row.
  grips_empty <- GRiPS_raw
  grips_empty[, 3] <- NA
  expect_error(efa_cd(grips_empty), class = "efa_cor_no_complete_cases")
  grips_spread <- as.matrix(GRiPS_raw)
  grips_spread[cbind(seq_len(nrow(grips_spread)), rep_len(1:8, nrow(grips_spread)))] <- NA
  expect_error(efa_cd(grips_spread), class = "efa_cor_no_complete_cases")
  expect_error(efa_cd(GRiPS_raw[1, ]), class = "efa_cor_no_complete_cases")

  # A comparison-data population too small to carry a correlation is reported under
  # efa_cd's own class, naming n_pop.
  expect_error(efa_cd(GRiPS_raw[1:60, ], n_pop = 1, n_samples = 2),
               class = "efa_cd_degenerate_population")
  expect_error(efa_cd(GRiPS_raw[1:60, ], n_pop = 0, n_samples = 2),
               class = "efa_cd_degenerate_population")
  # A response so rare that the population resample misses it leaves a constant column.
  grips_rare <- GRiPS_raw
  grips_rare[, 2] <- c(1, rep(3, nrow(GRiPS_raw) - 1L))
  set.seed(1)
  expect_error(efa_cd(grips_rare, n_pop = 10, n_samples = 2),
               class = "efa_cd_degenerate_population")

  # A zero count is refused up front, not left to fail inside a zero-length loop.
  expect_error(efa_cd(GRiPS_raw, n_factors_max = 0), class = "efa_invalid_argument")
  expect_error(efa_cd(GRiPS_raw, n_samples = 0), class = "efa_invalid_argument")
  expect_error(efa_cd(GRiPS_raw, max_iter = 0), class = "efa_invalid_argument")
})

rm(cd_grips, grips_na)
