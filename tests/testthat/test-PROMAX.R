unrot <- efa_fit(test_models$baseline$cormat, 3, n_obs = 500, rotation = "none")
prom <- .rotate_model(unrot, rotation = "promax", type = "EFAtools")
prom_psych <- .rotate_model(unrot, rotation = "promax", type = "psych")
prom_spss <- .rotate_model(unrot, rotation = "promax", type = "SPSS")

unrot_1 <- efa_fit(test_models$baseline$cormat, 1, n_obs = 500, rotation = "none")
prom_1 <- suppressWarnings(.rotate_model(unrot_1, rotation = "promax", type = "EFAtools"))

test_that("output class and dimensions are correct", {
  expect_type(prom, "list")
  expect_type(prom_1, "list")
  expect_named(prom, c("rot_loadings", "Phi", "Structure", "rotmat",
                       "vars_accounted_rot", "settings"))
  expect_named(prom_1, c("rot_loadings", "Phi", "Structure", "rotmat",
                       "vars_accounted_rot", "settings"))

  expect_s3_class(prom$rot_loadings, "LOADINGS")
  checkmate::expect_matrix(prom$Phi)
  expect_s3_class(prom$Structure, "LOADINGS")
  checkmate::expect_matrix(prom$rotmat)
  checkmate::expect_matrix(prom$vars_accounted_rot)
  expect_type(prom$settings, "list")

  expect_s3_class(prom_1$rot_loadings, "LOADINGS")
  expect_null(prom_1$Phi)
  expect_null(prom_1$Structure)
  expect_equal(prom_1$rotmat, NA)
  expect_null(prom_1$vars_accounted_rot)
  expect_type(prom_1$settings, "list")
})

test_that("settings are returned correctly", {
  fits <- list(prom = prom, prom_psych = prom_psych, prom_spss = prom_spss, prom_1 = prom_1)
  setting <- function(name, type) vapply(fits, \(f) f$settings[[name]], type)
  per_fit <- function(value) setNames(rep(value, length(fits)), names(fits))

  expect_identical(lapply(fits, \(f) names(f$settings)),
                   per_fit(list(c("normalize", "P_type", "precision", "order_type",
                                  "varimax_type", "k"))))
  expect_equal(setting("normalize", TRUE), per_fit(TRUE))
  expect_equal(setting("P_type", ""), replace(per_fit("norm"), "prom_psych", "unnorm"))
  expect_equal(setting("precision", 1), per_fit(1e-05))
  expect_equal(setting("order_type", ""), replace(per_fit("eigen"), "prom_spss", "ss_factors"))
  expect_equal(setting("varimax_type", ""), replace(per_fit("kaiser"), "prom_psych", "svd"))
  expect_equal(setting("k", 1), per_fit(4))
})

test_that("errors etc. are thrown correctly", {

  expect_error(.rotate_model(unrot, rotation = "promax", type = "none"), class = "efa_type_none")

  # A knob supplied with a preset is used as given, without a warning.
  for (type in c("EFAtools", "psych", "SPSS")) {
    expect_no_warning(rot <- .rotate_model(unrot, rotation = "promax", type = type, k = 2,
                                           order_type = "eigen"))
    expect_identical(rot$settings$k, 2)
    expect_identical(rot$settings$order_type, "eigen")
  }
  expect_warning(.rotate_model(unrot_1, rotation = "promax", type = "EFAtools"), class = "efa_single_factor")
})

test_that("promax rotation matrix reproduces the rotated loadings", {
  # the rotation matrix must carry the sign reflection and factor reordering so that
  # L_unrot %*% rotmat == rot_loadings, for both ordering branches (eigen reorders the
  # pattern after the fit; ss_factors reorders the varimax base before it)
  L <- unclass(unrot$unrot_loadings)
  expect_equal(L %*% prom$rotmat, unclass(prom$rot_loadings),       # order_type "eigen"
               ignore_attr = TRUE, tolerance = 1e-6)
  expect_equal(L %*% prom_spss$rotmat, unclass(prom_spss$rot_loadings),  # "ss_factors"
               ignore_attr = TRUE, tolerance = 1e-6)
})

rm(unrot, prom, unrot_1, prom_1, prom_psych, prom_spss)
