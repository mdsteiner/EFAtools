# Unit tests for the type-preset resolver shared by the estimation and rotation
# helpers.

test_that("preset defaults are filled when arguments are NA", {
  res <- .resolve_settings(
    type = "SPSS",
    user = list(init_comm = NA, criterion = NA, criterion_type = NA,
                max_iter = NA, abs_eigen = NA),
    preset = .efa_presets$PAF
  )
  expect_equal(res$init_comm, "smc")
  expect_equal(res$criterion_type, "max_individual")
  expect_equal(res$max_iter, 25)
  expect_equal(res$abs_eigen, TRUE)

  res_psych <- .resolve_settings(
    type = "psych",
    user = list(normalize = TRUE, order_type = NA, varimax_type = NA),
    preset = .efa_presets$VARIMAX
  )
  expect_equal(res_psych$order_type, "eigen")
  expect_equal(res_psych$varimax_type, "svd")
})

test_that("specified arguments are kept and untouched ones take the preset default", {
  res <- suppressWarnings(.resolve_settings(
    type = "EFAtools",
    user = list(init_comm = NA, criterion = NA, criterion_type = "max_individual",
                max_iter = NA, abs_eigen = NA),
    preset = .efa_presets$PAF
  ))
  expect_equal(res$criterion_type, "max_individual")
  expect_equal(res$max_iter, 300)
})

test_that("arguments supplied with a preset are used without a warning", {
  expect_no_warning(res <- .resolve_settings(
    type = "EFAtools",
    user = list(init_comm = "smc", criterion = 0.01, criterion_type = "sum",
                max_iter = 100, abs_eigen = FALSE),
    preset = .efa_presets$PAF
  ))
  expect_equal(res$criterion, 0.01)
  expect_equal(res$max_iter, 100)
  expect_false(res$abs_eigen)
})

test_that("normalize takes the preset when NA and keeps a supplied value", {
  norm_of <- function(type, preset, normalize = NA) {
    user <- lapply(preset[[1]], function(x) NA)
    user$normalize <- normalize
    .resolve_settings(type = type, user = user, preset = preset)$normalize
  }
  # psych normalizes only varimax and promax, as psych::fa() does.
  expect_true(norm_of("psych", .efa_presets$VARIMAX))
  expect_true(norm_of("psych", .efa_presets$PROMAX))
  expect_false(norm_of("psych", .efa_presets$ROTATE_OBLQ))
  expect_false(norm_of("psych", .efa_presets$ROTATE_ORTH))
  for (tp in c("EFAtools", "SPSS")) {
    expect_true(norm_of(tp, .efa_presets$ROTATE_OBLQ))
    expect_true(norm_of(tp, .efa_presets$ROTATE_ORTH))
  }
  # A supplied value wins over the preset.
  expect_true(norm_of("psych", .efa_presets$ROTATE_OBLQ, TRUE))
  expect_false(norm_of("EFAtools", .efa_presets$VARIMAX, FALSE))
})

test_that("type = 'none' passes the user values through without a condition", {
  expect_no_warning(res <- .resolve_settings(
    type = "none",
    user = list(normalize = TRUE, order_type = "eigen", varimax_type = "svd"),
    preset = .efa_presets$VARIMAX
  ))
  expect_equal(res$order_type, "eigen")
  expect_equal(res$varimax_type, "svd")
})

test_that("type = 'none' errors when a required argument is missing", {
  expect_error(
    .resolve_settings(
      type = "none",
      user = list(normalize = TRUE, order_type = NA, varimax_type = "svd"),
      preset = .efa_presets$VARIMAX
    ),
    class = "efa_type_none"
  )

  # normalize is not required with type "none": an unset value gives TRUE.
  expect_silent(res <- .resolve_settings(
    type = "none",
    user = list(normalize = NA, order_type = "eigen"),
    preset = .efa_presets$ROTATE_ORTH
  ))
  expect_true(res$normalize)
})

test_that("a type that names no preset block errors instead of dropping settings", {
  # Assigning a NULL default deletes the element rather than filling it, so an
  # unmatched type would silently hand the engine a settings list with holes.
  expect_error(
    .resolve_settings(
      type = "SPPS",
      user = list(normalize = TRUE, order_type = NA, varimax_type = NA),
      preset = .efa_presets$VARIMAX
    ),
    class = "efa_preset_undefined"
  )

  # every supported type still resolves to a complete settings list
  for (tp in names(.efa_presets$VARIMAX)) {
    res <- .resolve_settings(
      type = tp,
      user = list(normalize = TRUE, order_type = NA, varimax_type = NA),
      preset = .efa_presets$VARIMAX
    )
    expect_named(res, c("normalize", "order_type", "varimax_type"))
    expect_false(anyNA(unlist(res)))
  }
})

test_that("preset tables hold the documented defaults", {
  expect_equal(.efa_presets$PAF$SPSS$max_iter, 25)
  expect_equal(.efa_presets$PAF$psych$abs_eigen, FALSE)
  expect_equal(.efa_presets$PROMAX$psych$P_type, "unnorm")
  expect_equal(.efa_presets$ROTATE_ORTH$SPSS$order_type, "ss_factors")
})
