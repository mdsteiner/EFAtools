withr::local_seed(1)
unrot <- efa_fit(test_models$baseline$cormat, 3, n_obs = 500, rotation = "none")
equa <- .rotate_model(unrot, rotation = "equamax", type = "EFAtools")

unrot_1 <- efa_fit(test_models$baseline$cormat, 1, n_obs = 500, rotation = "none")
equa_1 <- suppressWarnings(.rotate_model(unrot_1, rotation = "equamax",
                                        type = "EFAtools"))

quarti <- .rotate_model(unrot, rotation = "quartimax", type = "psych")
bentT <- .rotate_model(unrot, rotation = "bentlerT", type = "none",
                      order_type = "eigen")
geoT <- .rotate_model(unrot, rotation = "geominT", type = "SPSS")
bifacT <- .rotate_model(unrot, rotation = "bifactorT", type = "EFAtools")

orth_fits <- list(equa = equa, equa_1 = equa_1, quarti = quarti, bentT = bentT,
                  geoT = geoT, bifacT = bifacT)
# one expected value per fixture, named so that a failure names the fixture
per_fit <- function(value) setNames(rep(value, length(orth_fits)), names(orth_fits))

test_that("output class and dimensions are correct", {
  # equa_1 carries the unrotated loadings here
  expect_identical(vapply(orth_fits, \(f) inherits(f$rot_loadings, "LOADINGS"), TRUE),
                   per_fit(TRUE))
  expect_identical(lengths(orth_fits), per_fit(4L))

  shape <- vapply(orth_fits[names(orth_fits) != "equa_1"], \(f) c(
    rotmat = checkmate::test_matrix(f$rotmat),
    vars_accounted_rot = checkmate::test_matrix(f$vars_accounted_rot)
  ), logical(2))
  expect_identical(shape, array(TRUE, dim(shape), dimnames(shape)))

  expect_equal(equa_1$rotmat, NA)
  expect_null(equa_1$vars_accounted_rot)
})

test_that("every orthogonal rotation labels its factor columns", {
  # The oblique counterpart of this test lives in test-rotate_model-oblique.R; together they
  # cover every rotation efa_fit() offers. Downstream consumers match factors by column name, so
  # the labels must be present for the criterion rotations too, not just for varimax.
  for (rot in .orth_rotations) {
    set.seed(42)
    fit <- suppressWarnings(
      efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
              estimator = "PAF", rotation = rot)
    )
    expect_equal(sort(colnames(fit$rot_loadings)), paste0("F", 1:3),
                 label = paste0("sorted rot_loadings colnames for ", rot))
  }
})

test_that("settings are returned correctly", {
  setting <- function(name, type) vapply(orth_fits, \(f) f$settings[[name]], type)

  settings_names <- per_fit(list(c("normalize", "precision", "order_type", "randomStarts",
                                   "rotation_diagnostics")))
  settings_names$equa_1 <- c("normalize", "precision", "order_type", "randomStarts")
  expect_identical(lapply(orth_fits, \(f) names(f$settings)), settings_names)

  # the diagnostic carries forwarded per-start criterion values for every native
  # orthogonal rotation (a dropped all_values would leave criterion_best at NA)
  for (obj in list(equa, quarti, bentT, geoT, bifacT)) {
    expect_true(is.finite(obj$settings$rotation_diagnostics$criterion_best))
  }

  # the psych preset does not normalize the criterion rotations, as in psych::fa()
  expect_equal(setting("normalize", TRUE), replace(per_fit(TRUE), "quarti", FALSE))
  expect_equal(setting("precision", 1), per_fit(1e-5))
  expect_equal(setting("order_type", ""), replace(per_fit("eigen"), "geoT", "ss_factors"))
})

test_that("errors etc. are thrown correctly", {
  withr::local_seed(1)
  expect_error(.rotate_model(unrot, rotation = "equamax", type = "none"), class = "efa_type_none")

  expect_no_warning(.rotate_model(unrot, rotation = "equamax", type = "EFAtools",
                              normalize = FALSE))
  expect_no_warning(.rotate_model(unrot, rotation = "equamax", type = "EFAtools",
                              order_type = "ss_factors"))

  expect_no_warning(.rotate_model(unrot, rotation = "equamax", type = "psych",
                              normalize = FALSE))
  expect_no_warning(.rotate_model(unrot, rotation = "equamax", type = "psych",
                              order_type = "ss_factors"))

  expect_no_warning(.rotate_model(unrot, rotation = "equamax", type = "SPSS",
                              normalize = FALSE))
  expect_no_warning(.rotate_model(unrot, rotation = "equamax", type = "SPSS",
                              order_type = "ss_factors"))

  expect_warning(.rotate_model(unrot_1, rotation = "equamax", type = "EFAtools"), class = "efa_single_factor")
})

test_that("a two-factor bifactorT request warns that the criterion is degenerate", {
  withr::local_seed(1)
  # The Jennrich-Bentler criterion sums the products of squared loadings over pairs of
  # distinct group factors, so with a general factor and a single group factor there is no
  # such pair: the criterion is identically zero, every rotation attains it, and the
  # identity start wins the tie. The returned solution is then the unrotated one, while the
  # multistart diagnostics (one distinct optimum, zero spread) read like a perfectly
  # identified rotation -- so the degeneracy has to be signalled. The oblique counterpart of
  # this test lives in test-rotate_model-oblique.R.
  unrot_2 <- efa_fit(test_models$baseline$cormat, 2, n_obs = 500, rotation = "none")

  expect_warning(.rotate_model(unrot_2, rotation = "bifactorT", type = "EFAtools"),
                 class = "efa_bifactor_trivial")

  # the warning reaches the public surface too, not just the rotation core
  expect_warning(
    efa_fit(test_models$baseline$cormat, n_factors = 2, n_obs = 500, estimator = "PAF",
            rotation = "bifactorT"),
    class = "efa_bifactor_trivial"
  )

  res <- suppressWarnings(.rotate_model(unrot_2, rotation = "bifactorT",
                                        type = "EFAtools"))
  expect_equal(res$settings$rotation_diagnostics$criterion_best, 0)
  expect_equal(res$settings$rotation_diagnostics$criterion_spread, 0)

  # no rotation was performed: the returned loadings are the unrotated ones put through the
  # shared sign/order post-processing, i.e. exactly what an identity rotation produces
  ident <- .reflect_and_order(unclass(unrot_2$unrot_loadings), rotmat = diag(2),
                              L_unrot = unrot_2$unrot_loadings, order_type = "eigen")
  expect_equal(unclass(res$rot_loadings), unclass(ident$rot_loadings), ignore_attr = TRUE)

  # with three factors there are two group factors, so the criterion is non-degenerate
  set.seed(42)
  expect_no_warning(.rotate_model(unrot, rotation = "bifactorT", type = "EFAtools"),
                    class = "efa_bifactor_trivial")
})

test_that("the orthogonal engines validate their arguments before the compiled entry", {
  # The compiled entries check the same quantities, but they raise unclassed exceptions
  # whose messages name neither the function nor the argument, and a non-numeric value never
  # reaches them at all (the numeric coercion at the C boundary fails first). Validating in
  # R gives all of them one class that user code can catch. The oblique criterion parameters
  # are covered in test-rotate_model-oblique.R.
  cm <- test_models$baseline$cormat
  fit <- function(rotation, ...) {
    efa_fit(cm, n_factors = 3, n_obs = 500, estimator = "PAF", rotation = rotation,
            rotate_control = rotate_control(...))
  }

  expect_error(fit(rotation = "geominT", delta = 0), class = "efa_rotation_arg")
  expect_error(fit(rotation = "geominT", delta = -0.01), class = "efa_rotation_arg")
  expect_error(fit(rotation = "geominT", delta = "a"), class = "efa_rotation_arg")

  expect_error(fit(rotation = "quartimax", maxit = -1), class = "efa_rotation_arg")
  # a fractional maxit was truncated at the C boundary, so the engine ran a different
  # budget from the one the non-convergence warning quoted
  expect_error(fit(rotation = "bentlerT", maxit = 2.7), class = "efa_rotation_arg")
})

test_that("the native orthogonal rotation matrices are orthogonal and reproduce the loadings", {
  skip_on_cran()

  # bentlerT and bifactorT are computed by the native gradient-projection engine. These
  # invariants hold for any valid orthogonal solution and need no reference package (so
  # coverage survives a criterion moving off GPArotation): the rotation matrix is orthogonal
  # (t(Th) %*% Th == I), and it reproduces the rotated loadings via the documented identity
  # L_unrot %*% Th == rot_loadings. Both solutions are checked in one loop, labelled by
  # criterion so a failure still names the engine that produced it. The
  # sign-reflection/reordering of the rotation matrix is exercised deterministically by the
  # orthogonal reflect-and-order test below.
  L <- unrot$unrot_loadings
  k <- ncol(L)
  solutions <- list(bentlerT = bentT, bifactorT = bifacT)

  for (nm in names(solutions)) {
    res <- solutions[[nm]]
    expect_equal(crossprod(res$rotmat), diag(k), ignore_attr = TRUE, tolerance = 1e-6,
                 info = nm)
    expect_equal(unclass(L) %*% res$rotmat, unclass(res$rot_loadings),
                 ignore_attr = TRUE, tolerance = 1e-6, info = nm)
  }
})

test_that("orthogonal loadings and rotmat are reflected/reordered consistently", {
  skip_on_cran()

  # Feed .reflect_and_order a raw orthogonal solution whose first factor has a negative column
  # sum, and check that the documented sign reflection is applied consistently to the loadings
  # and the rotation matrix (the orthogonal counterpart of the oblique reflect-and-order test).
  # This exercises the package's orthogonal reflection branch directly and deterministically,
  # rather than relying on the bentlerT engine to return a negative-column-sum factor (an
  # orientation that varies with the random starts). The raw input is a real bentlerT solution
  # with its first factor negated -- still a valid orthogonal solution (loadings = L %*% Th) --
  # so reflecting it back must recover the canonical solution.
  L <- unrot$unrot_loadings
  k <- ncol(bentT$rot_loadings)

  neg <- replace(rep(1, k), 1L, -1)
  raw_loadings <- unclass(bentT$rot_loadings) %*% diag(neg)
  raw_rotmat   <- bentT$rotmat %*% diag(neg)

  res <- .reflect_and_order(raw_loadings, rotmat = raw_rotmat, L_unrot = L,
                            order_type = "eigen")

  # the negative factor is reflected back to a non-negative column sum
  expect_true(all(colSums(unclass(res$rot_loadings)) >= 0))
  # loadings and the rotation matrix are reflected consistently, recovering the canonical solution
  expect_equal(unclass(res$rot_loadings), unclass(bentT$rot_loadings), ignore_attr = TRUE)
  expect_equal(res$rotmat, bentT$rotmat, ignore_attr = TRUE)
  # the rotation matrix stays orthogonal and reproduces the rotated loadings via L_unrot %*% rotmat
  expect_equal(crossprod(res$rotmat), diag(k), ignore_attr = TRUE, tolerance = 1e-6)
  expect_equal(unclass(L) %*% res$rotmat, unclass(res$rot_loadings),
               ignore_attr = TRUE, tolerance = 1e-6)
})

test_that("the general factor of a bifactor rotation is the first factor", {
  # A weak general factor, a general factor that is weaker than one group factor, and a
  # general factor without a loading on one variable. With equal loadings in each group, the
  # general factor would be a linear combination of the group factors.
  designs <- list(
    weak = cbind(c(.25, .4, .3, .35), kronecker(diag(3), c(.75, .6, .7, .65))),
    strong_group = cbind(c(.4, .5, .45), c(rep(c(.75, .65, .7), 3), rep(0, 6)),
                         c(rep(0, 9), .5, .6, .4, 0, 0, 0), c(rep(0, 12), .6, .45, .5)),
    one_zero = cbind(c(0, .6, .5, .7, .6, .5, .7, .6, .5, .7, .6, .5),
                     kronecker(diag(3), c(.5, .6, .4, .55))))
  for (d in names(designs)) {
    L <- designs[[d]]
    R <- tcrossprod(L)
    diag(R) <- 1
    dimnames(R) <- list(paste0("V", 1:nrow(L)), paste0("V", 1:nrow(L)))
    # With the other two designs, the bifactorQ criterion is nearly flat at its minimum, so its
    # solution depends on rounding.
    for (rot in c("bifactorT", if (d == "one_zero") "bifactorQ")) {
      lab <- paste(d, rot)
      fit <- suppressWarnings(efa_fit(R, n_factors = ncol(L), n_obs = 1000, estimator = "ULS",
                                      rotation = rot, seed = 1))
      A <- unclass(fit$rot_loadings)
      expect_gt(abs(sum(A[, 1] * L[, 1])) / sqrt(sum(A[, 1]^2) * sum(L[, 1]^2)), .95,
                label = lab)
      expect_identical(colnames(A), paste0("F", seq_len(ncol(L))))
      # The other parts of the solution have the same order as the loadings.
      Phi <- if (is.null(fit$Phi)) diag(ncol(L)) else fit$Phi
      expect_equal(A %*% Phi %*% t(A), tcrossprod(unclass(fit$unrot_loadings)),
                   ignore_attr = TRUE, tolerance = 1e-6, label = lab)
      expect_equal(fit$vars_accounted_rot[1, ], diag(Phi %*% crossprod(A)),
                   ignore_attr = TRUE, tolerance = 1e-6, label = lab)
      expect_true(any(grepl("F1 is the general factor", format(fit), fixed = TRUE)))
    }
  }
})

test_that("every random start is optimized and the lowest criterion is returned", {
  withr::local_seed(1)
  # Unrotated loadings of an approximate bifactor structure: general factor .40 on all 18
  # items, one strong (.75, items 1-6) and two weak (.30) group factors, with a small deviation
  # on item 3. A search that optimizes only the starts with the lowest criterion at the start
  # point returned, for some seeds, a local optimum that mixes the general factor with the
  # strong group factor.
  # The loadings are fixed values and not an ML fit: at exact fit, the ML solution depends on
  # the BLAS, and with it the best bifactor solution.
  A <- rbind(matrix(c(.85, -.08,  0, .01), 6, 4, byrow = TRUE),
             matrix(c(.22,  .39, .21,  0), 6, 4, byrow = TRUE),
             matrix(c(.22,  .39, -.21, 0), 6, 4, byrow = TRUE))
  A[3, 4] <- -.03

  fits <- lapply(1:3, function(s) {
    set.seed(s)
    .rotate_bifactor_orth(A, random_starts = 100L)
  })
  for (f in fits) {
    expect_length(f$all_values, 101L)
    expect_equal(f$value, min(f$all_values))
    # the engine keeps the general factor in column 1; it recovers the general loadings
    # (on the mixed local optimum, the relative mean difference is about .20)
    expect_equal(abs(f$loadings[, 1]), rep(.40, 18), tolerance = .05)
  }
  expect_equal(fits[[2]]$value, fits[[1]]$value, tolerance = 1e-6)
  expect_equal(fits[[3]]$value, fits[[1]]$value, tolerance = 1e-6)
})

rm(unrot, equa, unrot_1, equa_1, quarti, bentT, geoT, bifacT, orth_fits, per_fit)
