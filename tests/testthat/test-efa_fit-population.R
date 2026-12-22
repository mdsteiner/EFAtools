# Population recovery. Each fit gets the exact correlation matrix R = L Phi L' + Psi of a
# known population. Every estimator must reproduce R. Every rotation must give the solution
# that its criterion selects from all rotations of the population loadings.

pop_models <- list(
  base_zero = list(L = population_models$loadings$baseline,
                   Phi = population_models$phis_3$zero),
  c4_strong = list(L = population_models$loadings$case_4,
                   Phi = population_models$phis_3$strong),
  c10b_moderate = list(L = population_models$loadings$case_10b,
                       Phi = population_models$phis_6$moderate),
  c8_moderate = list(L = population_models$loadings$case_8,
                     Phi = population_models$phis_3$moderate)
)
pop_rotations <- c("varimax", "oblimin", "quartimin", "promax", "geominQ")

# The default PAF criterion stops when the sum of the communalities changes by less than
# 1e-3, and the default rotation precision is 1e-5. Then a communality can be up to ~1e-3
# from the fixed point, and a varimax loading up to ~6e-4 from the optimum. Tight settings
# let the test check the solutions themselves, not the default stopping rules.
pop_precision <- 1e-8
pop_fits <- list()
for (m in names(pop_models)) {
  L <- pop_models[[m]]$L
  R <- L %*% pop_models[[m]]$Phi %*% t(L)
  diag(R) <- 1
  for (est in c("PAF", "ML", "ULS")) {
    ec <- if (est == "PAF") estimate_control(criterion = 1e-10)
    for (rot in pop_rotations) {
      pop_fits[[paste(m, est, rot)]] <- list(
        model = m, rotation = rot,
        fit = efa_fit(R, n_factors = ncol(L), n_obs = 500, estimator = est, rotation = rot,
                      estimate_control = ec,
                      rotate_control = rotate_control(precision = pop_precision), seed = 1)
      )
    }
  }
}

# Largest absolute loading and Phi differences after `fit` is aligned to the target.
pop_max_diff <- function(fit, L_target, Phi_target) {
  m <- ncol(L_target)
  Phi_fit <- if (is.null(fit$Phi)) diag(m) else fit$Phi
  a <- .align_solution(L_target, unclass(fit$rot_loadings), Phi_fit)
  c(L = max(abs(a$loadings - L_target)), Phi = max(abs(a$Phi - Phi_target)))
}

test_that("estimators reproduce an exact population correlation matrix", {
  # The rotation does not change these quantities, so one rotation per estimator is enough.
  for (nm in names(pop_fits)) {
    if (pop_fits[[nm]]$rotation != pop_rotations[1]) next
    fit <- pop_fits[[nm]]$fit
    pop <- pop_models[[pop_fits[[nm]]$model]]
    h2_pop <- rowSums((pop$L %*% pop$Phi) * pop$L)
    fi <- fit$fit_indices
    expect_lt(max(abs(fit$h2 - h2_pop)), 1e-4, label = paste(nm, "h2"))
    expect_lt(max(abs(fit$residuals)), 1e-4, label = paste(nm, "residuals"))
    expect_lt(fi$chi, 1e-3, label = paste(nm, "chi"))
    expect_lt(fi$SRMR, 1e-4, label = paste(nm, "SRMR"))
    expect_identical(c(RMSEA = fi$RMSEA, CFI = fi$CFI), c(RMSEA = 0, CFI = 1), info = nm)
  }
})

test_that("rotations recover the population pattern where their criterion targets it", {
  # Only these cells have the population as the optimum of the rotation criterion. With
  # orthogonal factors, every rotation gives the simple structure. With correlated factors,
  # oblimin (gam = 0) and quartimin get a criterion of 0 at the population, because each
  # item loads on one factor only. Varimax cannot give correlated factors. Promax uses a
  # power target and geominQ adds delta = .01, so both move away from the population. No
  # criterion selects the random cross-loadings of case_8.
  targets <- list(base_zero = pop_rotations,
                  c4_strong = c("oblimin", "quartimin"),
                  c10b_moderate = c("oblimin", "quartimin"))
  for (nm in names(pop_fits)) {
    cell <- pop_fits[[nm]]
    if (!cell$rotation %in% targets[[cell$model]]) next
    pop <- pop_models[[cell$model]]
    d <- pop_max_diff(cell$fit, pop$L, pop$Phi)
    expect_lt(d[["L"]], 1e-3, label = paste(nm, "loadings"))
    expect_lt(d[["Phi"]], 1e-3, label = paste(nm, "Phi"))
  }
})

test_that("each rotation of the fit equals the same rotation of the population", {
  # L chol(Phi)' gives the same L Phi L' with orthogonal factors. Thus the fitted unrotated
  # loadings are L chol(Phi)' T, with T orthogonal, and the rotation criterion must select
  # the same solution from both. The reference does not depend on the estimator, so it is
  # calculated once per model and rotation.
  refs <- list()
  for (nm in names(pop_fits)) {
    cell <- pop_fits[[nm]]
    pop <- pop_models[[cell$model]]
    key <- paste(cell$model, cell$rotation)
    if (is.null(refs[[key]])) {
      refs[[key]] <- withr::with_seed(1, .rotate_model(
        list(unrot_loadings = pop$L %*% t(chol(pop$Phi))),
        rotation = cell$rotation, type = "EFAtools", precision = pop_precision
      ))
    }
    ref <- refs[[key]]
    Phi_ref <- if (is.null(ref$Phi)) diag(ncol(pop$L)) else ref$Phi
    d <- pop_max_diff(cell$fit, unclass(ref$rot_loadings), Phi_ref)
    expect_lt(d[["L"]], 1e-3, label = paste(nm, "loadings"))
    expect_lt(d[["Phi"]], 1e-3, label = paste(nm, "Phi"))
  }
})

rm(pop_models, pop_rotations, pop_precision, pop_fits, pop_max_diff, L, R, ec, m, est, rot)
