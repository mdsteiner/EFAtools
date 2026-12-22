# The former argument names of the efa_*() functions: they work as the current names do, and a
# message gives the current names once per session.

fmr_R <- test_models$baseline$cormat
fmr_L <- population_models$loadings$baseline
fmr_P <- population_models$phis_3$moderate
fmr_L_un <- unclass(efa_fit(fmr_R, n_factors = 3, n_obs = 500, rotation = "none")$unrot_loadings)
fmr_pop <- fmr_L %*% fmr_P %*% t(fmr_L)
diag(fmr_pop) <- 1

# One call per function with every former name of the function
fmr_calls <- list(
  quote(efa_average(fmr_R, n_factors = 3, N = 500, rotation = "none", P_type = "norm",
                    show_progress = FALSE)),
  quote(efa_bartlett(fmr_R, N = 500)),
  quote(efa_cd(GRiPS_raw, n_factors_max = 1, N_pop = 200, N_samples = 5)),
  quote(efa_ekc(fmr_R, N = 500)),
  quote(efa_fit(fmr_R, n_factors = 3, N = 500)),
  quote(efa_group(list(a = fmr_R, b = fmr_R), n_factors = 3, N = 500)),
  quote(efa_hull(fmr_R, N = 500, n_fac_theor = 3, n_datasets = 5)),
  quote(efa_kgc(fmr_R, eigen_type = "EFA", N = 500)),
  quote(efa_mi(list(fmr_R, fmr_R), n_factors = 3, N = 500, rotation = "none")),
  quote(efa_nest(fmr_R, N = 500, n_datasets = 5)),
  quote(efa_parallel(fmr_R, N = 500, n_datasets = 5)),
  quote(efa_power(p = 20, k = 3, N = 200)),
  quote(efa_power(Lambda = fmr_L, Phi = fmr_P, Psi = 1 - diag(fmr_L %*% fmr_P %*% t(fmr_L)),
                  N = 200, n_datasets = 2, seed = 1)),
  quote(efa_power(R = fmr_pop, N = 200, n_factors = 3, n_datasets = 2, seed = 1)),
  quote(efa_procrustes(A = fmr_L_un, Target = fmr_L, rotation = "oblique",
                       S = crossprod(fmr_L_un), T_init = diag(3))),
  quote(efa_reliability(fmr_L, Phi = fmr_P, cormat = fmr_R)),
  quote(efa_retain(GRiPS_raw, criteria = c("CD", "HULL"), N = NA, n_factors_max = 1,
                   N_pop = 200, N_samples = 5, max_iter_CD = 40, eigen_type_HULL = "SMC",
                   n_datasets = 5)),
  quote(efa_schmid_leiman(fmr_L, Phi = fmr_P)),
  quote(efa_scores(fmr_R, f = fmr_L, Phi = fmr_P)),
  quote(efa_scree(fmr_R, eigen_type = "EFA", N = 500)),
  quote(efa_screen(fmr_R, N = 500)),
  quote(efa_simulate(N = 20, Lambda = fmr_L, Phi = fmr_P,
                     Psi = 1 - diag(fmr_L %*% fmr_P %*% t(fmr_L)), seed = 1)),
  quote(efa_simulate(N = 20, R = fmr_pop, seed = 1)),
  quote(efa_smt(fmr_R, N = 500))
)

fmr_fn <- function(call) as.character(call[[1L]])
fmr_used <- function(call) {
  former <- .former_args[[fmr_fn(call)]]
  former[intersect(names(call), names(former))]
}

# Evaluate a call with a fixed seed; return the value and the renamed-argument messages
fmr_run <- function(call) {
  notes <- list()
  value <- withr::with_seed(1, withCallingHandlers(
    suppressWarnings(eval(call, parent.frame())),
    message = function(m) {
      if (inherits(m, "efa_renamed_arg_note")) notes[[length(notes) + 1L]] <<- m
      invokeRestart("muffleMessage")
    }
  ))
  list(value = value, notes = notes)
}
fmr_reset <- function(call) {
  rlang::reset_message_verbosity(
    paste(c("EFAtools", fmr_fn(call), names(fmr_used(call))), collapse = "-"))
}

test_that("the calls above contain each former name", {
  used <- lapply(split(fmr_calls, vapply(fmr_calls, fmr_fn, "")),
                 function(calls) sort(unique(unlist(lapply(calls, \(x) names(fmr_used(x)))))))
  expect_identical(used, lapply(.former_args, \(x) sort(names(x)))[names(used)])
  expect_setequal(names(used), names(.former_args))
})

test_that("a former name gives the result of the current name and one message per session", {
  skip_on_cran()
  withr::local_options(rlib_message_verbosity = "default")
  for (call in fmr_calls) {
    label <- paste(deparse(call), collapse = "")
    current <- call
    names(current)[match(names(fmr_used(call)), names(call))] <- fmr_used(call)

    fmr_reset(call)
    first <- fmr_run(call)
    again <- fmr_run(call)
    new <- fmr_run(current)

    expect_length(first$notes, 1L)
    expect_length(again$notes, 0L)
    expect_length(new$notes, 0L)
    expect_equal(first$value, new$value, info = label)
  }
})

test_that("a former name does not change the meaning of the other arguments", {
  suppressMessages({
    # "ML" comes after a named argument, so it is the estimator and not the sample size
    fit <- efa_fit(fmr_R, 3, N = 500, "ML", rotation = "none")
    # through dots, do.call(), and an apply function
    dots <- (function(...) efa_bartlett(fmr_R, ...))(N = 500)
    called <- do.call(efa_bartlett, list(fmr_R, N = 500))
    applied <- lapply(list(fmr_R), efa_bartlett, N = 500)[[1L]]
    # an abbreviation of a former name
    pop <- efa_simulate(Lam = fmr_L, Ph = fmr_P, return_pop = TRUE)
  })
  expect_identical(fit$settings$estimator, "ML")
  expect_identical(fit$settings$N, 500)
  bartlett <- efa_bartlett(fmr_R, n_obs = 500)
  expect_equal(dots, bartlett)
  expect_equal(called, bartlett)
  expect_equal(applied, bartlett)
  expect_equal(pop, efa_simulate(lambda = fmr_L, phi = fmr_P, return_pop = TRUE))

  # R completes `alpha` to `alpha_cd`
  expect_equal(efa_retain(fmr_R, "MAP", suitability = FALSE, alpha = .2)$settings$alpha, .2)
})

test_that("a former and a current name together are refused", {
  expect_error(efa_fit(fmr_R, n_factors = 3, N = 500, n_obs = 500), class = "efa_renamed_arg")
  expect_error(efa_power(p = 20, n_vars = 20, n_factors = 3), class = "efa_renamed_arg")
  expect_error(efa_kgc(fmr_R, eigen_type = "EFA", N = 500, n_obs = 500),
               class = "efa_renamed_arg")
  expect_error(efa_mi(list(fmr_R, fmr_R), n_factors = 3, n_obs = 500,
                      procrustes_args = list(T_init = diag(3), t_init = diag(3))),
               class = "efa_renamed_arg")
})

test_that("functions with dots for the former names only refuse any other argument", {
  only_former <- c("efa_average", "efa_bartlett", "efa_cd", "efa_ekc", "efa_power",
                   "efa_procrustes", "efa_reliability", "efa_schmid_leiman", "efa_scores",
                   "efa_screen", "efa_simulate", "efa_smt")
  for (fn in only_former) {
    expect_error(do.call(fn, list(not_an_argument = 1)), class = "efa_unused_dots", info = fn)
  }
  # an argument without a name
  expect_error(efa_bartlett(fmr_R, 500, "everything", "pearson", 1), class = "efa_unused_dots")
})

test_that("all arguments of the efa_*() interface are in snake_case", {
  fns <- grep("^efa_|_control$", getNamespaceExports("EFAtools"), value = TRUE)
  # the arguments with a former name as a formal
  former_formals <- list(efa_power = c("p", "k"))
  for (fn in fns) {
    args <- setdiff(names(formals(get(fn, asNamespace("EFAtools")))),
                    c("...", "na.rm", former_formals[[fn]]))
    expect_identical(grep("^[a-z][a-z0-9]*(_[a-z0-9]+)*$", args, value = TRUE), args, info = fn)
  }
})

test_that("the superseded functions give no message for their own argument names", {
  skip_on_cran()
  calls <- list(
    quote(EFA(fmr_R, n_factors = 3, N = 500)),
    quote(BARTLETT(fmr_R, N = 500)),
    quote(PARALLEL(fmr_R, N = 500, n_datasets = 5)),
    quote(KGC(fmr_R, eigen_type = "EFA", N = 500)),
    quote(HULL(fmr_R, N = 500, n_fac_theor = 3)),
    quote(CD(GRiPS_raw, n_factors_max = 1, N_pop = 200, N_samples = 5)),
    quote(N_FACTORS(GRiPS_raw, criteria = "CD", n_factors_max = 1, N_pop = 200, N_samples = 5,
                    max_iter_CD = 40)),
    quote(EFA_POOLED(list(fmr_R, fmr_R), n_factors = 3, N = 500)),
    quote(SL(fmr_L, Phi = fmr_P)),
    quote(PROCRUSTES(A = fmr_L_un, Target = fmr_L, S = NULL, T_init = NULL)),
    quote(FACTOR_SCORES(fmr_R, f = fmr_L, Phi = fmr_P))
  )
  withr::local_options(rlib_message_verbosity = "verbose")
  for (call in calls) {
    expect_length(fmr_run(call)$notes, 0L)
  }
})
