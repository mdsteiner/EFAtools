# Helpers for averaging many EFA solutions: build the grid of settings, fit one grid row,
# extract and align the factors across the fits by congruence, and aggregate loadings,
# communalities, variances, and fit indices.

# Check the control objects of efa_average() and return the settings it takes from them, which
# are the same in every fit: the FIML knobs, `random_starts`, and the engine extras. The extras
# get a large default `maxit`, so that a criterion-based rotation can reach `precision`. Every
# other field must keep its constructor default: efa_average() sets it per grid row or does not
# use it, so a changed value would have no effect. A value equal to the constructor default
# cannot be told apart from it, so `type` and `start_method` are documented as having no effect.
.avg_controls <- function(ec, rc, call = rlang::caller_env()) {
  ok <- c(estimate_control = is.null(ec) || inherits(ec, "efa_estimate_control"),
          rotate_control = is.null(rc) || inherits(rc, "efa_rotate_control"))
  if (!all(ok)) {
    arg <- names(ok)[!ok][1L]
    cli::cli_abort("{.arg {arg}} must be a control object from {.fn {arg}}.",
                   class = "efa_control_input", call = call)
  }
  ec_def <- estimate_control()
  rc_def <- rotate_control()
  # A control object saved by an earlier version can lack a setting, which gets its default here.
  ec <- utils::modifyList(ec_def, ec %||% list())
  rc <- utils::modifyList(rc_def, rc %||% list())
  # A typed NA (e.g. NA_character_) is unset too, as in the constructors.
  same <- function(a, b) identical(a, b) || (.is_control_unset(a) && .is_control_unset(b))
  changed <- function(x, def, used) {
    f <- setdiff(names(def), used)
    f[!vapply(f, function(nm) same(x[[nm]], def[[nm]]), logical(1))]
  }
  bad <- c(sprintf("estimate_control$%s", changed(ec, ec_def, c("fiml_max_iter", "fiml_tol"))),
           sprintf("rotate_control$%s", changed(rc, rc_def, c("random_starts", "extra_args"))))
  if (length(bad) > 0L) {
    cli::cli_abort(
      c("{.fn efa_average} does not use {.code {bad}}.",
        "i" = "Set the settings that change between the fits with the arguments of
               {.fn efa_average}, for example {.arg type}, {.arg init_comm}, and
               {.arg k_promax}.",
        "i" = "From the control objects, {.fn efa_average} uses only {.arg fiml_max_iter},
               {.arg fiml_tol}, {.arg random_starts}, and the engine extras ({.arg maxit},
               {.arg gam}, and {.arg delta}). Keep the other fields at their defaults."),
      class = "efa_control_input", call = call
    )
  }
  extra_args <- rc$extra_args
  if (is.null(extra_args[["maxit"]])) extra_args <- c(list(maxit = 5e4), extra_args)
  list(fiml_max_iter = ec$fiml_max_iter, fiml_tol = ec$fiml_tol,
       random_starts = rc$random_starts, extra_args = extra_args)
}

# Fit one row of the averaging grid with efa_fit(). Settings that the grid leaves NA (not used by
# that estimator or rotation) fall back to the efa_fit() defaults. All fits use the eigenvalue
# order, because the averaging realigns the factors anyway. `fixed` holds the settings that are
# the same in every fit: the settings from .avg_controls(), of which only the rotation part is
# used here, and `cor_method_used`. The fit gets a correlation matrix, so it cannot know that the
# normal-theory chi-square is not valid for the correlation (.has_nt_chisq()).
.avg_fit_row <- function(row, R, n_factors, N, fixed) {
  na_or <- function(x, default) if (is.na(x)) default else x
  fit <- efa_fit(
    R, n_factors, n_obs = N, estimator = row$estimator, rotation = row$rotation,
    estimate_control = estimate_control(
      type = "none", init_comm = row$init_comm, criterion = row$criterion,
      criterion_type = row$criterion_type, max_iter = row$max_iter,
      abs_eigen = row$abs_eigen, start_method = na_or(row$start_method, "psych")),
    rotate_control = do.call(rotate_control, c(
      list(type = "none", normalize = na_or(row$normalize, TRUE),
           precision = na_or(row$precision, 1e-5), order_type = "eigen",
           varimax_type = row$varimax_type, p_type = row$P_type,
           k = if (row$rotation == "promax") row$k_promax else row$k_simplimax,
           random_starts = fixed$random_starts),
      fixed$extra_args)))
  if (!.has_nt_chisq(fixed$cor_method_used)) {
    fit$fit_indices <- .drop_chisq_block(fit$fit_indices)
    # The print of the fit gives the reason.
    fit$settings$cor_method_used <- fixed$cor_method_used
  }
  fit
}

# Fit row `i` of the averaging grid for future_lapply(). The warnings of the fit are muffled;
# efa_average() summarises the exclusions once. A rotation that did not converge is recorded,
# so that its solution is excluded; `rot_converged` is NA without a rotation or when the fit
# gave an error. A namespace function, so that the workers do not get the environment of
# efa_average(), which can hold large raw data.
.avg_run_row <- function(i, grid, R, n_factors, N, fixed, tick) {
  rot_converged <- if (grid$rotation[i] == "none") NA else TRUE
  fit <- try(withCallingHandlers(
    .avg_fit_row(grid[i, ], R, n_factors, N, fixed),
    warning = function(w) {
      if (inherits(w, "efa_rotation_no_convergence")) rot_converged <<- FALSE
      invokeRestart("muffleWarning")
    }), silent = TRUE)
  if (inherits(fit, "try-error")) rot_converged <- NA
  tick()
  list(fit = fit, rot_converged = rot_converged)
}

# The message of a fit that gave an error, without ANSI styles.
.avg_error_text <- function(e) cli::ansi_strip(conditionMessage(attr(e, "condition")))

# TRUE for the grid rows that are excluded from the averaging: an error, an estimation or a
# rotation that did not converge, or a Heywood case. Grids without `rot_converged` come from
# objects saved before that column existed.
.avg_excluded <- function(grid) {
  rot_failed <- if (is.null(grid$rot_converged)) FALSE else grid$rot_converged %in% FALSE
  (grid$errors | grid$converged != 0 | grid$heywood | rot_failed) %in% TRUE
}

### extract data from efa_list
# `rot_converged` is FALSE for the fits whose rotation did not converge (NA without rotation).
.extract_data <- function(efa_list, R, n_factors, n_efa, rotation, salience_threshold,
                          rot_converged = rep(NA, n_efa)) {

  L <- array(NA_real_, c(ncol(R), n_factors, n_efa))
  L_corres <- array(NA, c(ncol(R), n_factors, n_efa))
  h2 <- matrix(NA_real_, nrow = n_efa, ncol = ncol(R))
  if (n_factors > 1) {
    vars_accounted <- array(NA_real_, c(3, n_factors, n_efa))
  } else {
    vars_accounted <- array(NA_real_, c(2, n_factors, n_efa))
  }

  if (any(rotation %in% c(.oblq_rotations, "oblique"))) {
    extract_phi <- TRUE
    phi <- array(NA_real_, c(n_factors, n_factors, n_efa))
  } else {
    extract_phi <- FALSE
    phi <- NA
  }

  converged <- rep(NA, n_efa)
  errors <- rep(FALSE, n_efa)
  error_m <- rep(NA_character_, n_efa)
  heywood <- rep(NA, n_efa)
  admissible <- rep(NA, n_efa)
  aic <- rep(NA_real_, n_efa)
  bic <- rep(NA_real_, n_efa)
  chisq <- rep(NA_real_, n_efa)
  p_chi <- rep(NA_real_, n_efa)
  caf <- rep(NA_real_, n_efa)
  rmsea <- rep(NA_real_, n_efa)
  cfi <- rep(NA_real_, n_efa)
  srmr <- rep(NA_real_, n_efa)
  tli <- rep(NA_real_, n_efa)
  ecvi <- rep(NA_real_, n_efa)
  rmsr <- rep(NA_real_, n_efa)

  if (all(rotation == "none") || n_factors == 1) {
    load_ind <- "unrot_loadings"
    var_ind <- "vars_accounted"
  } else {
    load_ind <- "rot_loadings"
    var_ind <- "vars_accounted_rot"
  }

    for (row_i in seq_len(n_efa)) {

      efa_temp <- efa_list[[row_i]]

      if (inherits(efa_temp, "try-error")) {

        errors[row_i] <- TRUE
        error_m[row_i] <- .avg_error_text(efa_temp)

      } else {
        converged[row_i] <- efa_temp$convergence

        if (efa_temp$convergence == 0) {
          has_heywood <- length(efa_temp$heywood) > 0
          heywood[row_i] <- has_heywood

          if (!has_heywood && !isFALSE(rot_converged[row_i])) {

            aic[row_i] <- efa_temp$fit_indices$AIC
            bic[row_i] <- efa_temp$fit_indices$BIC
            chisq[row_i] <- efa_temp$fit_indices$chi
            p_chi[row_i] <- efa_temp$fit_indices$p_chi
            caf[row_i] <- efa_temp$fit_indices$CAF
            rmsea[row_i] <- efa_temp$fit_indices$RMSEA
            cfi[row_i] <- efa_temp$fit_indices$CFI
            srmr[row_i] <- efa_temp$fit_indices$SRMR
            tli[row_i] <- efa_temp$fit_indices$TLI
            ecvi[row_i] <- efa_temp$fit_indices$ECVI
            rmsr[row_i] <- efa_temp$fit_indices$RMSR

            h2[row_i, ] <- efa_temp$h2
            L[,, row_i] <- efa_temp[[load_ind]]
            if (n_factors > 1) {
              vars_accounted[,, row_i] <- efa_temp[[var_ind]][c(1, 2, 4),]
            } else {
              vars_accounted[,, row_i] <- efa_temp[[var_ind]]
            }

            temp_corres <- abs(efa_temp[[load_ind]]) >= salience_threshold
            L_corres[,, row_i] <-temp_corres

            # The solution is not excluded, so only the salience count is left to check.
            admissible[row_i] <- all(colSums(temp_corres) >= 2)

          } else {

            admissible[row_i] <- FALSE

          }


          if (isTRUE(extract_phi)) {
            phi[,, row_i] <- efa_temp$Phi
          }
        }
      }
    }

  for_grid <- data.frame(
    errors = errors,
    error_m = error_m,
    converged = converged,
    rot_converged = rot_converged,
    heywood = heywood,
    admissible = admissible,
    chisq = chisq,
    p_chi = p_chi,
    caf = caf,
    cfi = cfi,
    rmsea = rmsea,
    aic = aic,
    bic = bic,
    srmr = srmr,
    tli = tli,
    ecvi = ecvi,
    rmsr = rmsr
  )

  # remove the data of the excluded solutions
  excl <- which(.avg_excluded(for_grid))
  if (length(excl) > 0) {
    L <- L[,, -excl, drop = FALSE]
    L_corres <- L_corres[,, -excl, drop = FALSE]
    vars_accounted <- vars_accounted[,, -excl, drop = FALSE]
    if (isTRUE(extract_phi)) {
      phi <- phi[,, -excl, drop = FALSE]
    }
  }

  out <- list(
    L = L,
    L_corres = L_corres,
    phi = phi,
    extract_phi = extract_phi,
    h2 = h2,
    vars_accounted = vars_accounted,
    for_grid = for_grid
  )

  return(out)

}

# Range endpoints of a summary that may have no value at all. `min()`/`max()` with
# `na.rm = TRUE` warn and return -Inf/Inf for an entirely missing input, which happens
# routinely: a grid fitted without N carries no chi-square-based fit index, so those columns
# are missing for every solution. A summary with nothing to summarise is NA, not an infinite
# bound, so the endpoints are produced that way here rather than repaired afterwards.
.range_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
.range_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

### average arrays
.average_values <- function(vars_accounted, L, L_corres, h2, phi, extract_phi,
                              averaging, trim, for_grid, df, ind_names) {

  if (averaging == "mean") {

    if (trim == 0) {
      # faster, but only works without trimming
      L_av <- rowMeans(L, na.rm = TRUE, dims = 2)
      h2_av <- colMeans(h2, na.rm = TRUE)
      fit_av <- colMeans(for_grid, na.rm = TRUE)
      vars_accounted_av <- rowMeans(vars_accounted, na.rm = TRUE, dims = 2)


      if (isTRUE(extract_phi)) {
        phi_av <- rowMeans(phi, na.rm = TRUE, dims = 2)
      }
    } else {
      L_av <- apply(L, 1:2, mean, na.rm = TRUE, trim = trim)
      h2_av <- apply(h2, 2, mean, na.rm = TRUE, trim = trim)
      fit_av <- apply(for_grid, 2, mean, na.rm = TRUE, trim = trim)
      vars_accounted_av <- apply(vars_accounted, 1:2, mean, na.rm = TRUE,
                                  trim = trim)

      if (isTRUE(extract_phi)) {
        phi_av <- apply(phi, 1:2, mean, na.rm = TRUE, trim = trim)
      }
    }

  } else if (averaging == "median") {
    L_av <- apply(L, 1:2, stats::median, na.rm = TRUE)
    h2_av <- apply(h2, 2, stats::median, na.rm = TRUE)
    fit_av <- apply(for_grid, 2, stats::median, na.rm = TRUE)
    vars_accounted_av <- apply(vars_accounted, 1:2, stats::median, na.rm = TRUE)
    if (isTRUE(extract_phi)) {
      phi_av <- apply(phi, 1:2, stats::median, na.rm = TRUE)
    }
  }


  nf <- ncol(L_av)
  f_names <- paste0("F", 1:nf)

  L_corres_av <- rowMeans(L_corres, na.rm = TRUE, dims = 2)
  row.names(L_corres_av) <- ind_names
  colnames(L_corres_av) <- f_names

  L_min <- apply(L, 1:2, .range_min)
  L_max <- apply(L, 1:2, .range_max)
  L_range <- L_max - L_min
  L_sd <- apply(L, 1:2, stats::sd, na.rm = TRUE)
  rownames(L_av) <- ind_names
  colnames(L_av) <- f_names
  class(L_av) <- c("efa_loadings", "LOADINGS")
  rownames(L_min) <- ind_names
  colnames(L_min) <- f_names
  class(L_min) <- c("efa_loadings", "LOADINGS")
  rownames(L_max) <- ind_names
  colnames(L_max) <- f_names
  class(L_max) <- c("efa_loadings", "LOADINGS")
  rownames(L_range) <- ind_names
  colnames(L_range) <- f_names
  rownames(L_sd) <- ind_names
  colnames(L_sd) <- f_names



  vars_accounted_min <- apply(vars_accounted, 1:2, .range_min)
  vars_accounted_max <- apply(vars_accounted, 1:2, .range_max)
  vars_accounted_range <- vars_accounted_max - vars_accounted_min
  vars_accounted_sd <- apply(vars_accounted, 1:2, stats::sd, na.rm = TRUE)


  if (nrow(vars_accounted_av) == 2) {
    var_names <- c("SS loadings", "Prop Tot Var")
  } else {
    var_names <- c("SS loadings", "Prop Tot Var", "Prop Comm Var")
  }
  rownames(vars_accounted_av) <- var_names
  colnames(vars_accounted_av) <- f_names
  rownames(vars_accounted_min) <- var_names
  colnames(vars_accounted_min) <- f_names
  rownames(vars_accounted_max) <- var_names
  colnames(vars_accounted_max) <- f_names
  rownames(vars_accounted_range) <- var_names
  colnames(vars_accounted_range) <- f_names
  rownames(vars_accounted_sd) <- var_names
  colnames(vars_accounted_sd) <- f_names


  h2_min <- apply(h2, 2, .range_min)
  h2_max <- apply(h2, 2, .range_max)
  h2_range <- h2_max - h2_min
  h2_sd <- apply(h2, 2, stats::sd, na.rm = TRUE)
  names(h2_av) <- ind_names
  names(h2_min) <- ind_names
  names(h2_max) <- ind_names
  names(h2_range) <- ind_names
  names(h2_sd) <- ind_names


  fit_min <- apply(for_grid, 2, .range_min)
  fit_max <- apply(for_grid, 2, .range_max)
  fit_range <- fit_max - fit_min
  fit_sd <- apply(for_grid, 2, stats::sd, na.rm = TRUE)

  # colMeans()/mean() of an entirely missing column is NaN; the endpoints are already
  # NA, and the range inherits it.
  fit_av[is.nan(fit_av)] <- NA

  # df is the same for every averaged solution (fixed m and n_factors), so its
  # dispersion is zero: sd and range of a constant are 0, while average/min/max
  # equal df itself.
  fit_indices <- data.frame(
    index = c(names(fit_av), "df"),
    average = c(fit_av, df),
    sd = c(fit_sd, 0),
    range = c(fit_range, 0),
    min = c(fit_min, df),
    max = c(fit_max, df),
    stringsAsFactors = FALSE
  )

  if (isTRUE(extract_phi)) {
    phi_min <- apply(phi, 1:2, .range_min)
    phi_max <- apply(phi, 1:2, .range_max)
    phi_range <- phi_max - phi_min
    phi_sd <- apply(phi, 1:2, stats::sd, na.rm = TRUE)
    # All five summaries are factor x factor, so they take the same dimnames.
    phi_list <- lapply(
      list(average = phi_av, sd = phi_sd, min = phi_min, max = phi_max,
           range = phi_range),
      function(p) {
        dimnames(p) <- list(f_names, f_names)
        p
      })
  } else {
    phi_list <- NA
  }

  out <- list(
    h2 = list(
      average = h2_av,
      sd = h2_sd,
      min = h2_min,
      max = h2_max,
      range = h2_range
    ),
    loadings = list(
      average = L_av,
      sd = L_sd,
      min = L_min,
      max = L_max,
      range = L_range
    ),
    phi = phi_list,
    vars_accounted = list(
      average = vars_accounted_av,
      sd = vars_accounted_sd,
      min = vars_accounted_min,
      max = vars_accounted_max,
      range = vars_accounted_range
    ),
    ind_fac_corres = L_corres_av,
    fit_indices = fit_indices)

  return(out)
}


### reorder arrays according to factor congruence
.array_reorder <- function(vars_accounted, L, L_corres, phi, extract_phi) {

  if (dim(L)[3] > 1) {
  	L1 <- L[,, 1]
    for (efa_i in 2:dim(L)[3]) {

      # Match each later solution's factors to the first via the optimal
      # (linear-sum-assignment) congruence alignment, which guarantees a true
      # permutation and applies sign flips consistently to loadings and Phi.
      aligned <- .align_solution(
        L_target = L1, L = L[,, efa_i],
        Phi = if (isTRUE(extract_phi)) phi[,, efa_i] else NULL)

      factor_order <- aligned$factor_order

      # The correspondence indicators and variances are sign-invariant, so they
      # only need the same column reordering.
      L[,, efa_i] <- aligned$loadings
      L_corres[,, efa_i] <- L_corres[,, efa_i][, factor_order]
      vars_accounted[,, efa_i] <- vars_accounted[,, efa_i][, factor_order]

      if (isTRUE(extract_phi)) {
        phi[,, efa_i] <- aligned$Phi
      }

    }
  }


  return(list(L=L, L_corres = L_corres, phi = phi, vars_accounted = vars_accounted))

}

### create the grid rows of one kind of rotation (all oblique or all orthogonal) in efa_average()
# `base` holds the estimation settings. A setting that a rotation does not read is NA. Thus, two
# types that differ only in this setting give the same row. Promax, simplimax and
# varimax each get a block; the other rotations share the block `rest_name`. The block names
# prefix the row names.
.rot_grid <- function(base, rotation, rest_name, k_promax, normalize, P_type, precision,
                      varimax_type, k_simplimax) {

  block <- function(rot, k_promax = NA, P_type = NA, varimax_type = NA, k_simplimax = NA) {
    do.call(expand.grid, c(base, list(rotation = rot, k_promax = k_promax,
                                      normalize = normalize, P_type = P_type,
                                      precision = precision, varimax_type = varimax_type,
                                      k_simplimax = k_simplimax, stringsAsFactors = FALSE)))
  }

  g_list <- list()
  if ("promax" %in% rotation) {
    g_list[["prmx"]] <- block("promax", k_promax = k_promax, P_type = P_type,
                              varimax_type = varimax_type)
  }
  if ("simplimax" %in% rotation) {
    g_list[["smplmx"]] <- block("simplimax", k_simplimax = k_simplimax)
  }
  if ("varimax" %in% rotation) {
    g_list[["vrmx"]] <- block("varimax", varimax_type = varimax_type)
  }
  rest <- rotation[!(rotation %in% c("promax", "simplimax", "varimax"))]
  if (length(rest) > 0) g_list[[rest_name]] <- block(rest)

  do.call(rbind, g_list)
}

# Grid of one estimator and type for the requested rotations. "oblique" and "orthogonal" select
# all rotations of that kind except the bifactor rotation, whose general factor gives a
# different factor structure. The list names prefix the row names of the grid.
.type_grid <- function(estimator, init_comm, criterion, criterion_type,
                       abs_eigen, max_iter, start_method, rotation, k_promax, normalize,
                       P_type, precision, varimax_type, k_simplimax) {

  shorthand <- intersect(c("none", "oblique", "orthogonal"), rotation)
  if (length(shorthand) > 0 && length(rotation) > 1) {
    cli::cli_abort(
      c("{.code rotation = \"{shorthand[1]}\"} cannot be combined with other rotations.",
        "i" = "Can only average EFAs with rotations of the same type: {.val none}, {.val orthogonal}, or {.val oblique}."),
      class = "efa_rotation_length"
    )
  }
  if (any(rotation %in% .oblq_rotations) && any(rotation %in% .orth_rotations)) {
    cli::cli_abort(
      c("{.arg rotation} mixes oblique and orthogonal rotations, but only rotations of the same kind can be averaged.",
        "*" = "Oblique rotations: {.val {(.oblq_rotations)}}.",
        "*" = "Orthogonal rotations: {.val {(.orth_rotations)}}."),
      class = "efa_rotation_mismatch"
    )
  }

  base <- list(estimator = estimator, init_comm = init_comm, criterion = criterion,
               criterion_type = criterion_type, abs_eigen = abs_eigen, max_iter = max_iter,
               start_method = start_method)
  rot <- function(rotation, rest_name) {
    .rot_grid(base, rotation = rotation, rest_name = rest_name, k_promax = k_promax,
              normalize = normalize, P_type = P_type, precision = precision,
              varimax_type = varimax_type, k_simplimax = k_simplimax)
  }

  t_grid_list <- list()
  if ("none" %in% rotation) {
    t_grid_list[["nn"]] <- do.call(expand.grid, c(base, list(
      rotation = "none", k_promax = NA, normalize = NA, P_type = NA, precision = NA,
      varimax_type = NA, k_simplimax = NA, stringsAsFactors = FALSE)))
  } else if ("oblique" %in% rotation) {
    t_grid_list[["blq"]] <- rot(setdiff(.oblq_rotations, "bifactorQ"), "oblq")
  } else if ("orthogonal" %in% rotation) {
    t_grid_list[["rth"]] <- rot(setdiff(.orth_rotations, "bifactorT"), "orth")
  } else if (all(rotation %in% .oblq_rotations)) {
    t_grid_list[["blq2"]] <- rot(rotation, "oblq")
  } else {
    t_grid_list[["rth2"]] <- rot(rotation, "orth")
  }

  do.call(rbind, t_grid_list)
}

### assemble the full implementation grid for efa_average()
# Stack the grids of each estimator and type into one grid of efa_fit() settings. The named
# types take their settings from `.efa_presets` (through .resolve_settings(), as efa_fit()
# does); type "none" takes the user arguments. Each estimator keeps only the settings it uses;
# the others are NA, so that a model that two types share is fitted once. The fixed order of
# estimators and types keeps the row order and names stable.
.build_avg_grid <- function(estimator, type, rotation, init_comm, criterion,
                            criterion_type, abs_eigen, max_iter, start_method,
                            k_promax, normalize, P_type, precision, varimax_type,
                            k_simplimax) {

  estimator_tag <- c(PAF = "pf", ML = "ml", ULS = "ls")
  type_tag   <- c(EFAtools = "ftls", psych = "psch", SPSS = "spss", none = "nn")

  # The estimation settings of each estimator. `max_iter` is a PAF setting: the iteration
  # limit is part of what makes the PAF implementations different.
  estimator_args <- function(m, from_user, paf = NULL) {
    switch(m,
      PAF = if (from_user) {
        list(init_comm = init_comm, criterion = criterion,
             criterion_type = criterion_type, abs_eigen = abs_eigen,
             max_iter = max_iter, start_method = NA)
      } else {
        list(init_comm = paf$init_comm, criterion = paf$criterion,
             criterion_type = paf$criterion_type,
             abs_eigen = paf$abs_eigen, max_iter = paf$max_iter,
             start_method = NA)
      },
      ML  = list(init_comm = NA, criterion = NA, criterion_type = NA,
                 abs_eigen = NA, max_iter = NA,
                 start_method = if (from_user) start_method else "psych"),
      ULS = list(init_comm = NA, criterion = NA, criterion_type = NA,
                 abs_eigen = NA, max_iter = NA, start_method = NA))
  }

  grid_list <- list()

  for (m in c("PAF", "ML", "ULS")) {
    if (!(m %in% estimator)) next

    for (t in c("EFAtools", "psych", "SPSS", "none")) {
      if (!(t %in% type)) next

      if (t == "none") {
        ma   <- estimator_args(m, from_user = TRUE)
        rest <- list(k_promax = k_promax, normalize = normalize, P_type = P_type,
                     precision = precision, varimax_type = varimax_type)
      } else {
        # `precision` is not a preset, so a named type keeps the efa_fit() default.
        paf <- .resolve_settings(
          type = t,
          user = list(init_comm = NA, criterion = NA, criterion_type = NA,
                      max_iter = NA, abs_eigen = NA),
          preset = .efa_presets$PAF)
        pro <- .resolve_settings(
          type = t,
          user = list(normalize = NA, P_type = NA, order_type = NA,
                      varimax_type = NA, k = NA),
          preset = .efa_presets$PROMAX)
        ma   <- estimator_args(m, from_user = FALSE, paf = paf)
        rest <- list(k_promax = pro$k, normalize = pro$normalize,
                     P_type = pro$P_type, precision = 1e-5,
                     varimax_type = pro$varimax_type)
      }

      g <- .type_grid(
        estimator = m, init_comm = ma$init_comm, criterion = ma$criterion,
        criterion_type = ma$criterion_type, abs_eigen = ma$abs_eigen,
        max_iter = ma$max_iter, start_method = ma$start_method, rotation = rotation,
        k_promax = rest$k_promax, normalize = rest$normalize,
        P_type = rest$P_type, precision = rest$precision,
        varimax_type = rest$varimax_type, k_simplimax = k_simplimax)
      if (t != "none") {
        # The criterion rotations take the normalization of their own preset, which can differ
        # from the varimax/promax value (psych).
        crit <- !(g$rotation %in% c("none", "varimax", "promax"))
        fam <- ifelse(g$rotation[crit] %in% .oblq_rotations, "ROTATE_OBLQ", "ROTATE_ORTH")
        g$normalize[crit] <- vapply(fam, function(f) .efa_presets[[f]][[t]]$normalize,
                                    logical(1), USE.NAMES = FALSE)
      }
      grid_list[[paste0(type_tag[[t]], "_", estimator_tag[[m]])]] <- g
    }
  }

  unique(do.call(rbind, grid_list))
}
