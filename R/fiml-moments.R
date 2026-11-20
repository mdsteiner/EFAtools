# Stage-1 of two-stage / full-information maximum likelihood (FIML) correlation estimation:
# from raw data with missing values, EM-estimate the saturated multivariate-normal mean and
# covariance assuming multivariate normality and ignorable (MAR) missingness, plus the
# saturated observed-data log-likelihood that the fit-index and standard-error paths reuse.
# Two-stage EFA with missing data: Yuan, Marshall & Bentler (2002, Psychometrika 67:95-121).
# MAR/ignorability: Little & Rubin (2002). EM reference implementation: lavaan's
# lav_mvn_mi_h1_est_moments() / lav_mvnorm_missing_*().
#
# The asymptotic covariance of the saturated estimates (the meat for corrected two-stage
# standard errors) is the inverse observed information of the saturated log-likelihood. Under
# FIML the observed -- not the expected -- information is used: the expected information would
# have to be averaged over the random missingness distribution and is inconsistent under MAR
# (Yuan & Bentler, 2000; Savalei & Bentler, 2009, SEM). lavaan/Mplus make the same choice.

# Group row indices by missingness pattern (unique sets of observed columns); returns, per
# pattern, the observed/missing column indices and the rows that share it, so the EM and the
# log-likelihood can accumulate per pattern rather than per case.
.fiml_patterns <- function(obs) {
  # One key per row via a vectorised column-wise paste of the 0/1 mask (avoids a per-row
  # apply() and stays exact for any number of variables).
  keys <- do.call(paste0, asplit(matrix(as.integer(obs), nrow(obs)), 2L))
  lapply(split(seq_len(nrow(obs)), keys), function(rows) {
    pat <- obs[rows[1L], ]
    list(rows = rows, o = which(pat), m = which(!pat), freq = length(rows))
  })
}

# Positive-definiteness test for a covariance matrix, made on its correlation scale so that the
# result does not depend on the units of the variables. The eigenvalue floor is the one that
# .screen_cor() applies to a correlation matrix.
.fiml_is_posdef <- function(sigma) {
  d <- diag(sigma)
  if (!all(is.finite(sigma)) || !all(d > 0)) return(FALSE)
  ev <- eigen(sigma / tcrossprod(sqrt(d)), symmetric = TRUE, only.values = TRUE)$values
  min(ev) >= .Machine$double.eps
}

# EM estimate of the saturated MVN mean and covariance from raw data with missing values
# (the FIML / two-stage Stage-1 engine; Yuan, Marshall & Bentler, 2002).
.fiml_em_moments <- function(data, max_iter = 500L, tol = 1e-5) {

  if (length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1 ||
      max_iter != as.integer(max_iter)) {
    cli::cli_abort("{.arg max_iter} must be a single positive integer.",
                   class = "efa_fiml_bad_max_iter")
  }

  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    cli::cli_abort("{.arg tol} must be a single positive number.",
                   class = "efa_fiml_bad_tol")
  }

  Y <- as.matrix(data)
  if (!is.numeric(Y)) {
    cli::cli_abort(
      c("{.arg data} must be numeric to estimate FIML moments.",
        "x" = "You supplied {.obj_type_friendly {data}}."),
      class = "efa_fiml_not_numeric"
    )
  }

  p <- ncol(Y)
  nms <- colnames(Y)
  if (is.null(nms)) nms <- paste0("V", seq_len(p))

  obs <- !is.na(Y)

  # Fully-missing rows carry no information for the saturated moments; drop them so n counts
  # the cases actually used.
  keep <- rowSums(obs) > 0L
  Y <- Y[keep, , drop = FALSE]
  obs <- obs[keep, , drop = FALSE]
  n <- nrow(Y)

  # Coverage: diagonal = observed cases per variable, off-diagonal = jointly-observed cases
  # per pair. A variable or a pair with zero coverage cannot be estimated.
  coverage <- crossprod(obs)
  if (any(diag(coverage) == 0)) {
    empty <- nms[diag(coverage) == 0]
    n_empty <- length(empty)
    cli::cli_abort(
      c("Every variable must have at least one observed value.",
        "x" = "{n_empty} variable{?s} ({.val {empty}}) {?has/have} no observed values."),
      class = "efa_fiml_no_observed"
    )
  }
  zero_pairs <- which(coverage == 0 & upper.tri(coverage), arr.ind = TRUE)
  if (nrow(zero_pairs) > 0L) {
    pair <- paste(nms[zero_pairs[1L, 1L]], nms[zero_pairs[1L, 2L]], sep = " & ")
    cli::cli_abort(
      c("Every variable pair must have at least one jointly observed case.",
        "x" = "Variables {.val {pair}} are never observed together (zero coverage)."),
      class = "efa_fiml_zero_coverage"
    )
  }

  # Centre the data at the available-case means. Large means then do not cause a loss of
  # precision in the M-step (T2 / n - mu mu').
  ctr <- colMeans(Y, na.rm = TRUE)
  Y <- sweep(Y, 2L, ctr)

  patterns <- .fiml_patterns(obs)
  n_patterns <- length(patterns)

  # Init: mu = 0 (the centred available-case means); sigma from the complete cases when there
  # are enough of them and their covariance is well-conditioned, else a diagonal of column
  # variances (floored to stay positive definite). A near-singular complete-case covariance would seed
  # the EM with an ill-conditioned start, so it is rejected by an rcond threshold rather than
  # by chol() alone (which accepts a tiny positive pivot). The threshold applies to the
  # correlation scale, so variables in different units do not cause a rejection.
  mu <- numeric(p)
  cc <- stats::complete.cases(Y)
  sigma <- NULL
  if (sum(cc) > p) {
    s_cc <- stats::cov(Y[cc, , drop = FALSE])
    if (!inherits(try(chol(s_cc), silent = TRUE), "try-error") &&
        rcond(stats::cov2cor(s_cc)) > .Machine$double.eps) {
      sigma <- s_cc
    }
  }
  if (is.null(sigma)) {
    v <- apply(Y, 2L, stats::var, na.rm = TRUE)
    v[!is.finite(v) | v <= 0] <- 1
    sigma <- diag(v, nrow = p)
  }

  # Convergence is judged on the standardised moments (the centred means divided by the sd, the
  # log-variances, and the off-diagonal correlations), so the criterion does not depend on the
  # units or the location of the variables; an absolute tolerance on the raw moments would
  # stop early on small-variance data and over-iterate on large-variance data. lavaan's
  # lav_mvnorm_missing_* uses a likelihood-based criterion for the same scale-invariance.
  lt_off <- lower.tri(sigma)
  std_par <- function(mu, sigma) {
    v <- diag(sigma)
    s <- sqrt(v)
    c(mu / s, log(v), (sigma / tcrossprod(s))[lt_off])
  }
  par_old <- std_par(mu, sigma)

  converged <- FALSE
  for (iter in seq_len(max_iter)) {

    # E-step accumulators: T1 = sum of completed rows, T2 = sum of their outer products.
    T1 <- numeric(p)
    T2 <- matrix(0, p, p)

    for (pat in patterns) {
      o <- pat$o
      m <- pat$m
      Yo <- Y[pat$rows, o, drop = FALSE]

      if (length(m) == 0L) {
        # Complete pattern: the observed block contributes directly.
        T1[o] <- T1[o] + colSums(Yo)
        T2[o, o] <- T2[o, o] + crossprod(Yo)
        next
      }

      # Solve each pattern's Sigma_oo directly (lavaan instead inverts the full Sigma once and
      # downdates each pattern from it).
      Soo_inv <- chol2inv(chol(sigma[o, o, drop = FALSE]))
      B <- sigma[m, o, drop = FALSE] %*% Soo_inv          # conditional-regression block

      # Complete each row: observed entries as-is, missing entries -> conditional means
      # yhat_m = mu_m + B (y_o - mu_o).
      Yc <- matrix(0, length(pat$rows), p)
      Yc[, o] <- Yo
      Yc[, m] <- sweep(sweep(Yo, 2L, mu[o], "-") %*% t(B), 2L, mu[m], "+")

      T1 <- T1 + colSums(Yc)
      T2 <- T2 + crossprod(Yc)

      # Conditional-covariance correction for the missing x missing block, added once per case
      # (constant within the pattern). Omitting it biases sigma downward.
      corr <- sigma[m, m, drop = FALSE] - B %*% sigma[o, m, drop = FALSE]
      T2[m, m] <- T2[m, m] + pat$freq * corr
    }

    # M-step.
    mu <- T1 / n
    sigma <- T2 / n - tcrossprod(mu)
    sigma <- (sigma + t(sigma)) / 2                       # symmetrise away round-off

    # A loss of positive-definiteness means the completed-data covariance has lost rank. That
    # has two quite different causes and the message must name both: a (near-)constant or
    # collinear variable, and simply too few informative cases for p variables -- the latter is
    # what n <= p produces, where a user sent to inspect the variables would inspect the wrong
    # thing. The concrete counts are added only when the sample is that small, so the extra
    # bullet never appears where it would be a red herring.
    if (inherits(try(chol(sigma), silent = TRUE), "try-error")) {
      cli::cli_abort(
        c("The FIML covariance estimate stopped being positive definite during the EM iteration.",
          "i" = "The completed-data covariance lost rank: a variable may be (near-)constant or
                 collinear, or the observed cases may carry too little information to estimate
                 {p} variance{?s} and their covariances.",
          if (n <= p) {
            c("x" = "Only {n} case{?s} carr{?ies/y} an observed value, for {p} variable{?s}.")
          }),
        class = "efa_fiml_not_posdef"
      )
    }

    par_new <- std_par(mu, sigma)
    if (max(abs(par_new - par_old)) < tol) {
      converged <- TRUE
      break
    }
    par_old <- par_new
  }

  if (!converged) {
    # Every remedy named here has to be reachable from every entry point that estimates FIML
    # correlations, not only from the ones that take an `estimate_control()`: this warning is
    # raised during correlation preparation, which `efa_average()` also runs and which exposes no
    # control object. So the remedy that always applies is stated first and unconditionally, and
    # the knobs are named together with where they can be supplied.
    cli::cli_warn(
      c("FIML EM did not converge in {max_iter} iteration{?s}; the last iterate is returned and
         analysed in place of the FIML estimate.",
        "i" = "The EM converges linearly and needs more iterations the larger the fraction of
               missing information, so analysing fewer variables, or ones with less missingness,
               helps wherever the FIML correlation is estimated.",
        "i" = "Where an {.fn estimate_control} can be supplied -- {.fn efa_fit}, and the functions
               that forward one to it -- raise {.arg fiml_max_iter} or relax {.arg fiml_tol}
               there."),
      class = "efa_fiml_em_nonconvergence"
    )
  }

  dimnames(sigma) <- list(nms, nms)

  # The saturated log-likelihood; this call also re-validates positive-definiteness, so a
  # near-singular fixed point that slipped past the per-iteration chol() guard (chol accepts a
  # sub-eps eigenvalue) aborts here with efa_fiml_not_posdef rather than being returned. The
  # log-likelihood does not change under a shift, so it is computed on the centred data.
  logl <- .fiml_loglik(Y, mu, sigma, patterns = patterns)

  mu <- mu + ctr
  names(mu) <- nms

  list(mu = mu, sigma = sigma, logl = logl, n = n,
       n_patterns = n_patterns, iter = iter, converged = converged)
}

# Saturated (h1) observed-data multivariate-normal log-likelihood for data with missing
# values: the sum over cases of the observed-variable MVN log-density, grouped by missingness
# pattern. Reused by the FIML fit-index and standard-error paths.
.fiml_loglik <- function(data, mu, sigma, patterns = NULL) {

  # A non-positive-definite sigma has no valid MVN density; refuse with a classed error rather
  # than letting chol() raise a bare base error (this helper is reused with externally supplied
  # moments). A principal submatrix of a positive-definite matrix is itself positive definite,
  # so this single check covers Sigma_oo for every pattern.
  if (!.fiml_is_posdef(sigma)) {
    cli::cli_abort(
      c("The covariance matrix is not positive definite, so the FIML log-likelihood is undefined.",
        "i" = "A variable may be (near-)constant or collinear."),
      class = "efa_fiml_not_posdef"
    )
  }

  Y <- as.matrix(data)

  # The EM engine already grouped the rows it passes (over its fully-missing-row-filtered data),
  # so accept those patterns directly; otherwise group here so the helper stays self-contained
  # for external callers that pass raw, unfiltered data (fully-missing rows carry no density).
  if (is.null(patterns)) {
    obs <- !is.na(Y)
    keep <- rowSums(obs) > 0L
    Y <- Y[keep, , drop = FALSE]
    patterns <- .fiml_patterns(obs[keep, , drop = FALSE])
  }

  log2pi <- log(2 * pi)
  ll <- 0
  for (pat in patterns) {
    o <- pat$o
    Yo <- Y[pat$rows, o, drop = FALSE]
    ch <- chol(sigma[o, o, drop = FALSE])
    logdet <- 2 * sum(log(diag(ch)))                     # log|Sigma_oo|
    C <- sweep(Yo, 2L, mu[o], "-")
    quad <- rowSums((C %*% chol2inv(ch)) * C)            # (y_o - mu_o)' Sigma_oo^{-1} (.)
    ll <- ll + sum(-0.5 * (length(o) * log2pi + logdet + quad))
  }
  ll
}

# Analytic gradient (score) of the saturated observed-data log-likelihood with respect to
# theta = (mu, vech(sigma)), accumulated per missingness pattern; vech is the column-major
# lower triangle including the diagonal (the .vech() convention). The covariance
# block is returned with respect to the distinct free parameters: an off-diagonal sigma_ij
# appears in both Sigma[i, j] and Sigma[j, i], so its derivative carries the factor 2 from the
# duplication-matrix chain rule. Differentiating this score gives the observed information.
.fiml_saturated_score <- function(data, mu, sigma, patterns = NULL) {

  # No valid score without a positive-definite covariance (mirrors .fiml_loglik() /
  # .fiml_saturated_acov(); a principal submatrix of a positive-definite matrix is positive
  # definite, so every pattern's Sigma_oo is then safe to factor below).
  if (!.fiml_is_posdef(sigma)) {
    cli::cli_abort(
      c("The covariance matrix is not positive definite, so the FIML score is undefined.",
        "i" = "A variable may be (near-)constant or collinear."),
      class = "efa_fiml_not_posdef"
    )
  }

  Y <- as.matrix(data)
  p <- ncol(Y)

  # The EM passes its (fully-missing-row-filtered) patterns; otherwise group here, matching
  # .fiml_loglik() so an external caller can pass raw, unfiltered data.
  if (is.null(patterns)) {
    obs <- !is.na(Y)
    keep <- rowSums(obs) > 0L
    Y <- Y[keep, , drop = FALSE]
    patterns <- .fiml_patterns(obs[keep, , drop = FALSE])
  }

  mu_grad <- numeric(p)
  Gfull <- matrix(0, p, p)                                # symmetric-matrix gradient w.r.t. Sigma

  for (pat in patterns) {
    o <- pat$o
    C <- sweep(Y[pat$rows, o, drop = FALSE], 2L, mu[o], "-")
    Soo_inv <- chol2inv(chol(sigma[o, o, drop = FALSE]))
    S1 <- colSums(C)                                      # sum of (y_o - mu_o)
    S2 <- crossprod(C)                                    # sum of (y_o - mu_o)(y_o - mu_o)'

    mu_grad[o] <- mu_grad[o] + as.numeric(Soo_inv %*% S1)
    Gfull[o, o] <- Gfull[o, o] -
      0.5 * (pat$freq * Soo_inv - Soo_inv %*% S2 %*% Soo_inv)
  }

  # Map the symmetric matrix gradient to the distinct vech parameters: double the off-diagonals
  # (chain rule), leave the diagonal as is.
  Gpar <- 2 * Gfull
  diag(Gpar) <- diag(Gfull)
  c(mu_grad, .vech(Gpar))
}

# Observed information of the saturated observed-data log-likelihood at theta =
# (mu, vech(sigma)): the negative Hessian of .fiml_loglik(), whose gradient is
# .fiml_saturated_score(), in closed form and accumulated per missingness pattern.
#
# Write M for the pattern's inverse Sigma_oo^-1 padded back to p x p by the selection matrix
# that picks its observed columns, u = M sum_i (y_i - mu) and W = M (sum_i (y_i - mu)(y_i -
# mu)') M. Differentiating the score of a pattern with n_g cases gives the three blocks
#
#   mu    x mu    :  n_g M
#   sigma x mu    :  D' (u kron M)
#   sigma x sigma :  (1/2) D' [ W kron M + M kron W - n_g (M kron M) ] D
#
# with D the duplication matrix that maps vech(Sigma) to vec(Sigma) -- the same closed form
# lavaan accumulates in lav_mvnorm_missing_logl_hessian_samplestats(). Its derivation is the
# product rule applied to d(Sigma_oo^-1) = -Sigma_oo^-1 (d Sigma_oo) Sigma_oo^-1 (Magnus &
# Neudecker, 2019, Matrix Differential Calculus, 3rd ed., ch. 10). No Kronecker product is
# formed: every entry of the covariance block is a product of two entries of M and W, which
# the index vectors below read off directly, and only the pattern's own observed parameters
# are touched, since M and W vanish outside its observed block.
#
# Cost is one factorisation per missingness pattern, against the 1 + 2 * (p + p(p+1)/2) score
# evaluations -- and as many factorisations per pattern -- that a numerical Jacobian of the
# score needs; the difference is what makes a FIML bootstrap, which rebuilds this for every
# replicate, affordable at realistic p.
#
# `sigma` must be positive definite and `Y` and `patterns` must be the matrix and grouping
# .fiml_saturated_acov() has already prepared: it raises the classed efa_fiml_not_posdef
# before calling, so every pattern's Sigma_oo below is safe to factor and the check is not
# repeated per replicate.
.fiml_saturated_information <- function(Y, mu, sigma, patterns) {

  p <- ncol(Y)
  pstar <- p * (p + 1L) / 2L

  # Column-major lower-triangle position of each (row >= col) entry of vech(sigma).
  ij <- which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  vech_pos <- matrix(0L, p, p)
  vech_pos[ij] <- seq_len(pstar)

  info <- matrix(0, p + pstar, p + pstar)

  for (pat in patterns) {
    o <- pat$o
    k <- length(o)
    ng <- pat$freq

    A <- chol2inv(chol(sigma[o, o, drop = FALSE]))        # M on the observed block
    C <- sweep(Y[pat$rows, o, drop = FALSE], 2L, mu[o], "-")
    u <- as.numeric(A %*% colSums(C))
    W <- A %*% crossprod(C) %*% A
    P <- ng * A - W

    # The pattern's own vech pairs (local indices, row >= col) and where they sit in the
    # global vech(sigma).
    lij <- which(lower.tri(diag(k), diag = TRUE), arr.ind = TRUE)
    b <- lij[, 1L]
    cl <- lij[, 2L]
    off <- b != cl                                        # the duplicated parameters
    gi <- p + vech_pos[cbind(o[b], o[cl])]

    # Mean block.
    info[o, o] <- info[o, o] + ng * A

    # Mean-by-covariance block.
    X <- A[, b, drop = FALSE] * rep(u[cl], each = k)
    X[, off] <- X[, off] +
      A[, cl[off], drop = FALSE] * rep(u[b[off]], each = k)
    info[o, gi] <- info[o, gi] + X
    info[gi, o] <- info[gi, o] + t(X)

    # Covariance block. Each entry pairs the row parameter sigma_bc with the column
    # parameter sigma_de. A column for an off-diagonal parameter gains the term with d and e
    # exchanged, because that parameter sits in both Sigma[d, e] and Sigma[e, d]; a row for
    # one carries the matching factor two from the same chain rule.
    H <- 0.5 * (A[b, b, drop = FALSE] * P[cl, cl, drop = FALSE] -
                  W[b, b, drop = FALSE] * A[cl, cl, drop = FALSE])
    H[, off] <- H[, off] +
      0.5 * (A[b, cl[off], drop = FALSE] * P[cl, b[off], drop = FALSE] -
               W[b, cl[off], drop = FALSE] * A[cl, b[off], drop = FALSE])
    H[off, ] <- 2 * H[off, ]
    info[gi, gi] <- info[gi, gi] - H
  }

  # Symmetric by construction; the average removes the accumulated round-off.
  (info + t(info)) / 2
}

# Asymptotic covariance of the Stage-1 saturated FIML estimates: the inverse observed
# information (negative Hessian of the saturated log-likelihood) of theta = (mu, vech(sigma)),
# and its correlation-scale variant for the off-diagonal correlations of cov2cor(sigma). The
# information comes from .fiml_saturated_information(); the correlation variant standardises
# the covariance block by the delta method. Returns a list
# with `theta` (the full ACOV on the (mu, vech(sigma)) scale) and `cor` (the off-diagonal
# correlation ACOV in utils::combn(p, 2) order, the meat the corrected two-stage standard errors
# reuse, on the same scale and layout as the continuous ADF covariance .adf_gamma()).
.fiml_saturated_acov <- function(data, mu, sigma, patterns = NULL) {

  # No valid information without a positive-definite covariance (mirrors .fiml_loglik(); a
  # principal submatrix of a positive-definite matrix is positive definite, so every pattern's
  # Sigma_oo is then safe).
  if (!.fiml_is_posdef(sigma)) {
    cli::cli_abort(
      c("The covariance matrix is not positive definite, so the FIML information is undefined.",
        "i" = "A variable may be (near-)constant or collinear."),
      class = "efa_fiml_not_posdef"
    )
  }

  Y <- as.matrix(data)
  p <- ncol(Y)
  nms <- colnames(Y)
  if (is.null(nms)) nms <- names(mu)
  if (is.null(nms)) nms <- paste0("V", seq_len(p))

  # Group the rows once so the information accumulates over the same missingness patterns
  # (and the same fully-missing-row filtering) as the log-likelihood and the score.
  if (is.null(patterns)) {
    obs <- !is.na(Y)
    keep <- rowSums(obs) > 0L
    Y <- Y[keep, , drop = FALSE]
    patterns <- .fiml_patterns(obs[keep, , drop = FALSE])
  }

  pstar <- p * (p + 1L) / 2L

  # Index pairs (row >= col) of vech(sigma) in column-major order, shared below by the parameter
  # units, the theta labels, and the standardisation Jacobian.
  ij <- which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)

  # Compute the information on the standardised scale (data centred at mu, unit variances). In
  # raw units, its mean and covariance blocks scale as 1 / sd^2 and 1 / sd^4, so the singularity
  # test below would depend on the units of the variables. The change of units is linear in
  # theta. Thus each entry of the raw-unit ACOV is the standardised entry multiplied by the
  # product of the units of its two parameters.
  sds <- sqrt(diag(sigma))
  R <- sigma / tcrossprod(sds)
  info <- .fiml_saturated_information(sweep(sweep(Y, 2L, mu), 2L, sds, "/"), numeric(p), R,
                                      patterns = patterns)

  # A singular information signals genuine near-degeneracy (coverage is validated upstream in
  # .fiml_em_moments()); refuse with its own classed condition -- distinct from the non-positive-
  # definite-covariance abort above, which is a different failure -- rather than a bare solve()
  # error.
  ch <- try(chol(info), silent = TRUE)
  if (inherits(ch, "try-error") || rcond(info) < .Machine$double.eps) {
    cli::cli_abort(
      c("The FIML information matrix is singular, so the saturated asymptotic covariance is undefined.",
        "i" = "A variable or variable pair may be (near-)degenerate or have very low coverage."),
      class = "efa_fiml_singular_information"
    )
  }
  Omega_s <- chol2inv(ch)
  Omega_s <- (Omega_s + t(Omega_s)) / 2
  par_units <- c(sds, sds[ij[, 1L]] * sds[ij[, 2L]])
  Omega <- Omega_s * tcrossprod(par_units)

  # Label theta: means by variable name, vech(sigma) by "name_i-name_j" in the column-major
  # lower-triangle order (ij computed above).
  theta_lab <- c(nms, paste(nms[ij[, 1L]], nms[ij[, 2L]], sep = "-"))
  dimnames(Omega) <- list(theta_lab, theta_lab)

  # Correlation-scale variant. Take the vech(sigma) block of the standardised ACOV (the MARGINAL
  # covariance of the covariance estimates -- not the inverse of the information's sigma-block --
  # so the missingness-induced mean/covariance dependence is carried through), then standardise
  # it by the delta method to the off-diagonal correlations r_ij = sigma_ij / sqrt(sigma_ii
  # sigma_jj). Correlations do not depend on units, so the standardised scale gives the same result.
  sig_idx <- p + seq_len(pstar)
  Omega_sig <- Omega_s[sig_idx, sig_idx, drop = FALSE]

  # Standardisation Jacobian J = d r_ij / d vech(sigma) at unit variances: rows are the
  # off-diagonal pairs in utils::combn() order, columns the vech(sigma) positions. vech_pos maps an
  # element (row, col), row >= col, to its column-major vech index (ij computed above). The two
  # variance terms are the delta-method correction (the continuous analogue of .adf_gamma()'s
  # -1/2 r (w_i^2 + w_j^2)).
  vech_pos <- matrix(0L, p, p)
  vech_pos[ij] <- seq_len(pstar)
  pairs <- utils::combn(p, 2L)
  J <- matrix(0, ncol(pairs), pstar)
  for (t in seq_len(ncol(pairs))) {
    i <- pairs[1L, t]; j <- pairs[2L, t]                 # i < j
    J[t, vech_pos[j, i]] <- 1                            # d r / d sigma_ij  (lower-tri (j, i))
    J[t, vech_pos[i, i]] <- -0.5 * R[i, j]
    J[t, vech_pos[j, j]] <- -0.5 * R[i, j]
  }
  Omega_R <- J %*% Omega_sig %*% t(J)
  Omega_R <- (Omega_R + t(Omega_R)) / 2
  pair_lab <- .pair_labels(nms)
  dimnames(Omega_R) <- list(pair_lab, pair_lab)

  list(theta = Omega, cor = Omega_R)
}
