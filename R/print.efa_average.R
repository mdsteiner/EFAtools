#' Print and format an efa_average object
#'
#' `print()` shows a summary of an [efa_average()] result: the averaging method, the
#' varied settings, the number of averaged and excluded EFAs, the
#' indicator-to-factor correspondences, the loadings (and, for oblique solutions,
#' the factor intercorrelations), the variances accounted for, and the model fit.
#' `format()` returns the same lines as a character vector. The lines follow the
#' active console theme, so they are plain when colours are disabled.
#'
#' @param x An object of class `efa_average` (output from [efa_average()]).
#' @param stat character. The statistics to print: any combination of "average",
#' "sd", "range", "min", and "max". Default is "average" and "range".
#' @param plot logical. If TRUE, `print()` also draws the plot of the average,
#' minimum, and maximum loadings (for at most 10 factors). Default is FALSE. To get
#' the plot object, use [plot.efa_average()].
#' @param ...  Not used; for consistency with the generic.
#'
#' @returns `print()` returns its argument `x` invisibly. `format()` returns a
#'   character vector with the report lines.
#'
#' @export
#'
#' @method print efa_average
#'
#' @examples
#' \donttest{
#' EFA_aver <- efa_average(test_models$baseline$cormat, n_factors = 3, n_obs = 500)
#' EFA_aver
#'
#' # format() returns the same lines as a character vector:
#' writeLines(format(EFA_aver))
#' }
print.efa_average <- function(x, stat = c("average", "range"),
                              plot = FALSE, ...) {
  cat(format(x, stat = stat, ...), sep = "\n")

  # No plot when no solution was averaged: the loadings are all NA.
  if (isTRUE(plot) && !all(.avg_excluded(x$implementations_grid))) {

    if (ncol(x$loadings$average) <= 10) {

      print(plot(x))

    } else {

      obj_name <- deparse1(substitute(x))
      cli::cli_inform(c(
        "i" = "The factor solution contained more than 10 factors, no plot was generated.",
        "i" = "If you still want to create the plot, use {.code plot({obj_name})}."
      ))

    }

  }

  invisible(x)
}

#' @rdname print.efa_average
#' @export
#' @method format efa_average
format.efa_average <- function(x, stat = c("average", "range"), ...) {
  .local_fixed_notation()

  .assert_args(checkmate::assert_subset(stat, c("average", "sd", "range", "min", "max"),
                                        empty.ok = FALSE))

  settings <- x$settings
  N <- settings$N
  grid <- x$implementations_grid
  excluded <- .avg_excluded(grid)
  averaging <- settings$averaging

  # The settings that vary across the grid. The outcome columns of the grid are not in
  # `settings`, so the intersection keeps only the setting columns.
  varied <- grid[, intersect(names(grid), names(settings)), drop = FALSE]
  n_unique <- vapply(varied, function(z) length(unique(z[!is.na(z)])), integer(1))
  varied <- .knob_display_names(names(n_unique)[n_unique > 1])

  method <- if (averaging == "median") {
    "median"
  } else if (isTRUE(settings$trim > 0)) {
    paste0("mean (trim = ", settings$trim, ")")
  } else {
    "mean"
  }

  cli::cli_format_method({

    cli::cli_text("")
    cli::cli_text("Averaging method: {.strong {method}}. Varied settings: {.strong {varied}}.")
    .efa_emit_average_rates(grid, excluded)

    if (all(excluded)) {

      cli::cli_text("")
      cli::cli_alert_warning("No solution is left to average.")

    } else {

      fit <- x$fit_indices
      rownames(fit) <- fit$index

      .efa_section_rule("Indicator-to-Factor Correspondences")
      threshold <- settings$salience_threshold
      corres <- x$ind_fac_corres
      cli::cli_text("")
      if (all(corres == 0 | corres == 1)) {
        cli::cli_text("All averaged solutions have the same salient loadings (absolute value of at least {.strong {threshold}}).")
      } else {
        cli::cli_text("The proportion of solutions in which each loading is salient (absolute value of at least {.strong {threshold}}).")
        cli::cli_text("")
        .efa_emit_lines(format(
          structure(corres, class = c("efa_loadings", "LOADINGS")),
          cutoff = 1e-4, digits = 2))
      }

      # Loadings
      .efa_section_rule("Loadings")
      .print_average(x, what = "loadings", stat = stat, averaging = averaging)

      # Factor intercorrelations for oblique solutions
      if (!all(is.na(x$Phi))) {
        .efa_section_rule("Factor Intercorrelations from Oblique Solutions")
        .print_average(x, what = "Phi", stat = stat, averaging = averaging)
      }

      # Variances accounted for
      .efa_section_rule("Variances Accounted for")
      .print_average(x, what = "vars_accounted", stat = stat, averaging = averaging)

      # Model fit
      if (fit["df", "average"] == 0) {
        cli::cli_text("")
        cli::cli_alert_warning("The model is just identified (df = 0). Goodness of fit indices may not be interpretable.",
                               wrap = TRUE)
      }

      .efa_section_rule("Model Fit")
      cli::cli_text("")
      cli::cli_text("Each value is the {averaging} of the fit indices of the solutions, not the fit of the averaged loadings.")

      # A solution can have the residual-based indices without a chi-square (e.g., when its
      # model-implied correlation matrix is not positive definite).
      n_avg <- sum(!excluded)
      n_chisq <- sum(!is.na(grid$chisq))
      chisq_based <- !is.na(N) && n_chisq > 0
      if (!chisq_based && !is.na(N) && !.has_nt_chisq(settings$cor_method)) {
        cli::cli_text(.fit_unavailable_text("no_nt_chisq"))
      } else if (!is.na(N) && n_chisq < n_avg) {
        cli::cli_text("The chi-square-based indices are available for {n_chisq} of the {n_avg} averaged solutions.")
      }
      cli::cli_text("")
      cli::cli_verbatim(paste0("       ", if (averaging == "mean") "M" else "Md",
                               " (SD) [Min; Max]"))

      if (!chisq_based) {

        lines <- .gof_lines(fit, ind = c("caf", "rmsr", "srmr"),
                            ind_name = c("CAF:  ", "RMSR: ", "SRMR: "),
                            print_zero = c(FALSE, FALSE, FALSE),
                            digits = c(2, 2, 2))
        lines <- c(lines, paste0("df: ",
          .efa_num(fit["df", "average"], 0, print_zero = TRUE)))
        cli::cli_verbatim(lines)

      } else {

        chisq <- .gof_lines(fit, ind = "chisq", ind_name = "\U03C7\U00B2: ",
                            print_zero = TRUE, digits = 2)
        df_line <- paste0("df: ",
                          .efa_num(fit["df", "average"], 0, print_zero = TRUE))
        rest <- .gof_lines(fit,
          ind = c("p_chi", "cfi", "tli", "rmsea", "aic", "bic",
                  "ecvi", "caf", "rmsr", "srmr"),
          ind_name = c(.efa_style("p: ", "italic"), "CFI: ", "TLI: ",
                       "RMSEA: ", "AIC: ", "BIC: ", "ECVI: ", "CAF: ",
                       "RMSR: ", "SRMR: "),
          print_zero = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE,
                         TRUE, FALSE, FALSE, FALSE),
          digits = c(3, 2, 2, 2, 2, 2, 2, 2, 2, 2))
        cli::cli_verbatim(c(chisq, df_line, rest))

      }

    }
  })
}

# Emit the number of averaged and admissible EFAs and the reasons for the exclusions. Each
# excluded EFA has one reason, in the order error, estimation, Heywood case, rotation, so that
# the counts add up.
.efa_emit_average_rates <- function(grid, excluded = .avg_excluded(grid)) {

  n <- length(excluded)
  n_avg <- sum(!excluded)
  n_adm <- sum(grid$admissible[!excluded] %in% TRUE)

  err <- grid$errors %in% TRUE
  est <- !err & !(grid$converged %in% 0)
  hey <- !err & !est & grid$heywood %in% TRUE
  rot <- excluded & !err & !est & !hey

  count <- function(k, one, many) if (k > 0) paste(k, if (k == 1) one else many)
  reasons <- c(
    count(sum(err), "error", "errors"),
    count(sum(est), "estimation that did not converge", "estimations that did not converge"),
    count(sum(hey), "Heywood case", "Heywood cases"),
    count(sum(rot), "rotation that did not converge", "rotations that did not converge"))

  admissible <- "Admissible (at least two salient loadings on each factor): {.strong {n_adm}}."
  cli::cli_text("")
  if (n_avg == n) {
    cli::cli_text(paste("All {.strong {n}} EFAs were averaged.", admissible))
  } else if (n_avg > 0) {
    cli::cli_text(paste("Averaged EFAs: {.strong {n_avg}} of {n}.", admissible,
                        "Excluded: {reasons}."))
  } else {
    cli::cli_text("None of the {n} EFAs were averaged. Excluded: {reasons}.")
  }

  invisible(NULL)
}

# Emit a blank line and a double-ruled (==) header for a major efa_average section. The minor
# sections use the single rule of `.print_efa_rule()`.
.efa_section_rule <- function(title) {
  cli::cli_text("")
  cli::cli_verbatim(cli::rule(left = cli::style_bold(title), line = 2))
  invisible(NULL)
}

.print_average <- function(x, what, stat, averaging) {

  # Emit one statistic's table into the cli report: average/min/max loadings are
  # LOADINGS-classed (styled loading table), captured verbatim with their colour; everything
  # else (sd/range loadings, Phi, variances) is a plain "corr" matrix. Phi is symmetric, so
  # only its lower triangle shows.
  emit <- function(stat_key) {
    if (what == "loadings" && stat_key %in% c("average", "min", "max")) {
      .efa_emit_lines(format(x$loadings[[stat_key]]))
    } else if (what == "Phi") {
      .efa_emit_lines(.efa_corr_lines(x$Phi[[stat_key]], lower_only = TRUE))
    } else if (what == "loadings") {
      .efa_emit_lines(.efa_corr_lines(x$loadings[[stat_key]]))
    } else {
      .efa_emit_lines(.efa_corr_lines(x$vars_accounted[[stat_key]]))
    }
  }

  # Section title per statistic, in the order they are printed (which is fixed here, not
  # taken from the order of `stat`). The range is labelled with its definition, since the
  # cells are widths, not the [Min; Max] intervals the Model Fit block reports.
  titles <- c(average = if (averaging == "mean") "Mean" else "Median",
              sd = "Standard Deviation",
              range = "Range (max \u2212 min)",
              min = "Minimum",
              max = "Maximum")

  for (stat_key in intersect(names(titles), stat)) {
    .print_efa_rule(titles[[stat_key]])
    emit(stat_key)
  }

  invisible(NULL)
}

# Build the "M (SD) [Min; Max]" report line for each averaged fit index. `.efa_num` drops the
# leading zero of values in (-1, 1) when print_zero is FALSE (and keeps it otherwise) and
# preserves the sign, so it already produces the stripped/unstripped form each index needs.
# The integer-valued indices (print_zero = TRUE, e.g. AIC/BIC) are left-padded to align the
# bracketed range; the decimal-only ones are not.
.gof_lines <- function(fit, ind, ind_name, print_zero, digits) {
  fmt <- function(stat, i) {
    .efa_num(fit[ind[i], stat], digits = digits[i],
             print_zero = print_zero[i], pad = print_zero[i])
  }

  vapply(seq_along(ind), function(i) {
    paste0(ind_name[i], fmt("average", i), " (", fmt("sd", i), ") [",
           fmt("min", i), "; ", fmt("max", i), "]")
  }, character(1L))
}
