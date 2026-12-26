#' Print and format an efa_bartlett object
#'
#' `print()` reports the outcome of [efa_bartlett()]'s test of sphericity: a verdict
#' on whether the test was significant (and what that implies for the suitability
#' of the data for factor analysis), followed by the chi-square statistic, its
#' degrees of freedom, and the p-value. `format()` assembles the same report and
#' returns it as a character vector; `print()` is `cat(format(x), sep = "\n")`.
#'
#' @param x An object of class `efa_bartlett` (output from [efa_bartlett()]).
#' @param ... Not used; for consistency with the generic.
#'
#' @returns `print()` returns its argument `x` invisibly. `format()` returns a
#'   character vector with the report lines.
#'
#' @export
#'
#' @method print efa_bartlett
#'
#' @examples
#' bart <- efa_bartlett(test_models$baseline$cormat, n_obs = 500)
#' bart
#'
#' # format() returns the same lines as a character vector:
#' writeLines(format(bart))
#'
print.efa_bartlett <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

# The undefined-statistic verdict, shared by format.efa_bartlett() and format.efa_screen() so
# the two entry points cannot drift. Names the reason as well as the outcome: a non-positive
# small-sample multiplier is what leaves the statistic undefined, and the object carries no
# other clue. Wording shared with the warning raised when that NA is computed. `singular` marks
# the other reason, a singular Pearson matrix (.bartlett_pearson()).
.print_bartlett_no_result <- function(singular = FALSE) {
  mult_note <- if (isTRUE(singular)) {
    "The matrix of the Pearson correlations is singular."
  } else {
    .fit_unavailable_text("bartlett_mult")
  }
  cli::cli_alert_warning("Bartlett's test of sphericity did not render a result.",
                         wrap = TRUE)
  cli::cli_text("{mult_note}")
  invisible(NULL)
}

#' @rdname print.efa_bartlett
#' @export
#' @method format efa_bartlett
format.efa_bartlett <- function(x, ...) {
  .local_fixed_notation()
  pval <- x$p_value

  cli::cli_format_method({
    cli::cli_text("")

    if (!is.null(pval) && !is.na(pval)) {
      if (pval < .05) {
        significant <- cli::col_green(cli::style_bold("significant"))
        cli::cli_alert_success(
          "{.strong Bartlett's test of sphericity} was {significant} at an alpha level of .05.",
          wrap = TRUE
        )
        cli::cli_text("These data are probably suitable for factor analysis.")
      } else {
        not_significant <- cli::col_red(cli::style_bold("not significant"))
        cli::cli_alert_danger(
          "Bartlett's test of sphericity was {not_significant} at an alpha level of .05.",
          wrap = TRUE
        )
        cli::cli_text("These data are probably not suitable for factor analysis.")
      }
    } else {
      .print_bartlett_no_result(x$singular)
    }

    # The chi-square line is shown for every object, including the "no result" case above, so
    # render the statistic and p-value defensively when they are NA/NULL (.screen_p_str()
    # handles the p-value tail, shared with the screening report). It is a fixed-format
    # statistic line, emitted verbatim so cli never reflows it mid-token.
    chisq_str <- if (is.null(x$chisq) || is.na(x$chisq)) "NA" else
      .efa_num(x$chisq, digits = 2, print_zero = TRUE, pad = FALSE)
    p_str <- .screen_p_str(pval)

    cli::cli_text("")
    cli::cli_verbatim(paste0("\U03C7\U00B2(", x$df, ") = ", chisq_str, ", ",
                             cli::style_italic("p"), p_str))
    if (.is_poly_cor(x$settings$cor_method) &&
        identical(x$settings$cor_method_used, "pearson")) {
      cli::cli_text("")
      .print_bartlett_pearson()
    }
  })
}
