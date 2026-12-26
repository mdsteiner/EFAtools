#' Print and format a reliability object
#'
#' `print()` shows the reliability coefficients (omega total, hierarchical, and subscale,
#' alpha, and the H index) of each factor and the common-variance indices (ECV and PUC) of the
#' general factor, for one solution or for each group. The number of variables of each sum is
#' in parentheses. With `b_boot`, the confidence interval is next to its coefficient. The title
#' tells whether the coefficients describe the sum of the raw scores,
#' of the standardized scores, or of the latent responses. `format()` returns the same lines as
#' a character vector.
#'
#' @param x An object of class `efa_reliability`.
#' @param digits Integer. The number of decimal places the coefficients are
#'   rounded to. Default is 3.
#' @param ... Not used; for consistency with the generic.
#'
#' @returns `print()` returns its argument `x` invisibly. `format()` returns a
#'   character vector with the report lines.
#'
#' @family reliability coefficients
#'
#' @export
#' @method print efa_reliability
#'
#' @examples
#' efa_mod <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3,
#'                    estimator = "PAF", rotation = "promax")
#' rel <- efa_reliability(efa_mod)
#' rel
#'
#' # format() returns the same lines as a character vector:
#' writeLines(format(rel))
#'
print.efa_reliability <- function(x, digits = 3, ...) {
  cat(format(x, digits = digits, ...), sep = "\n")
  invisible(x)
}

#' @rdname print.efa_reliability
#' @export
#' @method format efa_reliability
format.efa_reliability <- function(x, digits = 3, ...) {
  .local_fixed_notation()

  reg <- .reliability_registry()
  groups <- unique(x$group)
  metric <- attr(x, "settings")$metric %||% ""
  rel_title <- switch(metric,
                      raw = "Reliability coefficients: sum of raw scores",
                      standardized = "Reliability coefficients: sum of standardized scores",
                      latent = "Reliability coefficients: sum of latent responses",
                      "Reliability coefficients")
  # A single ungrouped solution (group NA) prints without a group header.
  show_group <- !(length(groups) == 1L && is.na(groups))

  # The factor-by-coefficient matrix of one kind of coefficient. Rows are keyed on the level
  # and the factor, because a group factor can have the label of the whole-scale row.
  build_mat <- function(sub, kind_sel) {
    keep <- reg[reg$kind == kind_sel & reg$coefficient %in% sub$coefficient, ,
                drop = FALSE]
    if (nrow(keep) == 0L) return(NULL)
    sk <- sub[sub$coefficient %in% keep$coefficient, , drop = FALSE]
    key <- paste(sk$level, sk$factor, sep = "\r")
    rows <- unique(key)
    first <- match(rows, key)
    facs <- sk$factor[first]
    if (kind_sel == "reliability" && !is.null(sk$n_items)) {
      facs <- paste0(facs, " (", sk$n_items[first], ")")
    }
    # With intervals, the cells are text: the value and its interval.
    vals <- if (is.null(sk$ci_lower)) sk$value else {
      paste0(.efa_num(sk$value, digits, pad = FALSE),
             .rel_ci_text(sk$ci_lower, sk$ci_upper, digits))
    }
    mat <- matrix(if (is.character(vals)) "" else NA_real_, length(rows), nrow(keep),
                  dimnames = list(facs, keep$label))
    for (i in seq_len(nrow(keep))) {
      hit <- sk$coefficient == keep$coefficient[i]
      mat[match(key[hit], rows), keep$label[i]] <- vals[hit]
    }
    mat
  }

  cli::cli_format_method({

    for (grp in groups) {
      sub <- x[x$group %in% grp, , drop = FALSE]

      if (isTRUE(show_group)) {
        cli::cli_text("")
        cli::cli_text("Group {.emph {grp}}:")
      }

      # An undefined coefficient prints as a blank cell.
      rel <- build_mat(sub, "reliability")
      if (!is.null(rel)) {
        .print_efa_rule(rel_title)
        .efa_emit_lines(if (is.character(rel)) {
          .efa_group_table(rownames(rel), colnames(rel), rel)
        } else {
          .efa_corr_lines(rel, digits = digits, na = "")
        })
      }

      cv <- build_mat(sub, "common_variance")
      if (!is.null(cv)) {
        .print_efa_rule("Common-variance indices")
        .efa_emit_lines(.efa_corr_lines(cv, digits = digits, na = ""))
      }
    }

    omegas <- c(omega_total = "tot = omega total",
                omega_hierarchical = "hier = omega hierarchical (general factor)",
                omega_subscale = "sub = omega subscale (group factors)")
    has_rel <- any(x$coefficient %in% reg$coefficient[reg$kind == "reliability"])
    ci_label <- .rel_ci_label(x, attr(x, "settings"))
    legend <- c(omegas[names(omegas) %in% x$coefficient],
                if (!is.null(x$n_items) && has_rel) "(n) = number of variables",
                if (!is.null(ci_label)) paste("[ ] =", ci_label))
    if (length(legend) > 0L) {
      cli::cli_text("")
      cli::cli_text(paste0(paste(legend, collapse = ", "), "."))
    }
    # Raw data are scored with one one-factor model for each scale.
    misfit <- intersect(x$factor[x$coefficient == "omega_total"],
                        attr(x, "settings")$poor_fit)
    if (length(misfit) > 0L) {
      note <- .one_factor_misfit_note(if (length(unique(x$factor)) > 1L) misfit)
      cli::cli_text("")
      cli::cli_alert_warning("{note}", wrap = TRUE)
    }
    if (metric == "latent" && has_rel) {
      cli::cli_text("")
      cli::cli_text("These coefficients describe the continuous responses behind the ordinal answers. They are not the reliability of the sum of the item scores; for that, use {.fn efa_item_analysis} with the raw data.")
    }

  })
}

# The interval next to a coefficient (" [.780, .841]"); empty where there is none.
.rel_ci_text <- function(lower, upper, digits) {
  if (is.null(lower)) return("")
  num <- function(v) .efa_num(v, digits = digits, pad = FALSE)
  ifelse(is.na(lower), "", paste0(" [", num(lower), ", ", num(upper), "]"))
}

# The name of the intervals of the coefficient table `rel` in the printouts, for example "95%
# bootstrap intervals"; NULL if it has none. If some resamples were dropped, it also gives the
# smallest number that an interval uses.
.rel_ci_label <- function(rel, settings) {
  has_ci <- !is.na(rel$ci_lower)
  if (!any(has_ci)) return(NULL)
  used <- min(rel$valid_replicates[has_ci])
  paste0(if (!is.null(settings$ci)) paste0(format(100 * settings$ci, digits = 4), "% "),
         "bootstrap intervals",
         if (isTRUE(used < settings$b_boot)) {
           paste0(" (at least ", used, " of ", settings$b_boot, " resamples used)")
         })
}
