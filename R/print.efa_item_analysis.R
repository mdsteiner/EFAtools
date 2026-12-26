#' Print, format, and summarize an item analysis
#'
#' `print()` shows the reliability, the model fit, and the item table of each scale (see
#' [efa_item_analysis()]). `summary()` adds the chi-square test, the largest residual
#' correlation, the standardized alpha, and for each item the number of values and the share
#' of missing values. `format()` returns the same lines as a character vector.
#'
#' @param x An `efa_item_analysis` object (a `summary.efa_item_analysis` object for the
#'   methods of the summary).
#' @param object An object of class `efa_item_analysis`.
#' @param digits Integer. The number of decimal places. Default is 2. Omega, alpha, and their
#'   values if an item is deleted get one more decimal place, so that small differences show.
#' @param ... Not used; for consistency with the generic.
#'
#' @returns `print()` returns its argument `x` invisibly. `format()` returns a character
#'   vector with the report lines. `summary()` returns an object of class
#'   `summary.efa_item_analysis`, which prints the full report.
#'
#' @family reliability coefficients
#'
#' @export
#' @method print efa_item_analysis
#'
#' @examples
#' set.seed(1)
#' f <- rnorm(200)
#' items <- sapply(c(.8, .7, .6, .5), function(l) round(3 + l * f + rnorm(200, sd = .7)))
#' colnames(items) <- paste0("i", 1:4)
#' ia <- efa_item_analysis(items)
#' ia
#' summary(ia)
#'
print.efa_item_analysis <- function(x, digits = 2, ...) {
  cat(format(x, digits = digits, ...), sep = "\n")
  invisible(x)
}

#' @rdname print.efa_item_analysis
#' @export
#' @method format efa_item_analysis
format.efa_item_analysis <- function(x, digits = 2, ...) {
  .local_fixed_notation()
  .ia_format(x, digits = digits, full = FALSE)
}

#' @rdname print.efa_item_analysis
#' @export
#' @method summary efa_item_analysis
summary.efa_item_analysis <- function(object, ...) {
  .local_fixed_notation()
  structure(list(object = object), class = "summary.efa_item_analysis")
}

#' @rdname print.efa_item_analysis
#' @export
#' @method print summary.efa_item_analysis
print.summary.efa_item_analysis <- function(x, digits = 2, ...) {
  cat(format(x, digits = digits, ...), sep = "\n")
  invisible(x)
}

#' @rdname print.efa_item_analysis
#' @export
#' @method format summary.efa_item_analysis
format.summary.efa_item_analysis <- function(x, digits = 2, ...) {
  .local_fixed_notation()
  .ia_format(x$object, digits = digits, full = TRUE)
}


# The report lines of an item analysis: brief for print(), full for summary().
.ia_format <- function(x, digits = 2, full = FALSE) {
  num <- function(v) .efa_num(v, digits = digits, pad = FALSE, na = "")
  # Omega and alpha are compared with their values if an item is deleted: one more decimal.
  num_rel <- function(v) .efa_num(v, digits = digits + 1L, pad = FALSE, na = "")
  # Text lines are wrapped to the console; table lines are not.
  wrap <- function(x) {
    unlist(lapply(x, function(l) if (nzchar(l)) strwrap(l, .efa_console_width()) else ""))
  }

  cli::cli_format_method({
    for (i in seq_len(nrow(x$scales))) {
      info <- x$scales[i, ]
      lab <- info$scale
      items <- x$items[x$items$scale == lab, , drop = FALSE]
      fit <- x$fit[[lab]]
      rel <- x$reliability[x$reliability$factor == lab, , drop = FALSE]
      coef <- stats::setNames(paste0(num_rel(rel$value),
                                     .rel_ci_text(rel$ci_lower, rel$ci_upper, digits + 1L)),
                              rel$coefficient)
      ci_label <- .rel_ci_label(rel, attr(x$reliability, "settings"))
      k <- info$n_items

      single <- nrow(x$scales) == 1L && lab == "scale"
      .print_efa_rule(if (single) "Item analysis" else paste0("Item analysis: ", lab))

      pct <- .ia_pct(range(items$missing))
      miss_text <- switch(
        info$missing,
        none = "No missing values.",
        fiml = paste0("Missing values: ", paste(unique(pct), collapse = " to "),
                      " per item, handled with FIML."),
        listwise = paste0("Missing values: ", paste(unique(pct), collapse = " to "),
                          " per item; only the complete cases are used.")
      )
      lines <- paste0(k, " items, N = ", info$n, ". ", miss_text)
      if (full && info$missing != "none") {
        lines <- c(lines, paste0("Cases with values on all items: ", info$n_complete, "."))
      }
      lines <- c(lines, .ia_model_lines(fit, k, digits, full))
      heywood <- if (!is.null(fit)) names(fit$heywood) %||% as.character(fit$heywood)
      if (length(heywood) > 0) {
        lines <- c(lines, paste0("Heywood case (", paste(heywood, collapse = ", "),
                                 "): a loading is at its bound, so omega and the item ",
                                 "statistics can be wrong."))
      }
      lines <- c(lines, "")

      rel_line <- paste0(if (!is.na(coef["omega_total"])) {
                           paste0("omega ", coef[["omega_total"]], ", ")
                         },
                         "alpha ", coef[["alpha"]])
      lines <- c(lines, if (is.null(ci_label)) {
        paste0("Reliability of the sum of raw scores: ", rel_line)
      } else {
        c(paste0("Reliability of the sum of raw scores, with ", ci_label, ":"), rel_line)
      })
      if (full) {
        lines <- c(lines, paste0("Alpha of the sum of standardized scores: ",
                                 num_rel(info$alpha_standardized)))
      }
      lines <- c(lines, "")

      # Columns without information for this scale are left out: missing values for complete
      # data, and the model-based columns for two items. print() gives the range of the
      # missing values in the header only, so that the table fits 80 columns.
      model_cols <- k >= 3L
      cells <- cbind(
        n = if (full) as.character(items$n),
        mean = .efa_num(items$mean, digits = digits, print_zero = TRUE, pad = FALSE),
        sd = .efa_num(items$sd, digits = digits, print_zero = TRUE, pad = FALSE),
        missing = if (full && info$missing != "none") .ia_pct(items$missing),
        loading = if (model_cols) num(items$loading),
        `item-rest` = num(items$item_rest),
        omega_del = if (model_cols) num_rel(items$omega_if_deleted),
        alpha_del = if (model_cols) num_rel(items$alpha_if_deleted),
        flag = if (any(items$opposite)) ifelse(items$opposite, "opposite", "")
      )
      headers <- colnames(cells)
      headers[headers == "flag"] <- ""
      lines <- c(wrap(lines), .efa_group_table(items$item, headers, cells))

      notes <- c(
        if (any(items$opposite)) {
          paste(if (k == 2L) {
            "opposite: the two items correlate negatively."
          } else {
            "opposite: the item correlates negatively with most other items."
          }, "Find the reverse-keyed items in the manual of the scale. Recode them: subtract",
          "each value from the sum of the lowest and the highest response option (for",
          "example, on a 1-to-5 scale, 1 becomes 5 and 2 becomes 4). Then run the analysis",
          "again.")
        },
        if (full) "item-rest: the correlation of the item with the sum of the other items.",
        if (k >= 3L) "omega_del, alpha_del: omega and alpha of the scale without the item."
      )
      if (length(notes) > 0) lines <- c(lines, "", wrap(notes))

      .efa_emit_lines(lines)
    }
  })
}

# Shares as whole percentages; a share that is not 0 or 1 never prints as "0%" or "100%".
.ia_pct <- function(p) {
  out <- sprintf("%.0f%%", 100 * p)
  out[out == "0%" & p > 0] <- "<1%"
  out[out == "100%" & p < 1] <- ">99%"
  out
}

# Whether the one-factor model `fit` of a scale fits poorly, by conventional limits (RMSEA:
# Browne & Cudeck, 1993; SRMR: Hu & Bentler, 1999). Used for a note only.
.one_factor_misfit <- function(fit) {
  isTRUE(fit$fit_indices$RMSEA > .10) || isTRUE(fit$fit_indices$SRMR > .08)
}

# The note on a poor fit; `labels` names the scales if a printout has more than one.
.one_factor_misfit_note <- function(labels = NULL) {
  paste0("The ", if (is.null(labels)) "model" else "one-factor model", " fits poorly",
         if (!is.null(labels)) paste0(" for ", .screen_and_list(labels)),
         ", so omega can be wrong. Check if the scale has more than one factor, for example ",
         "with efa_retain().")
}

# The model line(s) of one scale: the identification status, or the fit indices.
.ia_model_lines <- function(fit, k, digits, full) {
  if (k == 2L) {
    return("Two items: a one-factor model is not identified, so omega is not given.")
  }
  if (k == 3L) {
    return("One-factor model (ML): just identified, so its fit cannot be tested.")
  }
  fi <- fit$fit_indices
  num <- function(v) .efa_num(v, digits = digits, pad = FALSE)
  idx <- c(CFI = fi$CFI, RMSEA = fi$RMSEA, SRMR = fi$SRMR)
  idx <- idx[is.finite(idx)]
  out <- paste0("One-factor model (ML): ",
                paste(names(idx), vapply(idx, num, character(1)), collapse = ", "), ".")
  if (.one_factor_misfit(fit)) out <- c(out, .one_factor_misfit_note())
  if (!full) return(out)

  if (is.finite(fi$chi)) {
    p <- if (fi$p_chi < .001) "< .001" else paste0("= ", .efa_num(fi$p_chi, 3, pad = FALSE))
    out <- c(out, paste0("Chi-square = ", .efa_num(fi$chi, digits, print_zero = TRUE,
                                                     pad = FALSE),
                         ", df = ", fi$df, ", p ", p,
                         if (is.finite(fi$TLI)) paste0("; TLI ", num(fi$TLI)), "."))
  }
  res <- fit$residuals
  res[upper.tri(res, diag = TRUE)] <- NA
  top <- which(abs(res) == max(abs(res), na.rm = TRUE), arr.ind = TRUE)[1L, ]
  c(out, paste0("Largest residual correlation: ", num(res[top[1L], top[2L]]), " (",
                colnames(res)[top[2L]], ", ", rownames(res)[top[1L]], ")."))
}
