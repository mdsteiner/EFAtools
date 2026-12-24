#' Print and format a multigroup factor analysis
#'
#' `print()` shows an [efa_group()] result as a report in sections: a header with the
#' groups, the common number of factors, the estimator, the rotation, and the alignment;
#' the matched Tucker congruences per group pair (with bootstrap confidence intervals
#' when a bootstrap was run); a per-pair summary of the loading differences and the
#' largest flagged cells (first group minus second group); and, when `invariance = TRUE`,
#' the similarity verdicts.
#' `format()` returns the same report as a character vector; `print()` is
#' `cat(format(x), sep = "\n")`. The lines follow the active console theme, so they are
#' plain when colours are disabled. `print()` does not draw a plot; use [plot.efa_group()].
#'
#' @param x An object of class `efa_group` (output from [efa_group()]).
#' @param digits Integer. The number of decimal places the reported values are rounded to.
#'   Default is 3.
#' @param ... Not used; for consistency with the generic.
#'
#' @returns `print()` returns its argument `x` invisibly. `format()` returns a character
#'   vector with the report lines.
#'
#' @family factor analysis
#'
#' @export
#' @method print efa_group
#'
#' @examples
#' g <- rep(c("g1", "g2"), length.out = nrow(GRiPS_raw))
#' mg <- efa_group(GRiPS_raw, groups = g, n_factors = 1)
#' mg
#'
#' # format() returns the same lines as a character vector:
#' writeLines(format(mg))
#'
print.efa_group <- function(x, digits = 3, ...) {
  cat(format(x, digits = digits, ...), sep = "\n")
  invisible(x)
}

#' @rdname print.efa_group
#' @export
#' @method format efa_group
format.efa_group <- function(x, digits = 3, ...) {
  .local_fixed_notation()

  settings <- x$settings
  groups <- settings$groups
  m <- length(groups)
  k <- settings$n_factors
  # One row per group pair, in the order of $diffs / $flags / $invariance.
  pairs <- paste(x$diffs$group_1, "vs", x$diffs$group_2)
  fac_names <- dimnames(x$congruence$matched)[[3L]]
  n_boot <- x$congruence$n_boot
  boot <- !is.null(n_boot)
  num <- function(v) .efa_num(v, digits = digits, pad = FALSE)
  n_show <- 10L

  cli::cli_format_method({

    # -- Header ----------------------------------------------------------------
    cli::cli_rule(left = "{.strong Multigroup exploratory factor analysis}")
    cli::cli_text("")
    rot_txt <- if (is.null(settings$rotation) || identical(settings$rotation, "none")) {
      "unrotated"
    } else {
      paste0(settings$rotation, " rotation")
    }
    # Verbatim, so that group names are not read as cli/glue markup.
    .efa_group_verbatim(paste0(
      m, " groups (", paste(groups, collapse = ", "), ") \u00b7 ",
      k, if (k == 1L) " factor" else " factors", " \u00b7 ",
      settings$estimator, " extraction \u00b7 ", rot_txt))
    .efa_group_verbatim(if (identical(settings$alignment, "consensus")) {
      "Aligned to a symmetric consensus target."
    } else {
      paste0("Aligned to reference group ", settings$reference_group, ".")
    })
    .efa_group_verbatim(paste0(
      "N: ", paste0(names(settings$N), " = ",
                    format(settings$N, trim = TRUE), collapse = ", ")))

    # -- Factor congruence -----------------------------------------------------
    .print_efa_rule("Factor congruence")
    if (boot) {
      cli::cli_text("Tucker's congruence between the aligned group loadings (matched factors),
                     with {round(settings$ci * 100)}% bootstrap confidence intervals
                     ({n_boot} replicate{?s}):")
    } else {
      cli::cli_text("Tucker's congruence between the aligned group loadings (matched factors):")
    }
    cli::cli_text("")

    phi_cells <- matrix("", nrow = length(pairs), ncol = k)
    r <- 0L
    for (g in seq_len(m - 1L)) {
      for (h in (g + 1L):m) {
        r <- r + 1L
        phi_cells[r, ] <- num(x$congruence$matched[g, h, ])
        if (boot) {
          phi_cells[r, ] <- paste0(
            phi_cells[r, ], " [", num(x$congruence$matched_ci$lower[g, h, ]), ", ",
            num(x$congruence$matched_ci$upper[g, h, ]), "]")
        }
      }
    }
    .efa_emit_lines(.efa_group_table(pairs, fac_names, phi_cells))

    if (any(x$congruence$degenerate)) {
      cli::cli_text("")
      cli::cli_alert_info(
        "{.val NA}: a near-zero factor left the congruence undefined for that pair (see {.code $congruence$degenerate}).",
        wrap = TRUE)
    }
    if (boot && any(x$congruence$matched < x$congruence$matched_ci$lower, na.rm = TRUE)) {
      cli::cli_text("")
      cli::cli_alert_info(
        "An interval can lie above its estimate: the bootstrap congruences are lower than the estimate, and the interval corrects for this.",
        wrap = TRUE)
    }

    # -- Loading differences ---------------------------------------------------
    .print_efa_rule("Loading differences")
    cli::cli_text("Absolute loading differences by group pair:")
    cli::cli_text("")

    pk <- nrow(x$loadings[[1L]]) * k
    d <- x$diffs
    diff_cells <- cbind(num(d$mean_abs_diff), num(d$max_abs_diff), num(d$rmse),
                        paste0(d$n_flagged, "/", pk))
    .efa_emit_lines(.efa_group_table(pairs, c("mean", "max", "rmse", "flagged"),
                                     diff_cells))

    rule <- paste0("|\u0394| \u2265 ", .efa_group_delta_str(settings$delta))
    if (boot) {
      rule <- paste0(rule, " and Benjamini-Hochberg adjusted bootstrap p < ",
                     .efa_group_delta_str(1 - settings$ci))
    }
    fl <- x$flags[which(x$flags$flagged), , drop = FALSE]
    n_fl <- nrow(fl)
    cli::cli_text("")
    if (n_fl == 0L) {
      cli::cli_text("No cell is flagged ({rule}).")
    } else {
      fl <- fl[order(-fl$abs_diff), , drop = FALSE][seq_len(min(n_fl, n_show)), ,
                                                    drop = FALSE]
      if (n_fl > n_show) {
        cli::cli_text("Flagged cells ({rule}), the {n_show} largest of {n_fl}
                       (all in {.code $flags}):")
      } else {
        cli::cli_text("Flagged cells ({rule}):")
      }
      cli::cli_text("")
      .efa_emit_lines(.efa_group_table(
        paste(fl$group_1, "vs", fl$group_2), c("item", "factor", "diff"),
        cbind(fl$indicator, fl$factor, num(fl$diff))))
      cli::cli_text("")
      cli::cli_text("Differences: first group minus second group.")
      if (!boot) {
        cli::cli_text("The flags show only the size of a difference, not its sampling error. For a
                       test, use raw data and {.arg b_boot}.")
      }
    }

    # -- Factor similarity (only when requested) -------------------------------
    if (!is.null(x$invariance)) {
      .print_efa_rule("Factor similarity")
      cli::cli_text("Congruence bands (Lorenzo-Seva & ten Berge, 2006: \u2265 .95 equal, \u2265 .85 fair):")
      cli::cli_text("")

      # $invariance is in pair-major, factor-minor order, as `pairs` x `fac_names`.
      verdicts <- matrix(x$invariance$verdict, nrow = length(pairs), ncol = k,
                         byrow = TRUE, dimnames = list(pairs, fac_names))
      verdicts[is.na(verdicts)] <- "NA"
      .efa_emit_lines(.efa_group_table(
        pairs, fac_names, verdicts, style = .efa_group_verdict_style))

      # Tucker's congruence does not change when a factor's loadings are multiplied by a
      # constant. Say so when every factor is "equal" but some pair's mean absolute
      # difference reaches `delta` (with delta = 0 this says nothing).
      max_mad <- max(d$mean_abs_diff)
      if (settings$delta > 0 && !anyNA(x$invariance$verdict) &&
          all(x$invariance$verdict == "equal") && max_mad >= settings$delta) {
        # At least two decimals, so that the quoted difference does not print as "0".
        mad_str <- .efa_num(max_mad, digits = max(digits, 2L), pad = FALSE)
        cli::cli_text("")
        cli::cli_alert_info(
          "Every factor is graded {.val equal} while the aligned loadings differ by up to {mad_str} on average: Tucker's congruence does not change when a factor's loadings are multiplied by a constant, so read the verdicts together with {.code $diffs}.",
          wrap = TRUE)
      }
    }

  })
}

# Render a small labelled table (left-aligned row labels, centred bold headers,
# right-aligned cells) into console lines. `cells` is a character matrix; `style(padded,
# raw)` can restyle a cell. A table wider than the console is split into stacked column
# blocks by the helper .efa_format_matrix() uses.
.efa_group_table <- function(row_labels, headers, cells, style = NULL) {
  cells <- as.matrix(cells)
  n_col <- ncol(cells)

  row_width <- max(cli::ansi_nchar(row_labels, type = "width"), 1L)
  col_widths <- vapply(seq_len(n_col), function(j) {
    max(cli::ansi_nchar(headers[j], type = "width"),
        max(cli::ansi_nchar(cells[, j], type = "width")))
  }, integer(1L))

  blocks <- .efa_matrix_blocks(seq_len(n_col), integer(0), row_width, col_widths)

  out <- character(0)
  for (bb in seq_along(blocks)) {
    cols <- blocks[[bb]]

    header_cells <- vapply(cols, function(j) {
      as.character(cli::ansi_align(cli::style_bold(headers[j]),
                                   width = col_widths[j], align = "center"))
    }, character(1L))
    header <- paste0(strrep(" ", row_width), "  ",
                     paste(header_cells, collapse = "  "))

    body <- vapply(seq_len(nrow(cells)), function(i) {
      row_cells <- vapply(cols, function(j) {
        padded <- as.character(cli::ansi_align(cells[i, j], width = col_widths[j],
                                               align = "right"))
        if (is.null(style)) padded else style(padded, cells[i, j])
      }, character(1L))
      label <- as.character(cli::ansi_align(row_labels[i], width = row_width,
                                            align = "left"))
      paste0(label, "  ", paste(row_cells, collapse = "  "))
    }, character(1L))

    out <- c(out, if (bb > 1L) "", header, body)
  }

  sub("[ ]+$", "", out)
}

# Emit a header line verbatim (so that group names are not read as cli markup), wrapped
# to the console width with indented continuation lines. strwrap() breaks below `width`,
# so it gets one column more than the console has.
.efa_group_verbatim <- function(txt) {
  cli::cli_verbatim(strwrap(txt, width = .efa_console_width() + 1L, exdent = 2L))
}

# Colour a similarity verdict cell by its band (no-op when colour is off).
.efa_group_verdict_style <- function(padded, raw) {
  colour <- switch(trimws(raw), equal = "green", fair = "yellow",
                   "below fair" = "red", NULL)
  if (is.null(colour)) padded else .efa_style(padded, colour)
}

# Format a threshold for display: locale-independent, with the leading zero dropped as in
# the tables. Shared by the print and the differences plot.
.efa_group_delta_str <- function(delta) sub("^(-?)0\\.", "\\1.", sprintf("%g", delta))
