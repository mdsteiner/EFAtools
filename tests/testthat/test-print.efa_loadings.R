# Snapshot and structural tests for the shared loading-matrix renderer
# (.efa_format_matrix) behind format.efa_loadings / format.efa_sl_loadings. The inputs are literal
# matrices with hand-chosen values (including negatives, a Heywood loading > 1, h2 > 1 and
# u2 < 0), so the printed decimals are platform-stable and the snapshots pin down vertical
# alignment, styling structure, the legend, and the block-wise wrapping directly. Snapshots
# are recorded under the reproducible output that test_that() sets (plain text, no ANSI).

make_loadings <- function() {
  L <- matrix(c( 0.82, -0.11,  0.05,
                 0.45,  0.60, -0.02,
                -0.30,  0.71,  0.123,
                 0.04, -0.05,  1.08),
              nrow = 4, byrow = TRUE,
              dimnames = list(c("fun", "friends_long_name", "enjoy", "hurt"),
                              c("F1", "F2", "F3")))
  class(L) <- c("efa_loadings", "LOADINGS")
  L
}

make_wide_loadings <- function() {
  W <- matrix(round(seq(-0.9, 0.9, length.out = 4 * 8), 2), nrow = 4,
              dimnames = list(c("v1", "v2", "v3", "v4"), paste0("F", 1:8)))
  class(W) <- c("efa_loadings", "LOADINGS")
  W
}

# A non-loading "corr"-role table (variances accounted for) with enough factor columns to
# overflow an 80-column console; values are deterministic so the printed decimals are stable.
make_wide_vars <- function(n = 12) {
  prop <- seq(0.30, 0.02, length.out = n)
  va <- rbind("SS loadings" = seq(3.5, 0.4, length.out = n),
              "Prop Var"    = prop,
              "Cum Var"     = cumsum(prop))
  colnames(va) <- paste0("F", seq_len(n))
  va
}

# A symmetric factor-intercorrelation matrix (Phi) wide enough to overflow an 80-column
# console; only the lower triangle (plus the unit diagonal) is ever shown.
make_wide_phi <- function(n = 12) {
  phi <- matrix(0, n, n)
  phi[lower.tri(phi)] <- seq(0.10, 0.65, length.out = n * (n - 1) / 2)
  phi <- phi + t(phi)
  diag(phi) <- 1
  dimnames(phi) <- list(paste0("F", seq_len(n)), paste0("F", seq_len(n)))
  phi
}

make_sl <- function(heywood = TRUE) {
  f1 <- if (heywood) 1.05 else 0.62
  h2_2 <- if (heywood) 1.10 else 0.70
  u2_2 <- if (heywood) -0.10 else 0.30
  sl <- matrix(c(0.70,  0.20,  0.10, 0.53, 0.47,
                 0.65,  f1,   -0.05, h2_2, u2_2,
                 0.40,  0.10,  0.55, 0.46, 0.54),
               nrow = 3, byrow = TRUE,
               dimnames = list(c("i1", "i2", "i3"),
                               c("g", "F1", "F2", "h2", "u2")))
  class(sl) <- c("efa_sl_loadings", "SLLOADINGS")
  sl
}

test_that("format.efa_loadings aligns decimals and renders a plain table", {
  expect_snapshot(print(make_loadings()))
})

test_that("format.efa_loadings prints communalities", {
  # test_that() turns colours off, so the requested legend is omitted:
  # it only describes styling, and none is rendered here (see the legend test below).
  h2 <- c(0.70, 0.58, 0.63, 1.18)
  expect_snapshot(print(make_loadings(), h2 = h2, legend = TRUE))
})

test_that("format.efa_loadings sorts rows when requested", {
  expect_snapshot(print(make_loadings(), sort_loadings = "clustered"))
})

test_that("format.efa_loadings is the source of truth and honours the colour state", {
  L <- make_loadings()

  # print() is cat(format(x), sep = "\n") plus one blank line for console spacing
  expect_identical(utils::capture.output(print(L)), c(format(L), ""))

  withr::local_options(cli.num_colors = 256)
  # styling is controlled by `color`, in format() exactly as in print()
  expect_true(cli::ansi_has_any(paste(
    utils::capture.output(print(L, color = TRUE)), collapse = "")))
  expect_false(cli::ansi_has_any(paste(
    utils::capture.output(print(L, color = FALSE)), collapse = "")))
  expect_true(cli::ansi_has_any(paste(format(L, color = TRUE), collapse = "")))
  expect_false(cli::ansi_has_any(paste(format(L, color = FALSE), collapse = "")))

  # with colours off the table is plain whatever the caller asked for
  withr::local_options(cli.num_colors = 1)
  expect_false(cli::ansi_has_any(paste(format(L, color = TRUE), collapse = "")))

  # format() returns only the rendered table lines, with no trailing blank element
  fmt <- format(L)
  expect_true(nzchar(fmt[length(fmt)]))
})

test_that("the loading legend is printed only when its styling is rendered", {
  L <- make_loadings()
  legend_shown <- function(...) {
    any(grepl("Legend:", utils::capture.output(print(L, legend = TRUE, ...)),
              fixed = TRUE))
  }

  # The legend names bold/grey marks, so it is worth printing only when those marks are
  # actually rendered. That needs both the caller's `color` and a colour-capable target:
  # cli emits no escapes at one colour, where a legend would describe invisible styling.
  withr::with_options(list(cli.num_colors = 256), {
    expect_true(legend_shown(color = TRUE))
    expect_false(legend_shown(color = FALSE))
  })
  withr::with_options(list(cli.num_colors = 1), {
    expect_false(legend_shown(color = TRUE))
    expect_false(legend_shown(color = FALSE))
  })

  # Legend presence tracks ANSI presence exactly.
  withr::with_options(list(cli.num_colors = 256), {
    for (col in c(TRUE, FALSE)) {
      styled <- cli::ansi_has_any(paste(
        utils::capture.output(print(L, legend = TRUE, color = col)), collapse = ""))
      expect_equal(legend_shown(color = col), styled)
    }
  })

  # Suppressing the legend must not leave the spacer blank line behind: with no styling to
  # describe, `legend = TRUE` renders exactly as `legend = FALSE`.
  withr::with_options(list(cli.num_colors = 1), {
    expect_identical(utils::capture.output(print(L, legend = TRUE)),
                     utils::capture.output(print(L, legend = FALSE)))
  })

  # `format()` follows the same rule, since it is what `print()` renders: the legend
  # travels with the marks it names, and is dropped with them when colours are off.
  withr::with_options(list(cli.num_colors = 256), {
    out <- format(L, legend = TRUE)
    expect_true(any(grepl("Legend:", out, fixed = TRUE)))
    expect_true(cli::ansi_has_any(paste(out, collapse = "")))
  })
  withr::with_options(list(cli.num_colors = 1), {
    out <- format(L, legend = TRUE)
    expect_false(any(grepl("Legend:", out, fixed = TRUE)))
    expect_identical(out, format(L, legend = FALSE))
  })
})


test_that("the loading legend names the marks it describes", {
  L <- make_loadings()
  withr::local_options(cli.num_colors = 8L)

  # The legend's wording is the contract; the exact escape sequences are cli's business,
  # so the assertion is on the stripped text. Nothing else pins these lines -- the printed
  # snapshot is taken with colours off, where the legend is correctly absent.
  out <- cli::ansi_strip(utils::capture.output(
    print(L, h2 = c(0.70, 0.58, 0.63, 1.18), legend = TRUE, cutoff = .3)))
  i <- which(out == "Legend:")
  expect_length(i, 1L)
  expect_false(nzchar(out[i - 1L]))                       # the spacer above it
  expect_identical(out[i + 1:3],
                   c("  bold = |loading| >= .300",
                     "  grey = below cutoff",
                     "  red h2/u2 = Heywood-relevant value"))
})


test_that("a loading above 1 is not red, a communality above 1 is", {
  # An oblique pattern coefficient above 1 can be proper, so only h2 > 1 and u2 < 0 are red.
  L <- matrix(c(1.2, 0.1, -0.3, 0.6), 2, 2, dimnames = list(c("a", "b"), c("F1", "F2")))
  class(L) <- c("efa_loadings", "LOADINGS")
  withr::local_options(cli.num_colors = 256L)
  red_on <- sub("x.*", "", cli::col_red("x"))
  out <- format(L, h2 = c(0.9, 1.1))

  row_a <- out[startsWith(cli::ansi_strip(out), "a ")]
  row_b <- out[startsWith(cli::ansi_strip(out), "b ")]
  expect_length(row_a, 1L)
  expect_length(row_b, 1L)
  expect_false(grepl(red_on, row_a, fixed = TRUE))
  expect_true(grepl(red_on, row_b, fixed = TRUE))
})


test_that("the h2 and u2 of the rows in `heywood` are red, by position or by name", {
  # A uniqueness at the ML/ULS lower bound leaves h2 just below 1, so only the flag marks it.
  L <- matrix(c(0.99, 0.5, 0.7, 0.1, 0.2, 0.6), 3, 2,
              dimnames = list(c("a", "b", "c"), c("F1", "F2")))
  class(L) <- c("efa_loadings", "LOADINGS")
  withr::local_options(cli.num_colors = 256L)
  red_on <- sub("x.*", "", cli::col_red("x"))
  red_rows <- function(out) {
    rows <- out[cli::ansi_strip(out) != "" & !grepl("F1", cli::ansi_strip(out), fixed = TRUE)]
    # Both cells, h2 and u2, must be red.
    n_red <- lengths(regmatches(rows, gregexpr(red_on, rows, fixed = TRUE)))
    stats::setNames(n_red == 2L, substr(cli::ansi_strip(rows), 1, 1))
  }

  h2 <- c(0.998, 0.37, 0.85)
  expect_identical(red_rows(format(L, h2 = h2)), c(a = FALSE, b = FALSE, c = FALSE))
  expect_identical(red_rows(format(L, h2 = h2, heywood = 1L)),
                   c(a = TRUE, b = FALSE, c = FALSE))
  # A name follows its row when the rows are sorted.
  expect_identical(red_rows(format(L, h2 = h2, heywood = "c", sort_loadings = "clustered")),
                   c(a = FALSE, c = TRUE, b = FALSE))
  expect_error(format(L, h2 = h2, heywood = TRUE), class = "efa_print_invalid_heywood")
})


test_that("the efa report carries the loading legend through its nested render", {
  # print.efa()/summary.efa() render the loading table through a format.efa_loadings()
  # call nested in their own cli::cli_format_method(), i.e. one cli_format_method inside
  # another. A sink makes cli report a single colour, so the legend would
  # be lost -- except that cli_format_method reads the colour count *before* installing its
  # sink and pins it for everything nested inside. Pinning `cli.num_colors` here would not
  # test that: it is the first thing cli consults, so it short-circuits the sink question
  # entirely and the assertion would hold with or without the outer cli_format_method.
  # `cli.default_num_colors` is read on the same side of the sink check as a real terminal's
  # isatty() detection, so it is the faithful stand-in. crayon.enabled and the environment
  # variables have to be cleared because each of them is consulted first.
  withr::local_envvar(c(NO_COLOR = NA, R_CLI_NUM_COLORS = NA))
  withr::local_options(cli.num_colors = NULL, crayon.enabled = NULL,
                       crayon.colors = NULL, knitr.in.progress = NULL,
                       cli.default_num_colors = 256L)
  skip_if_not(cli::num_ansi_colors() > 1L, "no colour-capable stand-in available")

  fit <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500,
                 estimator = "PAF", rotation = "promax")
  has_legend <- function(lines) any(grepl("Legend:", lines, fixed = TRUE))

  expect_true(has_legend(format(fit)))
  expect_true(has_legend(format(summary(fit))))
  expect_false(has_legend(format(fit, show_loading_legend = FALSE)))

  # The same table rendered on its own reaches the same verdict as it does nested in the
  # report: the legend is a property of the console theme, not of the call depth.
  expect_true(has_legend(
    format(fit$rot_loadings, h2 = fit$h2, legend = TRUE)))

  # The guard that makes the assertions above meaningful: nothing renders a legend once
  # the target cannot show the marks it names, whether the table is nested or standalone.
  withr::local_options(cli.num_colors = 1)
  expect_false(has_legend(format(fit)))
  expect_false(has_legend(
    format(fit$rot_loadings, h2 = fit$h2, legend = TRUE)))
})


test_that(".efa_styling_visible tracks both the caller and the target", {
  withr::with_options(list(cli.num_colors = 256), {
    expect_true(.efa_styling_visible(TRUE))
    expect_false(.efa_styling_visible(FALSE))
  })
  withr::with_options(list(cli.num_colors = 1), {
    expect_false(.efa_styling_visible(TRUE))
    expect_false(.efa_styling_visible(FALSE))
  })
})

test_that("wide matrices wrap into stacked blocks via max_factors_per_block", {
  expect_snapshot(print(make_wide_loadings(), max_factors_per_block = 3))
})

test_that("wide matrices wrap into stacked blocks on a narrow console", {
  withr::local_options(cli.width = 40)
  expect_snapshot(print(make_wide_loadings()))
})

test_that("block wrapping stacks blocks and never folds a row", {
  withr::local_options(cli.width = 40)
  out <- format(make_wide_loadings())
  # more than one block: each block carries its own "(block i/n)" label
  expect_gt(sum(grepl("(block ", out, fixed = TRUE)), 1L)
  # no emitted line exceeds the console width -> columns were split, lines not wrapped
  expect_true(all(cli::ansi_nchar(out) <= 40L))
})

test_that("stacked column blocks are separated by a blank line", {
  # The renderer puts a blank line before every block after the first, and that separator has
  # to survive into format(): without it the blocks run together and the "(block i/n)" label
  # of one sits directly under the last data row of the previous. Both loading classes, and
  # both routes into a block split (an explicit cap and a narrow console).
  block_gaps <- function(lines) {
    label <- grep("(block ", lines, fixed = TRUE)
    sum(!nzchar(lines[label[-1L] - 1L]))
  }

  wide <- format(make_wide_loadings(), max_factors_per_block = 3)
  expect_equal(sum(grepl("(block ", wide, fixed = TRUE)), 3L)
  expect_equal(block_gaps(wide), 2L)

  narrow <- withr::with_options(list(cli.width = 40), format(make_wide_loadings()))
  expect_gt(sum(grepl("(block ", narrow, fixed = TRUE)), 1L)
  expect_equal(block_gaps(narrow),
               sum(grepl("(block ", narrow, fixed = TRUE)) - 1L)

  sl <- format(make_sl(heywood = FALSE), max_factors_per_block = 1)
  expect_equal(block_gaps(sl), sum(grepl("(block ", sl, fixed = TRUE)) - 1L)

  # the separator is a genuine blank line, not padding, and no table ends on one
  expect_true(all(wide[!nzchar(wide)] == ""))
  expect_true(nzchar(wide[length(wide)]))

  # a table that fits in one block gains no blank lines at all
  expect_false(any(!nzchar(format(make_loadings()))))
})

test_that("wide non-loading tables wrap into stacked blocks", {
  # a rectangular variances-accounted table and a symmetric Phi (lower triangle only),
  # through .efa_corr_lines(): the wrapper the reports actually use for these tables
  expect_snapshot(writeLines(.efa_corr_lines(make_wide_vars())))
  expect_snapshot(writeLines(.efa_corr_lines(make_wide_phi(), lower_only = TRUE)))
})

test_that("non-loading block wrapping splits columns without folding rows", {
  corr_lines <- function(values, lower_only = FALSE) {
    .efa_format_matrix(values,
                       row_labels = rownames(values),
                       col_labels = colnames(values),
                       col_roles = rep("corr", ncol(values)),
                       lower_only = lower_only)
  }

  vars <- corr_lines(make_wide_vars())
  # more than one block, and no emitted line exceeds the console width
  expect_gt(sum(grepl("(block ", vars, fixed = TRUE)), 1L)
  expect_true(all(cli::ansi_nchar(vars) <= 80L))

  phi <- corr_lines(make_wide_phi(), lower_only = TRUE)
  expect_gt(sum(grepl("(block ", phi, fixed = TRUE)), 1L)
  expect_true(all(cli::ansi_nchar(phi) <= 80L))
  # a later block's leading rows fall entirely in the blanked upper triangle and are dropped,
  # so no emitted line is a value-less row label (a phantom blank row would print as bare "Fk")
  expect_false(any(grepl("^F[0-9]+ *$", phi)))
})

test_that("truncated row labels never collide", {
  # Items sharing a long prefix (premeditation_1 ... premeditation_11) are the common
  # psychometric case: every one of them truncates to the same ten characters, and the
  # printed table then has rows the reader cannot tell apart.
  nms <- c(paste0("premeditation_", 1:11), paste0("perseverance_", 1:10))
  out <- .shorten_loadings_names(nms, max_length = 10, name_style = "truncate")
  expect_length(unique(out), length(nms))
  # the requested width is still respected
  expect_true(all(nchar(out) <= 10))

  # ... and the rendered table carries those labels, not just the helper
  L <- matrix(0.5, nrow = length(nms), ncol = 2,
              dimnames = list(nms, c("F1", "F2")))
  class(L) <- c("efa_loadings", "LOADINGS")
  labels <- sub("\\s.*$", "", format(L, color = FALSE)[-1L])
  expect_length(unique(labels), length(nms))

  # the same labels appear wherever else the report names a variable, so a row can be
  # matched between the loading table and the sections below it
  expect_identical(.efa_truncate_names(nms, 10), out)
})

test_that("row labels the caller supplied as duplicates are left as they are", {
  # Collisions that were already in the data are not the shortening's to repair; inventing
  # a distinction between two identically named variables would be worse than showing them
  # as what they are.
  nms <- c("premeditation_a", "premeditation_a", "perseverance_x")
  expect_identical(.shorten_loadings_names(nms, max_length = 10, name_style = "truncate"),
                   substr(nms, 1L, 10L))
})

test_that("disambiguation is budgeted into the width, and yields to it only when it must", {
  nms <- paste0("aaaaaaaaaa_", 1:3)

  # wide enough for abbreviation alone
  out <- .shorten_loadings_names(nms, max_length = 4, name_style = "truncate")
  expect_identical(out, c("aa_1", "aa_2", "aa_3"))

  # too narrow for that: the numbering suffix is paid for out of the label, not added to it
  expect_identical(.disambiguate_loadings_names(rep("premeditat", 3L), 10L),
                   c("premeditat", "premedit~1", "premedit~2"))

  # and where the width cannot hold a base character plus its suffix, uniqueness wins
  narrow <- .shorten_loadings_names(nms, max_length = 2, name_style = "truncate")
  expect_length(unique(narrow), 3L)
  expect_true(any(nchar(narrow) > 2))
})

test_that("a row label is a property of the variable, not of the row order", {
  # The numbering that resolves a collision is assigned in vector order, so deriving it from
  # the sorted rows would label the same item differently under different sort_loadings.
  nms <- paste0("Impulsivit\u00e4t_pers\u00f6nlich_", 1:4)
  L <- matrix(c(0.8, 0.1,
                0.2, 0.7,
                0.6, 0.3,
                0.1, 0.9),
              nrow = 4, byrow = TRUE, dimnames = list(nms, c("F1", "F2")))
  class(L) <- c("efa_loadings", "LOADINGS")

  labels_of <- function(...) sub("\\s.*$", "", format(L, color = FALSE, ...)[-1L])

  # all four names cut to the same ten characters, so the labels have to be disambiguated
  unsorted <- labels_of()
  expect_length(unique(unsorted), 4L)

  # "primary" groups the two F1 items ahead of the two F2 items, i.e. rows 1, 3, 2, 4.
  # Sorting must permute the labels, not re-derive them in the new order.
  expect_identical(labels_of(sort_loadings = "primary"), unsorted[c(1L, 3L, 2L, 4L)])
})

test_that(".efa_wrap_chunks packs to the width and never splits a chunk", {
  chunks <- c("Pooling settings:", "target_method = 'first_target',",
              "align_unrotated = 'signed_tucker_congruence',",
              "fit_pool_method = 'D2'.")

  wide <- .efa_wrap_chunks(chunks, width = 200L)
  expect_length(wide, 1L)
  expect_identical(wide, paste(chunks, collapse = " "))

  packed <- .efa_wrap_chunks(chunks, width = 60L)
  expect_gt(length(packed), 1L)
  expect_true(all(nchar(packed) <= 60L))
  # continuation lines carry the exdent, and no chunk is broken
  expect_true(all(startsWith(packed[-1L], "  ")))
  expect_identical(paste(trimws(packed), collapse = " "), paste(chunks, collapse = " "))

  # a chunk wider than the console has no split point that keeps it intact, so it is
  # emitted as it is rather than folded mid-token
  over <- .efa_wrap_chunks(chunks, width = 20L)
  expect_identical(trimws(over), chunks)

  # widths are display widths: a styled chunk packs by what it shows, not by its escapes
  withr::local_options(cli.num_colors = 256)
  styled <- .efa_wrap_chunks(c("a", cli::style_bold("b"), "c"), width = 5L)
  expect_length(styled, 1L)

  expect_identical(.efa_wrap_chunks(character(0)), character(0))
  expect_identical(.efa_wrap_chunks(c("", "only")), "only")
})

test_that("repairing a collision never warns about non-ASCII names", {
  # abbreviate() warns on non-ASCII input, but a print method must not raise a warning of its
  # own accord.
  nms <- paste0("Impulsivit\u00e4t_pers\u00f6nlich_", 1:3)
  expect_no_warning(
    out <- .shorten_loadings_names(nms, max_length = 10, name_style = "truncate"))
  expect_length(unique(out), 3L)
  expect_true(all(nchar(out) <= 10))

  # Such names are abbreviated like ASCII names, so that the end of the name stays visible.
  nms <- paste0("ProblematicInternetUse_Subsc\u00e4le_K_I", 1:12)
  out <- .shorten_loadings_names(nms, max_length = 26, name_style = "truncate")
  expect_identical(out, .shorten_loadings_names(sub("\u00e4", "a", nms), max_length = 26,
                                                name_style = "truncate"))
  expect_true(all(endsWith(out, paste0("_I", 1:12))))
  expect_no_warning(
    out <- .shorten_loadings_names(nms, max_length = 26, name_style = "abbreviate"))
  expect_true(all(endsWith(out, paste0("_I", 1:12))))

  # abbreviate() can cut an emoji in half on Windows
  nms <- paste("I feel happy", intToUtf8(0x1F600), "at work when my boss is kind", 1:12)
  for (style in c("truncate", "abbreviate")) {
    expect_true(all(validEnc(.shorten_loadings_names(nms, max_length = 10, name_style = style))))
  }
})

test_that("names with many words keep the width", {
  # abbreviate() keeps the first letter of each word, here more than 10 characters
  for (word in c("fuehle", "f\u00fchle", intToUtf8(0x1F600))) {
    nms <- paste("Ich", word, "mich bei der Arbeit wohl wenn mein Chef nett ist", 1:12)
    out <- .shorten_loadings_names(nms, max_length = 10, name_style = "truncate")
    expect_identical(anyDuplicated(out), 0L)
    expect_true(all(nchar(out) <= 10))
  }
})

test_that("as.data.frame() gives one column per matrix column", {
  fit <- efa_fit(test_models$baseline$cormat, n_factors = 3, n_obs = 500)
  sl <- efa_schmid_leiman(fit)
  for (L in list(fit$rot_loadings, fit$unrot_loadings, sl$sl)) {
    d <- as.data.frame(L)
    expect_identical(as.matrix(d), unclass(L))
    # data.frame() and write.csv() use the method
    expect_identical(names(data.frame(item = rownames(L), L)), c("item", colnames(L)))
    f <- withr::local_tempfile(fileext = ".csv")
    utils::write.csv(d, f)
    expect_equal(as.matrix(utils::read.csv(f, row.names = 1)), unclass(L))
  }
})

test_that("max_name_length = NULL uses a third of the console width, at least 10", {
  L <- matrix(c(.7, .6, .1, .2), ncol = 2,
              dimnames = list(c("a_rather_long_item_name_1", "a_rather_long_item_name_2"),
                              c("F1", "F2")))
  class(L) <- "efa_loadings"
  local_reproducible_output(width = 150)
  expect_true(any(grepl("^a_rather_long_item_name_1 ", format(L))))
  local_reproducible_output(width = 30)
  expect_identical(format(L), format(L, max_name_length = 10))
})

test_that("format.efa_sl_loadings honours the sibling display controls", {
  sl <- make_sl(heywood = FALSE)
  rownames(sl) <- c("premeditation_1", "premeditation_2", "perseverance_1")

  # max_name_length + name_style reach the shared shortener instead of being absorbed by ...
  expect_true(any(grepl("^premeditation_1 ", format(sl, name_style = "full"))))
  short <- format(sl, max_name_length = 6)
  expect_true(any(grepl("^prmd_1 ", short)))
  # ... and still without a shared label
  labels <- sub("\\s.*$", "", short[-1L])
  expect_length(unique(labels), 3L)

  # sort_loadings reaches the shared row ordering, and compares the group factors only: on g
  # (the largest loading of all three items) "clustered" would leave the order untouched,
  # while on F1/F2 it lifts the stronger F1 item above the weaker one
  sorted <- sub("\\s.*$", "", format(sl, sort_loadings = "clustered", name_style = "full")[-1L])
  expect_identical(sorted, c("premeditation_2", "premeditation_1", "perseverance_1"))

  # max_factors_per_block splits the table the way it splits an ordinary loading table
  blocks <- format(sl, max_factors_per_block = 1)
  expect_gt(sum(grepl("(block ", blocks, fixed = TRUE)), 1L)

  # the numeric controls are rejected exactly as the sibling rejects them
  expect_error(format(sl, max_name_length = 0),
               class = "efa_print_invalid_max_name_length")
  expect_error(format(sl, max_factors_per_block = 0),
               class = "efa_print_invalid_max_factors_per_block")

  # and none of this disturbs the styling when colours are available
  withr::local_options(cli.num_colors = 256)
  expect_true(cli::ansi_has_any(paste(
    format(sl, sort_loadings = "clustered", max_name_length = 6), collapse = "")))
})

test_that("format.efa_sl_loadings flags a Heywood case", {
  expect_snapshot(print(make_sl(heywood = TRUE)))
})

test_that("format.efa_sl_loadings prints cleanly without Heywood cases", {
  expect_snapshot(print(make_sl(heywood = FALSE)))
})

test_that("format.efa_sl_loadings counts a communality-only Heywood item once", {
  # h2 > 1 (and u2 < 0) with no single loading > 1 must be flagged exactly once:
  # not missed (as a loading-only count would), nor multiplied across coupled cells.
  sl <- matrix(c(0.70, 0.20, 0.10, 0.53, 0.47,
                 0.80, 0.75, 0.10, 1.20, -0.20,
                 0.40, 0.10, 0.55, 0.46, 0.54),
               nrow = 3, byrow = TRUE,
               dimnames = list(c("i1", "i2", "i3"), c("g", "F1", "F2", "h2", "u2")))
  class(sl) <- c("efa_sl_loadings", "SLLOADINGS")
  out <- cli::ansi_strip(utils::capture.output(print(sl)))
  expect_true(any(grepl("Results contain a Heywood case!", out, fixed = TRUE)))
  expect_false(any(grepl("Heywood cases", out, fixed = TRUE)))
})

test_that("format.efa_sl_loadings is the source of truth and honours the colour state", {
  sl <- make_sl(heywood = TRUE)

  # print() is cat(format(x), sep = "\n") plus one blank line for console spacing
  expect_identical(utils::capture.output(print(sl)), c(format(sl), ""))

  old <- options(cli.num_colors = 256)
  on.exit(options(old), add = TRUE)
  expect_true(any(grepl("\033", format(sl), fixed = TRUE)))
  # `color = FALSE` governs the table cells, not the Heywood alert below them, which
  # cli styles from the active theme -- so it is not an ANSI switch for the whole block.
  # The table is the header row plus one row per item; the alert follows a blank line.
  table_lines <- seq_len(nrow(sl) + 1L)
  expect_false(any(grepl("\033", format(sl, color = FALSE)[table_lines], fixed = TRUE)))

  options(cli.num_colors = 1)
  plain <- format(sl)
  expect_false(any(grepl("\033", plain, fixed = TRUE)))
  # no trailing blank element
  expect_true(nzchar(plain[length(plain)]))
})

test_that("print.efa_loadings argument validators raise classed conditions", {
  L <- make_loadings()

  expect_error(print(L, cutoff = -1), class = "efa_print_invalid_cutoff")
  expect_error(print(L, digits = 1.5), class = "efa_print_invalid_digits")
  expect_error(print(L, max_name_length = 0),
               class = "efa_print_invalid_max_name_length")
  expect_error(print(L, max_factor_name_length = 0),
               class = "efa_print_invalid_max_factor_name_length")
  expect_error(print(L, max_factors_per_block = 0),
               class = "efa_print_invalid_max_factors_per_block")
  expect_error(print(L, color = NA), class = "efa_print_invalid_color")
  expect_error(print(L, legend = NA), class = "efa_print_invalid_legend")
  # h2 with the wrong length
  expect_error(print(L, h2 = c(0.5, 0.5)), class = "efa_print_invalid_h2")

  # x that is not a valid numeric matrix is rejected by the validator
  valid_args <- list(cutoff = .3, digits = 3, max_name_length = 10, h2 = NULL,
                     color = TRUE, max_factor_name_length = NULL,
                     max_factors_per_block = NULL, legend = FALSE)
  expect_error(do.call(.validate_loadings_print_args,
                       c(list(x = "not a matrix"), valid_args)),
               class = "efa_print_invalid_x")
  expect_error(do.call(.validate_loadings_print_args,
                       c(list(x = matrix(numeric(0), 0, 0)), valid_args)),
               class = "efa_print_invalid_x")
})

test_that("the shared argument checks keep their caller's frame and reject huge values", {
  withr::local_seed(1)
  L <- make_loadings()

  # The checks are shared helpers, so each abort has to report the validator that ran it
  # rather than the helper itself -- otherwise every message names the same internal
  # function whatever argument was wrong.
  cnd <- tryCatch(print(L, digits = -1), error = function(e) e)
  expect_s3_class(cnd, "efa_print_invalid_digits")
  expect_match(deparse(conditionCall(cnd))[1], ".validate_loadings_print_args",
               fixed = TRUE)

  # A whole number beyond the integer range must still reach the classed condition: an
  # as.integer() comparison would make it NA and abort with a bare "missing value where
  # TRUE/FALSE needed" instead.
  expect_error(print(L, digits = 1e10), class = "efa_print_invalid_digits")
  expect_error(print(L, max_name_length = 1e10),
               class = "efa_print_invalid_max_name_length")
  expect_error(print(L, max_factors_per_block = 3e9),
               class = "efa_print_invalid_max_factors_per_block")
  expect_error(format(efa_fit(test_models$baseline$cormat, n_factors = 2, n_obs = 500,
                              estimator = "PAF"), digits = 1e10),
               class = "efa_print_invalid_digits")
})

test_that("a named h2 that omits a row name raises a classed condition", {
  # make_loadings() has row names; a named h2 missing one of them must abort in
  # .align_loadings_h2 rather than silently mismatching communalities to rows.
  L <- make_loadings()
  expect_error(
    print(L, h2 = c(fun = .7, friends_long_name = .6, enjoy = .6, wrong = .5)),
    class = "efa_print_invalid_h2"
  )
})
