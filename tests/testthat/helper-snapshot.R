# One emitted report item: the line matching `start` plus the continuation lines the
# console-width packer indented under it. Used by the width tests of every printer that packs
# a long line, so they all agree on what counts as one item (the indent is .efa_wrap_chunks()'s
# `exdent`, and a blank line or any unindented line ends the item).
wrapped_item <- function(lines, start) {
  i <- grep(start, lines)[1L]
  j <- i
  while (j < length(lines) && startsWith(lines[j + 1L], "  ")) j <- j + 1L
  lines[i:j]
}

# Shared snapshot scrub used by the print/format snapshot tests.
#
# Masks every decimal number, together with the sign and any padding in front of
# it (so a sign flip of a near-zero value cannot change the masked line), and
# collapses the value-driven inter-column spacing of factor-label matrix headers
# (lines of the form "F1    F2    F3"). A matrix header carries no decimal for the
# number mask to absorb, so its column alignment would otherwise be pinned verbatim
# and shift whenever a body value changes width. Print snapshots recorded under
# local_reproducible_output() therefore pin down layout, section order, headers
# (labels and their order), and wording, but not computed decimals or the column
# widths they drive, both of which can drift across BLAS implementations, platforms,
# and rotation-package versions. Integer output (factor counts, df, N, residual
# counts) is kept verbatim.
scrub_num <- function(lines) {
  lines <- gsub("\\s*-?(\\d+)?\\.\\d+", " <num>", lines)
  hdr <- grepl("^\\s*F[0-9]+( +F[0-9]+)+ *$", lines)
  lines[hdr] <- gsub("(F[0-9]+) +", "\\1 ", lines[hdr])
  lines
}

# Like scrub_num, but also masks the counts of the efa_average() print that follow the
# convergence and Heywood outcomes of the fits, which can change across BLAS implementations:
# the averaged, admissible, and chi-square EFAs. The grid size is kept. The lines are joined
# first, because a count can wrap to the next line.
scrub_num_counts <- function(lines) {
  txt <- paste(lines, collapse = "\n")
  txt <- gsub("(Averaged\\s+EFAs:\\s+)[0-9]+", "\\1<n>", txt)
  txt <- gsub("(factor\\):\\s+)[0-9]+", "\\1<n>", txt)
  txt <- gsub("(available\\s+for\\s+)[0-9]+", "\\1<n>", txt)
  scrub_num(strsplit(txt, "\n", fixed = TRUE)[[1]])
}
