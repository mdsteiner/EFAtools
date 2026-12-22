#' Print and format an efa_procrustes object
#'
#' `print()` shows the result of [efa_procrustes()]: the alignment method, the target
#' criterion at the solution, and the aligned loadings. For oblique alignment, it also
#' shows the convergence and the factor intercorrelations. `format()` assembles the same report and
#' returns it as a character vector; `print()` is `cat(format(x), sep = "\n")`. The
#' lines follow the active console theme, so they are plain when colours are disabled.
#'
#' @param x An object of class `efa_procrustes` (output from [efa_procrustes()]).
#' @param digits numeric. The number of decimals to show. Default is 3.
#' @param ... Further arguments passed to [format.efa_loadings()] for the loading
#'   table, for example `cutoff`.
#'
#' @returns `print()` returns its argument `x` invisibly. `format()` returns a
#'   character vector with the report lines.
#'
#' @export
#'
#' @method print efa_procrustes
#'
#' @examples
#' efa_mod <- efa_fit(test_models$baseline$cormat, n_obs = 500, n_factors = 3,
#'                    rotation = "none")
#' pr <- efa_procrustes(efa_mod$unrot_loadings, population_models$loadings$baseline,
#'                      rotation = "oblique")
#' pr
#'
#' # format() returns the same lines as a character vector:
#' writeLines(format(pr))
#'
print.efa_procrustes <- function(x, digits = 3, ...) {
  cat(format(x, digits = digits, ...), sep = "\n")
  invisible(x)
}

#' @rdname print.efa_procrustes
#' @export
#' @method format efa_procrustes
format.efa_procrustes <- function(x, digits = 3, ...) {
  .local_fixed_notation()

  oblique <- identical(x$method, "oblique_procrustes")
  method <- switch(x$method,
                   orthogonal_procrustes = "orthogonal",
                   oblique_procrustes = "oblique",
                   single_factor_procrustes = "oblique (one factor: same as orthogonal)",
                   x$method)
  # format.efa_loadings() validates `digits`, so it runs before `digits` is used here
  loading_lines <- format(.change_class(x$loadings, c("efa_loadings", "LOADINGS")),
                          digits = digits, ...)
  value <- .efa_num(x$value, digits = digits, print_zero = TRUE, pad = FALSE)

  cli::cli_format_method({
    .print_efa_rule("Procrustes rotation")
    cli::cli_text("Method: {method}")
    cli::cli_text("Target criterion: {value}")
    if (oblique) {
      if (isTRUE(x$convergence)) {
        cli::cli_alert_success("Converged after {x$iterations} iteration{?s}.")
      } else {
        cli::cli_alert_warning("Did not converge after {x$iterations} iteration{?s}.")
      }
      if (!isTRUE(x$valid)) {
        cli::cli_alert_warning("The factor intercorrelations are not admissible.")
      }
    }

    .print_efa_rule("Aligned loadings")
    .efa_emit_lines(loading_lines)

    if (oblique) {
      .print_efa_rule("Factor Intercorrelations")
      .efa_emit_lines(.efa_corr_lines(x$Phi, digits = digits, lower_only = TRUE))
    }
  })
}
