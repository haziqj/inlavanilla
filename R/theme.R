#' Colours of the console output
#'
#' @description
#' The progress lines, `print()`, `summary()` and the diagnostics of a fit use
#' five colours, one for each role:
#'
#' * `accent`: the rules, the values to read first (such as the number of
#'   iterations and the log marginal likelihood), and the i symbol.
#' * `muted`: the times of the progress lines, the details, the row numbers
#'   and the leading zeros of tables.
#' * `ok`, `warn` and `fail`: the tick, the ! and the cross, flagged cells,
#'   and a fit that did not converge.
#'
#' The default theme is vanilla: an amber accent, the amber of a cured
#' vanilla pod, with cli's grey, green, yellow and red. To change colours, set
#' the option `inlavanilla.theme` to the roles to change. The others keep
#' their default. Each colour is a colour name, a hex code or anything else
#' that [cli::make_ansi_style()] takes, and the console shows the nearest
#' colour it has.
#'
#' `vanilla_theme()` returns the theme in use, with the changes given in `...`
#' on top. Use it to see the colours, or to build a value for the option.
#'
#' A package that copies the engine of inlavanilla (see
#' `vignette("engine", package = "inlavanilla")`) reads its own option,
#' named after it, such as `INLAvaan.theme`.
#'
#' @param ... Colours to change, by role, such as `accent = "steelblue"`.
#'
#' @return A named character vector with the colour of each role.
#'
#' @examples
#' vanilla_theme()
#'
#' # A blue accent for the rest of the session
#' old <- options(inlavanilla.theme = vanilla_theme(accent = "steelblue"))
#' vanilla_theme()
#' options(old)
#' @export
vanilla_theme <- function(...) {
  theme <- theme_colours()
  changes <- unlist(list(...))
  if (length(changes) == 0L) {
    return(theme)
  }
  roles <- names(changes)
  if (
    !is.character(changes) ||
      is.null(roles) ||
      any(roles == "") ||
      anyNA(changes)
  ) {
    abort(c(
      "Each colour must be a string, named by its role.",
      "i" = "For example: {.code vanilla_theme(accent = \"steelblue\")}."
    ))
  }
  unknown <- setdiff(roles, names(theme))
  if (length(unknown) > 0L) {
    abort(c(
      "{.val {unknown}} {?is/are} not {?a role/roles} of the theme.",
      "i" = "The roles are {.val {names(theme)}}."
    ))
  }
  theme[roles] <- changes
  theme
}
