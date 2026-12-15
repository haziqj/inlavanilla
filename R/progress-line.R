# The progress line of loo(), waic() and dic(): written to the console as plain
# output, redrawn in place, and cleared when the work is done, so that nothing
# of it is left.
#
# It is not one of cli's progress lines, which the stages of a fit use. cli
# signals each of its lines as a message, and RStudio draws messages in a block
# of their own. A stage of a fit ends its line with a line that stays, so the
# block is where it belongs. A line that is only cleared leaves its block
# behind, as wide as the line was, and RStudio writes the first line printed
# next into that block and cuts it there. Plain output has no block: a carriage
# return and blanks clear it, and the next line starts where it should.
#
# The line shows after the delay of cli's lines (the option
# `cli.progress_show_after`, half a second when it is not set), so a quick call
# shows nothing, and it is redrawn at most five times a second. It shows only
# where the console can redraw a line (cli::is_dynamic_tty()), so not in a
# rendered document, a log or a sink.

progress_line_every <- 0.2

# `text(k, total)` gives the sentence after k of `total` steps. `dynamic` is
# for the tests.
progress_line <- function(
  show,
  total,
  text,
  dynamic = cli::is_dynamic_tty(stdout())
) {
  p <- new.env(parent = emptyenv())
  p$on <- isTRUE(show) && isTRUE(dynamic) && sink.number() == 0L
  p$total <- total
  p$text <- text
  p$k <- 0L
  p$start <- elapsed()
  p$drawn <- -Inf
  p$width <- 0L
  p$frame <- 0L
  p$delay <- getOption("cli.progress_show_after", 0.5)
  p
}

# One more step done. The line is drawn if it is due.
progress_line_tick <- function(p) {
  p$k <- p$k + 1L
  if (!p$on) {
    return(invisible(p))
  }
  now <- elapsed()
  secs <- now - p$start
  if (secs < p$delay || now - p$drawn < progress_line_every) {
    return(invisible(p))
  }
  spin <- cli::get_spinner()$frames
  p$frame <- p$frame %% length(spin) + 1L
  # The time left, in the grey bracket of cli's lines
  left <- secs / p$k * (p$total - p$k)
  line <- paste0(
    spin[[p$frame]],
    " ",
    p$text(p$k, p$total),
    progress_clock(secs, p$total, left)
  )
  # A line that wrapped could not be redrawn in place
  line <- cli::ansi_strtrim(line, out_width() - 1L)
  width <- cli::ansi_nchar(line, type = "width")
  cat("\r", line, strrep(" ", max(0L, p$width - width)), sep = "")
  utils::flush.console()
  p$width <- width
  p$drawn <- now
  invisible(p)
}

# Clear the line, if it was drawn. Safe to call twice.
progress_line_clear <- function(p) {
  if (p$width > 0L) {
    cat("\r", strrep(" ", p$width), "\r", sep = "")
    utils::flush.console()
    p$width <- 0L
  }
  invisible(p)
}
