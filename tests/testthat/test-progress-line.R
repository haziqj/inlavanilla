# The progress line of loo(), waic() and dic(): plain output that is redrawn
# in place and cleared, so that nothing of it is left on the console.

# A line that is on whatever the test run does with the output
line_on <- function(total, delay = 0) {
  old <- options(cli.progress_show_after = delay)
  on.exit(options(old))
  p <- progress_line(TRUE, total, function(k, n) paste0("Working, ", k, "/", n))
  p$on <- TRUE
  p
}
shown <- function(expr) paste(capture.output(expr), collapse = "\n")

test_that("the line is drawn in place, and cleared with blanks", {
  p <- line_on(3)
  spin <- cli::get_spinner()$frames
  first <- paste0(spin[[1]], " Working, 1/3")
  expect_identical(shown(progress_line_tick(p)), paste0("\r", first))
  expect_identical(p$width, nchar(first))
  # Not again within a fifth of a second
  expect_identical(shown(progress_line_tick(p)), "")
  expect_identical(p$k, 2L)
  # When it is due again, a shorter line blanks the rest of the longer one
  p$drawn <- -Inf
  p$text <- function(k, n) "x"
  expect_identical(
    shown(progress_line_tick(p)),
    paste0("\r", spin[[2]], " x", strrep(" ", nchar(first) - 3))
  )
  # Cleared: a carriage return, blanks over the line, a carriage return
  expect_identical(shown(progress_line_clear(p)), "\r   \r")
  expect_identical(p$width, 0L)
  # Nothing more to clear
  expect_identical(shown(progress_line_clear(p)), "")
})

test_that("a line that is not due is never drawn, and leaves nothing", {
  p <- line_on(3, delay = 1e6)
  expect_identical(
    shown(
      for (i in 1:3) {
        progress_line_tick(p)
      }
    ),
    ""
  )
  expect_identical(shown(progress_line_clear(p)), "")
  expect_identical(p$k, 3L)
})

test_that("the line shows only where the console can redraw it", {
  text <- function(k, n) "Working"
  expect_false(progress_line(TRUE, 3, text, dynamic = FALSE)$on)
  expect_false(progress_line(FALSE, 3, text, dynamic = TRUE)$on)
  # Not into a sink
  sunk <- NULL
  capture.output(sunk <- progress_line(TRUE, 3, text, dynamic = TRUE)$on)
  expect_false(sunk)
  p <- progress_line(TRUE, 3, text, dynamic = FALSE)
  expect_identical(shown(progress_line_tick(p)), "")
})

test_that("the line has the clock of the stage lines after two seconds", {
  p <- line_on(10)
  p$start <- p$start - 4
  p$k <- 4L
  out <- shown(progress_line_tick(p))
  # 5 of 10 steps in 4 seconds leave about 4 seconds
  expect_match(out, "Working, 5/10 \\[~4s left\\]$")
})

test_that("loo(), waic() and dic() leave nothing on the console", {
  set.seed(61)
  y <- rpois(12, 3)
  ll <- function(theta) dpois(y, exp(theta[["a"]]), log = TRUE)
  lp <- function(theta) sum(ll(theta)) + dnorm(theta[["a"]], 0, 3, log = TRUE)
  fit <- inla_vanilla(lp, c(a = 0), silent = TRUE)
  fit$silent <- FALSE
  # Where a line cannot be redrawn, as here, there is none at all
  old <- options(cli.progress_show_after = 0)
  on.exit(options(old))
  expect_silent(res <- loo(fit, ll))
  expect_silent(res <- waic(fit, ll))
  expect_silent(res <- dic(fit, ll, nsamp = 20))
})
