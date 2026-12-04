test_that("vanilla_theme() gives the default theme and changes roles", {
  old <- options(inlavanilla.theme = NULL)
  on.exit(options(old), add = TRUE)
  theme <- vanilla_theme()
  expect_named(theme, c("accent", "muted", "ok", "warn", "fail", "stage"))
  expect_equal(theme[["stage"]], "bold")
  expect_equal(theme[["accent"]], "#B5772E")
  expect_equal(theme[["muted"]], "grey")
  blue <- vanilla_theme(accent = "steelblue")
  expect_equal(blue[["accent"]], "steelblue")
  expect_equal(blue[names(blue) != "accent"], theme[names(theme) != "accent"])
})

test_that("vanilla_theme() refuses unknown roles and unnamed colours", {
  expect_error(
    vanilla_theme(foo = "red"),
    "not a role",
    class = "inlavanilla_error"
  )
  expect_error(
    vanilla_theme("red"),
    "named by its role",
    class = "inlavanilla_error"
  )
  expect_error(
    vanilla_theme(accent = 1),
    "named by its role",
    class = "inlavanilla_error"
  )
})

test_that("the option inlavanilla.theme colours the progress lines", {
  old <- options(
    cli.num_colors = 256,
    cli.progress_show_after = Inf,
    inlavanilla.theme = NULL
  )
  on.exit(options(old), add = TRUE)
  lp <- function(theta) sum(stats::dnorm(theta, c(1, 2), 1, log = TRUE))
  lines_of <- function() {
    msgs <- character()
    withCallingHandlers(
      inla_vanilla(lp, c(0, 0)),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    msgs
  }
  open_of <- function(colour) sub("x.*", "", cli::make_ansi_style(colour)("x"))

  out <- lines_of()
  expect_match(out, paste0(open_of("grey"), "["), fixed = TRUE, all = FALSE)
  expect_match(out, paste0(open_of("#B5772E"), "2"), fixed = TRUE, all = FALSE)

  options(inlavanilla.theme = c(accent = "steelblue", muted = "#666666"))
  out <- lines_of()
  expect_match(out, paste0(open_of("#666666"), "["), fixed = TRUE, all = FALSE)
  expect_match(
    out,
    paste0(open_of("steelblue"), "2"),
    fixed = TRUE,
    all = FALSE
  )
  expect_no_match(
    paste(out, collapse = ""),
    paste0(open_of("#B5772E"), "2"),
    fixed = TRUE
  )
})

test_that("stage lines are bold by default, and messages that can be muffled", {
  old <- options(
    cli.num_colors = 256,
    cli.progress_show_after = Inf,
    inlavanilla.theme = NULL
  )
  on.exit(options(old), add = TRUE)
  lp <- function(theta) sum(stats::dnorm(theta, c(1, 2), 1, log = TRUE))
  expect_silent(suppressMessages(inla_vanilla(lp, c(0, 0))))
  msgs <- character()
  withCallingHandlers(
    inla_vanilla(lp, c(0, 0)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  bold <- sub("x.*", "", cli::style_bold("x"))
  expect_match(
    msgs,
    paste0(bold, "Found the posterior mode"),
    fixed = TRUE,
    all = FALSE
  )

  options(inlavanilla.theme = c(stage = "none"))
  msgs <- character()
  withCallingHandlers(
    inla_vanilla(lp, c(0, 0)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_no_match(paste(msgs, collapse = ""), bold, fixed = TRUE)
})

test_that("the times of a fit's stage lines end in one column", {
  old <- options(
    cli.num_colors = 256,
    cli.progress_show_after = Inf,
    inlavanilla.theme = NULL,
    width = 80
  )
  on.exit(options(old), add = TRUE)
  lp <- function(theta) sum(stats::dnorm(theta, c(1, 2, 3), 1, log = TRUE))
  msgs <- character()
  withCallingHandlers(
    inla_vanilla(lp, c(0, 0, 0)),
    message = function(m) {
      msgs <<- c(msgs, sub("\n$", "", conditionMessage(m)))
      invokeRestart("muffleMessage")
    }
  )
  done <- msgs[grepl("\\]$", cli::ansi_strip(msgs))]
  expect_gte(length(done), 3L)
  ends <- cli::ansi_nchar(done, type = "width")
  width <- if (cli::is_utf8_output()) 44L else 50L
  expect_equal(ends, rep(2L + width + 1L + 7L, length(done)))
})

test_that("a narrow console gets no padding", {
  old <- options(
    cli.num_colors = 1,
    cli.progress_show_after = Inf,
    cli.width = 40
  )
  on.exit(options(old), add = TRUE)
  lp <- function(theta) sum(stats::dnorm(theta, c(1, 2), 1, log = TRUE))
  msgs <- character()
  withCallingHandlers(
    inla_vanilla(lp, c(0, 0)),
    message = function(m) {
      msgs <<- c(msgs, sub("\n$", "", conditionMessage(m)))
      invokeRestart("muffleMessage")
    }
  )
  expect_match(msgs, "iterations \\[", all = FALSE)
})
