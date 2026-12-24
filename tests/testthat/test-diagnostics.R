# The diagnostics of a fit (R/diagnostics.R): diagnostics(), the fit-time
# warning, and the stored scans.
#
# One warning, of class inlavanilla_diagnostics_warning, in INLAvaan's words
# and order: the mode shift above 0.1 posterior SDs, NMAD above 0.1, the
# unscanned mass above 0.05, heavy tails (inlavanilla's own), the VB shift
# above 1 SD and the Hessian condition number above 1e8. A healthy fit stays
# silent. diagnostics() returns INLAvaan's global and per-parameter
# diagnostics, computed by the same function as the warning.

# A Poisson regression with two mildly skewed, correlated parameters: healthy
reg_x <- c(-1.75, -1.25, -0.75, -0.25, 0.25, 0.75, 1.25, 1.75)
reg_y <- c(1, 0, 2, 1, 3, 4, 2, 6)
lp_reg <- function(theta) {
  eta <- theta[["intercept"]] + theta[["slope"]] * reg_x
  sum(dpois(reg_y, exp(eta), log = TRUE)) +
    dnorm(theta[["intercept"]], 0, 2, log = TRUE) +
    dnorm(theta[["slope"]], 0, 2, log = TRUE)
}
init_reg <- c(intercept = 0.2, slope = 0.1)

# A Cauchy posterior: far heavier tails than any skew-normal
lp_cauchy <- function(theta) dt(theta[[1]], 1, log = TRUE)

# The parts of the diagnostics of a fit with two healthy parameters, to
# perturb one check at a time
healthy_optim <- list(
  convergence = 0L,
  message = "relative convergence (4)",
  iterations = 5L,
  grad = c(a = 1e-7, b = -2e-7),
  grad_mode = 2e-7,
  hess_cond = 3,
  hess_cond_cor = 3
)
healthy_vb <- list(iterations = 3L, fallback = FALSE, kld_global = 0.03)
healthy <- data.frame(
  mode_shift_sigma = c(1e-7, 2e-7),
  kld = 0.5 * c(0.1, -0.2)^2,
  vb_shift = c(0.01, -0.02),
  vb_shift_sigma = c(0.1, -0.2),
  nmad = c(0.01, 0.02),
  alpha = c(0.5, -0.3),
  unscanned_mass = c(1e-3, 2e-3),
  vb_step_sigma = c(1e-4, 2e-4),
  mean_gap = c(0.01, 0.02),
  gamma1 = c(0, 0),
  tails = c(TRUE, TRUE),
  ridge_bend = c(0.01, 0.02),
  row.names = c("a", "b")
)

dg_of <- function(d = healthy, optim = healthy_optim, vb = healthy_vb) {
  diagnostics_internal(optim, vb, d)
}
problems <- function(..., gaussian = FALSE) {
  diagnostic_problems(dg_of(...), gaussian, advice = inlavanilla_advice)
}
# The warning's message as plain text (no colours, no wrapping), or "" when
# there is none
warning_text <- function(..., gaussian = FALSE, has_grad = TRUE) {
  w <- tryCatch(
    warn_diagnostics(dg_of(...), gaussian, has_grad),
    inlavanilla_diagnostics_warning = identity
  )
  if (inherits(w, "condition")) w[["text"]] else ""
}

test_that("a healthy fit raises no diagnostics warning", {
  expect_no_warning(
    fit <- suppressMessages(inla_vanilla(lp_reg, init_reg)),
    class = "inlavanilla_diagnostics_warning"
  )
  expect_identical(fit$warnings, character())
  expect_length(problems(), 0)
  expect_false(warn_diagnostics(dg_of(), gaussian = FALSE))
})

test_that("a caller words the bullets and the advice with its own arguments", {
  # As INLAvaan words them for its users
  advice <- list(
    grad_gap = "The gradient of the model does not match its log-posterior",
    no_grad = "",
    vb_none = "{.code vb_correction = FALSE}",
    mode_limit = "Raise {.code mode_maxit} in {.fn inlavaan_control}.",
    mode_retry = "Try other starting values with {.arg start}.",
    funnel = "Check the model for a variance that can run to zero.",
    weak_id = "Check that the model is identified."
  )
  o <- healthy_optim
  o$grad <- c(a = 50, b = 0.01)
  o$message <- "iteration limit reached without convergence (10)"
  d <- healthy
  d$mode_shift_sigma[1] <- 2
  d$grad_gap[1] <- 0.5
  d$vb_step_sigma[1] <- 0.3
  bullets <- diagnostic_problems(
    dg_of(d, o),
    gaussian = FALSE,
    has_grad = FALSE,
    advice = advice
  )
  text <- paste(cli::ansi_strip(cli::format_inline(
    paste(bullets, collapse = "\n"),
    .envir = attr(bullets, "envir")
  )))
  expect_match(
    text,
    "The gradient of the model does not match its log-posterior at the mode",
    fixed = TRUE
  )
  expect_match(text, "`vb_correction = FALSE` leaves it out", fixed = TRUE)
  expect_match(
    text,
    "Raise `mode_maxit` in `inlavaan_control()`.",
    fixed = TRUE
  )
  expect_match(
    text,
    "Check the model for a variance that can run to zero.",
    fixed = TRUE
  )
  # An empty no_grad leaves its line out
  expect_no_match(text, "Without a gradient")
  for (word in c("logpost", "vanilla_control", "`grad`")) {
    expect_no_match(text, word, fixed = TRUE)
  }
  # Every entry is needed
  expect_error(
    diagnostic_problems(dg_of(d, o), FALSE, advice = advice[-1]),
    "`advice` must be a list with the entries",
    class = "inlavanilla_error"
  )
})

test_that("each check adds its own line to the warning, in INLAvaan's words", {
  # The mode, with nlminb()'s message and a hint
  o <- healthy_optim
  o$grad <- c(a = 0.5, b = 0.01)
  d <- healthy
  d$mode_shift_sigma[2] <- 0.15
  text <- warning_text(d, o)
  expect_match(
    text,
    paste0(
      "x The optimiser may have stopped short of the posterior mode: the ",
      "gradient there is not zero (max |grad| = 0.5), and one more Newton ",
      "step would move `b` by 0.15 SD.\n",
      "i `nlminb()` says: \"relative convergence (4)\".\n",
      "i Try other starting values, or supply `grad`."
    ),
    fixed = TRUE
  )
  o$message <- "iteration limit reached without convergence (10)"
  expect_match(
    warning_text(d, o),
    "Raise `mode_maxit` or `mode_maxeval` in `vanilla_control()`.",
    fixed = TRUE
  )
  # strictly above the level
  d$mode_shift_sigma[2] <- 0.1
  expect_length(problems(d, o), 0)

  d <- healthy
  d$nmad[1] <- 0.12
  expect_match(
    warning_text(d),
    paste0(
      "x The skew-normal follows the scanned marginal posterior poorly ",
      "(NMAD > 0.1) for `a` (0.12): its credible limits may be off.\n",
      "i Compare with MCMC if these limits matter."
    ),
    fixed = TRUE
  )
  d$nmad[1] <- 0.1
  expect_length(problems(d), 0)

  d <- healthy
  d$unscanned_mass[2] <- 0.06
  expect_match(
    warning_text(d),
    paste0(
      "x The fitted marginal puts more than 0.05 of its mass beyond the ",
      "scanned window (4 SD either side of the mode) for `b` (0.06); its ",
      "credible limits rely on extrapolation."
    ),
    fixed = TRUE
  )

  d <- healthy
  d$tails[2] <- FALSE
  expect_match(
    warning_text(d),
    paste0(
      "x Heavy tails for `b`: the density is still over 5% of its peak 4 SD ",
      "either side of the mode, where the scan ends, so the tails beyond rest ",
      "on the extrapolation of the skew-normal."
    ),
    fixed = TRUE
  )

  # The VB shift names the worst parameter only, as INLAvaan's does
  d <- healthy
  d$vb_shift_sigma <- c(1.2, -3)
  text <- warning_text(d)
  expect_match(
    text,
    paste0(
      "x The VB correction shifted `b` by 3 SD; the Gaussian approximation ",
      "at the mode may be inaccurate."
    ),
    fixed = TRUE
  )
  expect_no_match(text, "`a`")

  # A VB correction that did not settle names the worst parameter, with a
  # hint; strictly above the level, as the mode check
  d <- healthy
  d$vb_step_sigma <- c(0.2, 0.5)
  text <- warning_text(d)
  expect_match(
    text,
    paste0(
      "x The VB correction of the posterior mean did not converge: one more ",
      "step would move `b` by 0.5 SD.\n",
      "i The skew-normal marginals do not depend on it; `vb_correction = \"none\"` leaves ",
      "it out."
    ),
    fixed = TRUE
  )
  expect_no_match(text, "`a`")
  # Without a gradient the hint names the remedy first, and says nothing of
  # it with one
  expect_match(
    warning_text(d, has_grad = FALSE),
    paste0(
      "i Without a gradient the VB mean is approximate on a posterior this ",
      "far from Gaussian; supply `grad` if you can.\n",
      "i The skew-normal marginals do not depend on it"
    ),
    fixed = TRUE
  )
  expect_no_match(warning_text(d), "Without a gradient")
  # Gaussian marginals are centred on the VB mean, so the hint says so
  expect_match(
    warning_text(d, gaussian = TRUE),
    paste0(
      "i The Gaussian marginals are centred on the VB mean; `vb_correction = \"none\"` ",
      "centres them at the mode."
    ),
    fixed = TRUE
  )
  d$vb_step_sigma <- c(0.1, 0.1)
  expect_length(problems(d), 0)

  o <- healthy_optim
  o$hess_cond_cor <- 2e10
  expect_match(
    warning_text(optim = o),
    paste0(
      "^Fit diagnostics flagged 1 potential issue:\n",
      "x The curvature of the posterior at the mode \\(the Hessian\\) is ",
      "nearly singular \\(condition number = 2e\\+10\\), so some parameters ",
      "may be weakly identified\\.\n",
      "i Check that the data or the prior identify every parameter of ",
      "`logpost`\\.\n"
    )
  )
  o$hess_cond_cor <- 1e8
  expect_length(problems(optim = o), 0)
  # The raw condition number is not checked: it depends on the units
  o$hess_cond <- 1e20
  expect_length(problems(optim = o), 0)
  # A fit made before 26.11.24 has the correlation-scale number as hess_cond
  old <- healthy_optim
  old$hess_cond_cor <- NULL
  old$hess_cond <- 2e10
  dg <- dg_of(optim = old)
  expect_identical(dg$global[["hess_cond_cor"]], 2e10)
  expect_identical(dg$global[["hess_cond"]], NA_real_)
  # The bullet and its advice
  expect_identical(names(problems(optim = old)), c("x", "i"))
})

test_that("the VB fallback is recorded, not warned about, as in INLAvaan", {
  vb_fell <- modifyList(healthy_vb, list(fallback = TRUE))
  expect_length(problems(vb = vb_fell), 0)
  expect_identical(dg_of(vb = vb_fell)$global[["vb_fallback"]], 1)
  # A large shift is reported whichever route found it
  d <- healthy
  d$vb_shift_sigma[2] <- -1.5
  bullets <- problems(d, vb = vb_fell)
  expect_length(bullets, 1)
  expect_match(bullets, "The VB correction shifted")
  # No VB correction, no VB check
  d[c("kld", "vb_shift", "vb_shift_sigma", "vb_step_sigma", "mean_gap")] <-
    NA_real_
  expect_length(problems(d, vb = NULL), 0)
})

test_that("a flagged VB bullet names the unscanned parameters that VB moved", {
  # Five parameters. `a` is scanned, and the others are not, as with the hook
  # gaussian_marginals of vanilla_core(): NA for their scan, and a Gaussian
  # marginal centred on the VB mean.
  nm <- c("a", "b", "c", "d", "e")
  o <- modifyList(healthy_optim, list(grad = setNames(rep(1e-7, 5), nm)))
  hooked <- function(shift, step = rep(1e-4, 5)) {
    d <- healthy[rep(1, 5), ]
    rownames(d) <- nm
    d$marginal_scan <- c("linear", NA, NA, NA, NA)
    scan_cols <- c("nmad", "alpha", "unscanned_mass", "mean_gap", "gamma1")
    d[-1, c(scan_cols, "tails", "ridge_bend")] <- NA
    d$vb_shift_sigma <- shift
    d$vb_step_sigma <- step
    d
  }
  lines <- function(d, ...) strsplit(warning_text(d, o, ...), "\n")[[1]]
  about <- function(x) grep("Gaussian marginals of", x, fixed = TRUE)
  gauss_line <- function(names) {
    paste0(
      "i The Gaussian marginals of ",
      names,
      " are centred on the VB mean; `vb_correction = \"none\"` centres them ",
      "at the mode."
    )
  }
  shifted <- "x The VB correction shifted `a` by 1.5 SD"
  unsettled <- "x The VB correction of the posterior mean did not converge: one more step would move"
  no_sn <- paste0(
    "i The skew-normal marginals do not depend on it; ",
    "`vb_correction = \"none\"` leaves it out."
  )

  # A scanned parameter shifted by over 1 SD, and no unscanned parameter over
  # 0.1 SDs in its shift or its step: nothing is added. The level is strict.
  text <- lines(hooked(c(1.5, 0.05, -0.1, 1e-3, 0), c(1e-4, 0.1, 0.02, 0, 0)))
  expect_match(text, shifted, fixed = TRUE, all = FALSE)
  expect_length(about(text), 0L)
  # The same for a scanned parameter that did not settle, whose hint is as
  # in a fit with no unscanned parameter.
  text <- lines(hooked(c(0.5, 0.05, -0.1, 1e-3, 0), c(0.5, 0.1, 0.02, 0, 0)))
  at <- grep(unsettled, text, fixed = TRUE)
  expect_identical(text[[at]], paste(unsettled, "`a` by 0.5 SD."))
  expect_identical(text[[at + 1L]], no_sn)
  expect_length(about(text), 0L)

  # Some moved and some did not: the line follows the bullet and names only
  # those that moved, the largest shift first, whatever its sign.
  text <- lines(hooked(c(1.5, 0.05, -0.3, 0.2, 0.9)))
  at <- grep(shifted, text, fixed = TRUE)
  expect_identical(text[[at + 1L]], gauss_line("`e`, `c`, `d`"))
  expect_length(about(text), 1L)
  # At most three are named
  text <- lines(hooked(c(1.5, 0.2, -0.3, 0.4, 0.9)))
  expect_identical(
    text[[about(text)]],
    gauss_line("`e`, `d`, `c` and 1 other")
  )

  # A parameter is also affected through its step still to go alone, and the
  # larger of its shift and its step orders it. The line comes after the hint
  # of the bullet.
  text <- lines(hooked(c(0.5, 0.2, 0.01, -0.4, 0), c(1e-4, 1e-4, 0.3, 0.6, 0)))
  at <- grep(unsettled, text, fixed = TRUE)
  expect_identical(text[[at]], paste(unsettled, "`d` by 0.6 SD."))
  expect_identical(text[[at + 1L]], no_sn)
  expect_identical(text[[at + 2L]], gauss_line("`d`, `c`, `b`"))
  expect_length(grep(shifted, text, fixed = TRUE), 0L)
  # A scanned parameter that did not settle, and one unscanned parameter
  # affected through its step.
  text <- lines(hooked(c(0.5, 0, 0, 0, 0), c(0.5, 0, 0.3, 0, 0)))
  expect_identical(text[[about(text)]], gauss_line("`c`"))
  # The step counts wherever it is recorded, also after the solve of a failed
  # one-step check, where no bullet says that the correction did not settle.
  solved <- modifyList(healthy_vb, list(solve = TRUE))
  d <- hooked(c(1.5, 0.01, 0, 0, 0), c(0.3, 0.3, 0.1, 0, 0))
  text <- lines(d, vb = solved)
  expect_length(grep(unsettled, text, fixed = TRUE), 0L)
  at <- grep(shifted, text, fixed = TRUE)
  expect_identical(text[[at + 1L]], gauss_line("`b`"))

  # Both VB bullets flagged: the line appears once, after the first of them
  text <- lines(hooked(c(1.5, 0.05, -0.3, 0, 0), c(0.5, 0, 0, 0, 0.2)))
  at <- grep(unsettled, text, fixed = TRUE)
  expect_identical(text[[at + 2L]], gauss_line("`c`, `e`"))
  expect_gt(grep(shifted, text, fixed = TRUE), at + 2L)
  expect_length(about(text), 1L)
  # Both flagged, and no unscanned parameter moved
  text <- lines(hooked(c(1.5, 0.05, -0.1, 0, 0), c(0.5, 0, 0, 0, 0.1)))
  expect_length(grep(unsettled, text, fixed = TRUE), 1L)
  expect_length(grep(shifted, text, fixed = TRUE), 1L)
  expect_length(about(text), 0L)

  # A check that did not run affects no parameter: after a one step that
  # passed its check there is no step still to go.
  text <- lines(hooked(c(1.5, 0.05, -0.1, 0, 0), rep(NA_real_, 5)))
  expect_match(text, shifted, fixed = TRUE, all = FALSE)
  expect_length(about(text), 0L)
  text <- lines(hooked(c(1.5, 0.05, -0.3, 0, 0), rep(NA_real_, 5)))
  expect_identical(text[[about(text)]], gauss_line("`c`"))
  # Nor does a shift that is NA, where a value that is not finite does, and
  # comes before the finite ones.
  text <- lines(hooked(
    c(1.5, NA, 0.3, NaN, 0.05),
    c(1e-4, 0.05, NA, 1e-4, Inf)
  ))
  expect_identical(text[[about(text)]], gauss_line("`d`, `e`, `c`"))
  text <- lines(hooked(c(1.5, NA, 0.3, NA, 0.05), c(1e-4, 0.05, NA, NA, 0.2)))
  expect_identical(text[[about(text)]], gauss_line("`c`, `e`"))

  # A fit with Gaussian marginals throughout has its own wording, and a fit
  # with no record of its scans has no such line.
  d <- hooked(c(1.5, 0.05, -0.3, 0.2, 0.9), c(0.5, 0, 0, 0, 0))
  d$marginal_scan <- NA_character_
  text <- lines(d, gaussian = TRUE)
  expect_match(
    text,
    "i The Gaussian marginals are centred on the VB mean",
    fixed = TRUE,
    all = FALSE
  )
  expect_length(about(text), 0L)
  d$marginal_scan <- NULL
  expect_length(about(lines(d)), 0L)
})

test_that("lists name at most three parameters, worst first, with values where the check has one", {
  # Five parameters, one of them named with braces, which must not be read
  # as cli markup
  nm <- c("p1", "b{1}", "p3", "p4", "p5")
  d <- healthy[rep(1, 5), ]
  rownames(d) <- nm
  o <- modifyList(healthy_optim, list(grad = setNames(rep(1e-7, 5), nm)))
  d$nmad <- c(0.2, 0.5, 0.01, 0.3, 0.15)
  d$unscanned_mass <- c(0.06, 0.01, 0.01, 0.01, 0.07)
  d$tails <- c(TRUE, FALSE, TRUE, FALSE, TRUE)
  text <- warning_text(d, o)
  expect_match(
    text,
    "for `b{1}` (0.50), `p4` (0.30), `p1` (0.20) and 1 other:",
    fixed = TRUE
  )
  expect_match(text, "for `p5` (0.07), `p1` (0.06); its", fixed = TRUE)
  expect_match(text, "Heavy tails for `b{1}`, `p4`: the", fixed = TRUE)
  d$nmad <- rep(0.2, 5)
  expect_match(
    warning_text(d, o),
    "for `p1` (0.20), `b{1}` (0.20), `p3` (0.20) and 2 others:",
    fixed = TRUE
  )
})

test_that("every problem at once gives one warning, in INLAvaan's order", {
  o <- healthy_optim
  o$grad <- c(a = 2, b = 0)
  o$hess_cond_cor <- 1e9
  d <- healthy
  d$mode_shift_sigma[1] <- 0.5
  d$tails[1] <- FALSE
  d$nmad[1] <- 0.2
  d$unscanned_mass[1] <- 0.3
  d$vb_shift_sigma[1] <- 2
  d$vb_step_sigma[2] <- 0.4
  bullets <- problems(d, o)
  expect_identical(
    names(bullets),
    c("x", "i", "i", "x", "i", "x", "i", "x", "x", "x", "x", "i")
  )
  text <- warning_text(d, o)
  lines <- strsplit(text, "\n")[[1]]
  expect_identical(lines[1], "Fit diagnostics flagged 7 potential issues:")
  # each line shows its own value, in INLAvaan's order, with the VB check of
  # inlavanilla's own after the mode, the other half of converged
  patterns <- c(
    "^x The optimiser may have stopped short of the posterior mode: .* by 0.5 SD",
    "^i `nlminb\\(\\)` says",
    "^i Try other starting values",
    "^x The VB correction of the posterior mean did not converge: .* `b` by 0.4 SD",
    "^i The skew-normal marginals do not depend on it",
    "^x The skew-normal follows the scanned marginal posterior poorly .* `a` \\(0.20\\)",
    "^i Compare with MCMC if these limits matter",
    "^x The fitted marginal puts .* `a` \\(0.30\\)",
    "^x Heavy tails for `a`",
    "^x The VB correction shifted `a` by 2 SD",
    "^x The curvature of the posterior at the mode \\(the Hessian\\) is nearly singular \\(condition number = 1e\\+09\\)",
    "^i Check that the data or the prior identify every parameter",
    "^i List what is flagged with `diagnostics\\(fit, type = \"flagged\"\\)`; `vignette\\(\"diagnostics\", package = \"inlavanilla\"\\)` explains each check\\.$"
  )
  for (pattern in patterns) {
    expect_length(grep(pattern, lines), 1)
  }
  expect_identical(
    vapply(patterns, function(p) grep(p, lines)[1], 1L, USE.NAMES = FALSE),
    2:14
  )
})

test_that("a mode that ran off, or far from the mass, adds the funnel hint once", {
  hint <- "^i The mode may be far from the posterior mass"
  hints <- function(...) {
    sum(grepl(hint, strsplit(warning_text(...), "\n")[[1]]))
  }
  # A Newton step over 1 SD, with the mode's own bullets before the hint
  d <- healthy
  d$mode_shift_sigma[2] <- 5
  o <- healthy_optim
  o$grad <- c(a = 0.5, b = 3)
  lines <- strsplit(warning_text(d, o), "\n")[[1]]
  expect_identical(grep(hint, lines), grep("^i Try other starting", lines) + 1L)
  # Nearly all of a marginal's mass beyond its scan, the mode check passed
  d <- healthy
  d$unscanned_mass[1] <- 0.95
  expect_identical(hints(d), 1L)
  # Both at once: still one line
  d$mode_shift_sigma[2] <- 5
  expect_identical(hints(d, o), 1L)
  # Near misses get no hint
  d <- healthy
  d$mode_shift_sigma[2] <- 0.5
  d$unscanned_mass[1] <- 0.6
  expect_identical(hints(d, o), 0L)
})

test_that("a random-intercept funnel gets the funnel hint", {
  # Poisson counts in 8 groups of 4 with the random intercepts in logpost
  # (lab/bend-screen.R). The joint log-posterior rises as log_tau falls with
  # every u at zero, up to log_tau = -32, where the prior stops it.
  set.seed(3)
  u <- rnorm(8, 0, 0.7)
  grp <- rep(1:8, each = 4)
  y <- rpois(32, exp(0.8 + u[grp]))
  lp <- function(theta) {
    uu <- theta[-(1:2)]
    sum(dpois(y, exp(theta[[1L]] + uu[grp]), log = TRUE)) +
      sum(dnorm(uu, 0, exp(theta[[2L]]), log = TRUE)) +
      dnorm(theta[[1L]], 0, 5, log = TRUE) +
      dnorm(theta[[2L]], 0, 2, log = TRUE)
  }
  init <- setNames(numeric(10), c("b0", "log_tau", paste0("u", 1:8)))
  fit <- inla_vanilla(lp, init, transform = FALSE, silent = TRUE)
  expect_lt(fit$mode[["log_tau"]], -20) # observed -29.5
  # The check of the one step is flagged too, in a warning of its own
  expect_match(
    fit$warnings,
    "integrate them out of `logpost`",
    fixed = TRUE,
    all = FALSE
  )
})

test_that("the ridge bend and the mean gap are flagged by summary() but never warn", {
  d <- healthy
  d$ridge_bend[1] <- 0.5
  d$mean_gap[2] <- -0.3
  expect_length(problems(d), 0)
  expect_identical(warning_text(d), "")
  flags <- check_flags(dg_of(d), gaussian = FALSE)
  expect_identical(names(flags)[flags], c("ridge_bend", "mean_gap"))
})

test_that("a value that is not finite is flagged; a check that did not run is not", {
  d <- healthy
  d$nmad[2] <- NaN
  expect_match(warning_text(d), "(NMAD > 0.1) for `b` (NaN)", fixed = TRUE)
  d <- healthy
  d$mode_shift_sigma[1] <- NA
  expect_match(warning_text(d), "would move `a` by NA SD")

  # Gaussian marginals: no scans, so only the mode, Hessian and VB checks
  d <- healthy
  d[c("nmad", "alpha", "unscanned_mass", "gamma1", "tails", "ridge_bend")] <- NA
  d$mean_gap <- NA_real_
  expect_length(problems(d, gaussian = TRUE), 0)
  d$vb_shift_sigma[1] <- 3
  expect_length(problems(d, gaussian = TRUE), 1)
})

test_that("a heavy-tailed posterior warns once at the end of the fit", {
  w <- expect_warning(
    fit <- suppressMessages(inla_vanilla(lp_cauchy, c(theta = 0.1))),
    class = "inlavanilla_diagnostics_warning"
  )
  expect_s3_class(w, "inlavanilla_warning")
  text <- cli::ansi_strip(conditionMessage(w))
  expect_match(text, "Heavy tails for `theta`")
  expect_match(
    text,
    "follows the scanned marginal posterior poorly \\(NMAD > 0.1\\)"
  )
  expect_length(fit$warnings, 1)
  expect_match(fit$warnings, "^Fit diagnostics flagged 2 potential issues:")

  # silent = TRUE: recorded, not signalled
  expect_silent(fit <- inla_vanilla(lp_cauchy, c(theta = 0.1), silent = TRUE))
  expect_identical(
    gsub("\\s+", " ", fit$warnings),
    gsub("\\s+", " ", text)
  )
})

test_that("an ill-conditioned Hessian warns, whatever the units", {
  # y ~ N(a + b, 1) with N(0, tau^2) priors: only a + b is identified, and
  # the condition number of the Hessian, with each parameter in posterior-SD
  # units, is 2 n tau^2 + 1. Observed: 2.000003e10 against 2e10 + 1.
  y <- qnorm(ppoints(100))
  lp <- function(theta, tau) {
    sum(dnorm(y, theta[[1]] + theta[[2]], 1, log = TRUE)) +
      sum(dnorm(theta, 0, tau, log = TRUE))
  }
  gr <- function(theta, tau) sum(y - theta[[1]] - theta[[2]]) - theta / tau^2
  w <- expect_warning(
    fit <- suppressMessages(
      inla_vanilla(lp, c(a = 0, b = 0), grad = gr, tau = 1e4)
    ),
    class = "inlavanilla_diagnostics_warning"
  )
  expect_match(conditionMessage(w), "the Hessian\\) is nearly singular")
  expect_equal(
    fit$diagnostics$optim$hess_cond_cor,
    2 * 100 * 1e4^2 + 1,
    tolerance = 1e-4
  )
  expect_identical(
    diagnostics(fit)[["hess_cond_cor"]],
    fit$diagnostics$optim$hess_cond_cor
  )
  # The two parameters have the same SD, so the raw number is the same, to
  # the accuracy of the smallest eigenvalue at a condition number of 2e10:
  # about 2e10 times the machine epsilon, 4e-6 relative, which differs
  # between the BLAS of each platform.
  expect_equal(
    fit$diagnostics$optim$hess_cond,
    fit$diagnostics$optim$hess_cond_cor,
    tolerance = 1e-4
  )
  expect_identical(
    diagnostics(fit)[["hess_cond"]],
    fit$diagnostics$optim$hess_cond
  )
  # A fit saved before 26.11.24 had the scale-free number alone, as
  # hess_cond. diagnostics() takes the raw one from the covariance
  old <- fit
  old$diagnostics$optim$hess_cond <- old$diagnostics$optim$hess_cond_cor
  old$diagnostics$optim$hess_cond_cor <- NULL
  expect_identical(
    diagnostics(old)[["hess_cond_cor"]],
    fit$diagnostics$optim$hess_cond_cor
  )
  expect_equal(
    diagnostics(old)[["hess_cond"]],
    fit$diagnostics$optim$hess_cond,
    tolerance = 1e-6
  )
  fit <- inla_vanilla(lp, c(a = 0, b = 0), grad = gr, tau = 1, silent = TRUE)
  expect_equal(fit$diagnostics$optim$hess_cond_cor, 201, tolerance = 1e-4)

  # Independent parameters with posterior SDs 1e-5 and 1e3: the raw condition
  # number, INLAvaan's, is 1e16, but in posterior-SD units it is 1, and the
  # fit does not warn
  lp2 <- function(theta) {
    dnorm(theta[[1]], 0, 1e-5, log = TRUE) +
      dnorm(theta[[2]], 0, 1e3, log = TRUE)
  }
  expect_no_warning(
    fit <- inla_vanilla(lp2, c(a = 1e-6, b = 10), silent = TRUE)
  )
  expect_identical(fit$warnings, character())
  expect_equal(fit$diagnostics$optim$hess_cond_cor, 1, tolerance = 1e-6)
  expect_equal(fit$diagnostics$optim$hess_cond, 1e16, tolerance = 1e-4)
})

test_that("the mode shift is INLAvaan's Newton step in posterior SDs", {
  # A correlated Gaussian, rho = 0.999, with the "mode" off by 1e-3 along
  # the narrow direction: INLAvaan's |Sigma g| / sd is small, while the
  # whitened gradient, which decides the restart, is not
  rho <- 0.999
  S <- matrix(c(1, rho, rho, 1), 2)
  P <- solve(S)
  lp <- function(x) -0.5 * sum(x * (P %*% x))
  gr <- function(x) -as.numeric(P %*% x)
  off <- c(1, -1) * 1e-3 / sqrt(2)
  lap <- laplace_at(lp, gr, off, lp(off), c("a", "b"))
  g <- gr(off)
  expect_equal(
    unname(lap$mode_shift),
    abs(as.numeric(lap$Sigma %*% g)) / unname(sqrt(diag(lap$Sigma))),
    tolerance = 1e-8
  )
  expect_equal(unname(lap$mode_shift), abs(off), tolerance = 1e-4)
  expect_gt(lap$grad_mode, 10 * max(lap$mode_shift))

  # With one parameter the two agree
  lp1 <- function(x) dnorm(x[[1]], 1, 2, log = TRUE)
  lap <- laplace_at(lp1, NULL, 1.3, lp1(1.3), "a")
  expect_equal(unname(lap$mode_shift), lap$grad_mode, tolerance = 1e-8)

  # At an accurate mode it is close to 0 (observed 7e-7, from finite
  # differences)
  fit <- inla_vanilla(lp_reg, init_reg, silent = TRUE)
  expect_lt(max(fit$diagnostics$marginals$mode_shift_sigma), 1e-4)
})

test_that("diagnostics() returns INLAvaan's diagnostics, in its order", {
  fit <- inla_vanilla(lp_reg, init_reg, silent = TRUE)
  g <- diagnostics(fit)
  expect_s3_class(g, "inla_vanilla_diagnostics")
  expect_identical(
    names(g),
    c(
      "npar",
      "converged",
      "iterations",
      "grad_inf",
      "grad_inf_rel",
      "grad_l2",
      "mode_shift_max",
      "hess_cond",
      "hess_cond_cor",
      "vb_applied",
      "vb_shift_max",
      "vb_kld_global",
      "kld_max",
      "kld_mean",
      "nmad_max",
      "nmad_mean",
      "unscanned_mass_max",
      "grad_gap_max",
      "vb_fallback",
      "vb_step_max",
      "vb_lhat",
      "vb_j0",
      "vb_j1",
      "vb_solve",
      "mean_gap_max",
      "ridge_bend_max",
      "n_heavy_tails"
    )
  )
  expect_identical(diagnostics(fit, type = "global"), g)
  p <- diagnostics(fit, type = "param")
  expect_s3_class(p, "inla_vanilla_diagnostics_param")
  expect_identical(
    names(p),
    c(
      "names",
      "grad",
      "grad_abs",
      "grad_rel",
      "mode_shift_sigma",
      "kld",
      "vb_shift",
      "vb_shift_sigma",
      "nmad",
      "alpha",
      "unscanned_mass",
      "grad_gap",
      "vb_step_sigma",
      "mean_gap",
      "gamma1",
      "tails",
      "ridge_bend"
    )
  )
  expect_identical(p$names, names(init_reg))
  expect_identical(diagnostics(fit, type = "par"), p)

  # The definitions: INLAvaan's, from what the fit stores
  d <- fit$diagnostics$marginals
  grad <- fit$diagnostics$optim$grad
  expect_identical(g[["npar"]], 2)
  expect_identical(
    g[["converged"]],
    as.numeric(fit$diagnostics$optim$convergence == 0)
  )
  expect_identical(g[["grad_inf"]], max(abs(grad)))
  expect_identical(
    g[["grad_inf_rel"]],
    max(abs(grad) / (abs(fit$mean_vb) + 1e-6))
  )
  expect_identical(g[["grad_l2"]], sqrt(sum(grad^2)))
  expect_identical(g[["mode_shift_max"]], max(d$mode_shift_sigma))
  expect_identical(g[["vb_kld_global"]], fit$diagnostics$vb$kld_global)
  expect_equal(g[["vb_kld_global"]], fit$logml - fit$logml_laplace)
  expect_identical(g[["vb_shift_max"]], max(abs(d$vb_shift_sigma)))
  expect_identical(g[["kld_max"]], max(d$kld))
  expect_identical(g[["kld_mean"]], mean(d$kld))
  expect_identical(g[["nmad_max"]], max(d$nmad))
  expect_identical(g[["nmad_mean"]], mean(d$nmad))
  expect_identical(g[["mean_gap_max"]], max(abs(d$mean_gap)))
  expect_identical(g[["vb_fallback"]], 0)
  expect_identical(g[["unscanned_mass_max"]], max(d$unscanned_mass))
  expect_identical(g[["ridge_bend_max"]], max(d$ridge_bend))
  expect_identical(g[["n_heavy_tails"]], 0)
  expect_equal(p$grad, unname(grad))
  expect_equal(p$grad_abs, abs(unname(grad)))
  expect_equal(
    p$grad_rel,
    abs(unname(grad)) / (abs(unname(fit$mean_vb)) + 1e-6)
  )
  # n_heavy_tails counts the parameters, rather than saying whether any is
  expect_identical(dg_of()$global[["n_heavy_tails"]], 0)
  d2 <- healthy
  d2$tails <- c(FALSE, FALSE)
  expect_identical(dg_of(d2)$global[["n_heavy_tails"]], 2)

  # Gaussian marginals have no scans, so their diagnostics are NA
  fit_n <- inla_vanilla(
    lp_reg,
    init_reg,
    marginal_method = "gaussian",
    silent = TRUE
  )
  g_n <- diagnostics(fit_n)
  for (nm in c(
    "nmad_max",
    "nmad_mean",
    "unscanned_mass_max",
    "ridge_bend_max",
    "n_heavy_tails"
  )) {
    expect_identical(g_n[[nm]], NA_real_, label = nm)
  }
  p_n <- diagnostics(fit_n, type = "param")
  for (col in c(
    "nmad",
    "alpha",
    "unscanned_mass",
    "gamma1",
    "tails",
    "ridge_bend"
  )) {
    expect_true(all(is.na(p_n[[col]])), label = col)
  }
  expect_false(anyNA(p_n$vb_shift_sigma))
  for (col in setdiff(names(p), c("names", "grad", "grad_abs", "grad_rel"))) {
    expect_identical(p[[col]], d[[col]])
  }
  # The gradient is that of minus logpost at the mode: finite differences
  # here, the user's gradient when there is one
  gr_reg <- function(theta) {
    eta <- theta[["intercept"]] + theta[["slope"]] * reg_x
    res <- reg_y - exp(eta)
    c(sum(res), sum(reg_x * res)) - theta / 4
  }
  fit_g <- inla_vanilla(lp_reg, init_reg, grad = gr_reg, silent = TRUE)
  expect_equal(
    unname(fit_g$diagnostics$optim$grad),
    -unname(gr_reg(fit_g$mode)),
    tolerance = 1e-12
  )
  # Away from the mode the finite differences are checked against the
  # analytic gradient, sign and size
  fit_off <- inla_vanilla(
    lp_reg,
    init_reg,
    silent = TRUE,
    control = list(nlminb = list(iter.max = 1))
  )
  expect_gt(max(abs(fit_off$diagnostics$optim$grad)), 1)
  expect_equal(
    unname(fit_off$diagnostics$optim$grad),
    -unname(gr_reg(fit_off$mode)),
    tolerance = 1e-4
  )

  expect_error(
    diagnostics(fit, type = "everything"),
    "`type` must be one of \"global\", \"param\", or \"flagged\"",
    class = "inlavanilla_error"
  )
})

test_that("diagnostics() prints in INLAvaan's formats", {
  testthat::local_reproducible_output(width = 80)
  fit <- inla_vanilla(lp_reg, init_reg, vb_correction = "full", silent = TRUE)
  g <- diagnostics(fit)
  out <- capture_output(res <- withVisible(print(g)))
  expect_false(res$visible)
  expect_identical(res$value, g)
  # Counts as integers, the gradient norms and wide-ranging quantities in
  # scientific notation, the rest to four decimals
  fmt <- function(nm) {
    lines <- strsplit(out, "\n")[[1]]
    i <- grep(paste0("(^| )", nm, "( |$)"), lines)
    heads <- strsplit(trimws(lines[i]), " +")[[1]]
    vals <- strsplit(trimws(lines[i + 1]), " +")[[1]]
    vals[match(nm, heads)]
  }
  expect_identical(fmt("npar"), "2")
  expect_identical(
    fmt("iterations"),
    as.character(fit$diagnostics$optim$iterations)
  )
  expect_match(fmt("grad_inf"), "^[0-9]\\.[0-9]{2}e[-+][0-9]{2}$")
  expect_match(fmt("hess_cond"), "^[0-9]\\.[0-9]{2}e[-+][0-9]{2}$")
  expect_match(fmt("unscanned_mass_max"), "^[0-9]\\.[0-9]{2}e[-+][0-9]{2}$")
  expect_match(fmt("mode_shift_max"), "^[0-9]\\.[0-9]{2}e[-+][0-9]{2}$")
  expect_match(fmt("vb_step_max"), "^[0-9]\\.[0-9]{2}e[-+][0-9]{2}$")
  expect_match(fmt("nmad_max"), "^0\\.[0-9]{4}$")
  expect_identical(fmt("n_heavy_tails"), "0")
  expect_identical(fmt("vb_fallback"), "0")

  # The table rounds to four decimals, but keeps three significant figures
  # of the unscanned mass, which is below the fourth decimal when healthy
  p <- diagnostics(fit, type = "param")
  out <- capture_output(res <- withVisible(print(p)))
  expect_identical(res$value, p)
  expect_match(out, "unscanned_mass")
  expect_match(out, format(signif(p$unscanned_mass[1], 3)), fixed = TRUE)

  # Missing values print as NA
  fit <- inla_vanilla(lp_reg, init_reg, vb_correction = "none", silent = TRUE)
  out <- capture_output(print(diagnostics(fit)))
  expect_match(out, "NA")
})

test_that("diagnostics(type = \"flagged\") has a row per flagged parameter", {
  fit <- inla_vanilla(lp_reg, init_reg, silent = TRUE)
  # A fit with no flags gives no rows
  none <- diagnostics(fit, type = "flagged")
  expect_s3_class(
    none,
    c("inla_vanilla_diagnostics_flagged", "data.frame"),
    exact = TRUE
  )
  expect_identical(nrow(none), 0L)
  expect_identical(names(none), "names")
  expect_identical(capture_output(print(none)), "No flagged parameters.")

  # The flagged rows and columns of type = "param", with the values that are
  # not flagged too
  one <- fit
  one$diagnostics$marginals$ridge_bend <- c(0.1, 0.5)
  one$diagnostics$marginals$mean_gap <- c(0.02, -0.3)
  x <- diagnostics(one, type = "flagged")
  expect_identical(
    as.list(x),
    list(names = "slope", ridge_bend = 0.5, mean_gap = -0.3)
  )
  one$diagnostics$marginals$nmad <- c(0.2, 0.01)
  x <- diagnostics(one, type = "flagged")
  p <- diagnostics(one, type = "param")
  expect_identical(names(x), c("names", "nmad", "ridge_bend", "mean_gap"))
  expect_identical(as.list(x), as.list(p)[names(x)])

  # A flagged check of the whole fit adds a last row, so a flagged fit always
  # has one
  whole <- fit
  whole$diagnostics$optim$hess_cond_cor <- 1e9
  x <- diagnostics(whole, type = "flagged")
  expect_identical(as.list(x), list(names = NA_character_, hess_cond_cor = 1e9))
  whole$diagnostics$vb$solve <- TRUE
  whole$diagnostics$marginals$tails[1] <- FALSE
  x <- diagnostics(whole, type = "flagged")
  expect_identical(
    as.list(x),
    list(
      names = c("intercept", NA),
      vb_solve = c(NA, 1),
      hess_cond_cor = c(NA, 1e9),
      tails = c(FALSE, NA)
    )
  )

  # Gaussian marginals have no scans to flag
  fit_n <- inla_vanilla(
    lp_reg,
    init_reg,
    marginal_method = "gaussian",
    silent = TRUE
  )
  expect_identical(nrow(diagnostics(fit_n, type = "flagged")), 0L)
})

test_that("the flagged table agrees with the flags of summary()", {
  # A check that is added to param_flags() must be added to flag_levels() too.
  # Here each one is flagged on its own.
  checks <- colnames(param_flags(dg_of(), gaussian = FALSE))
  expect_setequal(names(flag_levels()), c(checks, "vb_solve", "hess_cond_cor"))
  expect_length(check_flags(dg_of(), gaussian = FALSE), length(flag_levels()))
  for (check in checks) {
    for (bad in list(if (check == "tails") FALSE else 1e3, NaN)) {
      if (check == "tails" && is.nan(bad)) {
        next
      }
      d <- healthy
      d$grad_gap <- 0
      d[[check]][2] <- bad
      x <- flagged_params(dg_of(d), gaussian = FALSE)
      expect_identical(names(x), c("names", check))
      expect_identical(x$names, "b", label = check)
      expect_true(all(flagged_cells(x)), label = check)
    }
  }

  # The flagged cells are found from the values, also in some of the rows
  d <- healthy
  d$grad_gap <- c(0.5, 0)
  d$ridge_bend <- c(0.2, 3)
  d$mean_gap <- c(-0.2, 0.1)
  dg <- dg_of(d)
  x <- flagged_params(dg, gaussian = FALSE)
  flags <- param_flags(dg, gaussian = FALSE)[, names(x)[-1]]
  expect_identical(flagged_cells(x), flags)
  expect_identical(flagged_cells(x[2, ]), flags[2, , drop = FALSE])

  # The ridge bend of a parameter scanned at its conditional modes is not a
  # check, so it is left out
  d$marginal_scan <- c("linear", "laplace")
  d$ridge_bend <- c(2, 3)
  d$nmad <- c(0.01, 0.2)
  x <- flagged_params(dg_of(d), gaussian = FALSE)
  expect_identical(x$ridge_bend, c(2, NA))
  expect_identical(unname(flagged_cells(x)[, "ridge_bend"]), c(TRUE, FALSE))
})

test_that("the flagged table prints as print() does, with flagged values bold", {
  testthat::local_reproducible_output(width = 80)
  d <- healthy
  d$tails[1] <- FALSE
  d$mean_gap <- c(-0.31234, 0.02)
  d$ridge_bend[2] <- 1.5
  d$unscanned_mass <- c(0.0004, 0.0612)
  o <- healthy_optim
  o$hess_cond_cor <- 2e10
  x <- flagged_params(dg_of(d, o), gaussian = FALSE)
  out <- capture_output(res <- withVisible(print(x)))
  expect_false(res$visible)
  expect_identical(res$value, x)
  # The same decimals down a column, more of them for the lower level of the
  # unscanned mass, and nothing where a check has no value
  expect_identical(
    trimws(strsplit(out, "\n")[[1]], "right"),
    c(
      "               hess_cond_cor  unscanned_mass  tails  ridge_bend  mean_gap",
      "1 a                                    0.000  heavy        0.01     -0.31",
      "2 b                                    0.061     ok        1.50      0.02",
      "3 (whole fit)          2e+10",
      "",
      "i Flagged: hess_cond_cor > 1e+08, unscanned_mass > 0.05, heavy tails,",
      "  ridge_bend > 0.25, |mean_gap| > 0.1."
    )
  )

  # The flagged values, and only those, are bold, with the spaces that pad them
  local({
    old <- options(cli.num_colors = 256L)
    on.exit(options(old))
    styled <- capture_output(print(x))
    bold <- function(text) cli::style_bold(col_fail(text))
    for (text in c("heavy", "-0.31", " 1.50", " 0.061", "2e+10")) {
      expect_match(styled, bold(text), fixed = TRUE, label = text)
    }
    expect_no_match(styled, bold("ok"), fixed = TRUE)
    expect_identical(cli::ansi_strip(styled), out)
  })

  # Some of the rows still print as such a table, and other columns as a data
  # frame
  expect_match(capture_output(print(x[1, ])), "i Flagged: ", fixed = TRUE)
  expect_no_match(capture_output(print(x["ridge_bend"])), "Flagged")
})

test_that("diagnostics() of other objects is an error, or INLAvaan's", {
  expect_error(
    diagnostics(1:3),
    "There is no `diagnostics\\(\\)` method for an integer vector",
    class = "inlavanilla_error"
  )
  # An S4 object is passed on to INLAvaan's diagnostics() when INLAvaan is
  # loaded, with its arguments; anything else is not
  s4 <- asS4(structure(list(), class = "not_inlavaan"))
  local({
    local_mocked_bindings(
      inlavaan_diagnostics = function() function(object, ...) list(object, ...)
    )
    expect_identical(diagnostics(s4, "param"), list(s4, "param"))
    expect_error(diagnostics(1:3), class = "inlavanilla_error")
  })
  # Without INLAvaan, an S4 object is an error too
  skip_if(isNamespaceLoaded("INLAvaan"))
  expect_error(
    diagnostics(asS4(structure(list(), class = "not_inlavaan"))),
    "There is no `diagnostics\\(\\)` method",
    class = "inlavanilla_error"
  )
})

test_that("the stored scans reproduce the NMAD of each skew-normal fit", {
  # NMAD is the largest gap between the corrected scan, scaled to a peak of
  # 1, and the fitted skew-normal on the scan coordinate (INLAvaan's
  # sn_fit plot draws both); recomputed here from fit$scan
  fit <- inla_vanilla(lp_reg, init_reg, silent = TRUE)
  expect_identical(fit$scan$z, seq(-4, 4, length.out = 21))
  expect_identical(dim(fit$scan$logpost), c(21L, 2L))
  expect_identical(colnames(fit$scan$logpost), names(init_reg))
  expect_identical(names(fit$scan$logC), names(init_reg))
  # The scan passes through the mode
  expect_identical(
    unname(fit$scan$logpost[11, 1]),
    lp_reg(fit$mode)
  )
  nmad_from_scan <- function(fit) {
    d <- fit$diagnostics$marginals
    sds <- sqrt(diag(fit$cov))
    z <- fit$scan$z
    vapply(
      seq_len(nrow(d)),
      function(j) {
        y <- fit$scan$logpost[, j] + d$gamma1[j] * z
        y <- y - max(y)
        fitted <- dsnorm(
          z,
          (fit$sn[j, "xi"] - fit$mode[[j]]) / sds[[j]],
          fit$sn[j, "omega"] / sds[[j]],
          fit$sn[j, "alpha"],
          logC = fit$scan$logC[[j]]
        )
        max(abs(exp(y) - fitted))
      },
      numeric(1)
    )
  }
  expect_equal(
    nmad_from_scan(fit),
    fit$diagnostics$marginals$nmad,
    tolerance = 1e-10
  )
  # The same with another grid, and with a gradient
  gr_reg <- function(theta) {
    eta <- theta[["intercept"]] + theta[["slope"]] * reg_x
    res <- reg_y - exp(eta)
    c(sum(res), sum(reg_x * res)) - theta / 4
  }
  fit <- inla_vanilla(
    lp_reg,
    init_reg,
    grad = gr_reg,
    silent = TRUE,
    control = list(n_grid = 9)
  )
  expect_identical(fit$scan$z, seq(-4, 4, by = 1))
  expect_equal(
    nmad_from_scan(fit),
    fit$diagnostics$marginals$nmad,
    tolerance = 1e-10
  )
})
