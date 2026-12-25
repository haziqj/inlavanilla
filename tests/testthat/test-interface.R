# Tests of the user interface of inla_vanilla() and of its S3 methods: input
# validation, the checks of an analytic gradient, parameter names, arguments
# passed through `...`, log-posteriors that fail or are not finite away from
# the mode, improper posteriors and an unreached mode, progress messages, and
# the print(), summary(), coef() and plot() methods.
#
# The package raises its errors and warnings with abort() and warn()
# (R/utils.R), which give them the classes "inlavanilla_error" and
# "inlavanilla_warning"; the tests ask for those classes, so that an error
# from base R deep inside the code does not pass for a validation message.
#
# Ground truth, where a test needs one, is closed form: Gaussian posteriors,
# where the skew-normal marginals should be exact, a gamma posterior written
# on its natural scale, the gamma-Poisson model on the log scale, and a
# truncated normal; the Poisson regression behind the printed output is
# checked against a 2D grid. Tolerances on the approximate (non-Gaussian)
# cases were calibrated by printing the actual errors first; each comment
# states the observed value. The plots are checked through the display list
# that grDevices::recordPlot() keeps of the low-level graphics calls.

# Models ----------------------------------------------------------------------

# A Gaussian log-posterior with every mean equal to 1 and unit variances.
lp_gauss <- function(theta) -0.5 * sum((theta - 1)^2)
gr_gauss <- function(theta) -(theta - 1)

# y_i ~ Poisson(lambda), lambda ~ Gamma(a0, b0), on theta = log(lambda), with
# the Jacobian. Exactly lambda | y ~ Gamma(A, B) with A = a0 + sum(y) and
# B = b0 + n, so the mode of theta is log(A / B), its mean digamma(A) - log(B),
# its SD sqrt(trigamma(A)) and its quantiles log(qgamma(p, A, B)). The data
# reach logpost and grad through `...`.
pois_y <- c(2, 0, 3, 1, 4, 2, 1)
pois_a0 <- 2
pois_b0 <- 1
pois_A <- pois_a0 + sum(pois_y)
pois_B <- pois_b0 + length(pois_y)

lp_pois <- function(theta, y, a0, b0) {
  lambda <- exp(theta[[1]])
  sum(dpois(y, lambda, log = TRUE)) +
    dgamma(lambda, a0, b0, log = TRUE) +
    theta[[1]]
}
gr_pois <- function(theta, y, a0, b0) {
  lambda <- exp(theta[[1]])
  sum(y) - length(y) * lambda + a0 - b0 * lambda
}
hess_pois <- function(theta, y, a0, b0) {
  -(length(y) + b0) * exp(theta[[1]])
}

# A Poisson regression with fixed data: two correlated (r = -0.56), skewed
# parameters, so that every diagnostic in summary() is well away from
# rounding noise (the slope's ridge bend is 0.14, below its flag level).
# The fit is deterministic. Used for the printed output and the plots.
reg_x <- c(-1.75, -1.25, -0.75, -0.25, 0.25, 0.75, 1.25, 1.75)
reg_y <- c(1, 0, 2, 1, 3, 4, 2, 6)
lp_reg <- function(theta) {
  eta <- theta[["intercept"]] + theta[["slope"]] * reg_x
  sum(dpois(reg_y, exp(eta), log = TRUE)) +
    dnorm(theta[["intercept"]], 0, 2, log = TRUE) +
    dnorm(theta[["slope"]], 0, 2, log = TRUE)
}
init_reg <- c(intercept = 0.2, slope = 0.1)
gr_reg <- function(theta) {
  eta <- theta[["intercept"]] + theta[["slope"]] * reg_x
  res <- reg_y - exp(eta)
  c(sum(res), sum(reg_x * res)) - theta / 4
}
hess_reg <- function(theta) {
  mu <- exp(theta[["intercept"]] + theta[["slope"]] * reg_x)
  h12 <- -sum(reg_x * mu)
  matrix(c(-sum(mu), h12, h12, -sum(reg_x^2 * mu)), 2) - diag(2) / 4
}

fit_reg <- inla_vanilla(lp_reg, init_reg, silent = TRUE)
fit_reg_novb <- inla_vanilla(
  lp_reg,
  init_reg,
  vb_correction = "none",
  silent = TRUE
)

# Helpers ---------------------------------------------------------------------

# Make printed output stable between runs and platforms. Timings (12ms, 1.2s)
# vary. The numbers of calls and iterations follow the optimiser's path, which
# floating-point differences between platforms could change, and the gradient
# at the mode is at the level of finite-difference noise.
scrub_output <- function(x) {
  # The version, and the rule after it, whose length depends on the version's
  x <- gsub("(INLAvanilla) v[0-9.-]+( summary)? -+", "\\1 <version>\\2 --", x)
  x <- gsub("[0-9.]+(ms|s)\\b", "<time>", x)
  # The padding before the time follows the time's width
  x <- gsub(" +\\[<time>\\]", " [<time>]", x)
  x <- gsub("[0-9]+ (logpost|grad)\\b", "<n> \\1", x)
  x <- gsub("[0-9]+ iterations?\\b", "<n> iteration(s)", x)
  x <- gsub("Newton step [-+0-9.e]+ SD", "Newton step <g> SD", x)
  x
}

# Output is wrapped to 80 columns, with each continuation line indented.
# unwrap() joins the continuation lines back, so that a test can match a
# sentence wherever it was wrapped.
unwrap <- function(x) {
  gsub("\n {2,}", " ", x)
}

# Each message of verbose = TRUE is one line of output, so a newline inside
# one comes from wrapping. Joins the messages into one text, a line each.
unwrap_msgs <- function(msgs) {
  paste0(gsub("\n +", " ", sub("\n$", "", msgs)), "\n", collapse = "")
}

# For the detail lines of verbose = TRUE, which show many more numbers, some
# at the level of rounding or finite-difference noise: every number with a
# decimal point or an exponent is scrubbed too (but not the thresholds, after
# "above"), along with what follows the optimiser's path (nlminb's message
# and evaluations, the calls that set the finite-difference steps, the list
# of VB steps and whether Anderson acceleration was used), and the runs of
# spaces that align the numbers in the table of marginals.
scrub_numbers <- function(x) {
  # Wrapped detail lines are joined first (their continuation lines are
  # indented four spaces), because where a line wraps depends on the widths
  # of its numbers. A test below checks that every line fits in 80 columns.
  x <- paste(x, collapse = "\n")
  x <- strsplit(gsub("\n    (?=\\S)", " ", x, perl = TRUE), "\n")[[1]]
  x <- scrub_output(x)
  x <- gsub("nlminb: .*, after", "nlminb: <message>, after", x)
  x <- gsub(
    "[0-9]+ function and [0-9]+ gradient",
    "<n> function and <n> gradient",
    x
  )
  x <- gsub("and [0-9]+ more", "and <n> more", x)
  x <- gsub("(Fixed-point steps[^:]*): .*$", "\\1: <steps>", x)
  x <- gsub(
    ", (Anderson acceleration at [0-9]+ of them|without Anderson acceleration)",
    ", <anderson>",
    x
  )
  x <- gsub(
    "(?<![A-Za-z0-9_.])(?<!> )-?([0-9]+\\.[0-9]+(e[-+]?[0-9]+)?|[0-9]+e[-+]?[0-9]+)",
    "#",
    x,
    perl = TRUE
  )
  x <- gsub("(\\S)  +", "\\1 ", x)
  x
}

# The diagnostics of a fit, as its warning and the flags of summary() read
# them
fit_dg <- function(fit) {
  diagnostics_internal(
    fit$diagnostics$optim,
    fit$diagnostics$vb,
    fit$diagnostics$marginals,
    pars = fit$mean_vb
  )
}

# Expect an error raised by the package itself, rather than one from base R
# deep inside the code. Unlike expect_error(class = ), a base R error is
# reported as a failure, so the rest of the test still runs.
expect_package_error <- function(object, regexp = NULL) {
  err <- tryCatch(
    {
      object
      NULL
    },
    error = identity
  )
  got <- if (is.null(err)) {
    "no error"
  } else {
    paste0("<", class(err)[1], "> ", conditionMessage(err))
  }
  expect(
    inherits(err, "inlavanilla_error") &&
      (is.null(regexp) || grepl(regexp, conditionMessage(err), fixed = TRUE)),
    paste0(
      "Expected an error from the package (<inlavanilla_error>)",
      if (!is.null(regexp)) paste0(" matching '", regexp, "'"),
      ", got ",
      got
    )
  )
  invisible(err)
}

# Run `expr` on a null pdf device with its display list recorded, and return
# the low-level graphics calls it made, each as list(name, args).
record_plot <- function(expr) {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)
  grDevices::dev.control("enable")
  force(expr)
  dl <- grDevices::recordPlot()[[1]]
  lapply(dl, function(el) {
    args <- as.list(el[[2]])
    list(name = args[[1]]$name, args = args[-1])
  })
}

# The short strings drawn in a recorded plot: titles, axis labels, legend.
plot_strings <- function(calls) {
  strs <- character(0)
  walk <- function(x) {
    if (is.character(x)) {
      strs <<- c(strs, x)
    } else if (is.list(x)) {
      for (el in x) {
        walk(el)
      }
    }
  }
  walk(lapply(calls, `[[`, "args"))
  unique(strs)
}

# The skew-normal density, written out here independently of dsnorm().
sn_density <- function(x, xi, omega, alpha) {
  z <- (x - xi) / omega
  2 / omega * dnorm(z) * pnorm(alpha * z)
}

# Graphical parameters that every high-level plot sets, whatever the method
# does: the user coordinates and the axis tick positions.
par_set_by_any_plot <- c("usr", "xaxp", "yaxp")

# (a) Input validation ---------------------------------------------------------

test_that("logpost and grad must be functions", {
  expect_error(
    inla_vanilla(1, c(a = 0), silent = TRUE),
    "`logpost` must be a function, not a number",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(lp_gauss, c(a = 0), grad = "gr", silent = TRUE),
    "`grad` must be a function, not a string",
    class = "inlavanilla_error"
  )
})

test_that("hess must be a function, and needs grad", {
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0),
      grad = gr_gauss,
      hess = "h",
      silent = TRUE
    ),
    "`hess` must be a function, not a string",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0),
      hess = function(theta) -diag(1),
      silent = TRUE
    ),
    "`hess` needs `grad`",
    class = "inlavanilla_error"
  )
})

test_that("init must be a non-empty, finite numeric vector", {
  for (bad in list("a", numeric(0), list(a = 1))) {
    expect_error(
      inla_vanilla(lp_gauss, bad, silent = TRUE),
      "`init` must be a non-empty numeric vector",
      class = "inlavanilla_error"
    )
  }
  for (bad in list(c(a = 0, b = NA), c(a = -Inf))) {
    expect_error(
      inla_vanilla(lp_gauss, bad, silent = TRUE),
      "`init` must contain only finite values",
      class = "inlavanilla_error"
    )
  }
})

test_that("init must be fully named, or not named at all", {
  expect_error(
    inla_vanilla(lp_gauss, c(a = 0, 1), silent = TRUE),
    "fully named, or not named at all",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(
      lp_gauss,
      stats::setNames(c(0, 1), c("a", NA)),
      silent = TRUE
    ),
    "fully named, or not named at all",
    class = "inlavanilla_error"
  )
})

test_that("repeated names in init are numbered, as TMB's obj$par needs", {
  seen <- NULL
  lp <- function(theta) {
    seen <<- union(seen, list(names(theta)))
    lp_gauss(theta)
  }
  init <- c(a = 0.2, b = 0.3, a = 0.4)
  nms <- c("a[1]", "b", "a[2]")
  expect_silent(fit <- inla_vanilla(lp, init, grad = gr_gauss, silent = TRUE))
  expect_identical(fit$warnings, character())
  expect_identical(seen, list(nms))
  expect_identical(rownames(fit$summary), nms)
  expect_identical(names(fit$mode), nms)
  expect_equal(unname(fit$mode), c(1, 1, 1), tolerance = 1e-6)

  # Unless silent = TRUE, a note says which names were changed
  msgs <- capture_messages(inla_vanilla(lp_gauss, init, grad = gr_gauss))
  expect_match(
    msgs,
    "Numbered the repeated names in `init`: \"a[1]\" and \"a[2]\"",
    fixed = TRUE,
    all = FALSE
  )

  # Names that clash after numbering are an error
  expect_error(
    inla_vanilla(lp_gauss, c(a = 0, a = 1, `a[1]` = 2), silent = TRUE),
    "`init` has names that cannot be made unique",
    class = "inlavanilla_error"
  )
})

test_that("logpost must return a single finite number at init", {
  not_single <- list(
    vector = function(theta) theta,
    string = function(theta) "-1",
    logical_na = function(theta) NA
  )
  for (lp in not_single) {
    expect_error(
      inla_vanilla(lp, c(a = 0.5, b = 0.5), silent = TRUE),
      "`logpost` must return a single number",
      class = "inlavanilla_error"
    )
  }
  not_finite <- list(
    nan = function(theta) NaN,
    minus_inf = function(theta) -Inf
  )
  for (lp in not_finite) {
    expect_error(
      inla_vanilla(lp, c(a = 0.5), silent = TRUE),
      "`logpost` is not finite at `init`",
      class = "inlavanilla_error"
    )
  }
  # Finite near the mode but not at init: the check is about init itself
  lp_hole <- function(theta) if (theta[[1]] > 5) -Inf else lp_gauss(theta)
  expect_error(
    inla_vanilla(lp_hole, c(a = 6), silent = TRUE),
    "not finite at `init`",
    class = "inlavanilla_error"
  )
  # A 1 x 1 matrix, such as a quadratic form, is a single number
  lp_form <- function(theta) -0.5 * crossprod(theta - 1)
  fit <- inla_vanilla(lp_form, c(a = 0.3, b = 1.6), silent = TRUE)
  expect_equal(unname(fit$summary[, "SD"]), c(1, 1), tolerance = 1e-6)
})

test_that("grad must return a finite vector of the right length at init", {
  init <- c(a = 0.5, b = 0.5)
  for (gr in list(function(theta) 1, function(theta) "a")) {
    expect_error(
      inla_vanilla(lp_gauss, init, grad = gr, silent = TRUE),
      "`grad` must return a numeric vector of length 2",
      class = "inlavanilla_error"
    )
  }
  for (gr in list(function(theta) c(NA, 1))) {
    expect_error(
      inla_vanilla(lp_gauss, init, grad = gr, silent = TRUE),
      "`grad` is not finite at `init`",
      class = "inlavanilla_error"
    )
  }
})

test_that("hess must return a finite m x m matrix at init", {
  init <- c(a = 0.5, b = 0.5)
  for (he in list(
    function(theta) -1,
    function(theta) -diag(3),
    function(theta) -(1:4),
    function(theta) "a"
  )) {
    expect_error(
      inla_vanilla(lp_gauss, init, grad = gr_gauss, hess = he, silent = TRUE),
      "`hess` must return a numeric 2 x 2 matrix",
      class = "inlavanilla_error"
    )
  }
  err <- expect_error(
    inla_vanilla(
      lp_gauss,
      init,
      grad = gr_gauss,
      hess = function(theta) -diag(3),
      silent = TRUE
    ),
    class = "inlavanilla_error"
  )
  expect_match(conditionMessage(err), "with dimensions 3 x 3")
  expect_error(
    inla_vanilla(
      lp_gauss,
      init,
      grad = gr_gauss,
      hess = function(theta) matrix(NA_real_, 2, 2),
      silent = TRUE
    ),
    "`hess` is not finite at `init`",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(
      lp_gauss,
      init,
      grad = gr_gauss,
      hess = function(theta) stop("bad data"),
      silent = TRUE
    ),
    "while evaluating hess at init",
    class = "inlavanilla_error"
  )
})

test_that("verbose and silent must be a single TRUE or FALSE, and vb_correction a method", {
  for (bad in list(NA, c(TRUE, FALSE))) {
    expect_error(
      inla_vanilla(lp_gauss, c(a = 0.5), vb_correction = bad, silent = TRUE),
      "`vb_correction` must be one of",
      class = "inlavanilla_error"
    )
    expect_error(
      inla_vanilla(lp_gauss, c(a = 0.5), verbose = bad),
      "`verbose` must be `TRUE` or `FALSE`",
      class = "inlavanilla_error"
    )
    expect_error(
      inla_vanilla(lp_gauss, c(a = 0.5), silent = bad),
      "`silent` must be `TRUE` or `FALSE`",
      class = "inlavanilla_error"
    )
  }
})

test_that("verbose and silent cannot both be TRUE", {
  expect_error(
    inla_vanilla(lp_gauss, c(a = 0.5), verbose = TRUE, silent = TRUE),
    "`verbose` and `silent` cannot both be `TRUE`",
    class = "inlavanilla_error"
  )
  expect_snapshot(
    error = TRUE,
    inla_vanilla(lp_gauss, c(a = 0.5), verbose = TRUE, silent = TRUE)
  )
})

test_that("a bad verbose or silent is reported even when init has repeated names", {
  # check_init() numbers repeated names and says so unless silent is TRUE,
  # so it must not use the flags before they have been checked.
  # Observed: base R errors from `if (verbose)` inside check_init():
  # "missing value where TRUE/FALSE needed" for NA, "argument is not
  # interpretable as logical" for "yes", and "the condition has length > 1"
  # for c(TRUE, TRUE).
  for (bad in list(NA, "yes", c(TRUE, TRUE))) {
    expect_package_error(
      inla_vanilla(lp_gauss, c(a = 0, a = 1), verbose = bad),
      "`verbose` must be `TRUE` or `FALSE`"
    )
    expect_package_error(
      inla_vanilla(lp_gauss, c(a = 0, a = 1), silent = bad),
      "`silent` must be `TRUE` or `FALSE`"
    )
  }
})

test_that("control must be a list of named, known entries", {
  for (bad in list("n_grid", c(n_grid = 21))) {
    expect_error(
      inla_vanilla(lp_gauss, c(a = 0.5), control = bad, silent = TRUE),
      "`control` must be a list",
      class = "inlavanilla_error"
    )
  }
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0.5),
      control = list(foo = 1),
      silent = TRUE
    ),
    "Unknown `control` entry: \"foo\"",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0.5),
      control = list(n_grid = 21, foo = 1, ngrid = 2),
      silent = TRUE
    ),
    "Unknown `control` entries: \"foo\" and \"ngrid\"",
    class = "inlavanilla_error"
  )
  # Unnamed entries cannot be matched to anything
  for (bad in list(list(21), list(n_grid = 21, 1))) {
    expect_error(
      inla_vanilla(lp_gauss, c(a = 0.5), control = bad, silent = TRUE),
      "Every `control` entry must be named",
      class = "inlavanilla_error"
    )
  }
})

test_that("each numeric control entry is checked", {
  bad_values <- list(
    mode_maxit = list(0, "a", c(1, 2)),
    mode_maxeval = list(0.5, NA_real_),
    mode_tol = list(0, -1e-8, Inf),
    n_grid = list(6, "21", NA_real_, Inf),
    log_threshold = list(0, NA_real_),
    vb_maxit = list(0, "a"),
    vb_tol = list(-1, Inf),
    vb_budget = list(-1, NA_real_, "2", c(1, 2))
  )
  messages <- c(
    mode_maxit = "`mode_maxit` must be a single number of at least 1",
    mode_maxeval = "`mode_maxeval` must be a single number of at least 1",
    mode_tol = "`mode_tol` must be a single positive number",
    n_grid = "`n_grid` must be a single number of at least 7",
    log_threshold = "`log_threshold` must be a single negative number",
    vb_maxit = "`vb_maxit` must be a single number of at least 1",
    vb_tol = "`vb_tol` must be a single positive number",
    vb_budget = "`vb_budget` must be a single number of at least 0"
  )
  for (entry in names(bad_values)) {
    for (bad in bad_values[[entry]]) {
      ctrl <- stats::setNames(list(bad), entry)
      expect_package_error(
        inla_vanilla(lp_gauss, c(a = 0.5), control = ctrl, silent = TRUE),
        messages[[entry]]
      )
    }
  }
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0.5),
      control = list(nlminb = 5),
      silent = TRUE
    ),
    "`nlminb` must be a named list",
    fixed = TRUE,
    class = "inlavanilla_error"
  )
})

test_that("vanilla_control() builds the control list, and checks a plain one", {
  ctrl <- vanilla_control()
  expect_identical(
    names(ctrl),
    c(
      "mode_maxit",
      "mode_maxeval",
      "mode_tol",
      "vb_maxit",
      "vb_tol",
      "vb_budget",
      "n_grid",
      "log_threshold",
      "nlminb"
    )
  )
  expect_identical(ctrl$mode_maxit, 5000L)
  expect_identical(ctrl$mode_maxeval, 5000L)
  expect_identical(ctrl$mode_tol, 1e-10)
  expect_identical(ctrl$n_grid, 21L)
  # A plain list is the constructor's list, and a built one passes again
  expect_identical(check_control(list()), ctrl)
  expect_identical(
    check_control(list(n_grid = 31)),
    vanilla_control(n_grid = 31)
  )
  built <- vanilla_control(n_grid = 31, nlminb = list(iter.max = 7, trace = 0))
  expect_identical(check_control(built), built)
  # The mode search gets the named entries, and any other nlminb() control
  expect_identical(
    mode_nlminb(built),
    list(iter.max = 7L, eval.max = 5000L, rel.tol = 1e-10, trace = 0)
  )
})

test_that("an nlminb() control and its named entry cannot both be set", {
  # The twin alone stands in for the named entry
  expect_identical(
    vanilla_control(nlminb = list(eval.max = 10)),
    vanilla_control(mode_maxeval = 10)
  )
  expect_identical(
    vanilla_control(nlminb = list(rel.tol = 1e-8))$mode_tol,
    1e-8
  )
  for (args in list(
    list(mode_maxit = 10, nlminb = list(iter.max = 10)),
    list(mode_maxeval = 10, nlminb = list(eval.max = 20)),
    list(mode_tol = 1e-8, nlminb = list(rel.tol = 1e-8))
  )) {
    expect_error(
      do.call(vanilla_control, args),
      "not both",
      class = "inlavanilla_error"
    )
  }
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0.5),
      control = list(mode_maxit = 2, nlminb = list(iter.max = 2)),
      silent = TRUE
    ),
    "Set `mode_maxit` or `nlminb$iter.max`, not both",
    fixed = TRUE,
    class = "inlavanilla_error"
  )
  # mode_maxit is nlminb()'s iter.max
  lp <- function(theta) -sum((theta - c(1, 2, 3))^2 * c(1, 10, 100))
  init <- c(a = 0, b = 0, c = 0)
  a <- inla_vanilla(lp, init, control = list(mode_maxit = 2), silent = TRUE)
  b <- inla_vanilla(
    lp,
    init,
    control = list(nlminb = list(iter.max = 2)),
    silent = TRUE
  )
  expect_identical(a$summary, b$summary)
  expect_identical(
    a$diagnostics$optim$iterations,
    b$diagnostics$optim$iterations
  )
})

test_that("valid control entries are accepted and keep a Gaussian exact", {
  ctrl <- list(
    n_grid = 31,
    log_threshold = -8,
    vb_maxit = 50,
    vb_tol = 1e-4,
    nlminb = list(rel.tol = 1e-12)
  )
  fit <- inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 1.4),
    control = ctrl,
    silent = TRUE
  )
  expect_equal(unname(fit$summary[, "Mean"]), c(1, 1), tolerance = 1e-6)
  expect_equal(unname(fit$summary[, "SD"]), c(1, 1), tolerance = 1e-6)
})

test_that("control entries reach the stages they tune", {
  # n_grid: each parameter's scan takes n_grid - 1 calls (the mode's height
  # is known), so twenty more points cost exactly 20 m more logpost calls
  # and no more gradient calls.
  counts <- function(n_grid) {
    inla_vanilla(
      lp_gauss,
      c(a = 0.3, b = 1.4),
      grad = gr_gauss,
      control = list(n_grid = n_grid),
      silent = TRUE
    )$counts
  }
  expect_identical(
    counts(41) - counts(21),
    c(logpost = 40L, grad = 0L, hess = 0L)
  )

  # vb_tol and vb_maxit: the VB correction of the skewed gamma-Poisson
  # posterior takes 3 fixed-point iterations at the default tolerance.
  fit_vb <- function(...) {
    inla_vanilla(
      lp_pois,
      0.3,
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      vb_correction = "full",
      control = list(...),
      silent = TRUE
    )$diagnostics$vb
  }
  default <- fit_vb()
  expect_false(default$fallback)
  expect_lt(fit_vb(vb_tol = 0.5)$iterations, default$iterations)
  # One iteration is not enough, so the fallback optimiser runs
  expect_true(fit_vb(vb_maxit = 1)$fallback)

  # log_threshold: a threshold of -1 keeps only the top of the scan, which
  # changes the skew-normal fitted to a skewed posterior
  fit_thr <- function(thr) {
    inla_vanilla(
      lp_pois,
      0.3,
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      control = list(log_threshold = thr),
      silent = TRUE
    )$sn
  }
  expect_gt(max(abs(fit_thr(-1) - fit_thr(-6))), 1e-3)

  # nlminb: see the test of an unreached mode, where iter.max = 1 stops the
  # optimiser after one iteration
})

test_that("any accepted n_grid gives exact marginals for a Gaussian posterior", {
  # N(3, 2^2): a skew-normal with alpha = 0 is exact, so the summary should
  # be exact for every grid, odd or even (an even grid has no point at the
  # mode, and once gave the nearest point the mode's height), and for a
  # non-integer n_grid, which is rounded (7.5 to 8). Observed: exact to
  # ~1e-8.
  lp <- function(theta) dnorm(theta[[1]], 3, 2, log = TRUE)
  for (n_grid in c(7, 7.5, 20)) {
    fit <- inla_vanilla(
      lp,
      c(a = 0.5),
      control = list(n_grid = n_grid),
      silent = TRUE
    )
    expect_equal(
      unname(fit$summary[1, c("Mean", "SD", "Mode")]),
      c(3, 2, 3),
      tolerance = 1e-6,
      label = paste0("Mean, SD and Mode with n_grid = ", n_grid)
    )
  }
})

test_that("validation errors are informative", {
  expect_snapshot(error = TRUE, {
    inla_vanilla("lp", c(a = 0))
  })
  expect_snapshot(error = TRUE, {
    inla_vanilla(function(theta) theta, c(a = 0.5, b = 0.5))
  })
  expect_snapshot(error = TRUE, {
    inla_vanilla(function(theta) -Inf, c(a = 0.5))
  })
  expect_snapshot(error = TRUE, {
    inla_vanilla(lp_gauss, c(a = 0.5), control = list(foo = 1, ngrid = 21))
  })
})

test_that("errors do not name the package's internal helpers", {
  # Users call inla_vanilla(); an error should not point them at
  # check_init() or vanilla_control(). The call is left out, or is
  # inla_vanilla() itself.
  errs <- list(
    function() inla_vanilla(lp_gauss, "a"),
    function() inla_vanilla(lp_gauss, c(a = 0), vb_correction = NA),
    function() inla_vanilla(lp_gauss, c(a = 0.5), grad = function(theta) NA),
    function() inla_vanilla(function(theta) 0, c(a = 0.3), silent = TRUE),
    function() summary(fit_reg, probs = 2),
    function() {
      grDevices::pdf(NULL)
      on.exit(grDevices::dev.off())
      plot(fit_reg, pars = "sigma")
    }
  )
  for (f in errs) {
    err <- tryCatch(f(), error = identity)
    expect_s3_class(err, "inlavanilla_error")
    call <- conditionCall(err)
    expect_true(
      is.null(call) || identical(call, quote(inla_vanilla())),
      label = paste("the call", deparse(call), "is NULL or inla_vanilla()")
    )
  }
})

test_that("an error inside logpost or grad says where the fit stopped", {
  # logpost fails beyond 3, which only the scan of the marginal reaches (the
  # mode is 1 and the scan goes to 1 + 4 SDs)
  lp_fails <- function(theta) {
    if (theta[[1]] > 3) {
      stop("cannot evaluate here")
    }
    lp_gauss(theta)
  }
  err <- expect_error(
    inla_vanilla(lp_fails, c(a = 0.5), silent = TRUE),
    "while fitting the skew-normal marginals",
    class = "inlavanilla_error"
  )
  msg <- unwrap(conditionMessage(err))
  # The value reported is one where logpost fails
  at <- regmatches(
    msg,
    regexpr("tried was a = -?[0-9]+(\\.[0-9]+)?(e[-+]?[0-9]+)?", msg)
  )
  expect_length(at, 1)
  expect_gt(as.numeric(sub("tried was a = ", "", at)), 3)
  expect_match(msg, "return `-Inf` there instead of failing", fixed = TRUE)
  expect_match(msg, "cannot evaluate here", fixed = TRUE)
  # The original error is kept
  expect_identical(conditionMessage(err$parent), "cannot evaluate here")

  # At init, for logpost and for grad
  expect_error(
    inla_vanilla(function(theta) stop("bad data"), c(a = 0.5), silent = TRUE),
    "while evaluating logpost at init",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(
      lp_gauss,
      c(a = 0.5),
      grad = function(theta) stop("bad data"),
      silent = TRUE
    ),
    "while evaluating grad at init",
    class = "inlavanilla_error"
  )

  # The package's own errors pass through unwrapped
  err <- expect_error(
    inla_vanilla(function(theta) 0, c(a = 0.3), silent = TRUE),
    class = "inlavanilla_error"
  )
  expect_no_match(conditionMessage(err), "The fit stopped")
})

# (b) The gradient checks ------------------------------------------------------

test_that("a wrong analytic gradient triggers the mismatch warning", {
  # Right for `a`, twice too large for `b`: the warning names `b`. (A sign
  # error stops the fit, with the Hessian error, which then says so.)
  # (Warnings are tested at the default output level, without silent = TRUE,
  # which would muffle them; its stage lines are suppressed.)
  gr_wrong <- function(theta) c(-(theta[[1]] - 1), -2 * (theta[[2]] - 1))
  expect_snapshot(
    invisible(suppressMessages(
      inla_vanilla(lp_gauss, c(a = 0.3, b = 0.2), grad = gr_wrong)
    ))
  )
  # A gradient off by a constant factor is also caught
  expect_warning(
    suppressMessages(inla_vanilla(
      lp_pois,
      0.3,
      grad = function(theta, ...) 2 * gr_pois(theta, ...),
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      vb_correction = "none"
    )),
    "does not match `logpost`",
    class = "inlavanilla_diagnostics_warning"
  )
})

test_that("a gradient of the wrong sign is named in the Hessian error", {
  err <- expect_error(
    suppressMessages(inla_vanilla(
      lp_gauss,
      c(a = 0.3, b = 0.2),
      grad = function(theta) -gr_gauss(theta)
    )),
    "not positive definite",
    class = "inlavanilla_error"
  )
  expect_match(conditionMessage(err), "wrong sign")
  # An improper posterior is not blamed on the gradient
  err <- expect_error(
    inla_vanilla(
      function(theta) 0,
      c(a = 0.3),
      grad = function(theta) 0,
      silent = TRUE
    ),
    "not positive definite"
  )
  expect_no_match(conditionMessage(err), "wrong sign")
})

test_that("the gradient is compared with logpost at no cost in calls", {
  # One call of each function is checked at init, and those are the only ones
  # that fit$counts leaves out: the comparison at the mode adds none, whether
  # the gradient is right or wrong.
  n <- c(lp = 0L, gr = 0L)
  lp <- function(theta) {
    n[["lp"]] <<- n[["lp"]] + 1L
    lp_gauss(theta)
  }
  gr <- function(theta) {
    n[["gr"]] <<- n[["gr"]] + 1L
    gr_gauss(theta)
  }
  fit <- inla_vanilla(lp, c(a = 0.3, b = 0.2), grad = gr, silent = TRUE)
  expect_identical(
    n,
    c(lp = fit$counts[["logpost"]] + 1L, gr = fit$counts[["grad"]] + 1L)
  )
  gap <- diagnostics(fit, type = "param")$grad_gap
  expect_length(gap, 2)
  expect_true(all(gap < 1e-3))
  expect_identical(
    unname(diagnostics(fit)[["grad_gap_max"]]),
    max(gap)
  )

  # The wrong one: flagged by name, in the warning, print() and summary()
  fit <- inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 0.2),
    grad = function(theta) c(1, 2) * gr_gauss(theta),
    silent = TRUE
  )
  gap <- diagnostics(fit, type = "param")$grad_gap
  expect_lt(gap[[1]], 1e-3)
  expect_equal(gap[[2]], 0.5, tolerance = 1e-3)
  expect_match(
    fit$warnings,
    "does not match `logpost` at the mode",
    all = FALSE
  )
  expect_match(fit$warnings, "for `b` \\(0.50\\)", all = FALSE)
  text <- paste(cli::ansi_strip(capture.output(summary(fit))), collapse = " ")
  expect_match(text, "`grad` does not match `logpost`", fixed = TRUE)

  # A check that did not run is NA and not flagged: without a gradient
  fit <- inla_vanilla(lp_gauss, c(a = 0.3, b = 0.2), silent = TRUE)
  expect_true(all(is.na(diagnostics(fit, type = "param")$grad_gap)))
  expect_identical(fit$warnings, character())

  # With a Hessian the check runs too, on the gradient and on the Hessian's
  # diagonal, from the same differences of logpost
  he_gauss <- function(theta) -diag(2)
  fit <- inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 0.2),
    grad = gr_gauss,
    hess = he_gauss,
    silent = TRUE
  )
  gap <- diagnostics(fit, type = "param")$grad_gap
  expect_true(all(is.finite(gap)))
  expect_lt(max(gap), 1e-3)
  expect_identical(fit$warnings, character())
  # A gradient twice too large in b is flagged as without a Hessian, and so
  # is a Hessian whose diagonal is wrong
  fit <- inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 0.2),
    grad = function(theta) c(1, 2) * gr_gauss(theta),
    hess = function(theta) diag(c(1, 2)) %*% he_gauss(theta),
    silent = TRUE
  )
  gap <- diagnostics(fit, type = "param")$grad_gap
  expect_lt(gap[[1]], 1e-3)
  expect_equal(gap[[2]], 0.5, tolerance = 1e-3)
  expect_match(fit$warnings, "for `b` \\(0.50\\)", all = FALSE)
})

test_that("a slow function gets its progress line on time", {
  # The line is created after the first calls, which count towards its delay,
  # and every call then updates it, not every 16th.
  ticks <- 0L
  local_mocked_bindings(
    progress_tick = function(p, set = NULL) {
      ticks <<- ticks + 1L
      invisible(NULL)
    }
  )
  # The first call decides, and it is timed on a clock that counts in
  # hundredths of a second on Windows, where the level is 0.01 s. So that call
  # sleeps for 0.1 s, far above the level on any clock, and the later calls do
  # not sleep, which keeps the test short.
  first_call <- TRUE
  lp <- function(theta) {
    if (first_call) {
      first_call <<- FALSE
      Sys.sleep(0.1)
    }
    lp_gauss(theta)
  }
  fit <- suppressMessages(inla_vanilla(
    lp,
    c(a = 0.3, b = 0.2),
    vb_correction = "none",
    marginal_method = "gaussian"
  ))
  expect_gte(ticks, fit$counts[["logpost"]])
  ticks <- 0L
  fit <- suppressMessages(inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 0.2),
    vb_correction = "none",
    marginal_method = "gaussian"
  ))
  expect_lte(ticks, fit$counts[["logpost"]] %/% 16L + 1L)
})

test_that("the gradient check works whatever the scale of the posterior", {
  # theta ~ N(s, s^2). A gradient twice too large has the right zero, so the
  # mode is right and nothing later notices, but the Hessian taken from it is
  # twice too large: the Laplace SD is off by sqrt(2), and with it fit$cov,
  # the copula and the log marginal likelihood. The check once compared
  # gradients with an absolute tolerance of 1e-3 (1 + |g|), which hid the
  # mismatch at s = 1000, where the gradient is below 1e-3: the Laplace SD
  # came out as 707 instead of 1000, with no warning.
  # The right gradient passes silently at every scale, and the Laplace SD
  # is then exact.
  for (s in c(1e-3, 1, 1000)) {
    lp <- function(theta) -0.5 * (theta[[1]] / s - 1)^2
    gr_right <- function(theta) -(theta[[1]] / s - 1) / s
    gr_twice <- function(theta) 2 * gr_right(theta)
    expect_warning(
      suppressMessages(inla_vanilla(lp, c(a = 0.5 * s), grad = gr_twice)),
      "does not match `logpost`",
      class = "inlavanilla_diagnostics_warning",
      label = paste("a gradient twice too large at posterior SD", s)
    )
    # silent = TRUE muffles warnings, but records them in fit$warnings
    expect_silent(
      fit <- inla_vanilla(lp, c(a = 0.5 * s), grad = gr_right, silent = TRUE)
    )
    expect_identical(fit$warnings, character())
    expect_equal(sqrt(fit$cov[[1]]), s, tolerance = 1e-6)
  }
})

test_that("a gradient that is not a gradient field is caught at the mode", {
  # A rotation added to the right gradient: zero at the mode (1, 1), with the
  # right diagonal, so it matches logpost there, but its Jacobian is not
  # symmetric.
  gr_rot <- function(theta) {
    d <- theta - 1
    c(-d[[1]] + 0.5 * d[[2]], -d[[2]] - 0.5 * d[[1]])
  }
  fit <- inla_vanilla(lp_gauss, c(a = 1, b = 1), grad = gr_rot, silent = TRUE)
  expect_length(fit$warnings, 1)
  expect_match(
    fit$warnings[[1]],
    "does not look like the gradient of `logpost`"
  )
})

test_that("a correct analytic gradient passes the checks silently", {
  # silent = TRUE muffles warnings, but records them in fit$warnings
  fit <- inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 0.2),
    grad = gr_gauss,
    silent = TRUE
  )
  expect_identical(fit$warnings, character())
  fit <- inla_vanilla(
    lp_pois,
    0.3,
    grad = gr_pois,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  expect_identical(fit$warnings, character())
  # Also for a Student-t posterior (5 df) with scale 1e-6, far from
  # quadratic beyond a few scale units, where the differences of logpost are a
  # whole scale unit apart.
  s <- 1e-6
  lp_t <- function(theta) -3 * log1p(((theta[[1]] - 1) / s)^2 / 5)
  gr_t <- function(theta) {
    z <- (theta[[1]] - 1) / s
    -6 * z / (5 * s * (1 + z^2 / 5))
  }
  fit <- inla_vanilla(lp_t, c(a = 1 + 0.5 * s), grad = gr_t, silent = TRUE)
  # No gradient warning. (A skew-normal cannot follow the t tails, so the
  # fit-time diagnostics warning reports its NMAD; that is tested elsewhere.)
  expect_false(any(grepl(
    "does not match `logpost`|does not look like the gradient",
    fit$warnings
  )))
  # A 1 x m matrix, as TMB's obj$gr() returns, is accepted
  fit <- inla_vanilla(
    lp_gauss,
    c(a = 0.3, b = 0.2),
    grad = function(theta) matrix(gr_gauss(theta), nrow = 1),
    silent = TRUE
  )
  expect_equal(unname(fit$mode), c(1, 1), tolerance = 1e-8)
})

test_that("a wrong Hessian is caught at the mode, and a right one passes", {
  # Right except for the off-diagonal entries (the posterior correlation is
  # -0.56), and right only in its upper triangle. Neither stops the fit, but
  # the covariance from them is wrong.
  hess_diag <- function(theta) diag(diag(hess_reg(theta)))
  hess_upper <- function(theta) {
    H <- hess_reg(theta)
    H[lower.tri(H)] <- 0
    H
  }
  for (he in list(hess_diag, hess_upper)) {
    fit <- inla_vanilla(
      lp_reg,
      init_reg,
      grad = gr_reg,
      hess = he,
      silent = TRUE
    )
    expect_match(
      fit$warnings,
      "`hess` does not look like the Hessian of `logpost`",
      all = FALSE
    )
  }
  # The one that is not symmetric is also caught by its asymmetry, and the
  # fit uses its symmetric part
  fit <- inla_vanilla(
    lp_reg,
    init_reg,
    grad = gr_reg,
    hess = hess_upper,
    silent = TRUE
  )
  expect_match(fit$warnings, "It is not symmetric at the mode", all = FALSE)
  H <- hess_upper(fit$mode)
  expect_equal(
    unname(fit$cov),
    unname(solve(-0.5 * (H + t(H)))),
    tolerance = 1e-10
  )
  fit <- inla_vanilla(
    lp_reg,
    init_reg,
    grad = gr_reg,
    hess = hess_diag,
    silent = TRUE
  )
  expect_no_match(fit$warnings, "not symmetric")
  # A right one passes, as does a 1 x 1 Hessian given as a number
  fit <- inla_vanilla(
    lp_reg,
    init_reg,
    grad = gr_reg,
    hess = hess_reg,
    silent = TRUE
  )
  expect_identical(fit$warnings, character())
  fit <- inla_vanilla(
    lp_pois,
    0.3,
    grad = gr_pois,
    hess = hess_pois,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  expect_identical(fit$warnings, character())
})

# (c) Names, `...`, non-finite regions, one parameter -------------------------

test_that("unnamed init gets the names theta[1], theta[2], ...", {
  seen_lp <- NULL
  seen_gr <- NULL
  lp <- function(theta) {
    seen_lp <<- union(seen_lp, list(names(theta)))
    lp_gauss(theta)
  }
  gr <- function(theta) {
    seen_gr <<- union(seen_gr, list(names(theta)))
    gr_gauss(theta)
  }
  fit <- inla_vanilla(lp, c(0.1, 0.2, 0.3), grad = gr, silent = TRUE)

  nms <- c("theta[1]", "theta[2]", "theta[3]")
  # Every call of logpost and grad saw the same names
  expect_identical(seen_lp, list(nms))
  expect_identical(seen_gr, list(nms))
  expect_identical(names(fit$mode), nms)
  expect_identical(names(fit$mean_vb), nms)
  expect_identical(rownames(fit$sn), nms)
  expect_identical(colnames(fit$sn), c("xi", "omega", "alpha"))
  expect_identical(dimnames(fit$cov), list(nms, nms))
  expect_identical(rownames(fit$summary), nms)
  expect_identical(
    colnames(fit$summary),
    c("Mean", "SD", "2.5%", "50%", "97.5%", "Mode")
  )
  expect_identical(rownames(summary(fit)$diagnostics), nms)

  set.seed(1)
  draws <- sampling(fit, nsamp = 5)
  expect_identical(colnames(draws), nms)
  seen_fun <- NULL
  set.seed(1)
  out <- sampling(fit, nsamp = 5, fun = function(theta) {
    seen_fun <<- union(seen_fun, list(names(theta)))
    theta[["theta[2]"]]
  })
  expect_identical(seen_fun, list(nms))
  expect_equal(out[, 1], draws[, "theta[2]"])
})

test_that("named init keeps its names, and integer init is accepted", {
  fit <- inla_vanilla(lp_gauss, c(alpha = 0L, beta = 2L), silent = TRUE)
  expect_identical(rownames(fit$summary), c("alpha", "beta"))
  expect_equal(unname(fit$mode), c(1, 1), tolerance = 1e-6)
})

test_that("arguments in ... reach logpost and grad", {
  # The mode of log(lambda) is log(A / B) exactly; it depends on all of y, a0
  # and b0, so the fit can only get it right if they arrive. Observed: the
  # mode is exact to 3e-9 without a gradient and 2e-10 with one.
  fit_fd <- inla_vanilla(
    lp_pois,
    0.3,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  fit_gr <- inla_vanilla(
    lp_pois,
    0.3,
    grad = gr_pois,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  exact_mode <- log(pois_A / pois_B)
  expect_equal(fit_fd$mode[[1]], exact_mode, tolerance = 1e-7)
  expect_equal(fit_gr$mode[[1]], exact_mode, tolerance = 1e-8)
  expect_gt(fit_gr$counts[["grad"]], 0)
  expect_identical(fit_fd$counts[["grad"]], 0L)

  # Different data through ... give a different, still exact, mode
  y2 <- c(10, 12, 9)
  fit2 <- inla_vanilla(
    lp_pois,
    0.3,
    grad = gr_pois,
    y = y2,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  expect_equal(
    fit2$mode[[1]],
    log((pois_a0 + sum(y2)) / (pois_b0 + length(y2))),
    tolerance = 1e-8
  )

  # Without them logpost fails, and the error says so
  expect_error(
    inla_vanilla(lp_pois, 0.3, silent = TRUE),
    "while evaluating logpost at init",
    class = "inlavanilla_error"
  )
})

test_that("arguments in ... reach hess, which comes after grad as in nlminb()", {
  # The mode of log(lambda) is log(A / B) and the Laplace variance 1 / A,
  # exactly. The Hessian here is a number, a 1 x 1 Hessian. Observed: both
  # within 2e-12, relative.
  fit <- inla_vanilla(
    lp_pois,
    0.3,
    gr_pois,
    hess_pois,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  expect_equal(fit$mode[[1]], log(pois_A / pois_B), tolerance = 1e-10)
  expect_equal(fit$cov[[1]], 1 / pois_A, tolerance = 1e-10)
  expect_gt(fit$counts[["hess"]], 1)
})

test_that("data arguments named like vb, verbose or control reach logpost", {
  # The arguments after `...` must be named in full, so v, verb, sil, con
  # and contr are data, not abbreviations of vb, verbose, silent and control
  # (verbose and silent are left at their defaults on purpose). The mode is
  # v + verb + sil + con + contr = 15.
  lp <- function(theta, v, verb, sil, con, contr) {
    -0.5 * (theta[[1]] - v - verb - sil - con - contr)^2
  }
  fit <- suppressMessages(
    inla_vanilla(lp, c(a = 0.5), v = 1, verb = 2, sil = 5, con = 3, contr = 4)
  )
  expect_equal(fit$mode[["a"]], 15, tolerance = 1e-6)
  expect_identical(fit$vb_correction, "onestep")
  expect_false(fit$verbose)
  expect_false(fit$silent)
})

test_that("NaN outside the support, away from the mode, does not break the fit", {
  # x ~ Gamma(10, 2) on its natural scale, written so that logpost is NaN for
  # x <= 0 (and -Inf in a second version). The Laplace SD is 1.5, so the
  # boundary is 3 SDs below the mode 4.5 and the bottom of the scan, down to
  # 4 SDs, falls outside the support.
  shape <- 10
  rate <- 2
  n_outside <- 0
  lp_nan <- function(theta) {
    x <- theta[[1]]
    if (x <= 0) {
      n_outside <<- n_outside + 1
      return(NaN)
    }
    (shape - 1) * log(x) - rate * x
  }
  lp_inf <- function(theta) {
    x <- theta[[1]]
    if (x <= 0) -Inf else (shape - 1) * log(x) - rate * x
  }

  expect_silent(fit <- inla_vanilla(lp_nan, c(x = 4), silent = TRUE))
  expect_identical(fit$warnings, character())
  expect_gt(n_outside, 0)
  expect_true(all(is.finite(fit$summary)))
  expect_true(all(is.finite(fit$sn)))
  expect_true(is.finite(fit$logml))

  exact_mean <- shape / rate
  exact_sd <- sqrt(shape) / rate
  exact_q <- qgamma(c(0.025, 0.5, 0.975), shape, rate)
  lap_sd <- sqrt(fit$cov[1, 1])
  lap_q <- qnorm(c(0.025, 0.5, 0.975), fit$mode[[1]], lap_sd)
  # Observed: mean 0.0055 SDs off, SD 0.23% small, quantiles at most 0.016
  # SDs off. Laplace: mean (the mode) 0.32 SDs off, SD 5.1% small, quantiles
  # up to 0.70 SDs off.
  err_mean <- abs(fit$summary[1, "Mean"] - exact_mean) / exact_sd
  err_sd <- abs(fit$summary[1, "SD"] / exact_sd - 1)
  err_q <- max(abs(fit$summary[1, c("2.5%", "50%", "97.5%")] - exact_q)) /
    exact_sd
  expect_lt(err_mean, 0.015)
  expect_lt(err_sd, 0.006)
  expect_lt(err_q, 0.04)
  expect_lt(err_mean, abs(fit$mode[[1]] - exact_mean) / exact_sd)
  expect_lt(err_sd, abs(lap_sd / exact_sd - 1))
  expect_lt(err_q, max(abs(lap_q - exact_q)) / exact_sd)

  # Starting near the boundary, where the optimiser's first steps can leave
  # the support, finds the same mode. Observed: exact to 4e-9.
  fit_near <- inla_vanilla(lp_nan, c(x = 0.1), silent = TRUE)
  expect_equal(fit_near$mode[[1]], (shape - 1) / rate, tolerance = 1e-7)

  # -Inf and NaN are treated alike
  fit_inf <- inla_vanilla(lp_inf, c(x = 4), silent = TRUE)
  expect_equal(fit_inf$summary, fit$summary)

  # And so is -1e40, the value of a failed likelihood in lavaan and INLAvaan
  lp_big <- function(theta) {
    x <- theta[[1]]
    if (x <= 0) -1e40 else (shape - 1) * log(x) - rate * x
  }
  fit_big <- inla_vanilla(lp_big, c(x = 4), silent = TRUE)
  expect_identical(fit_big$summary, fit_inf$summary)
  expect_identical(fit_big$scan, fit_inf$scan)
})

test_that("a logpost of -1e39 or below counts as -Inf, also at init", {
  expect_identical(failed_lp(-1e40), -Inf)
  expect_identical(failed_lp(-1e39), -Inf)
  expect_identical(failed_lp(NaN), -Inf)
  expect_identical(failed_lp(-1e38), -1e38)
  expect_error(
    inla_vanilla(function(theta) -1e40, c(a = 0), silent = TRUE),
    "`logpost` is not finite at `init`",
    class = "inlavanilla_error"
  )
})

test_that("-Inf inside the scan range of one parameter does not break the fit", {
  # a ~ N(1, 1) truncated to a > -1.5 (2.5 SDs below the mode), and
  # b | a ~ N(a / 2, 0.75). The scan of `a` reaches 4 SDs, so its lowest grid
  # points are outside the region, where the Gaussian log-height would still
  # be above the threshold of the fit.
  n_outside <- 0
  lp <- function(theta) {
    a <- theta[["a"]]
    if (a < -1.5) {
      n_outside <<- n_outside + 1
      return(-Inf)
    }
    dnorm(a, 1, 1, log = TRUE) +
      dnorm(theta[["b"]], 0.5 * a, sqrt(0.75), log = TRUE)
  }
  expect_silent(fit <- inla_vanilla(lp, c(a = 0.3, b = -0.2), silent = TRUE))
  expect_identical(fit$warnings, character())
  expect_gt(n_outside, 0)
  expect_true(all(is.finite(fit$summary)))
  expect_true(all(fit$diagnostics$marginals$tails))

  # Exact truncated-normal moments of `a`, and of b = a / 2 + e with
  # e ~ N(0, 0.75) independent of a
  lo <- -2.5 # truncation point in standard units
  lambda <- dnorm(lo) / (1 - pnorm(lo))
  mean_a <- 1 + lambda
  sd_a <- sqrt(1 + lo * lambda - lambda^2)
  mean_b <- mean_a / 2
  sd_b <- sqrt(sd_a^2 / 4 + 0.75)
  # Observed: a's mean 0.018 SDs off and SD 2.3% too large, b's mean 0.0089
  # SDs off and SD 0.56% too large. The skew-normal sees only the Gaussian
  # inside the region (the points outside are dropped), so it matches the
  # Laplace approximation and cannot represent the hard edge; the errors are
  # the truncation's own effect.
  expect_lt(abs(fit$summary["a", "Mean"] - mean_a) / sd_a, 0.05)
  expect_lt(abs(fit$summary["a", "SD"] / sd_a - 1), 0.05)
  expect_lt(abs(fit$summary["b", "Mean"] - mean_b) / sd_b, 0.025)
  expect_lt(abs(fit$summary["b", "SD"] / sd_b - 1), 0.015)
})

test_that("a one-parameter model works end to end", {
  fit <- inla_vanilla(
    lp_pois,
    0.3,
    grad = gr_pois,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  expect_s3_class(fit, "inla_vanilla")
  expect_identical(dim(fit$summary), c(1L, 6L))
  expect_identical(dim(fit$sn), c(1L, 3L))
  expect_identical(dim(fit$cov), c(1L, 1L))
  expect_identical(rownames(fit$summary), "theta[1]")

  # Against the exact log-gamma posterior. Observed: mean 0.00066 SDs off,
  # SD 0.011% off, quantiles at most 0.0051 SDs off; the Laplace mean is
  # 0.13 SDs off. The log marginal likelihood is 0.0028 off the exact
  # log p(y) = -sum(log y!) + a0 log b0 - log Gamma(a0) + log Gamma(A)
  # - A log B.
  exact_mean <- digamma(pois_A) - log(pois_B)
  exact_sd <- sqrt(trigamma(pois_A))
  exact_q <- log(qgamma(c(0.025, 0.5, 0.975), pois_A, pois_B))
  expect_lt(abs(fit$summary[1, "Mean"] - exact_mean) / exact_sd, 0.002)
  expect_lt(abs(fit$summary[1, "SD"] / exact_sd - 1), 3e-4)
  expect_lt(
    max(abs(fit$summary[1, c("2.5%", "50%", "97.5%")] - exact_q)) / exact_sd,
    0.015
  )
  exact_logml <- -sum(lgamma(pois_y + 1)) +
    pois_a0 * log(pois_b0) -
    lgamma(pois_a0) +
    lgamma(pois_A) -
    pois_A * log(pois_B)
  expect_lt(abs(fit$logml - exact_logml), 0.008)

  out <- capture_output(print(fit))
  expect_match(out, "theta[1]", fixed = TRUE)
  out <- capture_output(print(summary(fit)))
  expect_match(out, "theta[1]", fixed = TRUE)
  # No Hessian condition number with one parameter: it is always 1
  expect_no_match(out, "Hessian condition")
  expect_match(capture_output(print(summary(fit_reg))), "Hessian condition")
  # No ridge bend with one parameter
  expect_identical(summary(fit)$diagnostics$ridge_bend, 0)

  calls <- record_plot(plot(fit))
  expect_true("theta[1]" %in% plot_strings(calls))
  expect_no_error(record_plot(plot(fit, laplace = FALSE)))

  set.seed(1)
  draws <- sampling(fit, nsamp = 2000)
  expect_identical(dim(draws), c(2000L, 1L))
  expect_identical(colnames(draws), "theta[1]")
  expect_true(all(is.finite(draws)))
  # Within 4 Monte Carlo standard errors of the skew-normal mean
  expect_lt(
    abs(mean(draws) - fit$summary[1, "Mean"]),
    4 * fit$summary[1, "SD"] / sqrt(2000)
  )
  set.seed(1)
  lambda <- sampling(fit, nsamp = 2000, fun = function(theta) {
    c(lambda = exp(theta[[1]]))
  })
  expect_identical(dim(lambda), c(2000L, 1L))
  expect_identical(colnames(lambda), "lambda")
  expect_equal(lambda[, 1], exp(draws[, 1]))
})

# (d) Improper or non-identified posteriors, and an unreached mode ------------

test_that("a posterior flat in one direction fails with the Hessian error", {
  lp_flat <- function(theta) -0.5 * (theta[["a"]] - 1)^2
  gr_flat <- function(theta) c(-(theta[["a"]] - 1), 0)
  expect_error(
    inla_vanilla(lp_flat, c(a = 0.3, b = 0.2), silent = TRUE),
    "Hessian at the posterior mode is not positive definite",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(lp_flat, c(a = 0.3, b = 0.2), grad = gr_flat, silent = TRUE),
    "Hessian at the posterior mode is not positive definite",
    class = "inlavanilla_error"
  )
})

test_that("a non-identified posterior fails with the Hessian error", {
  # Only a + b is identified
  lp_sum <- function(theta) -0.5 * (theta[["a"]] + theta[["b"]] - 1)^2
  gr_sum <- function(theta) rep(-(theta[["a"]] + theta[["b"]] - 1), 2)
  expect_error(
    inla_vanilla(lp_sum, c(a = 0.3, b = 0.2), silent = TRUE),
    "Hessian at the posterior mode is not positive definite",
    class = "inlavanilla_error"
  )
  expect_error(
    inla_vanilla(lp_sum, c(a = 0.3, b = 0.2), grad = gr_sum, silent = TRUE),
    "Hessian at the posterior mode is not positive definite",
    class = "inlavanilla_error"
  )
})

test_that("an improper posterior with no mode fails with the Hessian error", {
  # Increasing without bound in b, and flat (logpost = 0) in one dimension
  lp_up <- function(theta) -0.5 * (theta[["a"]] - 1)^2 + theta[["b"]]
  expect_error(
    inla_vanilla(lp_up, c(a = 0.3, b = 0.2), silent = TRUE),
    "Hessian at the posterior mode",
    class = "inlavanilla_error"
  )
  expect_snapshot(
    error = TRUE,
    transform = function(x) gsub("message: .*$", "message: <msg>", x),
    inla_vanilla(function(theta) 0, c(a = 0.3), silent = TRUE)
  )
})

test_that("an unreached mode gives a warning, a flag and a yellow stage line", {
  # One nlminb() iteration from init = 3, 9 posterior SDs above the mode
  # log(A / B) = 0.81, cannot reach it. The mode comes first in the one
  # diagnostics warning, with nlminb()'s message and a hint; the bad mode
  # also spoils the marginal, which the same warning reports.
  msgs <- NULL
  w <- expect_warning(
    msgs <- capture_messages(
      fit <- inla_vanilla(
        lp_pois,
        3,
        y = pois_y,
        a0 = pois_a0,
        b0 = pois_b0,
        vb_correction = "full",
        control = list(nlminb = list(iter.max = 1))
      )
    ),
    class = "inlavanilla_diagnostics_warning"
  )
  text <- unwrap(cli::ansi_strip(conditionMessage(w)))
  expect_match(
    text,
    "x The optimiser may have stopped short of the posterior mode: the gradient there is not zero \\(max \\|grad\\| = [0-9.]+\\), and one more Newton step"
  )
  expect_match(text, "Raise `mode_maxit` or `mode_maxeval`")
  # Observed 3.4 posterior SDs
  expect_gt(max(fit$diagnostics$marginals$mode_shift_sigma), 1)
  expect_output(
    print(summary(fit)),
    "Mode search stopped short (\"iteration limit",
    fixed = TRUE
  )
  expect_match(msgs, "! Stopped near the posterior mode", all = FALSE)
  # The VB correction moves the mean by more than 1 SD, so its stage line is
  # marked too; that it fell back to nlminb() is only reported
  expect_match(
    msgs,
    "! Applied VB mean correction; max \\|shift\\| = [0-9.]+ SD \\(fallback optimiser\\)",
    all = FALSE
  )
})

test_that("a VB fallback with a small shift leaves the stage line unmarked", {
  # One fixed-point iteration is not enough, so the VB correction falls back
  # to nlminb(); its shift, 0.13 posterior SDs, is healthy. As in INLAvaan,
  # the fallback is a route of the solver, not a sign of trouble.
  msgs <- capture_messages(
    fit <- inla_vanilla(
      lp_pois,
      0.3,
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      vb_correction = "full",
      control = list(vb_maxit = 1)
    )
  )
  expect_true(fit$diagnostics$vb$fallback)
  expect_identical(fit$warnings, character())
  expect_match(
    msgs,
    "v Applied VB mean correction; max \\|shift\\| = [0-9.]+ SD \\(fallback optimiser\\)",
    all = FALSE
  )
  expect_no_match(paste(msgs, collapse = ""), "! Applied VB mean correction")
})

test_that("nlminb's false convergence at an exact mode gives no warning", {
  # Starting at the mode of a centred quadratic, nlminb() without a gradient
  # reports "false convergence (8)" (observed here; it may differ between
  # platforms). The Newton step there is zero, so the package must not warn,
  # whatever nlminb() says; diagnostics() still reports nlminb()'s code as
  # INLAvaan defines it.
  expect_no_warning(
    fit <- suppressMessages(
      inla_vanilla(function(theta) -0.5 * sum(theta^2), c(a = 0, b = 0))
    )
  )
  expect_identical(fit$warnings, character())
  expect_equal(unname(fit$summary[, "SD"]), c(1, 1), tolerance = 1e-6)
  expect_equal(unname(fit$summary[, "Mean"]), c(0, 0), tolerance = 1e-6)
})

# (e) Progress messages and printed output -----------------------------------

test_that("by default each stage prints one line, and nothing else", {
  msgs <- capture_messages(fit <- inla_vanilla(lp_reg, init_reg))
  i_mode <- grep("Found the posterior mode in [0-9]+ iterations", msgs)
  i_vb <- grep("Applied VB mean correction; max", msgs)
  i_sn <- grep("Fitted 2 skew-normal posterior marginals", msgs)
  expect_length(msgs, 3)
  expect_length(i_mode, 1)
  expect_length(i_vb, 1)
  expect_length(i_sn, 1)
  expect_true(i_mode < i_vb && i_vb < i_sn)
  # Each line ends with the time it took
  expect_match(msgs, "\\[[0-9.]+m?s\\]\\s*$")
  # The lines are messages: nothing goes to standard output
  expect_identical(
    capture_output(suppressMessages(inla_vanilla(lp_reg, init_reg))),
    ""
  )
  expect_false(fit$verbose)
  expect_false(fit$silent)

  # No VB line without the VB correction
  msgs <- capture_messages(inla_vanilla(
    lp_reg,
    init_reg,
    vb_correction = "none"
  ))
  expect_false(any(grepl("VB", msgs)))
  expect_length(msgs, 2)
  expect_length(
    grep("Found the posterior mode|Fitted 2 skew-normal posterior", msgs),
    2
  )

  # One parameter: singular
  msgs <- capture_messages(inla_vanilla(lp_gauss, c(a = 0.3)))
  expect_match(msgs, "Fitted 1 skew-normal posterior marginal\\b", all = FALSE)
})

test_that("progress bars follow the user's cli.progress_show_after", {
  # A knitr or Quarto setup chunk sets the option to keep bars, which cannot
  # redraw in place there, out of the document, so the package must not
  # override it: it sets half a second only when the option is unset, and
  # restores the option afterwards. cli reads the delay when a bar is
  # created, so that is when it is recorded here.
  seen <- NULL
  create_bar <- cli::cli_progress_bar
  local_mocked_bindings(
    cli_progress_bar = function(...) {
      seen <<- c(seen, getOption("cli.progress_show_after", NA))
      create_bar(...)
    },
    .package = "cli"
  )
  # add = TRUE: a plain on.exit() would replace the exit handler that undoes
  # the mock, which then leaks into later tests
  old <- options(cli.progress_show_after = NULL)
  on.exit(options(old), add = TRUE)

  # Unset: half a second for each of the three stages, less for the first by the
  # time already gone, then unset again. That time can be a millisecond, or
  # nothing at all on a fast machine, so the first is only bounded.
  suppressMessages(inla_vanilla(lp_reg, init_reg))
  expect_length(seen, 3)
  expect_lte(seen[[1]], 0.5)
  expect_identical(seen[-1], rep(0.5, 2))
  expect_null(getOption("cli.progress_show_after"))

  # The time gone counts: a logpost that is slow until the first bar is created
  seen <- NULL
  slow_start <- function(theta) {
    if (is.null(seen)) {
      Sys.sleep(0.02)
    }
    lp_reg(theta)
  }
  suppressMessages(inla_vanilla(slow_start, init_reg))
  expect_lt(seen[[1]], 0.5)

  # Set by the user: kept
  seen <- NULL
  options(cli.progress_show_after = 2)
  suppressMessages(inla_vanilla(lp_reg, init_reg))
  expect_identical(seen, rep(2, 3))
  expect_identical(getOption("cli.progress_show_after"), 2)

  # No bars at all under silent = TRUE
  seen <- NULL
  inla_vanilla(lp_reg, init_reg, silent = TRUE)
  expect_null(seen)
})

test_that("a running stage shows its sentence and the time, not a cli bar", {
  # The clock: nothing in the first two seconds or outside a bar (where cli
  # gives ""), then the time so far for a stage without a total and the time
  # left for one with, once cli can estimate it
  left <- as.difftime(12.2, units = "secs")
  expect_identical(progress_clock(1.5, 6, left), "")
  expect_identical(progress_clock("", "", ""), "")
  expect_identical(progress_clock(3.4, NA, NA), " [3s]")
  expect_identical(progress_clock(3.4, 6, left), " [~12s left]")
  expect_identical(progress_clock(3.4, 6, NA), "")
  expect_identical(format_clock(0.2), "1s")
  expect_identical(format_clock(119.6), "2m 0s")

  # The finished line's time: the unit is chosen after rounding
  expect_identical(format_time(0.5934), "593ms")
  expect_identical(format_time(0.9996), "1.0s")
  expect_identical(format_time(2.83), "2.8s")
  expect_identical(format_time(59.96), "1m 0s")
  expect_identical(format_time(65.2), "1m 5s")
  expect_identical(format_time(119.6), "2m 0s")

  # The format of every line, for the fit's three stages and for LOO: a
  # cli bar would stretch the line to the width of the console
  formats <- NULL
  create_bar <- cli::cli_progress_bar
  local_mocked_bindings(
    cli_progress_bar = function(...) {
      formats <<- c(formats, list(...)$format)
      create_bar(...)
    },
    .package = "cli"
  )
  fit <- suppressMessages(inla_vanilla(lp_reg, init_reg))
  loglik <- function(theta) {
    dpois(
      reg_y,
      exp(theta[["intercept"]] + theta[["slope"]] * reg_x),
      log = TRUE
    )
  }
  loo(fit, loglik)
  expect_length(formats, 4)
  lines <- c(
    paste0("Finding the posterior mode, ", pb_calls),
    paste0("Applying VB mean correction, ", pb_calls),
    paste0("Fitting ", pb_item, " skew-normal posterior marginals"),
    "Computing the LOO, {cli::pb_current}/{cli::pb_total} loglik calls"
  )
  expect_true(all(mapply(grepl, lines, formats, fixed = TRUE)))
  expect_false(any(grepl("pb_bar", formats, fixed = TRUE)))
})

test_that("verbose = TRUE adds detail lines under the stage lines", {
  # The time and the padding before it, whose width follows the time's
  stage_text <- function(x) sub("\\s+\\[[0-9.]+m?s\\]\\s*$", "", x)
  default <- stage_text(capture_messages(inla_vanilla(lp_reg, init_reg)))
  msgs <- capture_messages(
    fit <- inla_vanilla(lp_reg, init_reg, verbose = TRUE)
  )
  expect_true(fit$verbose)
  expect_false(fit$silent)
  # The stage lines are the default ones, in the same order. Every other
  # line is an indented detail line, or a line of its own marked with an i.
  is_stage <- stage_text(msgs) %in% default
  expect_identical(stage_text(msgs)[is_stage], default)
  expect_match(msgs[!is_stage], "^(  |i )")
  expect_gt(sum(!is_stage), 15)

  text <- unwrap_msgs(msgs)
  for (pattern in c(
    "i 2 parameters: intercept and slope",
    "Derivatives by finite differences of logpost",
    "logpost at init -?[0-9.]+",
    "nlminb: .+, after [0-9]+ iterations? \\([0-9]+ function and [0-9]+ gradient evaluations\\)",
    "logpost at the mode -?[0-9.]+, whitened gradient",
    "Hessian by second differences of logpost: 6 calls",
    "Posterior correlation matrix: largest correlation -0.5[0-9]* \\(intercept, slope\\), smallest eigenvalue 0.4",
    "Laplace log marginal likelihood -?[0-9.]+",
    "Fixed-point steps, largest over the parameters \\(SD\\): ",
    "KL term [0-9.e-]+, giving a log marginal likelihood of -?[0-9.]+",
    "Largest shift -0.2[0-9]* SD, for intercept",
    "Shape +NMAD +Ridge bend +Tails +Unscanned +gamma1",
    "marks what summary\\(\\) flags",
    "i Done: [0-9]+ logpost calls in [0-9.]+m?s"
  )) {
    expect_match(text, pattern)
  }
  # The log marginal likelihoods shown are the fit's own
  expect_match(
    text,
    paste(
      "Laplace log marginal likelihood",
      format(round(fit$logml_laplace, 2), nsmall = 2)
    )
  )
  expect_match(
    text,
    paste(
      "log marginal likelihood of",
      format(round(fit$logml, 2), nsmall = 2)
    )
  )
  # Nothing is flagged, as in summary()
  rows <- grep("^  (intercept|slope) ", msgs, value = TRUE)
  expect_length(rows, 2)
  expect_no_match(rows, "!")
  # The calls of the stages add up to the total
  per_stage <- as.integer(sub(
    "^  ([0-9]+) logpost calls\n$",
    "\\1",
    grep("^  [0-9]+ logpost calls\n$", msgs, value = TRUE)
  ))
  expect_length(per_stage, 3)
  expect_identical(sum(per_stage), fit$counts[["logpost"]])
  expect_match(text, paste("Done:", fit$counts[["logpost"]], "logpost calls"))

  # With a gradient: the asymmetry of the Hessian and the gap from logpost
  text <- unwrap_msgs(capture_messages(
    inla_vanilla(lp_reg, init_reg, grad = gr_reg, verbose = TRUE)
  ))
  expect_match(text, "Gradient from grad")
  expect_match(text, "Hessian by central differences of grad: 4 calls")
  expect_match(
    text,
    "Asymmetry of the Hessian [0-9.e-]+ \\(warning > 0.001\\)"
  )
  expect_match(
    text,
    "Gap between grad and logpost [0-9.e-]+ \\(warning > 0.1\\)"
  )
  expect_match(text, "Done: [0-9]+ logpost and [0-9]+ grad calls")

  # With a Hessian: where it comes from, and its checks: its symmetry, against
  # the gradient, and the gradient and its diagonal against logpost
  text <- unwrap_msgs(capture_messages(
    fit <- inla_vanilla(
      lp_reg,
      init_reg,
      grad = gr_reg,
      hess = hess_reg,
      verbose = TRUE
    )
  ))
  expect_match(text, "Hessian from hess, checked at the mode")
  expect_match(
    text,
    "Hessian from hess: 1 call, and [0-9]+ logpost calls to check grad"
  )
  expect_match(
    text,
    "Discrepancy from central differences of grad [0-9.e-]+ \\(warning > 0.001\\), 4 grad calls"
  )
  expect_match(
    text,
    "Asymmetry of the Hessian [0-9.e-]+ \\(warning > 0.001\\)"
  )
  expect_match(
    text,
    "Gap between grad and logpost [0-9.e-]+ \\(warning > 0.1\\)"
  )
  expect_match(
    text,
    paste0(
      "Done: [0-9]+ logpost, [0-9]+ grad and ",
      fit$counts[["hess"]],
      " hess calls"
    )
  )

  # Without VB or scans, it says so
  msgs <- capture_messages(inla_vanilla(
    lp_reg,
    init_reg,
    vb_correction = "none",
    marginal_method = "gaussian",
    verbose = TRUE
  ))
  expect_match(
    msgs,
    "^i No VB correction \\(vb_correction = \"none\"\\)",
    all = FALSE
  )
  expect_match(msgs, "^i Gaussian marginals, so no scans", all = FALSE)
  expect_no_match(msgs, "Fixed-point|Shape")

  # One parameter: no correlations
  msgs <- capture_messages(inla_vanilla(lp_gauss, c(a = 0.3), verbose = TRUE))
  expect_match(msgs, "^i 1 parameter: a\n$", all = FALSE)
  expect_no_match(msgs, "correlation")
})

test_that("verbose output keeps its layout", {
  testthat::local_reproducible_output(width = 80, crayon = FALSE)
  expect_snapshot(
    invisible(inla_vanilla(lp_reg, init_reg, verbose = TRUE)),
    transform = scrub_numbers
  )
  expect_snapshot(
    invisible(inla_vanilla(lp_reg, init_reg, grad = gr_reg, verbose = TRUE)),
    transform = scrub_numbers
  )
})

test_that("printed output fits in 80 columns, however wide the console", {
  testthat::local_reproducible_output(width = 200)
  lines <- function(x) unlist(strsplit(x, "\n"))
  widest <- function(x) max(cli::ansi_nchar(lines(x)))
  out <- capture_output(print(fit_reg), width = 200)
  expect_lte(widest(out), 80)
  # The rule spans the 80 columns
  expect_identical(cli::ansi_nchar(lines(out)[1]), 80L)
  expect_lte(
    widest(capture_output(print(summary(fit_reg)), width = 200)),
    80
  )
  msgs <- capture_messages(
    inla_vanilla(lp_reg, init_reg, grad = gr_reg, verbose = TRUE)
  )
  expect_lte(widest(msgs), 80)
  # The bullets of the fit-time warning are wrapped too
  w <- expect_warning(
    suppressMessages(inla_vanilla(
      lp_pois,
      3,
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      control = list(nlminb = list(iter.max = 1))
    )),
    class = "inlavanilla_diagnostics_warning"
  )
  expect_lte(widest(conditionMessage(w)), 80)
  expect_gt(length(lines(conditionMessage(w))), 10)

  # A narrower console narrows everything
  expect_lte(
    widest(capture_output(print(summary(fit_reg)), width = 60)),
    60
  )
})

test_that("a VB correction that does not settle is flagged from end to end", {
  # Without a gradient the fallback minimises the rule's mean of logpost with
  # Stein's identity as its gradient. On a log-posterior of degree six the
  # two disagree, and nlminb() stops short. Observed: a step of 0.14 SDs
  # still to go. vb_maxit = 1 forces the fallback, which the fixed point
  # would not need.
  lp_x6 <- function(theta) -theta[[1]]^6 - 0.5 * theta[[1]]^2 + theta[[1]]
  ctrl_x6 <- list(vb_maxit = 1)
  w <- expect_warning(
    msgs <- capture_messages(
      fit <- inla_vanilla(
        lp_x6,
        c(t = 0.3),
        vb_correction = "full",
        control = ctrl_x6
      )
    ),
    class = "inlavanilla_diagnostics_warning"
  )
  expect_true(fit$diagnostics$vb$fallback)
  expect_gt(fit$diagnostics$marginals$vb_step_sigma, 0.1)
  expect_match(
    unwrap(cli::ansi_strip(conditionMessage(w))),
    "x The VB correction of the posterior mean did not converge: one more step would move `t` by"
  )
  expect_match(
    fit$warnings,
    "The VB correction of the posterior mean did not converge"
  )
  # The fit has no gradient, so the hint names one as the remedy
  expect_match(fit$warnings, "Without a gradient the VB mean is approximate")
  # The stage line is marked, and says so
  expect_match(
    msgs,
    "^! Applied VB mean correction; max .*, did not converge",
    all = FALSE
  )
  expect_match(
    capture_output(print(fit)),
    "\\| Not converged: VB did not settle \\("
  )
  # The verbose report marks the step where the fallback landed
  text <- unwrap_msgs(capture_messages(suppressWarnings(
    inla_vanilla(
      lp_x6,
      c(t = 0.3),
      vb_correction = "full",
      verbose = TRUE,
      control = ctrl_x6
    )
  )))
  expect_match(
    text,
    "One more step would move a mean by [0-9.]+ SD! \\(warning > 0.1 SD\\)"
  )
})

test_that("verbose = TRUE reports a restart, a VB fallback and heavy tails", {
  # The unreached mode of the test above: nlminb() is restarted with the
  # parameters rescaled, the VB correction falls back to nlminb(), and the
  # scan ends well above the threshold.
  msgs <- capture_messages(suppressWarnings(inla_vanilla(
    lp_pois,
    3,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    vb_correction = "full",
    control = list(nlminb = list(iter.max = 1)),
    verbose = TRUE
  )))
  text <- unwrap_msgs(msgs)
  expect_match(text, "Restarted nlminb with each parameter scaled")
  expect_match(
    text,
    "whitened gradient [0-9.e-]+ SD, Newton step [0-9.e-]+ SD! \\(warning >"
  )
  expect_match(
    text,
    "\n *Fell back to nlminb, as two steps in a row were over 1.5 SD"
  )
  expect_match(text, "\n *One more step would move a mean by [0-9.e-]+ SD")
  expect_no_match(text, "! Fell back")
  # The VB shift and the scan-end mass are marked where they are shown
  expect_match(
    text,
    "Largest shift -?[0-9.]+ SD!, for theta\\[1\\] \\(warning > 1 SD\\)"
  )
  expect_match(text, "heavy! +0\\.9[0-9]*! +")
  expect_match(text, "heavy!")
  # the unreached mode and what it leads to, in one diagnostics warning
  expect_match(text, "Done: .*, with 1 warning\n")
})

test_that("verbose = TRUE marks each value that summary() flags, and only those", {
  # A Cauchy posterior: NMAD above 0.1 and heavy tails, a small VB shift
  msgs <- capture_messages(suppressWarnings(inla_vanilla(
    function(theta) dt(theta[[1]], 1, log = TRUE),
    c(theta = 0.1),
    verbose = TRUE
  )))
  text <- paste(msgs, collapse = "")
  expect_match(text, "\n +theta +-?[0-9.]+ +0\\.[0-9]+! +[0-9.e-]+ +heavy! ")
  expect_match(text, "Largest shift [0-9.e-]+ SD, for theta")

  # Only a + b is identified: the Hessian condition number, 2e10, is marked
  y <- qnorm(ppoints(100))
  lp <- function(theta) {
    sum(dnorm(y, theta[[1]] + theta[[2]], 1, log = TRUE)) +
      sum(dnorm(theta, 0, 1e4, log = TRUE))
  }
  gr <- function(theta) sum(y - theta[[1]] - theta[[2]]) - theta / 1e8
  msgs <- capture_messages(suppressWarnings(
    inla_vanilla(lp, c(a = 0, b = 0), grad = gr, verbose = TRUE)
  ))
  expect_match(
    paste(msgs, collapse = ""),
    "Hessian condition number [0-9.e+]+!, in SD units"
  )

  # A healthy fit: no marks. The slope's ridge bend, 0.14, is below its
  # level.
  msgs <- capture_messages(inla_vanilla(lp_reg, init_reg, verbose = TRUE))
  text <- paste(msgs, collapse = "")
  expect_match(text, "Hessian condition number [0-9.]+, in SD units")
  expect_match(text, "Largest shift -?[0-9.]+ SD, for intercept")
  marked <- regmatches(text, gregexpr("[^ \n]+!", text))[[1]]
  expect_identical(marked, character())
})

test_that("silent = TRUE prints nothing at all", {
  expect_silent(fit <- inla_vanilla(lp_reg, init_reg, silent = TRUE))
  expect_true(fit$silent)
  expect_false(fit$verbose)
  expect_identical(fit$warnings, character())
  # Nor the note on repeated names, nor the messages and warnings of logpost
  lp_chatty <- function(theta) {
    message("evaluating logpost")
    warning("logpost is chatty")
    lp_gauss(theta)
  }
  expect_silent(fit <- inla_vanilla(lp_chatty, c(a = 0, a = 1), silent = TRUE))
  expect_identical(names(fit$mode), c("a[1]", "a[2]"))
  expect_identical(fit$warnings, "logpost is chatty")
  # Errors are still raised
  expect_error(
    inla_vanilla(function(theta) stop("bad data"), c(a = 0.5), silent = TRUE),
    "while evaluating logpost at init",
    class = "inlavanilla_error"
  )
})

test_that("silent = TRUE records each warning once, as plain text", {
  # An unreached mode (as above), and a logpost that warns at every call
  fit_short <- function() {
    inla_vanilla(
      lp_pois,
      3,
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      control = list(nlminb = list(iter.max = 1)),
      silent = TRUE
    )
  }
  expect_silent(fit <- fit_short())
  # The unreached mode and what it leads to, in one diagnostics warning
  expect_length(fit$warnings, 1)
  expect_match(
    fit$warnings[1],
    "^Fit diagnostics flagged [0-9] potential issues:\n"
  )
  expect_match(
    fit$warnings[1],
    "Raise `mode_maxit` or `mode_maxeval` in `vanilla_control()`.",
    fixed = TRUE
  )
  # The diagnostics show the same unreached mode as without silent
  expect_gt(max(fit$diagnostics$marginals$mode_shift_sigma), 1)

  # Plain text, whatever the console: no colours, no cli markup and no line
  # wrapping, so the headline, each bullet and the closing pointer are a line
  # each
  local({
    testthat::local_reproducible_output(width = 30, crayon = TRUE)
    # testthat leaves conditions unwrapped; wrap them at 30 characters
    old <- options(cli.condition_width = 30)
    on.exit(options(old), add = TRUE)
    fit <- fit_short()
    expect_false(any(grepl("\033", fit$warnings, fixed = TRUE)))
    expect_false(any(grepl("{.", fit$warnings, fixed = TRUE)))
    lines <- strsplit(fit$warnings[1], "\n")[[1]]
    expect_match(lines[-1], "^[xi] ")
    expect_length(
      lines,
      length(diagnostic_problems(
        fit_dg(fit),
        FALSE,
        advice = inlavanilla_advice
      )) +
        2
    )
    # whereas the warning as signalled is styled and wrapped
    w <- tryCatch(
      suppressMessages(inla_vanilla(
        lp_pois,
        3,
        y = pois_y,
        a0 = pois_a0,
        b0 = pois_b0,
        control = list(nlminb = list(iter.max = 1))
      )),
      inlavanilla_warning = identity
    )
    expect_true(grepl("\033", conditionMessage(w), fixed = TRUE))
    expect_gt(length(strsplit(conditionMessage(w), "\n")[[1]]), length(lines))
  })

  n_calls <- 0
  lp_warns <- function(theta) {
    n_calls <<- n_calls + 1
    warning("logpost is chatty")
    lp_gauss(theta)
  }
  fit <- inla_vanilla(lp_warns, c(a = 0.3, b = 0.2), silent = TRUE)
  expect_gt(n_calls, 50)
  expect_identical(fit$warnings, "logpost is chatty")
})

test_that("without silent = TRUE, warnings are signalled and also recorded", {
  w <- expect_warning(
    fit <- suppressMessages(inla_vanilla(
      lp_pois,
      3,
      y = pois_y,
      a0 = pois_a0,
      b0 = pois_b0,
      control = list(nlminb = list(iter.max = 1))
    )),
    "may have stopped short",
    class = "inlavanilla_diagnostics_warning"
  )
  # The record is the warning's message, as plain text
  squish <- function(x) gsub("\\s+", " ", cli::ansi_strip(x))
  expect_length(fit$warnings, 1)
  expect_identical(squish(fit$warnings[1]), squish(conditionMessage(w)))

  # Every warning of logpost is signalled, and recorded once
  n_calls <- 0
  lp_warns <- function(theta) {
    n_calls <<- n_calls + 1
    warning("logpost is chatty")
    lp_gauss(theta)
  }
  n_signalled <- 0
  fit <- withCallingHandlers(
    suppressMessages(inla_vanilla(lp_warns, c(a = 0.3, b = 0.2))),
    warning = function(w) {
      n_signalled <<- n_signalled + 1
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(n_signalled, n_calls)
  expect_identical(fit$warnings, "logpost is chatty")
})

test_that("the output level does not change the fit", {
  # Only the record of the settings, the timing and the call differ
  strip <- function(fit) {
    fit[c("verbose", "silent", "timing", "call")] <- NULL
    fit
  }
  settings <- list(
    list(),
    list(grad = gr_reg),
    list(vb_correction = "none", marginal_method = "gaussian")
  )
  for (s in settings) {
    fit_at <- function(...) {
      suppressMessages(do.call(
        inla_vanilla,
        c(list(lp_reg, init_reg), s, list(...))
      ))
    }
    base <- strip(fit_at(silent = TRUE))
    expect_identical(strip(fit_at()), base)
    expect_identical(strip(fit_at(verbose = TRUE)), base)
  }
})

test_that("print() shows the summary table and returns the fit invisibly", {
  testthat::local_reproducible_output(width = 80, crayon = FALSE)
  expect_snapshot(print(fit_reg), transform = scrub_output)

  res <- NULL
  out <- capture_output(res <- withVisible(print(fit_reg)))
  expect_false(res$visible)
  expect_identical(res$value, fit_reg)
  # The rule names the approximation, not the time it took, which the
  # headline under it gives, with the log marginal likelihood
  expect_match(
    out,
    "^-- INLAvanilla v[0-9.-]+ -+ Skew-normal \\+ one-step VB --\n"
  )
  expect_no_match(strsplit(out, "\n")[[1]][1], "[0-9](ms|s)\\b|parameters")
  expect_match(
    out,
    "--\n\nLog marginal likelihood: [-0-9.]+ \\| Converged in [0-9]+ iterations? \\([0-9.]+m?s\\)\n\n"
  )
  # The log marginal likelihood shown is fit$logml, to 2 decimals
  expect_match(out, format(round(fit_reg$logml, 2), nsmall = 2), fixed = TRUE)

  out <- capture_output(print(fit_reg_novb))
  expect_match(out, "^-- INLAvanilla v[0-9.-]+ -+ Skew-normal --\n")

  # The fit records the version that made it, and both headers show it
  ver <- utils::packageDescription("inlavanilla", fields = "Version")
  expect_identical(fit_reg$version, ver)
  expect_identical(summary(fit_reg)$version, ver)
  expect_match(out, paste0("^-- INLAvanilla v", ver, " -"), fixed = FALSE)
  expect_match(
    capture_output(print(summary(fit_reg))),
    paste0("^-- INLAvanilla v", ver, " summary -")
  )
  # A fit saved before the version was stored still prints
  old <- fit_reg
  old$version <- NULL
  expect_match(capture_output(print(old)), "^-- INLAvanilla -+ Skew-normal")
  expect_match(
    capture_output(print(summary(old))),
    "^-- INLAvanilla summary -+ Skew-normal"
  )
  expect_match(
    capture_output(print(summary(fit_reg_novb))),
    "-- Skew-normal --"
  )
})

test_that("print() points to the fit's warnings and to flagged checks", {
  testthat::local_reproducible_output(width = 80, crayon = FALSE)
  # A Gaussian posterior: no warnings and no flags, so the output ends with
  # the table
  fit_ok <- inla_vanilla(lp_gauss, c(a = 0.3, b = 0.2), silent = TRUE)
  out <- capture_output(print(fit_ok))
  expect_match(
    out,
    "Log marginal likelihood: [-0-9.]+ \\| Converged in [0-9]+ iterations? \\([0-9.]+m?s\\)\n"
  )
  expect_match(out, "\n2 b +[-0-9. ]+$")

  # Converged means both checks pass: the mode check, and the VB
  # correction's settling
  fit <- fit_ok
  fit$diagnostics$marginals$mode_shift_sigma[1] <- 0.5
  out <- capture_output(print(fit))
  expect_match(
    out,
    "\\| Not converged after [0-9]+ iterations? \\([0-9.]+m?s\\)\n"
  )
  expect_no_match(out, "Converged")
  fit <- fit_ok
  fit$diagnostics$marginals$vb_step_sigma[2] <- 0.5
  out <- capture_output(print(fit))
  expect_match(
    out,
    "\\| Not converged: VB did not settle \\([0-9.]+m?s\\)\n"
  )
  # With vb_correction = "none" only the mode check counts
  fit$diagnostics$marginals$vb_step_sigma[2] <- NA
  fit$diagnostics$vb <- NULL
  expect_match(capture_output(print(fit)), "\\| Converged in")
  # Too narrow for one line, the headline takes two, and wraps further on a
  # console narrower still
  out <- capture_output(print(fit_ok), width = 50)
  expect_match(
    out,
    "\nLog marginal likelihood: [-0-9.]+\nConverged in [0-9]+ iterations?"
  )
  fit <- fit_ok
  fit$diagnostics$marginals$mode_shift_sigma[1] <- 0.5
  out <- capture_output(print(fit), width = 30)
  expect_lte(max(nchar(strsplit(out, "\n")[[1]])), 30)
  expect_match(unwrap(out), "\nNot converged after [0-9]+ iterations?")

  # summary() opens with the same headline, with the mode check first
  headline <- function(f) {
    strsplit(capture_output(print(summary(f))), "\n")[[1]][3]
  }
  expect_match(headline(fit_ok), "\\| Converged in [0-9]+ iterations? \\(")
  fit <- fit_ok
  fit$diagnostics$marginals$vb_step_sigma[2] <- 0.5
  expect_match(headline(fit), "\\| Not converged: VB did not settle \\(")
  fit$diagnostics$marginals$mode_shift_sigma[1] <- 0.5
  expect_match(headline(fit), "\\| Not converged after [0-9]+ iterations? \\(")

  # In UTF-8 the separator is a middle dot
  testthat::local_reproducible_output(width = 80, unicode = TRUE)
  expect_match(
    capture_output(print(fit_ok)),
    "Log marginal likelihood: [-0-9.]+ \u00b7 Converged in"
  )
  testthat::local_reproducible_output(width = 80, unicode = FALSE)

  fit <- fit_ok
  fit$warnings <- c("first", "second")
  out <- capture_output(print(fit))
  expect_match(
    out,
    "! 2 warnings during the fit, kept in `$warnings`.",
    fixed = TRUE
  )
  expect_no_match(out, "flagged")

  # One line for any number of flagged checks, counted as summary() flags
  # them: the count is the number of "!" lines of summary(), for each check
  # alone and for all of them at once
  n_counted <- function(fit) {
    out <- capture_output(print(fit))
    n <- regmatches(
      out,
      regexpr("[0-9]+(?= checks? flagged by)", out, perl = TRUE)
    )
    if (length(n) == 0L) 0L else as.integer(n)
  }
  n_flag_lines <- function(fit) {
    lines <- strsplit(capture_output(print(summary(fit))), "\n")[[1]]
    length(grep("^! ", lines))
  }
  trip <- list(
    grad_gap = function(f) {
      f$diagnostics$marginals$grad_gap[1] <- 0.5
      f
    },
    mode = function(f) {
      f$diagnostics$marginals$mode_shift_sigma[1] <- 0.5
      f
    },
    vb_step = function(f) {
      f$diagnostics$marginals$vb_step_sigma[2] <- 0.4
      f
    },
    vb_check = function(f) {
      f$diagnostics$vb$solve <- TRUE
      f$diagnostics$vb$check_worst <- rownames(f$diagnostics$marginals)[2]
      f
    },
    hess_cond = function(f) {
      f$diagnostics$optim$hess_cond_cor <- 1e9
      f
    },
    vb = function(f) {
      f$diagnostics$marginals$vb_shift_sigma[2] <- -1.5
      f
    },
    nmad = function(f) {
      f$diagnostics$marginals$nmad[2] <- 0.2
      f
    },
    unscanned_mass = function(f) {
      f$diagnostics$marginals$unscanned_mass[1] <- 0.3
      f
    },
    tails = function(f) {
      f$diagnostics$marginals$tails[2] <- FALSE
      f
    },
    ridge_bend = function(f) {
      f$diagnostics$marginals$ridge_bend[1] <- 0.5
      f
    },
    mean_gap = function(f) {
      f$diagnostics$marginals$mean_gap[2] <- -0.3
      f
    }
  )
  # Every check that summary() flags
  expect_identical(names(trip), names(check_flags(fit_dg(fit_ok), FALSE)))
  expect_identical(n_counted(fit_ok), 0L)
  expect_identical(n_flag_lines(fit_ok), 0L)
  for (check in names(trip)) {
    fit <- trip[[check]](fit_ok)
    expect_identical(names(which(check_flags(fit_dg(fit), FALSE))), check)
    expect_identical(n_counted(fit), 1L, label = check)
    expect_identical(n_flag_lines(fit), 1L, label = check)
  }
  out <- capture_output(print(trip$ridge_bend(fit_ok)))
  expect_match(out, "! 1 check flagged by `summary()`.", fixed = TRUE)
  expect_match(
    out,
    "i `diagnostics(fit, type = \"flagged\")` lists it.",
    fixed = TRUE
  )
  expect_no_match(out, "warning")
  # All 11 at once give 10 flags: after the solve of a flagged one step, the
  # step still to go is recorded and is not a flag
  fit <- fit_ok
  for (f in trip) {
    fit <- f(fit)
  }
  out <- capture_output(print(fit))
  expect_match(out, "! 10 checks flagged by `summary()`.", fixed = TRUE)
  expect_identical(n_flag_lines(fit), 10L)
  # Nor does it count against convergence
  fit <- trip$vb_step(trip$vb_check(fit_ok))
  expect_match(headline(fit), "\\| Converged in")
  expect_match(headline(trip$vb_step(fit_ok)), "\\| Not converged: VB did")

  # A normal mean with an unknown SD from 12 observations: summary() flags
  # the ridge bend of the mean alone (4 / 12 nats), and nothing in the small
  # Poisson regression, whose largest ridge bend is 0.14
  y12 <- c(9.6, 11.2, 8.1, 10.4, 12.9, 9.9, 7.4, 10.8, 11.6, 9.0, 10.1, 12.2)
  lp_mean <- function(theta) {
    sum(dnorm(y12, theta[["mu"]], exp(theta[["log_sigma"]]), log = TRUE))
  }
  fit <- inla_vanilla(lp_mean, c(mu = 10, log_sigma = 0), silent = TRUE)
  expect_identical(names(which(check_flags(fit_dg(fit), FALSE))), "ridge_bend")
  out <- capture_output(print(fit))
  expect_match(out, "! 1 check flagged by `summary()`.", fixed = TRUE)
  expect_identical(n_flag_lines(fit), 1L)
  expect_no_match(capture_output(print(fit_reg)), "flagged")
  expect_identical(n_flag_lines(fit_reg), 0L)
  expect_identical(n_counted(fit_reg_novb), 0L)
  expect_identical(n_flag_lines(fit_reg_novb), 0L)
  # Gaussian marginals have no scans, so nothing to flag here
  fit_n <- inla_vanilla(
    lp_reg,
    init_reg,
    marginal_method = "gaussian",
    silent = TRUE
  )
  expect_identical(n_counted(fit_n), 0L)
  expect_identical(n_flag_lines(fit_n), 0L)

  # A heavy-tailed posterior: its warning and its flags
  lp <- function(theta) dt(theta[[1]], 1, log = TRUE)
  fit <- inla_vanilla(lp, c(theta = 0.1), silent = TRUE)
  out <- capture_output(print(fit))
  expect_match(out, "! 1 warning during the fit", fixed = TRUE)
  expect_match(out, "checks flagged by `summary()`", fixed = TRUE)
  expect_identical(n_counted(fit), n_flag_lines(fit))
})

test_that("print() rounds each row to three significant figures of its SD", {
  # Two independent Gaussians on very different scales: N(100, 0.002^2) and
  # N(1000, 300^2). Each row gets the decimals its own SD needs, so the
  # first shows five decimals and the second none, and the decimal points
  # line up down each column.
  testthat::local_reproducible_output(width = 80, crayon = FALSE)
  lp <- function(theta) {
    dnorm(theta[[1]], 100, 0.002, log = TRUE) +
      dnorm(theta[[2]], 1000, 300, log = TRUE)
  }
  fit <- inla_vanilla(lp, c(a = 99.999, b = 500), silent = TRUE)
  expect_equal(unname(fit$summary[, "SD"]), c(0.002, 300), tolerance = 1e-6)
  out <- strsplit(capture_output(print(fit)), "\n")[[1]]
  line_a <- grep("^1 a ", out, value = TRUE)
  line_b <- grep("^2 b ", out, value = TRUE)
  row_a <- strsplit(trimws(line_a), " +")[[1]]
  row_b <- strsplit(trimws(line_b), " +")[[1]]
  expect_identical(
    row_a,
    c(
      "1",
      "a",
      "100.00000",
      "0.00200",
      "99.99608",
      "100.00000",
      "100.00392",
      "100.00000"
    )
  )
  expect_identical(
    row_b,
    c("2", "b", "1000", "300", "412", "1000", "1588", "1000")
  )
  # Each decimal point of row a sits just after the last digit of row b
  points_a <- gregexpr(".", line_a, fixed = TRUE)[[1]]
  ends_b <- gregexpr("[0-9]+", line_b)[[1]]
  ends_b <- (ends_b + attr(ends_b, "match.length"))[-1]
  expect_identical(as.integer(points_a), as.integer(ends_b))
})

test_that("the posterior table lines up decimal points", {
  # Each number to the decimals of its row, laid out as the diagnostics
  # table is: integer parts right-aligned, decimals left-aligned
  cells <- function(x, dec) format_decimals(x, dec)$plain
  expect_identical(
    cells(c(102.35, 0.0012, -12345), c(4, 6, -1)),
    c("   102.3500  ", "     0.001200", "-12345       ")
  )
  # A number that rounds to zero has no sign
  expect_identical(cells(c(-1e-9, 1), 3), c("0.000", "1.000"))
  expect_identical(cells(c(NA, Inf, 2), 1), c(" NA  ", "Inf  ", "  2.0"))
  # The option OutDec does not change the cells, which are split at the point
  x <- c(1.5, 0.33, 123456789012345)
  sigfig_cells <- format_sigfig(x, 3)$plain
  y <- c(1.5, 0.33, 0.0012)
  sigfig_plain <- format_sigfig(y, 3)$plain
  local({
    old <- options(OutDec = ",")
    on.exit(options(old))
    expect_identical(
      cells(c(102.35, 0.0012, -12345), c(4, 6, -1)),
      c("   102.3500  ", "     0.001200", "-12345       ")
    )
    expect_identical(format_sigfig(x, 3)$plain, sigfig_cells)
    expect_identical(format_sigfig(y, 3)$plain, sigfig_plain)
  })

  # Leading zeros are grey, except in a zero, and so are the integer digits
  # past the last significant one, though never the first
  local_reproducible_output(crayon = TRUE)
  styled <- format_decimals(c(0.0012, 0, -12345, 5), c(4, 3, -1, -1))$styled
  expect_match(styled[1], cli::col_grey("0.00"), fixed = TRUE)
  expect_false(cli::ansi_has_any(styled[2]))
  expect_match(styled[3], paste0("-1234", cli::col_grey("5")), fixed = TRUE)
  expect_false(cli::ansi_has_any(styled[4]))
})

test_that("tables number their rows in grey, as a tibble does", {
  # Right-aligned, before the row names
  local_reproducible_output(crayon = TRUE)
  tab <- matrix(
    seq(0.5, 5, by = 0.5),
    10,
    dimnames = list(letters[1:10], "Mean")
  )
  out <- capture_output(cat_table(tab, scale = rep(1, 10), rowid = TRUE))
  expect_match(out, cli::col_grey(" 1"), fixed = TRUE)
  lines <- cli::ansi_strip(strsplit(out, "\n")[[1]])
  expect_identical(
    lines[c(1, 2, 11)],
    c("      Mean", " 1 a  0.50", "10 j  5.00")
  )
})

test_that("print(summary()) shows marginals, diagnostics and the evidence", {
  testthat::local_reproducible_output(width = 80, crayon = FALSE)
  expect_snapshot(print(summary(fit_reg)), transform = scrub_output)

  expect_snapshot(print(summary(fit_reg_novb)), transform = scrub_output)

  fit_grad <- inla_vanilla(
    lp_pois,
    0.3,
    grad = gr_pois,
    y = pois_y,
    a0 = pois_a0,
    b0 = pois_b0,
    silent = TRUE
  )
  out <- capture_output(print(summary(fit_grad)))
  expect_match(
    out,
    paste0(
      fit_grad$counts[["logpost"]],
      " logpost and ",
      fit_grad$counts[["grad"]],
      " grad calls"
    )
  )

  s <- summary(fit_reg)
  res <- NULL
  out <- capture_output(res <- withVisible(print(s)))
  expect_false(res$visible)
  expect_identical(res$value, s)
})

test_that("print(summary()) fits the console width", {
  testthat::local_reproducible_output(crayon = FALSE)
  probs <- c(0.01, 0.025, 0.1, 0.25, 0.5, 0.75, 0.9, 0.975, 0.99)
  s <- summary(fit_reg, probs = probs)
  out <- strsplit(capture_output(print(s), width = 40), "\n")[[1]]
  expect_lte(max(nchar(out)), 40)
  # The table splits into column blocks, each with its own header
  heads <- c("Mean", "SD", paste0(100 * probs, "%"), "Mode")
  for (h in heads) {
    expect_true(any(grepl(h, out, fixed = TRUE)), label = h)
  }
  expect_gt(sum(grepl("^1 intercept ", out)), 2)
  # A status line wraps with a hanging indent
  i <- grep("^v Mode found", out)
  expect_length(i, 1)
  expect_match(out[i + 1], "^  [^ ]")
})

test_that("printed output is plain ASCII unless the console shows UTF-8", {
  fit_text <- function() {
    c(
      capture_output(print(fit_reg)),
      capture_output(print(summary(fit_reg))),
      capture_messages(inla_vanilla(lp_reg, init_reg)),
      capture_messages(inla_vanilla(lp_reg, init_reg, verbose = TRUE)),
      capture_messages(inla_vanilla(
        lp_reg,
        init_reg,
        grad = gr_reg,
        vb_correction = "none",
        marginal_method = "gaussian",
        verbose = TRUE
      ))
    )
  }
  local({
    testthat::local_reproducible_output(unicode = FALSE)
    out <- fit_text()
    expect_false(any(grepl("[^\001-\177]", out, useBytes = TRUE)))
    expect_match(
      out,
      "-- INLAvanilla v[0-9.-]+ -+ Skew-normal \\+ one-step VB --",
      all = FALSE
    )
    expect_match(out, "max \\|shift\\| = [0-9.e-]+ SD", all = FALSE)
    expect_match(out, "Largest shift [0-9.e-]+ SD", all = FALSE)
  })
  local({
    testthat::local_reproducible_output(unicode = TRUE)
    out <- fit_text()
    expect_match(
      out,
      "\u2500 INLAvanilla v[0-9.-]+ \u2500+ Skew-normal",
      all = FALSE
    )
    expect_match(out, "max \\|\u03b4\\| = [0-9.e-]+\u03c3", all = FALSE)
    expect_match(out, "Largest shift [0-9.e-]+\u03c3", all = FALSE)
  })
})

test_that("summary() returns the table and the diagnostics", {
  s <- summary(fit_reg)
  expect_s3_class(s, "summary.inla_vanilla")
  expect_identical(
    colnames(s$table),
    c("Mean", "SD", "2.5%", "50%", "97.5%", "Mode")
  )
  expect_identical(rownames(s$table), names(init_reg))
  # The default table is fit$summary
  expect_equal(s$table, fit_reg$summary)
  expect_s3_class(s$diagnostics, "data.frame")
  expect_identical(
    names(s$diagnostics),
    c(
      "mode_shift_sigma",
      "kld",
      "vb_shift",
      "vb_shift_sigma",
      "nmad",
      "alpha",
      "unscanned_mass",
      "vb_step_sigma",
      "grad_gap",
      "mean_gap",
      "gamma1",
      "tails",
      "ridge_bend",
      "marginal_scan"
    )
  )
  expect_identical(
    s$diagnostics$marginal_scan,
    rep("linear", length(init_reg))
  )
  expect_identical(rownames(s$diagnostics), names(init_reg))
  expect_identical(s$logml, fit_reg$logml)
  expect_identical(s$logml_laplace, fit_reg$logml_laplace)

  # The diagnostics are what they say: shifts and gaps in posterior SDs
  sds <- sqrt(diag(fit_reg$cov))
  expect_equal(s$diagnostics$vb_shift, unname(fit_reg$mean_vb - fit_reg$mode))
  expect_equal(
    s$diagnostics$vb_shift_sigma,
    unname((fit_reg$mean_vb - fit_reg$mode) / sds)
  )
  expect_equal(
    s$diagnostics$mean_gap,
    unname((fit_reg$summary[, "Mean"] - fit_reg$mean_vb) / sds)
  )
  expect_equal(s$diagnostics$alpha, unname(fit_reg$sn[, "alpha"]))
})

test_that("coef() gives the posterior means of summary()", {
  expect_identical(coef(fit_reg), fit_reg$summary[, "Mean"])
  expect_identical(names(coef(fit_reg)), names(init_reg))

  # Gaussian marginals are centred at the VB mean, or at the mode without VB
  fit_g <- inla_vanilla(
    lp_reg,
    init_reg,
    marginal_method = "gaussian",
    silent = TRUE
  )
  expect_equal(coef(fit_g), fit_g$mean_vb)
  fit_g_novb <- inla_vanilla(
    lp_reg,
    init_reg,
    marginal_method = "gaussian",
    vb_correction = "none",
    silent = TRUE
  )
  expect_equal(coef(fit_g_novb), fit_g_novb$mode)

  # One parameter keeps its name
  fit_1 <- inla_vanilla(lp_gauss, c(mu = 0), silent = TRUE)
  expect_identical(names(coef(fit_1)), "mu")
})

test_that("the printed model's summary agrees with 2D quadrature", {
  # The snapshots above freeze the summary of fit_reg; check that what they
  # freeze is right, against a 201 x 201 grid over +-7 Laplace SDs. Observed:
  # skew-normal means 0.0022 and 0.0059 SDs off (Laplace 0.23 and 0.084),
  # the intercept's SD 0.37% too large, and the slope's SD 3.3% too small:
  # the small-n narrowing of the straight scan path, which the ridge
  # bend measures for the slope (0.14, against 0.037 for the intercept).
  # That is below the flag level, and below the 5.3% that the ridge bend
  # predicts through the normal-mean formula, which overstates the
  # narrowing in this GLM. The log marginal likelihood is 0.017 too large.
  sds <- sqrt(diag(fit_reg$cov))
  ga <- fit_reg$mode[["intercept"]] + seq(-7, 7, length.out = 201) * sds[[1]]
  gb <- fit_reg$mode[["slope"]] + seq(-7, 7, length.out = 201) * sds[[2]]
  grid <- expand.grid(a = ga, b = gb)
  eta <- outer(grid$a, rep(1, length(reg_x))) + outer(grid$b, reg_x)
  lp <- rowSums(sweep(eta, 2, reg_y, "*") - exp(eta)) -
    sum(lgamma(reg_y + 1)) +
    dnorm(grid$a, 0, 2, log = TRUE) +
    dnorm(grid$b, 0, 2, log = TRUE)
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  exact_mean <- c(sum(w * grid$a), sum(w * grid$b))
  exact_sd <- sqrt(c(
    sum(w * (grid$a - exact_mean[1])^2),
    sum(w * (grid$b - exact_mean[2])^2)
  ))
  exact_logml <- max(lp) +
    log(sum(exp(lp - max(lp))) * diff(ga[1:2]) * diff(gb[1:2]))

  err_mean <- abs(fit_reg$summary[, "Mean"] - exact_mean) / exact_sd
  expect_true(all(err_mean < 0.015))
  expect_true(all(err_mean < abs(fit_reg$mode - exact_mean) / exact_sd))
  sd_ratio <- fit_reg$summary[, "SD"] / exact_sd
  expect_lt(abs(sd_ratio[["intercept"]] - 1), 0.01)
  expect_gt(sd_ratio[["slope"]], 0.94)
  expect_lt(sd_ratio[["slope"]], 1)
  bend <- summary(fit_reg)$diagnostics$ridge_bend
  expect_gt(bend[[2]], 3 * bend[[1]])
  expect_true(all(bend < summary_levels$ridge_bend))
  expect_lt(1 - sd_ratio[["slope"]], 1 - sqrt(1 - 0.75 * bend[[2]]))
  expect_lt(abs(fit_reg$logml - exact_logml), 0.035)
})

test_that("summary(probs = ) gives the requested quantile columns", {
  s <- summary(fit_reg, probs = c(0.1, 0.9))
  expect_identical(colnames(s$table), c("Mean", "SD", "10%", "90%", "Mode"))
  expect_equal(
    s$table[, c("Mean", "SD", "Mode")],
    fit_reg$summary[, c("Mean", "SD", "Mode")]
  )

  # The columns are quantiles of the fitted skew-normals: check the CDF at
  # them by integrating the skew-normal density written out here. Observed:
  # agreement to 1e-9.
  for (j in seq_len(nrow(fit_reg$sn))) {
    sn <- fit_reg$sn[j, ]
    dens <- function(x) sn_density(x, sn[["xi"]], sn[["omega"]], sn[["alpha"]])
    for (p in c(0.1, 0.9)) {
      q <- s$table[j, paste0(100 * p, "%")]
      cdf <- integrate(dens, -Inf, q, rel.tol = 1e-10)$value
      expect_equal(cdf, p, tolerance = 1e-6)
    }
  }

  # Probabilities in any order give columns in that order
  s_rev <- summary(fit_reg, probs = c(0.9, 0.1))
  expect_identical(colnames(s_rev$table), c("Mean", "SD", "90%", "10%", "Mode"))
  expect_identical(s_rev$table[, "90%"], s$table[, "90%"])
  expect_identical(s_rev$table[, "10%"], s$table[, "10%"])

  # Odd probabilities are labelled as quantile() labels them
  s <- summary(fit_reg, probs = c(0.005, 1 / 3))
  expect_identical(
    colnames(s$table),
    c("Mean", "SD", names(quantile(1, c(0.005, 1 / 3))), "Mode")
  )
  expect_output(print(s), "33.33333%", fixed = TRUE)
})

test_that("summary() rejects probabilities outside (0, 1)", {
  for (bad in list(0, c(0.5, 1), c(0.5, NA), "0.5")) {
    expect_error(
      summary(fit_reg, probs = bad),
      "`probs` must be probabilities strictly between 0 and 1",
      class = "inlavanilla_error"
    )
  }
  expect_snapshot(error = TRUE, summary(fit_reg, probs = c(0.5, 1)))
})

test_that("summary() with no probabilities gives a table without quantiles", {
  # probs = numeric(0) used to pass the check and then fail in sn_summary()
  # with base R's "length of 'dimnames' [2] not equal to array extent",
  # because format_probs(numeric(0)) returned "%".
  res <- tryCatch(summary(fit_reg, probs = numeric(0)), error = identity)
  expect_s3_class(res, "summary.inla_vanilla")
  expect_identical(colnames(res$table), c("Mean", "SD", "Mode"))
  expect_equal(res$table, fit_reg$summary[, c("Mean", "SD", "Mode")])
  expect_output(print(res), "Posterior marginals")
})

test_that("the diagnostics table formats numbers as a tibble prints them", {
  # The expected cells are what tibble 3.3 prints with pillar.sigfig = 2:
  # decimal points lined up, a trailing zero kept only where it is
  # significant, and a point left on a number rounded to a whole one
  cells <- function(x) format_sigfig(x, sigfig = 2)$plain
  expect_identical(cells(c(-0.0017, 0.38)), c("-0.0017", " 0.38  "))
  expect_identical(cells(c(4.5e-05, 0.011)), c("0.000045", "0.011   "))
  expect_identical(cells(c(0.33, 1e-05)), c("0.33   ", "0.00001"))
  expect_identical(cells(c(123.456, 1.5)), c("123. ", "  1.5"))
  expect_identical(cells(c(0.3001, 9.99)), c(" 0.30", "10.0 "))
  expect_identical(cells(c(0, 2)), c("0", "2"))
  expect_identical(cells(c(NA, Inf, -Inf)), c("  NA", " Inf", "-Inf"))
  # A column too wide for fixed notation goes scientific
  expect_identical(cells(c(1e-14, 2)), c("1e-14", "  2e0"))

  # Leading zeros are grey; a flagged cell is red, and keeps its width
  local_reproducible_output(crayon = TRUE)
  styled <- format_sigfig(c(0.0017, 12345), sigfig = 2)$styled
  expect_identical(cli::ansi_strip(styled), c("    0.0017", "12345     "))
  expect_match(styled[1], cli::col_grey("0.00"), fixed = TRUE)
  expect_match(styled[2], cli::col_grey("345"), fixed = TRUE)
  tab <- matrix(c(0.33, 0.01), 2, dimnames = list(c("a", "b"), "Ridge bend"))
  out <- capture_output(
    cat_table(tab, digits = 2, flag = matrix(c(TRUE, FALSE), 2))
  )
  expect_match(out, cli::col_red("0.33"), fixed = TRUE)
  expect_identical(
    cli::ansi_strip(strsplit(out, "\n")[[1]]),
    c("   Ridge bend", "a        0.33", "b        0.01")
  )
})

test_that("summary() flags each diagnostic at its documented level", {
  # The levels documented in ?summary.inla_vanilla, those of the fit-time
  # warning: the Newton step at the mode 0.1 SDs, the step still to go at
  # the VB mean 0.1 SDs, the Hessian condition number 1e8, the VB shift 1
  # SD, NMAD 0.1, the unscanned mass 0.05 and tails; and, flagged by
  # summary() alone, the ridge bend 0.25 nats and the
  # mean gap 0.1 SDs. Every diagnostic is first set 2% below its level, where
  # nothing may be flagged, and then 2% above it, where each must be, with
  # the warning's sentence where it has one.
  testthat::local_reproducible_output(width = 200, crayon = FALSE)
  below <- summary(fit_reg)
  below$optim$hess_cond_cor <- 0.98e8
  below$diagnostics$mode_shift_sigma <- c(0.098, 0.098)
  below$diagnostics$vb_shift_sigma <- c(0.98, -0.98)
  below$diagnostics$ridge_bend <- c(0.245, 0.245)
  below$diagnostics$nmad <- c(0.098, 0.098)
  below$diagnostics$unscanned_mass <- c(0.049, 0.049)
  below$diagnostics$mean_gap <- c(0.098, -0.098)
  below$diagnostics$vb_step_sigma <- c(0.098, 0.098)
  below$diagnostics$tails <- c(TRUE, TRUE)
  below$vb$fallback <- FALSE
  below$vb$one_pass <- FALSE
  # Fixed, so the lines do not depend on the optimiser's path
  below$optim$message <- "relative convergence (4)"
  below$optim$iterations <- 9L
  below$vb$iterations <- 3L
  flagged <- function(s) {
    lines <- strsplit(unwrap(capture_output(print(s))), "\n")[[1]]
    grep("^! ", lines, value = TRUE)
  }

  expect_length(flagged(below), 0)
  out <- unwrap(capture_output(print(below)))
  for (line in c(
    "v Mode found in 9 iterations (Newton step 0.098 SD).",
    "v Hessian condition number 9.8e+07, in SD units.",
    "v VB correction settled in 3 iterations: max shift 0.98 SD.",
    "v Skew-normal fits: max NMAD 0.098, unscanned mass 0.049, ridge bend 0.24, mean gap 0.098 SD."
  )) {
    expect_match(out, line, fixed = TRUE)
  }

  above <- below
  above$optim$hess_cond_cor <- 1.02e8
  above$diagnostics$mode_shift_sigma <- c(0.098, 0.102)
  above$diagnostics$vb_shift_sigma <- c(0.98, -1.02)
  above$diagnostics$ridge_bend <- c(0.245, 0.255)
  above$diagnostics$nmad <- c(0.098, 0.102)
  above$diagnostics$unscanned_mass <- c(0.049, 0.051)
  above$diagnostics$mean_gap <- c(0.098, -0.102)
  above$diagnostics$vb_step_sigma <- c(0.098, 0.102)
  above$diagnostics$tails <- c(TRUE, FALSE)
  expect_identical(
    flagged(above),
    c(
      "! Mode search stopped short (\"relative convergence (4)\"): Newton step > 0.1 SD for `slope` (0.10).",
      "! The curvature of the posterior at the mode (the Hessian) is nearly singular (condition number = 1.02e+08), so some parameters may be weakly identified.",
      "! VB correction did not settle in 3 iterations: step > 0.1 SD for `slope` (0.10).",
      "! VB correction in 3 iterations: shift > 1 SD for `slope` (1.02).",
      "! The skew-normal follows the scanned marginal posterior poorly (NMAD > 0.1) for `slope` (0.10): its credible limits may be off.",
      "! The fitted marginal puts more than 0.05 of its mass beyond the scanned window (4 SD either side of the mode) for `slope` (0.05); its credible limits rely on extrapolation.",
      "! Heavy tails for `slope`: the density is still over 5% of its peak 4 SD either side of the mode, where the scan ends, so the tails beyond rest on the extrapolation of the skew-normal.",
      "! Ridge bend > 0.25 for `slope` (0.26): the marginal SD may be >10% too small.",
      "! Mean gap > 0.1 SD for `slope` (0.10): the posterior is far from Gaussian there, and either mean may be off."
    )
  )

  # Every flagged parameter is listed, worst first, unlike the warning,
  # which shows at most three
  both <- below
  both$diagnostics$nmad <- c(0.12, 0.25)
  both$diagnostics$vb_shift_sigma <- c(-1.5, 1.2)
  expect_identical(
    flagged(both),
    c(
      "! VB correction in 3 iterations: shift > 1 SD for `intercept` (1.50), `slope` (1.20).",
      "! The skew-normal follows the scanned marginal posterior poorly (NMAD > 0.1) for `slope` (0.25), `intercept` (0.12): its credible limits may be off."
    )
  )

  # The VB step alone, after the fallback: its own line, which names the
  # fallback, and no line saying the correction settled
  unsettled <- below
  unsettled$vb$fallback <- TRUE
  unsettled$diagnostics$vb_step_sigma <- c(0.098, 0.3)
  expect_identical(
    flagged(unsettled),
    "! VB correction did not settle in 3 iterations (via the fallback optimiser): step > 0.1 SD for `slope` (0.30)."
  )
  expect_no_match(
    unwrap(capture_output(print(unsettled))),
    "VB correction settled"
  )

  # The fallback optimiser is reported but not flagged, as in INLAvaan
  fallback <- below
  fallback$vb$fallback <- TRUE
  expect_length(flagged(fallback), 0)
  expect_match(
    unwrap(capture_output(print(fallback))),
    "v VB correction settled in 3 iterations (via the fallback optimiser): max shift 0.98 SD.",
    fixed = TRUE
  )

  # A value that is not finite is flagged, not an error
  for (col in c("mode_shift_sigma", "vb_step_sigma", "nmad", "ridge_bend")) {
    odd <- below
    odd$diagnostics[[col]][1] <- NaN
    expect_length(flagged(odd), 1)
  }
  odd <- below
  odd$optim$hess_cond_cor <- Inf
  expect_identical(
    flagged(odd),
    "! The curvature of the posterior at the mode (the Hessian) is nearly singular (condition number = Inf), so some parameters may be weakly identified."
  )
})

test_that("a heavy-tailed posterior is flagged in summary()", {
  # A Cauchy posterior: 4 Laplace SDs out (2.8 scale units) the density is
  # still 11% of its peak, and no skew-normal fits it. Observed: tails FALSE
  # and NMAD 0.18.
  fit <- inla_vanilla(
    function(theta) -log1p((theta[[1]] - 1)^2),
    c(x = 0.5),
    silent = TRUE
  )
  d <- summary(fit)$diagnostics
  expect_false(d$tails)
  expect_gt(d$nmad, 0.1)
  out <- capture_output(print(summary(fit)))
  expect_match(out, "Heavy tails for `x`")
  expect_match(
    out,
    "follows the scanned marginal posterior poorly (NMAD > 0.1)",
    fixed = TRUE
  )
})

# (f) plot() -----------------------------------------------------------------

test_that("plot() draws the requested parameters and returns the fit", {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)

  expect_no_error(res <- withVisible(plot(fit_reg)))
  expect_false(res$visible)
  expect_identical(res$value, fit_reg)
  res <- withVisible(plot(fit_reg, pars = 1, laplace = FALSE))
  expect_false(res$visible)
  expect_identical(res$value, fit_reg)

  # Each panel is titled by its parameter, and the legend names both curves
  strs <- plot_strings(record_plot(plot(fit_reg)))
  expect_true(all(c("intercept", "slope", "Skew-normal", "Laplace") %in% strs))
  for (pars in list("slope", 2)) {
    strs <- plot_strings(record_plot(plot(fit_reg, pars = pars)))
    expect_true("slope" %in% strs)
    expect_false("intercept" %in% strs)
  }
  strs <- plot_strings(record_plot(plot(fit_reg, pars = c(2, 1))))
  expect_true(all(c("intercept", "slope") %in% strs))
  strs <- plot_strings(record_plot(plot(fit_reg, laplace = FALSE)))
  expect_false(any(c("Skew-normal", "Laplace") %in% strs))

  # More parameters than fit on one row
  fit5 <- inla_vanilla(lp_gauss, c(0.1, 0.2, 0.3, 0.4, 0.5), silent = TRUE)
  strs <- plot_strings(record_plot(plot(fit5)))
  expect_true(all(paste0("theta[", 1:5, "]") %in% strs))
  strs <- plot_strings(record_plot(plot(
    fit5,
    pars = c("theta[2]", "theta[5]")
  )))
  expect_identical(
    intersect(paste0("theta[", 1:5, "]"), strs),
    c("theta[2]", "theta[5]")
  )
})

test_that("plot() draws the fitted skew-normal and Laplace densities", {
  # The filled curve of the `slope` panel is the skew-normal density of
  # fit$sn["slope", ] (written out here), the dashed curve the Gaussian
  # N(mode, cov), and the vertical line marks the skew-normal mean.
  calls <- record_plot(plot(fit_reg, pars = "slope"))
  names <- vapply(calls, `[[`, "", "name")
  sn <- fit_reg$sn["slope", ]

  poly <- calls[[which(names == "C_polygon")]]$args
  n <- length(poly[[1]]) / 2
  x <- poly[[1]][seq_len(n)]
  expect_equal(
    poly[[2]][seq_len(n)],
    sn_density(x, sn[["xi"]], sn[["omega"]], sn[["alpha"]]),
    tolerance = 1e-10
  )
  # The range covers the Laplace and skew-normal 0.05% and 99.95% points
  cdf <- function(q) {
    integrate(
      function(t) sn_density(t, sn[["xi"]], sn[["omega"]], sn[["alpha"]]),
      -Inf,
      q,
      rel.tol = 1e-10
    )$value
  }
  expect_lte(cdf(min(x)), 0.0005 + 1e-8)
  expect_gte(cdf(max(x)), 0.9995 - 1e-8)
  lap_sd <- sqrt(fit_reg$cov["slope", "slope"])
  expect_lte(min(x), qnorm(0.0005, fit_reg$mode[["slope"]], lap_sd) + 1e-8)
  expect_gte(max(x), qnorm(0.9995, fit_reg$mode[["slope"]], lap_sd) - 1e-8)

  # The lines over the same grid: the solid skew-normal curve and the
  # dashed Laplace curve. In the display list, a line's arguments are its
  # coordinates, type, pch and line type.
  lines <- Filter(
    function(a) identical(a[[2]], "l"),
    lapply(calls[names == "C_plotXY"], `[[`, "args")
  )
  solid <- Filter(function(a) identical(a[[4]], "solid"), lines)
  dashed <- Filter(function(a) !identical(a[[4]], "solid"), lines)
  expect_length(solid, 1)
  expect_length(dashed, 1)
  expect_identical(solid[[1]][[1]]$x, x)
  expect_identical(dashed[[1]][[1]]$x, x)
  expect_equal(
    solid[[1]][[1]]$y,
    sn_density(x, sn[["xi"]], sn[["omega"]], sn[["alpha"]]),
    tolerance = 1e-10
  )
  expect_equal(
    dashed[[1]][[1]]$y,
    dnorm(x, fit_reg$mode[["slope"]], lap_sd),
    tolerance = 1e-10
  )

  # The mean line, from 0 up to the curve
  seg <- unname(unlist(calls[[which(names == "C_segments")[1]]]$args[1:4]))
  mean_sn <- fit_reg$summary["slope", "Mean"]
  expect_equal(
    seg,
    c(
      mean_sn,
      0,
      mean_sn,
      sn_density(mean_sn, sn[["xi"]], sn[["omega"]], sn[["alpha"]])
    ),
    tolerance = 1e-10
  )
})

test_that("plot() rejects parameters that are not in the fit", {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)

  expect_error(
    plot(fit_reg, pars = "sigma"),
    "Unknown parameter: \"sigma\"",
    class = "inlavanilla_error"
  )
  expect_error(
    plot(fit_reg, pars = c("sigma", "slope", "tau")),
    "Unknown parameters: \"sigma\" and \"tau\"",
    class = "inlavanilla_error"
  )
  for (bad in list(0, c(1, 3), -1, TRUE)) {
    expect_error(
      plot(fit_reg, pars = bad),
      "`pars` must name or index parameters of the fit",
      class = "inlavanilla_error"
    )
  }
  expect_snapshot(error = TRUE, plot(fit_reg, pars = c("sigma", "tau")))
})

test_that("plot() rejects a missing or empty selection of parameters", {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)

  # These once failed with base R errors: c(1, NA) inside the check, with
  # "missing value where TRUE/FALSE needed", and an empty selection in par(),
  # with "invalid value specified for graphical parameter "mfrow"".
  for (bad in list(c(1, NA), NA_real_, integer(0), character(0))) {
    expect_package_error(plot(fit_reg, pars = bad), "`pars`")
  }
})

test_that("plot() checks laplace as inla_vanilla() checks its flags", {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)

  # Observed: base R errors from `if (laplace)`, "missing value where
  # TRUE/FALSE needed" for NA and "argument is not interpretable as logical"
  # for "no", after the device has been set up.
  for (bad in list(NA, "no")) {
    expect_package_error(plot(fit_reg, laplace = bad), "`laplace`")
  }
})

test_that("plot() restores the graphical parameters", {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)

  before <- graphics::par(no.readonly = TRUE)
  keep <- setdiff(names(before), par_set_by_any_plot)
  plot(fit_reg)
  expect_identical(graphics::par(no.readonly = TRUE)[keep], before[keep])
  plot(fit_reg, pars = 2, laplace = FALSE)
  expect_identical(graphics::par(no.readonly = TRUE)[keep], before[keep])
  expect_error(plot(fit_reg, pars = "sigma"))
  expect_identical(graphics::par(no.readonly = TRUE)[keep], before[keep])
  for (type in c("sn_fit", "sn_fit_log")) {
    plot(fit_reg, type = type)
    expect_identical(graphics::par(no.readonly = TRUE)[keep], before[keep])
  }
})

test_that("plot() restores graphical parameters the caller has changed", {
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)

  # Setting `mfrow` resets `cex`, and so does restoring the old `mfrow`; plot()
  # once left `cex` at 1 here instead of the caller's 0.8.
  graphics::par(mar = c(1, 2, 3, 4), las = 2, cex = 0.8, mgp = c(3, 1, 0))
  before <- graphics::par(no.readonly = TRUE)
  keep <- setdiff(names(before), par_set_by_any_plot)
  plot(fit_reg)
  after <- graphics::par(no.readonly = TRUE)
  expect_identical(after[keep], before[keep])

  # The caller's own layout of panels, which plot() replaces while it draws
  graphics::par(mfrow = c(2, 2), cex = 0.7)
  before <- graphics::par(no.readonly = TRUE)
  plot(fit_reg, pars = 1)
  expect_identical(graphics::par(no.readonly = TRUE)[keep], before[keep])
})

test_that("plot() passes axis labels, titles and other arguments to each panel", {
  strs <- plot_strings(
    record_plot(plot(fit_reg, xlab = "log scale", main = "Rate", col.axis = 2))
  )
  expect_true(all(c("log scale", "Rate") %in% strs))
  # main replaces the default title, the parameter name
  expect_false(any(c("intercept", "slope") %in% strs))
  expect_no_error(record_plot(plot(fit_reg, pars = 1, ylab = "density")))
})

test_that("plot(type = \"sn_fit\") draws each skew-normal fit against its scan", {
  # INLAvaan's sn_fit plot: on the scan coordinate, the raw and the
  # corrected scan, each scaled to a peak of 1, and the fitted skew-normal
  # at the height it was fitted at, from the scans kept in the fit
  calls <- record_plot(
    res <- withVisible(plot(fit_reg, pars = "slope", type = "sn_fit"))
  )
  expect_false(res$visible)
  expect_identical(res$value, fit_reg)
  strs <- plot_strings(calls)
  expect_true(all(c("slope", "Raw", "Corrected", "Skew-normal fit") %in% strs))
  expect_false("intercept" %in% strs)
  curves <- function(calls) {
    names <- vapply(calls, `[[`, "", "name")
    lines <- lapply(calls[names == "C_plotXY"], `[[`, "args")
    lapply(Filter(function(a) identical(a[[2]], "l"), lines), `[[`, 1)
  }
  lines <- curves(calls)
  expect_length(lines, 3)
  z <- fit_reg$scan$z
  raw <- fit_reg$scan$logpost[, "slope"]
  y <- raw + fit_reg$diagnostics$marginals$gamma1[2] * z
  expect_identical(lines[[1]]$x, z)
  expect_equal(lines[[1]]$y, unname(exp(raw - max(raw))))
  expect_equal(lines[[2]]$y, unname(exp(y - max(y))))
  # The fit, drawn on 201 points, of which every tenth is a scan point: the
  # largest gap there is the NMAD of the fit
  expect_length(lines[[3]]$x, 201)
  at_z <- seq(1, 201, by = 10)
  expect_equal(lines[[3]]$x[at_z], z)
  expect_equal(
    max(abs(exp(y - max(y)) - lines[[3]]$y[at_z])),
    fit_reg$diagnostics$marginals$nmad[2],
    tolerance = 1e-8
  )

  # The same in base-10 logs
  lines <- curves(record_plot(plot(fit_reg, pars = 2, type = "sn_fit_log")))
  expect_equal(lines[[2]]$y, unname(log10(exp(y - max(y)))))

  # A scan that leaves the support: logpost is -Inf at its lowest points,
  # which are left out of both plots rather than drawn at zero height
  lp <- function(theta) {
    a <- theta[["a"]]
    if (a < -1.5) {
      return(-Inf)
    }
    dnorm(a, 1, 1, log = TRUE) +
      dnorm(theta[["b"]], 0.5 * a, sqrt(0.75), log = TRUE)
  }
  fit_cut <- inla_vanilla(lp, c(a = 0.3, b = -0.2), silent = TRUE)
  raw <- fit_cut$scan$logpost[, "a"]
  expect_gt(sum(!is.finite(raw)), 0)
  for (type in c("sn_fit", "sn_fit_log")) {
    lines <- curves(record_plot(plot(fit_cut, pars = "a", type = type)))
    for (k in 1:2) {
      expect_identical(lines[[k]]$x, fit_cut$scan$z[is.finite(raw)])
      expect_true(all(is.finite(lines[[k]]$y)), label = paste(type, k))
    }
  }

  # Both parameters, and the type checked as inla_vanilla() checks its
  # choices
  strs <- plot_strings(record_plot(plot(fit_reg, type = "sn_fit")))
  expect_true(all(c("intercept", "slope") %in% strs))
  expect_error(
    plot(fit_reg, type = "density"),
    "`type` must be one of \"marg_pdf\", \"sn_fit\", or \"sn_fit_log\"",
    class = "inlavanilla_error"
  )
})

test_that("unscanned_mass is the fitted mass outside the scanned window", {
  # The fitted skew-normal integrated outside mode +- 4 Laplace SDs, with the
  # density written out independently of the package
  d <- fit_reg$diagnostics$marginals
  sds <- sqrt(diag(fit_reg$cov))
  for (j in 1:2) {
    f <- function(x) {
      sn_density(
        x,
        fit_reg$sn[j, "xi"],
        fit_reg$sn[j, "omega"],
        fit_reg$sn[j, "alpha"]
      )
    }
    lo <- fit_reg$mode[[j]] - 4 * sds[[j]]
    hi <- fit_reg$mode[[j]] + 4 * sds[[j]]
    ref <- integrate(f, -Inf, lo, rel.tol = 1e-10)$value +
      integrate(f, hi, Inf, rel.tol = 1e-10)$value
    expect_equal(d$unscanned_mass[j], ref, tolerance = 1e-6)
  }
  expect_true(all(d$unscanned_mass > 0 & d$unscanned_mass < 0.05))

  # A Gaussian posterior: the fit is Gaussian, so the mass is 2 pnorm(-4)
  lp <- function(theta) sum(dnorm(theta, c(1, -2), c(0.5, 3), log = TRUE))
  fit <- inla_vanilla(lp, c(a = 0, b = 0), silent = TRUE)
  expect_equal(
    fit$diagnostics$marginals$unscanned_mass,
    rep(2 * pnorm(-4), 2),
    tolerance = 1e-3
  )

  # Shown in the table, and not flagged
  out <- capture_output(print(summary(fit_reg)))
  expect_match(out, "Unscanned")
  expect_no_match(out, "beyond the scanned window")
})

test_that("a gradient wrong by a factor is caught when init is at the mode", {
  # At the mode both gradients are near zero, so the check at init alone
  # passes a gradient that forgot a factor of 1 / sigma^2; the second check,
  # one curvature scale away, catches it.
  set.seed(1)
  n <- 5000
  x <- rnorm(n)
  y <- 1 + 2 * x + rnorm(n, 0, 2)
  X <- cbind(1, x)
  lp <- function(b) {
    sum(dnorm(y, drop(X %*% b), 2, log = TRUE)) +
      sum(dnorm(b, 0, 10, log = TRUE))
  }
  gr_ok <- function(b) drop(crossprod(X, y - X %*% b)) / 4 - b / 100
  gr_bad <- function(b) 4 * gr_ok(b)
  init <- stats::setNames(coef(lm(y ~ x)), c("a", "b"))
  fit <- inla_vanilla(lp, init, grad = gr_bad, silent = TRUE)
  expect_match(
    fit$warnings,
    "does not match `logpost`",
    all = FALSE
  )
  fit <- inla_vanilla(lp, init, grad = gr_ok, silent = TRUE)
  expect_identical(fit$warnings, character())
})

test_that("silent = TRUE copes with conditions that have no muffle restart", {
  # signalCondition() sets up no muffle restart. The handlers once called
  # invokeRestart(), which made such a condition an error that stopped the
  # fit. No handler can muffle it, so it carries on to testthat's, which
  # leaves warnings alone under a negative `warn`; at top level, where
  # nothing handles it, nothing prints.
  lp <- function(theta) {
    signalCondition(simpleMessage("note\n"))
    signalCondition(simpleWarning("bare warning"))
    -0.5 * sum(theta^2)
  }
  old <- options(warn = -1)
  on.exit(options(old), add = TRUE)
  fit <- inla_vanilla(lp, c(a = 0.3), silent = TRUE)
  options(old)
  expect_s3_class(fit, "inla_vanilla")
  expect_identical(fit$warnings, "bare warning")
})
