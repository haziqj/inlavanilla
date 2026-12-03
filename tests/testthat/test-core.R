# vanilla_core(), the stages of a fit that inla_vanilla() and INLAvaan both
# run: the plain list it returns, what it prints and raises, and the hooks that
# only INLAvaan passes (hess_mode and gaussian_marginals).

## ----- A logistic regression with every derivative --------------------------

set.seed(11)
core_n <- 60
core_X <- cbind(1, rnorm(core_n), rnorm(core_n))
core_y <- rbinom(core_n, 1, plogis(core_X %*% c(-0.5, 1, -0.7)))
lp_core <- function(theta) {
  eta <- drop(core_X %*% theta)
  sum(core_y * eta - log1p(exp(eta))) + sum(dnorm(theta, 0, 2, log = TRUE))
}
gr_core <- function(theta) {
  p <- plogis(drop(core_X %*% theta))
  drop(crossprod(core_X, core_y - p)) - theta / 4
}
he_core <- function(theta) {
  p <- plogis(drop(core_X %*% theta))
  -crossprod(core_X, core_X * (p * (1 - p))) - diag(3) / 4
}
init_core <- c(b0 = 0, b1 = 0, b2 = 0)

core_fit <- function(...) {
  vanilla_core(lp_core, gr_core, init_core, ..., silent = TRUE)
}

## ----- The returned list ----------------------------------------------------

test_that("vanilla_core() returns a plain list, the fit of inla_vanilla()", {
  core <- core_fit()
  expect_null(attr(core, "class"))
  expect_true(all(
    c(
      "mode",
      "mean_vb",
      "cov",
      "sn",
      "logml",
      "logml_laplace",
      "lp_max",
      "opt",
      "restart",
      "diagnostics",
      "scan",
      "timing",
      "counts"
    ) %in%
      names(core)
  ))
  m <- length(init_core)
  expect_identical(names(core$mode), names(init_core))
  expect_identical(names(core$mean_vb), names(init_core))
  expect_identical(dim(core$cov), c(m, m))
  expect_identical(
    colnames(core$sn),
    c(
      "xi",
      "omega",
      "alpha",
      "gamma1",
      "nmad",
      "tails",
      "ridge_bend",
      "logC",
      "unscanned_mass"
    )
  )
  expect_identical(rownames(core$sn), names(init_core))
  expect_identical(names(core$diagnostics), c("optim", "vb", "marginals"))
  expect_identical(
    names(core$timing),
    c("init", "laplace", "vb", "marginals", "diagnostics", "total")
  )
  expect_identical(names(core$counts), c("logpost", "grad", "hess"))
  expect_equal(core$lp_max, lp_core(core$mode))
  expect_identical(core$opt$par, unname(core$mode))

  fit <- inla_vanilla(lp_core, init_core, gr_core, silent = TRUE)
  expect_identical(fit$sn, core$sn[, c("xi", "omega", "alpha")])
  expect_identical(fit$mode, core$mode)
  expect_identical(fit$cov, core$cov)
  expect_identical(fit$mean_vb, core$mean_vb)
  expect_identical(fit$logml, core$logml)
  expect_identical(fit$diagnostics, core$diagnostics)
  expect_identical(fit$counts, core$counts)
})

test_that("vanilla_core() prints nothing when silent, and lets warnings through", {
  expect_silent(core_fit())
  # A wrong gradient: the core warns about it, does not record or muffle the
  # warning, and leaves the diagnostics warning to its caller
  gr_wrong <- function(theta) c(1, 2, 1) * gr_core(theta)
  w <- character()
  core <- withCallingHandlers(
    vanilla_core(lp_core, gr_wrong, init_core, silent = TRUE),
    warning = function(cond) {
      w <<- c(w, class(cond)[1])
      invokeRestart("muffleWarning")
    }
  )
  expect_true("inlavanilla_warning" %in% w)
  expect_false("inlavanilla_diagnostics_warning" %in% w)
  expect_gt(max(core$diagnostics$marginals$grad_gap), 0.1)
  # The problems it would raise are left to diagnostic_problems()
  dg <- diagnostics_internal(
    core$diagnostics$optim,
    core$diagnostics$vb,
    core$diagnostics$marginals
  )
  expect_true(check_flags(dg, gaussian = FALSE)[["grad_gap"]])
})

test_that("vanilla_core() checks its own arguments", {
  expect_error(
    vanilla_core(lp_core, gr_core, c(0, 0, 0), silent = TRUE),
    "`init` must be a named numeric vector",
    class = "inlavanilla_error"
  )
  expect_error(
    vanilla_core(lp_core, NULL, init_core, hess_mode = he_core),
    "`hess_mode` needs `gr`",
    class = "inlavanilla_error"
  )
  expect_error(
    core_fit(vb_correction = "off"),
    "`vb_correction` must be one of",
    class = "inlavanilla_error"
  )
})

## ----- hess_mode -------------------------------------------------------------

test_that("hess_mode gives the Hessian at the mode, and nothing else", {
  ref <- core_fit()
  core <- core_fit(hess_mode = he_core)
  # nlminb() never sees it, so the mode search is the same
  expect_identical(core$mode, ref$mode)
  expect_identical(core$opt$iterations, ref$opt$iterations)
  # The covariance is its inverse at the mode, which the differences of the
  # gradient approach
  expect_equal(
    unname(core$cov),
    solve(-he_core(core$mode)),
    tolerance = 1e-10
  )
  expect_equal(core$cov, ref$cov, tolerance = 1e-6)
  expect_lt(max(abs(core$sn[, 1:3] - ref$sn[, 1:3])), 1e-5)
  # One call, at the mode: not in the VB correction or the scans, whatever
  # the scan
  expect_identical(core$counts[["hess"]], 1L)
  exact <- core_fit(hess_mode = he_core, marginal_scan = "exact")
  expect_identical(exact$counts[["hess"]], 1L)
  # It saves the 2m gradient calls of the differences at the mode, less the 4
  # of its check against the gradient, and the gradient and its diagonal are
  # still compared with logpost there (a correct one reads about 0.003)
  expect_identical(
    ref$counts[["grad"]] - core$counts[["grad"]],
    2L * length(init_core) - 4L
  )
  expect_true(all(is.finite(core$diagnostics$marginals$grad_gap)))
  expect_lt(max(core$diagnostics$marginals$grad_gap), 0.02)
})

test_that("a wrong hess_mode is caught at the mode", {
  he_wrong <- function(theta) {
    H <- he_core(theta)
    H[1, 2] <- H[2, 1] <- 0
    H
  }
  expect_warning(
    core_fit(hess_mode = he_wrong),
    "The Hessian at the mode does not look like the Hessian of the",
    class = "inlavanilla_warning"
  )
  he_asym <- function(theta) {
    H <- he_core(theta)
    H[lower.tri(H)] <- 0
    H
  }
  w <- character()
  withCallingHandlers(
    core_fit(hess_mode = he_asym),
    warning = function(cond) {
      w <<- c(w, cli::ansi_strip(conditionMessage(cond)))
      invokeRestart("muffleWarning")
    }
  )
  expect_match(w, "not symmetric at the mode", all = FALSE)
})

test_that("a hess_mode of the wrong shape is an error that names it", {
  for (bad in list(
    function(theta) he_core(theta)[1:2, 1:2],
    function(theta) diag(he_core(theta)),
    function(theta) "a"
  )) {
    expect_error(
      core_fit(hess_mode = bad),
      "`hess_mode` must return a numeric 3 x 3 matrix",
      class = "inlavanilla_error"
    )
  }
})

test_that("the VB budget leaves out the calls that check grad against hess", {
  ctrl <- check_control(list())
  fns <- wrap_fns(lp_core, gr_core, he_core, init_core)
  lap <- laplace_fit(fns$lp, fns$gr, init_core, ctrl, he = fns$he)
  # With a supplied Hessian the step search runs only for grad_gap, and its
  # calls are not part of the mode and Hessian stage
  expect_gt(lap$gap_calls, 0L)
  expect_identical(lap$gap_calls, lap$hessian$step_calls)
  # With differences it sets their steps, so it counts
  fns <- wrap_fns(lp_core, gr_core, NULL, init_core)
  lap <- laplace_fit(fns$lp, fns$gr, init_core, ctrl)
  expect_identical(lap$gap_calls, 0L)
})

test_that("a Hessian from hess_mode counts in the VB budget as the differences", {
  ctrl <- check_control(list())
  m <- length(init_core)
  # The mode and Hessian stage, and its VB budget as vanilla_core() takes it
  stage <- function(hess = NULL, hess_mode = NULL) {
    fns <- wrap_fns(lp_core, gr_core, hess, init_core, hess_mode_x = hess_mode)
    lap <- laplace_fit(
      fns$lp,
      fns$gr,
      init_core,
      ctrl,
      he = fns$he,
      he_mode = fns$he_mode
    )
    st <- fns$state
    list(
      lap = lap,
      fns = fns,
      budget = st$n_lp + st$n_gr + st$n_he - lap$gap_calls + lap$budget_extra
    )
  }
  diffs <- stage()
  at_mode <- stage(hess_mode = he_core)
  expect_identical(diffs$lap$budget_extra, 0L)
  # The 2m gradient calls of the differences and their step search from the
  # default start, less the call of hess_mode and the 4 gradient calls of its
  # check. The budget is then the same as with the differences.
  lap <- at_mode$lap
  expect_identical(lap$hessian$check_calls, 4L)
  expect_identical(
    lap$budget_extra,
    2L * m + step_search_calls(diag(-he_core(lap$mode)), lap$mode) - 1L - 4L
  )
  expect_identical(at_mode$budget, diffs$budget)
  # A Hessian that nlminb() uses too counts as its calls, and a Hessian from
  # hess_mode beside it replaces a call of it, not the differences
  with_hess <- stage(hess = he_core)
  both <- stage(hess = he_core, hess_mode = he_core)
  expect_identical(with_hess$lap$budget_extra, 0L)
  expect_identical(both$lap$budget_extra, 0L)
  expect_identical(both$budget, with_hess$budget)
  # Without a positive diagonal the step search runs from its default start and
  # counts as made, and the check does not run, as the Hessian is not positive
  # definite.
  he_neg <- function(theta) {
    H <- he_core(theta)
    H[1, 1] <- -H[1, 1]
    H
  }
  fns <- at_mode$fns
  neg <- laplace_at(
    fns$lp,
    fns$gr,
    lap$mode,
    lap$lp_max,
    names(init_core),
    he = he_neg,
    by = "hess_mode"
  )
  expect_null(neg$R)
  expect_identical(neg$hessian$gap_calls, 0L)
  expect_identical(neg$hessian$budget_extra, 2L * m - 1L)
})

test_that("with a supplied Hessian the step search starts from its diagonal", {
  ctrl <- check_control(list())
  fns <- wrap_fns(lp_core, gr_core, he_core, init_core)
  lap_g <- laplace_fit(fns$lp, fns$gr, init_core, ctrl)
  at <- function(he) {
    laplace_at(
      fns$lp,
      fns$gr,
      lap_g$mode,
      lap_g$lp_max,
      names(init_core),
      he = he
    )
  }
  # A right diagonal ends the search at the first try, 2 calls per parameter,
  # where the default start takes more (8 here), and grad_gap reads the same
  # to within the error of the differences (about 0.001 on this model)
  lap_h <- at(fns$he)
  m <- length(init_core)
  expect_identical(lap_h$hessian$step_calls, 2L * m)
  expect_gt(attr(fd_scales(fns$lp, lap_g$mode, lap_g$lp_max), "calls"), 2L * m)
  expect_true(all(lap_h$grad_gap < 0.01))
  expect_lt(max(abs(lap_h$grad_gap - lap_g$grad_gap)), 0.005)
  # A diagonal 1e4 times too large in b2 starts that search 100 times too
  # close, so it searches on from there, and grad_gap flags the curvature
  d <- c(1, 1, 100)
  lap_far <- at(function(theta) d * t(d * he_core(theta)))
  expect_gt(lap_far$hessian$step_calls, 2L * m)
  expect_true(all(lap_far$grad_gap[1:2] < 0.01))
  expect_gt(lap_far$grad_gap[[3]], 0.1)
})

test_that("step_search_calls() counts the default step search with no call", {
  # A Gaussian with SDs from 1e-6 to 1e4, centred near and far from zero, where
  # the drop is exactly quadratic. The search steps down from a start too far
  # out (a), ends at once (b, c), and steps up from a start too close (d, e).
  mu <- c(a = 0, b = 50, c = -3e3, d = 2e-5, e = 7)
  sds <- c(1e-6, 1e-2, 1, 1e2, 1e4)
  lp <- function(x) -0.5 * sum(((x - mu) / sds)^2)
  per <- vapply(
    seq_along(mu),
    function(i) step_search_calls(1 / sds[[i]]^2, mu[[i]]),
    0L
  )
  expect_identical(per, c(6L, 2L, 2L, 12L, 14L))
  expect_identical(sum(per), attr(fd_scales(lp, mu, lp(mu)), "calls"))
  # The logistic regression at its mode, from the diagonal of its Hessian
  ctrl <- check_control(list())
  fns <- wrap_fns(lp_core, gr_core, NULL, init_core)
  lap <- laplace_fit(fns$lp, fns$gr, init_core, ctrl)
  expect_identical(
    step_search_calls(diag(-he_core(lap$mode)), lap$mode),
    attr(fd_scales(lp_core, lap$mode, lap$lp_max), "calls")
  )
})

test_that("verbose output says where the Hessian at the mode came from", {
  msgs <- cli::ansi_strip(capture_messages(
    vanilla_core(
      lp_core,
      gr_core,
      init_core,
      hess_mode = he_core,
      verbose = TRUE
    )
  ))
  text <- paste(msgs, collapse = "")
  expect_match(text, "Hessian at the mode from hess_mode, checked there")
  expect_match(text, "Hessian from hess_mode: 1 call")
})

## ----- gaussian_marginals ----------------------------------------------------

# A normal mean and log SD, and a third parameter c that is Gaussian and
# independent of them, like a saturated intercept with a flat prior.
set.seed(12)
gm_y <- rnorm(25, 3, 1.5)
lp_gm <- function(theta) {
  sigma <- exp(theta[["ls"]])
  sum(dnorm(gm_y, theta[["mu"]], sigma, log = TRUE)) +
    dnorm(theta[["mu"]], 0, 10, log = TRUE) +
    dnorm(theta[["ls"]], 0, 2, log = TRUE) +
    dnorm(theta[["c"]], 1, 0.3, log = TRUE)
}
gr_gm <- function(theta) {
  mu <- theta[["mu"]]
  ls <- theta[["ls"]]
  r <- gm_y - mu
  s2 <- exp(2 * ls)
  c(
    sum(r) / s2 - mu / 100,
    -length(gm_y) + sum(r^2) / s2 - ls / 4,
    -(theta[["c"]] - 1) / 0.09
  )
}
init_gm <- c(mu = 0, ls = 0, c = 0)

# A normal mean and log SD with an informative prior on the mean, 3.3 prior
# SDs from the sample mean. Given the SD the mean is exactly Gaussian, but its
# conditional mean, a weighted mean of the sample mean and the prior mean,
# moves with the SD. So the mean is coupled to the log SD, and its posterior
# mean is not at the mode.
set.seed(21)
cp_y <- rnorm(20, 3, 2)
lp_cp <- function(theta) {
  sum(dnorm(cp_y, theta[["mu"]], exp(theta[["ls"]]), log = TRUE)) +
    dnorm(theta[["mu"]], 0, 1, log = TRUE) +
    dnorm(theta[["ls"]], 0, 1, log = TRUE)
}
gr_cp <- function(theta) {
  mu <- theta[["mu"]]
  r <- cp_y - mu
  s2 <- exp(2 * theta[["ls"]])
  c(sum(r) / s2 - mu, -length(cp_y) + sum(r^2) / s2 - theta[["ls"]])
}
init_cp <- c(mu = 1, ls = 1)

# The posterior mean of mu and the log marginal likelihood of that model, by
# the rectangle rule on a 201 x 201 grid over a box that holds all the mass
# (the density on its edge is 1e-13 of the peak). Grids of 401, 801 and 1601
# points a side, and a box twice as wide, give the same two numbers to ten
# decimals: 2.5254643588 and -51.5308584481. The posterior SD of mu comes
# from the same grid.
cp_truth <- function(
  lp = lp_cp,
  mu = seq(-4, 9, length.out = 201),
  ls = seq(-2, 4, length.out = 201)
) {
  v <- outer(mu, ls, Vectorize(function(a, b) lp(c(mu = a, ls = b))))
  w <- exp(v - max(v))
  mean_mu <- sum(mu * rowSums(w)) / sum(w)
  list(
    mean_mu = mean_mu,
    sd_mu = sqrt(sum((mu - mean_mu)^2 * rowSums(w)) / sum(w)),
    logml = max(v) + log(sum(w) * (mu[2] - mu[1]) * (ls[2] - ls[1]))
  )
}

# The same model with 12 observations and the prior 5.9 prior SDs from the
# sample mean. The posterior is far from Gaussian there: the correlation of
# the mean and the log SD is -0.87, and the VB correction is itself off.
set.seed(12056)
far_y <- rnorm(12, 5, 2)
lp_far <- function(theta) {
  sum(dnorm(far_y, theta[["mu"]], exp(theta[["ls"]]), log = TRUE)) +
    dnorm(theta[["mu"]], 0, 1, log = TRUE) +
    dnorm(theta[["ls"]], 0, 1, log = TRUE)
}
gr_far <- function(theta) {
  mu <- theta[["mu"]]
  r <- far_y - mu
  s2 <- exp(2 * theta[["ls"]])
  c(sum(r) / s2 - mu, -length(far_y) + sum(r^2) / s2 - theta[["ls"]])
}

# The log of a gamma variable with shape 0.15, eta, whose one step fails its
# check (test-vb-onestep.R), and a parameter c that is N(0.8 eta, 0.5^2) given
# eta: exactly Gaussian along its axis, and coupled to a skewed parameter.
lp_br <- function(theta) {
  eta <- theta[["eta"]]
  0.15 * eta - exp(eta) + dnorm(theta[["c"]], 0.8 * eta, 0.5, log = TRUE)
}
gr_br <- function(theta) {
  eta <- theta[["eta"]]
  r <- (theta[["c"]] - 0.8 * eta) / 0.25
  c(0.15 - exp(eta) + 0.8 * r, -r)
}
init_br <- c(eta = log(0.15) + 0.1, c = 0.8 * log(0.15))

# A fit without the warning of a flagged one step
gm_fit <- function(...) {
  withCallingHandlers(
    vanilla_core(..., silent = TRUE),
    inlavanilla_vb_check_warning = function(cond) {
      invokeRestart("muffleWarning")
    }
  )
}

# A fit with the hook against the same fit without it. The VB stage does not
# read the hook, so the mode, the covariance, the VB mean, the log marginal
# likelihood and the diagnostics of the mode and of VB are the same to the
# last bit, and so are the marginals of the parameters that are scanned. The
# parameters in `hooked` have the Gaussian marginal at their VB mean, and NA
# where a scan would have given a value.
expect_same_but_unscanned <- function(core, ref, hooked) {
  for (field in c("mode", "cov", "mean_vb", "logml", "logml_laplace")) {
    expect_identical(core[[field]], ref[[field]], info = field)
  }
  expect_identical(core$diagnostics$optim, ref$diagnostics$optim)
  expect_identical(core$diagnostics$vb, ref$diagnostics$vb)
  dm <- core$diagnostics$marginals
  vb_cols <- c("kld", "vb_shift", "vb_shift_sigma", "vb_step_sigma")
  expect_identical(dm[vb_cols], ref$diagnostics$marginals[vb_cols])
  scanned <- setdiff(names(core$mode), hooked)
  expect_identical(core$sn[scanned, ], ref$sn[scanned, ])
  expect_identical(dm[scanned, ], ref$diagnostics$marginals[scanned, ])
  expect_identical(core$scan$logpost[, scanned], ref$scan$logpost[, scanned])
  sds <- sqrt(diag(core$cov))
  for (j in hooked) {
    expect_identical(
      core$sn[j, c("xi", "omega", "alpha")],
      c(xi = core$mean_vb[[j]], omega = sds[[j]], alpha = 0)
    )
  }
  scan_cols <- c("gamma1", "nmad", "tails", "ridge_bend", "logC")
  expect_true(all(is.na(core$sn[hooked, c(scan_cols, "unscanned_mass")])))
  expect_true(all(is.na(core$scan$logpost[, hooked])))
  expect_true(all(is.na(dm[hooked, c("alpha", "mean_gap", "marginal_scan")])))
}

test_that("gaussian_marginals gives a Gaussian marginal at the VB mean", {
  for (gr in list(gr_gm, NULL)) {
    for (vb in c("onestep", "full", "none")) {
      ref <- vanilla_core(
        lp_gm,
        gr,
        init_gm,
        vb_correction = vb,
        silent = TRUE
      )
      core <- vanilla_core(
        lp_gm,
        gr,
        init_gm,
        gaussian_marginals = "c",
        vb_correction = vb,
        silent = TRUE
      )
      expect_same_but_unscanned(core, ref, "c")
      # The Gaussian is exact for c here. With a gradient its centre is 1 to
      # rounding error. Without one the rule's error moves it by -3.9e-5 for
      # the one step and -3.6e-5 for "full" (see the next test).
      expect_equal(core$sn[["c", "xi"]], 1, tolerance = 1e-4)
      expect_equal(core$sn[["c", "omega"]], 0.3, tolerance = 1e-5)
      if (vb == "none") {
        expect_identical(core$sn[["c", "xi"]], core$mode[["c"]])
      }
      # It saves the scan of c
      expect_gt(ref$counts[["logpost"]], core$counts[["logpost"]])
      # A check that did not run flags nothing
      dg <- diagnostics_internal(
        core$diagnostics$optim,
        core$diagnostics$vb,
        core$diagnostics$marginals
      )
      expect_false(any(check_flags(dg, gaussian = FALSE)))
      expect_length(
        diagnostic_problems(dg, gaussian = FALSE, advice = inlavanilla_advice),
        0L
      )
    }
  }
  # With Gaussian marginals for every parameter the hook changes nothing
  expect_identical(
    vanilla_core(
      lp_gm,
      gr_gm,
      init_gm,
      gaussian_marginals = 3,
      marginals = "gaussian",
      silent = TRUE
    )$sn,
    vanilla_core(
      lp_gm,
      gr_gm,
      init_gm,
      marginals = "gaussian",
      silent = TRUE
    )$sn
  )
})

test_that("a separate Gaussian parameter has no VB shift, to the rule's error", {
  # The shift of c in posterior SDs on each route: the one step, the
  # fixed-point iteration and the nlminb() fallback.
  shift_c <- function(gr, ...) {
    core <- vanilla_core(
      lp_gm,
      gr,
      init_gm,
      gaussian_marginals = "c",
      ...,
      silent = TRUE
    )
    c(
      shift = core$diagnostics$marginals["c", "vb_shift_sigma"],
      newton = core$diagnostics$marginals["c", "mode_shift_sigma"],
      mean = core$mean_vb[["c"]],
      fallback = core$diagnostics$vb$fallback
    )
  }
  routes <- list(
    list(vb_correction = "onestep"),
    list(vb_correction = "full"),
    list(vb_correction = "full", control = list(vb_maxit = 1))
  )
  for (route in routes) {
    # With a gradient the rule is exact for c, whose gradient is linear and
    # does not involve the others. The shift is then not zero but the Newton
    # step from the mode that nlminb() found, 8.3e-7 SDs, to the true mode,
    # and the VB mean of c is 1 to rounding error.
    out <- do.call(shift_c, c(list(gr_gm), route))
    expect_lt(abs(out[["shift"]]), 1e-5)
    expect_lt(abs(abs(out[["shift"]]) - out[["newton"]]), 1e-8)
    expect_equal(out[["mean"]], 1, tolerance = 1e-9)
    # Without a gradient the step is a sum over nodes that mix c with the
    # others, of log-posterior values that are not a polynomial in the mean
    # and the log SD. The rule is exact to degree five, so the terms beyond
    # it leave an error in the shift of c: -1.3e-4 SDs for the one step and
    # -1.2e-4 for the other two routes.
    out <- do.call(shift_c, c(list(NULL), route))
    expect_lt(abs(out[["shift"]]), 1e-3)
    expect_equal(out[["mean"]], 1, tolerance = 1e-3)
    expect_identical(out[["fallback"]] == 1, !is.null(route$control))
  }
})

test_that("a coupled Gaussian parameter takes its VB shift", {
  truth <- cp_truth()
  expect_equal(truth$mean_mu, 2.5254643588, tolerance = 1e-9)
  expect_equal(truth$logml, -51.5308584481, tolerance = 1e-9)
  for (gr in list(gr_cp, NULL)) {
    ref <- vanilla_core(lp_cp, gr, init_cp, silent = TRUE)
    core <- vanilla_core(
      lp_cp,
      gr,
      init_cp,
      gaussian_marginals = "mu",
      silent = TRUE
    )
    expect_same_but_unscanned(core, ref, "mu")
    expect_false(core$diagnostics$vb$solve)
    # The mode of mu is 0.150 SDs above its posterior mean, and the VB mean
    # 0.004 SDs (0.0042 with a gradient, 0.0037 without). The marginal is
    # centred there.
    sd_mu <- sqrt(core$cov[["mu", "mu"]])
    mode_error <- (core$mode[["mu"]] - truth$mean_mu) / sd_mu
    vb_error <- (core$mean_vb[["mu"]] - truth$mean_mu) / sd_mu
    expect_gt(mode_error, 0.1)
    expect_lt(abs(vb_error), 0.02)
    expect_identical(core$sn[["mu", "xi"]], core$mean_vb[["mu"]])
    # The diagnostics of VB hold the shift, -0.146 SDs
    dm <- core$diagnostics$marginals
    shift <- core$mean_vb[["mu"]] - core$mode[["mu"]]
    expect_lt(shift / sd_mu, -0.1)
    expect_equal(dm["mu", "vb_shift"], shift, tolerance = 1e-12)
    expect_identical(dm["mu", "vb_shift_sigma"], dm["mu", "vb_shift"] / sd_mu)
    expect_identical(dm["mu", "kld"], 0.5 * dm["mu", "vb_shift_sigma"]^2)
    # The log marginal likelihood is 0.013 above the true one, where the
    # Laplace value is 0.035 below it. This tolerance does not tell the VB
    # term of a whole step from that of a step with the shift of mu held at
    # zero, which is 0.019 above with a gradient and 0.020 without. The
    # identity with the fit without the hook, above, is what guards the term,
    # and the model of the solve by Broyden's method, below, shows the
    # difference.
    expect_lt(abs(core$logml - truth$logml), 0.02)
    expect_lt(
      abs(core$logml - truth$logml),
      abs(core$logml_laplace - truth$logml)
    )
  }
})

test_that("the marginal of a hooked parameter is only as good as the VB mean", {
  # A limit of the hook, stated with it. The marginal is centred on the VB
  # mean and no scan checks that centre, so an error of the VB correction is
  # an error of the marginal. The reference is the grid of cp_truth() over a
  # box whose edge has 2e-11 of the peak density. Grids of 401 and 801 points
  # a side give the same mean and SD to ten decimals.
  truth <- cp_truth(
    lp_far,
    mu = seq(-5, 11, length.out = 201),
    ls = seq(-1.5, 4.5, length.out = 201)
  )
  expect_equal(truth$mean_mu, 3.4812409532, tolerance = 1e-9)
  expect_equal(truth$sd_mu, 1.1020601992, tolerance = 1e-9)
  ref <- vanilla_core(lp_far, gr_far, init_cp, silent = TRUE)
  expect_no_warning(
    core <- vanilla_core(
      lp_far,
      gr_far,
      init_cp,
      gaussian_marginals = "mu",
      silent = TRUE
    )
  )
  expect_same_but_unscanned(core, ref, "mu")
  # The one step passes its check and moves mu by -0.97 SDs. The marginal of
  # mu is then centred 0.63 true posterior SDs below the posterior mean, where
  # the mode is 0.40 above it and the scanned marginal of the fit without the
  # hook has its mean 0.06 above it.
  expect_false(core$diagnostics$vb$solve)
  error <- function(x) (x - truth$mean_mu) / truth$sd_mu
  scanned <- sn_moments(
    ref$sn[["mu", "xi"]],
    ref$sn[["mu", "omega"]],
    ref$sn[["mu", "alpha"]]
  )
  expect_lt(error(core$sn[["mu", "xi"]]), -0.5)
  expect_gt(error(core$mode[["mu"]]), 0.3)
  expect_lt(error(core$mode[["mu"]]), 0.5)
  expect_lt(abs(error(scanned$mean)), 0.1)
  # No check of the warning flags
  dg <- diagnostics_internal(
    core$diagnostics$optim,
    core$diagnostics$vb,
    core$diagnostics$marginals
  )
  expect_length(
    diagnostic_problems(dg, gaussian = FALSE, advice = inlavanilla_advice),
    0L
  )
  # The mean gap of mu, 0.64 in the fit without the hook, is NA. What is left
  # is the mean gap of the log SD, -0.52, which summary() flags.
  expect_gt(ref$diagnostics$marginals["mu", "mean_gap"], 0.5)
  expect_true(is.na(core$diagnostics$marginals["mu", "mean_gap"]))
  flags <- param_flags(dg, gaussian = FALSE)
  rownames(flags) <- dg$param$names
  expect_true(flags[["ls", "mean_gap"]])
  expect_false(flags[["mu", "mean_gap"]])
})

test_that("a coupled Gaussian parameter moves on every route of VB", {
  for (grad in c(TRUE, FALSE)) {
    for (ctrl in list(list(), list(vb_maxit = 1))) {
      # The fixed-point iteration, and the nlminb() fallback when it is
      # stopped after one step.
      ref <- vanilla_core(
        lp_cp,
        if (grad) gr_cp,
        init_cp,
        vb_correction = "full",
        control = ctrl,
        silent = TRUE
      )
      core <- vanilla_core(
        lp_cp,
        if (grad) gr_cp,
        init_cp,
        gaussian_marginals = "mu",
        vb_correction = "full",
        control = ctrl,
        silent = TRUE
      )
      expect_identical(core$diagnostics$vb$fallback, length(ctrl) > 0L)
      expect_same_but_unscanned(core, ref, "mu")
      # The shift of mu is -0.14 SDs on all four
      expect_lt(core$diagnostics$marginals["mu", "vb_shift_sigma"], -0.1)
    }
    # The solve by Broyden's method after a one step that fails its check
    ref <- gm_fit(lp_br, if (grad) gr_br, init_br)
    expect_true(ref$diagnostics$vb$solve)
    core <- gm_fit(
      lp_br,
      if (grad) gr_br,
      init_br,
      gaussian_marginals = "c"
    )
    expect_same_but_unscanned(core, ref, "c")
    # The shift of c is -0.81 SDs with a gradient and -0.94 without. At the
    # root of the VB equation the expected gradient along c is zero, so the
    # mean of c is 0.8 times that of eta, as at the mode. The gradient along
    # c is linear, so with a gradient the rule gives that exactly. Without
    # one the two differ by the rule's error, 0.005 SDs of c.
    shift <- core$mean_vb - core$mode
    sd_c <- sqrt(core$cov[["c", "c"]])
    expect_lt(shift[["c"]] / sd_c, -0.5)
    expect_lt(
      abs(shift[["c"]] - 0.8 * shift[["eta"]]) / sd_c,
      if (grad) 1e-8 else 0.02
    )
    # The true log marginal likelihood is lgamma(0.15), since c integrates
    # to 1 given eta. The fit is 0.048 below it with a gradient and 0.064
    # above it without one, where the Laplace value is 0.395 below. With the
    # shift of c held at zero the VB term put it 77.8 and 159.1 above.
    expect_lt(abs(core$logml - lgamma(0.15)), 0.1)
  }
})

test_that("the VB checks apply to the parameters of gaussian_marginals", {
  # The fixed-point iteration moves c by 1.07 SDs, over the level of the VB
  # shift check.
  core <- gm_fit(
    lp_br,
    gr_br,
    init_br,
    gaussian_marginals = "c",
    vb_correction = "full"
  )
  expect_gt(abs(core$diagnostics$marginals["c", "vb_shift_sigma"]), 1)
  dg <- diagnostics_internal(
    core$diagnostics$optim,
    core$diagnostics$vb,
    core$diagnostics$marginals
  )
  flags <- param_flags(dg, gaussian = FALSE)
  rownames(flags) <- dg$param$names
  expect_true(flags[["c", "vb_shift_sigma"]])
  expect_false(flags[["c", "vb_step_sigma"]])
  expect_true(check_flags(dg, gaussian = FALSE)[["vb"]])
  # The marginal of c is centred on that VB mean, which is 1.07 SDs from its
  # mode. The bullet of the VB shift, which names the parameter that moved
  # most, is followed by a line that says so, once.
  problems <- diagnostic_problems(
    dg,
    gaussian = FALSE,
    advice = inlavanilla_advice
  )
  text <- vapply(
    problems,
    function(x) cli::format_inline(x, .envir = attr(problems, "envir")),
    ""
  )
  shifted <- grep("The VB correction shifted `eta` by 1.1", text, fixed = TRUE)
  expect_length(shifted, 1L)
  expect_match(
    text[[shifted + 1L]],
    "The Gaussian marginals of `c` are centred on the VB mean",
    fixed = TRUE
  )
  expect_length(grep("Gaussian marginals of", text, fixed = TRUE), 1L)
  # Not for a fit whose parameters are all scanned
  ref <- gm_fit(lp_br, gr_br, init_br, vb_correction = "full")
  problems <- diagnostic_problems(
    diagnostics_internal(
      ref$diagnostics$optim,
      ref$diagnostics$vb,
      ref$diagnostics$marginals
    ),
    gaussian = FALSE,
    advice = inlavanilla_advice
  )
  expect_match(unname(problems), "The VB correction shifted", all = FALSE)
  expect_no_match(unname(problems), "Gaussian marginals of", fixed = TRUE)
  # A correction that did not settle moves their marginals, and the warning
  # says so. The marginals of the scanned parameters do not depend on it.
  core <- vanilla_core(
    lp_cp,
    gr_cp,
    init_cp,
    gaussian_marginals = "mu",
    vb_correction = "full",
    silent = TRUE
  )
  unsettled <- core$diagnostics$marginals
  unsettled["mu", "vb_step_sigma"] <- 0.5
  dg <- diagnostics_internal(
    core$diagnostics$optim,
    core$diagnostics$vb,
    unsettled
  )
  flags <- param_flags(dg, gaussian = FALSE)
  expect_true(flags[[1, "vb_step_sigma"]])
  problems <- diagnostic_problems(
    dg,
    gaussian = FALSE,
    advice = inlavanilla_advice
  )
  text <- vapply(
    problems,
    function(x) cli::format_inline(x, .envir = attr(problems, "envir")),
    ""
  )
  expect_match(
    text,
    "The VB correction of the posterior mean did not converge: one more step would move `mu`",
    all = FALSE,
    fixed = TRUE
  )
  expect_match(
    text,
    "The skew-normal marginals do not depend on it",
    all = FALSE,
    fixed = TRUE
  )
  expect_match(
    text,
    "The Gaussian marginals of `mu` are centred on the VB mean",
    all = FALSE,
    fixed = TRUE
  )
  # Not for a fit whose parameters are all scanned
  ref <- vanilla_core(
    lp_cp,
    gr_cp,
    init_cp,
    vb_correction = "full",
    silent = TRUE
  )
  unsettled <- ref$diagnostics$marginals
  unsettled["mu", "vb_step_sigma"] <- 0.5
  problems <- diagnostic_problems(
    diagnostics_internal(
      ref$diagnostics$optim,
      ref$diagnostics$vb,
      unsettled
    ),
    gaussian = FALSE,
    advice = inlavanilla_advice
  )
  expect_no_match(unname(problems), "Gaussian marginals of", fixed = TRUE)
})

test_that("the warning names an unscanned parameter only where VB moved it", {
  # The model above with a third parameter d, N(1, 0.3^2) and separate from
  # the others. The fixed-point iteration moves eta by 1.10 SDs and c by 1.07,
  # and d by 3e-8.
  lp_brd <- function(theta) {
    lp_br(theta) + dnorm(theta[["d"]], 1, 0.3, log = TRUE)
  }
  gr_brd <- function(theta) {
    c(gr_br(theta), -(theta[["d"]] - 1) / 0.09)
  }
  bullets <- function(core, marginals = core$diagnostics$marginals) {
    problems <- diagnostic_problems(
      diagnostics_internal(
        core$diagnostics$optim,
        core$diagnostics$vb,
        marginals
      ),
      gaussian = FALSE,
      advice = inlavanilla_advice
    )
    vapply(
      unname(problems),
      function(x) cli::format_inline(x, .envir = attr(problems, "envir")),
      ""
    )
  }
  hooked <- function(gaussian_marginals) {
    gm_fit(
      lp_brd,
      gr_brd,
      c(init_br, d = 0),
      gaussian_marginals = gaussian_marginals,
      vb_correction = "full"
    )
  }
  # With d alone unscanned, no unscanned parameter moved, and the bullet of
  # the VB shift stands alone.
  core <- hooked("d")
  dm <- core$diagnostics$marginals
  expect_gt(abs(dm["eta", "vb_shift_sigma"]), 1)
  expect_lt(abs(dm["d", "vb_shift_sigma"]), 1e-6)
  expect_lt(dm["d", "vb_step_sigma"], 1e-6)
  text <- bullets(core)
  expect_match(text, "The VB correction shifted `eta` by 1.1", all = FALSE)
  expect_no_match(text, "Gaussian marginals of", fixed = TRUE)
  # With c and d unscanned the line names c alone
  text <- bullets(hooked(c("d", "c")))
  shifted <- grep("The VB correction shifted `eta` by 1.1", text, fixed = TRUE)
  expect_identical(
    text[[shifted + 1L]],
    paste0(
      "The Gaussian marginals of `c` are centred on the VB mean; ",
      "`vb_correction = \"none\"` centres them at the mode."
    )
  )
  # A scanned parameter that did not settle is no doubt about the marginal
  # of an unscanned one that is separate from it.
  core <- vanilla_core(
    lp_gm,
    gr_gm,
    init_gm,
    gaussian_marginals = "c",
    vb_correction = "full",
    silent = TRUE
  )
  unsettled <- core$diagnostics$marginals
  expect_lt(abs(unsettled["c", "vb_shift_sigma"]), 1e-5)
  unsettled["ls", "vb_step_sigma"] <- 0.5
  text <- bullets(core, unsettled)
  expect_match(
    text,
    "The VB correction of the posterior mean did not converge: one more step would move `ls`",
    all = FALSE,
    fixed = TRUE
  )
  expect_match(
    text,
    "The skew-normal marginals do not depend on it",
    all = FALSE,
    fixed = TRUE
  )
  expect_no_match(text, "Gaussian marginals of", fixed = TRUE)
})

test_that("verbose output shows Gaussian marginals with a dash and no flag", {
  for (gr in list(gr_gm, NULL)) {
    for (scan in c("linear", "exact", "laplace", "plain")) {
      msgs <- cli::ansi_strip(capture_messages(
        core <- vanilla_core(
          lp_gm,
          gr,
          init_gm,
          gaussian_marginals = "c",
          marginal_scan = scan,
          tk_fallback = TRUE,
          verbose = TRUE
        )
      ))
      text <- paste(msgs, collapse = "")
      expect_match(text, "Gaussian marginals, not scanned, for c")
      row_c <- grep("^\\s*c\\s", strsplit(text, "\n")[[1]], value = TRUE)
      expect_length(row_c, 1L)
      expect_match(row_c, "^\\s*c(\\s+-)+\\s*$")
      expect_no_match(text, "NA!|heavy!|TK fallback")
    }
  }
})

test_that("gaussian_marginals must index or name parameters", {
  for (bad in list("d", 4, 0, 1.5, TRUE, NA, NA_real_, Inf)) {
    expect_error(
      vanilla_core(lp_gm, gr_gm, init_gm, gaussian_marginals = bad),
      "`gaussian_marginals` must index or name parameters",
      class = "inlavanilla_error"
    )
  }
  expect_identical(
    check_gaussian_marginals(c("c", "mu", "c"), names(init_gm)),
    c(1L, 3L)
  )
  expect_identical(check_gaussian_marginals(NULL, names(init_gm)), integer())
})

test_that("inla_vanilla() does not expose the hooks", {
  expect_false(any(
    c("hess_mode", "gaussian_marginals") %in% names(formals(inla_vanilla))
  ))
  expect_false("vanilla_core" %in% getNamespaceExports("inlavanilla"))
})
