# dic(): the deviance information criterion from posterior draws.
#
# (a) An exact case. For a linear regression with known noise SD and a
#     Gaussian prior the posterior is Gaussian and the deviance is quadratic,
#     so the DIC has a closed form: p_D = tr(V X'X) / sigma^2, with V the
#     posterior covariance.
# (b) A skewed case, Poisson counts with a gamma prior on the rate, fitted on
#     the log scale. E[log lambda] and E[lambda] are known, so the DIC on
#     that scale has a closed form too.
# (c) The interface: the sum alone is enough, draws that are left out, the
#     checks of the arguments, silent fits and the printed output.

set.seed(31)
dic_n <- 30
dic_X <- cbind(1, rnorm(dic_n), runif(dic_n))
dic_sigma <- 0.7
dic_tau <- 2
dic_y <- drop(dic_X %*% c(1, -0.5, 2) + rnorm(dic_n, 0, dic_sigma))

ll_dic <- function(theta) {
  dnorm(dic_y, drop(dic_X %*% theta), dic_sigma, log = TRUE)
}
lpost_dic <- function(theta) {
  sum(ll_dic(theta)) + sum(dnorm(theta, 0, dic_tau, log = TRUE))
}
fit_dic <- inla_vanilla(lpost_dic, c(a = 0, b = 0, c = 0), silent = TRUE)
# dic() follows the fit: a silent fit raises no warnings, so the tests of the
# warnings use this one
fit_dic_loud <- fit_dic
fit_dic_loud$silent <- FALSE

test_that("dic() has the closed form of a Gaussian linear model", {
  V <- solve(crossprod(dic_X) / dic_sigma^2 + diag(3) / dic_tau^2)
  m <- drop(V %*% crossprod(dic_X, dic_y)) / dic_sigma^2
  d_hat <- -2 * sum(ll_dic(m))
  p_d <- sum(diag(V %*% crossprod(dic_X))) / dic_sigma^2

  set.seed(1)
  res <- dic(fit_dic, ll_dic, nsamp = 20000)
  est <- res$estimates
  expect_s3_class(res, "inla_vanilla_dic")
  expect_identical(rownames(est), c("d_bar", "d_hat", "p_dic", "dic"))
  expect_identical(colnames(est), c("Estimate", "MCSE"))
  # The plug-in has no Monte Carlo error
  expect_equal(est[["d_hat", "Estimate"]], d_hat, tolerance = 1e-8)
  expect_identical(est[["d_hat", "MCSE"]], 0)
  expect_lt(abs(est[["p_dic", "Estimate"]] - p_d), 4 * est[["p_dic", "MCSE"]])
  expect_lt(
    abs(est[["dic", "Estimate"]] - (d_hat + 2 * p_d)),
    4 * est[["dic", "MCSE"]]
  )
  # The parts add up
  expect_equal(
    est[["d_bar", "Estimate"]] - est[["d_hat", "Estimate"]],
    est[["p_dic", "Estimate"]]
  )
  expect_equal(
    est[["d_bar", "Estimate"]] + est[["p_dic", "Estimate"]],
    est[["dic", "Estimate"]]
  )
  expect_equal(est[["d_bar", "Estimate"]], mean(-2 * res$loglik))
  expect_equal(est[["dic", "MCSE"]], 2 * est[["p_dic", "MCSE"]])
  expect_equal(est[["d_bar", "MCSE"]], sd(-2 * res$loglik) / sqrt(20000))
  expect_identical(res$nsamp, 20000L)
  expect_identical(res$dropped, 0L)
  expect_identical(res$calls, 20001L)
  expect_identical(res$theta, fit_dic$mean_vb)
  expect_length(res$loglik, 20000)
})

test_that("dic() is close to the closed form of a skewed posterior", {
  y <- c(0, 1, 0, 2, 1)
  a0 <- 2
  b0 <- 1
  n <- length(y)
  ll <- function(theta) dpois(y, exp(theta[["th"]]), log = TRUE)
  lpost <- function(theta) {
    sum(ll(theta)) +
      dgamma(exp(theta[["th"]]), a0, b0, log = TRUE) +
      theta[["th"]]
  }
  fit <- inla_vanilla(lpost, c(th = 0), silent = TRUE)
  # lambda | y is Gamma(A, B), and theta = log(lambda)
  A <- a0 + sum(y)
  B <- b0 + n
  e_th <- digamma(A) - log(B)
  e_ll <- sum(y) * e_th - n * A / B - sum(lgamma(y + 1))
  ll_hat <- sum(y) * e_th - n * exp(e_th) - sum(lgamma(y + 1))

  set.seed(1)
  res <- dic(fit, ll, nsamp = 50000)
  est <- res$estimates[, "Estimate"]
  # The marginal is far from Gaussian, so the draws must carry the skewness
  expect_gt(abs(fit$sn[["th", "alpha"]]), 1)
  expect_equal(est[["d_hat"]], -2 * ll_hat, tolerance = 1e-3)
  expect_lt(abs(est[["d_bar"]] + 2 * e_ll), 0.03)
  expect_lt(abs(est[["p_dic"]] + 2 * (e_ll - ll_hat)), 0.03)
  expect_lt(abs(est[["dic"]] + 2 * e_ll + 2 * (e_ll - ll_hat)), 0.03)
})

test_that("dic() needs only the sum of the log-likelihood", {
  set.seed(2)
  terms <- dic(fit_dic, ll_dic, nsamp = 500)
  set.seed(2)
  total <- dic(fit_dic, function(theta) sum(ll_dic(theta)), nsamp = 500)
  expect_equal(total$estimates, terms$estimates)
  # logpost less the log-prior is the same function
  set.seed(2)
  minus <- dic(
    fit_dic,
    function(theta) {
      lpost_dic(theta) - sum(dnorm(theta, 0, dic_tau, log = TRUE))
    },
    nsamp = 500
  )
  expect_equal(minus$estimates, terms$estimates)
  # Data through the dots
  ll_data <- function(theta, X, y) {
    dnorm(y, drop(X %*% theta), dic_sigma, log = TRUE)
  }
  set.seed(2)
  dots <- dic(fit_dic, ll_data, X = dic_X, y = dic_y, nsamp = 500)
  expect_equal(dots$estimates, terms$estimates)
})

test_that("dic() leaves out the draws with no finite log-likelihood", {
  cut <- fit_dic$mean_vb[["a"]] + 2 * sqrt(fit_dic$cov[1, 1])
  ll_cut <- function(theta) {
    if (theta[["a"]] > cut) -Inf else sum(ll_dic(theta))
  }
  set.seed(3)
  expect_warning(
    res <- dic(fit_dic_loud, ll_cut, nsamp = 2000),
    "Left out \\d+ of 2000 draws",
    class = "inlavanilla_warning"
  )
  kept <- is.finite(res$loglik)
  expect_identical(res$dropped, sum(!kept))
  expect_gt(res$dropped, 0)
  expect_equal(
    res$estimates[["d_bar", "Estimate"]],
    mean(-2 * res$loglik[kept])
  )
  expect_equal(
    res$estimates[["d_bar", "MCSE"]],
    sd(-2 * res$loglik[kept]) / sqrt(sum(kept))
  )
  expect_match(res$warnings, "Left out", all = FALSE)

  # Finite at the posterior mean and nowhere else
  ll_point <- function(theta) {
    if (identical(unname(theta), unname(fit_dic$mean_vb))) 0 else -Inf
  }
  expect_error(
    dic(fit_dic, ll_point, nsamp = 50),
    "finite at fewer than 2 of the 50 draws",
    class = "inlavanilla_error"
  )
  expect_error(
    dic(fit_dic, function(theta) -Inf, nsamp = 50),
    "not finite at the posterior mean",
    class = "inlavanilla_error"
  )
})

test_that("dic() warns of a negative effective number of parameters", {
  # A convex `loglik`: its posterior average is above its value at the mean
  set.seed(4)
  expect_warning(
    res <- dic(fit_dic_loud, function(theta) sum(theta^2), nsamp = 500),
    "effective number of parameters is negative",
    class = "inlavanilla_warning"
  )
  expect_lt(res$estimates[["p_dic", "Estimate"]], 0)
  expect_match(res$warnings, "negative", all = FALSE)
})

test_that("dic() follows a silent fit and records the warnings", {
  ll_warn <- function(theta) {
    warning("from loglik")
    sum(ll_dic(theta))
  }
  set.seed(5)
  expect_no_warning(res <- dic(fit_dic, ll_warn, nsamp = 20))
  expect_identical(res$warnings, "from loglik")
  expect_silent(dic(fit_dic, function(theta) sum(theta^2), nsamp = 20))

  # The warning is raised at every call, and one is enough here
  suppressWarnings(
    expect_warning(dic(fit_dic_loud, ll_warn, nsamp = 20), "from loglik")
  )
})

test_that("a progress line that showed ends with a stage line", {
  old <- options(cli.progress_show_after = 1e6)
  on.exit(options(old))
  msgs <- testthat::capture_messages(dic(fit_dic_loud, ll_dic, nsamp = 20))
  expect_false(any(grepl("Computed", msgs)))
  options(cli.progress_show_after = 0)
  msgs <- testthat::capture_messages(dic(fit_dic_loud, ll_dic, nsamp = 20))
  expect_match(msgs, "Computed the DIC from 20 draws", all = FALSE)
  expect_silent(dic(fit_dic, ll_dic, nsamp = 20))
})

test_that("dic() checks its arguments", {
  expect_error(
    dic(fit_dic),
    "`loglik` is missing",
    class = "inlavanilla_error"
  )
  expect_error(
    dic(fit_dic, 1),
    "`loglik` must be a function",
    class = "inlavanilla_error"
  )
  for (bad in list(1, "a", c(10, 20), NA_real_, Inf)) {
    expect_error(
      dic(fit_dic, ll_dic, nsamp = bad),
      "`nsamp` must be a single number, 2 or more",
      class = "inlavanilla_error"
    )
  }
  expect_error(
    dic(fit_dic, function(theta) "a", nsamp = 10),
    "`loglik` must return a numeric vector",
    class = "inlavanilla_error"
  )
  expect_error(
    dic(fit_dic, function(theta) stop("boom"), nsamp = 10),
    "`loglik` failed.*a = .*boom",
    class = "inlavanilla_error"
  )
  expect_error(
    dic(1),
    "no `dic\\(\\)` method",
    class = "inlavanilla_error"
  )
})

test_that("dic() prints its estimates", {
  set.seed(6)
  res <- dic(fit_dic, ll_dic, nsamp = 1000)
  expect_snapshot(print(res))
  cut <- fit_dic$mean_vb[["a"]] + 2 * sqrt(fit_dic$cov[1, 1])
  set.seed(6)
  res_cut <- dic(
    fit_dic,
    function(theta) if (theta[["a"]] > cut) -Inf else sum(ll_dic(theta)),
    nsamp = 1000
  )
  expect_snapshot(print(res_cut))
  expect_invisible(print(res))
})
