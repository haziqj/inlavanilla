#' Deviance information criterion for an INLAvanilla fit
#'
#' @description
#' `dic()` gives the deviance information criterion (DIC) of a fit, and its
#' effective number of parameters, from posterior draws, as INLAvaan does.
#'
#' It needs the log-likelihood apart from the log-prior, which
#' [inla_vanilla()] never sees. You supply it as `loglik`, as for [loo()] and
#' [waic()].
#'
#' @details
#' Write \eqn{\ell(\vartheta) = \log p(y \mid \vartheta)} for the
#' log-likelihood, the sum of what `loglik` returns, and
#' \eqn{D(\vartheta) = -2 \ell(\vartheta)} for the deviance. Then
#' \deqn{\bar D = E[D(\vartheta) \mid y], \qquad
#'   p_D = \bar D - D(\tilde\vartheta), \qquad
#'   \mathrm{DIC} = \bar D + p_D,}
#' where \eqn{\tilde\vartheta} is the VB-corrected posterior mean of the fit
#' (the mode when `vb_correction = "none"`), on the scale of `logpost`.
#' \eqn{\bar D} is the mean of the deviance over `nsamp` draws from the
#' approximate posterior, those of [sampling()]. A lower DIC is better.
#'
#' The draws make the result random: set a seed for the same numbers again.
#' `MCSE` is the Monte Carlo standard error of each estimate, the standard
#' deviation of the deviance over the draws divided by \eqn{\sqrt{S}} for
#' \eqn{\bar D} and \eqn{p_D}, and twice that for the DIC, with \eqn{S} the
#' number of draws used. It is not the uncertainty of the DIC as an estimate
#' of predictive accuracy. Take more draws when it is not small against the
#' difference between two models. The cost is one call of `loglik` for each
#' draw, and one more. A call that runs long enough for its progress line to
#' show ends that line with one of its own ("Computed the DIC from 1000
#' draws"), with the time.
#'
#' **What `loglik` must be.** `dic()` uses the sum of what `loglik` returns,
#' and that sum must be the whole log-likelihood of the data, with every
#' constant. So `loglik` may return a single number: `logpost` less the
#' log-prior, when the log-posterior is easier to write than its parts, or
#' the log-likelihood of a model whose units are not independent. [loo()] and
#' [waic()] need more, one term for each unit, and for units that are not
#' independent their terms are not those of `dic()`: see the section on
#' units that are not independent in [loo()]. Give each function its own
#' `loglik` then.
#'
#' **What to compare.** The DIC compares fits to the same data, each with the
#' whole log-likelihood and the same constants. The posterior mean depends on
#' the scale of the parameters, and so does the DIC, a little: keep one scale
#' for the models compared.
#'
#' **Draws that are left out.** A draw at which the log-likelihood is not
#' finite is left out, with a warning. The approximate posterior can put a
#' little mass where the model has none, at the edge of a parameter's range
#' for example. When \eqn{p_D} is negative the DIC is not reliable, and a
#' warning says so: the deviance at the posterior mean is then above its
#' posterior average, as it can be for a strongly skewed or multimodal
#' posterior.
#'
#' @section Silent fits:
#' On a fit made with `silent = TRUE`, `dic()` prints nothing and raises no
#' warnings, its own or those of `loglik`. The warnings are kept in the
#' result's `warnings`.
#'
#' @param object An object of class `inla_vanilla`.
#' @param loglik A function `loglik(theta, ...)` returning the log-likelihood
#'   at the named parameter vector `theta` (on the scale of `logpost`): its
#'   terms, as for [loo()], or their sum.
#' @param ... Further arguments passed to `loglik`, such as the data. As in
#'   [stats::optim()], a name that abbreviates `object` or `loglik` (such as
#'   `l`) would be taken as that argument, so give such data a longer name.
#' @param nsamp Number of posterior draws, at least 2. It comes after the
#'   dots, so it must be named in full.
#'
#' @returns An object of class `inla_vanilla_dic`: a list with
#'   * `estimates`: a matrix with rows `d_bar` (the posterior mean of the
#'     deviance, \eqn{\bar D}), `d_hat` (the deviance at the posterior mean,
#'     \eqn{D(\tilde\vartheta)}), `p_dic` (the effective number of
#'     parameters, `d_bar` less `d_hat`) and `dic` (`d_bar` plus `p_dic`),
#'     and columns `Estimate` and `MCSE`. `d_hat` uses no draws, so its
#'     `MCSE` is zero;
#'   * `loglik`: the log-likelihood at each draw;
#'   * `theta`: the posterior mean, where `d_hat` is taken;
#'   * `nsamp`: the number of draws, and `dropped`: how many of them were
#'     left out;
#'   * `calls`: the number of calls of `loglik`;
#'   * `warnings`: the messages of any warnings raised.
#'
#' @references
#' Spiegelhalter, D. J., Best, N. G., Carlin, B. P., & van der Linde, A.
#' (2002). Bayesian measures of model complexity and fit. *Journal of the
#' Royal Statistical Society Series B: Statistical Methodology*, *64*(4),
#' 583--639. <https://doi.org/10.1111/1467-9868.00353>
#'
#' @seealso [loo()] and [waic()], which take `loglik` in the same way.
#'
#' @examples
#' # Poisson counts: is a log-linear trend better than a constant rate?
#' y <- c(2, 3, 6, 7, 8, 9, 10, 12, 15)
#' time <- seq_along(y) - 5
#'
#' loglik <- function(theta) {
#'   dpois(y, exp(theta[["a"]] + theta[["b"]] * time), log = TRUE)
#' }
#' logprior <- function(theta) sum(dnorm(theta, 0, 5, log = TRUE))
#' logpost <- function(theta) sum(loglik(theta)) + logprior(theta)
#'
#' fit <- inla_vanilla(logpost, c(a = 0, b = 0))
#' set.seed(1)
#' dic(fit, loglik)
#'
#' # The sum is enough: here it is logpost less the log-prior
#' set.seed(1)
#' dic(fit, function(theta) logpost(theta) - logprior(theta))
#' @export
dic <- function(object, ...) {
  UseMethod("dic")
}

#' @rdname dic
#' @export
dic.default <- function(object, ...) {
  abort("There is no {.fn dic} method for {.obj_type_friendly {object}}.")
}

#' @rdname dic
#' @export
dic.inla_vanilla <- function(object, loglik, ..., nsamp = 1000L) {
  if (missing(loglik)) {
    abort(
      "{.arg loglik} is missing: a function returning the log-likelihood, as
       its terms or as their sum."
    )
  }
  check_function(loglik, "loglik")
  if (
    !is.numeric(nsamp) || length(nsamp) != 1L || !is.finite(nsamp) || nsamp < 2
  ) {
    abort("{.arg nsamp} must be a single number, 2 or more.")
  }
  nsamp <- as.integer(nsamp)
  # Bind `...` here, so a data argument cannot partially match a formal of
  # an internal helper. The name the wrapper calls cannot clash with a global
  # of `loglik` (see inla_vanilla()).
  .vanilla_user_loglik <- loglik
  loglik_x <- function(theta) .vanilla_user_loglik(theta, ...)

  # Warnings from loglik are recorded once each and, for a silent fit,
  # muffled, as in loo()
  silent <- isTRUE(object$silent)
  seen <- character()
  on_warning <- function(w) {
    msg <- warning_text(w)
    if (!msg %in% seen) {
      seen <<- c(seen, msg)
    }
    if (silent) {
      tryInvokeRestart("muffleWarning")
    }
  }
  theta_hat <- object$mean_vb
  parnames <- names(theta_hat)
  # The log-likelihood at one parameter value: the sum of what loglik returns
  total <- function(x) {
    names(x) <- parnames
    v <- withCallingHandlers(
      tryCatch(loglik_x(x), error = function(e) {
        where <- paste(parnames, "=", signif(x, 4), collapse = ", ")
        abort(
          c(
            "{.arg loglik} failed.",
            "i" = "The parameter value was {where}."
          ),
          parent = e
        )
      }),
      warning = on_warning
    )
    if (is.matrix(v) && ncol(v) == 1L) {
      v <- v[, 1L]
    }
    if (!is.numeric(v) || is.matrix(v) || length(v) == 0L) {
      abort(
        "{.arg loglik} must return a numeric vector, not
         {.obj_type_friendly {v}}."
      )
    }
    sum(v)
  }

  l_hat <- total(theta_hat)
  if (!is.finite(l_hat)) {
    abort("{.arg loglik} is not finite at the posterior mean.")
  }
  draws <- sn_draws(object$sn, object$cov, nsamp)
  ll <- numeric(nsamp)
  prog <- progress_new(!silent)
  t_line <- elapsed()
  progress_start(
    prog,
    "Computing the DIC, {cli::pb_current}/{cli::pb_total} draws",
    total = nsamp
  )
  for (s in seq_len(nsamp)) {
    ll[[s]] <- total(draws[s, ])
    progress_tick(prog)
  }
  end_progress_line(
    prog,
    t_line,
    paste0("Computed the DIC from ", hl(nsamp), " draws")
  )

  ok <- is.finite(ll)
  dropped <- sum(!ok)
  if (nsamp - dropped < 2L) {
    abort(c(
      "The log-likelihood is finite at fewer than 2 of the {nsamp} draws.",
      "i" = "It is finite at the posterior mean, so check the fit:
             {.code summary()} shows its diagnostics."
    ))
  }
  if (dropped > 0L) {
    msg <- c(
      "Left out {dropped} of {nsamp} draw{?s}, where the log-likelihood is
       not finite.",
      "i" = "The approximate posterior can put a little mass where the model
             has none. Check the parameters at the edge of their range."
    )
    seen <- c(seen, cli::ansi_strip(cli::format_inline(msg[[1]])))
    if (!silent) {
      warn(msg)
    }
  }
  dev <- -2 * ll[ok]
  d_hat <- -2 * l_hat
  d_bar <- mean(dev)
  p_dic <- d_bar - d_hat
  mcse <- stats::sd(dev) / sqrt(length(dev))
  if (p_dic < 0) {
    msg <- c(
      "The effective number of parameters is negative, so the DIC is not
       reliable.",
      "i" = "The deviance at the posterior mean is above its posterior
             average, as it can be for a strongly skewed or multimodal
             posterior."
    )
    seen <- c(seen, cli::ansi_strip(cli::format_inline(msg[[1]])))
    if (!silent) {
      warn(msg)
    }
  }
  structure(
    list(
      estimates = cbind(
        Estimate = c(
          d_bar = d_bar,
          d_hat = d_hat,
          p_dic = p_dic,
          dic = d_bar + p_dic
        ),
        MCSE = c(mcse, 0, mcse, 2 * mcse)
      ),
      loglik = ll,
      theta = theta_hat,
      nsamp = nsamp,
      dropped = dropped,
      calls = nsamp + 1L,
      warnings = seen
    ),
    class = "inla_vanilla_dic"
  )
}

#' @export
print.inla_vanilla_dic <- function(x, digits = 1, ...) {
  cli::cat_rule(
    width = out_width(),
    left = cli::style_bold("Deviance information criterion"),
    right = col_muted(x$nsamp - x$dropped, " draws"),
    line_col = theme_colour("accent")
  )
  cli::cat_line()
  cat_table(x$estimates, digits = digits + 1, scale = rep(1, 4))
  # A line only for what needs attention
  if (x$dropped > 0L) {
    cli::cat_line()
    cat_status(
      "warn",
      "Left out {x$dropped} of {x$nsamp} draw{?s}, where the log-likelihood is not finite."
    )
  }
  if (x$estimates[["p_dic", "Estimate"]] < 0) {
    cli::cat_line()
    cat_status(
      "warn",
      "The effective number of parameters is negative, so the DIC is not reliable."
    )
  }
  invisible(x)
}
