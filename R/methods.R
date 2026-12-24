#' @export
print.inla_vanilla <- function(x, digits = 3, ...) {
  cli::cat_rule(
    width = out_width(),
    left = header_title(x$version),
    right = col_muted(method_label(is_gaussian(x), vb_setting(x))),
    line_col = theme_colour("accent")
  )
  cli::cat_line()
  dg <- diagnostics_internal(
    fit_optim(x),
    x$diagnostics$vb,
    x$diagnostics$marginals
  )
  flags <- check_flags(dg, is_gaussian(x))
  cat_headline(
    x$logml,
    2,
    flags,
    x$diagnostics$optim$iterations,
    x$timing[["total"]]
  )
  cli::cat_line()
  cat_table(
    x$summary,
    digits = digits,
    scale = x$summary[, "SD"],
    rowid = TRUE
  )
  # Which rows are on the natural scale, then whether to trust the table,
  # shown only when something is off
  tr <- active_transforms(x)
  n_warnings <- length(x$warnings)
  n_flagged <- sum(flags)
  if (!is.null(tr) || n_warnings > 0L || n_flagged > 0L) {
    cli::cat_line()
  }
  if (!is.null(tr)) {
    cat_transform_note(tr)
  }
  if (n_warnings > 0L) {
    cat_status(
      "warn",
      "{n_warnings} warning{?s} during the fit, kept in {.code $warnings}."
    )
  }
  if (n_flagged > 0L) {
    cat_status("warn", "{n_flagged} check{?s} flagged by {.fn summary}.")
    # A line of its own, so that the call is not broken over two lines
    cat_status(
      "info",
      paste0(
        "{.code diagnostics(fit, type = \"flagged\")} lists ",
        "{cli::qty(n_flagged)}{?it/them}."
      )
    )
  }
  invisible(x)
}

#' Summarise an INLAvanilla fit
#'
#' Posterior summaries from the skew-normal marginals, together with
#' diagnostics of each stage of the approximation. A parameter named for its
#' scale (`log_sigma`, `logit_p`, `atanh_rho`) is summarised on its natural
#' scale, as `sigma`, `p` or `rho`, and the others on the scale of `logpost`
#' (see the section on natural-scale summaries in [inla_vanilla()]). A line
#' under the table says which rows were mapped. The diagnostics always refer
#' to the scale of `logpost`, where the approximation is made, and name the
#' parameters as `init` does.
#'
#' Printed, the summary gives the fit first (the log marginal likelihood
#' and whether the fit converged, the parts of the log marginal likelihood,
#' and the calls and time each stage took), then the posterior marginals,
#' then the diagnostics. Both tables number the parameters, and the posterior
#' marginals give each one to three significant figures of its posterior SD,
#' with the decimal points lined up.
#'
#' Most of the checks are those of INLAvaan's `diagnostics()`, and
#' [diagnostics()] returns them under the same names, two of them under the
#' names INLAvaan will use from its version 0.4.0 (`hess_cond_cor`, and
#' `unscanned_mass` for its `scan_end_mass`). Jamil and Rue (2026) use the
#' VB shift and NMAD as fit diagnostics (Sections 3.1 and 4.4), and the gap between
#' the skew-normal and VB means as an internal check (Section 5.1). The mode
#' shift, the Hessian condition number and the unscanned mass come from
#' INLAvaan's `diagnostics()`, not from the paper. `grad_gap`, `vb_step_sigma`,
#' `tails` and `ridge_bend` are inlavanilla's own.
#'
#' A posterior SD here is the Laplace SD at the mode,
#' \eqn{\sqrt{\Sigma_{jj}}}{sqrt(Sigma_jj)}, as in INLAvaan's
#' `diagnostics()`; it is not the SD column of the table, which is the
#' skew-normal's. The diagnostics, with the level at which each is flagged
#' where it is, are:
#' * **Mode.** `mode_shift_sigma`, the Newton step at the mode in posterior
#'   SDs: how far one step of Newton's method would still move each
#'   parameter. It is flagged above 0.1, whatever the return code of
#'   [stats::nlminb()], whose message is then shown: without a gradient
#'   `nlminb()` can report failure at an accurate mode, and success short of
#'   one. With the VB check below, it is what makes the fit converged.
#' * **Gradient.** `grad_gap`, how far a supplied `grad` is from `logpost` at
#'   the mode: the larger of the difference in slope per conditional posterior
#'   SD and half the relative difference in curvature, so about how far it moves
#'   the mode in SDs and the relative error it makes in an SD. It is flagged
#'   above 0.1, and is `NA` without `grad`. It costs no calls without `hess`,
#'   and about 2m `logpost` calls with it (see "Gradients and Hessians" in
#'   [inla_vanilla()]). With `hess`, the curvature is that of `hess`. A wrong
#'   gradient mostly harms the log marginal likelihood and the covariance, since
#'   the scans use `logpost` itself.
#' * **Hessian.** `hess_cond_cor`, the condition number of the Hessian at the
#'   mode with each parameter in posterior-SD units (the eigenvalue ratio of
#'   the posterior correlation matrix). It is flagged above \eqn{10^8}: some
#'   combination of the parameters is then weakly identified. Its line is
#'   shown when there is more than one parameter.
#' * **VB correction.** `vb_shift_sigma`, the shift of each mean from the
#'   mode in posterior SDs (`vb_shift` is the same shift on the scale of
#'   `logpost`). The VB correction is the shift of the Laplace Gaussian that
#'   minimises its Kullback-Leibler divergence from the posterior, and a
#'   large shift is a sign of a posterior far from that Gaussian (Jamil &
#'   Rue, 2026, Section 3.1). It is flagged above 1 SD. `kld`, the
#'   Kullback-Leibler divergence between each Laplace Gaussian marginal and
#'   its VB-shifted copy, is `vb_shift_sigma^2 / 2`, as in INLAvaan; it is
#'   not flagged. When the fixed-point iteration hands over to the fallback
#'   optimiser, the VB line says so, but, as in INLAvaan, that is not
#'   flagged: it is a route of the solver, not a sign of a poor
#'   approximation. Where the solver lands is checked, as the mode is:
#'   `vb_step_sigma` is the step still to go at the VB mean, in posterior
#'   SDs (the fixed-point step there, which is the Newton step of the VB
#'   stationarity condition; see [diagnostics()]). It is flagged above 0.1,
#'   the level of the mode check, as a correction that did not settle. That
#'   check is inlavanilla's own. So is the check of a one-step correction
#'   (`vb_lhat`, `vb_j0` and `vb_j1` in [diagnostics()]): a
#'   second sweep at the step tests that the map the step iterates is a
#'   contraction. Where it is not, the posterior is far from Gaussian along
#'   the step, the VB equation is solved instead, and the check is flagged
#'   here and by a warning of its own, with the parameter the one step moved
#'   furthest. The line also gives the step still to go where the solve
#'   stopped, which is not flagged.
#' * **Skew-normal fits.** `nmad`, the largest gap between the fitted and
#'   the scanned density, relative to its peak (Jamil & Rue, 2026, Section
#'   4.4), flagged above 0.1. `alpha` is the shape of the fitted skew-normal
#'   marginal, on the unconstrained scale: zero is a Gaussian marginal, and
#'   the sign gives the direction of the skew. It describes the marginal
#'   rather than checking it, so it is not in the printed table: it is in
#'   `summary(fit)$diagnostics` and [diagnostics()], and `fit$sn` holds it
#'   with the other skew-normal parameters.
#' * **Volume correction.** `gamma1`, the slope added to the scanned
#'   log-heights, per posterior SD along the scan, for the changing volume of
#'   the other parameters (Jamil & Rue, 2026, Corollary 3.3). It is in
#'   `summary(fit)$diagnostics` and in the verbose output of the fit, not in
#'   the printed table, and it is not flagged.
#' * **Unscanned mass.** `unscanned_mass`, the mass each fitted skew-normal
#'   puts outside the scanned window (4 posterior SDs either side of the
#'   mode), where the marginal is extrapolated, as INLAvaan's `diagnostics()`
#'   reports it. A Gaussian marginal gives \eqn{2\Phi(-4) = 6.3 \times
#'   10^{-5}}; the larger it is, the more of the marginal is extrapolated.
#'   It is flagged above 0.05.
#' * **Tails.** `tails` is `FALSE` (and flagged) when the density at an end
#'   of the scan is still over 5% of its peak: the Laplace SD badly
#'   understates a heavy tail there, and the skew-normal extrapolates it.
#' * **Ridge bend.** Each parameter is scanned along the conditional mode
#'   path (CMP) of the Laplace Gaussian (Jamil & Rue, 2026, Lemma 3.1), a
#'   straight line that is a first-order approximation to a possibly curved
#'   ridge of high posterior density (Section 3.2.1). `ridge_bend` is the
#'   log-density, in nats, that the straight scan misses at \eqn{\pm 2}
#'   posterior SDs: the gain from one Newton step towards the conditional
#'   mode of the other parameters. A large value means the ridge bends away
#'   from the CMP, as it does for a regression coefficient when the noise
#'   scale is poorly determined at small n, and the marginal comes out too
#'   narrow. For a normal mean with an unknown SD, a ridge bend \eqn{b} makes
#'   the marginal SD too small by
#'   \eqn{1 - \sqrt{1 - 3b/4}}{1 - sqrt(1 - 3b/4)}, about \eqn{3b/8}. In
#'   other models this is a rough guide: on test models it was mostly within
#'   a factor of 1.5 of the true shortfall, above it in logistic and Poisson
#'   regressions and below it in a nonlinear regression. `ridge_bend` is
#'   flagged above 0.25, a shortfall of 10% by that formula (see the Accuracy
#'   section of [inla_vanilla()]). Without `grad`, a value below 0.1 is the
#'   gain along the direction in which the ridge bends, not the full one, so
#'   it can be a little low.
#' * **Mean gap.** `mean_gap`, the gap between the skew-normal mean and the
#'   VB-corrected mean, in posterior SDs. Both recover the leading,
#'   \eqn{O(n^{-1})} shift from the mode to the posterior mean, so they
#'   agree to \eqn{O(n^{-2})} (Jamil & Rue, 2026, Proposition 3.4). A gap
#'   signals that the higher-order terms of that expansion about the mode
#'   matter, or numerical error (Section 5.1). A gap above 0.1 SDs is
#'   flagged: the posterior is far from Gaussian along that parameter, and
#'   either approximation may be off.
#'
#' Every check flagged here but the ridge bend and the mean gap also raises
#' one warning at the end of the fit, of class
#' `inlavanilla_diagnostics_warning`, at the same level. The levels of the
#' mode shift, NMAD, unscanned mass, VB shift and Hessian condition number
#' are those of INLAvaan's fit-time warning; the VB settling and
#' heavy-tails checks are inlavanilla's own, as are the ridge bend and mean gap
#' flags. Every level is a package default, chosen so that a healthy fit stays
#' silent, and not a calibrated cut-off: a tripped check is a prompt to look
#' again, and silence is not a certificate of accuracy. In the simulations of
#' Jamil and Rue (2026, Section 4.4) the VB shift and NMAD track the loss of
#' accuracy, and the paper reports a calibration of the expected error against
#' them in its Supplementary Material.
#'
#' The table gives each value to two significant figures, as a tibble
#' prints numbers, with the flagged values in red where the console shows
#' colour. The status lines list every flagged parameter, worst first, with
#' its value (the heavy-tails line, a yes/no check, lists names only, in
#' parameter order); the warning lists at most three, as INLAvaan's does. With
#' `silent = TRUE` the warning is only recorded in `fit$warnings`.
#'
#' Printing the fit and its summary both open with a headline: the log
#' marginal likelihood, and whether the fit converged, with the iterations
#' of [stats::nlminb()] and the time the whole fit took. Converged means
#' that the computation reached its solution: both the mode check and the VB
#' check pass, so no further step at the mode or at the VB mean would move
#' a parameter by more than 0.1 posterior SDs. It says nothing of how well
#' the approximation fits the posterior, which the other checks judge. A
#' flagged one-step check is one of those: the solve that follows it stops
#' at a cap on its sweeps, and where it stops does not count against
#' convergence.
#' With `vb_correction = "full"` and no gradient a strongly skewed posterior
#' can read "Not converged: VB did not settle": the VB mean from `logpost`
#' values alone is then approximate, and supplying `grad` is the fix.
#' Printing the fit ends with a line for its warnings and one counting the
#' checks flagged here, each shown only when there are any.
#' `diagnostics(fit, type = "flagged")` returns the flagged parameters as a
#' data frame.
#' `vignette("diagnostics", package = "inlavanilla")` explains every check
#' with examples.
#'
#' With `vb_correction = "none"` there is no VB mean: the VB columns of
#' `summary(fit)$diagnostics` are `NA`, as INLAvaan's `diagnostics()` leaves
#' them, and are left out of the table. With `marginal_method = "gaussian"` there
#' are no scans, so the scan columns are `NA` and only the VB shift is shown.
#'
#' @param object An object of class `inla_vanilla`.
#' @param probs Probabilities for the reported quantiles.
#' @param transform Logical. Summarise the transformed parameters on their
#'   natural scale? Default `TRUE`. `FALSE` gives every parameter on the
#'   scale of `logpost`, whatever the fit was asked for.
#' @param ... Unused.
#'
#' @returns An object of class `summary.inla_vanilla`: a list with the summary
#'   table `table`, the transforms behind its natural-scale rows `transform`
#'   (`NULL` when there are none), the log marginal likelihood `logml` (and
#'   its Laplace part `logml_laplace`), the per-parameter diagnostics
#'   `diagnostics`, and details of the optimiser, the VB correction, the
#'   number of calls and the timing.
#'
#' @references
#' Jamil, H., & Rue, H. (2026). Approximate Bayesian inference for
#' structural equation models using integrated nested Laplace
#' approximations. *Psychometrika*. Advance online publication.
#' <https://doi.org/10.1017/psy.2026.10170>
#'
#' @seealso [diagnostics()] for the diagnostics as numbers, under INLAvaan's
#'   names, and [plot.inla_vanilla()] with `type = "sn_fit"` for the
#'   skew-normal fits.
#' @export
summary.inla_vanilla <- function(
  object,
  probs = c(0.025, 0.5, 0.975),
  transform = TRUE,
  ...
) {
  if (!is.numeric(probs) || any(!is.finite(probs) | probs <= 0 | probs >= 1)) {
    abort(
      "{.arg probs} must be probabilities strictly between 0 and 1."
    )
  }
  check_flag(transform, "transform")
  tr <- active_transforms(object, transform)
  structure(
    list(
      table = sn_summary(object$sn, probs = probs, transform = tr),
      transform = tr,
      logml = object$logml,
      logml_laplace = object$logml_laplace,
      diagnostics = object$diagnostics$marginals,
      optim = fit_optim(object),
      vb = object$diagnostics$vb,
      vb_method = vb_setting(object),
      version = object$version,
      counts = object$counts,
      timing = object$timing,
      marginal_method = method_setting(object),
      marginal_scan = scan_setting(object),
      fallback = object$fallback
    ),
    class = "summary.inla_vanilla"
  )
}

#' @export
print.summary.inla_vanilla <- function(x, digits = 3, ...) {
  cli::cat_rule(
    width = out_width(),
    left = header_title(x$version, "summary"),
    right = col_muted(method_label(is_gaussian(x), x$vb_method)),
    line_col = theme_colour("accent")
  )
  cli::cat_line()
  # The fit, then its parameters, then how far to trust them. The fit is the
  # headline of print(), then the parts of the log marginal likelihood and
  # what each stage cost.
  diag <- x$diagnostics
  gaussian <- is_gaussian(x)
  has_vb <- !is.null(x$vb)
  opt <- x$optim
  dg <- diagnostics_internal(opt, x$vb, diag)
  glob <- dg$global
  flags <- check_flags(dg, gaussian)
  tm <- x$timing
  cat_headline(x$logml, 3, flags, opt$iterations, tm[["total"]])
  if (has_vb) {
    cat_wrap(col_muted(
      "Laplace ",
      format(round(x$logml_laplace, 3), nsmall = 3),
      " + VB term ",
      format(signif(x$logml - x$logml_laplace, 2))
    ))
  }
  cat_wrap(col_muted(
    format_calls(
      x$counts[["logpost"]],
      x$counts[["grad"]],
      x$counts[["hess"]]
    ),
    ": mode ",
    format_time(tm[["laplace"]]),
    ", VB ",
    format_time(tm[["vb"]]),
    ", marginals ",
    format_time(tm[["marginals"]])
  ))
  cli::cat_line()

  cat_heading("Posterior marginals")
  cat_table(x$table, digits = digits, scale = x$table[, "SD"], rowid = TRUE)
  cli::cat_line()
  if (!is.null(x$transform)) {
    cat_transform_note(x$transform)
    cli::cat_line()
  }

  cat_heading("Diagnostics")
  # VB first, then the skew-normal checks in the order of their status
  # lines, ending with the comparison of the two means
  cols <- c(
    "vb_shift_sigma",
    "nmad",
    "unscanned_mass",
    "ridge_bend",
    "mean_gap"
  )
  heads <- c("VB shift", "NMAD", "Unscanned", "Ridge bend", "Mean gap")
  keep <- (has_vb | c(FALSE, TRUE, TRUE, TRUE, FALSE)) &
    (!gaussian | c(TRUE, FALSE, FALSE, FALSE, FALSE))
  if (any(keep)) {
    dtab <- as.matrix(diag[, cols[keep], drop = FALSE])
    colnames(dtab) <- heads[keep]
    flag <- param_flags(dg, gaussian)[, cols[keep], drop = FALSE]
    cat_table(dtab, digits = 2, flag = flag, rowid = TRUE)
    cli::cat_line()
  }

  # A status line per stage, and one "!" line for each flagged check, so that
  # the count in print() matches. Flagged lines list every flagged parameter,
  # worst first, through variables in `env` (see list_template()).
  env <- new.env(parent = environment())
  flagged_line <- function(check) {
    cat_status(
      "warn",
      problem_text(check, dg, env, inlavanilla_advice, n = Inf),
      .envir = env
    )
  }

  if (!flags[["mode"]]) {
    msm <- with_sd(glob[["mode_shift_max"]])
    cat_status(
      "ok",
      "Mode found in {opt$iterations} iteration{?s} (Newton step {msm})."
    )
  } else {
    listed <- flagged_list(
      env,
      "mode",
      dg,
      "mode_shift_sigma",
      warn_levels$mode_shift,
      Inf
    )
    cat_status(
      "warn",
      paste0(
        "Mode search stopped short ({.val {opt$message}}): Newton step > ",
        with_sd(warn_levels$mode_shift),
        " for ",
        listed,
        "."
      ),
      .envir = env
    )
  }

  if (flags[["grad_gap"]]) {
    flagged_line("grad_gap")
  } else if (!is.na(glob[["grad_gap_max"]])) {
    gap <- fmt_num(glob[["grad_gap_max"]])
    cat_status(
      "ok",
      "{.arg grad} matches {.arg logpost} at the mode (gap {gap})."
    )
  }

  if (flags[["hess_cond"]]) {
    flagged_line("hess_cond")
  } else if (glob[["npar"]] > 1) {
    hc <- glob[["hess_cond_cor"]]
    cat_status("ok", "Hessian condition number {fmt_num(hc)}, in SD units.")
  }

  if (has_vb) {
    how <- if (isTRUE(x$vb$fallback)) " (via the fallback optimiser)" else ""
    # Whether it settled, the VB half of converged, then the size of the
    # shift: a line for each that is flagged, or one line when neither is
    if (flags[["vb_step"]]) {
      listed <- flagged_list(
        env,
        "vbstep",
        dg,
        "vb_step_sigma",
        warn_levels$vb_step,
        Inf
      )
      cat_status(
        "warn",
        paste0(
          "VB correction did not settle in {x$vb$iterations} ",
          "iteration{?s}{how}: step > ",
          with_sd(warn_levels$vb_step),
          " for ",
          listed,
          "."
        ),
        .envir = env
      )
    }
    if (flags[["vb_check"]]) {
      # The check of the one step failed, and the VB equation was solved
      # instead. Where the solve stopped is reported, not judged.
      env$vbc_worst <- x$vb$check_worst
      env$vbc_shift <- with_sd(glob[["vb_shift_max"]])
      env$vbc_togo <- with_sd(glob[["vb_step_max"]])
      cat_status(
        "warn",
        paste0(
          "VB one-step check flagged, most of all in {.code {vbc_worst}}: ",
          "the posterior is far from Gaussian along the mean correction. ",
          "The VB equation was solved in {x$vb$iterations} iteration{?s}: ",
          "max shift {vbc_shift}, {vbc_togo} still to go."
        ),
        .envir = env
      )
    }
    if (!flags[["vb"]] && !flags[["vb_step"]] && !flags[["vb_check"]]) {
      max_shift <- with_sd(glob[["vb_shift_max"]])
      cat_status(
        "ok",
        if (isTRUE(x$vb$one_pass)) {
          "VB correction in one step: max shift {max_shift}."
        } else {
          "VB correction settled in {x$vb$iterations} iteration{?s}{how}: max shift {max_shift}."
        }
      )
    } else if (flags[["vb"]]) {
      listed <- flagged_list(
        env,
        "vbs",
        dg,
        "vb_shift_sigma",
        warn_levels$vb_shift,
        Inf
      )
      cat_status(
        "warn",
        paste0(
          "VB correction in {x$vb$iterations} iteration{?s}{how}: shift > ",
          with_sd(warn_levels$vb_shift),
          " for ",
          listed,
          "."
        ),
        .envir = env
      )
    }
  } else {
    cat_status("info", "No VB correction (vb_correction = \"none\").")
  }

  if (gaussian) {
    cat_status(
      "info",
      "Gaussian marginals: no scans, so no skew-normal checks."
    )
  } else {
    # One line for the checks that pass, with the largest value of each as
    # the table shows it, then a line for each that does not
    fmt_cell <- function(v) trimws(format_sigfig(v, 2)$plain)
    healthy <- c(
      if (!flags[["nmad"]]) {
        paste("NMAD", fmt_cell(glob[["nmad_max"]]))
      },
      if (!flags[["unscanned_mass"]]) {
        paste("unscanned mass", fmt_cell(glob[["unscanned_mass_max"]]))
      },
      # Over the straight scans only: the ridge bend of a parameter scanned
      # at its conditional modes is not a check of that scan
      if (!flags[["ridge_bend"]] && !all(scanned_laplace(dg))) {
        bends <- dg$param$ridge_bend[!scanned_laplace(dg)]
        paste("ridge bend", fmt_cell(max(bends)))
      },
      if (has_vb && !flags[["mean_gap"]]) {
        paste0("mean gap ", fmt_cell(glob[["mean_gap_max"]]), sd_unit())
      }
    )
    if (length(healthy) > 0L) {
      sn_ok <- paste(healthy, collapse = ", ")
      cat_status("ok", "Skew-normal fits: max {sn_ok}.")
    }
    for (check in c(
      "nmad",
      "unscanned_mass",
      "tails",
      "ridge_bend",
      "mean_gap"
    )) {
      if (flags[[check]]) {
        flagged_line(check)
      }
    }
    # How the scans were taken, when not by the default linear width term
    cat_scan(x, diag, env)
  }
  invisible(x)
}

# The status lines for the scans: how they were taken, when not with the
# default linear width term, and the parameters the TK fallback rescanned,
# with their ridge bends.
cat_scan <- function(x, diag, env) {
  scan <- x$marginal_scan
  if (!is.null(scan) && !is.na(scan) && scan != "linear") {
    how <- c(
      plain = "no width term",
      exact = "the exact width term along the conditional mode path",
      laplace = "Laplace (Tierney-Kadane), at the conditional modes"
    )[[scan]]
    cat_status(
      "info",
      paste0(
        "Scans: ",
        how,
        " ({.code marginal_scan = \"",
        scan,
        "\"})."
      )
    )
  }
  fb <- x$fallback
  if (length(fb) > 0L) {
    listed <- list_template(
      env,
      "fallback",
      fb,
      diag[fb, "ridge_bend"],
      n = Inf
    )
    cat_status(
      "info",
      paste0(
        "TK fallback (ridge bend > ",
        summary_levels$ridge_bend,
        "): rescanned at the conditional modes for ",
        listed,
        "."
      ),
      .envir = env
    )
  }
}

#' Posterior means of an INLAvanilla fit
#'
#' The posterior mean of each parameter, from its skew-normal marginal: the
#' `Mean` column of the fit's summary table. A parameter named for its scale
#' (`log_sigma`) is on its natural scale, under its natural name (`sigma`),
#' unless the fit was made with `transform = FALSE`; the others are on the
#' scale of `logpost`. These are the estimates INLAvaan's `coef()` gives. For
#' a fit with `marginal_method = "gaussian"` and no transformed parameters they are
#' the VB-corrected means, or, with `vb_correction = "none"`, the mode. The
#' joint posterior mode is `fit$mode`, and the VB-corrected mean `fit$mean_vb`,
#' both on the scale of `logpost`.
#'
#' @param object An object of class `inla_vanilla`.
#' @param ... Unused.
#'
#' @returns A named numeric vector, with one posterior mean per parameter.
#' @export
coef.inla_vanilla <- function(object, ...) {
  # Named by row, as indexing one row of a matrix drops the name
  stats::setNames(object$summary[, "Mean"], rownames(object$summary))
}

#' Plot an INLAvanilla fit
#'
#' By default (`type = "marg_pdf"`), draws the marginal density of each
#' parameter, with the Gaussian marginal of the Laplace approximation for
#' comparison. The vertical line marks the posterior mean. A parameter named
#' for its scale (`log_sigma`) is drawn on its natural scale, as `sigma`:
#' both densities are carried there by the change of variables, so the
#' Laplace curve is the density that a Gaussian `log_sigma` gives `sigma`.
#' For a fit with `marginal_method = "gaussian"` the marginals are Gaussian on the
#' scale of `logpost`: centred at the VB mean, or, with
#' `vb_correction = "none"`, the Laplace marginals themselves, drawn without a
#' second copy.
#'
#' `type = "sn_fit"` shows each skew-normal fit against the scan it was
#' fitted to, as INLAvaan's `plot(type = "sn_fit")` does. The x axis is the
#' scan coordinate, in posterior SDs from the mode (the Laplace SDs, from -4
#' to 4). "Raw" is the log-posterior along the scan and "Corrected" the same
#' with the volume correction `gamma1` added, each as a density scaled to a
#' peak of 1, and "Skew-normal fit" is the fitted skew-normal at the height
#' it was fitted at. The largest gap between the last two, as a fraction of
#' the peak, is the NMAD of [summary.inla_vanilla()]. `type = "sn_fit_log"`
#' draws the same on a base-10 log scale, which shows the tails. Both use the
#' scans kept in the fit, with no further calls of `logpost`, and need
#' skew-normal marginals. They show the scale the fit was made on, whatever
#' `transform`.
#'
#' @param x An object of class `inla_vanilla`.
#' @param pars Parameters to plot, by position or by name: the name in
#'   `init` or, for a transformed parameter, its natural-scale name. Defaults
#'   to all.
#' @param type The plot: `"marg_pdf"` (the default) for the marginal
#'   densities, `"sn_fit"` for each skew-normal fit against its scan, or
#'   `"sn_fit_log"` for the same on a log scale, as INLAvaan names them.
#' @param laplace Logical. Overlay the Laplace (Gaussian) marginals? Default
#'   `TRUE`; ignored when the marginals are the Laplace ones, and by the
#'   `"sn_fit"` plots.
#' @param transform Logical. Draw the transformed parameters on their natural
#'   scale? Default `TRUE`. `FALSE` draws every marginal on the scale of
#'   `logpost`. Ignored by the `"sn_fit"` plots.
#' @param ... Further graphical parameters passed to [graphics::plot()] for
#'   each panel, such as `xlab` or `main`; they replace the defaults (the
#'   parameter name as the title, no axis labels, and for `"marg_pdf"` no y
#'   axis).
#'
#' @returns `x`, invisibly.
#' @export
plot.inla_vanilla <- function(
  x,
  pars = NULL,
  type = c("marg_pdf", "sn_fit", "sn_fit_log"),
  laplace = TRUE,
  transform = TRUE,
  ...
) {
  type <- check_choice(type, c("marg_pdf", "sn_fit", "sn_fit_log"), "type")
  check_flag(laplace, "laplace")
  check_flag(transform, "transform")
  sn <- x$sn
  tr <- active_transforms(x, transform)
  idx <- if (is.null(pars)) seq_len(nrow(sn)) else pars
  if (is.character(idx)) {
    # By the name in logpost or, for a transformed parameter, its natural one
    known <- c(rownames(sn), x$transform$name)
    bad <- setdiff(idx, known)
    if (length(bad) > 0L) {
      abort("Unknown parameter{?s}: {.val {bad}}.")
    }
    idx <- (match(idx, known) - 1L) %% nrow(sn) + 1L
  }
  if (
    !is.numeric(idx) ||
      length(idx) == 0L ||
      anyNA(idx) ||
      any(idx < 1 | idx > nrow(sn))
  ) {
    abort("{.arg pars} must name or index parameters of the fit.")
  }
  if (type == "marg_pdf") {
    plot_marginals(x, idx, laplace, tr, ...)
  } else {
    if (is.null(x$scan)) {
      abort(c(
        "There are no scans to plot: the marginals are Gaussian
         ({.code marginal_method = \"gaussian\"}).",
        "i" = "Use {.code type = \"marg_pdf\"}, or fit with
               {.code marginal_method = \"skewnorm\"}."
      ))
    }
    plot_scans(x, idx, log = type == "sn_fit_log", ...)
  }
  invisible(x)
}

# Panels side by side, then in rows, one per parameter in `idx`, each drawn
# by `draw(j)`, with one legend for all of them in the outer margin at the
# top when `legend` (a list of arguments to legend()) is given.
plot_panels <- function(idx, draw, legend = NULL, mar = c(2.5, 1, 2, 1)) {
  # Setting `mfrow` resets `cex`, and so does restoring it: keep the caller's
  old_cex <- graphics::par("cex")
  # Wider than tall: panels side by side, then rows
  op <- graphics::par(
    mfrow = rev(grDevices::n2mfrow(length(idx))),
    mar = mar,
    oma = c(0, 0, if (is.null(legend)) 0 else 1.5, 0),
    mgp = c(2, 0.6, 0),
    las = 1
  )
  on.exit({
    graphics::par(op)
    graphics::par(cex = old_cex)
  })
  for (j in idx) {
    draw(j)
  }
  if (!is.null(legend)) {
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0))
    graphics::par(new = TRUE)
    graphics::plot.new()
    do.call(
      graphics::legend,
      c(list("top", horiz = TRUE, bty = "n", cex = 0.85, xpd = NA), legend)
    )
  }
}

# The marginal densities, with the Laplace marginals overlaid. A parameter
# with a transform in `tr` is drawn on its natural scale: both densities
# through natural_density(), on a grid that is even on that scale, with the
# line at the natural-scale mean.
plot_marginals <- function(x, idx, laplace, tr = NULL, ...) {
  sn <- x$sn
  col_sn <- "#C2410C"
  col_lap <- "#0F766E"
  label <- if (!is_gaussian(x)) {
    "Skew-normal"
  } else if (vb_setting(x) != "none") {
    "VB Gaussian"
  } else {
    # The marginals are the Laplace ones: nothing to overlay
    laplace <- FALSE
    "Laplace"
  }
  mom <- sn_moments(sn[, "xi"], sn[, "omega"], sn[, "alpha"])
  draw <- function(j) {
    lap_sd <- sqrt(x$cov[j, j])
    q_sn <- qsnorm(
      c(0.0005, 0.9995),
      sn[j, "xi"],
      sn[j, "omega"],
      sn[j, "alpha"]
    )
    q_lap <- stats::qnorm(c(0.0005, 0.9995), x$mode[j], lap_sd)
    lims <- if (laplace) range(q_sn, q_lap) else q_sn
    d_sn <- function(t) dsnorm(t, sn[j, "xi"], sn[j, "omega"], sn[j, "alpha"])
    d_lap <- function(t) stats::dnorm(t, x$mode[j], lap_sd)
    mean_j <- mom$mean[j]
    title <- rownames(sn)[j]
    if (!is.null(tr) && tr$transform[j] != "identity") {
      tf <- transform_dict[[tr$transform[j]]]
      lims <- tf$inverse(lims)
      theta_sn <- d_sn
      theta_lap <- d_lap
      d_sn <- function(t) natural_density(t, theta_sn, tf)
      d_lap <- function(t) natural_density(t, theta_lap, tf)
      mean_j <- if (tr$transform[j] == "log") {
        lognormal_moments(sn[j, "xi"], sn[j, "omega"], sn[j, "alpha"])$mean
      } else {
        natural_moments(
          sn[j, "xi"],
          sn[j, "omega"],
          sn[j, "alpha"],
          tf$inverse
        )$mean
      }
      title <- tr$name[j]
    }
    tt <- seq(lims[1], lims[2], length.out = 400)
    f_sn <- d_sn(tt)
    f_lap <- d_lap(tt)
    args <- utils::modifyList(
      list(
        x = tt,
        y = f_sn,
        type = "n",
        ylim = c(0, max(f_sn, if (laplace) f_lap) * 1.05),
        main = title,
        font.main = 1,
        xlab = "",
        ylab = "",
        yaxt = "n",
        bty = "n"
      ),
      list(...)
    )
    do.call(graphics::plot, args)
    graphics::polygon(
      c(tt, rev(tt)),
      c(f_sn, numeric(length(tt))),
      col = grDevices::adjustcolor(col_sn, 0.15),
      border = NA
    )
    graphics::lines(tt, f_sn, lwd = 2, col = col_sn)
    if (laplace) {
      graphics::lines(tt, f_lap, lty = 2, lwd = 1.5, col = col_lap)
    }
    graphics::segments(mean_j, 0, mean_j, d_sn(mean_j), col = col_sn, lty = 3)
  }
  legend <- if (laplace) {
    list(
      legend = c(label, "Laplace"),
      col = c(col_sn, col_lap),
      lty = c(1, 2),
      lwd = c(2, 1.5)
    )
  }
  plot_panels(idx, draw, legend)
}

# Each skew-normal fit against its scan, as INLAvaan's visual_debug() draws
# it: the raw and the corrected scan, each scaled to a peak of 1, and the
# fitted skew-normal on the scan coordinate, at the height it was fitted at
# (its logC). Scan points where the log-posterior is not finite were left
# out of the fit, and are left out here. On the log scale, values that are
# not positive are dropped.
plot_scans <- function(x, idx, log = FALSE, ...) {
  z <- x$scan$z
  sds <- sqrt(diag(x$cov))
  gamma1 <- x$diagnostics$marginals$gamma1
  labels <- c("Raw", "Corrected", "Skew-normal fit")
  cols <- c("gray60", "black", "red2")
  ltys <- c(1, 1, 2)
  scale_y <- function(v) {
    if (log) {
      v[v <= 0] <- NA
      log10(v)
    } else {
      v
    }
  }
  draw <- function(j) {
    raw <- x$scan$logpost[, j]
    # The width term added to the heights: the linear volume correction, or
    # the curve the fit kept for the other scans
    w <- if (is.null(x$scan$width)) gamma1[j] * z else x$scan$width[, j]
    ok <- is.finite(raw) & is.finite(w)
    zs <- z[ok]
    raw <- raw[ok]
    y <- raw + w[ok]
    zz <- seq(min(z), max(z), length.out = 201)
    fitted <- dsnorm(
      zz,
      (x$sn[j, "xi"] - x$mode[[j]]) / sds[[j]],
      x$sn[j, "omega"] / sds[[j]],
      x$sn[j, "alpha"],
      logC = x$scan$logC[[j]]
    )
    curves <- list(
      scale_y(exp(raw - max(raw))),
      scale_y(exp(y - max(y))),
      scale_y(fitted)
    )
    ylim <- range(unlist(curves), na.rm = TRUE)
    if (!log) {
      ylim <- c(0, ylim[2] * 1.05)
    }
    args <- utils::modifyList(
      list(
        x = range(z),
        y = ylim,
        type = "n",
        main = rownames(x$sn)[j],
        font.main = 1,
        xlab = "",
        ylab = "",
        bty = "n"
      ),
      list(...)
    )
    do.call(graphics::plot, args)
    xs <- list(zs, zs, zz)
    for (k in seq_along(curves)) {
      graphics::lines(
        xs[[k]],
        curves[[k]],
        col = cols[k],
        lty = ltys[k],
        lwd = 1.3
      )
    }
  }
  plot_panels(
    idx,
    draw,
    legend = list(legend = labels, col = cols, lty = ltys, lwd = 1.3),
    mar = c(2.5, 2.5, 2, 1)
  )
}

# Print a numeric matrix as an aligned table: bold column headers, plain row
# names. With `scale` (one value per row, such as the posterior SD), each row
# is printed to `digits` significant figures of its scale, so parameters on
# different scales each get a sensible number of decimals (see
# format_decimals()). Without it, each column is formatted as a tibble prints
# it (see format_sigfig()), to `digits` significant figures. Either way the
# decimal points line up. The cells where `flag` (a logical matrix like
# `tab`) is TRUE are red. With `rowid`, the rows are numbered in grey before
# their names, as a tibble numbers its rows.
cat_table <- function(
  tab,
  digits = 3,
  scale = NULL,
  flag = NULL,
  rowid = FALSE
) {
  cells <- styled <- matrix("", nrow(tab), ncol(tab))
  if (!is.null(scale)) {
    s <- abs(scale)
    dec <- ifelse(is.finite(s) & s > 0, digits - 1 - floor(log10(s)), digits)
    dec <- pmin(dec, 8)
  }
  for (j in seq_len(ncol(tab))) {
    col <- if (is.null(scale)) {
      format_sigfig(tab[, j], digits)
    } else {
      format_decimals(tab[, j], dec)
    }
    cells[, j] <- col$plain
    styled[, j] <- col$styled
  }
  if (!is.null(flag)) {
    styled[flag] <- col_fail(cells[flag])
  }
  rn <- rownames(tab)
  if (is.null(rn)) {
    rn <- rep("", nrow(tab))
  }
  cat_cells(cells, styled, colnames(tab), rn, rowid)
}

# The layout of cat_table(), for cells that are already formatted: `cells` is a
# character matrix of the plain cells and `styled` the same cells with their
# styling. Widths are worked out on the plain strings.
cat_cells <- function(cells, styled, heads, rn, rowid = FALSE) {
  widths <- pmax(nchar(heads), apply(nchar(cells), 2, max))
  rn <- formatC(rn, width = -max(nchar(rn)))
  rn_styled <- rn
  if (rowid) {
    ids <- formatC(seq_len(nrow(cells)), width = nchar(nrow(cells)))
    rn <- paste(ids, rn)
    rn_styled <- paste(col_muted(ids), rn_styled)
  }
  rw <- max(nchar(rn))
  pad <- function(s, w) {
    vapply(seq_along(s), function(i) formatC(s[i], width = w[i]), "")
  }
  # Right-align a styled cell by the width of its plain text
  pad_cells <- function(i, cols) {
    w <- widths[cols]
    paste0(strrep(" ", w - nchar(cells[i, cols])), styled[i, cols])
  }
  # Split the columns into blocks that fit the console width, as print() does
  # for a wide matrix
  avail <- out_width() - rw
  block <- integer(length(widths))
  b <- 1L
  used <- 0
  for (j in seq_along(widths)) {
    if (used > 0 && used + widths[j] + 2 > avail) {
      b <- b + 1L
      used <- 0
    }
    block[j] <- b
    used <- used + widths[j] + 2
  }
  for (b in unique(block)) {
    cols <- block == b
    if (b > 1) {
      cli::cat_line()
    }
    cli::cat_line(
      strrep(" ", rw),
      paste0(
        "  ",
        cli::style_bold(pad(heads[cols], widths[cols])),
        collapse = ""
      )
    )
    for (i in seq_len(nrow(cells))) {
      cli::cat_line(
        rn_styled[i],
        paste0("  ", pad_cells(i, cols), collapse = "")
      )
    }
  }
}

# Format a numeric column as the pillar package prints a tibble's: `sigfig`
# significant figures for each number, every digit before the decimal point
# kept, and a decimal digit dropped only where the number has no more (so 1.5
# and 0.33 but 0.30 for 0.3001). A number rounded to a whole one keeps its
# point ("123."). The decimal points line up. A column wider than 13
# characters is printed in scientific notation instead. Returns the plain
# cells, padded to one width, and the same cells styled: the leading zeros
# of a number below 1 and the digits past the significant ones are grey.
format_sigfig <- function(x, sigfig = 3) {
  n <- length(x)
  neg <- ifelse(!is.na(x) & x < 0, "-", "")
  lhs <- rhs <- lhs_grey <- character(n)
  for (k in seq_len(n)) {
    ax <- abs(x[k])
    if (!is.finite(ax)) {
      neg[k] <- ""
      lhs[k] <- format(x[k])
      next
    }
    if (ax == 0) {
      lhs[k] <- "0"
      next
    }
    expo <- floor(log10(ax))
    # Decimals for `sigfig` figures, fewer where the number has no more
    rhs_digits <- max(sigfig - 1 - expo, 0)
    while (rhs_digits > 0) {
      v <- ax * 10^(rhs_digits - 1)
      if (abs(v - round(v)) > sqrt(.Machine$double.eps) * max(1, v)) {
        break
      }
      rhs_digits <- rhs_digits - 1
    }
    r <- signif(ax, max(sigfig, expo + 1))
    s <- formatC(r, format = "f", digits = rhs_digits)
    if (rhs_digits == 0 && r != ax) {
      s <- paste0(s, ".")
    }
    parts <- regmatches(s, regexpr("\\.", s), invert = TRUE)[[1]]
    lhs[k] <- parts[1]
    rhs[k] <- if (length(parts) > 1) paste0(".", parts[2]) else ""
  }
  plain_num <- paste0(neg, lhs, rhs)
  if (max(nchar(plain_num)) > 13) {
    expo <- ifelse(is.finite(x) & x != 0, floor(log10(abs(x))), 0)
    mant <- trimws(formatC(x / 10^expo, format = "fg", digits = sigfig))
    plain_num <- ifelse(is.finite(x), paste0(mant, "e", expo), format(x))
    plain <- formatC(plain_num, width = max(nchar(plain_num)))
    return(list(plain = plain, styled = plain))
  }
  align_digits(neg, lhs, rhs, sigfig)
}

# Format a numeric column with each number to its own precision, as cat_table()
# does for the posterior summaries: `decimals` (one per number) is the place of
# the last significant digit, 2 for hundredths and -1 for tens. Each number
# gets that many decimals, or none where `decimals` is negative, and is laid
# out as format_sigfig() lays out a column: decimal points lined up, leading
# zeros grey, and the integer digits past the last significant one grey too,
# though never the first. A number that rounds to zero prints as zero, never
# "-0.000".
format_decimals <- function(x, decimals) {
  n <- length(x)
  decimals <- rep_len(decimals, n)
  neg <- lhs <- rhs <- character(n)
  n_plain <- rep(Inf, n)
  for (k in seq_len(n)) {
    if (!is.finite(x[k])) {
      lhs[k] <- format(x[k])
      next
    }
    dec <- max(decimals[k], 0)
    r <- round(x[k], dec)
    if (r < 0) {
      neg[k] <- "-"
    }
    parts <- strsplit(formatC(abs(r), format = "f", digits = dec), ".", TRUE)
    lhs[k] <- parts[[1]][1]
    rhs[k] <- if (dec > 0) paste0(".", parts[[1]][2]) else ""
    if (decimals[k] < 0) {
      n_plain[k] <- max(nchar(lhs[k]) + decimals[k], 1)
    }
  }
  align_digits(neg, lhs, rhs, n_plain)
}

# Lay out a column of numbers split into sign, integer digits and decimals
# (with their point), as pillar does: the decimal points line up, with the
# integer parts right-aligned and the decimals left-aligned. Returns the plain
# cells, padded to one width, and the same cells styled: grey for "0.00"
# before the first significant digit of a number below 1 (a zero stays
# plain), and for the integer digits past the first `n_plain` (one value, or
# one per number).
align_digits <- function(neg, lhs, rhs, n_plain) {
  n <- length(lhs)
  n_plain <- rep_len(n_plain, n)
  int <- paste0(neg, lhs)
  pad_l <- strrep(" ", max(nchar(int)) - nchar(int))
  pad_r <- strrep(" ", max(nchar(rhs)) - nchar(rhs))
  plain <- paste0(pad_l, int, rhs, pad_r)
  grey <- col_muted
  styled <- character(n)
  for (k in seq_len(n)) {
    if (lhs[k] == "0" && grepl("[1-9]", rhs[k])) {
      lead <- regmatches(rhs[k], regexpr("^\\.0*", rhs[k]))
      body <- paste0(
        neg[k],
        grey(paste0("0", lead)),
        substring(rhs[k], nchar(lead) + 1)
      )
    } else if (grepl("^[0-9]+$", lhs[k]) && nchar(lhs[k]) > n_plain[k]) {
      body <- paste0(
        neg[k],
        substring(lhs[k], 1, n_plain[k]),
        grey(substring(lhs[k], n_plain[k] + 1)),
        rhs[k]
      )
    } else {
      body <- paste0(neg[k], lhs[k], rhs[k])
    }
    styled[k] <- paste0(pad_l[k], body, pad_r[k])
  }
  list(plain = plain, styled = styled)
}

# The headline of print() and summary(): the log marginal likelihood, to
# `digits` decimals, and whether the fit converged. Converged means that both
# convergence checks pass: no further Newton step at the mode, and no further
# fixed-point step at the VB mean, would move a parameter by more than 0.1
# posterior SDs. The iterations are the mode search's, and the time is the
# whole fit's. On one line, or on two when that does not fit.
cat_headline <- function(logml, digits, flags, iterations, secs) {
  value <- paste0(
    cli::style_bold("Log marginal likelihood: "),
    col_accent(format(round(logml, digits), nsmall = digits))
  )
  its <- plural(iterations, "iteration")
  conv <- if (flags[["mode"]]) {
    col_warn(paste("Not converged after", its))
  } else if (flags[["vb_step"]]) {
    col_warn("Not converged: VB did not settle")
  } else {
    paste("Converged in", its)
  }
  conv <- paste0(conv, " (", format_time(secs), ")")
  sep <- if (cli::is_utf8_output()) " \u00b7 " else " | "
  line <- paste0(value, sep, conv)
  if (cli::ansi_nchar(line) <= out_width()) {
    cli::cat_line(line)
  } else {
    cat_wrap(value, exdent = 2)
    cat_wrap(conv, exdent = 2)
  }
}

# A section heading, as cli's level-two headings look ("-- Title --", drawn
# with box-drawing lines), and a blank line under it.
cat_heading <- function(title) {
  line <- col_accent(strrep(cli::symbol$line, 2))
  cli::cat_line(line, " ", cli::style_bold(title), " ", line)
  cli::cat_line()
}

cat_status <- function(type, msg, .envir = parent.frame()) {
  sym <- switch(
    type,
    ok = col_ok(cli::symbol$tick),
    warn = col_warn("!"),
    fail = col_fail(cli::symbol$cross),
    info = col_accent(cli::symbol$info)
  )
  cat_wrap(paste(sym, cli::format_inline(msg, .envir = .envir)), exdent = 2)
}

# Write a line wrapped to out_width(), with continuation lines indented by
# `exdent` spaces.
cat_wrap <- function(text, exdent = 0) {
  cli::cat_line(cli::ansi_strwrap(text, width = out_width(), exdent = exdent))
}

# Whether a fit has Gaussian marginals (marginal_method = "gaussian").
is_gaussian <- function(x) {
  identical(method_setting(x), "gaussian")
}

# The marginal method of a fit or its summary, "skewnorm" or "gaussian". A fit
# made up to 26.12.04 has it as `marginals`. The names are matched exactly:
# `$` would take `marginals` for a partial name.
method_setting <- function(x) {
  if (is.null(x[["marginal_method"]])) {
    x[["marginals"]]
  } else {
    x[["marginal_method"]]
  }
}

# The left of the headers of print() and summary(): the package, the version
# that made the fit, and what is shown ("INLAvanilla v26.11.23 summary"). A fit
# from before the version was stored has none, and the title goes without.
header_title <- function(version, what = NULL) {
  paste(
    c(
      cli::style_bold("INLAvanilla"),
      if (!is.null(version)) paste0("v", as.character(version)),
      if (!is.null(what)) cli::style_bold(what)
    ),
    collapse = " "
  )
}

# The approximation, as the headers of print() and summary() name it: the
# marginals, and the VB method when the correction ran. Gaussian marginals are
# those of the Laplace approximation (centred at the VB mean with VB).
method_label <- function(gaussian, vb) {
  paste0(
    if (gaussian) "Laplace" else "Skew-normal",
    switch(vb, onestep = " + one-step VB", full = " + full VB", none = "")
  )
}

# The scan of a fit, "linear", "exact", "laplace" or "plain", or NA for
# Gaussian marginals. A fit made before 26.11.24 has it as `width`, with its
# old values.
scan_setting <- function(x) {
  scan <- x[["marginal_scan"]]
  if (is.null(x[["vb_correction"]]) && !is.null(x[["width"]])) {
    scan <- unname(c(trace = "linear", cmp = "exact", tk = "laplace")[
      x[["width"]]
    ])
  }
  scan
}

# The VB method of a fit, "onestep", "full" or "none". A fit made before
# 26.11.24 has it as `vb`, with "off" for "none". The names are matched
# exactly: `$` would take `vb` for `vb_correction`.
vb_setting <- function(x) {
  vb <- x[["vb_correction"]]
  if (is.null(vb)) {
    vb <- x[["vb"]]
    if (identical(vb, "off")) {
      vb <- "none"
    }
  }
  vb
}
