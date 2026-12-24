# The diagnostics() generic and its methods, and the fit-time warning. The
# checks themselves are in R/vanilla-diagnostics.R.

# The wording of the diagnostics for inla_vanilla(), in its own arguments (see
# advice_entries in R/vanilla-diagnostics.R), and the vignette that explains
# them
inlavanilla_advice <- list(
  grad_gap = "{.arg grad} does not match {.arg logpost}",
  no_grad = "supply {.arg grad} if you can",
  vb_none = "{.code vb_correction = \"none\"}",
  mode_limit = paste0(
    "Raise {.code mode_maxit} or {.code mode_maxeval} in ",
    "{.fn vanilla_control}."
  ),
  mode_retry = "Try other starting values, or supply {.arg grad}.",
  funnel = paste0(
    "Random effects in {.arg logpost} whose scale can run to zero do this ",
    "(a funnel): integrate them out of {.arg logpost}."
  ),
  weak_id = paste0(
    "Check that the data or the prior identify every parameter of ",
    "{.arg logpost}."
  ),
  vignette = "{.code vignette(\"diagnostics\", package = \"inlavanilla\")}"
)

# One warning, of class inlavanilla_diagnostics_warning, when any check is
# off; FALSE (invisibly) when none is.
warn_diagnostics <- function(dg, gaussian, has_grad = TRUE) {
  problems <- diagnostic_problems(dg, gaussian, has_grad, inlavanilla_advice)
  if (length(problems) == 0L) {
    return(invisible(FALSE))
  }
  env <- attr(problems, "envir")
  env$n_issues <- sum(names(problems) == "x")
  warn(
    c(
      "Fit diagnostics flagged {n_issues} potential issue{?s}:",
      problems,
      "i" = paste0(
        "List what is flagged with ",
        "{.code diagnostics(fit, type = \"flagged\")}; ",
        inlavanilla_advice$vignette,
        " explains each check."
      )
    ),
    class = "inlavanilla_diagnostics_warning",
    .envir = env
  )
  invisible(TRUE)
}

#' Diagnostics of an INLAvanilla fit
#'
#' @description
#' The checks of each stage of the approximation, as numbers: a summary of the
#' whole fit, a table with one row per parameter, or that table for the flagged
#' parameters alone. They are the checks of INLAvaan's `diagnostics()`, in the same
#' order and under the same names, two of them under the names INLAvaan will use
#' from its version 0.4.0 (`hess_cond_cor`, and `unscanned_mass` for its
#' `scan_end_mass`), followed by inlavanilla's own. The fit-time warning and the
#' flags of [summary.inla_vanilla()] are computed from the same numbers, and
#' [summary.inla_vanilla()] explains each check and the level at which it is
#' flagged.
#'
#' Jamil and Rue (2026) use the VB shift and NMAD as fit diagnostics
#' (Sections 3.1 and 4.4), and the gap between the skew-normal and VB means
#' (`mean_gap`) as an internal check (Section 5.1). The mode shift, the
#' Hessian condition number and the unscanned mass come from INLAvaan's
#' `diagnostics()`, not from the paper. `grad_gap`, `vb_step_sigma`, `tails`
#' and `ridge_bend` are inlavanilla's own.
#'
#' @details
#' A posterior SD here is the Laplace SD at the mode,
#' \eqn{s_j = \sqrt{\Sigma_{jj}}}{s_j = sqrt(Sigma_jj)}, as in INLAvaan; it
#' is not the SD column of the summary table, which is the skew-normal's.
#' Values that a fit did not compute are `NA`: the VB quantities with
#' `vb_correction = "none"`, the scan quantities with `marginal_method = "gaussian"`,
#' and `grad_gap` without `grad`.
#'
#' **Global diagnostics** (`type = "global"`), a named numeric vector:
#' * `npar`: the number of parameters.
#' * `converged`: 1 if [stats::nlminb()] reported convergence (return code
#'   0), 0 otherwise, as INLAvaan defines it. No check uses it: without a
#'   gradient `nlminb()` can report false convergence at an accurate mode.
#'   `mode_shift_max` checks the mode instead.
#' * `iterations`: the iterations of `nlminb()`, the total over both runs if
#'   it was restarted.
#' * `grad_inf`, `grad_inf_rel`, `grad_l2`: the largest absolute value, the
#'   largest relative value and the Euclidean norm of `grad` (see below).
#'   They depend on the scale of each parameter.
#' * `mode_shift_max`: the largest `mode_shift_sigma`. Unlike the gradient
#'   norms it is scale-free. It should be close to 0.
#' * `hess_cond`: the condition number of the Hessian at the mode, the ratio
#'   of the largest to the smallest eigenvalue of the Laplace covariance, as
#'   INLAvaan defines it. It depends on the units of the parameters: posterior
#'   SDs of 1e-3 and 1e3 alone make it 1e12.
#' * `hess_cond_cor`: the same with each parameter in its own posterior-SD
#'   units, the ratio of the largest to the smallest eigenvalue of the
#'   posterior correlation matrix. It is free of units. Large values mean that
#'   some combination of the parameters is weakly identified, and the fit
#'   warns above \eqn{10^8}.
#' * `vb_applied`: 1 if the VB correction ran, 0 otherwise.
#' * `vb_shift_max`: the largest absolute `vb_shift_sigma`.
#' * `vb_kld_global`: the Kullback-Leibler divergence between the Laplace
#'   Gaussian and its VB-shifted copy,
#'   \eqn{\frac12 \delta^\top H \delta}{delta' H delta / 2}, which is also
#'   the VB term of the log marginal likelihood.
#' * `kld_max`, `kld_mean`: the largest and the mean `kld`.
#' * `nmad_max`, `nmad_mean`: the largest and the mean `nmad`.
#' * `unscanned_mass_max`: the largest `unscanned_mass`.
#'
#' and then inlavanilla's own:
#' * `grad_gap_max`: the largest `grad_gap`. It should be close to 0.
#' * `vb_fallback`: 1 if the VB fixed-point iteration handed over to the
#'   fallback optimiser, 0 otherwise. Like INLAvaan, inlavanilla records it
#'   but flags nothing: the fallback is a route of the solver, not a measure
#'   of the approximation.
#' * `vb_step_max`: the largest `vb_step_sigma`. Like `mode_shift_max` it
#'   should be close to 0.
#' * `vb_lhat`, `vb_j0`, `vb_j1`: the check of a one-step correction, from a
#'   second sweep at the step. One step is the first iterate of a fixed-point
#'   map, and holds only where that map is a contraction. `vb_lhat` is the
#'   size of the residual of the VB equation at the step over its size at the
#'   mode, which is the contraction ratio of the map over the step. `vb_j0`
#'   and `vb_j1` are the slope of the map along the step, at the mode and at
#'   the step. The check passes when `vb_lhat` is below 1 and both slopes lie
#'   between -1 and 1. A value that is not finite fails it. They are the same
#'   quantities with and without a gradient: a sweep is 2m + 1 gradients with
#'   one, and a Stein pass on values of `logpost` without one, when the
#'   slopes come from differences of `logpost`. `NA` with
#'   `vb_correction = "full"`, and when the step was below `vb_tol` in every
#'   parameter, which is too small to check.
#' * `vb_solve`: 1 if that check failed, 0 if it passed, `NA` if it did not
#'   run. After a failed check the fit solves the VB equation on the same
#'   sweeps, capped at `vb_budget` (2) times the calls that the mode and
#'   Hessian took over 2m + 1
#'   (see "The VB correction" in [inla_vanilla()]), and raises a warning of
#'   its own: the posterior is far from Gaussian along the mean correction,
#'   whether or not the solve converged.
#' * `mean_gap_max`: the largest absolute `mean_gap`.
#' * `ridge_bend_max`: the largest `ridge_bend`.
#' * `n_heavy_tails`: the number of parameters whose `tails` is `FALSE`.
#'
#' **Per-parameter diagnostics** (`type = "param"`), a data frame:
#' * `names`: the parameter.
#' * `grad`: the gradient of minus the log-posterior at the mode, as INLAvaan
#'   reports it: from `grad` when the fit has one, and otherwise from central
#'   differences of `logpost` a thousandth of a posterior SD apart. It
#'   should be close to 0.
#' * `grad_abs`: its absolute value.
#' * `grad_rel`: `grad_abs / (abs(par) + 1e-6)`, with `par` the VB mean (the
#'   mode when `vb_correction = "none"`), as in INLAvaan.
#' * `mode_shift_sigma`: the Newton step at the mode, in posterior SDs,
#'   \eqn{|(\Sigma g)_j| / s_j} with \eqn{g} the gradient. It should be
#'   close to 0.
#' * `kld`: the Kullback-Leibler divergence between the Laplace Gaussian
#'   marginal and its VB-shifted copy,
#'   \eqn{\delta_j^2 / (2\Sigma_{jj})}{delta_j^2 / (2 Sigma_jj)} =
#'   `vb_shift_sigma^2 / 2`. It is a function of the VB shift alone, and
#'   says nothing about the skew-normal fit.
#' * `vb_shift`: the VB shift of the mean, \eqn{\delta_j}, the VB mean minus
#'   the mode, on the scale of `logpost`.
#' * `vb_shift_sigma`: the same in posterior SDs.
#' * `nmad`: the NMAD of the skew-normal fit.
#' * `alpha`: the shape of the fitted skew-normal marginal.
#' * `unscanned_mass`: the mass the fitted skew-normal puts beyond the
#'   scanned window.
#'
#' and then inlavanilla's own:
#' * `grad_gap`: how far a supplied `grad` is from `logpost` at the mode: the
#'   larger of the difference in slope per conditional posterior SD (about how
#'   far it moves the mode, in SDs) and half the relative difference in
#'   curvature (about the relative error it makes in an SD), the curvature being
#'   that of the Hessian at the mode, the supplied `hess` when there is one. It
#'   comes from central differences of `logpost` at the mode, up to a posterior
#'   SD or so apart: without `hess` the fit takes them anyway, so it costs no
#'   calls, and with `hess` it takes them for this check alone, at steps set
#'   from the diagonal of `hess`, about 2m `logpost` calls (see "Gradients and
#'   Hessians" in [inla_vanilla()]). It
#'   should be close to 0, and is flagged above 0.1.
#' * `vb_step_sigma`: the step still to go at the VB mean, in posterior SDs:
#'   the fixed-point step there, the Newton step of the VB stationarity
#'   condition, as `mode_shift_sigma` is for the mode. After the fallback
#'   optimiser it is taken where the optimiser landed. On the fixed-point
#'   path it is the last step taken, which bounds the next, unless that step
#'   was 0.1 or more (a `vb_tol` above 0.1), when it is taken afresh. It
#'   should be close to 0 (`Inf` where the step is not finite). It is `NA`
#'   after a one-step correction, which has no step still to go. When the
#'   check of a one-step correction failed (`vb_solve`), it is the step still
#'   to go where the solve stopped, at its convergence or at its cap on the
#'   sweeps. That value is recorded and not flagged, since the cap is not a
#'   setting.
#' * `mean_gap`, `gamma1`, `tails` and `ridge_bend`, which
#'   [summary.inla_vanilla()] describes.
#'
#' **Flagged parameters** (`type = "flagged"`), a data frame with a row for each
#' parameter that [summary.inla_vanilla()] flags, in the order of `init`: the
#' rows and columns of `type = "param"` that have a flag. Printed, the flagged
#' values are bold, or have a star where the output has no styling, and a line
#' below gives the level of each check. When `hess_cond_cor` or `vb_solve`, the
#' checks of the whole fit, is flagged, it is a column too, with its value in a
#' last row whose `names` is `NA`. A `ridge_bend` is `NA` for a parameter
#' scanned with `marginal_scan = "laplace"`, where it is not a check. A fit
#' with no flags gives no rows.
#'
#' Some of INLAvaan's diagnostics are left out. `nsamp` counts posterior
#' draws, which [sampling()] makes on demand rather than during the fit.
#' `grad_num` and `grad_diff` compare an analytic gradient with finite
#' differences at the mode, which would take further calls; `grad_gap` makes
#' that comparison from differences the fit has already taken. `vb_mcse_max`,
#' `vb_mcse_mean` and `vb_mcse_sigma` estimate the quadrature error of
#' INLAvaan's Sobol points, and the cubature rule of inlavanilla is
#' deterministic (INLAvaan gives `NA` for its own deterministic rule).
#'
#' INLAvaan also exports a `diagnostics()` generic, an S4 one. When both
#' packages are attached, the one attached last masks the other. With
#' inlavanilla attached last, its `diagnostics()` passes an INLAvaan fit on
#' to INLAvaan's. With INLAvaan attached last, call
#' `inlavanilla::diagnostics(fit)` for an inlavanilla fit.
#'
#' @param object An object of class `inla_vanilla`.
#' @param type `"global"` (the default) for the diagnostics of the whole fit,
#'   `"param"` for those of each parameter, or `"flagged"` for the flagged
#'   parameters and checks alone.
#' @param ... Unused.
#'
#' @returns For `type = "global"`, a named numeric vector of class
#'   `inla_vanilla_diagnostics`. For `type = "param"`, a data frame of class
#'   `inla_vanilla_diagnostics_param`. Their `print()` methods use
#'   INLAvaan's formats. For `type = "flagged"`, a data frame of class
#'   `inla_vanilla_diagnostics_flagged`.
#'
#' @references
#' Jamil, H., & Rue, H. (2026). Approximate Bayesian inference for
#' structural equation models using integrated nested Laplace
#' approximations. *Psychometrika*. Advance online publication.
#' <https://doi.org/10.1017/psy.2026.10170>
#'
#' @seealso [summary.inla_vanilla()] for what each check means and when it is
#'   flagged, and [plot.inla_vanilla()] with `type = "sn_fit"` for the
#'   skew-normal fits themselves.
#'
#' @examples
#' set.seed(1)
#' y <- rnorm(30, mean = 5, sd = 2)
#' logpost <- function(theta) {
#'   sum(dnorm(y, theta[["mu"]], exp(theta[["log_sigma"]]), log = TRUE)) +
#'     dnorm(theta[["mu"]], 0, 10, log = TRUE) +
#'     dnorm(theta[["log_sigma"]], 0, 2, log = TRUE)
#' }
#' fit <- inla_vanilla(logpost, c(mu = 0, log_sigma = 0), silent = TRUE)
#'
#' # The whole fit
#' diagnostics(fit)
#'
#' # One row per parameter
#' diagnostics(fit, type = "param")
#'
#' # The flagged parameters alone: with four observations, the ridge of the mean
#' # bends and the tails of the SD are heavy
#' y <- y[1:4]
#' fit <- inla_vanilla(logpost, c(mu = 0, log_sigma = 0), silent = TRUE)
#' diagnostics(fit, type = "flagged")
#' @export
diagnostics <- function(object, ...) {
  UseMethod("diagnostics")
}

#' @rdname diagnostics
#' @export
diagnostics.default <- function(object, ...) {
  # INLAvaan's diagnostics() is an S4 generic: pass its fits on to it when it
  # is loaded, so that attaching inlavanilla after INLAvaan does not break it
  inlavaan <- if (isS4(object)) inlavaan_diagnostics()
  if (!is.null(inlavaan)) {
    return(inlavaan(object, ...))
  }
  abort(
    "There is no {.fn diagnostics} method for {.obj_type_friendly {object}}."
  )
}

# INLAvaan's diagnostics() generic when INLAvaan is loaded, or NULL.
inlavaan_diagnostics <- function() {
  if (isNamespaceLoaded("INLAvaan")) {
    getExportedValue("INLAvaan", "diagnostics")
  }
}

#' @rdname diagnostics
#' @export
diagnostics.inla_vanilla <- function(
  object,
  type = c("global", "param", "flagged"),
  ...
) {
  type <- check_choice(type, c("global", "param", "flagged"), "type")
  dg <- diagnostics_internal(
    fit_optim(object),
    object$diagnostics$vb,
    object$diagnostics$marginals,
    pars = object$mean_vb
  )
  if (type == "flagged") {
    return(flagged_params(dg, is_gaussian(object)))
  }
  dg[[type]]
}

# The levels of the checks, in the order of check_flags() and under their names
# in diagnostics_internal(). The yes-or-no checks have none.
flag_levels <- function() {
  c(
    grad_gap = warn_levels$grad_gap,
    mode_shift_sigma = warn_levels$mode_shift,
    vb_step_sigma = warn_levels$vb_step,
    vb_solve = NA_real_,
    hess_cond_cor = warn_levels$hess_cond,
    vb_shift_sigma = warn_levels$vb_shift,
    nmad = warn_levels$nmad,
    unscanned_mass = warn_levels$unscanned_mass,
    tails = NA_real_,
    ridge_bend = summary_levels$ridge_bend,
    mean_gap = summary_levels$mean_gap
  )
}

# The flagged parameters as a data frame: the rows and columns of dg$param in
# which param_flags() has a flag, so that it agrees with print() and summary().
# A flagged check of the whole fit adds a last row, with NA for its name, so
# that a flagged fit always has a row. A ridge bend that is not a check, that
# of a parameter scanned at its conditional modes, becomes NA, so the flagged
# cells can be told from the values alone (see flagged_cells()).
flagged_params <- function(dg, gaussian) {
  by_param <- param_flags(dg, gaussian)
  by_check <- check_flags(dg, gaussian)
  whole_fit <- c(
    vb_solve = by_check[["vb_check"]],
    hess_cond_cor = by_check[["hess_cond"]]
  )
  whole_fit <- names(whole_fit)[whole_fit]
  p <- as.data.frame(unclass(dg$param))
  p$ridge_bend[scanned_laplace(dg)] <- NA
  cols <- colnames(by_param)[colSums(by_param) > 0]
  out <- p[rowSums(by_param) > 0, c("names", cols), drop = FALSE]
  if (length(whole_fit) > 0L) {
    out[whole_fit] <- rep(NA_real_, nrow(out))
    last <- out[NA_integer_, , drop = FALSE]
    last[whole_fit] <- as.list(dg$global[whole_fit])
    out <- rbind(out, last)
  }
  out <- out[c("names", intersect(names(flag_levels()), names(out)))]
  rownames(out) <- NULL
  class(out) <- c("inla_vanilla_diagnostics_flagged", "data.frame")
  out
}

# Which cells of a flagged_params() table are flagged: a logical matrix with a
# column per check. It reads the values, so it also holds for some of the rows
# or columns of the table.
flagged_cells <- function(x) {
  checks <- setdiff(names(x), "names")
  out <- vapply(
    checks,
    function(check) {
      value <- x[[check]]
      switch(
        check,
        tails = value %in% FALSE,
        vb_solve = value %in% 1,
        check_ran(value) & off_level(abs(value), flag_levels()[[check]])
      )
    },
    logical(nrow(x))
  )
  matrix(out, nrow(x), length(checks), dimnames = list(NULL, checks))
}

# The parts of a printed flagged_params() table: the row names, the cells as
# text, which of them are flagged, and what each column is flagged for. NULL
# for a table with other columns, which prints as a data frame.
flagged_text <- function(x, digits) {
  checks <- setdiff(names(x), "names")
  levels <- flag_levels()
  if (!"names" %in% names(x) || !all(checks %in% names(levels))) {
    return(NULL)
  }
  cells <- vapply(
    checks,
    function(check) {
      value <- x[[check]]
      text <- switch(
        check,
        tails = ifelse(value, "ok", "heavy"),
        hess_cond_cor = vapply(value, fmt_num, ""),
        vb_solve = as.character(value),
        format_sigfig(value, digits)$plain
      )
      ifelse(check_ran(value), text, "")
    },
    character(nrow(x))
  )
  size <- ifelse(
    checks %in% c("vb_shift_sigma", "mean_gap"),
    paste0("|", checks, "|"),
    checks
  )
  why <- paste(size, ">", vapply(levels[checks], fmt_num, ""))
  why[checks == "tails"] <- "heavy tails"
  why[checks == "vb_solve"] <- "vb_solve = 1"
  list(
    names = ifelse(is.na(x$names), "(whole fit)", x$names),
    cells = matrix(cells, nrow(x), length(checks)),
    flag = flagged_cells(x),
    checks = checks,
    why = why
  )
}

# The diagnostics of the mode search of a fit. A fit saved before 26.11.24
# has one condition number, the scale-free one, under the name `hess_cond`:
# it becomes `hess_cond_cor`, and `hess_cond` is the raw one of the
# covariance, as in newer fits.
fit_optim <- function(object) {
  optim <- object$diagnostics$optim
  if (!is.null(optim) && is.null(optim$hess_cond_cor)) {
    optim$hess_cond_cor <- optim$hess_cond
    ev <- eigen(object$cov, symmetric = TRUE, only.values = TRUE)$values
    optim$hess_cond <- if (min(ev) > 0) max(ev) / min(ev) else Inf
  }
  optim
}

# Printed as INLAvaan prints its diagnostics: counts as integers, the
# gradient norms and the quantities that span orders of magnitude in
# scientific notation, and the rest to four decimals.
#' @export
print.inla_vanilla_diagnostics <- function(x, ...) {
  nm <- names(x)
  int_names <- c(
    "npar",
    "converged",
    "iterations",
    "vb_applied",
    "vb_fallback",
    "vb_solve",
    "n_heavy_tails"
  )
  sci_names <- c(
    "hess_cond",
    "hess_cond_cor",
    "mode_shift_max",
    "unscanned_mass_max",
    "vb_step_max"
  )
  formatted <- vapply(
    seq_along(x),
    function(i) {
      val <- unclass(x)[[i]]
      name <- nm[i]
      if (is.na(val)) {
        "NA"
      } else if (name %in% int_names) {
        as.character(as.integer(round(val)))
      } else if (startsWith(name, "grad_") || name %in% sci_names) {
        formatC(val, digits = 2, format = "e")
      } else {
        formatC(val, digits = 4, format = "f", drop0trailing = FALSE)
      }
    },
    character(1)
  )
  names(formatted) <- nm
  print(formatted, quote = FALSE, right = TRUE)
  invisible(x)
}

# A healthy unscanned mass is below the last of four decimals, so it keeps
# three significant figures instead, as in INLAvaan.
#' @export
print.inla_vanilla_diagnostics_param <- function(x, digits = 4, ...) {
  out <- x
  for (nm in names(out)[vapply(out, is.numeric, logical(1))]) {
    out[[nm]] <- if (nm == "unscanned_mass") {
      signif(out[[nm]], 3)
    } else {
      round(out[[nm]], digits)
    }
  }
  print.data.frame(out, ...)
  invisible(x)
}

# The flagged values are bold, or have a star where the output shows no
# styling, and the line below says at which level each column is flagged.
#' @export
print.inla_vanilla_diagnostics_flagged <- function(x, digits = 2, ...) {
  if (nrow(x) == 0L) {
    cli::cat_line("No flagged parameters.")
    return(invisible(x))
  }
  parts <- flagged_text(x, digits)
  if (is.null(parts)) {
    return(NextMethod())
  }
  bold <- cli::num_ansi_colors() > 1L
  cells <- styled <- parts$cells
  if (bold) {
    styled[parts$flag] <- cli::style_bold(cells[parts$flag])
  } else {
    # The star goes right after the number, before the spaces that line up the
    # decimal points
    cells[] <- ifelse(
      parts$flag,
      sub("( *)$", "*\\1", cells),
      paste0(cells, " ")
    )
    styled <- cells
  }
  cat_cells(cells, styled, parts$checks, parts$names, rowid = TRUE)
  cli::cat_line()
  mark <- if (bold) cli::style_bold("Bold") else "*"
  # Wrapped between the checks, not between a check and its level
  why <- paste(gsub(" ", "~", parts$why), collapse = ", ")
  text <- cli::ansi_strwrap(paste0(mark, " flagged: ", why, "."), out_width())
  cli::cat_line(gsub("~", " ", text))
  invisible(x)
}
