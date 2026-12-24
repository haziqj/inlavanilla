# Diagnostics of an INLAvanilla fit

The checks of each stage of the approximation, as numbers: a summary of
the whole fit, a table with one row per parameter, or that table for the
flagged parameters alone. They are the checks of INLAvaan's
`diagnostics()`, in the same order and under the same names, two of them
under the names INLAvaan will use from its version 0.4.0
(`hess_cond_cor`, and `unscanned_mass` for its `scan_end_mass`),
followed by inlavanilla's own. The fit-time warning and the flags of
[`summary.inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/summary.inla_vanilla.md)
are computed from the same numbers, and
[`summary.inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/summary.inla_vanilla.md)
explains each check and the level at which it is flagged.

Jamil and Rue (2026) use the VB shift and NMAD as fit diagnostics
(Sections 3.1 and 4.4), and the gap between the skew-normal and VB means
(`mean_gap`) as an internal check (Section 5.1). The mode shift, the
Hessian condition number and the unscanned mass come from INLAvaan's
`diagnostics()`, not from the paper. `grad_gap`, `vb_step_sigma`,
`tails` and `ridge_bend` are inlavanilla's own.

## Usage

``` r
diagnostics(object, ...)

# Default S3 method
diagnostics(object, ...)

# S3 method for class 'inla_vanilla'
diagnostics(object, type = c("global", "param", "flagged"), ...)
```

## Arguments

- object:

  An object of class `inla_vanilla`.

- ...:

  Unused.

- type:

  `"global"` (the default) for the diagnostics of the whole fit,
  `"param"` for those of each parameter, or `"flagged"` for the flagged
  parameters and checks alone.

## Value

For `type = "global"`, a named numeric vector of class
`inla_vanilla_diagnostics`. For `type = "param"`, a data frame of class
`inla_vanilla_diagnostics_param`. Their
[`print()`](https://rdrr.io/r/base/print.html) methods use INLAvaan's
formats. For `type = "flagged"`, a data frame of class
`inla_vanilla_diagnostics_flagged`.

## Details

A posterior SD here is the Laplace SD at the mode, \\s_j =
\sqrt{\Sigma\_{jj}}\\, as in INLAvaan; it is not the SD column of the
summary table, which is the skew-normal's. Values that a fit did not
compute are `NA`: the VB quantities with `vb_correction = "none"`, the
scan quantities with `marginal_method = "gaussian"`, and `grad_gap`
without `grad`.

**Global diagnostics** (`type = "global"`), a named numeric vector:

- `npar`: the number of parameters.

- `converged`: 1 if
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html) reported
  convergence (return code 0), 0 otherwise, as INLAvaan defines it. No
  check uses it: without a gradient
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) can report false
  convergence at an accurate mode. `mode_shift_max` checks the mode
  instead.

- `iterations`: the iterations of
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html), the total over both
  runs if it was restarted.

- `grad_inf`, `grad_inf_rel`, `grad_l2`: the largest absolute value, the
  largest relative value and the Euclidean norm of `grad` (see below).
  They depend on the scale of each parameter.

- `mode_shift_max`: the largest `mode_shift_sigma`. Unlike the gradient
  norms it is scale-free. It should be close to 0.

- `hess_cond`: the condition number of the Hessian at the mode, the
  ratio of the largest to the smallest eigenvalue of the Laplace
  covariance, as INLAvaan defines it. It depends on the units of the
  parameters: posterior SDs of 1e-3 and 1e3 alone make it 1e12.

- `hess_cond_cor`: the same with each parameter in its own posterior-SD
  units, the ratio of the largest to the smallest eigenvalue of the
  posterior correlation matrix. It is free of units. Large values mean
  that some combination of the parameters is weakly identified, and the
  fit warns above \\10^8\\.

- `vb_applied`: 1 if the VB correction ran, 0 otherwise.

- `vb_shift_max`: the largest absolute `vb_shift_sigma`.

- `vb_kld_global`: the Kullback-Leibler divergence between the Laplace
  Gaussian and its VB-shifted copy, \\\frac12 \delta^\top H \delta\\,
  which is also the VB term of the log marginal likelihood.

- `kld_max`, `kld_mean`: the largest and the mean `kld`.

- `nmad_max`, `nmad_mean`: the largest and the mean `nmad`.

- `unscanned_mass_max`: the largest `unscanned_mass`.

and then inlavanilla's own:

- `grad_gap_max`: the largest `grad_gap`. It should be close to 0.

- `vb_fallback`: 1 if the VB fixed-point iteration handed over to the
  fallback optimiser, 0 otherwise. Like INLAvaan, inlavanilla records it
  but flags nothing: the fallback is a route of the solver, not a
  measure of the approximation.

- `vb_step_max`: the largest `vb_step_sigma`. Like `mode_shift_max` it
  should be close to 0.

- `vb_lhat`, `vb_j0`, `vb_j1`: the check of a one-step correction, from
  a second sweep at the step. One step is the first iterate of a
  fixed-point map, and holds only where that map is a contraction.
  `vb_lhat` is the size of the residual of the VB equation at the step
  over its size at the mode, which is the contraction ratio of the map
  over the step. `vb_j0` and `vb_j1` are the slope of the map along the
  step, at the mode and at the step. The check passes when `vb_lhat` is
  below 1 and both slopes lie between -1 and 1. A value that is not
  finite fails it. They are the same quantities with and without a
  gradient: a sweep is 2m + 1 gradients with one, and a Stein pass on
  values of `logpost` without one, when the slopes come from differences
  of `logpost`. `NA` with `vb_correction = "full"`, and when the step
  was below `vb_tol` in every parameter, which is too small to check.

- `vb_solve`: 1 if that check failed, 0 if it passed, `NA` if it did not
  run. After a failed check the fit solves the VB equation on the same
  sweeps, capped at `vb_budget` (2) times the calls that the mode and
  Hessian took over 2m + 1 (see "The VB correction" in
  [`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)),
  and raises a warning of its own: the posterior is far from Gaussian
  along the mean correction, whether or not the solve converged.

- `mean_gap_max`: the largest absolute `mean_gap`.

- `ridge_bend_max`: the largest `ridge_bend`.

- `n_heavy_tails`: the number of parameters whose `tails` is `FALSE`.

**Per-parameter diagnostics** (`type = "param"`), a data frame:

- `names`: the parameter.

- `grad`: the gradient of minus the log-posterior at the mode, as
  INLAvaan reports it: from `grad` when the fit has one, and otherwise
  from central differences of `logpost` a thousandth of a posterior SD
  apart. It should be close to 0.

- `grad_abs`: its absolute value.

- `grad_rel`: `grad_abs / (abs(par) + 1e-6)`, with `par` the VB mean
  (the mode when `vb_correction = "none"`), as in INLAvaan.

- `mode_shift_sigma`: the Newton step at the mode, in posterior SDs,
  \\\|(\Sigma g)\_j\| / s_j\\ with \\g\\ the gradient. It should be
  close to 0.

- `kld`: the Kullback-Leibler divergence between the Laplace Gaussian
  marginal and its VB-shifted copy, \\\delta_j^2 / (2\Sigma\_{jj})\\ =
  `vb_shift_sigma^2 / 2`. It is a function of the VB shift alone, and
  says nothing about the skew-normal fit.

- `vb_shift`: the VB shift of the mean, \\\delta_j\\, the VB mean minus
  the mode, on the scale of `logpost`.

- `vb_shift_sigma`: the same in posterior SDs.

- `nmad`: the NMAD of the skew-normal fit.

- `alpha`: the shape of the fitted skew-normal marginal.

- `unscanned_mass`: the mass the fitted skew-normal puts beyond the
  scanned window.

and then inlavanilla's own:

- `grad_gap`: how far a supplied `grad` is from `logpost` at the mode:
  the larger of the difference in slope per conditional posterior SD
  (about how far it moves the mode, in SDs) and half the relative
  difference in curvature (about the relative error it makes in an SD),
  the curvature being that of the Hessian at the mode, the supplied
  `hess` when there is one. It comes from central differences of
  `logpost` at the mode, up to a posterior SD or so apart: without
  `hess` the fit takes them anyway, so it costs no calls, and with
  `hess` it takes them for this check alone, at steps set from the
  diagonal of `hess`, about 2m `logpost` calls (see "Gradients and
  Hessians" in
  [`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)).
  It should be close to 0, and is flagged above 0.1.

- `vb_step_sigma`: the step still to go at the VB mean, in posterior
  SDs: the fixed-point step there, the Newton step of the VB
  stationarity condition, as `mode_shift_sigma` is for the mode. After
  the fallback optimiser it is taken where the optimiser landed. On the
  fixed-point path it is the last step taken, which bounds the next,
  unless that step was 0.1 or more (a `vb_tol` above 0.1), when it is
  taken afresh. It should be close to 0 (`Inf` where the step is not
  finite). It is `NA` after a one-step correction, which has no step
  still to go. When the check of a one-step correction failed
  (`vb_solve`), it is the step still to go where the solve stopped, at
  its convergence or at its cap on the sweeps. That value is recorded
  and not flagged, since the cap is not a setting.

- `mean_gap`, `gamma1`, `tails` and `ridge_bend`, which
  [`summary.inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/summary.inla_vanilla.md)
  describes.

**Flagged parameters** (`type = "flagged"`), a data frame with a row for
each parameter that
[`summary.inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/summary.inla_vanilla.md)
flags, in the order of `init`: the rows and columns of `type = "param"`
that have a flag. In the console the flagged values are bold, and a line
below gives the level of each check. When `hess_cond_cor` or `vb_solve`,
the checks of the whole fit, is flagged, it is a column too, with its
value in a last row whose `names` is `NA`. A `ridge_bend` is `NA` for a
parameter scanned with `marginal_scan = "laplace"`, where it is not a
check. A fit with no flags gives no rows.

Some of INLAvaan's diagnostics are left out. `nsamp` counts posterior
draws, which
[`sampling()`](https://haziqj.ml/inlavanilla/reference/sampling.md)
makes on demand rather than during the fit. `grad_num` and `grad_diff`
compare an analytic gradient with finite differences at the mode, which
would take further calls; `grad_gap` makes that comparison from
differences the fit has already taken. `vb_mcse_max`, `vb_mcse_mean` and
`vb_mcse_sigma` estimate the quadrature error of INLAvaan's Sobol
points, and the cubature rule of inlavanilla is deterministic (INLAvaan
gives `NA` for its own deterministic rule).

INLAvaan also exports a `diagnostics()` generic, an S4 one. When both
packages are attached, the one attached last masks the other. With
inlavanilla attached last, its `diagnostics()` passes an INLAvaan fit on
to INLAvaan's. With INLAvaan attached last, call
`inlavanilla::diagnostics(fit)` for an inlavanilla fit.

## References

Jamil, H., & Rue, H. (2026). Approximate Bayesian inference for
structural equation models using integrated nested Laplace
approximations. *Psychometrika*. Advance online publication.
<https://doi.org/10.1017/psy.2026.10170>

## See also

[`summary.inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/summary.inla_vanilla.md)
for what each check means and when it is flagged, and
[`plot.inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/plot.inla_vanilla.md)
with `type = "sn_fit"` for the skew-normal fits themselves.

## Examples

``` r
set.seed(1)
y <- rnorm(30, mean = 5, sd = 2)
logpost <- function(theta) {
  sum(dnorm(y, theta[["mu"]], exp(theta[["log_sigma"]]), log = TRUE)) +
    dnorm(theta[["mu"]], 0, 10, log = TRUE) +
    dnorm(theta[["log_sigma"]], 0, 2, log = TRUE)
}
fit <- inla_vanilla(logpost, c(mu = 0, log_sigma = 0), silent = TRUE)

# The whole fit
diagnostics(fit)
#>               npar          converged         iterations           grad_inf 
#>                  2                  1                 10           1.96e-05 
#>       grad_inf_rel            grad_l2     mode_shift_max          hess_cond 
#>           3.12e-05           2.05e-05           2.53e-06           6.62e+00 
#>      hess_cond_cor         vb_applied       vb_shift_max      vb_kld_global 
#>           1.01e+00                  1             0.2606             0.0340 
#>            kld_max           kld_mean           nmad_max          nmad_mean 
#>             0.0340             0.0170             0.0077             0.0039 
#> unscanned_mass_max       grad_gap_max        vb_fallback        vb_step_max 
#>           6.58e-04                 NA                  0                 NA 
#>            vb_lhat              vb_j0              vb_j1           vb_solve 
#>             0.0322            -0.0332             0.0335                  0 
#>       mean_gap_max     ridge_bend_max      n_heavy_tails 
#>             0.0028             0.1324                  0 

# One row per parameter
diagnostics(fit, type = "param")
#>       names grad grad_abs grad_rel mode_shift_sigma   kld vb_shift
#> 1        mu    0        0        0                0 0.000  -0.0001
#> 2 log_sigma    0        0        0                0 0.034   0.0335
#>   vb_shift_sigma   nmad   alpha unscanned_mass grad_gap vb_step_sigma
#> 1        -0.0004 0.0000 -0.2519       6.36e-05       NA            NA
#> 2         0.2606 0.0077  1.3709       6.58e-04       NA            NA
#>   mean_gap  gamma1 tails ridge_bend
#> 1  -0.0014 -0.0002  TRUE     0.1324
#> 2   0.0028  0.1282  TRUE     0.0000

# The flagged parameters alone: with four observations, the ridge of the mean
# bends and the tails of the SD are heavy
y <- y[1:4]
fit <- inla_vanilla(logpost, c(mu = 0, log_sigma = 0), silent = TRUE)
diagnostics(fit, type = "flagged")
#>              tails  ridge_bend
#> 1 mu            ok        1.00
#> 2 log_sigma  heavy        0.01
#> 
#> ℹ Flagged: heavy tails, ridge_bend > 0.25.
```
