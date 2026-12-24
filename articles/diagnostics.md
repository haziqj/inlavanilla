# Diagnostics

## What can go wrong

[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
approximates a posterior in stages, and each stage can fail in its own
way. The mode search can stop short. The Gaussian can be a poor centre,
so the VB correction moves far. A skew-normal can fail to match the
shape of a marginal. And each marginal is fitted to a scan of only \\\pm
4\\ posterior SDs around the mode, so whatever lies beyond is
extrapolated. A posterior SD in these checks is the Laplace SD at the
mode, \\\sqrt{\Sigma\_{jj}}\\, as in INLAvaan; it is not the SD column
of the summary table, which is the skew-normal’s.

Each stage is checked as it runs, at almost no cost: the checks reuse
what the fit has already computed.
[`summary()`](https://rdrr.io/r/base/summary.html) reports every check
and flags the values that look off, and
[`diagnostics()`](https://haziqj.ml/inlavanilla/reference/diagnostics.md)
returns them as numbers. Most problems also raise one warning at the end
of the fit. Printing the fit opens with the log marginal likelihood and
whether the fit converged, and ends with a line counting its warnings
and one counting the flagged checks, each shown only when there are any,
so even a fit run with `silent = TRUE` shows that something needs a
look. `diagnostics(fit, type = "flagged")` lists the flagged checks and
their parameters.

Two of the checks say whether the computation reached its solution: the
mode check and the VB check. When both pass, the fit has converged. The
others judge how well the approximation fits the posterior, which a
converged fit can still do badly.

| Check | In `diagnostics(fit, type = "param")` | Flagged by [`summary()`](https://rdrr.io/r/base/summary.html) | Fit-time warning | From |
|----|----|----|----|----|
| Mode | `mode_shift_sigma` | above 0.1 SDs | the same | INLAvaan |
| Gradient | `grad_gap` | above 0.1 | the same | inlavanilla |
| VB settled | `vb_step_sigma` | above 0.1 SDs | the same | inlavanilla |
| VB one step | `vb_lhat`, `vb_j0`, `vb_j1` (in `diagnostics(fit)`) | 1 or more in size | a warning of its own | inlavanilla |
| Hessian | `hess_cond_cor` (in `diagnostics(fit)`) | above \\10^8\\ | the same | INLAvaan, renamed |
| VB correction | `vb_shift_sigma` | above 1 SD | the same | INLAvaan |
| Skew-normal fit | `nmad` | above 0.1 | the same | INLAvaan |
| Unscanned mass | `unscanned_mass` | above 0.05 | the same | INLAvaan, renamed |
| Tails | `tails` | heavy | the same | inlavanilla |
| Ridge bend | `ridge_bend` | above 0.25 nats | no | inlavanilla |
| Mean gap | `mean_gap` | above 0.1 SDs | no | inlavanilla |

Most of these are the checks of INLAvaan’s
[`diagnostics()`](https://haziqj.ml/inlavanilla/reference/diagnostics.md),
under the same names. Two have new names, which INLAvaan will use from
its version 0.4.0: `hess_cond_cor` is INLAvaan’s `hess_cond` taken on
the correlation scale, free of units (`hess_cond` is now the raw one, as
in INLAvaan), and `unscanned_mass` is its `scan_end_mass`. Jamil & Rue
([2026](#ref-jamil2026approximate)) use the VB shift and NMAD as fit
diagnostics, and the gap between the skew-normal and VB means as an
internal check; the mode shift, the Hessian condition number and the
unscanned mass come from INLAvaan’s
[`diagnostics()`](https://haziqj.ml/inlavanilla/reference/diagnostics.md),
not from the paper. The levels of those five checks are INLAvaan’s, and
the fit-time warning uses its words. The VB settling, VB one-step and
tails checks are inlavanilla’s own, and so are the ridge bend and mean
gap checks, which only
[`summary()`](https://rdrr.io/r/base/summary.html) flags. Every level is
a package default, chosen so that a healthy fit stays silent, and not a
calibrated cut-off: a tripped check is a prompt to look again, and
silence is not a certificate of accuracy. In the simulations of Jamil &
Rue ([2026, Section 4.4](#ref-jamil2026approximate)), the VB shift and
NMAD track the loss of accuracy, and the paper reports a calibration of
the expected error against them in its Supplementary Material.

## A healthy fit

Poisson counts with a Gamma(2, 1) prior on the rate, on the log scale:

``` r

library(inlavanilla)

y <- c(2, 0, 3, 1, 4, 2, 1)
logpost_pois <- function(theta) {
  rate <- exp(theta[["log_rate"]])
  sum(dpois(y, rate, log = TRUE)) +
    dgamma(rate, 2, 1, log = TRUE) +
    theta[["log_rate"]] # the Jacobian
}
fit_pois <- inla_vanilla(logpost_pois, c(log_rate = 0), silent = TRUE)
summary(fit_pois)
#> ── INLAvanilla v26.12.24 summary ────────────── Skew-normal + one-step VB ──
#> 
#> Log marginal likelihood: -12.354 · Converged in 7 iterations (19ms)
#> Laplace -12.362 + VB term 0.0085
#> 72 logpost calls: mode 6ms, VB 2ms, marginals 5ms
#> 
#> ── Posterior marginals ──
#> 
#>          Mean     SD   2.5%    50%  97.5%   Mode
#> 1 rate  1.875  0.485  1.048  1.834  2.940  1.758
#> 
#> ℹ Natural scale: rate = exp(log_rate).
#> 
#> ── Diagnostics ──
#> 
#>             VB shift    NMAD  Unscanned  Ridge bend  Mean gap
#> 1 log_rate     -0.13  0.0066    0.00038           0   0.00053
#> 
#> ✔ Mode found in 7 iterations (Newton step 9.8e-08σ).
#> ✔ VB correction in one step: max shift 0.13σ.
#> ✔ Skew-normal fits: max NMAD 0.0066, unscanned mass 0.00038, ridge bend 0,
#>   mean gap 0.00053σ.
```

Every check passes. The parameter is named `log_rate`, so the table of
posterior marginals gives the rate itself (see
[`vignette("natural-scale", package = "inlavanilla")`](https://haziqj.ml/inlavanilla/articles/natural-scale.md)).
The diagnostics refer to the scale the fit is made on, the log rate, and
keep that name. On that scale the marginal is mildly skewed (its
skew-normal shape `alpha`, in `diagnostics(fit_pois, type = "param")`,
is about -1.4), the skew-normal matches the scan to within 1% of its
peak (NMAD), and its mean agrees with the VB-corrected mean.

## The mode, the Hessian and the VB correction

The mode is checked by the Newton step there, in posterior SDs
(`mode_shift_sigma`): how far one step of Newton’s method would still
move each parameter. It is flagged above 0.1, INLAvaan’s level, whatever
the optimiser’s return code, because without a gradient the optimiser
can report failure at an accurate mode, and success short of one. When
the mode is off, the warning says so first, and suggests what to change.

Sometimes there is no mode to find. Random effects written into
`logpost`, \\u_j \sim N(0, \tau^2)\\ with \\\log\tau\\ a parameter, are
the common case: with every \\u_j\\ at zero, the joint log-posterior
grows like \\-J\log\tau\\ as \\\tau\\ falls, and only the prior on
\\\log\tau\\ stops it, far from where the posterior mass is. This is the
funnel of hierarchical models. The optimiser then either runs down the
funnel and stops wherever it stops, with a Newton step of several
posterior SDs, or reaches the spike at its end, where the fitted
marginal of \\\log\tau\\ has nearly all its mass outside the scanned
window. Either sign adds a line to the warning. On Poisson counts in 40
groups of three, the search stopped near \\\log\tau = -27\\ in every
order of the parameters tried. With the random effects integrated out of
`logpost`, the same data give a clean fit, with \\\log\tau\\ at
\\-0.56\\ (SD 0.20). Writing them as \\u_j = \tau z_j\\ instead did not
help: the mode moved to \\\log\tau = 2.2\\, and the VB correction did
not settle. Integrate random effects out, as in the article [Multilevel
models](https://haziqj.ml/inlavanilla/articles/multilevel.md), and draw
them back afterwards with `sampling(fit, fun = )`.

`hess_cond_cor` is the condition number of the Hessian at the mode, with
each parameter in posterior-SD units: the ratio of the largest to the
smallest eigenvalue of the posterior correlation matrix. Above \\10^8\\
some combination of the parameters is weakly identified. `hess_cond` is
the condition number on the raw scale of the parameters, as INLAvaan
defines it, where a mere change of units can make it large; inlavanilla
allows posterior SDs from \\10^{-6}\\ to \\10^4\\, so the check uses
`hess_cond_cor`.

The VB correction recentres the Gaussian at the shift that minimises its
Kullback-Leibler divergence from the posterior ([Jamil & Rue, 2026,
Section 3.1](#ref-jamil2026approximate)). `vb_shift_sigma` is how far it
moved each mean from the mode, in posterior SDs. `vb_shift` is the same
shift on the scale of `logpost`, and `kld`, half the square of
`vb_shift_sigma`, is the Kullback-Leibler divergence of each shifted
marginal from the unshifted one. A shift of a few tenths is normal for a
skewed posterior; a shift above 1 SD means that the posterior is far
from the Laplace Gaussian. With `vb_correction = "full"`, when the
fixed-point iteration hands over to the optimiser, `fit$diagnostics$vb`
records it, and [`summary()`](https://rdrr.io/r/base/summary.html) and
the verbose output report it, but, as in INLAvaan, it is not flagged: it
is a route of the solver, not a sign of a poor approximation.

Where the solver lands is checked as the mode is. `vb_step_sigma` is the
step still to go at the VB mean, in posterior SDs: the fixed-point step
there, which is the Newton step of the condition the VB mean solves.
Above 0.1, the level of the mode check, the correction has not settled
and the fit has not converged. The VB mean is then off, and with it the
VB term of the log marginal likelihood and the expansions of
[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md) and
[`waic()`](https://haziqj.ml/inlavanilla/reference/loo.md). The
skew-normal marginals do not depend on it, since they are scanned around
the mode, and `vb_correction = "none"` leaves it out. Gaussian marginals
(`marginal_method = "gaussian"`) are centred on it, and
`vb_correction = "none"` centres them at the mode instead. Without a
gradient, the usual cause is not the solver but the VB mean itself: from
`logpost` values alone it is exact only for a log-posterior of degree
four, and on a strongly skewed posterior it can be about 0.1 SDs out.
Supplying `grad` is the fix.

The default correction, `vb_correction = "onestep"`, takes a single step
from the mode, so there is no step still to go and `vb_step_sigma` is
`NA`.

One step rests on a premise that can be tested. It is the first iterate
of the map \\\phi\\ whose fixed point is the VB mean, and the first
iterate is close to the fixed point only where \\\phi\\ is a
contraction. The fit takes a second sweep at the step \\d_1\\, and reads
three numbers off the two sweeps, in the coordinates where the Laplace
Gaussian is standard:

- `vb_lhat`, the size of the residual of the VB equation at the step
  over its size at the mode. This is the contraction ratio of \\\phi\\
  over the step, \\\lVert \phi(d_1) - \phi(0) \rVert / \lVert d_1
  \rVert\\.
- `vb_j0` and `vb_j1`, the slope of \\\phi\\ along the step, at the mode
  and at the step. Two points alone would miss a map that is steep near
  the mode and flat beyond.

The check passes when `vb_lhat` is below 1 and both slopes lie between
\\-1\\ and 1, and the one step is then the correction, unchanged. The
level 1 is not tuned: it is where the map stops being a contraction, and
where the step stops reducing the residual. On the log of a gamma
variable with shape \\a\\, whose posterior grows more skewed as \\a\\
falls, `vb_j0` reaches \\-1\\ at \\a = 0.633\\.

When the check fails, the posterior is far from Gaussian along the step,
and one step is not an approximation of the VB mean. The fit then solves
the VB equation on the same sweeps, from the mode, by Broyden’s method,
and stops when the step still to go is below `vb_tol` or at its cap on
the sweeps. It raises a warning of its own, which names the parameter
the one step moved furthest, and `vb_solve` in `diagnostics(fit)` is 1.
The warning is about the posterior, not the solver, so it comes whether
or not the solve converged: no Gaussian mean is sure to be close to the
posterior mean there, and the posterior means, the log marginal
likelihood, [`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md)
and [`waic()`](https://haziqj.ml/inlavanilla/reference/loo.md) all need
care. `vb_step_sigma` then holds the step still to go where the solve
stopped. It is a record and not a flag, since the cap is not a setting.

All of this is the same with and without a gradient, and so are the
diagnostics. Only the sweep differs. With `grad` a sweep is \\2m + 1\\
gradients, the centre and \\\pm\sqrt3\\ along each axis, and the slopes
come from the same gradients through Stein’s identity, at no further
cost. Without `grad` a sweep is one pass of Stein’s identity on \\(m +
1)(m + 2)\\ values of `logpost`, and each slope takes \\4m\\ more, as
differences of `logpost` along the step.

The cap on the sweeps is twice the number of calls that the mode and
Hessian took, divided by \\2m + 1\\, with the two sweeps of the check
among them. A fit that passes the check takes its two sweeps and never
meets the cap. With `grad` the correction of a fit that fails it
therefore never costs more than twice what the mode and Hessian did.
Without `grad` the same number of sweeps is allowed and each costs more,
so a fit that fails the check can spend up to \\2(m + 1)(m + 2) / (2m +
1)\\ times the calls of its mode and Hessian on the correction, about
\\m\\ times. That is the price of fitting without a gradient. The factor
of two is `vb_budget` in
[`vanilla_control()`](https://haziqj.ml/inlavanilla/reference/vanilla_control.md):
a larger value, or `Inf`, lets the solve run further.

A shift above 1 SD is also a reason to treat the log marginal likelihood
with care. Its VB term, \\\tfrac12\delta^\top H\delta\\, is a
leading-order term, and a large first step can overstate it. On the
random effects model of the article [Diagnostic tests without a gold
standard](https://haziqj.ml/inlavanilla/articles/diagnostic-tests.md),
the default gives a log marginal likelihood 1.2 nats too high, and
`vb_correction = "full"` one 0.3 nats too low.

With a gradient the fallback takes one more step of its own. If it lands
short of settled, it is run once more from where it landed, much as the
mode search reruns its optimiser when the gradient at the mode is not
yet small. This can happen when the optimiser starts where a node fails:
the lowest node around the mode sits on a boundary of the support, say,
so its first value is a failure, and it then reports convergence too
early. The rerun costs nothing when the first run settles, and one more
run of the optimiser when it does not. It is not a check, so
[`summary()`](https://rdrr.io/r/base/summary.html) does not mention it,
but `verbose = TRUE` reports it: “Fell back to nlminb, as …, rerun once
from where it landed”. Without a gradient no rerun is made, since its
optimiser is steered by the same estimate of the expected gradient and
cannot settle any closer.

The skew-normal mean and the VB mean both estimate the posterior mean,
by different routes. Both recover the leading, \\O(n^{-1})\\ shift from
the mode to the mean, so they agree to \\O(n^{-2})\\ ([Jamil & Rue,
2026](#ref-jamil2026approximate), Proposition 3.4). `mean_gap` is their
gap in posterior SDs. A gap signals that the higher-order terms of that
expansion about the mode matter, or numerical error (Section 5.1), and a
gap above 0.1 is flagged.

## The skew-normal fit

`nmad` is the largest gap between the fitted skew-normal and the scanned
log-posterior, on the density scale and relative to the peak ([Jamil &
Rue, 2026, Section 4.4](#ref-jamil2026approximate)). A skew-normal has
one mode and one direction of skew, so it cannot follow a marginal with
two bumps:

``` r

logpost_mix <- function(theta) {
  log(0.7 * dnorm(theta[[1]], 0, 1) + 0.3 * dnorm(theta[[1]], 3, 1))
}
fit_mix <- inla_vanilla(logpost_mix, c(theta = -0.2))
#> ✔ Found the posterior mode in 4 iterations     [5ms]
#> ✔ Applied VB mean correction; max |δ| = 0.19σ  [15ms]
#> ✔ Fitted 1 skew-normal posterior marginal      [3ms]
#> Warning: Fit diagnostics flagged 3 potential issues:
#> ✖ The skew-normal follows the scanned marginal posterior poorly (NMAD >
#>   0.1) for `theta` (0.20): its credible limits may be off.
#> ℹ Compare with MCMC if these limits matter.
#> ✖ The fitted marginal puts more than 0.05 of its mass beyond the scanned
#>   window (4σ either side of the mode) for `theta` (0.09); its credible
#>   limits rely on extrapolation.
#> ✖ Heavy tails for `theta`: the density is still over 5% of its peak 4σ
#>   either side of the mode, where the scan ends, so the tails beyond rest on
#>   the extrapolation of the skew-normal.
#> ℹ List what is flagged with `diagnostics(fit, type = "flagged")`;
#>   `vignette("diagnostics", package = "inlavanilla")` explains each check.
```

The fit ends with one warning that lists every problem. The second bump
puts mass far beyond what the Laplace SD expects, so the skew-normal
fits the scan poorly, it stretches its own tail out of the scanned
window to cover the bump, and the tails are heavy.
[`diagnostics()`](https://haziqj.ml/inlavanilla/reference/diagnostics.md)
gives the numbers behind the warning, for the whole fit and for each
parameter:

``` r

diagnostics(fit_mix)
#>               npar          converged         iterations           grad_inf 
#>                  1                  1                  4           1.99e-08 
#>       grad_inf_rel            grad_l2     mode_shift_max          hess_cond 
#>           9.66e-08           1.99e-08           2.04e-08           1.00e+00 
#>      hess_cond_cor         vb_applied       vb_shift_max      vb_kld_global 
#>           1.00e+00                  1             0.1867             0.0174 
#>            kld_max           kld_mean           nmad_max          nmad_mean 
#>             0.0174             0.0174             0.1963             0.1963 
#> unscanned_mass_max       grad_gap_max        vb_fallback        vb_step_max 
#>           9.13e-02                 NA                  0                 NA 
#>            vb_lhat              vb_j0              vb_j1           vb_solve 
#>             0.4618             0.3993             0.5226                  0 
#>       mean_gap_max     ridge_bend_max      n_heavy_tails 
#>             0.9681             0.0000                  1
diagnostics(fit_mix, type = "param")
#>   names grad grad_abs grad_rel mode_shift_sigma    kld vb_shift
#> 1 theta    0        0        0                0 0.0174    0.191
#>   vb_shift_sigma   nmad alpha unscanned_mass grad_gap vb_step_sigma
#> 1         0.1867 0.1963 4.546         0.0913       NA            NA
#>   mean_gap gamma1 tails ridge_bend
#> 1   0.9681      0 FALSE          0
```

`type = "flagged"` keeps only what
[`summary()`](https://rdrr.io/r/base/summary.html) flags, with a row for
each check and parameter, and the level that the value is over. In a
model with many parameters it is the place to start. Here it also shows
the mean gap, which never warns:

``` r

diagnostics(fit_mix, type = "flagged")
#>            check parameter  value level
#> 1           nmad     theta  0.196   0.1
#> 2 unscanned_mass     theta 0.0913  0.05
#> 3          tails     theta      0    NA
#> 4       mean_gap     theta  0.968   0.1
```

A fit with no flags gives no rows, so in a simulation
`nrow(diagnostics(fit, type = "flagged")) == 0` picks out the clean
fits.

`plot(type = "sn_fit")` shows the fit against the scan it was fitted to,
as INLAvaan’s plot of the same name does: on the scan coordinate, in
posterior SDs from the mode, the log-posterior along the scan (“Raw”),
the same with the volume correction added (“Corrected”), and the fitted
skew-normal. NMAD is the largest gap between the last two.
`type = "sn_fit_log"` draws the same on a log scale.

``` r

plot(fit_mix, type = "sn_fit")
```

![The scanned log-posterior of the mixture, as a density scaled to a
peak of 1, with its second bump to the right, and the fitted
skew-normal, a single skewed bump that runs below the main peak and
above the dip between the
two.](diagnostics_files/figure-html/mixture-sn-fit-1.png)

Against the exact density, the skew-normal covers both modes but follows
neither:

``` r

# The skew-normal density, from the fit's xi, omega and alpha
dskewnorm <- function(x, xi, omega, alpha) {
  z <- (x - xi) / omega
  2 / omega * dnorm(z) * pnorm(alpha * z)
}
theta <- seq(-4, 7, length.out = 400)
exact <- 0.7 * dnorm(theta, 0, 1) + 0.3 * dnorm(theta, 3, 1)
sn <- fit_mix$sn[1, ]
fitted <- dskewnorm(theta, sn[["xi"]], sn[["omega"]], sn[["alpha"]])
par(mar = c(4, 4, 0.5, 0.5))
plot(
  theta, exact, type = "l", lwd = 2, las = 1, bty = "n",
  xlab = "theta", ylab = "density", ylim = c(0, 0.33)
)
lines(theta, fitted, col = "#eb6834", lwd = 2)
legend(
  "topright", c("exact", "skew-normal fit"),
  col = c("black", "#eb6834"), lwd = 2, bty = "n"
)
```

![The fitted skew-normal against the exact bimodal density. The
skew-normal is a single skewed bump that covers both modes of the exact
density but follows
neither.](diagnostics_files/figure-html/mixture-plot-1.png)

## Ridge bend

Each marginal is scanned along a straight line through the mode, the
conditional mode path (CMP) on which the Laplace Gaussian puts the other
parameters at their conditional mode given this one ([Jamil & Rue,
2026](#ref-jamil2026approximate), Lemma 3.1). The straight line is a
first-order approximation to a possibly curved ridge of high posterior
density (Section 3.2.1). When the ridge bends away from the CMP, the
scan misses log-density, and the marginal comes out too narrow. The
ridge bend, `ridge_bend`, inlavanilla’s own check, is the log-density,
in nats, that one Newton step in the other parameters would recover at
\\\pm 2\\ posterior SDs.

This happens when a parameter’s spread depends on another parameter that
the data pin down poorly. A normal mean with an unknown SD, from 12
observations, is the textbook case:

``` r

set.seed(4)
y12 <- rnorm(12, 10, 2)
logpost_norm <- function(theta) {
  sum(dnorm(y12, theta[["mu"]], exp(theta[["log_sigma"]]), log = TRUE)) +
    dnorm(theta[["mu"]], 0, 100, log = TRUE) +
    dnorm(theta[["log_sigma"]], 0, 10, log = TRUE)
}
fit_norm <- inla_vanilla(
  logpost_norm, c(mu = 9, log_sigma = 0.5), silent = TRUE
)
signif(fit_norm$diagnostics$marginals[, c("nmad", "ridge_bend")], 2)
#>              nmad ridge_bend
#> mu        1.9e-06    3.3e-01
#> log_sigma 1.1e-02    4.9e-07
```

[`summary()`](https://rdrr.io/r/base/summary.html) flags the ridge bend
of `mu`. The exact marginal SD of `mu`, from a grid, shows how much
narrower the skew-normal is:

``` r

grid <- expand.grid(
  mu = seq(7, 15, length.out = 401),
  log_sigma = seq(-1, 2.5, length.out = 401)
)
lp <- apply(grid, 1, logpost_norm)
w <- exp(lp - max(lp))
w <- w / sum(w)
m <- sum(w * grid$mu)
sds <- c(
  exact = sqrt(sum(w * (grid$mu - m)^2)),
  skew_normal = fit_norm$summary["mu", "SD"]
)
sds
#>       exact skew_normal 
#>   0.6125832   0.5308595
```

The skew-normal SD of `mu` is 13% too small here. The gap shrinks as
\\1/n\\: for a normal mean with an unknown SD it is about 3% at 50
observations and under 1% at 200. For this model the ridge bend \\b\\
gives the gap: the SD is too small by \\1 - \sqrt{1 - 3b/4}\\, roughly
\\3b/8\\, and \\b\\ is close to \\4/n\\. From its ridge bend of 0.33,
the formula gives 13%.
[`summary()`](https://rdrr.io/r/base/summary.html) flags a ridge bend
above 0.25, where the formula gives 10%. In other models it is a rough
guide to how much: on test models it was mostly within a factor of 1.5
of the true gap, and it overstated the narrowing in logistic and Poisson
regressions.

With `grad` the check costs two gradient calls per parameter. Without
it, the calls of `logpost` that the volume correction already makes show
which way the ridge bends, and the check costs two more calls per
parameter, along that direction. A value above 0.1 is then taken again
from the full gradient, at \\2(m - 1)\\ calls, so every value that can
reach the flag is the full one.

## Tails and unscanned mass

Both checks are about the edge of the scanned window, but they look at
different things:

- `tails` reads the **log-posterior itself** at the two ends of the
  scan. It is flagged when either end is still within 3 nats of the
  peak, that is, when the density there is over 5% of its peak. A
  Gaussian is 8 nats down at \\\pm 4\\ SDs.
- `unscanned_mass` is the mass the **fitted skew-normal** puts beyond
  the window, where it is extrapolated (as INLAvaan’s
  [`diagnostics()`](https://haziqj.ml/inlavanilla/reference/diagnostics.md)
  reports it). A Gaussian marginal gives \\2\Phi(-4) = 6.3 \times
  10^{-5}\\; the larger it is, the more of the marginal is extrapolated.

Neither one can see the mass the true posterior has beyond the window.
The figure shows three one-parameter posteriors whose exact densities
are known. The x axis is in posterior SDs from the mode, so the scanned
window is always \\-4\\ to \\4\\ (the grey band).

![Three columns, one posterior each. Top row: the log density with the
scan points, the ends of the scan and a line 3 nats below the peak.
Bottom row: the density, with the mass outside the scanned window shaded
for the exact posterior and for the skew-normal fit. In the first column
both are tiny. In the second the scan ends sit above the 3-nat line, so
tails is flagged, and the exact posterior has much more mass outside the
window than the fit. In the third the scan ends are just below the line,
and the exact posterior again has more mass outside than the
fit.](diagnostics_files/figure-html/tails-figure-1.png)

In the top row, `tails` reads the open circles against the dashed line 3
nats below the peak. In the bottom row, the orange shading is
`unscanned_mass` and the grey shading is the exact posterior’s mass
beyond the window.

1.  **Well behaved.** The scan ends are 5.8 and 11.6 nats down, either
    side of a Gaussian’s 8, as the Poisson log rate is a little skewed,
    and neither the fit nor the posterior has much mass outside. Both
    checks are rightly quiet.
2.  **Heavy inside the window.** A Cauchy posterior is still high at the
    ends of the scan, so `tails` fires, and the fit warns.
    `unscanned_mass` stays under 0.05: the skew-normal has Gaussian
    tails, so whatever it fits, it puts little mass outside the window.
    It exceeds 0.05 only when the fit itself is very wide or very
    skewed, as for the mixture above.
3.  **Heavy beyond the window.** Here the data can only bound a variance
    from above, so its log has a long left tail that only the prior
    holds back. The tail flattens out beyond the window: the scan end is
    already more than 3 nats down, and the skew-normal puts little mass
    outside. Both checks are quiet, but the exact posterior has 0.025 of
    its mass outside, against 0.006 for the fit.

The third case is the known limit of a skew-normal at a boundary: no
check that reads only the scanned window can see a tail that starts
beyond it. Jamil & Rue ([2026, Section 4.4](#ref-jamil2026approximate))
find the same miss in the lower tail of a variance near zero, the
boundary pile-up that a unimodal skew-normal cannot capture. In the
structural equation model of the [Rcpp
article](https://haziqj.ml/inlavanilla/articles/rcpp.md), two log
residual variances behave like this, more strongly. Their skew-normal
marginals are too narrow on the log scale, although on the variance
scale the error is much smaller. INLAvaan gives the same marginals
there.

## The warning

The fit-time warning is a condition of class
`inlavanilla_diagnostics_warning`, which is also an
`inlavanilla_warning`. Its headline counts the problems, as INLAvaan’s
does, and it names at most three parameters for each;
[`summary()`](https://rdrr.io/r/base/summary.html) and
`diagnostics(fit, type = "flagged")` list them all. With `silent = TRUE`
nothing is printed, and every warning raised during the fit is kept in
`fit$warnings` as plain text, a line per bullet with no wrapping, which
suits simulations. Here it is wrapped to fit the page:

``` r

fit_mix_quiet <- inla_vanilla(logpost_mix, c(theta = -0.2), silent = TRUE)
length(fit_mix_quiet$warnings)
#> [1] 1
bullets <- strsplit(fit_mix_quiet$warnings, "\n")[[1]]
writeLines(strwrap(bullets, width = 76, exdent = 2))
#> Fit diagnostics flagged 3 potential issues:
#> ✖ The skew-normal follows the scanned marginal posterior poorly (NMAD >
#>   0.1) for `theta` (0.20): its credible limits may be off.
#> ℹ Compare with MCMC if these limits matter.
#> ✖ The fitted marginal puts more than 0.05 of its mass beyond the scanned
#>   window (4σ either side of the mode) for `theta` (0.09); its credible
#>   limits rely on extrapolation.
#> ✖ Heavy tails for `theta`: the density is still over 5% of its peak 4σ
#>   either side of the mode, where the scan ends, so the tails beyond rest on
#>   the extrapolation of the skew-normal.
#> ℹ List what is flagged with `diagnostics(fit, type = "flagged")`;
#>   `vignette("diagnostics", package = "inlavanilla")` explains each check.
```

To handle the warning in code, catch its class:

``` r

fit <- withCallingHandlers(
  inla_vanilla(logpost_mix, c(theta = -0.2)),
  inlavanilla_diagnostics_warning = function(w) {
    message("Check this fit.")
    invokeRestart("muffleWarning")
  }
)
#> ✔ Found the posterior mode in 4 iterations     [1ms]
#> ✔ Applied VB mean correction; max |δ| = 0.19σ  [1ms]
#> ✔ Fitted 1 skew-normal posterior marginal      [3ms]
#> Check this fit.
```

## Checks on a supplied gradient

When you pass `grad`, the fit does not stop to test it first. At the
mode it compares `grad` with differences of `logpost` there, for each
parameter. Without `hess` the fit has taken them anyway, to set its
steps, so the check costs no calls. With `hess` it takes them for the
check alone, about 6 to 8 `logpost` calls per parameter. `grad_gap` in
`diagnostics(fit, type = "param")` holds the result: the larger of the
difference in slope per posterior SD and half the relative difference in
curvature. It is flagged above 0.1, a mode moved by a tenth of an SD or
an SD about 10% off. The Hessian at the mode, taken from `grad` or
supplied as `hess`, is also checked for symmetry, as the Hessian of a
function must be, and either failure gives a warning. With `hess`, the
curvature that `grad_gap` compares is that of `hess`, which is also
checked against differences of `grad`. A gradient of the wrong sign
stops the fit at the mode, and the error says so.

## References

Jamil, H., & Rue, H. (2026). Approximate Bayesian inference for
structural equation models using integrated nested Laplace
approximations. *Psychometrika*. Advance online publication.
<https://doi.org/10.1017/psy.2026.10170>
