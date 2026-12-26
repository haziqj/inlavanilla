# Get started with inlavanilla

## The idea

If you can write down the log-likelihood plus the log-prior,
[inlavanilla](https://haziqj.ml/inlavanilla/) gives you approximate
Bayesian inference for the parameters of your model: posterior marginals
and draws, the marginal likelihood, and leave-one-out cross-validation.
There is no sampler and no tuning, and small models take milliseconds.
It runs the approximation pipeline of
[INLAvaan](https://inlavaan.haziqj.ml/) ([Jamil & Rue,
2026a](#ref-jamil2026approximate),
[2026b](#ref-jamil2026implementation)) on any log-posterior:

1.  **Joint Gaussian (Laplace).** Find the posterior mode and the
    curvature there. This gives a Gaussian approximation and the Laplace
    estimate of the log marginal likelihood.
2.  **VB mean correction.** Move the Gaussian towards the mean that
    maximises its expected log-posterior, a better estimate of the
    posterior mean than the mode. By default this is one Newton step
    from the mode.
3.  **Skew-normal marginals.** For each parameter, scan the
    log-posterior along the path the Gaussian predicts, correct the scan
    for the changing volume of the other parameters, and fit a
    skew-normal to it.
4.  **Gaussian copula draws.** Couple the skew-normal marginals through
    the Gaussian’s correlations, for draws of any function of the
    parameters.

The Gaussian is fast but symmetric; the skew-normal marginals keep the
speed and add the skewness that small samples, bounded quantities and
nonlinear models produce. This vignette works through an example where
that skewness matters.

## Which cars are manual?

The `mtcars` data describe 32 cars from 1973–74. Which have a manual
gearbox (`am = 1`)? Heavy cars tend to be automatic, and for a given
weight, more powerful ones tend to be manual. We fit a logistic
regression on weight and horsepower, both standardised.

``` r

library(inlavanilla)

X <- cbind(1, scale(mtcars$wt), scale(mtcars$hp))
y <- mtcars$am
```

With 32 cars and two strong predictors the two classes nearly separate,
so the likelihood is lopsided: it falls away steeply on one side of the
maximum and slowly on the other. The posterior inherits that skew, which
a Gaussian approximation misses.

### Writing the log-posterior

[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
needs a function of the parameter vector that returns the log-posterior
density, up to a constant. We give each coefficient a weakly informative
\\N(0, 2.5^2)\\ prior. Regression coefficients can take any real value,
so they need no reparameterisation.

``` r

logpost <- function(theta) {
  eta <- as.numeric(X %*% theta)
  sum(dbinom(y, 1, plogis(eta), log = TRUE)) +
    sum(dnorm(theta, 0, 2.5, log = TRUE))
}
```

It reads the data, `X` and `y`, from the workspace, so it takes the
parameters alone. `theta` arrives as a named vector, so
`theta[["b_wt"]]` would work too.

### Fitting

``` r

init <- c(b0 = 0, b_wt = 0, b_hp = 0)
fit <- inla_vanilla(logpost, init)
#> ✔ Found the posterior mode in 10 iterations    [8ms]
#> ✔ Applied VB mean correction; max |δ| = 0.48σ  [15ms]
#> ✔ Fitted 3 skew-normal posterior marginals     [11ms]
fit
#> ── INLAvanilla v26.12.26 ────────────────────── Skew-normal + one-step VB ──
#> 
#> Log marginal likelihood: -11.60 · Converged in 10 iterations (44ms)
#> 
#>           Mean     SD    2.5%     50%   97.5%    Mode
#> 1 b0    -1.104  0.615  -2.398  -1.072   0.017  -1.008
#> 2 b_wt  -5.12   1.35   -8.00   -5.03   -2.72   -4.85 
#> 3 b_hp   1.564  0.704   0.306   1.518   3.069   1.423
```

The header names the approximation: skew-normal marginals, with the VB
mean correction. The line under it gives the log marginal likelihood and
whether the fit converged: whether the mode search reached its solution,
and the VB correction too when it had to iterate. The table summarises
each parameter’s skew-normal marginal: the mean, standard deviation,
quantiles and mode. Had the fit raised a warning, or
[`summary()`](https://rdrr.io/r/base/summary.html) flagged one of its
checks, a line below the table would say so. Each step of the fit
reports as it finishes, with the time it took. `verbose = TRUE` adds a
full diagnostic of each step, and `silent = TRUE` prints nothing at all,
as in a simulation; the warnings it would have shown are kept in
`fit$warnings`. The fits below use `silent = TRUE`.

[`summary()`](https://rdrr.io/r/base/summary.html) adds diagnostics for
each stage:

``` r

summary(fit)
#> ── INLAvanilla v26.12.26 summary ────────────── Skew-normal + one-step VB ──
#> 
#> Log marginal likelihood: -11.595 · Converged in 10 iterations (44ms)
#> Laplace -11.709 + VB term 0.11
#> 257 logpost calls: mode 11ms, VB 16ms, marginals 12ms
#> 
#> ── Posterior marginals ──
#> 
#>           Mean     SD    2.5%     50%   97.5%    Mode
#> 1 b0    -1.104  0.615  -2.398  -1.072   0.017  -1.008
#> 2 b_wt  -5.12   1.35   -8.00   -5.03   -2.72   -4.85 
#> 3 b_hp   1.564  0.704   0.306   1.518   3.069   1.423
#> 
#> ── Diagnostics ──
#> 
#>         VB shift    NMAD  Unscanned  Ridge bend  Mean gap
#> 1 b0       -0.15  0.0091    0.00041       0.14      0.022
#> 2 b_wt     -0.48  0.017     0.0022        0.049    -0.013
#> 3 b_hp      0.28  0.0049    0.0018        0.022     0.054
#> 
#> ✔ Mode found in 10 iterations (Newton step 1.4e-07σ).
#> ✔ Hessian condition number 4.4, in SD units.
#> ✔ VB correction in one step: max shift 0.48σ.
#> ✔ Skew-normal fits: max NMAD 0.017, unscanned mass 0.0022, ridge bend 0.14,
#>   mean gap 0.054σ.
```

- **VB shift** is how far the VB mean correction moved each mean from
  the mode, in posterior SDs. The weight coefficient moves by nearly
  half an SD: the posterior is far from symmetric.
- **NMAD** measures how well the skew-normal fits the scanned
  log-posterior (the largest gap relative to the peak); small is good.
- **Unscanned** is the mass each skew-normal puts beyond the scanned
  window, 4 posterior SDs either side of the mode, where it is
  extrapolated. It is flagged above 0.05.
- **Ridge bend** is the log-density, in nats, that each scan misses 2
  SDs out, because it runs along a straight line, the conditional mode
  path, while the ridge of high density bends away from it. Above 0.25
  it is flagged: the marginal SD may then be about 10% too small. The
  intercept’s ridge bend is below that, and its marginal is only a
  little narrow, as the check against the exact posterior below shows.
- **Mean gap** compares the skew-normal mean with the VB-corrected mean,
  in posterior SDs. Both estimate the posterior mean, so they should
  agree; a large gap means the posterior is far from Gaussian and either
  may be off.

A flagged value is red in the table, and its check gets a line of its
own, marked “!”, below the table.

`diagnostics(fit)` returns the same checks as numbers, under the names
that INLAvaan’s
[`diagnostics()`](https://haziqj.ml/inlavanilla/reference/diagnostics.md)
uses, and
[`vignette("diagnostics", package = "inlavanilla")`](https://haziqj.ml/inlavanilla/articles/diagnostics.md)
explains each one.

### Seeing the skew

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
skew-normal marginal (solid), with the Laplace Gaussian (dashed) for
comparison:

``` r

plot(fit)
```

![Three density curves, one per coefficient. The skew-normal marginals
are visibly skewed; the dashed Gaussian curves are symmetric and shifted
towards zero.](inlavanilla_files/figure-html/plot-1.png)

The weight coefficient has a long tail away from zero, and the Gaussian,
centred at the mode, sits too close to zero.

## Checking against the exact posterior

With three parameters we can afford the exact posterior by brute force:
the log-posterior on a fine grid, normalised numerically. This is the
reference the approximations are trying to match.

``` r

s <- fit$summary
axes <- lapply(seq_len(3), function(j) {
  half <- 7 * s[j, "SD"]
  seq(s[j, "Mean"] - half, s[j, "Mean"] + half, length.out = 61)
})
grid <- as.matrix(expand.grid(axes))
eta <- X %*% t(grid)
lp <- colSums(y * eta - log1p(exp(eta))) +
  rowSums(dnorm(grid, 0, 2.5, log = TRUE))
w <- exp(lp - max(lp))

# Exact marginal quantiles, by the midpoint rule on each axis
exact_quantiles <- function(j, probs) {
  p <- tapply(w, grid[, j], sum)
  p <- as.numeric(p) / sum(p)
  approx(cumsum(p) - p / 2, axes[[j]], probs, ties = mean)$y
}
```

A caterpillar plot compares the exact posterior with the skew-normal
marginals and the Laplace Gaussian: thick bars are the central 50%
intervals, thin bars the 95% intervals, and dots the medians. The dotted
line is the exact median.

``` r

probs <- c(0.025, 0.25, 0.5, 0.75, 0.975)
sn_q <- summary(fit, probs = probs)$table[, paste0(100 * probs, "%")]
cols <- c(Exact = "grey20", `Skew-normal` = "#C2410C", Laplace = "#0F766E")

op <- par(
  mfrow = c(3, 1),
  mar = c(2.5, 7.5, 1.8, 1),
  mgp = c(2, 0.6, 0),
  las = 1
)
for (j in seq_len(3)) {
  q <- rbind(
    Exact = exact_quantiles(j, probs),
    `Skew-normal` = sn_q[j, ],
    Laplace = qnorm(probs, fit$mode[j], sqrt(fit$cov[j, j]))
  )
  at <- 3:1
  plot(range(q), c(0.5, 3.5), type = "n", yaxt = "n", xlab = "", ylab = "",
    main = names(init)[j], font.main = 1, bty = "n")
  abline(v = q["Exact", 3], lty = 3, col = "grey60")
  segments(q[, 1], at, q[, 5], at, col = cols, lwd = 1.5)
  segments(q[, 2], at, q[, 4], at, col = cols, lwd = 6, lend = 1)
  points(q[, 3], at, pch = 21, bg = "white", col = cols, cex = 1.3, lwd = 1.5)
  mtext(
    rownames(q),
    side = 2, at = at, line = 0.5, col = cols, adj = 1, cex = 0.8
  )
}
```

![Three panels, one per coefficient, each with three horizontal
intervals: exact, skew-normal and Laplace. The skew-normal intervals
line up with the exact ones; the Laplace intervals are symmetric and
shifted towards zero.](inlavanilla_files/figure-html/compare-1.png)

``` r

par(op)
```

The skew-normal intervals track the exact ones closely. The intercept’s
is a little narrow, by about 5%, as its ridge bend suggested. The
Laplace intervals are symmetric about the mode, so they cut the long
tails short and miss values on the far side.

The grid also gives the exact log marginal likelihood:

``` r

cell <- prod(vapply(axes, function(a) diff(a[1:2]), numeric(1)))
c(
  exact = max(lp) + log(sum(w) * cell),
  `VB-corrected` = fit$logml,
  Laplace = fit$logml_laplace
)
#>        exact VB-corrected      Laplace 
#>    -11.61846    -11.59505    -11.70894
```

The VB correction removes most of the error of the Laplace estimate.

## Supplying a gradient

Without a gradient,
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
uses finite differences of `logpost`. An analytic gradient makes the fit
faster and more accurate, and it pays off more as the number of
parameters grows. For logistic regression it is short:

``` r

grad <- function(theta) {
  eta <- as.numeric(X %*% theta)
  as.numeric(crossprod(X, y - plogis(eta))) - theta / 2.5^2
}
fit_g <- inla_vanilla(logpost, init, grad = grad, silent = TRUE)
max(abs(fit_g$summary - fit$summary))
#> [1] 0.0009988707
rbind(finite_differences = fit$counts, gradient = fit_g$counts)
#>                    logpost grad hess
#> finite_differences     257    0    0
#> gradient                96   51    0
```

The two fits agree to several decimal places, and the gradient version
calls `logpost` less often.
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
compares a supplied gradient with `logpost` at the mode, at no extra
cost, and warns if they disagree, which catches most slips in
hand-derived gradients.

## Cheaper approximations

The VB correction and the skew-normal marginals are optional, and
independent of each other. `vb_correction = "none"` skips the VB
correction, and `marginal_method = "gaussian"` skips the scans and keeps
the Gaussian marginals. With both, the fit is the Laplace approximation
alone. The default correction, `vb_correction = "onestep"`, takes one
Newton step from the mode. `vb_correction = "full"` iterates to the VB
solution, at a higher cost and to much the same answer.

``` r

fit_fast <- function(...) {
  inla_vanilla(logpost, init, silent = TRUE, ...)
}
# Named as the header of print() names them
fits <- list(
  `Skew-normal + one-step VB` = fit,
  `Skew-normal + full VB` = fit_fast(vb_correction = "full"),
  `Skew-normal` = fit_fast(vb_correction = "none"),
  `Laplace + one-step VB` = fit_fast(marginal_method = "gaussian"),
  Laplace = fit_fast(vb_correction = "none", marginal_method = "gaussian")
)
round(t(sapply(fits, function(f) {
  c(
    calls = f$counts[["logpost"]],
    logml = f$logml,
    f$summary["b_wt", c("Mean", "2.5%", "97.5%")]
  )
})), 2)
#>                           calls  logml  Mean  2.5% 97.5%
#> Skew-normal + one-step VB   257 -11.60 -5.12 -8.00 -2.72
#> Skew-normal + full VB       261 -11.62 -5.12 -8.00 -2.72
#> Skew-normal                 205 -11.71 -5.12 -8.00 -2.72
#> Laplace + one-step VB       148 -11.60 -5.10 -7.56 -2.64
#> Laplace                      96 -11.71 -4.51 -6.97 -2.05
```

Without the VB correction the skew-normal marginals are the same,
because they are scanned around the mode, but the log marginal
likelihood is the Laplace one. The VB correction moves the Gaussian’s
centre most of the way to the posterior mean, but a Gaussian cannot
follow the long tail. With a gradient the default correction costs about
one numerical Hessian. Without one it takes the expected gradient from
values of `logpost` alone, and still costs less than finding the mode.
As the number of parameters grows, the marginals become the slowest
stage.

## Derived quantities

[`sampling()`](https://haziqj.ml/inlavanilla/reference/sampling.md)
draws from the approximate joint posterior. The draws come from the
skew-normal marginals, coupled by a Gaussian copula, and never call
`logpost`, so even large numbers of draws are cheap:

``` r

set.seed(2026)
draws <- sampling(fit, nsamp = 10000)
head(draws, 3)
#>              b0      b_wt      b_hp
#> [1,] -0.7657930 -5.309342 0.3008171
#> [2,] -1.7688215 -3.819659 1.2958496
#> [3,] -0.9887957 -4.875465 1.0419249
```

Its `fun` argument maps each draw to any quantity of interest. Here is
the weight, in pounds, at which a car of average horsepower is equally
likely to be manual or automatic. That is where the linear predictor
crosses zero, a ratio of coefficients and so skewed:

``` r

wt_mean <- mean(mtcars$wt)
wt_sd <- sd(mtcars$wt)
crossover <- sampling(fit, nsamp = 10000, fun = function(theta) {
  1000 * (wt_mean - wt_sd * theta[["b0"]] / theta[["b_wt"]])
})
quantile(crossover, c(0.025, 0.5, 0.975))
#>     2.5%      50%    97.5% 
#> 2736.338 3011.620 3217.324
```

The same idea gives the whole fitted curve. Here is the probability of a
manual gearbox against weight, for a car of average horsepower, with a
95% credible band:

``` r

wt_grid <- seq(1.5, 5.5, length.out = 100)
z_grid <- (wt_grid - wt_mean) / wt_sd
prob <- sampling(fit, nsamp = 4000, fun = function(theta) {
  plogis(theta[["b0"]] + theta[["b_wt"]] * z_grid)
})
band <- apply(prob, 2, quantile, c(0.025, 0.5, 0.975))

plot(
  mtcars$wt, mtcars$am,
  pch = 16, col = "grey40", xlab = "Weight (1000 lbs)",
  ylab = "P(manual)", las = 1, bty = "n"
)
polygon(
  c(wt_grid, rev(wt_grid)), c(band[1, ], rev(band[3, ])),
  col = adjustcolor("#C2410C", 0.25), border = NA
)
lines(wt_grid, band[2, ], col = "#C2410C", lwd = 2)
```

![Posterior probability of a manual gearbox falling with car weight,
with a shaded 95% band, and the 32 cars plotted at 0 and
1.](inlavanilla_files/figure-html/curve-1.png)

## Comparing models

The log marginal likelihood compares models through Bayes factors. Does
horsepower help, once weight is known? To fit the same model to other
data, we write a function that takes the data and returns the
log-posterior:

``` r

make_logpost <- function(X, y) {
  function(theta) {
    eta <- as.numeric(X %*% theta)
    sum(dbinom(y, 1, plogis(eta), log = TRUE)) +
      sum(dnorm(theta, 0, 2.5, log = TRUE))
  }
}
fit_wt <- inla_vanilla(
  make_logpost(X[, 1:2], y),
  c(b0 = 0, b_wt = 0),
  silent = TRUE
)
log_bf <- fit$logml - fit_wt$logml
log_bf
#> [1] 1.410803
```

A log Bayes factor of 1.4 favours the model with horsepower, by a factor
of about 4.

The log marginal likelihood estimates \\\log p(y)\\ only when `logpost`
returns the full \\\log p(y, \vartheta)\\, with every normalising
constant of the likelihood and the prior. Here
[`dbinom()`](https://rdrr.io/r/stats/Binomial.html) and
[`dnorm()`](https://rdrr.io/r/stats/Normal.html) include theirs.

To compare models by how well they predict new data instead, write the
log-likelihood as one term per observation and use
[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md): see
[`vignette("model-comparison", package = "inlavanilla")`](https://haziqj.ml/inlavanilla/articles/model-comparison.md).

## Constrained parameters

The approximation works on an unconstrained scale[^1], where each
parameter is free to take any real value. Reparameterise anything
constrained, such as a standard deviation as its log, a probability as
its logit, or a correlation as its Fisher \\z\\. The parameterisation
also matters for accuracy, since each parameter’s skew-normal lives on
the scale you choose, and scales on which the posterior is closer to
Gaussian work better.

`logpost` is then the log density of the parameters you pass. A prior
stated on the natural scale needs the log-Jacobian of the
transformation. For the share of manual cars \\p\\, with a uniform
prior, on the logit scale \\\vartheta = \operatorname{logit} p\\, the
Jacobian is \\dp / d\vartheta = p(1 - p)\\. We name the parameter
`logit_p`, for the scale it is on:

``` r

logpost_p <- function(theta) {
  p <- plogis(theta[["logit_p"]])
  sum(dbinom(y, 1, p, log = TRUE)) +
    dbeta(p, 1, 1, log = TRUE) + # prior on p ...
    log(p) + log1p(-p) # ... and the Jacobian
}
fit_p <- inla_vanilla(logpost_p, c(logit_p = 0), silent = TRUE)
fit_p
#> ── INLAvanilla v26.12.26 ────────────────────── Skew-normal + one-step VB ──
#> 
#> Log marginal likelihood: -23.17 · Converged in 4 iterations (13ms)
#> 
#>        Mean      SD    2.5%     50%   97.5%    Mode
#> 1 p  0.4118  0.0832  0.2550  0.4101  0.5782  0.4063
#> 
#> ℹ Natural scale: p = plogis(logit_p).
```

A parameter named `log_x`, `logit_x` or `atanh_x` is reported on its
natural scale, as `x`: here the fit is made on the logit scale and the
table gives \\p\\. Only the reporting changes, so `logpost` still
receives `logit_p` and still needs its Jacobian. The summary matches the
exact Beta posterior:

``` r

rbind(
  inlavanilla = fit_p$summary["p", c("2.5%", "50%", "97.5%")],
  exact = qbeta(c(0.025, 0.5, 0.975), 1 + sum(y), 1 + sum(1 - y))
)
#>                  2.5%       50%     97.5%
#> inlavanilla 0.2549610 0.4100506 0.5781525
#> exact       0.2547618 0.4100149 0.5786063
```

[`vignette("natural-scale", package = "inlavanilla")`](https://haziqj.ml/inlavanilla/articles/natural-scale.md)
has the transforms, what is and is not mapped back, and how to switch it
off.

## Gradients for free, and compiled code

[RTMB](https://github.com/kaskr/RTMB) gives the exact gradient of a
log-posterior written in R, by automatic differentiation, with nothing
to derive and no compiler. The log-posterior above needs only RTMB’s
versions of its densities:

``` r

logpost_rtmb <- function(theta) {
  eta <- as.numeric(X %*% theta)
  sum(RTMB::dbinom(y, 1, RTMB::plogis(eta), log = TRUE)) +
    sum(RTMB::dnorm(theta, 0, 2.5, log = TRUE))
}
obj <- RTMB::MakeADFun(
  function(p) logpost_rtmb(p$theta),
  list(theta = unname(init)),
  silent = TRUE
)
fit_rtmb <- inla_vanilla(obj$fn, init, grad = obj$gr)
```

RTMB gives the Hessian too, as `obj$he`, and
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
takes it as `hess`, after `grad`, as
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) does:
`inla_vanilla(obj$fn, init, grad = obj$gr, hess = obj$he)`. The fit is
the same, but its mode is found more precisely and it takes a little
less time.

Any R function works as `logpost`, `grad` and `hess`, including compiled
code from Rcpp or TMB. A TMB template usually returns the negative
log-posterior, to be minimised, so negate its `obj$fn`, `obj$gr` and
`obj$he`.

The articles [Speeding up with
Rcpp](https://haziqj.ml/inlavanilla/articles/rcpp.md) and [Gradients and
Hessians with RTMB](https://haziqj.ml/inlavanilla/articles/rtmb.md) work
through both routes for a structural equation model with 39 parameters.
C++ makes each call about ten times faster than R. A gradient from RTMB
makes the fit more accurate and several times faster than R.

## Using several cores

The skew-normal scans can run in parallel, since no parameter’s scan
depends on another’s. We ask for this with `cores`, which needs the
optional [future](https://future.futureverse.org) package. The
`availableCores()` of [parallelly](https://parallelly.futureverse.org),
which comes with future, counts the cores this machine offers, and
respects any limit set on a shared machine. Here `omit = 1` leaves one
free for everything else:

``` r

cores <- parallelly::availableCores(omit = 1)
fit_par <- inla_vanilla(logpost, init, marginal_scan = "laplace", cores = cores)
```

The results and the progress line are those of a serial fit, and
[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md) and
[`waic()`](https://haziqj.ml/inlavanilla/reference/loo.md) use the same
setting. A long scan uses every core, a shorter one fewer, and a scan
expected to take under a second stays serial, so `cores` changes nothing
on a model as small as this one. The gain depends on how much of the fit
is scanning: the mode, the Hessian and the VB correction stay serial.
With `marginal_scan = "laplace"` the scans are nearly the whole fit, and
a logistic regression with 40 parameters went from 25.5 s to 3.6 s on 12
cores. With the default scan they are about half of a slow fit, and that
fit gained about 1.5 times.

In a terminal on macOS or Linux the workers are forks of the R session,
which share everything. In RStudio, on Windows and in Positron, whose
console refuses to fork, they are separate R sessions: these need the
package installed, and are sent your functions and data. A log-posterior
written in R needs nothing more. Compiled code cannot always be sent, so
the fit first checks that a worker gets the same value at the mode, and
otherwise runs serially with a message. The articles [Speeding up with
Rcpp](https://haziqj.ml/inlavanilla/articles/rcpp.md) and [Gradients and
Hessians with RTMB](https://haziqj.ml/inlavanilla/articles/rtmb.md) show
what to do then.

With `cores` left unset, a fit follows a plan set with
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
and is serial if there is none. `cores = 1` is serial whatever the plan.

## References

Jamil, H., & Rue, H. (2026a). Approximate Bayesian inference for
structural equation models using integrated nested Laplace
approximations. *Psychometrika*. Advance online publication.
<https://doi.org/10.1017/psy.2026.10170>

Jamil, H., & Rue, H. (2026b). *Implementation and workflows for
INLA-based approximate Bayesian structural equation modelling*
(arXiv:2604.00671 \[stat.CO\]). arXiv.
<https://doi.org/10.48550/arXiv.2604.00671>

[^1]: In practice, it is enough for the posterior to sit well away from
    any boundary. Apart from the search for the mode, the fit evaluates
    `logpost` only within about 4 posterior SDs of the mode (the width
    of the skew-normal scans), so a variance can stay on its natural
    scale if its posterior is far from zero. The optimiser may still
    stray onto illegal values on its way to the mode, so have `logpost`
    return `-Inf` there: it then steps back instead of raising warnings
    or errors.
