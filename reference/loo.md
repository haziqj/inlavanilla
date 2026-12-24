# Leave-one-out cross-validation and WAIC for an INLAvanilla fit

`loo()` estimates how well the model predicts new data by leave-one-out
cross-validation (LOO), and `waic()` by the widely applicable
information criterion. Both work from the fit alone, with no refitting
and no posterior draws, by a second-order Taylor expansion of each
unit's log-likelihood (Alhyari et al., 2026), as in INLAvaan.

Both need the log-likelihood split into one term per observation, or per
independent unit, which
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
never sees. You supply it as `loglik`: write the log-likelihood terms
and the log-prior as separate functions, and `logpost` as their sum.

## Usage

``` r
loo(object, ...)

waic(object, ...)

# Default S3 method
loo(object, ...)

# Default S3 method
waic(object, ...)

# S3 method for class 'inla_vanilla'
loo(object, loglik, ..., hessian = c("full", "diagonal"))

# S3 method for class 'inla_vanilla'
waic(object, loglik, ..., hessian = c("full", "diagonal"))
```

## Arguments

- object:

  An object of class `inla_vanilla`.

- ...:

  Further arguments passed to `loglik`, such as the data. As in
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html), a name that
  abbreviates `object` or `loglik` (such as `l`) would be taken as that
  argument, so give such data a longer name. If the loo package is
  attached after inlavanilla, its generics `loo(x, ...)` and
  `waic(x, ...)` are the ones called, and they take an argument named
  `x` as the fit: then do not name data `x`, or call
  `inlavanilla::loo()`.

- loglik:

  A function `loglik(theta, ...)` returning the log-likelihood terms,
  one per observation or independent unit, at the named parameter vector
  `theta` (on the scale of `logpost`). Their sum plus the log-prior is
  `logpost`, when the units are independent (see the section on units
  that are not). Names, if any, label the units.

- hessian:

  `"full"` (the default) takes every second derivative of each unit's
  log-likelihood, with \\m^2 + m + 1\\ calls of `loglik`. `"diagonal"`
  takes the scores and the trace only, with \\2m + 1\\ calls: see the
  Details. It comes after the dots, so it must be named in full.

## Value

`loo()` returns an object of class `inla_vanilla_loo`, which also has
class `loo`: a list with

- `estimates`: a matrix with rows `elpd_loo`, `p_loo` and `looic` and
  columns `Estimate` and `SE`;

- `pointwise`: a matrix with one row per unit and columns `elpd_loo`
  (the log CPO), `p_loo`, `looic` and `k` (the unit's largest leverage,
  or the sum of its leverages with `hessian = "diagonal"`);

- `order`: the order of the expansion used, 2 or 1 (1 with
  `hessian = "diagonal"`, where the trace is added to the first order);

- `elpd_gap` and `pd_trace`: the two sides of the curvature check (see
  the Details), `NA` unless the expansion is of second order;

- `hessian`: `"full"` or `"diagonal"`;

- `first_order_units`: the units whose second-order term does not exist,
  if any, and with `hessian = "diagonal"`, `trace_units`: the units
  whose leverages add up to 1 or more;

- `theta`: the point of the expansion, and `calls`: the number of calls
  of `loglik`;

- `warnings`: the messages of any warnings raised.

`waic()` returns an object of class `inla_vanilla_waic` (also `waic` and
`loo`) with the same layout, with rows and columns `elpd_waic`, `p_waic`
and `waic`.

## Details

Write \\\ell_u(\vartheta) = \log p(y_u \mid \vartheta)\\ for the
log-likelihood of unit \\u\\. The leave-one-out predictive density of
unit \\u\\, its conditional predictive ordinate, is \$\$\mathrm{CPO}\_u
= p(y_u \mid y\_{-u}) = 1 / E\[1 / p(y_u \mid \vartheta) \mid y\],\$\$
an expectation over the full posterior. The posterior is taken as the
Gaussian \\N(\tilde\vartheta, \Omega)\\ of the fit, with the
VB-corrected mean (the mode when `vb_correction = "none"`) and the
Laplace covariance, and \\\ell_u\\ is expanded to second order about
\\\tilde\vartheta\\, with score \\s_u\\ and Hessian \\H_u\\. The
expectation is then a Gaussian integral: \$\$\log \mathrm{CPO}\_u =
\ell_u - \tfrac12 s_u^\top (\Omega^{-1} + H_u)^{-1} s_u + \tfrac12 \log
\|I + \Omega H_u\|.\$\$ The same expansion gives the log pointwise
predictive density \$\$\mathrm{lpd}\_u = \log E\[p(y_u \mid \vartheta)
\mid y\] = \ell_u + \tfrac12 s_u^\top (\Omega^{-1} - H_u)^{-1} s_u -
\tfrac12 \log \|I - \Omega H_u\|\$\$ and the WAIC penalty
\\p\_{\mathrm{waic},u} = \mathrm{Var}\[\ell_u(\vartheta)\] = s_u^\top
\Omega s_u + \tfrac12 \mathrm{tr}\[(\Omega H_u)^2\]\\. Then
\\\mathrm{elpd}\_{\mathrm{loo}} = \sum_u \log \mathrm{CPO}\_u\\,
\\p\_{\mathrm{loo}} = \sum_u (\mathrm{lpd}\_u - \log \mathrm{CPO}\_u)\\,
\\\mathrm{elpd}\_{\mathrm{waic}} = \sum_u (\mathrm{lpd}\_u -
p\_{\mathrm{waic},u})\\, and `looic` and `waic` are \\-2\\ times the
elpd. Each standard error is \\\sqrt{n \\ \mathrm{Var}}\\ of the
pointwise terms over the \\n\\ units, as in the loo package.

The scores and Hessians come from finite differences of `loglik` along
the axes of the symmetric square root of \\\Omega\\, taken on the
correlation scale, a hundredth of a posterior SD apart: \\m^2 + m + 1\\
calls of `loglik` for \\m\\ parameters, each returning every unit.

**The diagonal shortcut.** With `hessian = "diagonal"` only the \\2m +
1\\ calls along the axes are made. They give each score and the diagonal
of each Hessian in those axes, and so the trace \\\mathrm{tr}(\Omega
H_u)\\. To first order in the leverages, \\\log \|I + \Omega H_u\| =
\mathrm{tr}(\Omega H_u)\\, and then \$\$\log \mathrm{CPO}\_u = \ell_u -
\tfrac12 s_u^\top \Omega s_u + \tfrac12 \mathrm{tr}(\Omega H_u),\$\$
with \\p_u = s_u^\top \Omega s_u\\ for both criteria, which then agree
unit by unit. Summed over the units, the trace is minus the effective
number of parameters of the likelihood, \\p_D = \mathrm{tr}(-\Omega
\sum_u H_u)\\, so the total is the first-order one less \\p_D / 2\\,
which is what the first order alone leaves out (Alhyari et al., 2026).
The terms dropped are of second order in the leverages, about \\m^2 /
n\\ in all for \\n\\ units of similar weight. Use it when every unit is
a small part of the data and \\m^2\\ calls are too many. The `k`
reported is then the sum of a unit's leverages, \\-\mathrm{tr}(\Omega
H_u)\\, and a unit at 1 or more gives a warning.

A call that runs for more than half a second shows a progress line,
which counts the calls of `loglik`: that is where the time goes, because
the scores and Hessians come from differences of `loglik`. The line is
cleared when the work is done.

The calls use the `cores` of the fit, or the plan set with
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
when the fit has none, as the scans of
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
do (see its section on parallel computation), with the same results as a
serial run. Calls expected to take under a second in all stay serial.

**The curvature check.** For a second-order LOO,
[`print()`](https://rdrr.io/r/base/print.html) shows the first-order
total less the second-order total (`elpd_gap`) beside \\p_D / 2\\, with
\\p_D = \mathrm{tr}(-\Omega \sum_u H_u)\\ (`pd_trace`). The gap
approaches \\p_D / 2\\ from above as the units grow in number. Both
sides come from the same expansion, so the error of the Gaussian
approximation is in both and much of it cancels. A large excess of the
gap over \\p_D / 2\\ says that the second-order expansion has not
settled over the sample. Nothing is flagged: the excess is reported, and
its reading is left to you, as in INLAvaan. The leverage of each unit is
in `pointwise[, "k"]`.

**Existence and the leverage k.** For each unit, the eigenvalues \\k\\
of \\-\Omega H_u\\ are the shares of the posterior precision the unit
carries along its directions. The second-order \\\log \mathrm{CPO}\_u\\
exists only when every \\k \< 1\\: at \\k \ge 1\\, the rest of the data
and the prior cannot identify some combination of the parameters without
the unit, and \\E\[1 / p(y_u \mid \vartheta)\]\\ diverges. If any unit
fails, every LOO estimate falls back to the first-order \\\log
\mathrm{CPO}\_u = \ell_u - \tfrac12 s_u^\top \Omega s_u\\, with a
warning naming the units, rather than mixing orders or dropping units.
The largest \\k\\ of each unit is reported as `k`, a measure of its
influence. Likewise the second-order \\\mathrm{lpd}\_u\\ needs every \\k
\> -1\\. Where that fails, WAIC falls back to first order, at which it
equals the first-order LOO, and `p_loo` uses the first-order term for
that unit.

The expansion rests on the Gaussian approximation of the posterior, as
the VB correction does. A cross-check that uses the skew-normal
marginals is Pareto-smoothed importance sampling on copula draws:
`loo::loo(sampling(fit, 4000, fun = loglik, ...))`.

## Units that are not independent

The expansion rests on one fact about a unit: its predictive density
given the rest of the data is \\1 / E\[1 / p(y_u \mid y\_{-u},
\vartheta) \mid y\]\\. For independent units \\p(y_u \mid y\_{-u},
\vartheta)\\ is the unit's own term of the log-likelihood, \\p(y_u \mid
\vartheta)\\. For units that are not independent given the parameters,
as in a spatial or a time-series model whose latent variables are
integrated out, it is the conditional density of the unit given the
other units, and `loglik` must return its logarithm for each unit. Those
terms do not sum to the log-likelihood. So they are not the `loglik` of
[`dic()`](https://haziqj.ml/inlavanilla/reference/dic.md), which needs
that sum, and the `loglik` of
[`dic()`](https://haziqj.ml/inlavanilla/reference/dic.md) is not theirs:
write one function for each.

## Silent fits

On a fit made with `silent = TRUE`, `loo()` and `waic()` print nothing
and raise no warnings, their own or those of `loglik`; the warnings are
kept in the result's `warnings`, and a fallback to first order shows in
`order` and `first_order_units`.

## Other objects

For any other object, `loo()` and `waic()` call the loo package's
functions of the same name, if it is installed, so attaching inlavanilla
after loo (or a package that uses it, such as rstan or brms) does not
get in their way.

## Comparing models

The results have the layout of the loo package's objects, so
[`loo::loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html)
compares fits to the same units. By hand, with `d` the difference of two
fits' `pointwise[, "elpd_loo"]`, the difference in elpd is `sum(d)` with
standard error `sqrt(length(d)) * sd(d)`.

## References

Alhyari, M., Jamil, H., Montcho, H., & Rue, H. (2026). *Deterministic
leave-one-cluster-out cross-validation for multilevel Bayesian
structural equation models* (arXiv:2609.00670 \[stat.ME\]). arXiv.
<https://doi.org/10.48550/arXiv.2609.00670>

Vehtari, A., Gelman, A., & Gabry, J. (2017). Practical Bayesian model
evaluation using leave-one-out cross-validation and WAIC. *Statistics
and Computing*, *27*(5), 1413–1432.
<https://doi.org/10.1007/s11222-016-9696-4>

Watanabe, S. (2010). Asymptotic equivalence of Bayes cross validation
and widely applicable information criterion in singular learning theory.
*Journal of Machine Learning Research*, *11*, 3571–3594.
<https://jmlr.org/papers/v11/watanabe10a.html>

## Examples

``` r
# Poisson counts: is a log-linear trend better than a constant rate?
y <- c(2, 3, 6, 7, 8, 9, 10, 12, 15)
time <- seq_along(y) - 5

loglik <- function(theta) {
  dpois(y, exp(theta[["a"]] + theta[["b"]] * time), log = TRUE)
}
logprior <- function(theta) sum(dnorm(theta, 0, 5, log = TRUE))
logpost <- function(theta) sum(loglik(theta)) + logprior(theta)

fit <- inla_vanilla(logpost, c(a = 0, b = 0))
#> ✔ Found the posterior mode in 9 iterations     [2ms]
#> ✔ Applied VB mean correction; max |δ| = 0.12σ  [1ms]
#> ✔ Fitted 2 skew-normal posterior marginals     [6ms]
loo(fit, loglik)
#> ── Leave-one-out cross-validation ───────────────── 9 units, second-order ──
#> 
#>           Estimate   SE
#> elpd_loo     -19.2  0.8
#> p_loo          0.6  0.2
#> looic         38.3  1.6
#> 
#> ── Curvature check ──
#> 
#> first-to-second-order gap         1.2
#> pD/2 (trace)                      1.0
#> excess over pD/2 (trace)       +22.4%
#> 
#> ℹ The gap approaches pD/2 (trace) from above. A large excess says the
#>   second-order expansion has not settled over the sample.
waic(fit, loglik)
#> ── WAIC ─────────────────────────────────────────── 9 units, second-order ──
#> 
#>            Estimate   SE
#> elpd_waic     -19.1  0.8
#> p_waic          0.6  0.1
#> waic           38.3  1.6
```
