# Deviance information criterion for an INLAvanilla fit

`dic()` gives the deviance information criterion (DIC) of a fit, and its
effective number of parameters, from posterior draws, as INLAvaan does.

It needs the log-likelihood apart from the log-prior, which
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
never sees. You supply it as `loglik`, as for
[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md) and
[`waic()`](https://haziqj.ml/inlavanilla/reference/loo.md).

## Usage

``` r
dic(object, ...)

# Default S3 method
dic(object, ...)

# S3 method for class 'inla_vanilla'
dic(object, loglik, ..., nsamp = 1000L)
```

## Arguments

- object:

  An object of class `inla_vanilla`.

- ...:

  Further arguments passed to `loglik`, such as the data. As in
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html), a name that
  abbreviates `object` or `loglik` (such as `l`) would be taken as that
  argument, so give such data a longer name.

- loglik:

  A function `loglik(theta, ...)` returning the log-likelihood at the
  named parameter vector `theta` (on the scale of `logpost`): its terms,
  as for [`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md), or
  their sum.

- nsamp:

  Number of posterior draws, at least 2. It comes after the dots, so it
  must be named in full.

## Value

An object of class `inla_vanilla_dic`: a list with

- `estimates`: a matrix with rows `d_bar` (the posterior mean of the
  deviance, \\\bar D\\), `d_hat` (the deviance at the posterior mean,
  \\D(\tilde\vartheta)\\), `p_dic` (the effective number of parameters,
  `d_bar` less `d_hat`) and `dic` (`d_bar` plus `p_dic`), and columns
  `Estimate` and `MCSE`. `d_hat` uses no draws, so its `MCSE` is zero;

- `loglik`: the log-likelihood at each draw;

- `theta`: the posterior mean, where `d_hat` is taken;

- `nsamp`: the number of draws, and `dropped`: how many of them were
  left out;

- `calls`: the number of calls of `loglik`;

- `warnings`: the messages of any warnings raised.

## Details

Write \\\ell(\vartheta) = \log p(y \mid \vartheta)\\ for the
log-likelihood, the sum of what `loglik` returns, and \\D(\vartheta) =
-2 \ell(\vartheta)\\ for the deviance. Then \$\$\bar D = E\[D(\vartheta)
\mid y\], \qquad p_D = \bar D - D(\tilde\vartheta), \qquad \mathrm{DIC}
= \bar D + p_D,\$\$ where \\\tilde\vartheta\\ is the VB-corrected
posterior mean of the fit (the mode when `vb_correction = "none"`), on
the scale of `logpost`. \\\bar D\\ is the mean of the deviance over
`nsamp` draws from the approximate posterior, those of
[`sampling()`](https://haziqj.ml/inlavanilla/reference/sampling.md). A
lower DIC is better.

The draws make the result random: set a seed for the same numbers again.
`MCSE` is the Monte Carlo standard error of each estimate, the standard
deviation of the deviance over the draws divided by \\\sqrt{S}\\ for
\\\bar D\\ and \\p_D\\, and twice that for the DIC, with \\S\\ the
number of draws used. It is not the uncertainty of the DIC as an
estimate of predictive accuracy. Take more draws when it is not small
against the difference between two models. The cost is one call of
`loglik` for each draw, and one more. A call that runs for more than
half a second shows a progress line, which is cleared when the work is
done.

**What `loglik` must be.** `dic()` uses the sum of what `loglik`
returns, and that sum must be the whole log-likelihood of the data, with
every constant. So `loglik` may return a single number: `logpost` less
the log-prior, when the log-posterior is easier to write than its parts,
or the log-likelihood of a model whose units are not independent.
[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md) and
[`waic()`](https://haziqj.ml/inlavanilla/reference/loo.md) need more,
one term for each unit, and for units that are not independent their
terms are not those of `dic()`: see the section on units that are not
independent in
[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md). Give each
function its own `loglik` then.

**What to compare.** The DIC compares fits to the same data, each with
the whole log-likelihood and the same constants. The posterior mean
depends on the scale of the parameters, and so does the DIC, a little:
keep one scale for the models compared.

**Draws that are left out.** A draw at which the log-likelihood is not
finite is left out, with a warning. The approximate posterior can put a
little mass where the model has none, at the edge of a parameter's range
for example. When \\p_D\\ is negative the DIC is not reliable, and a
warning says so: the deviance at the posterior mean is then above its
posterior average, as it can be for a strongly skewed or multimodal
posterior.

## Silent fits

On a fit made with `silent = TRUE`, `dic()` prints nothing and raises no
warnings, its own or those of `loglik`. The warnings are kept in the
result's `warnings`.

## References

Spiegelhalter, D. J., Best, N. G., Carlin, B. P., & van der Linde, A.
(2002). Bayesian measures of model complexity and fit. *Journal of the
Royal Statistical Society Series B: Statistical Methodology*, *64*(4),
583–639. <https://doi.org/10.1111/1467-9868.00353>

## See also

[`loo()`](https://haziqj.ml/inlavanilla/reference/loo.md) and
[`waic()`](https://haziqj.ml/inlavanilla/reference/loo.md), which take
`loglik` in the same way.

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
#> ✔ Fitted 2 skew-normal posterior marginals     [5ms]
set.seed(1)
dic(fit, loglik)
#> ── Deviance information criterion ──────────────────────────── 1000 draws ──
#> 
#>        Estimate  MCSE
#> d_bar      37.8   0.1
#> d_hat      35.6   0.0
#> p_dic       2.1   0.1
#> dic        39.9   0.1

# The sum is enough: here it is logpost less the log-prior
set.seed(1)
dic(fit, function(theta) logpost(theta) - logprior(theta))
#> ── Deviance information criterion ──────────────────────────── 1000 draws ──
#> 
#>        Estimate  MCSE
#> d_bar      37.8   0.1
#> d_hat      35.6   0.0
#> p_dic       2.1   0.1
#> dic        39.9   0.1
```
