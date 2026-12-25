# Continuous-time structural equation models

Continuous-time structural equation models (CTSEM; [Driver et al.,
2017](#ref-driver2017continuous); [Driver & Voelkle,
2018](#ref-driver2018hierarchical)) describe the dynamics of latent
processes in continuous time and link them to observations. For example,
stress levels cannot be directly observed but can be inferred from
questionnaire responses measuring how anxious an individual feels. In
practice, such observations, whether collected through questionnaires or
wearable devices, are often irregularly spaced in time, making CTSEMs
particularly suitable for modeling these data.

However, as the number of individuals and observations per individual
increase, the computational cost of Bayesian inference can become
substantial. To address this computational challenge, this article
presents an efficient approach to likelihood evaluation by exploiting
the Gaussian Markov structure of the latent processes, enabling fast
Bayesian inference with the INLA-based method of Jamil & Rue
([2026](#ref-jamil2026approximate)).

We work through the log-posterior and use RTMB to compute its gradient.
If you already have a `ctsem` model, [its Julia backend can supply
both](#using-ctsem).

## Model

Consider a random-intercept continuous-time cross-lagged model with two
items and two latent processes. The cross-lagged structure allows the
two latent processes to influence each other over time, while the random
intercepts account for individual differences in responses. For example,
anxiety and feelings of being overwhelmed may influence each other over
time. Moreover, even at the same latent level of anxiety, some
individuals may consistently report higher levels of anxiety than
others. The random-intercept captures such individual-specific
differences. Note that the code provided here is only applicable to
models with two observed items and a 2-dimensional latent state.

![Path diagram of two latent processes, eta 1 and eta 2, at three
occasions. Each process affects itself and the other at the next
occasion. Each item is measured by its own process and has a random
intercept shared by all occasions.](ctsem-diagram.svg)

The model for one individual at three unequally spaced occasions.
Circles are the latent processes, squares the observed items, and grey
circles the random intercepts. The orange arrows are the dynamics, whose
strength depends on the time gap \\\Delta_j\\ between occasions (the
subscript \\s\\ is dropped).

### Observation model

There are \\N\\ individuals. Individual \\s = 1, \dots, N\\ is observed
at \\T_s\\ time points \\t\_{s1} \< \dots \< t\_{sT_s}\\. These need not
be equally spaced, and both their number and their values may differ
between individuals. Write \\\Delta\_{sj} = t\_{sj} - t\_{s,j-1}\\ for
the time gaps. For individual \\s\\ at time \\t\\, the observation model
is given by \\ \vec{y}\_s(t) = \vec{\nu} + \vec{u}\_s +
\vec{\eta}\_s(t) + \vec{\epsilon}\_s(t), \\ where

- \\\vec{y}\_s(t) \in \mathbb{R}^2\\ is the observed response.
- \\\vec{\nu} \in \mathbb{R}^2\\ is the population-level intercept.
- \\\vec{u}\_s \sim \mathcal{N}\_2(\vec{0}, \Phi)\\ is the
  individual-specific random intercept.
- \\\vec{\eta}\_s(t) \in \mathbb{R}^2\\ is the latent state.
- \\\vec{\epsilon}\_s(t) \sim \mathcal{N}\_2(\vec{0}, R)\\ is the
  measurement error.

### Latent model

Assume that the latent states follow a bivariate Ornstein-Uhlenbeck (OU)
process given by

\\ d\vec{\eta}\_s(t) = A\vec{\eta}\_s(t)\\dt + G\\d\vec{W}\_s(t), \\

where

\\ A = \begin{pmatrix} a\_{11} & a\_{12} \\ a\_{21} & a\_{22}
\end{pmatrix} \quad\text{and}\quad G = \begin{pmatrix} \sigma_1 & 0 \\
\sigma_2\rho_G & \sigma_2\sqrt{1-\rho_G^2} \end{pmatrix}. \\

The matrices \\A\\ and \\G\\ represent the drift and diffusion
coefficients of the latent process, respectively, and \\\vec{W}\_s(t)\\
is a standard bivariate Wiener process. Here, \\\sigma_1\\ and
\\\sigma_2\\ are the diffusion standard deviations, and \\\rho_G\\ is
the diffusion correlation. Each individual’s process starts from its
stationary distribution, which is the option `stationary = TRUE` in
`ctsem`.

## Prior and initialization

Following the prior specification in the `ctsem` package, standard
normal priors are assigned to all raw parameters, with an additional
penalty for extreme correlations. All raw parameters are initialized to
zero. The transformations from the raw parameters to the model
parameters are given below, where \\s(x)=\log(1+e^x)\\.

| Raw parameter | Model parameter | Transformation |
|----|----|----|
| \\\theta_1\\ (`A11`) | \\a\_{11}\\ | \\-10^{-6}-2s(-2\theta_1)\\ |
| \\\theta_2\\ (`A12`) | \\a\_{12}\\ | \\\theta_2\\ |
| \\\theta_3\\ (`A21`) | \\a\_{21}\\ | \\\theta_3\\ |
| \\\theta_4\\ (`A22`) | \\a\_{22}\\ | \\-10^{-6}-2s(-2\theta_4)\\ |
| \\\theta_5\\ (`g11`) | Diffusion SD \\\sigma_1\\ | \\10^{-10}+10s(2\theta_5)\\ |
| \\\theta_6\\ (`g21`) | Diffusion correlation \\\rho_G\\ | \\\tanh(\theta_6)\\ |
| \\\theta_7\\ (`g22`) | Diffusion SD \\\sigma_2\\ | \\10^{-10}+10s(2\theta_7)\\ |
| \\\theta_8\\ (`sd1`) | Measurement SD \\\tau_1\\ | \\10^{-10}+5s(2\theta_8)\\ |
| \\\theta_9\\ (`sd2`) | Measurement SD \\\tau_2\\ | \\10^{-10}+5s(2\theta_9)\\ |
| \\\theta\_{10}\\ (`nu1`) | Intercept \\\nu_1\\ | \\10\theta\_{10}\\ |
| \\\theta\_{11}\\ (`nu2`) | Intercept \\\nu_2\\ | \\10\theta\_{11}\\ |
| \\\theta\_{12}\\ (`u11`) | Random intercept SD \\\omega_1\\ | \\10^{-9}+10s(2\theta\_{12}-1)\\ |
| \\\theta\_{13}\\ (`u21`) | Random intercept correlation \\\rho\_\Phi\\ | \\\tanh(\theta\_{13})\\ |
| \\\theta\_{14}\\ (`u22`) | Random intercept SD \\\omega_2\\ | \\10^{-9}+10s(2\theta\_{14}-1)\\ |

``` r

# Parameter names
ctsem_raw_names <- c("A11", "A12", "A21", "A22", "g11", "g21", "g22",
                     "sd1", "sd2", "nu1", "nu2", "u11", "u21", "u22")

# Initial values 
init <- setNames(rep(0, length(ctsem_raw_names)), ctsem_raw_names)

# Log prior on the raw scale with a penalty for extreme correlations
logprior <- function(theta) {
  correlations <- theta[c(6, 13)]
  excess <- 2 * (RTMB::logspace_add(correlations, -correlations) - log(2)) + log1p(-0.999^2)
  positive <- (excess + abs(excess)) / 2
  sum(RTMB::dnorm(theta, 0, 1, log = TRUE)) - 200 * sum(positive^3)
}

# Parameter transformations
ctsem_drift <- function(theta) {
  c <- RTMB::ADoverload("c")
  diagonal <- -1e-6 - 2 * RTMB::logspace_add(0, -2 * theta[c(1, 4)])
  RTMB::matrix(c(diagonal[1], theta[3], theta[2], diagonal[2]), 2, 2)
}

ctsem_likelihood_parameters <- function(theta) {
  c <- RTMB::ADoverload("c")
  diffusion_sd <- 1e-10 + 10 * RTMB::logspace_add(0, 2 * theta[c(5, 7)])
  intercept_sd <- 1e-9 + 10 * RTMB::logspace_add(0, 2 * theta[c(12, 14)] - 1)
  measurement_sd <- 1e-10 + 5 * RTMB::logspace_add(0, 2 * theta[8:9])
  diffusion_rho <- tanh(theta[6])
  diffusion_sech <- exp(log(2) - RTMB::logspace_add(theta[6], -theta[6]))
  G <- RTMB::matrix(c(diffusion_sd[1], diffusion_sd[2] * diffusion_rho,
                      0, diffusion_sd[2] * diffusion_sech), 2, 2)
  intercept_cov <- prod(intercept_sd) * tanh(theta[13])
  Phi <- RTMB::matrix(c(intercept_sd[1]^2, intercept_cov,
                        intercept_cov, intercept_sd[2]^2), 2, 2)
  list(nu = 10 * theta[10:11], A = ctsem_drift(theta), G = G,
       Phi = Phi, R = RTMB::diag(measurement_sd^2))
}
```

## Data preparation

The data must satisfy the following requirements:

- No missing values.
- At least two observations per individual.
- Strictly increasing observation times within each individual.
- The following variable names:
  - `id`: Individual index
  - `time`: Observation time
  - `Y1`: Observed value of the first item
  - `Y2`: Observed value of the second item

The simulated dataset `ctstantestdat` provided by the `ctsem` package is
used in this article. It has \\N = 30\\ individuals with 10 time points
each, a balanced design, although the model does not need one. The time
points are irregular: they differ between individuals, and the gaps
range from 0.10 to 1.06. Only rows containing missing values are
removed, as all other requirements are already satisfied. This drops one
row, so that \\T_1 = 9\\ and \\T_s = 10\\ for the others, 299
observations in all.

``` r

# Saved from ctsem, so that this page does not need the package:
# data <- as.data.frame(ctsem::ctstantestdat[, c("id", "time", "Y1", "Y2")])
# data <- na.omit(data)
load("ctsem-data.RData")
print(head(data))
#>    id     time       Y1       Y2
#> 4   1 0.000000 8.628419 13.55213
#> 6   1 0.594186 7.500058 12.33738
#> 7   1 0.888842 6.834832 12.63265
#> 8   1 1.186905 7.010044 11.90834
#> 9   1 1.624510 6.791367 10.21116
#> 10  1 2.041170 7.405887 13.73454
```

## Likelihood

With the data prepared and the priors specified, define the
log-likelihood function.

### Helper functions

First, define the following helper functions required for log-likelihood
evaluation:

- `logdet_pd`: Computes the log-determinant of a \\2\times 2\\ matrix.
- `blocktriLDL`: Computes quadratic forms and the log-determinant using
  a block-tridiagonal \\LDL^\top\\ decomposition.
- `stationary_covariance`: Solves the Lyapunov equation for \\P\\.

``` r

# Log-determinant
logdet_pd <- function(x) {log(x[1, 1] * x[2, 2] - x[1, 2] * x[2, 1])}

# Block-tridiagonal LDL factorization
blocktriLDL <- function(diagonal, lower, rhs) {
  T <- length(diagonal); E <- diagonal[[1]]; z <- rhs[[1]]
  logdet <- 0; quadratic <- 0
  for (j in seq_len(T)) {
    E_inv <- RTMB::solve(E)
    quadratic <- quadratic + crossprod(z, E_inv %*% z)
    logdet <- logdet + logdet_pd(E)
    if (j < T) {
      L <- lower[[j]] %*% E_inv
      E <- diagonal[[j + 1]] - L %*% t(lower[[j]])
      z <- rhs[[j + 1]] - L %*% z
    }
  }
  list(quadratic = quadratic, logdet = logdet)
}

# Solving Lyapunov equation for P
stationary_covariance <- function(A, G) {
  c <- RTMB::ADoverload("c")
  H <- tcrossprod(G)
  K <- rbind(c(2 * A[1, 1], 2 * A[1, 2], 0),
             c(A[2, 1], A[1, 1] + A[2, 2], A[1, 2]),
             c(0, 2 * A[2, 1], 2 * A[2, 2]))
  p <- RTMB::solve(K, -c(H[1, 1], H[1, 2], H[2, 2]))
  rbind(c(p[1], p[2]), c(p[2], p[3]))
}
```

### Log-likelihood

By integrating out the latent states and random-intercept, the
subject-specific likelihood is given by the following Gaussian density:
\\ \vec{y}\_s \mid \theta \sim \mathcal{N}\_{2T_s} \left(
\vec{1}\_{T_s}\otimes\vec{\nu},\\ Q_s^{-1} +
(\vec{1}\_{T_s}\vec{1}\_{T_s}^{\top})\otimes\Phi + I\_{T_s}\otimes R
\right), \\

where \\Q_s\\ is the block-tridiagonal precision matrix of the latent
process. The subject-specific log-likelihood is evaluated by
`loglik_sub` and summed over all subjects within `loglik`, which takes
the parameter vector and the data.

``` r

loglik <- function(theta, data) {
  subjects <- lapply(split(data, data$id), function(d) {
    list(y = as.matrix(d[, c("Y1", "Y2")]), time = d$time)
  })

  pars <- ctsem_likelihood_parameters(theta)
  nu <- pars$nu
  A <- pars$A
  P <- stationary_covariance(A, pars$G)
  P_inv <- RTMB::solve(P)
  Phi_inv <- RTMB::solve(pars$Phi)
  R_inv <- RTMB::solve(pars$R)
  logdet_P <- logdet_pd(P)
  logdet_Phi <- logdet_pd(pars$Phi)
  logdet_R <- logdet_pd(pars$R)

  loglik_sub <- function(subject) {
    y <- subject$y
    time <- subject$time
    T <- nrow(y)
    residual <- cbind(y[, 1] - nu[1], y[, 2] - nu[2])

    diagonal <- rep(list(R_inv), T)
    diagonal[[1]] <- diagonal[[1]] + P_inv
    lower <- vector("list", T - 1)
    logdet_Q <- -logdet_P
    for (j in 2:T) {
      F <- as.matrix(Matrix::expm(A * (time[j] - time[j - 1])))
      V <- P - F %*% P %*% t(F)
      V <- (V + t(V)) / 2
      V_inv <- RTMB::solve(V)
      V_inv_F <- V_inv %*% F

      diagonal[[j - 1]] <- diagonal[[j - 1]] + crossprod(F, V_inv_F)
      diagonal[[j]] <- diagonal[[j]] + V_inv
      lower[[j - 1]] <- -V_inv_F
      logdet_Q <- logdet_Q - logdet_pd(V)
    }

    h <- lapply(seq_len(T), function(j) R_inv %*% residual[j, ])
    rhs <- lapply(h, function(h_j) cbind(h_j, R_inv))
    factor <- blocktriLDL(diagonal, lower, rhs)
    S <- factor$quadratic

    C <- Phi_inv + T * R_inv - S[2:3, 2:3, drop = FALSE]
    C <- (C + t(C)) / 2
    b <- Reduce(`+`, h) - S[2:3, 1, drop = FALSE]

    logdet_Sigma <- T * logdet_R - logdet_Q + factor$logdet + logdet_Phi + logdet_pd(C)
    quadratic <- Reduce(`+`, lapply(seq_len(T), function(j) {
      sum(residual[j, ] * h[[j]])
      })) - S[1, 1] - drop(crossprod(b, RTMB::solve(C, b)))

    -T * log(2 * pi) - 0.5 * (logdet_Sigma + quadratic)
  }

  Reduce(`+`, lapply(subjects, loglik_sub), init = 0)
}

print(loglik(init, data))
#> [1] -1668.752
```

For instance, evaluating `loglik` at the initial values yields a
log-likelihood of -1668.752.

## Log-posterior

The log-posterior is obtained by adding the log-likelihood and the
log-prior. The function `is_stable` checks whether the drift matrix is
Hurwitz stable. `stable_logpost` evaluates the log-posterior if the
drift matrix is stable, and returns \\-\infty\\ otherwise.
`stable_gradient` does the same for the gradient, returning `NaN`, so
that
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
can tell that the point is outside the stable region.

``` r

# Log-posterior
logpost <- function(theta) {
  loglik(theta, data) + logprior(theta)
}

# Checking Hurwitz stability of A
is_stable <- function(theta) {
  det(ctsem_drift(theta)) > 0
}
stopifnot("Initial drift must be Hurwitz stable" = is_stable(init))

# Automatic differentiation with RTMB
logpost_ad <- RTMB::MakeTape(logpost, unname(init))
gradient <- logpost_ad$jacfun()

# Output log-posterior only if A is Hurwitz stable
stable_logpost <- function(theta) {
  if (is_stable(theta)) logpost_ad(theta) else -Inf
}

# Its gradient, not finite where the log-posterior is -Inf
stable_gradient <- function(theta) {
  if (is_stable(theta)) gradient(theta) else rep(NaN, length(theta))
}
```

RTMB takes a fraction of a second to set up the gradient.

## Estimation with inlavanilla

We pass the log-posterior and its gradient to
[`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md)
to estimate the 14 model parameters on the raw scale.

``` r

library(inlavanilla)
fit <- inla_vanilla(
  logpost = stable_logpost,
  init = init,
  grad = stable_gradient
)
#> ✔ Found the posterior mode in 60 iterations    [319ms]
#> ✔ Applied VB mean correction; max |δ| = 0.92σ  [157ms]
#> ✔ Fitted 14 skew-normal posterior marginals    [589ms]

print(fit)
#> ── INLAvanilla v26.12.24 ────────────────────── Skew-normal + one-step VB ──
#> 
#> Log marginal likelihood: -1135.76 · Converged in 60 iterations (1.1s)
#> 
#>            Mean      SD     2.5%      50%    97.5%     Mode
#>  1 A11   1.193   0.273    0.736    1.164    1.801    1.099 
#>  2 A12  -0.1591  0.0899  -0.3385  -0.1581   0.0143  -0.1560
#>  3 A21   0.385   0.160    0.087    0.380    0.714    0.369 
#>  4 A22   0.763   0.171    0.439    0.758    1.111    0.750 
#>  5 g11  -0.7014  0.0435  -0.7870  -0.7012  -0.6165  -0.7010
#>  6 g21   0.4570  0.0948   0.2741   0.4559   0.6459   0.4538
#>  7 g22  -0.5959  0.0382  -0.6732  -0.5950  -0.5233  -0.5933
#>  8 sd1  -1.0524  0.0830  -1.2358  -1.0443  -0.9114  -1.0267
#>  9 sd2  -1.328   0.179   -1.734   -1.306   -1.037   -1.254 
#> 10 nu1   0.4781  0.0441   0.3917   0.4780   0.5646   0.4780
#> 11 nu2   0.7487  0.0707   0.6088   0.7491   0.8861   0.7500
#> 12 u11  -0.799   0.322   -1.535   -0.755   -0.288   -0.651 
#> 13 u21  -0.296   0.782   -1.753   -0.325    1.320   -0.383 
#> 14 u22  -0.238   0.209   -0.711   -0.212    0.099   -0.151 
#> 
#> ! 2 checks flagged by `summary()`.
#> ℹ `diagnostics(fit, type = "flagged")` lists them.
```

### Diagnostics

The last two lines of the output say that two checks are flagged, and
how to list them:

``` r

flagged <- diagnostics(fit, type = "flagged")
flagged
#>         ridge_bend  mean_gap
#>  1 A11        4.63     -0.32
#>  2 A12        2.55      0.08
#>  3 A21        2.23      0.13
#>  4 A22        1.96     -0.04
#>  5 g11        0.48      0.03
#>  6 g22        2.66     -0.20
#>  7 sd2        0.58      0.54
#>  8 u11        0.77      0.60
#>  9 u21        1.70      0.07
#> 10 u22        0.67      0.12
#> 
#> ℹ Flagged: ridge_bend > 0.25, |mean_gap| > 0.1.
```

Each row is a flagged parameter, and each column is a check that flags
at least one of them, at the level in the last line. In the console the
flagged values are in bold. The *ridge bend* is flagged for 10 of the 14
parameters: the region of high posterior density is curved, and the
straight line that the default scan follows leaves it, so these
marginals may be too narrow. The *mean gap* is flagged for 6: the two
estimates of the posterior mean disagree, a sign that the posterior is
far from Gaussian. The article on
[diagnostics](https://haziqj.ml/inlavanilla/articles/diagnostics.md)
explains both.

There are three ways to improve the fit:

1.  **Use stronger priors.** With 30 individuals, the data say little
    about some of the standard deviations, and only the prior ends their
    long tails. A stronger prior shortens them, but it also changes the
    model.
2.  **Use the Laplace scan.** It optimises the other parameters again at
    every point of the scan, so it follows the curve, at a higher cost.
3.  **Change the parameterisation.** The approximation works best when
    the log-posterior is close to quadratic in the parameters that
    `logpost` takes.

Here we keep the priors and the parameterisation of `ctsem`, and try the
second:

``` r

fit_laplace <- inla_vanilla(
  logpost = stable_logpost,
  init = init,
  grad = stable_gradient,
  marginal_scan = "laplace"
)
```

This took about 33 seconds, compared with a second or two for the
default fit, so it was run ahead of time, as were the MCMC draws below
(`lab/ctsem-article.R` in the package source).

### Comparison with MCMC

What does the fast default miss? We fitted the model with the NUTS
sampler in `ctsem`.

``` r

library(ctsem)
model <- ctModel(
  type = "ct",
  manifestNames = c("Y1", "Y2"),
  latentNames = c("eta1", "eta2"),
  LAMBDA = diag(2),
  DRIFT = matrix(c("A11", "A12", "A21", "A22"), 2, byrow = TRUE),
  DIFFUSION = matrix(c("g11", 0, "g21", "g22"), 2, byrow = TRUE),
  MANIFESTVAR = matrix(c("sd1", 0, 0, "sd2"), 2),
  MANIFESTMEANS = matrix(c("nu1", "nu2"), 2),
  T0MEANS = matrix(0, 2),
  CINT = matrix(0, 2)
)
fit_ctsem <- ctFit(
  data, model, stationary = TRUE, priors = TRUE, sample = TRUE
)
```

> **Using the log-posterior and gradient from ctsem**
>
> With the Julia backend of `ctsem` 4.0.0, `ctFitObjective()` can supply
> both `logpost` and `grad` to
> [`inla_vanilla()`](https://haziqj.ml/inlavanilla/reference/inla_vanilla.md).
> You can use the `model` above and skip the RTMB implementation. Set
> `fit = FALSE` to prepare the model without fitting it in `ctsem` and
> `priors = TRUE` to include the log-prior.
>
> ``` r
>
> prepared <- ctFit(
>   data, model, backend = "julia", fit = FALSE,
>   stationary = TRUE, priors = TRUE
> )
> objective <- function(theta, gradient = FALSE) {
>   ctFitObjective(prepared, pars = theta, gradient = gradient, cores = NA)
> }
>
> # ctsem puts both random-intercept SDs before their correlation
> fit_objective <- inla_vanilla(
>   logpost = function(theta) objective(theta)$value,
>   init = init[c(1:12, 14, 13)],
>   grad = function(theta) objective(theta, gradient = TRUE)$gradient,
>   cores = 1
> )
> ```
>
> For very slow or unstable dynamics, `ctsem` uses a finite time horizon
> for the initial state, so its log-posterior can differ from the RTMB
> version above.

``` r

load("ctsem-mcmc.RData")
```

In the plot, the grey areas are the MCMC posteriors, and the lines are
the two approximations.

Code for the plot

``` r

library(ggplot2)

draws <- as.data.frame(sampling(fit, nsamp = 1e5))
curves <- function(dens, method) {
  do.call(rbind, lapply(names(init), function(p) {
    # Leave out the far tails, to keep the bulk of each posterior visible
    margin <- c(-1.5, 0.5) * ref$summary[p, "sd"]
    keep <- findInterval(dens[[p]]$x, range(draws[[p]]) + margin) == 1
    data.frame(
      parameter = factor(p, names(init)), method = method,
      x = dens[[p]]$x[keep], y = dens[[p]]$y[keep]
    )
  }))
}
mcmc <- curves(ref$density, "MCMC (ctsem)")
approx <- rbind(
  curves(lapply(draws, density, n = 512), "Linear scan (default)"),
  curves(ref$laplace$density, "Laplace scan")
)
approx$method <- factor(approx$method, unique(approx$method))

ggplot(mapping = aes(x, y)) +
  geom_area(aes(fill = method), mcmc, alpha = 0.7) +
  geom_line(aes(colour = method), approx, linewidth = 0.7) +
  facet_wrap(~parameter, scales = "free", ncol = 4) +
  scale_x_continuous(n.breaks = 4) +
  scale_fill_manual(values = "grey60") +
  scale_colour_manual(values = c("#B5772E", "#00969B")) +
  labs(x = NULL, y = NULL, fill = NULL, colour = NULL) +
  theme_minimal() +
  guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2)) +
  theme(
    legend.position = "top", axis.text.y = element_blank(),
    panel.spacing.x = unit(1.2, "lines")
  )
```

![](ctsem_files/figure-html/densities-1.png)

The linear scan finds the peak of every posterior, but misses part of
the tails: the right tail of `A11`, and the left tails of `sd1`, `sd2`,
`u11` and `u22`. For these five, the table gives the standard deviation
from each scan as a proportion of that from MCMC.

``` r

sd_ratio <- cbind(
  linear = fit$summary[, "SD"],
  laplace = ref$laplace$summary$sd
) / ref$summary$sd
worst <- c("A11", "sd1", "sd2", "u11", "u22")
round(t(sd_ratio[worst, ]), 2)
#>          A11  sd1  sd2  u11  u22
#> linear  0.66 0.77 0.46 0.59 0.39
#> laplace 0.95 0.83 0.73 1.00 0.71
```

The default fit understates these standard deviations by 23% to 61%, so
its intervals are too short. The Laplace scan recovers most of the loss
for `A11` and `u11`, and about half of it for `sd2` and `u22`.

The diagnostics are thus able to flag problematic parameters without
running any MCMC. Here they flagged four of these five, and missed only
`sd1`, whose standard deviation is the least understated.

## References

Driver, C. C., Oud, J. H. L., & Voelkle, M. C. (2017). Continuous time
structural equation modeling with R package ctsem. *Journal of
Statistical Software*, *77*(5), 1–35.
<https://doi.org/10.18637/jss.v077.i05>

Driver, C. C., & Voelkle, M. C. (2018). Hierarchical Bayesian continuous
time dynamic modeling. *Psychological Methods*, *23*(4), 774–799.
<https://doi.org/10.1037/met0000168>

Jamil, H., & Rue, H. (2026). Approximate Bayesian inference for
structural equation models using integrated nested Laplace
approximations. *Psychometrika*. Advance online publication.
<https://doi.org/10.1017/psy.2026.10170>
