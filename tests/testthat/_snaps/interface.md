# verbose and silent cannot both be TRUE

    Code
      inla_vanilla(lp_gauss, c(a = 0.5), verbose = TRUE, silent = TRUE)
    Condition
      Error:
      ! `verbose` and `silent` cannot both be `TRUE`.
      i `verbose = TRUE` prints a full diagnostic of the fit, and `silent = TRUE`
        prints nothing.

# validation errors are informative

    Code
      inla_vanilla("lp", c(a = 0))
    Condition
      Error:
      ! `logpost` must be a function, not a string.

---

    Code
      inla_vanilla(function(theta) theta, c(a = 0.5, b = 0.5))
    Condition
      Error:
      ! `logpost` must return a single number.
      x `logpost(init)` returned a double vector of length 2.

---

    Code
      inla_vanilla(function(theta) -Inf, c(a = 0.5))
    Condition
      Error:
      ! `logpost` is not finite at `init`.
      x `logpost(init)` returned -Inf.
      i Start inside the support of the posterior, and check that every parameter is
        on an unconstrained scale.

---

    Code
      inla_vanilla(lp_gauss, c(a = 0.5), control = list(foo = 1, ngrid = 21))
    Condition
      Error:
      ! Unknown `control` entries: "foo" and "ngrid".
      i Valid entries are "mode_maxit", "mode_maxeval", "mode_tol", "vb_maxit",
        "vb_tol", "vb_budget", "n_grid", "log_threshold", and "nlminb".

# a wrong analytic gradient triggers the mismatch warning

    Code
      invisible(suppressMessages(inla_vanilla(lp_gauss, c(a = 0.3, b = 0.2), grad = gr_wrong)))
    Condition
      Warning:
      Fit diagnostics flagged 1 potential issue:
      x `grad` does not match `logpost` at the mode (gap > 0.1) for `b` (0.50).
      i A wrong gradient gives a wrong log marginal likelihood, and can move the mode
        and the covariance.
      i Inspect with `diagnostics(fit)` and `diagnostics(fit, type = "param")`;
        `vignette("diagnostics", package = "inlavanilla")` explains each check.

# an improper posterior with no mode fails with the Hessian error

    Code
      inla_vanilla(function(theta) 0, c(a = 0.3), silent = TRUE)
    Condition
      Error:
      ! The Hessian at the posterior mode is not positive definite.
      i The optimiser may have stopped short of the mode, or the posterior may be
        improper or not identified.
      i Optimiser message: <msg>

# verbose output keeps its layout

    Code
      invisible(inla_vanilla(lp_reg, init_reg, verbose = TRUE))
    Message
      i 2 parameters: intercept and slope
        Derivatives by finite differences of logpost
        logpost at init #
      v Found the posterior mode in <n> iteration(s) [<time>]
        nlminb: <message>, after <n> iteration(s) (<n> function and <n> gradient evaluations)
        logpost at the mode #, whitened gradient # SD, Newton step <g> SD (warning > 0.1 SD)
        Hessian by second differences of logpost: 6 calls, and <n> more to set the steps
        Posterior correlation matrix: largest correlation # (intercept, slope), smallest eigenvalue #
        Hessian condition number #, in SD units (warning > 1e+08)
        Laplace log marginal likelihood #
        <n> logpost calls
      v Applied VB mean correction; max |shift| = # SD [<time>]
        Fixed-point steps, largest over the parameters (SD): <steps>
        One-step check: contraction ratio #, slope along the step # at the mode and # at the step (passes below 1 in size)
        One step, accepted
        Largest shift # SD, for intercept (warning > 1 SD)
        KL term #, giving a log marginal likelihood of #
        <n> logpost calls
      v Fitted 2 skew-normal posterior marginals [<time>]
                   Shape NMAD Ridge bend Tails Unscanned gamma1
        intercept # # # ok # #
        slope # # # ok # #
        ! marks what summary() flags: NMAD > 0.1, ridge bend > 0.25, heavy tails, unscanned mass > 0.05
        <n> logpost calls
      i Done: <n> logpost calls in <time>

---

    Code
      invisible(inla_vanilla(lp_reg, init_reg, grad = gr_reg, verbose = TRUE))
    Message
      i 2 parameters: intercept and slope
        Gradient from grad
        logpost at init #
      v Found the posterior mode in <n> iteration(s) [<time>]
        nlminb: <message>, after <n> iteration(s) (<n> function and <n> gradient evaluations)
        logpost at the mode #, whitened gradient # SD, Newton step <g> SD (warning > 0.1 SD)
        Hessian by central differences of grad: 4 calls, and <n> logpost calls to set the steps
        Asymmetry of the Hessian # (warning > 0.001)
        Gap between grad and logpost # (warning > 0.1)
        Posterior correlation matrix: largest correlation # (intercept, slope), smallest eigenvalue #
        Hessian condition number #, in SD units (warning > 1e+08)
        Laplace log marginal likelihood #
        <n> logpost and <n> grad calls
      v Applied VB mean correction; max |shift| = # SD [<time>]
        Fixed-point steps, largest over the parameters (SD): <steps>
        One-step check: contraction ratio #, slope along the step # at the mode and # at the step (passes below 1 in size)
        One step, accepted
        Largest shift # SD, for intercept (warning > 1 SD)
        KL term #, giving a log marginal likelihood of #
        <n> grad calls
      v Fitted 2 skew-normal posterior marginals [<time>]
                   Shape NMAD Ridge bend Tails Unscanned gamma1
        intercept # # # ok # #
        slope # # # ok # #
        ! marks what summary() flags: NMAD > 0.1, ridge bend > 0.25, heavy tails, unscanned mass > 0.05
        <n> logpost and <n> grad calls
      i Done: <n> logpost and <n> grad calls in <time>

# print() shows the summary table and returns the fit invisibly

    Code
      print(fit_reg)
    Output
      -- INLAvanilla <version> -- Skew-normal + one-step VB --
      
      Log marginal likelihood: -16.25 | Converged in <n> iteration(s) (<time>)
      
                    Mean     SD    2.5%    50%  97.5%   Mode
      1 intercept  0.582  0.286  -0.025  0.598  1.098  0.632
      2 slope      0.594  0.222   0.174  0.588  1.047  0.576

# print(summary()) shows marginals, diagnostics and the evidence

    Code
      print(summary(fit_reg))
    Output
      -- INLAvanilla <version> summary -- Skew-normal + one-step VB --
      
      Log marginal likelihood: -16.246 | Converged in <n> iteration(s) (<time>)
      Laplace -16.277 + VB term 0.031
      <n> logpost calls: mode <time>, VB <time>, marginals <time>
      
      -- Posterior marginals --
      
                    Mean     SD    2.5%    50%  97.5%   Mode
      1 intercept  0.582  0.286  -0.025  0.598  1.098  0.632
      2 slope      0.594  0.222   0.174  0.588  1.047  0.576
      
      -- Diagnostics --
      
                   VB shift   NMAD  Unscanned  Ridge bend  Mean gap
      1 intercept    -0.24   0.010    0.00078       0.037    0.0030
      2 slope         0.091  0.015    0.00013       0.14    -0.011 
      
      v Mode found in <n> iteration(s) (Newton step <g> SD).
      v Hessian condition number 3.6, in SD units.
      v VB correction in one step: max shift 0.24 SD.
      v Skew-normal fits: max NMAD 0.015, unscanned mass 0.00078, ridge bend 0.14,
        mean gap 0.011 SD.

---

    Code
      print(summary(fit_reg_novb))
    Output
      -- INLAvanilla <version> summary -- Skew-normal --
      
      Log marginal likelihood: -16.277 | Converged in <n> iteration(s) (<time>)
      <n> logpost calls: mode <time>, VB <time>, marginals <time>
      
      -- Posterior marginals --
      
                    Mean     SD    2.5%    50%  97.5%   Mode
      1 intercept  0.582  0.286  -0.025  0.598  1.098  0.632
      2 slope      0.594  0.222   0.174  0.588  1.047  0.576
      
      -- Diagnostics --
      
                    NMAD  Unscanned  Ridge bend
      1 intercept  0.010    0.00078       0.037
      2 slope      0.015    0.00013       0.14 
      
      v Mode found in <n> iteration(s) (Newton step <g> SD).
      v Hessian condition number 3.6, in SD units.
      i No VB correction (vb_correction = "none").
      v Skew-normal fits: max NMAD 0.015, unscanned mass 0.00078, ridge bend 0.14.

# summary() rejects probabilities outside (0, 1)

    Code
      summary(fit_reg, probs = c(0.5, 1))
    Condition
      Error:
      ! `probs` must be probabilities strictly between 0 and 1.

# plot() rejects parameters that are not in the fit

    Code
      plot(fit_reg, pars = c("sigma", "tau"))
    Condition
      Error:
      ! Unknown parameters: "sigma" and "tau".

