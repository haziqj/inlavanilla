################################################################################
#
# Precomputes the ctsem reference for the article "Continuous-time structural
# equation models" (vignettes/articles/ctsem.qmd), so that the site build needs
# neither ctsem nor Julia. Saves the example data to
# vignettes/articles/ctsem-data.RData, then samples the article's model with
# ctsem's NUTS sampler on its Julia engine, checks that ctsem's log-posterior is
# the article's, and refits with marginal_scan = "laplace", which is too slow
# for the page. Saves the summaries to vignettes/articles/ctsem-mcmc.RData.
# Takes about two minutes, most of it the refit. Needs ctsem 4.0.0 or later,
# after ctsem::ctJuliaInstall(). Run from the package root, with the package
# installed:
#   Rscript lab/ctsem-article.R
#
################################################################################

## ----- Configuration ---------------------------------------------------------

library(ctsem)
library(inlavanilla)

article <- "vignettes/articles/ctsem.qmd"
data_file <- "vignettes/articles/ctsem-data.RData"
out_file <- "vignettes/articles/ctsem-mcmc.RData"
n_chains <- 4
n_draws <- 10000

## ----- Data ------------------------------------------------------------------

data <- as.data.frame(ctstantestdat[, c("id", "time", "Y1", "Y2")])
data <- na.omit(data)
save(data, file = data_file, compress = "xz")

## ----- Model and default fit, from the article -------------------------------

code <- tempfile(fileext = ".R")
knitr::purl(article, code, documentation = 1, quiet = TRUE)
lines <- readLines(code)
lines <- lines[seq_len(grep("label: diagnostics", lines)[1] - 1)]
exprs <- parse(text = lines)
is_load <- vapply(exprs, function(e) identical(e[[1]], quote(load)), NA)
eval(exprs[!is_load], globalenv())

## ----- Refit with the Laplace scan, in the background ------------------------

job <- parallel::mcparallel({
  # The process records its own tapes, rather than share the parent's
  logpost_ad <- RTMB::MakeTape(logpost, unname(init))
  gradient <- logpost_ad$jacfun()
  hessian <- gradient$jacfun()
  inla_vanilla(
    stable_logpost,
    init,
    grad = stable_gradient,
    hess = hessian,
    marginal_scan = "laplace",
    silent = TRUE
  )
})

## ----- Fit in ctsem ----------------------------------------------------------

# By default, the manifest means vary by individual: the random intercepts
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

seconds <- system.time(
  fit_ctsem <- ctFit(
    data,
    model,
    stationary = TRUE,
    priors = TRUE,
    sample = TRUE,
    cores = n_chains,
    sampleControl = list(
      chains = n_chains,
      draws = n_draws,
      minESS = n_draws,
      seed = 1
    )
  )
)[["elapsed"]]

# ctsem puts the two random-intercept SDs before their correlation
draws <- fit_ctsem$estimate$rawposterior
print(colnames(draws))
stopifnot(identical(colnames(draws)[1:11], names(init)[1:11]))
to_article <- c(1:12, 14, 13)
draws <- draws[, to_article]
colnames(draws) <- names(init)

## ----- Check that the two log-posteriors are the same ------------------------

ctsem_logpost <- function(theta) {
  fit_ctsem_at <- ctFit(
    data,
    model,
    stationary = TRUE,
    priors = TRUE,
    cores = 1,
    inits = unname(theta[to_article]),
    optimcontrol = list(maxiter = 0, estonly = TRUE, carefulfit = FALSE)
  )
  fit_ctsem_at$estimate$logposterior
}
points <- draws[round(seq(1, nrow(draws), length.out = 5)), ]
agreement <- cbind(
  ctsem = apply(points, 1, ctsem_logpost),
  article = apply(points, 1, logpost)
)
print(agreement, digits = 8)
stopifnot(all.equal(agreement[, 1], agreement[, 2], tolerance = 1e-6))

## ----- Summarise -------------------------------------------------------------

fit_laplace <- parallel::mccollect(job)[[1]]
set.seed(1)
draws_laplace <- sampling(fit_laplace, nsamp = 20000)

summarise <- function(draws) {
  data.frame(mean = colMeans(draws), sd = apply(draws, 2, sd))
}
densities <- function(draws) {
  lapply(
    as.data.frame(draws),
    function(x) lapply(density(x, n = 256)[c("x", "y")], signif, 4)
  )
}

ref <- list(
  summary = summarise(draws),
  density = densities(draws),
  laplace = list(
    summary = data.frame(
      mean = fit_laplace$summary[, "Mean"],
      sd = fit_laplace$summary[, "SD"]
    ),
    density = densities(draws_laplace),
    seconds = fit_laplace$timing[["total"]]
  ),
  draws = nrow(draws),
  seconds = seconds,
  rhat = max(fit_ctsem$sample$rhat),
  ess = min(fit_ctsem$sample$ess, fit_ctsem$sample$ess_tail),
  divergences = fit_ctsem$sample$divergent,
  ctsem_version = utils::packageDescription("ctsem")$Version
)
save(ref, file = out_file, compress = "xz")

str(ref[c("draws", "seconds", "rhat", "ess", "divergences", "ctsem_version")])
cat("Laplace scan:", ref$laplace$seconds, "s\n")
print(
  cbind(
    ref$summary,
    default = fit$summary[, "SD"] / ref$summary$sd,
    laplace = ref$laplace$summary$sd / ref$summary$sd,
    ess_tail = fit_ctsem$sample$ess_tail
  ),
  digits = 3
)
