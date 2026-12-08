# Precomputes the results of the time-consuming analyses shown in the
# vignette "DDD: models, likelihood and optimization" and saves them in
# vignettes/vignette_results.rds. Run from the root of the package, with the
# current version of DDD installed:
#   Rscript data-raw/vignette_results.R
# The optional packages DEoptim, pso, cmaesr, smoof and ParamHelpers are used
# for the comparison of optimization methods. Runtime: about two to three
# hours on one core.

library(DDD)

timed <- function(expr)
{
  t0 <- proc.time()[["elapsed"]]
  value <- force(expr)
  list(value = value, seconds = proc.time()[["elapsed"]] - t0)
}
quiet <- function(expr)
{
  utils::capture.output(value <- force(expr))
  value
}
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
# The example phylogeny of the vignette
set.seed(1)
sim <- dd_sim(pars = c(0.8, 0.1, 30), age = 10)
brts <- sim$brts

results <- list(ddd_version = as.character(utils::packageVersion("DDD")),
                date = Sys.Date(),
                brts = brts)

# 1. Diversity-dependent models, fitted with dd_ML --------------------------
# dd_ML optimizes ddmodel 2.1 as ddmodel 2.3, whose maximum for this phylogeny
# is at mu = 0 (K = Inf in ddmodel 2.1). ddmodel 4.1 is left out because its
# optimization does not finish: its likelihood keeps increasing as mu goes to
# 0 (a hard ceiling at K species), while every likelihood evaluation becomes
# slower.
ddmodels <- c(1, 1.3, 2, 2.1, 2.3, 3, 4, 5)
dd_fits <- NULL
for(ddmodel in ddmodels)
{
  log_msg("dd_ML, ddmodel", ddmodel)
  fit <- timed(quiet(dd_ML(brts = brts, ddmodel = ddmodel)))
  res <- fit$value
  dd_fits <- rbind(dd_fits,
                   data.frame(ddmodel = ddmodel,
                              lambda = res$lambda,
                              mu = res$mu,
                              K = res$K,
                              r = if(is.null(res$r)) NA else res$r,
                              loglik = res$loglik,
                              df = res$df,
                              conv = res$conv,
                              seconds = fit$seconds))
}
results$dd_fits <- dd_fits
# ddmodel 5 nests ddmodel 1 (r = 0), but the fit above may end at a lower
# maximum; restarting the simplex until the result no longer changes:
log_msg("dd_ML, ddmodel 5, num_cycles = Inf")
results$dd5_cycles <- timed(quiet(dd_ML(brts = brts, ddmodel = 5,
                                        num_cycles = Inf)))

# 2. Time-dependent models, fitted with bd_ML -------------------------------
log_msg("bd_ML, tdmodel 0")
fit_cr <- timed(quiet(bd_ML(brts = brts)))
log_msg("bd_ML, tdmodel 1")
fit_td1 <- timed(quiet(bd_ML(brts = brts,
                             tdmodel = 1,
                             initparsopt = c(0.5, 0.1, 0.1),
                             idparsopt = 1:3,
                             idparsfix = 4,
                             parsfix = 0)))
log_msg("bd_ML, tdmodel 4")
fit_td4 <- timed(quiet(bd_ML(brts = brts,
                             tdmodel = 4,
                             initparsopt = c(0.5, 0.1, 40),
                             idparsopt = 1:3,
                             idparsfix = 4,
                             parsfix = 0)))
results$td_fits <- list(cr = fit_cr, td1 = fit_td1, td4 = fit_td4)

# 3. Rate-shift model, fitted with dd_SR_ML ---------------------------------
log_msg("dd_SR_ML")
results$sr_fit <- timed(quiet(dd_SR_ML(brts = brts)))
# The rate-shift model nests the diversity-dependent model (K before and after
# the shift equal), so its maximum should be at least as high; multi-start
# optimization with ranges for all seven parameters:
log_msg("dd_SR_ML with optimmethod list")
set.seed(1)
results$sr_lhs_fit <- timed(quiet(dd_SR_ML(
  brts = brts,
  optimmethod = list(lower = c(0.05, 0, 25, 0.05, 0, 25, 0.5),
                     upper = c(3, 1.5, 500, 3, 1.5, 500, 9.5),
                     sampling_scale = c('transformed', 'transformed', 'log',
                                        'transformed', 'transformed', 'log',
                                        'original'),
                     strategy = 'screen',
                     num_samples = 500,
                     num_best = 5))))

# 4. Key innovation and macroevolutionary shift models ----------------------
brtsM <- 4:10
brtsS <- seq(0.1, 3.5, 0.7)
tsplit <- 5
log_msg("dd_KI_ML")
results$ki_fit <- timed(quiet(dd_KI_ML(brtsM = brtsM,
                                       brtsS = brtsS,
                                       tsplit = tsplit,
                                       idparsopt = c(1:3, 6, 7),
                                       initparsopt = c(0.9, 0.05, 7, 7, 4),
                                       idparsfix = NULL,
                                       parsfix = NULL,
                                       idparsnoshift = c(4, 5),
                                       cond = 0)))
log_msg("dd_MS_ML")
results$ms_fit <- timed(quiet(dd_MS_ML(brtsM = brtsM,
                                       brtsS = brtsS,
                                       tsplit = tsplit,
                                       idparsopt = c(1:3, 6),
                                       initparsopt = c(0.9, 0.05, 20, 4),
                                       idparsfix = NULL,
                                       parsfix = NULL,
                                       idparsnoshift = c(4, 5),
                                       cond = 0)))

# 5. Comparison of optimization methods ------------------------------------
# The likelihood function as optimizer sees it (also defined in the vignette)
loglik_dd <- function(trparsopt, brts)
{
  # the same checks as in DDD's own likelihood wrapper: no negative values, no
  # infinite speciation or extinction rate, and lambda0 > mu0
  if(any(trparsopt < 0) || any(trparsopt > 1) || any(trparsopt[1:2] == 1) ||
     trparsopt[1] <= trparsopt[2]) return(-Inf)
  pars <- untransform_pars(trparsopt)
  loglik <- dd_loglik(pars1 = pars,
                      pars2 = c(10 * (1 + length(brts)), 1, 1, 1, 0, 2),
                      brts = brts,
                      missnumspec = 0)
  # NaN, NA or Inf indicate numerical problems
  if(!is.finite(loglik)) loglik <- -Inf
  loglik
}
run_method <- function(method, maxiter)
{
  n_eval <- 0
  counted <- function(trparsopt, brts)
  {
    n_eval <<- n_eval + 1
    loglik_dd(trparsopt, brts)
  }
  set.seed(42)
  fit <- timed(quiet(optimizer(optimmethod = method,
                               optimpars = c(1E-4, 1E-4, 1E-6, maxiter, 0),
                               fun = counted,
                               trparsopt = transform_pars(c(0.2, 0.1, 60)),
                               brts = brts)))
  pars <- untransform_pars(as.numeric(unlist(fit$value$par)))
  data.frame(method = method,
             maxiter = maxiter,
             lambda = pars[1],
             mu = pars[2],
             K = pars[3],
             loglik = as.numeric(fit$value$fvalues),
             conv = as.numeric(fit$value$conv),
             evaluations = n_eval,
             seconds = fit$seconds)
}
methods <- list(c('simplex', 1000),
                c('subplex', 1000),
                c('optim::Nelder-Mead', 1000),
                c('optim::BFGS', 1000),
                c('optim::L-BFGS-B', 1000),
                c('optim::SANN', 1000),
                c('DEoptim', 200),
                c('pso', 200),
                c('cmaes', 1000))
method_comparison <- NULL
for(m in methods)
{
  log_msg("optimizer, method", m[1])
  res <- tryCatch(run_method(m[1], as.numeric(m[2])),
                  error = function(e)
                  {
                    log_msg("  error:", conditionMessage(e))
                    data.frame(method = m[1], maxiter = as.numeric(m[2]),
                               lambda = NA, mu = NA, K = NA, loglik = NA,
                               conv = NA, evaluations = NA, seconds = NA,
                               error = conditionMessage(e))
                  })
  if(is.null(res$error)) res$error <- NA
  method_comparison <- rbind(method_comparison, res)
}
results$method_comparison <- method_comparison

# 6. Cycles ------------------------------------------------------------------
log_msg("dd_ML, num_cycles = Inf")
results$cycles_fit <- timed(quiet(dd_ML(brts = brts, num_cycles = Inf)))

# 7. Multi-start optimization with Latin hypercube sampling -----------------
lower <- c(lambda = 0.05, mu = 0, K = 25)
upper <- c(lambda = 3, mu = 1.5, K = 500)
scales <- c('transformed', 'transformed', 'log')
optimpars <- c(1E-4, 1E-4, 1E-6, 1000, 0)
log_msg("optimizer_lhs, starts")
set.seed(1)
results$lhs_starts <- timed(quiet(optimizer_lhs(fun = loglik_dd,
                                                lower = lower,
                                                upper = upper,
                                                sampling_scale = scales,
                                                strategy = 'starts',
                                                num_starts = 10,
                                                optimpars = optimpars,
                                                brts = brts)))
log_msg("optimizer_lhs, screen")
set.seed(1)
results$lhs_screen <- timed(quiet(optimizer_lhs(fun = loglik_dd,
                                                lower = lower,
                                                upper = upper,
                                                sampling_scale = scales,
                                                strategy = 'screen',
                                                num_samples = 300,
                                                num_best = 5,
                                                optimpars = optimpars,
                                                brts = brts)))
log_msg("optimizer_lhs, agree")
set.seed(1)
results$lhs_agree <- timed(quiet(optimizer_lhs(fun = loglik_dd,
                                               lower = lower,
                                               upper = upper,
                                               sampling_scale = scales,
                                               strategy = 'agree',
                                               num_samples = 300,
                                               num_agree = 3,
                                               optimpars = optimpars,
                                               brts = brts)))
# the same with parallel computing on 2 cores, and again without, for a
# comparison of running times on an otherwise idle computer
log_msg("optimizer_lhs, agree, 2 cores")
set.seed(1)
results$lhs_agree_parallel <- timed(quiet(optimizer_lhs(fun = loglik_dd,
                                                        lower = lower,
                                                        upper = upper,
                                                        sampling_scale = scales,
                                                        strategy = 'agree',
                                                        num_samples = 300,
                                                        num_agree = 3,
                                                        optimpars = optimpars,
                                                        num_cores = 2,
                                                        brts = brts)))
log_msg("optimizer_lhs, agree, 1 core")
set.seed(1)
results$lhs_agree_sequential <- timed(quiet(optimizer_lhs(fun = loglik_dd,
                                                          lower = lower,
                                                          upper = upper,
                                                          sampling_scale = scales,
                                                          strategy = 'agree',
                                                          num_samples = 300,
                                                          num_agree = 3,
                                                          optimpars = optimpars,
                                                          brts = brts)))
log_msg("dd_ML with optimmethod list")
set.seed(1)
results$lhs_dd_ML <- timed(quiet(dd_ML(brts = brts,
                                       optimmethod = list(lower = lower,
                                                          upper = upper,
                                                          sampling_scale = scales,
                                                          strategy = 'agree',
                                                          num_samples = 300,
                                                          num_agree = 3))))

# 8. Likelihood surface in lambda and K, with mu fixed, and the starting
# points chosen by optimizer_lhs on this surface ---------------------------
mu_fixed <- 0.12
loglik_dd_lambda_K <- function(trparsopt, brts)
{
  loglik_dd(c(trparsopt[1], transform_pars(mu_fixed), trparsopt[2]), brts)
}
log_msg("likelihood surface")
lambda_grid <- seq(0.05, 3, length.out = 40)
K_grid <- exp(seq(log(25), log(500), length.out = 40))
surface <- matrix(NA_real_, nrow = length(lambda_grid), ncol = length(K_grid))
for(i in seq_along(lambda_grid))
{
  for(j in seq_along(K_grid))
  {
    surface[i, j] <- loglik_dd_lambda_K(transform_pars(c(lambda_grid[i], K_grid[j])),
                                        brts)
  }
}
log_msg("likelihood surface, zoomed in on the ridge")
zoom_lambda <- seq(0.05, 3, length.out = 50)
zoom_K <- seq(26, 42, length.out = 41)
zoom <- matrix(NA_real_, nrow = length(zoom_lambda), ncol = length(zoom_K))
for(i in seq_along(zoom_lambda))
{
  for(j in seq_along(zoom_K))
  {
    zoom[i, j] <- loglik_dd_lambda_K(transform_pars(c(zoom_lambda[i], zoom_K[j])),
                                     brts)
  }
}
log_msg("optimizer_lhs on the surface")
set.seed(2)
lhs_surface <- optimizer_lhs(fun = loglik_dd_lambda_K,
                             lower = c(lambda = 0.05, K = 25),
                             upper = c(lambda = 3, K = 500),
                             sampling_scale = c('transformed', 'log'),
                             strategy = 'screen',
                             num_samples = 200,
                             num_best = 6,
                             min_dist = 0.1,
                             optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                             lhs_verbose = 0,
                             brts = brts)
results$surface <- list(mu = mu_fixed,
                        lambda = lambda_grid,
                        K = K_grid,
                        loglik = surface,
                        zoom_lambda = zoom_lambda,
                        zoom_K = zoom_K,
                        zoom_loglik = zoom,
                        lhs = lhs_surface)

saveRDS(results, file = file.path("vignettes", "vignette_results.rds"))
log_msg("done")
