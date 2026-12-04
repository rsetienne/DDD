test_that("lhs_sample gives one point per stratum within the bounds", {
  set.seed(1)
  n <- 20
  lower <- c(lambda = 0.1, mu = 0, K = 10)
  upper <- c(lambda = 2, mu = 1, K = 1000)
  trpars <- DDD::lhs_sample(n = n, lower = lower, upper = upper,
                            sampling_scale = c('original', 'transformed', 'log'))
  testthat::expect_equal(dim(trpars), c(n, 3))
  testthat::expect_equal(colnames(trpars), names(lower))
  pars <- DDD::untransform_pars(trpars)
  testthat::expect_true(all(t(pars) >= lower - 1E-12 & t(pars) <= upper + 1E-12))
  # position of each point in (0,1) on its sampling scale
  u <- cbind((pars[, 1] - lower[1]) / (upper[1] - lower[1]),
             (trpars[, 2] - DDD::transform_pars(lower[2])) /
               (DDD::transform_pars(upper[2]) - DDD::transform_pars(lower[2])),
             (log(pars[, 3]) - log(lower[3])) / (log(upper[3]) - log(lower[3])))
  for(j in 1:3)
  {
    testthat::expect_equal(sort(ceiling(u[, j] * n)), 1:n)
  }
})

test_that("lhs_sample handles infinite bounds and checks its input", {
  set.seed(2)
  trpars <- DDD::lhs_sample(n = 10, lower = c(0, 0), upper = c(Inf, Inf))
  testthat::expect_true(all(trpars > 0 & trpars < 1))
  testthat::expect_equal(colnames(trpars), c('par1', 'par2'))
  trpars1 <- DDD::lhs_sample(n = 7, lower = 0.5, upper = 3)
  testthat::expect_equal(dim(trpars1), c(7, 1))
  testthat::expect_error(DDD::lhs_sample(n = 5, lower = c(0, 1), upper = c(1, 0)))
  testthat::expect_error(DDD::lhs_sample(n = 5, lower = 0, upper = 1:2))
  testthat::expect_error(DDD::lhs_sample(n = 5, lower = 0, upper = Inf,
                                         sampling_scale = 'original'))
  testthat::expect_error(DDD::lhs_sample(n = 5, lower = 0, upper = 10,
                                         sampling_scale = 'log'))
  testthat::expect_error(DDD::lhs_sample(n = 5, lower = 1, upper = 10,
                                         sampling_scale = 'logarithmic'))
  testthat::expect_error(DDD::lhs_sample(n = 0, lower = 1, upper = 10))
})

# Bimodal test function on the transformed scale: a local maximum (value
# log(0.5)) at (0.25, 0.25) and the global maximum (value 0) at (0.7, 0.6)
bimodal <- function(trparsopt) {
  log(0.5 * exp(-sum((trparsopt - c(0.25, 0.25))^2) / 0.02) +
        exp(-sum((trparsopt - c(0.7, 0.6))^2) / 0.01))
}

test_that("optimizer_lhs strategy 'starts' optimizes from every sample", {
  set.seed(1)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(a = 0, b = 0),
                            upper = c(Inf, Inf),
                            strategy = 'starts',
                            num_starts = 10,
                            lhs_verbose = 0)
  testthat::expect_equal(nrow(out$runs), 10)
  testthat::expect_equal(nrow(out$samples), 10)
  testthat::expect_equal(out$fvalues, 0, tolerance = 1E-6)
  testthat::expect_equal(as.numeric(out$par), c(0.7, 0.6), tolerance = 1E-3)
  testthat::expect_equal(names(out$par), c('a', 'b'))
  testthat::expect_equal(out$conv, 0)
  testthat::expect_equal(out$num_agreeing, sum(out$runs$agrees))
  testthat::expect_true(is.na(out$agreement_reached))
  # runs that did not agree ended at the local maximum
  testthat::expect_equal(out$runs$fvalue[!out$runs$agrees],
                         rep(log(0.5), sum(!out$runs$agrees)),
                         tolerance = 1E-6)
  testthat::expect_true(all(c('a_init', 'b_init', 'a', 'b') %in% names(out$runs)))
})

test_that("optimizer_lhs strategy 'screen' optimizes from the best samples", {
  set.seed(1)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'screen',
                            num_samples = 150,
                            num_best = 4,
                            min_dist = 0,
                            lhs_verbose = 0)
  testthat::expect_equal(nrow(out$samples), 150)
  testthat::expect_equal(nrow(out$runs), 4)
  best_samples <- order(out$samples$fvalue, decreasing = TRUE)[1:4]
  testthat::expect_equal(out$runs$sample, best_samples)
  testthat::expect_equal(out$runs$init_fvalue, out$samples$fvalue[best_samples])
  testthat::expect_equal(out$fvalues, 0, tolerance = 1E-6)
})

test_that("optimizer_lhs strategy 'agree' stops as soon as enough runs agree", {
  set.seed(1)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'agree',
                            num_samples = 150,
                            num_agree = 3,
                            tol_agree = c(Inf, Inf),
                            lhs_verbose = 0)
  testthat::expect_equal(nrow(out$runs), 3)
  testthat::expect_true(out$agreement_reached)
  set.seed(1)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'agree',
                            num_samples = 150,
                            num_agree = 3,
                            lhs_verbose = 0)
  testthat::expect_true(out$agreement_reached)
  testthat::expect_gte(out$num_agreeing, 3)
  testthat::expect_true(out$runs$agrees[nrow(out$runs)])
  testthat::expect_equal(out$fvalues, 0, tolerance = 1E-6)
})

test_that("optimizer_lhs strategy 'agree' keeps going until max_starts", {
  set.seed(1)
  # with zero tolerance, different runs never agree exactly
  testthat::expect_warning(
    out <- DDD::optimizer_lhs(fun = bimodal,
                              lower = c(0, 0),
                              upper = c(Inf, Inf),
                              strategy = 'agree',
                              num_samples = 50,
                              num_agree = 2,
                              max_starts = 6,
                              min_dist = 0,
                              tol_agree = c(0, 0),
                              lhs_verbose = 0),
    'agree')
  testthat::expect_equal(nrow(out$runs), 6)
  testthat::expect_false(out$agreement_reached)
  # the starting points are used in order of decreasing initial value
  testthat::expect_false(is.unsorted(rev(out$runs$init_fvalue)))
  # narrow global peak that only a few starting points lead to: the search
  # continues past the first num_agree runs
  narrow <- function(trparsopt) {
    log(exp(-sum((trparsopt - c(0.3, 0.3))^2) / 0.3) +
          2 * exp(-sum((trparsopt - c(0.8, 0.8))^2) / 0.003))
  }
  set.seed(1)
  out <- suppressWarnings(DDD::optimizer_lhs(fun = narrow,
                                             lower = c(0, 0),
                                             upper = c(Inf, Inf),
                                             strategy = 'agree',
                                             num_samples = 100,
                                             num_agree = 3,
                                             max_starts = 12,
                                             lhs_verbose = 0))
  testthat::expect_gt(nrow(out$runs), 3)
  testthat::expect_lte(nrow(out$runs), 12)
  testthat::expect_gte(out$fvalues, narrow(c(0.8, 0.8)) - 1E-8)
})

test_that("optimizer_lhs skips samples with a non-finite likelihood", {
  half <- function(trparsopt) {
    if(trparsopt[1] > 0.5) return(-Inf)
    return(-sum((trparsopt - c(0.3, 0.4))^2))
  }
  set.seed(3)
  out <- DDD::optimizer_lhs(fun = half,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'starts',
                            num_starts = 10,
                            lhs_verbose = 0)
  testthat::expect_equal(nrow(out$samples), 10)
  testthat::expect_equal(nrow(out$runs), sum(is.finite(out$samples$fvalue)))
  testthat::expect_lt(nrow(out$runs), 10)
  testthat::expect_equal(as.numeric(out$par), c(0.3, 0.4), tolerance = 1E-3)
  failing <- function(trparsopt) stop('wrong input')
  testthat::expect_error(DDD::optimizer_lhs(fun = failing,
                                            lower = 0,
                                            upper = 1,
                                            num_starts = 3,
                                            lhs_verbose = 0),
                         'wrong input')
  testthat::expect_error(DDD::optimizer_lhs(fun = half,
                                            lower = c(0, 0),
                                            upper = c(1, 1),
                                            strategy = 'agree',
                                            num_agree = 5,
                                            max_starts = 3,
                                            lhs_verbose = 0))
})

test_that("optimizer_lhs skips candidates adjacent to used starting points", {
  # unit coordinates equal the transformed parameters for bounds 0 and Inf
  # on the transformed scale
  set.seed(4)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'screen',
                            num_samples = 200,
                            num_best = 6,
                            min_dist = 0.15,
                            lhs_verbose = 0)
  starts <- DDD::transform_pars(as.matrix(out$runs[, c('par1_init', 'par2_init')]))
  for(i in 2:nrow(starts))
  {
    for(j in 1:(i - 1))
    {
      testthat::expect_gte(max(abs(starts[i, ] - starts[j, ])) + 1E-12,
                           out$runs$min_dist[i])
    }
  }
  # the first start is the best sample; later ones are the best samples that
  # are not adjacent to earlier starts
  testthat::expect_equal(out$runs$sample[1], which.max(out$samples$fvalue))
  testthat::expect_true(any(out$runs$sample[-1] !=
                              order(out$samples$fvalue, decreasing = TRUE)[2:6]))
  # in one dimension the space runs out of room and min_dist is halved
  set.seed(5)
  out1 <- DDD::optimizer_lhs(fun = function(trparsopt) -(trparsopt - 0.4)^2,
                             lower = 0,
                             upper = Inf,
                             strategy = 'screen',
                             num_samples = 100,
                             num_best = 8,
                             min_dist = 0.3,
                             lhs_verbose = 0)
  testthat::expect_equal(nrow(out1$runs), 8)
  testthat::expect_equal(out1$runs$min_dist[1], 0.3)
  testthat::expect_lt(min(out1$runs$min_dist), 0.3)
  testthat::expect_false(is.unsorted(rev(out1$runs$min_dist)))
  testthat::expect_equal(as.numeric(out1$par), 0.4, tolerance = 1E-4)
})

test_that("optimizer_lhs uses the initial guess as a candidate", {
  set.seed(6)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'starts',
                            num_starts = 4,
                            trparsopt = c(0.3, 0.2),
                            lhs_verbose = 0)
  testthat::expect_equal(nrow(out$samples), 5)
  testthat::expect_equal(out$samples$source, c(rep('lhs', 4), 'initial'))
  testthat::expect_equal(out$runs$sample[1], 5)
  testthat::expect_equal(nrow(out$runs), 5)
  testthat::expect_equal(out$runs$fvalue[1], log(0.5), tolerance = 1E-6)
  set.seed(6)
  out <- DDD::optimizer_lhs(fun = bimodal,
                            lower = c(0, 0),
                            upper = c(Inf, Inf),
                            strategy = 'screen',
                            num_samples = 30,
                            num_best = 2,
                            trparsopt = c(0.7, 0.6),
                            lhs_verbose = 0)
  # the initial guess is at the maximum, so it ranks first
  testthat::expect_equal(out$runs$sample[1], 31)
})

test_that("optimizer dispatches to optimizer_lhs when optimmethod is a list", {
  set.seed(7)
  out1 <- DDD::optimizer(optimmethod = list(lower = c(0, 0),
                                            upper = c(Inf, Inf),
                                            strategy = 'screen',
                                            num_samples = 40,
                                            num_best = 3,
                                            lhs_verbose = 0),
                         optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                         fun = bimodal,
                         trparsopt = c(0.5, 0.5))
  set.seed(7)
  out2 <- DDD::optimizer_lhs(fun = bimodal,
                             lower = c(0, 0),
                             upper = c(Inf, Inf),
                             strategy = 'screen',
                             num_samples = 40,
                             num_best = 3,
                             trparsopt = c(0.5, 0.5),
                             lhs_verbose = 0)
  testthat::expect_equal(out1, out2)
  # leaving out the initial guess
  set.seed(7)
  out3 <- DDD::optimizer(optimmethod = list(lower = c(0, 0),
                                            upper = c(Inf, Inf),
                                            strategy = 'screen',
                                            num_samples = 40,
                                            num_best = 3,
                                            trparsopt = NULL,
                                            lhs_verbose = 0),
                         optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                         fun = bimodal,
                         trparsopt = c(0.5, 0.5))
  testthat::expect_equal(nrow(out3$samples), 40)
  # ranges for all parameters of the model are subset with idparsopt
  fun3 <- function(trparsopt, idparsopt) {
    -sum((trparsopt - c(0.2, 0.4, 0.6)[idparsopt])^2)
  }
  set.seed(8)
  out4 <- DDD::optimizer(optimmethod = list(lower = c(a = 0, b = 0, c = 0),
                                            upper = c(Inf, Inf, Inf),
                                            sampling_scale = c('transformed', 'transformed', 'transformed'),
                                            strategy = 'starts',
                                            num_starts = 3,
                                            lhs_verbose = 0),
                         optimpars = c(1E-6, 1E-6, 1E-8, 1000, 0),
                         fun = fun3,
                         trparsopt = c(0.5, 0.5),
                         idparsopt = c(1, 3))
  testthat::expect_equal(names(out4$par), c('a', 'c'))
  testthat::expect_equal(as.numeric(out4$par), c(0.2, 0.6), tolerance = 1E-4)
  testthat::expect_error(DDD::optimizer(optimmethod = list(lower = c(0, 0, 0),
                                                           upper = c(1, 1, 1)),
                                        fun = bimodal,
                                        trparsopt = c(0.5, 0.5)),
                         'all parameters')
  testthat::expect_error(DDD::optimizer(optimmethod = list(strategy = 'agree'),
                                        fun = bimodal,
                                        trparsopt = c(0.5, 0.5)),
                         'lower')
  testthat::expect_error(DDD::optimizer(optimmethod = list(lower = c(0, 0),
                                                           upper = c(1, 1),
                                                           optimmethod = list()),
                                        fun = bimodal,
                                        trparsopt = c(0.5, 0.5)))
})

test_that("dd_ML can use optimizer_lhs through optimmethod", {
  testthat::skip_on_cran()
  brts <- 1:10
  lhs_settings <- list(lower = c(lambda = 0.1, mu = 0, K = 10.5),
                       upper = c(lambda = 2, mu = 1, K = 100),
                       sampling_scale = c('transformed', 'transformed', 'log'),
                       strategy = 'agree',
                       num_samples = 60,
                       num_agree = 2,
                       lhs_verbose = 0)
  set.seed(42)
  res <- suppressMessages(DDD::dd_ML(brts = brts,
                                     idparsopt = 1:3,
                                     optimmethod = lhs_settings))
  testthat::expect_equal(res$loglik, -24.540881, tolerance = 1E-6)
  testthat::expect_equal(c(res$lambda, res$mu, res$K),
                         c(0.57438, 0.03556, 10.72603),
                         tolerance = 1E-4)
  testthat::expect_equal(res$conv, 0)
  # constant-rate model with the same settings (as in dd_LR): the range of K
  # is dropped because K is fixed
  set.seed(42)
  res_cr <- DDD::dd_ML(brts = brts,
                       initparsopt = c(0.2, 0.05),
                       idparsopt = 1:2,
                       idparsfix = 3,
                       parsfix = Inf,
                       optimmethod = lhs_settings)
  testthat::expect_equal(res_cr$loglik, -26.794464, tolerance = 1E-5)
  testthat::expect_equal(res_cr$K, Inf)
})

test_that("optimizer_lhs gives the same results with parallel computing", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 2)
  for (strategy in c('starts', 'screen')) {
    set.seed(5)
    seq_out <- DDD::optimizer_lhs(fun = bimodal, lower = c(0, 0), upper = c(Inf, Inf),
                                  strategy = strategy, num_starts = 4,
                                  num_samples = 60, num_best = 3, lhs_verbose = 0)
    set.seed(5)
    par_out <- DDD::optimizer_lhs(fun = bimodal, lower = c(0, 0), upper = c(Inf, Inf),
                                  strategy = strategy, num_starts = 4,
                                  num_samples = 60, num_best = 3, lhs_verbose = 0,
                                  num_cores = 2)
    expect_equal(par_out$samples, seq_out$samples, info = strategy)
    expect_equal(par_out$runs, seq_out$runs, info = strategy)
    expect_equal(par_out$par, seq_out$par, info = strategy)
  }
  # only the screening in parallel
  set.seed(5)
  scr_out <- DDD::optimizer_lhs(fun = bimodal, lower = c(0, 0), upper = c(Inf, Inf),
                                strategy = 'screen', num_samples = 60, num_best = 3,
                                lhs_verbose = 0, num_cores = 2,
                                parallel_phase = 'screening')
  expect_equal(scr_out$runs, seq_out$runs)
  # strategy 'agree' starts a new optimization whenever a worker is free (with
  # the package future) or runs batches (without it)
  set.seed(5)
  agr_out <- DDD::optimizer_lhs(fun = bimodal, lower = c(0, 0), upper = c(Inf, Inf),
                                strategy = 'agree', num_samples = 100, num_agree = 3,
                                lhs_verbose = 0, num_cores = 2)
  expect_true(agr_out$agreement_reached)
  expect_gte(nrow(agr_out$runs), 3)
  expect_equal(agr_out$fvalues, 0, tolerance = 1E-6)
  # every run starts from a different candidate
  expect_false(any(duplicated(agr_out$runs$sample)))
})

test_that("optimizer_lhs works with a user-supplied cluster and reports errors on workers", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 2)
  target <- c(0.2, 0.7)
  fun_with_global <- function(trparsopt) -sum((trparsopt - lhs_test_target)^2)
  # lhs_test_target does not exist on the workers
  expect_error(DDD::optimizer_lhs(fun = fun_with_global, lower = c(0, 0), upper = c(1, 1),
                                  num_starts = 3, lhs_verbose = 0, num_cores = 2),
               'lhs_test_target')
  cl <- parallel::makePSOCKcluster(2)
  on.exit(parallel::stopCluster(cl))
  lhs_test_target <- target
  parallel::clusterExport(cl, 'lhs_test_target', envir = environment())
  environment(fun_with_global) <- globalenv()
  out <- DDD::optimizer_lhs(fun = fun_with_global, lower = c(0, 0), upper = c(1, 1),
                            num_starts = 3, lhs_verbose = 0, cl = cl,
                            sampling_scale = 'original',
                            optimpars = c(1E-6, 1E-6, 1E-8, 1000, 0))
  expect_equal(as.numeric(out$par), target, tolerance = 1E-3)
  # the cluster is not stopped by optimizer_lhs
  expect_equal(length(parallel::clusterCall(cl, function() 1)), 2)
})

test_that("parallel settings can be passed through optimizer", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 2)
  set.seed(7)
  out1 <- DDD::optimizer(optimmethod = list(lower = c(0, 0), upper = c(Inf, Inf),
                                            strategy = 'screen', num_samples = 40,
                                            num_best = 2, lhs_verbose = 0,
                                            num_cores = 2),
                         optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                         fun = bimodal, trparsopt = c(0.5, 0.5))
  set.seed(7)
  out2 <- DDD::optimizer(optimmethod = list(lower = c(0, 0), upper = c(Inf, Inf),
                                            strategy = 'screen', num_samples = 40,
                                            num_best = 2, lhs_verbose = 0),
                         optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                         fun = bimodal, trparsopt = c(0.5, 0.5))
  expect_equal(out1$runs, out2$runs)
})

test_that("asynchronous 'agree' finishes running optimizations on a user-supplied cluster", {
  skip_on_cran()
  skip_if_not_installed('future')
  skip_if(parallel::detectCores() < 2)
  slow_bimodal <- function(trparsopt) {
    Sys.sleep(0.001 + 0.01 * trparsopt[1])
    log(0.5 * exp(-sum((trparsopt - c(0.25, 0.25))^2) / 0.02) +
          exp(-sum((trparsopt - c(0.7, 0.6))^2) / 0.01))
  }
  cl <- parallel::makePSOCKcluster(2)
  on.exit(parallel::stopCluster(cl))
  set.seed(3)
  out <- DDD::optimizer_lhs(fun = slow_bimodal, lower = c(0, 0), upper = c(Inf, Inf),
                            strategy = 'agree', num_samples = 100, num_agree = 3,
                            lhs_verbose = 0, cl = cl)
  expect_true(out$agreement_reached)
  expect_equal(out$fvalues, 0, tolerance = 1E-6)
  # the cluster can be used again
  expect_equal(unlist(parallel::clusterCall(cl, function() 1)), c(1, 1))
})

test_that("stochastic optimization methods give reproducible results in parallel", {
  skip_on_cran()
  skip_if_not_installed('pso')
  skip_if(parallel::detectCores() < 2)
  run <- function() {
    set.seed(11)
    # with maxiter = 30, pso does not converge, which gives a warning
    suppressWarnings(
      DDD::optimizer_lhs(fun = bimodal, lower = c(0, 0), upper = c(Inf, Inf),
                         strategy = 'screen', num_samples = 30, num_best = 3,
                         optimmethod = 'pso', optimpars = c(1E-4, 1E-4, 1E-6, 30, 0),
                         lhs_verbose = 0, num_cores = 2))
  }
  out1 <- run()
  out2 <- run()
  expect_equal(out1$runs, out2$runs)
})

test_that("optimizer_lhs saves the starting points to a file", {
  file <- tempfile(fileext = '.rds')
  on.exit(unlink(file))
  set.seed(4)
  out <- DDD::optimizer_lhs(fun = bimodal, lower = c(a = 0, b = 0), upper = c(Inf, Inf),
                            strategy = 'screen', num_samples = 100, num_best = 4,
                            starts_file = file, run_optimizations = FALSE,
                            lhs_verbose = 0)
  expect_true(file.exists(file))
  expect_equal(out$conv, -99)
  expect_null(out$runs)
  saved <- readRDS(file)
  expect_equal(names(saved), c('pars', 'trpars', 'starts', 'samples', 'settings'))
  expect_equal(dim(saved$pars), c(4, 2))
  expect_equal(colnames(saved$pars), c('a', 'b'))
  expect_equal(saved$trpars, DDD::transform_pars(saved$pars), tolerance = 1E-12)
  expect_equal(saved$starts, out$starts)
  # the same starting points as those optimized by a full run
  set.seed(4)
  full <- DDD::optimizer_lhs(fun = bimodal, lower = c(a = 0, b = 0), upper = c(Inf, Inf),
                             strategy = 'screen', num_samples = 100, num_best = 4,
                             starts_file = file, lhs_verbose = 0)
  expect_equal(full$runs$sample, saved$starts$sample)
  # optimizing from the saved starting points one by one, as separate jobs
  # would, gives the same results
  for (i in 1:4) {
    res <- DDD::optimizer(optimmethod = 'simplex',
                          optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                          fun = bimodal, trparsopt = as.numeric(saved$trpars[i, ]))
    expect_equal(res$fvalues, full$runs$fvalue[i])
  }
})

test_that("starting points can be saved through the maximum likelihood functions", {
  file <- tempfile(fileext = '.rds')
  on.exit(unlink(file))
  brts <- 1:10
  set.seed(5)
  res <- suppressMessages(DDD::bd_ML(
    brts = brts,
    optimmethod = list(lower = c(0.01, 0), upper = c(2, 2), strategy = 'screen',
                       num_samples = 50, num_best = 3, starts_file = file,
                       run_optimizations = FALSE, lhs_verbose = 0)))
  saved <- readRDS(file)
  expect_equal(dim(saved$pars), c(3, 2))
  fits <- lapply(1:3, function(i) {
    suppressMessages(DDD::bd_ML(brts = brts, initparsopt = saved$pars[i, ]))
  })
  logliks <- vapply(fits, function(f) f$loglik, numeric(1))
  expect_true(all(is.finite(logliks)))
})
