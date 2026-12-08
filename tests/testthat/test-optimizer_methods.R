# Tests of the optimization methods of optimizer() in situations that used to fail

test_that("optim::Brent works for a single parameter and gives an error for more", {
  f1 <- function(trparsopt) -sum((trparsopt - 0.3)^2)
  out <- DDD::optimizer(optimmethod = 'optim::Brent',
                        optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                        fun = f1, trparsopt = 0.5)
  expect_equal(as.numeric(out$par), 0.3, tolerance = 1E-5)
  expect_equal(out$conv, 0)
  f2 <- function(trparsopt) -sum((trparsopt - c(0.3, 0.6))^2)
  expect_error(DDD::optimizer(optimmethod = 'optim::Brent',
                              optimpars = c(1E-4, 1E-4, 1E-6, 1000, 0),
                              fun = f2, trparsopt = c(0.5, 0.5)),
               'single parameter')
})

test_that("gradient-based optim methods cope with a likelihood of zero", {
  # the maximum lies on the boundary of the region where the likelihood is
  # positive, so finite-difference steps cross into the region where it is zero
  f <- function(trparsopt) {
    if (trparsopt[2] < 0) return(-Inf)
    -sum((trparsopt - c(0.3, -0.1))^2)
  }
  for (method in c('optim::BFGS', 'optim::CG', 'optim::L-BFGS-B')) {
    out <- DDD::optimizer(optimmethod = method,
                          optimpars = c(1E-6, 1E-6, 1E-8, 1000, 0),
                          fun = f, trparsopt = c(0.5, 0.2))
    expect_true(is.finite(out$fvalues), info = method)
    expect_gt(out$fvalues, f(c(0.5, 0.2)))
  }
  out <- DDD::optimizer(optimmethod = 'optim::L-BFGS-B',
                        optimpars = c(1E-6, 1E-6, 1E-8, 1000, 0),
                        fun = f, trparsopt = c(0.5, 0.2))
  expect_equal(as.numeric(out$par), c(0.3, 0), tolerance = 1E-4)
})

test_that("optim methods find the maximum of a likelihood with positive values", {
  # abstol was passed to optim, which made it stop when the objective (minus the
  # loglikelihood) dropped below it
  f <- function(trparsopt) 5 - sum((trparsopt - c(0.3, 0.6))^2)
  for (method in c('optim::Nelder-Mead', 'optim::BFGS')) {
    out <- DDD::optimizer(optimmethod = method,
                          optimpars = c(1E-6, 1E-8, 1E-8, 1000, 0),
                          fun = f, trparsopt = c(0.5, 0.5))
    expect_equal(out$fvalues, 5, tolerance = 1E-6, info = method)
  }
})

test_that("pso stops when it has converged and copes with NaN", {
  skip_if_not_installed('pso')
  f <- function(trparsopt) {
    if (trparsopt[1] > 0.8) return(NaN)
    -sum((trparsopt - c(0.3, 0.6))^2)
  }
  n_eval <- 0
  counted <- function(trparsopt) {
    n_eval <<- n_eval + 1
    f(trparsopt)
  }
  set.seed(1)
  out <- DDD::optimizer(optimmethod = 'pso',
                        optimpars = c(1E-4, 1E-4, 1E-6, 5000, 0),
                        fun = counted, trparsopt = c(0.5, 0.5))
  expect_equal(out$conv, 0)
  expect_equal(as.numeric(out$par), c(0.3, 0.6), tolerance = 1E-3)
  swarm_size <- floor(10 + 2 * sqrt(2))
  expect_lt(n_eval, 5000 * swarm_size)
  # reaching maxiter gives convergence code 1
  set.seed(1)
  out <- DDD::optimizer(optimmethod = 'pso',
                        optimpars = c(1E-4, 1E-4, 1E-6, 5, 0),
                        fun = f, trparsopt = c(0.5, 0.5))
  expect_equal(out$conv, 1)
})

test_that("DEoptim copes with NaN", {
  skip_if_not_installed('DEoptim')
  f <- function(trparsopt) {
    if (trparsopt[1] > 0.8) return(NaN)
    -sum((trparsopt - c(0.3, 0.6))^2)
  }
  set.seed(1)
  out <- DDD::optimizer(optimmethod = 'DEoptim',
                        optimpars = c(1E-4, 1E-4, 1E-6, 200, 0),
                        fun = f, trparsopt = c(0.5, 0.5))
  expect_equal(as.numeric(out$par), c(0.3, 0.6), tolerance = 1E-3)
})
