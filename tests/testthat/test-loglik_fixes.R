# Regression tests for bugs fixed in the likelihood functions

sim_brts <- function() {
  set.seed(1)
  DDD::dd_sim(pars = c(0.8, 0.1, 30), age = 10)$brts
}

test_that("ddmodel 5 with r = 0 gives the likelihood of ddmodel 1", {
  # changepars() used positions in pars[sel] as positions in pars, so r = 0 set K to 1e-14
  brts <- sim_brts()
  pars <- c(1.18, 0.125, 30.4)
  for (cond in 0:1) {
    ll1 <- DDD::dd_loglik(pars1 = pars, pars2 = c(320, 1, cond, 1, 0, 2),
                          brts = brts, missnumspec = 0)
    for (r in c(0, 1e-10)) {
      ll5 <- DDD::dd_loglik(pars1 = c(pars, r), pars2 = c(320, 5, cond, 1, 0, 2),
                            brts = brts, missnumspec = 0)
      expect_equal(ll5, ll1, tolerance = 1e-6, info = sprintf("cond = %d, r = %g", cond, r))
    }
  }
})

test_that("the analytical likelihood of ddmodel 2.3 equals the numerical one", {
  # expm::expAtv failed for x = 2, which gave a loglikelihood of -Inf
  brts <- sim_brts()
  for (x in c(0.5, 2)) {
    pars2 <- c(320, 2.3, 1, 1, 0, 2)
    analytical <- DDD::dd_loglik(pars1 = c(0.8, 0.1, x), pars2 = pars2, brts = brts,
                                 missnumspec = 0)
    numerical <- DDD::dd_loglik(pars1 = c(0.8, 0.1, x), pars2 = pars2, brts = brts,
                                missnumspec = 0, methode = 'odeint::runge_kutta_cash_karp54')
    expect_true(is.finite(analytical), info = sprintf("x = %g", x))
    expect_equal(analytical, numerical, tolerance = 1e-5, info = sprintf("x = %g", x))
  }
})

test_that("the rates of the 2.x models are finite at zero diversity", {
  for (ddmodel in c(2.1, 2.2, 2.3)) {
    M <- as.matrix(DDD:::dd_loglik_M_aux(c(0.8, 0.1, 20), lx = 5, k = 0, ddep = ddmodel))
    expect_true(all(is.finite(M)), info = sprintf("ddmodel = %g", ddmodel))
  }
})

test_that("dd_MS_loglik gives the same result with all solvers, also for zero rates", {
  brtsM <- 4:10
  brtsS <- seq(0.1, 3.5, 0.7)
  pars2 <- c(140, 1.3, 0, 5, 0, 2)
  for (pars1 in list(c(1.084, 0.1506, 14.5, 1.084, 0.1506, 3.995),
                     c(1.084, 0.1506, 14.5, 1.3, 0, 3.995))) {
    odeint <- DDD::dd_MS_loglik(pars1 = pars1, pars2 = pars2, brtsM = brtsM,
                                brtsS = brtsS, missnumspec = 0)
    expect_true(is.finite(odeint))
    for (methode in c('analytical', 'lsoda')) {
      other <- DDD::dd_MS_loglik(pars1 = pars1, pars2 = pars2, brtsM = brtsM,
                                 brtsS = brtsS, missnumspec = 0, methode = methode)
      expect_equal(other, odeint, tolerance = 1e-6,
                   info = sprintf("methode = %s, mu_S = %g", methode, pars1[5]))
    }
  }
})

test_that("dd_MS_ML works with its default solver", {
  # the default methode = 'ode45' was not supported by dd_MS_loglik ("F95 is gone")
  res <- suppressMessages(DDD::dd_MS_ML(
    brtsM = 4:10, brtsS = seq(0.1, 3.5, 0.7), tsplit = 5, idparsopt = c(1:3, 6),
    initparsopt = c(0.885, 2e-14, 20, 4.001), idparsfix = NULL, parsfix = NULL,
    idparsnoshift = c(4, 5), cond = 0, tol = c(3E-1, 3E-1, 3E-1)))
  expect_true(is.finite(res$loglik))
  expect_equal(res$conv, 0)
})
