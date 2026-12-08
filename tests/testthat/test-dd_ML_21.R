test_that("K and x of ddmodel 2.1 are converted correctly", {
  la <- c(0.8, 0.5, 0.3)
  mu <- c(0.1, 0.2, 0)
  K <- c(30, 1E5, 20)
  x <- DDD:::dd_K_to_x(la = la, mu = mu, K = K)
  testthat::expect_equal(x[1:2], log(la[1:2]/mu[1:2])/log(K[1:2]))
  testthat::expect_equal(DDD:::dd_x_to_K(la = la[1:2], mu = mu[1:2], x = x[1:2]), K[1:2])
  testthat::expect_equal(DDD:::dd_x_to_K(la = la, mu = mu, x = c(1, 0, 1)), c(8, Inf, Inf))
  testthat::expect_equal(DDD:::dd_K_to_x(la = 0.8, mu = 0.1, K = Inf), 0)
})

test_that("ddmodel 2.1 and ddmodel 2.3 have the same likelihood", {
  brts <- 1:10
  pars2 <- c(60, 2.1, 1, 1, 0, 2)
  for(pars in list(c(0.8, 0.1, 30), c(1.2, 0.05, 15), c(0.6, 0.3, 200)))
  {
    x <- log(pars[1]/pars[2])/log(pars[3])
    ll21 <- DDD::dd_loglik(pars1 = pars, pars2 = pars2, brts = brts, missnumspec = 0)
    ll23 <- DDD::dd_loglik(pars1 = c(pars[1:2], x), pars2 = replace(pars2, 2, 2.3), brts = brts, missnumspec = 0)
    testthat::expect_equal(ll21, ll23, tolerance = 1E-10)
  }
})

test_that("dd_ML optimizes ddmodel 2.1 as ddmodel 2.3", {
  testthat::skip_on_cran()
  brts <- 1:10
  # mu is fixed to keep the test fast
  out <- utils::capture.output(
    r21 <- DDD::dd_ML(brts = brts, ddmodel = 2.1, initparsopt = c(0.5, 20),
                      idparsopt = c(1, 3), idparsfix = 2, parsfix = 0.05,
                      res = 60, verbose = 1)
  )
  testthat::expect_true(any(grepl('optimized as ddmodel 2.3', out)))
  testthat::expect_true(any(grepl('x = log(lambda/mu)/log(K)', out, fixed = TRUE)))
  utils::capture.output(
    r23 <- DDD::dd_ML(brts = brts, ddmodel = 2.3,
                      initparsopt = c(0.5, log(0.5/0.05)/log(20)),
                      idparsopt = c(1, 3), idparsfix = 2, parsfix = 0.05,
                      res = 60)
  )
  testthat::expect_equal(r21$conv, 0)
  testthat::expect_equal(r21$loglik, r23$loglik, tolerance = 1E-10)
  testthat::expect_equal(r21$lambda, r23$lambda, tolerance = 1E-10)
  testthat::expect_equal(r21$mu, 0.05)
  testthat::expect_equal(r21$K, (r23$lambda/0.05)^(1/r23$K), tolerance = 1E-8)
  # the reported estimates reproduce the maximum loglikelihood of ddmodel 2.1
  ll <- DDD::dd_loglik(pars1 = c(r21$lambda, r21$mu, r21$K),
                       pars2 = c(60, 2.1, 1, 1, 0, 2), brts = brts, missnumspec = 0)
  testthat::expect_equal(ll, r21$loglik, tolerance = 1E-8)
})

test_that("ddmodel 2.1 is optimized directly when K is fixed or below 1", {
  testthat::skip_on_cran()
  brts <- 1:10
  testthat::expect_false(DDD:::dd_ML_use_23(ddmodel = 2.1, initparsopt = c(0.5, 0.1),
    idparsopt = 1:2, parsfix = 20, idparsfix = 3, optimmethod = 'simplex'))
  testthat::expect_false(DDD:::dd_ML_use_23(ddmodel = 2.1, initparsopt = c(0.5, 0.1, 0.5),
    idparsopt = 1:3, parsfix = NULL, idparsfix = NULL, optimmethod = 'simplex'))
  testthat::expect_false(DDD:::dd_ML_use_23(ddmodel = 2.1, initparsopt = c(0.5, 0, 20),
    idparsopt = 1:3, parsfix = NULL, idparsfix = NULL, optimmethod = 'simplex'))
  testthat::expect_true(DDD:::dd_ML_use_23(ddmodel = 2.1, initparsopt = c(0.5, 0.1, 20),
    idparsopt = 1:3, parsfix = NULL, idparsfix = NULL, optimmethod = 'simplex'))
  testthat::expect_false(DDD:::dd_ML_use_23(ddmodel = 2.1, initparsopt = c(0.5, 0.1, 20),
    idparsopt = 1:3, parsfix = NULL, idparsfix = NULL,
    optimmethod = list(lower = c(0, 0, 0.1), upper = c(1, 1, 0.9))))
  out <- utils::capture.output(
    r <- DDD::dd_ML(brts = brts, ddmodel = 2.1, initparsopt = c(0.5, 0.05),
                    idparsopt = 1:2, idparsfix = 3, parsfix = 20, res = 60,
                    verbose = 1)
  )
  testthat::expect_false(any(grepl('optimized as ddmodel 2.3', out)))
  testthat::expect_equal(r$K, 20)
  ll <- DDD::dd_loglik(pars1 = c(r$lambda, r$mu, 20), pars2 = c(60, 2.1, 1, 1, 0, 2),
                       brts = brts, missnumspec = 0)
  testthat::expect_equal(ll, r$loglik, tolerance = 1E-8)
})

test_that("ranges of K are converted into ranges of x", {
  settings <- list(lower = c(0.2, 0, 10), upper = c(2, 0.1, 100),
                   sampling_scale = c('transformed', 'transformed', 'log'))
  conv <- DDD:::dd_ML_ranges_K_to_x(settings = settings, idparsopt = 1:3,
                                    parsfix = NULL, idparsfix = NULL)
  testthat::expect_equal(conv$lower[3], log(0.2/0.1)/log(100))
  testthat::expect_equal(conv$upper[3], Inf)
  testthat::expect_equal(conv$sampling_scale[3], 'transformed')
  testthat::expect_equal(conv$lower[1:2], settings$lower[1:2])
  # mu fixed, ranges for the optimized parameters only
  conv <- DDD:::dd_ML_ranges_K_to_x(settings = list(lower = c(0.2, 10), upper = c(2, 100)),
                                    idparsopt = c(1, 3), parsfix = 0.1, idparsfix = 2)
  testthat::expect_equal(conv$lower, c(0.2, log(2)/log(100)))
  testthat::expect_equal(conv$upper, c(2, log(20)/log(10)))
})

test_that("starting points of ddmodel 2.1 are saved in terms of K", {
  testthat::skip_on_cran()
  brts <- 1:10
  starts_file <- tempfile(fileext = '.rds')
  on.exit(unlink(starts_file))
  lhs_settings <- list(lower = c(lambda = 0.2, mu = 0, K = 10.5),
                       upper = c(lambda = 2, mu = 1, K = 100),
                       strategy = 'screen', num_samples = 20, num_best = 3,
                       starts_file = starts_file, run_optimizations = FALSE,
                       lhs_verbose = 0)
  set.seed(3)
  r <- DDD::dd_ML(brts = brts, ddmodel = 2.1, initparsopt = c(0.5, 20),
                  idparsopt = c(1, 3), idparsfix = 2, parsfix = 0.05,
                  res = 60, optimmethod = lhs_settings)
  testthat::expect_equal(r$conv, -99)
  saved <- readRDS(starts_file)
  testthat::expect_equal(colnames(saved$pars), c('lambda', 'K'))
  testthat::expect_equal(saved$settings$lower, c(lambda = 0.2, K = 10.5))
  testthat::expect_equal(saved$settings$upper, c(lambda = 2, K = 100))
  testthat::expect_equal(saved$trpars, DDD:::transform_pars(saved$pars),
                         ignore_attr = TRUE)
  testthat::expect_equal(as.matrix(saved$starts[, c('lambda', 'K')]), saved$pars,
                         ignore_attr = TRUE)
  # the likelihood of ddmodel 2.1 at the saved starting points is the
  # likelihood that was computed for them
  for(i in seq_len(nrow(saved$pars)))
  {
    ll <- DDD::dd_loglik(pars1 = c(saved$pars[i, 'lambda'], 0.05, saved$pars[i, 'K']),
                         pars2 = c(60, 2.1, 1, 1, 0, 2), brts = brts, missnumspec = 0)
    testthat::expect_equal(ll, saved$starts$init_fvalue[i], tolerance = 1E-8)
  }
  ok <- is.finite(saved$samples$fvalue)
  ll <- sapply(which(ok)[1:3], function(i)
    DDD::dd_loglik(pars1 = c(saved$samples$lambda[i], 0.05, saved$samples$K[i]),
                   pars2 = c(60, 2.1, 1, 1, 0, 2), brts = brts, missnumspec = 0))
  testthat::expect_equal(ll, saved$samples$fvalue[which(ok)[1:3]], tolerance = 1E-8)
})
