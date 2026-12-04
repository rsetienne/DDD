# Optimizing ddmodel 2.1 as ddmodel 2.3
#
# In ddmodel 2.1 the speciation rate is lambda(N) = lambda0 * N^(-x) with
# x = log(lambda0/mu0)/log(K), so that lambda(K) = mu0. In ddmodel 2.3 the
# speciation rate is the same function, but with x as parameter in place of
# K. For K > 1 (x > 0) the two are therefore the same model, with
# K = (lambda0/mu0)^(1/x). The maximum likelihood of ddmodel 2.1 is often
# found in the limit mu0 -> 0 and K -> Inf, on a ridge in its parameters
# along which x hardly changes, and where the simplex method converges very
# slowly or not at all. In the parameters of ddmodel 2.3 the same maximum is
# a regular one. dd_ML therefore optimizes ddmodel 2.1 as ddmodel 2.3 and
# converts the estimate of x back to K.

dd_K_to_x <- function(la, mu, K)
{
  x <- log(la/mu)/log(K)
  x[K == Inf] <- 0
  return(x)
}

dd_x_to_K <- function(la, mu, x)
{
  K <- exp(log(la/mu)/x)
  K[is.nan(K) | mu == 0 | x == 0] <- Inf
  return(K)
}

# all three parameters (lambda, mu, K) from the optimized and fixed ones
dd_ML_pars_full <- function(pars, idpars, parsfix, idparsfix)
{
  full <- rep(NA_real_, 3)
  full[idpars] <- pars
  if(length(idparsfix) != 0) full[idparsfix] <- parsfix
  return(full)
}

# replaces K by x in a vector of optimized parameters
dd_ML_K_to_x <- function(pars, idpars, parsfix, idparsfix)
{
  full <- dd_ML_pars_full(pars = pars, idpars = idpars, parsfix = parsfix, idparsfix = idparsfix)
  pars[idpars == 3] <- dd_K_to_x(la = full[1], mu = full[2], K = full[3])
  return(pars)
}

# the positions of lambda, mu and K in the ranges of optimizer_lhs, which may
# be given for the optimized parameters only or for all parameters (NA when
# a parameter is not in the ranges); NULL if the ranges cannot be interpreted
dd_ML_range_positions <- function(numranges, idparsopt)
{
  if(numranges == length(idparsopt))
  {
    return(match(1:3, idparsopt))
  }
  if(numranges == 3)
  {
    return(1:3)
  }
  return(NULL)
}

# the lowest and highest value of lambda, mu and K in the ranges (fixed
# parameters have a single value)
dd_ML_range_bounds <- function(settings, idparsopt, parsfix, idparsfix)
{
  lower <- settings[['lower']]
  upper <- settings[['upper']]
  if(!is.numeric(lower) || !is.numeric(upper) || length(lower) != length(upper))
  {
    return(NULL)
  }
  pos <- dd_ML_range_positions(numranges = length(lower), idparsopt = idparsopt)
  if(is.null(pos))
  {
    return(NULL)
  }
  lo <- hi <- rep(NA_real_, 3)
  for(i in 1:3)
  {
    if(i %in% idparsopt)
    {
      lo[i] <- lower[pos[i]]
      hi[i] <- upper[pos[i]]
    } else
    {
      lo[i] <- hi[i] <- parsfix[idparsfix == i]
    }
  }
  if(any(is.na(c(lo, hi))))
  {
    return(NULL)
  }
  return(list(lo = lo, hi = hi, pos = pos))
}

# Whether dd_ML should optimize ddmodel 2.1 as ddmodel 2.3. This requires K
# to be optimized (when K is fixed, x is not fixed), and initial values for
# which ddmodel 2.1 has a finite likelihood and that correspond to x > 0
# (K > 1); ranges for Latin hypercube sampling should include K > 1
dd_ML_use_23 <- function(ddmodel, initparsopt, idparsopt, parsfix, idparsfix, optimmethod)
{
  if(ddmodel != 2.1 || !(3 %in% idparsopt))
  {
    return(FALSE)
  }
  full <- dd_ML_pars_full(pars = initparsopt, idpars = idparsopt, parsfix = parsfix, idparsfix = idparsfix)
  if(any(is.na(full)) || !is.finite(full[1]) || !(full[2] > 0) || !(full[1] > full[2]) || !(full[3] > 1))
  {
    return(FALSE)
  }
  if(is.list(optimmethod))
  {
    bounds <- dd_ML_range_bounds(settings = optimmethod, idparsopt = idparsopt, parsfix = parsfix, idparsfix = idparsfix)
    if(is.null(bounds) || !(bounds$hi[3] > 1))
    {
      return(FALSE)
    }
  }
  return(TRUE)
}

# Converts the ranges of K for Latin hypercube sampling into a range of x
# that contains x for all combinations of lambda, mu and K within the ranges
dd_ML_ranges_K_to_x <- function(settings, idparsopt, parsfix, idparsfix)
{
  bounds <- dd_ML_range_bounds(settings = settings, idparsopt = idparsopt, parsfix = parsfix, idparsfix = idparsfix)
  lo <- bounds$lo
  hi <- bounds$hi
  kpos <- bounds$pos[3]
  x_lo <- suppressWarnings(log(lo[1]/hi[2])/log(hi[3]))
  if(is.na(x_lo) || x_lo < 0) x_lo <- 0
  if(lo[3] <= 1 || lo[2] == 0)
  {
    x_hi <- Inf
  } else
  {
    x_hi <- suppressWarnings(log(hi[1]/lo[2])/log(lo[3]))
    if(is.na(x_hi)) x_hi <- Inf
  }
  x_hi <- max(x_hi, x_lo)
  settings$lower[kpos] <- x_lo
  settings$upper[kpos] <- x_hi
  # 'original' and 'log' sampling need finite (and for 'log' positive) bounds
  scale <- settings[['sampling_scale']]
  if(!is.null(scale) && length(scale) %in% c(1, length(settings$lower)))
  {
    scale <- rep(scale, length.out = length(settings$lower))
    if((scale[kpos] == 'original' && !is.finite(x_hi)) ||
       (scale[kpos] == 'log' && (x_lo <= 0 || !is.finite(x_hi))))
    {
      scale[kpos] <- 'transformed'
    }
    settings$sampling_scale <- scale
  }
  return(settings)
}

# Converts x back to K in the starting points saved by optimizer_lhs, so that
# they can be used as initparsopt for ddmodel 2.1
dd_ML_starts_file_x_to_K <- function(file, settings_user, idparsopt, parsfix, idparsfix)
{
  if(!file.exists(file))
  {
    return(invisible(FALSE))
  }
  saved <- readRDS(file)
  numpar <- length(idparsopt)
  x_to_K <- function(m)
  {
    m <- as.matrix(m)
    la <- if(1 %in% idparsopt) m[, which(idparsopt == 1)] else parsfix[idparsfix == 1]
    mu <- if(2 %in% idparsopt) m[, which(idparsopt == 2)] else parsfix[idparsfix == 2]
    return(dd_x_to_K(la = la, mu = mu, x = m[, which(idparsopt == 3)]))
  }
  kcol <- which(idparsopt == 3)
  saved$pars[, kcol] <- x_to_K(saved$pars)
  saved$trpars[, kcol] <- transform_pars(saved$pars[, kcol])
  startcols <- ncol(saved$starts) - numpar + seq_len(numpar)
  saved$starts[, startcols[kcol]] <- x_to_K(saved$starts[, startcols, drop = FALSE])
  saved$samples[, kcol] <- x_to_K(saved$samples[, seq_len(numpar), drop = FALSE])
  lower <- settings_user[['lower']]
  upper <- settings_user[['upper']]
  if(length(lower) != numpar)
  {
    lower <- lower[idparsopt]
    upper <- upper[idparsopt]
  }
  saved$settings$lower <- lower
  saved$settings$upper <- upper
  saved$settings$note <- paste('ddmodel 2.1 was optimized as ddmodel 2.3: the',
    'parameters were sampled with x = log(lambda/mu)/log(K) in place of K, in',
    'the range of x that contains all combinations of lambda, mu and K within',
    'lower and upper; K was computed from x.')
  saveRDS(saved, file = file)
  return(invisible(TRUE))
}
