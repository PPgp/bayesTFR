#########################################################
# MCMC sampling for Phase III
#########################################################

tfr3.mcmc.sampling <- function(mcmc, thin=1, start.iter=2, verbose=FALSE, verbose.iter=10) {
  if (!is.null(mcmc$rng.state)) .Random.seed <- mcmc$rng.state
	meta <- mcmc$meta
  niter <- mcmc$iter
  nr.countries <- meta$nr.countries
  countries.index <- meta$id_phase3
  ardata <- list()
  Ts <- rep(0, nr.countries)
  for(country in 1:nr.countries) {
    data <- get.observed.tfr(countries.index[country], meta$parent, 'tfr_matrix_all')
		ardata[[country]] <- data[get.phase3.ar.start(meta, countries.index[country]):meta$parent$T_end_c[countries.index[country]]]
		Ts[country] <- length(ardata[[country]])
  }
  mcmc$observations <- ardata
  mcmc$length_obs <- Ts
  mcmc$recompute.mu.integral <- TRUE
  mcmc$recompute.rho.integral <- TRUE
  mcenv <- as.environment(mcmc)
    
  # Start MCMC
	############
  for (iter in start.iter:niter) {
    if(verbose.iter > 0 && (iter %% verbose.iter == 0))
      cat('\nIteration:', iter, '--', date())
    unblock.gtk('bDem.TFRmcmc')
		# Metropolis-Hastings for mu
		one.step.mcmc3.sampling(mcenv)
		mcenv$finished.iter <- mcenv$finished.iter + 1
		mcenv$rng.state <- .Random.seed
    if (iter %% thin == 0){
      mcenv$length <- mcenv$length + 1
      flush.buffer <- FALSE
      if (iter + thin > niter) flush.buffer <- TRUE                
      store.mcmc3(mcenv, append=TRUE, flush.buffer=flush.buffer, verbose=verbose)
    }
  }
  .cleanup.mcmc(mcenv)
  resmc <- as.list(mcenv)
  class(resmc) <- class(mcmc)
  return(resmc)
}

one.step.mcmc3.sampling <- function(mcmc)
{
  # One iteration of the Phase III sampler. mcmc is expected to be an environment.
  # It is a partially collapsed Gibbs sampler: given the country AR parameters, the likelihood of mu.c
  # is normal, so that mu.c can be integrated out analytically. The world mean mu, sigma.mu and the
  # country AR parameters are drawn from their conditionals with mu.c integrated out, and mu.c is then
  # drawn from its full conditional (before sigma.eps, the only other parameter conditioned on mu.c).
  # This avoids the strong dependence between mu.c and the persistence of countries where it is close
  # to one (mu.c is then weakly identified), which made the world mean mu mix poorly.
  meta <- mcmc$meta
  gamma.eps.low <- 1/(meta$sigma.eps.prior.range[2])^2
  gamma.eps.up <- if (meta$sigma.eps.prior.range[1] == 0) NA else 1/(meta$sigma.eps.prior.range[1])^2
  stats <- get.phase3.suff.stats.cached(mcmc)

  # Slice sampling for mu and sigma.mu, with mu.c integrated out (or mu fixed, or mu and possibly
  # sigma.mu drawn from given samples). As mu.c is integrated out, sigma.mu is consistent with a mu
  # drawn from a sample without updating the country-specific parameters first.
  mcmc3.update.mu(mcmc, stats)
  if(is.null(meta$sigma.mu.sample)) mcmc3.update.sigma.mu(mcmc, stats)

  # Slice sampling for the world-level AR parameters and their standard deviations:
  # rho for AR(1); for AR(2) either partial autocorrelations alpha1 in [0,1) and alpha2 in [-1,1),
  # or persistence rho in [0,1) and momentum beta in [0,1)
  ar.pars <- get.ar.par.names.phase3(meta)
  ar.pars.low <- get.ar.pars.low.phase3(meta)
  for(i in seq_along(ar.pars)) {
    par <- ar.pars[i]
    sigma.par <- paste0('sigma.', par)
    par.c <- paste0(par, '.c')
    mcmc[[par]] <- slice.sampling(mcmc[[par]], logdensity.mu.rho, 1,
                                  low=meta[[paste0(par, '.prior.range')]][1], up=meta[[paste0(par, '.prior.range')]][2],
                                  par.c=mcmc[[par.c]], sd=mcmc[[sigma.par]],
                                  c.low=ar.pars.low[i], c.up=1)
    mcmc[[sigma.par]] <- slice.sampling(mcmc[[sigma.par]], logdensity.sigma.mu.rho, 1,
                                        low=meta[[paste0(sigma.par, '.prior.range')]][1], up=meta[[paste0(sigma.par, '.prior.range')]][2],
                                        par.c=mcmc[[par.c]], mean=mcmc[[par]],
                                        c.low=ar.pars.low[i], c.up=1)
  }

  # Joint move of mu and the world AR parameters, with the country AR parameters moving along
  # (non-centered parametrization), with mu.c integrated out
  mcmc3.update.world.noncentered(mcmc, stats)

  # country-specific parameters: AR parameters with mu.c integrated out, then mu.c
  res <- mcmc3.update.cs.pars(mcmc, stats)

  # Gibbs for sigma.eps
  mcmc$sigma.eps <- 1/sqrt(rgamma.trunc((res$STn-1)/2, res$S.eps/2, low=gamma.eps.low, high=gamma.eps.up))
}

get.ar.pars.low.phase3 <- function(meta)
  # Lower bounds of the AR parameters (as given by get.ar.par.names.phase3); the upper bounds are 1
  return(if(is.ar2.phase3(meta) && !is.momentum.phase3(meta)) c(0, -1) else rep(0, length(get.ar.par.names.phase3(meta))))

get.phase3.ar.regressors <- function(f, meta) {
  # For the Phase III data f of a country, matrix with one row per modeled transition and columns
  # f_t and the regressors x_t of the AR residual r_t = f_t - b'x_t, which satisfies r_t = k mu.c + eps_t:
  # f_{t-1} for AR(1); f_{t-1}, f_{t-2} for AR(2); f_{t-1} and the velocity v_t for the momentum model.
  n <- length(f)
  if(is.momentum.phase3(meta)) {
    L <- get.momentum.lag.phase3(meta)
    return(cbind(f[(L+2):n], f[(L+1):(n-1)],
                 get.momentum.velocity.phase3(f[1:(n-1)], L, get.momentum.weights.phase3(meta))))
  }
  if(is.ar2.phase3(meta)) return(cbind(f[3:n], f[2:(n-1)], f[1:(n-2)]))
  return(cbind(f[2:n], f[1:(n-1)]))
}

get.phase3.suff.stats <- function(mcmc, countries = seq_len(mcmc$meta$nr.countries)) {
  # Sufficient statistics of the Phase III data of each country for the AR residuals:
  # number of transitions n, sums m (country x column) and cross-products Q (country x column x column)
  # of the columns of get.phase3.ar.regressors. countries are positions in meta$id_phase3.
  meta <- mcmc$meta
  C <- length(countries)
  regs <- lapply(mcmc$observations[countries], get.phase3.ar.regressors, meta = meta)
  q <- ncol(regs[[1]])
  m <- matrix(0, C, q)
  Q <- array(0, c(C, q, q))
  for(country in seq_len(C)) {
    m[country,] <- colSums(regs[[country]])
    Q[country,,] <- crossprod(regs[[country]])
  }
  return(list(n = sapply(regs, nrow), m = m, Q = Q))
}

get.phase3.suff.stats.cached <- function(mcmc) {
  # get.phase3.suff.stats for all countries. If mcmc is an environment, the statistics are cached
  # in mcmc$phase3.suff.stats (removed in .cleanup.mcmc) and recomputed only if the observations 
  # changed (e.g. with uncertainty).
  if (!is.environment(mcmc)) return(get.phase3.suff.stats(mcmc))
  cache <- mcmc$phase3.suff.stats
  if (!is.null(cache) && identical(cache$observations, mcmc$observations)) return(cache$stats)
  stats <- get.phase3.suff.stats(mcmc)
  mcmc$phase3.suff.stats <- list(observations = mcmc$observations, stats = stats)
  return(stats)
}

get.phase3.ar.pars.cs <- function(mcmc, countries = seq_len(mcmc$meta$nr.countries))
  # Matrix of the country AR parameters (country x parameter, as given by get.ar.par.names.phase3)
  return(do.call(cbind, lapply(paste0(get.ar.par.names.phase3(mcmc$meta), '.c'),
                               function(par) mcmc[[par]][countries])))

get.phase3.resid.sums <- function(pars, stats, meta) {
  # For country AR parameters pars (country x parameter), the coefficient k of mu.c in the AR residual
  # r_t = k mu.c + eps_t, i.e. one minus the sum of the AR coefficients (one minus the persistence),
  # and the sums of r_t and r_t^2 over the transitions of each country.
  if(is.momentum.phase3(meta)) {
    b <- pars
    k <- 1 - pars[,1]
  } else {
    b <- get.ar.coefs.phase3(pars, meta)
    k <- 1 - rowSums(b)
  }
  b <- cbind(1, -b)
  Srr <- 0
  for(i in 1:ncol(b)) for(j in 1:ncol(b)) Srr <- Srr + b[,i] * b[,j] * stats$Q[,i,j]
  return(list(k = k, Sr = rowSums(b * stats$m), Srr = Srr))
}

get.phase3.mu.c.posterior <- function(mu, sigma.mu, sigma.eps, n, sums) {
  # For each country, the likelihood of mu.c is prod_t N(r_t; k mu.c, sigma.eps^2), and its prior N(mu, sigma.mu^2)
  # truncated at 0. Returns the precision P and the mean M of the conditional normal of mu.c (before truncation)
  # and the log of the integral of likelihood times prior over mu.c >= 0, up to terms that depend
  # neither on mu, sigma.mu nor the AR parameters.
  se2 <- sigma.eps^2
  s2 <- sigma.mu^2
  P <- n * sums$k^2/se2 + 1/s2
  B <- sums$k * sums$Sr/se2 + mu/s2
  M <- B/P
  logint <- B*M/2 - sums$Srr/(2*se2) - mu^2/(2*s2) - 0.5*log(P) - log(sigma.mu) +
                pnorm(M*sqrt(P), log.p=TRUE) - pnorm(mu/sigma.mu, log.p=TRUE)
  return(list(P = P, M = M, logint = logint))
}

mcmc3.update.mu <- function(mcmc, stats = get.phase3.suff.stats(mcmc)) {
  # Slice sampling for the world mean mu with mu.c integrated out.
  # The prior of mu is uniform on mu.prior.range, or, if mu.prior.mean and mu.prior.sd are given,
  # normal truncated to mu.prior.range. If mu.fixed is given, mu is not updated (if it has one value per chain,
  # the value of this chain is used). If mu.sample is given, mu is drawn from it (a "cut" of the feedback
  # from this model to mu), together with the paired value of sigma.mu if sigma.mu.sample is given.
  meta <- mcmc$meta
  if(!is.null(meta$mu.fixed)) {
    mcmc[['mu']] <- meta$mu.fixed[if(length(meta$mu.fixed) > 1) as.integer(mcmc$id) else 1]
    return(invisible())
  }
  if(!is.null(meta$mu.sample)) {
    i <- sample.int(length(meta$mu.sample), 1)
    mcmc[['mu']] <- meta$mu.sample[i]
    if(!is.null(meta$sigma.mu.sample)) mcmc[['sigma.mu']] <- meta$sigma.mu.sample[i]
    return(invisible())
  }
  sums <- get.phase3.resid.sums(get.phase3.ar.pars.cs(mcmc), stats, meta)
  logdensity <- function(mu, low, up)
    sum(get.phase3.mu.c.posterior(mu, mcmc$sigma.mu, mcmc$sigma.eps, stats$n, sums)$logint) +
        (if(is.null(meta$mu.prior.sd)) 0 else dnorm(mu, meta$mu.prior.mean, meta$mu.prior.sd, log=TRUE))
  mcmc[['mu']] <- slice.sampling(mcmc[['mu']], logdensity, 0.5,
                                 low=meta$mu.prior.range[1], up=meta$mu.prior.range[2])
}

mcmc3.update.sigma.mu <- function(mcmc, stats = get.phase3.suff.stats(mcmc)) {
  # Slice sampling for sigma.mu (uniform prior on sigma.mu.prior.range) with mu.c integrated out
  meta <- mcmc$meta
  sums <- get.phase3.resid.sums(get.phase3.ar.pars.cs(mcmc), stats, meta)
  logdensity <- function(sigma, low, up)
    sum(get.phase3.mu.c.posterior(mcmc$mu, sigma, mcmc$sigma.eps, stats$n, sums)$logint)
  mcmc[['sigma.mu']] <- slice.sampling(mcmc[['sigma.mu']], logdensity, 0.1,
                                       low=meta$sigma.mu.prior.range[1], up=meta$sigma.mu.prior.range[2])
}

mcmc3.update.world.noncentered <- function(mcmc, stats = get.phase3.suff.stats(mcmc), scale.mu = 0.25, width = 1) {
  # Joint update of mu and of the world AR parameters and their standard deviations, in which the country
  # AR parameters keep their quantiles u_c in their truncated normal priors, i.e. they move with the world
  # parameters (non-centered parametrization), and mu.c is integrated out. Without such a move, mu mixes poorly:
  # the closer the persistence to one, the less mu is identified, and the country persistences can move
  # only one at a time. As the u_c are uniform a priori, the target is the prior of the world parameters times
  # the likelihood (with mu.c integrated out) at the country AR parameters implied by them.
  # The world AR parameters and standard deviations are transformed by logit from their prior ranges to the
  # real line, mu is scaled by scale.mu, and the update is a slice sampling along a random direction.
  meta <- mcmc$meta
  ar.pars <- get.ar.par.names.phase3(meta)
  ar.pars.low <- get.ar.pars.low.phase3(meta)
  c.low <- ifelse(ar.pars.low < 0, -0.999999, 0) # support of the country AR parameters in the sampler
  c.up <- 0.999999
  w.names <- c(ar.pars, paste0('sigma.', ar.pars))
  ranges <- lapply(w.names, function(par) meta[[paste0(par, '.prior.range')]])
  i.mean <- seq_along(ar.pars)
  i.sd <- length(ar.pars) + seq_along(ar.pars)
  pars <- get.phase3.ar.pars.cs(mcmc)
  w0 <- sapply(w.names, function(par) mcmc[[par]])
  # quantiles of the country AR parameters in their priors, on the log scale (see pnorm.trunc)
  u <- lapply(seq_along(ar.pars), function(i)
    pnorm.trunc(pars[,i], w0[i.mean[i]], w0[i.sd[i]], ar.pars.low[i], 1))
  to.real <- function(x, r) qlogis((x - r[1])/(r[2] - r[1]))
  from.real <- function(y, r) r[1] + (r[2] - r[1]) * plogis(y)
  update.mu <- is.null(meta$mu.fixed) && is.null(meta$mu.sample) # a mu fixed or drawn from a sample is not moved
  get.state <- function(y) {
    # mu, world parameters and country AR parameters given the coordinates y
    mu <- if(update.mu) y[1]*scale.mu else mcmc$mu
    w <- mapply(from.real, y[(update.mu + 1):length(y)], ranges)
    p <- pars
    for(i in seq_along(ar.pars)) p[,i] <- qnorm.trunc(u[[i]], w[i.mean[i]], w[i.sd[i]], ar.pars.low[i], 1)
    return(list(mu = mu, w = w, pars = p))
  }
  logdensity <- function(y) {
    s <- get.state(y)
    if(update.mu && (s$mu < meta$mu.prior.range[1] || s$mu > meta$mu.prior.range[2])) return(-Inf)
    for(i in seq_along(ar.pars))
      if(any(is.na(s$pars[,i]) | s$pars[,i] < c.low[i] | s$pars[,i] > c.up)) return(-Inf)
    yw <- y[(update.mu + 1):length(y)]
    sums <- get.phase3.resid.sums(s$pars, stats, meta)
    return(sum(get.phase3.mu.c.posterior(s$mu, mcmc$sigma.mu, mcmc$sigma.eps, stats$n, sums)$logint) +
             sum(plogis(yw, log.p=TRUE) + plogis(-yw, log.p=TRUE)) + # Jacobian of the logit transformation
             (if(!update.mu || is.null(meta$mu.prior.sd)) 0 else dnorm(s$mu, meta$mu.prior.mean, meta$mu.prior.sd, log=TRUE)))
  }
  y0 <- c(if(update.mu) mcmc$mu/scale.mu, mapply(to.real, w0, ranges))
  # Safety net: with a non-finite density at the current state, the slice would be unbounded and the
  # move could send country parameters to non-finite values; it is then skipped. (This should not
  # happen, as the current state is recovered from y0 by pnorm.trunc and qnorm.trunc.)
  ld0 <- logdensity(y0)
  if(!is.finite(ld0)) return(invisible())
  direction <- rnorm(length(y0))
  direction <- direction/sqrt(sum(direction^2))
  step <- slice.sampling(0, function(x, low, up) logdensity(y0 + x*direction), width, low=-Inf, up=Inf,
                         gx0=ld0)
  s <- get.state(y0 + step*direction)
  mcmc$mu <- s$mu
  for(j in seq_along(w.names)) mcmc[[w.names[j]]] <- s$w[j]
  for(i in seq_along(ar.pars)) mcmc[[paste0(ar.pars[i], '.c')]][seq_len(meta$nr.countries)] <- s$pars[,i]
}

mcmc3.update.cs.pars <- function(mcmc, stats = get.phase3.suff.stats(mcmc, countries), 
                                 countries = seq_len(mcmc$meta$nr.countries)) {
  # Update of the country-specific Phase III parameters, i.e. the AR parameters
  # (rho.c for AR(1); alpha1.c, alpha2.c for AR(2); rho.c, beta.c for the momentum model) and mu.c.
  # Each AR parameter is drawn by slice sampling (independently across countries) from its conditional
  # with mu.c integrated out, then mu.c from its full conditional. mcmc is expected to be an environment.
  # Returns the sum of squared residuals and their count, needed for updating sigma.eps.
  # Only the countries given as positions in meta$id_phase3 are updated.
  meta <- mcmc$meta
  ar.pars <- get.ar.par.names.phase3(meta)
  ar.pars.low <- get.ar.pars.low.phase3(meta)
  pars <- get.phase3.ar.pars.cs(mcmc, countries)
  for(i in seq_along(ar.pars)) {
    mean <- mcmc[[ar.pars[i]]]
    sd <- mcmc[[paste0('sigma.', ar.pars[i])]]
    logdensity <- function(x) {
      pars[,i] <- x
      sums <- get.phase3.resid.sums(pars, stats, meta)
      # the normalizing constant of the truncated normal prior does not depend on x
      return(get.phase3.mu.c.posterior(mcmc$mu, mcmc$sigma.mu, mcmc$sigma.eps, stats$n, sums)$logint +
                 dnorm(x, mean, sd, log=TRUE))
    }
    pars[,i] <- slice.sampling.vector(pars[,i], logdensity,
                                      low=if(ar.pars.low[i] < 0) -0.999999 else 0, up=0.999999)
    mcmc[[paste0(ar.pars[i], '.c')]][countries] <- pars[,i]
  }
  sums <- get.phase3.resid.sums(pars, stats, meta)
  post <- get.phase3.mu.c.posterior(mcmc$mu, mcmc$sigma.mu, mcmc$sigma.eps, stats$n, sums)
  mu.c <- rnorm.trunc.vector(mean=post$M, sd=1/sqrt(post$P), low=0)
  mcmc$mu.c[countries] <- mu.c
  return(list(S.eps = sum(sums$Srr - 2*sums$k*mu.c*sums$Sr + stats$n*(sums$k*mu.c)^2),
              STn = sum(stats$n)))
}

mu.option.names.phase3 <- function()
  # names of the meta items that determine how the Phase III world mean mu is treated
  return(c('mu.prior.mean', 'mu.prior.sd', 'mu.fixed', 'mu.sample', 'sigma.mu.sample'))

slice.sampling.vector <- function(x0, fun, low, up, maxit=200) {
  # Slice sampling of independent variables x0 with the log densities given element-wise by the
  # vectorized function fun, on the bounded interval [low, up]. The interval is shrunk
  # from [low, up] on each rejection (Neal 2003, Ann. Statist.), so no stepping out is needed.
  n <- length(x0)
  if(any(!is.finite(x0)))
    stop('Non-finite starting value(s) in slice sampling at position(s) ', paste(which(!is.finite(x0)), collapse=', '))
  z <- fun(x0) - rexp(n)
  L <- rep(low, length.out=n)
  R <- rep(up, length.out=n)
  x <- x0
  todo <- rep(TRUE, n)
  for(i in seq_len(maxit)) {
    x[todo] <- runif(sum(todo), L[todo], R[todo])
    fx <- fun(x)
    accept <- fx >= z
    todo <- todo & !(accept %in% TRUE) # NA (e.g. a NaN density) is a rejection
    if(!any(todo)) return(x)
    left <- todo & x < x0
    L[left] <- x[left]
    right <- todo & x >= x0
    R[right] <- x[right]
  }
  stop('Problem in slice sampling')
}

logdensity.mu.rho <- function(par, low, up, par.c, sd, c.low, c.up) {
	return(log(max(dunif(par, low, up), .Machine$double.xmin)) + sum(log(pmax(dnorm.trunc(par.c, par, sd, c.low, c.up),
				.Machine$double.xmin))))
}

logdensity.sigma.mu.rho <- function(par, low, up, par.c, mean, c.low, c.up) {
	return(log(max(dunif(par, low, up), .Machine$double.xmin)) + sum(log(pmax(dnorm.trunc(par.c, mean, par, c.low, c.up),
				.Machine$double.xmin))))
}



.runif.log.interval <- function(logp.low, logp.high) {
  # Log of a uniform draw from [exp(logp.low), exp(logp.high)], computed on the log scale
  # so that intervals far in a tail keep their precision.
  u <- runif(length(logp.high))
  return(logp.high + log(u + (1-u)*exp(logp.low - logp.high)))
}

rnorm.trunc <- function(mean, sd, low, high=NA, maxit=10){
  # Exact draw from the normal distribution truncated to [low, high] (high=NA means no upper bound).
  # Up to maxit rejection trials are made (fast if the interval is likely); if all of them fall outside,
  # the draw is made by inversion of the CDF, which keeps the result exact. Intervals in the upper tail
  # are reflected to the lower tail, where the log CDF is accurate.
  # Previously, the draw was replaced by a bound whenever maxit trials were reached,
  # even if the last trial was inside [low, high].
  if(is.na(high)) high <- Inf
  for(i in seq_len(maxit)) {
    x <- rnorm(1, mean=mean, sd=sd)
    if(x >= low && x <= high) return(x)
  }
  a <- (low - mean)/sd
  b <- (high - mean)/sd
  flip <- a > 0
  lo <- ifelse(flip, -b, a)
  hi <- ifelse(flip, -a, b)
  z <- qnorm(.runif.log.interval(pnorm(lo, log.p=TRUE), pnorm(hi, log.p=TRUE)), log.p=TRUE)
  x <- mean + sd*ifelse(flip, -z, z)
  return(pmin(pmax(x, low), high)) # guard against roundoff
}

rnorm.trunc.vector <- function(mean, sd, low, high=Inf, maxit=10) {
  # Vectorized version of rnorm.trunc: independent exact draws from the normal distributions with 
  # the given means and sds truncated to [low, high] (arguments are recycled). As in rnorm.trunc, 
  # up to maxit rejection trials are made for each element, then the draw is made by inversion of the CDF.
  n <- max(length(mean), length(sd), length(low), length(high))
  mean <- rep(mean, length.out=n)
  sd <- rep(sd, length.out=n)
  low <- rep(low, length.out=n)
  high <- rep(high, length.out=n)
  high[is.na(high)] <- Inf
  x <- numeric(n)
  todo <- seq_len(n)
  for(i in seq_len(maxit)) {
    if(length(todo) == 0) return(x)
    y <- rnorm(length(todo), mean=mean[todo], sd=sd[todo])
    ok <- (y >= low[todo] & y <= high[todo]) %in% TRUE
    x[todo[ok]] <- y[ok]
    todo <- todo[!ok]
  }
  if(length(todo) == 0) return(x)
  m <- mean[todo]
  s <- sd[todo]
  a <- (low[todo] - m)/s
  b <- (high[todo] - m)/s
  flip <- a > 0 # intervals in the upper tail are reflected to the lower tail
  lo <- ifelse(flip, -b, a)
  hi <- ifelse(flip, -a, b)
  z <- qnorm(.runif.log.interval(pnorm(lo, log.p=TRUE), pnorm(hi, log.p=TRUE)), log.p=TRUE)
  x[todo] <- pmin(pmax(m + s*ifelse(flip, -z, z), low[todo]), high[todo]) # guard against roundoff
  return(x)
}

.log.pnorm.diff <- function(lo, hi) {
  # log(pnorm(hi) - pnorm(lo)) for lo <= hi (vectorized), accurate in both tails:
  # differences of lower-tail probabilities left of 0, of upper-tail probabilities right of 0.
  lo <- pmin(lo, hi)
  res <- numeric(max(length(lo), length(hi)))
  lo <- rep(lo, length.out=length(res))
  hi <- rep(hi, length.out=length(res))
  left <- hi <= 0
  right <- !left & lo >= 0
  mid <- !left & !right
  if(any(left)) {
    lp.hi <- pnorm(hi[left], log.p=TRUE)
    res[left] <- lp.hi + log1p(-exp(pnorm(lo[left], log.p=TRUE) - lp.hi))
  }
  if(any(right)) {
    lq.lo <- pnorm(lo[right], lower.tail=FALSE, log.p=TRUE)
    res[right] <- lq.lo + log1p(-exp(pnorm(hi[right], lower.tail=FALSE, log.p=TRUE) - lq.lo))
  }
  if(any(mid))
    res[mid] <- log1p(-pnorm(lo[mid]) - pnorm(hi[mid], lower.tail=FALSE))
  return(res)
}

.log.pnorm.diff1 <- function(lo, hi) {
  # .log.pnorm.diff for scalars, without the overhead of the vectorized version
  if(hi <= 0) {
    lp.hi <- pnorm(hi, log.p=TRUE)
    return(lp.hi + log1p(-exp(pnorm(lo, log.p=TRUE) - lp.hi)))
  }
  if(lo >= 0) {
    lq.lo <- pnorm(lo, lower.tail=FALSE, log.p=TRUE)
    return(lq.lo + log1p(-exp(pnorm(hi, lower.tail=FALSE, log.p=TRUE) - lq.lo)))
  }
  return(log1p(-pnorm(lo) - pnorm(hi, lower.tail=FALSE)))
}

pnorm.trunc <- function(x, mean, sd, low, high) {
  # CDF u of the normal distribution truncated to [low, high], on the log scale and in the tail
  # where it is accurate: a list with 'lower' (TRUE if u <= 1/2) and 'logp', log(u) if lower,
  # log(1-u) otherwise. Unlike u itself, it does not underflow when x is far in a tail, e.g. a
  # country AR parameter many sds away from the world mean, so that qnorm.trunc recovers x.
  # (Previously u was 0 or 1 there, and its quantile -Inf or Inf.)
  a <- (low - mean)/sd
  b <- (high - mean)/sd
  z <- pmin(pmax((x - mean)/sd, a), b)
  logZ <- .log.pnorm.diff1(a, b)
  lu <- .log.pnorm.diff(a, z) - logZ
  l1u <- .log.pnorm.diff(z, b) - logZ
  lower <- lu <= l1u
  # (bounded below so that it stays finite at the bounds of the interval; the quantile is then the bound)
  return(list(lower = lower, logp = pmax(ifelse(lower, lu, l1u), -.Machine$double.xmax)))
}

qnorm.trunc <- function(p, mean, sd, low, high) {
  # Quantile function of the normal distribution truncated to [low, high], inverse of pnorm.trunc
  # (p is its result). As mean is inside [low, high] (as for the Phase III priors), the quantile
  # is in the tail where its probability is accurate. Written for speed, as it is evaluated for
  # all countries at each step of the slice sampling in mcmc3.update.world.noncentered.
  a <- (low - mean)/sd
  b <- (high - mean)/sd
  logZ <- .log.pnorm.diff1(a, b)
  lower <- p$lower
  z <- numeric(length(lower))
  # log(exp(l1) + exp(l2)) for scalar l1 and vector l2 (finite, see pnorm.trunc)
  lse <- function(l1, l2) {
    d <- l2 - l1
    return(l1 + (d + abs(d))/2 + log1p(exp(-abs(d))))
  }
  if(any(lower)) # pnorm(z) = pnorm(a) + u Z
    z[lower] <- qnorm(lse(pnorm(a, log.p=TRUE), p$logp[lower] + logZ), log.p=TRUE)
  if(!all(lower)) # 1 - pnorm(z) = 1 - pnorm(b) + (1 - u) Z
    z[!lower] <- qnorm(lse(pnorm(b, lower.tail=FALSE, log.p=TRUE), p$logp[!lower] + logZ),
                       lower.tail=FALSE, log.p=TRUE)
  x <- mean + sd*z
  x[x < low] <- low # guard against roundoff
  x[x > high] <- high
  return(x)
}

dnorm.trunc<-function(x,mean,sd,low,high){
  out<-dnorm(x,mean=mean,sd=sd)/(pnorm(high,mean=mean,sd=sd)-pnorm(low,mean=mean,sd=sd))
  out[x<low]<-0
  out[x>high]<-0
  return(out)
}

rgamma.trunc <- function(shape, rate, low, high=NA, maxit=10){
  # Exact draw from the gamma distribution truncated to [low, high] (high=NA means no upper bound).
  # As in rnorm.trunc, up to maxit rejection trials, then inversion of the CDF.
  # Intervals above the median are handled with the upper tail probabilities.
  if(is.na(high)) high <- Inf
  for(i in seq_len(maxit)) {
    x <- rgamma(1, shape=shape, rate=rate)
    if(x >= low && x <= high) return(x)
  }
  upper <- low > qgamma(0.5, shape=shape, rate=rate)
  x <- if(upper)
    qgamma(.runif.log.interval(pgamma(high, shape=shape, rate=rate, lower.tail=FALSE, log.p=TRUE),
                               pgamma(low, shape=shape, rate=rate, lower.tail=FALSE, log.p=TRUE)),
           shape=shape, rate=rate, lower.tail=FALSE, log.p=TRUE)
  else qgamma(.runif.log.interval(pgamma(low, shape=shape, rate=rate, log.p=TRUE),
                                  pgamma(high, shape=shape, rate=rate, log.p=TRUE)),
              shape=shape, rate=rate, log.p=TRUE)
  return(min(max(x, low), high)) # guard against roundoff
}

slice.sampling <- function(x0, fun, width,  ..., low, up, maxit=50, gx0=NULL) {
	# Slightly modified version of
	# http://www.cs.toronto.edu/~radford/ftp/slice-R-prog (Radford M. Neal, 17 March 2008)
	# gx0 is fun(x0) if already known.
	if(is.null(gx0)) gx0 <- fun(x0, ..., low=low, up=up)
	z <- gx0 - rexp(1) # slice S={x: z < gx0}
	L <- x0 - runif(1, 0, width)
	R <- L + width # should guarantee that x0 is in [L,R], even with roundoff
	#print(c(L,R,z))
	# Expand the interval until its ends are outside the slice, or until
	# the limit on steps is reached.
	J <- floor(runif(1,0,maxit))
    K <- (maxit-1) - J
    while (J>0 && L > low && fun(L,  ..., low=low, up=up)>z) {
      L <- L - width
      J <- J - 1
    }
    while (K>0 && R < up && fun(R,  ..., low=low, up=up)>z) {
      R <- R + width
      K <- K - 1
    }
    #print(c(maxit - K - J, z, L, R))
	# Shrink interval to lower and upper bounds.
	if (L<low) L <- low
  	if (R>up) R <- up
 	#if(debug) print(c('Slice sampling begin:', L, R, z, x0))
	# Sample from the interval, shrinking it on each rejection.
	i<-1
	while(i<=maxit) {
		x1 <- runif(1,L,R)
		if(z <= fun(x1,  ..., low=low, up=up)) {
			#if(debug) print(c('Slice sampling end:', L, R, x1))
			return(x1)
		}
		if (x1 < x0) L <- x1
		else R <- x1
		i <- i+1
	}
	stop('Problem in slice sampling')
}
