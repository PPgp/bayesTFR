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
		ardata[[country]] <- data[meta$parent$lambda_c[countries.index[country]]:meta$parent$T_end_c[countries.index[country]]]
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
  meta <- mcmc$meta
  nr.countries <- meta$nr.countries
  gamma.mu.low <- 1/(meta$sigma.mu.prior.range[2])^2
  gamma.mu.up <- if (meta$sigma.mu.prior.range[1] == 0) NA else 1/(meta$sigma.mu.prior.range[1])^2
  gamma.eps.low <- 1/(meta$sigma.eps.prior.range[2])^2
  gamma.eps.up <- if (meta$sigma.eps.prior.range[1] == 0) NA else 1/(meta$sigma.eps.prior.range[1])^2

  #### Start MCMC

  # Metropolis-Hastings for mu (or mu fixed, or mu and possibly sigma.mu drawn from given samples)
  mcmc3.update.mu(mcmc)
  
  # If mu is drawn from a sample, it can be far from its previous value. The country-specific parameters 
  # are then updated first, so that sigma.mu is updated with mu.c that correspond to the new mu.
  cs.first <- !is.null(meta$mu.sample)
  if(cs.first) res <- mcmc3.update.cs.pars(mcmc)

  # Metropolis-Hastings for sigma_mu=1/sqrt(lambda_mu)
  if(is.null(meta$sigma.mu.sample)) {
    S <- sum((mcmc[['mu.c']]-mcmc[['mu']])^2)
    mu.integral.to.mC <- mu.rho.integral(mcmc[['mu']], mcmc[['sigma.mu']], low=0)^(-nr.countries)
    prop.lambda.mu <- rgamma.trunc((nr.countries-1)/2, S/2, low=gamma.mu.low, high=gamma.mu.up)
    accept.prob <- min(((mu.rho.integral(mcmc[['mu']], 1/prop.lambda.mu, low=0))^(-nr.countries))/mu.integral.to.mC, 1)
    if (runif(1) < accept.prob) {
      mcmc[['sigma.mu']] <- 1/sqrt(prop.lambda.mu)
    }
  }

  # Slice sampling for the world-level AR parameters and their standard deviations:
  # rho for AR(1); for AR(2) either partial autocorrelations alpha1 in [0,1) and alpha2 in [-1,1),
  # or persistence rho in [0,1) and momentum beta in [0,1)
  ar.pars <- get.ar.par.names.phase3(meta)
  ar.pars.low <- if(is.ar2.phase3(meta) && !is.momentum.phase3(meta)) c(0, -1) else rep(0, length(ar.pars))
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

  # country-specific parameters - Gibbs sampler
  if(!cs.first) res <- mcmc3.update.cs.pars(mcmc)

  # Gibbs for sigma.eps
  mcmc$sigma.eps <- 1/sqrt(rgamma.trunc((res$STn-1)/2, res$S.eps/2, low=gamma.eps.low, high=gamma.eps.up))
}

mcmc3.update.mu <- function(mcmc) {
  # Metropolis-Hastings for the world mean mu. The proposal is the full conditional ignoring 
  # the truncation of mu.c at 0, which is corrected for in the acceptance probability.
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
  nr.countries <- meta$nr.countries
  mu.integral.to.mC <- (mu.rho.integral(mcmc[['mu']], mcmc[['sigma.mu']], low=0))^(-nr.countries)
  if(is.null(meta$mu.prior.sd)) {
    prop.mu <- proposal.mu.rho(mcmc[['mu.c']], mcmc[['sigma.mu']], nr.countries,
                               meta[['mu.prior.range']][1], meta[['mu.prior.range']][2])
  } else {
    prec <- nr.countries/mcmc[['sigma.mu']]^2 + 1/meta$mu.prior.sd^2
    prop.mu <- rnorm.trunc(mean=(sum(mcmc[['mu.c']])/mcmc[['sigma.mu']]^2 + meta$mu.prior.mean/meta$mu.prior.sd^2)/prec, 
                           sd=1/sqrt(prec), low=meta[['mu.prior.range']][1], high=meta[['mu.prior.range']][2])
  }
  accept.prob <- min(((mu.rho.integral(prop.mu, mcmc[['sigma.mu']], low=0))^(-nr.countries))/mu.integral.to.mC, 1)
  if (runif(1) < accept.prob) mcmc[['mu']] <- prop.mu
}

mcmc3.update.cs.pars <- function(mcmc) {
  # Gibbs sampler for the country-specific Phase III parameters, i.e. mu.c and rho.c for AR(1),
  # or mu.c, alpha1.c, alpha2.c for AR(2). mcmc is expected to be an environment.
  # Returns the sum of squared residuals and their count, needed for updating sigma.eps.
  ardata <- mcmc$observations
  Ts <- mcmc$length_obs
  sigma.eps.sq <- mcmc$sigma.eps^2
  sigma.mu.sq <- mcmc$sigma.mu^2
  sigma.mu.sq.inv <- 1/sigma.mu.sq
  mu.over.sigma.sq <- mcmc$mu/sigma.mu.sq
  S.eps <- STn <- 0

  if(is.momentum.phase3(mcmc$meta)) return(mcmc3.update.cs.pars.momentum(mcmc))
  if(!is.ar2.phase3(mcmc$meta)) {
    sigma.rho.sq <- mcmc$sigma.rho^2
    sigma.rho.sq.inv <- 1/sigma.rho.sq
    rho.over.sigma.sq <- mcmc$rho/sigma.rho.sq
    one.minus.rho <- 1-mcmc$rho.c
    one.minus.rho.sq <- one.minus.rho^2
    W <- one.minus.rho.sq/sigma.eps.sq
    for(country in seq_len(mcmc$meta$nr.countries)) {
      f.ct <- ardata[[country]][2:Ts[country]]
      f.ctm1 <- ardata[[country]][1:(Ts[country]-1)]
      # mu.c
      s <- sum((f.ct - mcmc$rho.c[country]*f.ctm1)/one.minus.rho[country])
      nomin <- W[country] * s + mu.over.sigma.sq
      denom <- (Ts[country]-1) * W[country] + sigma.mu.sq.inv
      mcmc$mu.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0)

      # rho.c
      d1 <- f.ctm1 - mcmc$mu.c[country]
      a <- sum(d1^2)/sigma.eps.sq
      b <- sum(d1*(f.ct - mcmc$mu.c[country]))/sigma.eps.sq
      nomin <- b + rho.over.sigma.sq
      denom <- a + sigma.rho.sq.inv
      mcmc$rho.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0, #high=1-10*.Machine$double.xmin
                                         high=0.999999)
      S.eps <- S.eps + sum((f.ct - mcmc$mu.c[country] - mcmc$rho.c[country]*d1)^2)
      STn <- STn + Ts[country]-1
    }
    return(list(S.eps=S.eps, STn=STn))
  }
  # AR(2): f_t - mu = rho1 (f_{t-1} - mu) + rho2 (f_{t-2} - mu) + eps_t,
  # with rho1 = alpha1 (1 - alpha2), rho2 = alpha2; conditioned on the first two observations
  sigma.alpha1.sq <- mcmc$sigma.alpha1^2
  sigma.alpha1.sq.inv <- 1/sigma.alpha1.sq
  alpha1.over.sigma.sq <- mcmc$alpha1/sigma.alpha1.sq
  sigma.alpha2.sq <- mcmc$sigma.alpha2^2
  sigma.alpha2.sq.inv <- 1/sigma.alpha2.sq
  alpha2.over.sigma.sq <- mcmc$alpha2/sigma.alpha2.sq
  for(country in seq_len(mcmc$meta$nr.countries)) {
    f.ct <- ardata[[country]][3:Ts[country]]
    f.ctm1 <- ardata[[country]][2:(Ts[country]-1)]
    f.ctm2 <- ardata[[country]][1:(Ts[country]-2)]
    alpha1 <- mcmc$alpha1.c[country]
    alpha2 <- mcmc$alpha2.c[country]
    rho1 <- alpha1 * (1 - alpha2)
    # mu.c: f_t - rho1 f_{t-1} - rho2 f_{t-2} = (1 - rho1 - rho2) mu + eps_t
    one.minus.rho <- 1 - rho1 - alpha2
    nomin <- one.minus.rho * sum(f.ct - rho1*f.ctm1 - alpha2*f.ctm2)/sigma.eps.sq + mu.over.sigma.sq
    denom <- (Ts[country]-2) * one.minus.rho^2/sigma.eps.sq + sigma.mu.sq.inv
    mcmc$mu.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0)

    d0 <- f.ct - mcmc$mu.c[country]
    d1 <- f.ctm1 - mcmc$mu.c[country]
    d2 <- f.ctm2 - mcmc$mu.c[country]
    # alpha1.c: d0 - alpha2 d2 = alpha1 (1 - alpha2) d1 + eps
    u <- (1 - alpha2) * d1
    nomin <- sum(u * (d0 - alpha2*d2))/sigma.eps.sq + alpha1.over.sigma.sq
    denom <- sum(u^2)/sigma.eps.sq + sigma.alpha1.sq.inv
    alpha1 <- mcmc$alpha1.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0, high=0.999999)

    # alpha2.c: d0 - alpha1 d1 = alpha2 (d2 - alpha1 d1) + eps
    v <- d2 - alpha1 * d1
    nomin <- sum(v * (d0 - alpha1*d1))/sigma.eps.sq + alpha2.over.sigma.sq
    denom <- sum(v^2)/sigma.eps.sq + sigma.alpha2.sq.inv
    alpha2 <- mcmc$alpha2.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=-0.999999, high=0.999999)

    S.eps <- S.eps + sum((d0 - alpha1*(1 - alpha2)*d1 - alpha2*d2)^2)
    STn <- STn + Ts[country]-2
  }
  return(list(S.eps=S.eps, STn=STn))
}

mcmc3.update.cs.pars.momentum <- function(mcmc) {
  # Gibbs sampler for the country-specific Phase III parameters mu.c, rho.c, beta.c of the AR(L+1) 
  # process parametrized by persistence rho and momentum beta:
  # f_t - mu = rho (f_{t-1} - mu) + beta (f_{t-1} - f_{t-1-L})/L + eps_t
  # (or with a weighted velocity if momentum.weights is given), 
  # conditioned on the first L+1 observations (L is the momentum lag).
  # As the AR coefficients sum to rho, the information about mu.c is the same as in AR(1).
  ardata <- mcmc$observations
  Ts <- mcmc$length_obs
  sigma.eps.sq <- mcmc$sigma.eps^2
  sigma.mu.sq.inv <- 1/mcmc$sigma.mu^2
  mu.over.sigma.sq <- mcmc$mu*sigma.mu.sq.inv
  sigma.rho.sq.inv <- 1/mcmc$sigma.rho^2
  rho.over.sigma.sq <- mcmc$rho*sigma.rho.sq.inv
  sigma.beta.sq.inv <- 1/mcmc$sigma.beta^2
  beta.over.sigma.sq <- mcmc$beta*sigma.beta.sq.inv
  L <- get.momentum.lag.phase3(mcmc$meta)
  weights <- get.momentum.weights.phase3(mcmc$meta)
  S.eps <- STn <- 0
  for(country in seq_len(mcmc$meta$nr.countries)) {
    f.ct <- ardata[[country]][(L+2):Ts[country]]
    f.ctm1 <- ardata[[country]][(L+1):(Ts[country]-1)]
    # velocity, does not depend on mu
    v <- get.momentum.velocity.phase3(ardata[[country]][1:(Ts[country]-1)], L, weights)
    rho <- mcmc$rho.c[country]
    beta <- mcmc$beta.c[country]
    # mu.c: f_t - rho f_{t-1} - beta v_t = (1 - rho) mu + eps_t
    one.minus.rho <- 1 - rho
    nomin <- one.minus.rho * sum(f.ct - rho*f.ctm1 - beta*v)/sigma.eps.sq + mu.over.sigma.sq
    denom <- (Ts[country]-L-1) * one.minus.rho^2/sigma.eps.sq + sigma.mu.sq.inv
    mcmc$mu.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0)

    d0 <- f.ct - mcmc$mu.c[country]
    d1 <- f.ctm1 - mcmc$mu.c[country]
    # rho.c: d0 - beta v = rho d1 + eps
    nomin <- sum(d1 * (d0 - beta*v))/sigma.eps.sq + rho.over.sigma.sq
    denom <- sum(d1^2)/sigma.eps.sq + sigma.rho.sq.inv
    rho <- mcmc$rho.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0, high=0.999999)

    # beta.c: d0 - rho d1 = beta v + eps
    nomin <- sum(v * (d0 - rho*d1))/sigma.eps.sq + beta.over.sigma.sq
    denom <- sum(v^2)/sigma.eps.sq + sigma.beta.sq.inv
    beta <- mcmc$beta.c[country] <- rnorm.trunc(mean=nomin/denom, sd=1/sqrt(denom), low=0, high=0.999999)

    S.eps <- S.eps + sum((d0 - rho*d1 - beta*v)^2)
    STn <- STn + Ts[country]-L-1
  }
  return(list(S.eps=S.eps, STn=STn))
}

mu.option.names.phase3 <- function()
  # names of the meta items that determine how the Phase III world mean mu is treated
  return(c('mu.prior.mean', 'mu.prior.sd', 'mu.fixed', 'mu.sample', 'sigma.mu.sample'))

proposal.mu.rho <- function(par.c, sigma, C, low, up=NA)
 return(rnorm.trunc(mean=sum(par.c)/C, sd=sigma/sqrt(C), low=low, high=up))
 
mu.rho.integral <- function(par, sigma, low=0, up=NA) {
	term1 <- 1
	if(!is.na(up)) term1 <- pnorm((up-par)/sigma)
	return(term1 - pnorm((low-par)/sigma))
}

logdensity.mu.rho <- function(par, low, up, par.c, sd, c.low, c.up) {
	return(log(max(dunif(par, low, up), .Machine$double.xmin)) + sum(log(pmax(dnorm.trunc(par.c, par, sd, c.low, c.up),
				.Machine$double.xmin))))
}

logdensity.sigma.mu.rho <- function(par, low, up, par.c, mean, c.low, c.up) {
	return(log(max(dunif(par, low, up), .Machine$double.xmin)) + sum(log(pmax(dnorm.trunc(par.c, mean, par, c.low, c.up),
				.Machine$double.xmin))))
}



.get.trunc.condition <- function(temp, i, maxit, low, high)
	return((temp<low || temp>high) && i <= maxit)

.get.ltrunc.condition <- function(temp, i, maxit, low, ...)
	return(temp<low && i <= maxit)
	
rnorm.trunc<-function(mean,sd,low,high=NA){
	temp<--999
	maxit <- 10
	i <- 1
	cond.fct <- if(is.na(high)) '.get.ltrunc.condition' else '.get.trunc.condition'
	while(do.call(cond.fct, list(temp, i, maxit, low, high))) {
		temp<-rnorm(1,mean=mean,sd=sd)
		i <- i+1
	}
	if (i > maxit) {
		temp <- if(temp<low) low else {if(!is.na(high)) high else temp}
		#warning(paste('Maximum iterations reached in rnorm.trunc(', 
		#			mean, ',', sd, '). Value truncated to ', temp, '.', sep=''), immediate.=TRUE)
	}
	return(temp)
}

dnorm.trunc<-function(x,mean,sd,low,high){
  out<-dnorm(x,mean=mean,sd=sd)/(pnorm(high,mean=mean,sd=sd)-pnorm(low,mean=mean,sd=sd))
  out[x<low]<-0
  out[x>high]<-0
  return(out)
}

rgamma.trunc<-function(shape,rate,low,high=NA){
  temp<--999
  maxit <- 10
  i <- 1
  cond.fct <- if(is.na(high)) '.get.ltrunc.condition' else '.get.trunc.condition'
  while(do.call(cond.fct, list(temp, i, maxit, low, high))) {
     temp<-rgamma(1,shape=shape,rate=rate)
     i <- i+1
  }
  if (i > maxit) {
  	temp <- if(temp<low) low else {if(!is.na(high)) high else temp}
  	#warning(paste('Maximum iterations reached in rgamma.trunc(', shape, ',', rate, ').', sep=''), immediate.=TRUE)
  }
  return(temp)
}

slice.sampling <- function(x0, fun, width,  ..., low, up, maxit=50) {
	# Slightly modified version of 
	# http://www.cs.toronto.edu/~radford/ftp/slice-R-prog (Radford M. Neal, 17 March 2008)
	gx0 <- fun(x0, ..., low=low, up=up)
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
