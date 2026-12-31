run.tfr.mcmc <- function(nr.chains=3, iter=62000, output.dir=file.path(getwd(), 'bayesTFR.output'), 
						thin=1, replace.output=FALSE, annual = FALSE, uncertainty = FALSE, 
						# meta parameters
						start.year=1950, present.year=2020, wpp.year=2019,
						my.tfr.file = NULL, my.locations.file = NULL, my.tfr.raw.file = NULL, 
						use.wpp.data = TRUE, ar.phase2 = FALSE, buffer.size = 500,
						raw.outliers = c(-2, 1),
					 	U.c.low=5.5, U.up=8.8, U.width=3,
					 	mean.eps.tau0 = -0.25, sd.eps.tau0 = 0.4, nu.tau0 = 2,                                                
        				Triangle_c4.low = 1, Triangle_c4.up = 2.5,
        				Triangle_c4.trans.width=2, Triangle4.0 = 0.3, 
        				delta4.0 = 0.8, nu4 = 2,
					 	S.low=3.5, S.up=6.5, S.width=0.5,
					 	a.low=0, a.up=0.2, a.width=0.02,
					 	b.low=a.low, b.up=a.up, b.width=0.05,
					 	sigma0.low=if(annual) 0.0045 else 0.01, sigma0.up=0.6, sigma0.width=0.1,
					 	sigma0.min=0.04, 
					 	const.low=0.8, const.up=2, const.width=0.3,
					 	d.low=0.05, d.up=0.5, d.trans.width=1,
					 	chi0=-1.5, psi0=0.6, nu.psi0=2,
					 	alpha0.p=c(-1, 0.5, 1.5), delta0=1, nu.delta0=2,
					 	dl.p1=9, dl.p2=9,
						phase3.parameter=NULL,
						# starting values (length of 1 or nr.chains)
						S.ini=NULL, a.ini=NULL, b.ini=NULL, 
					 	sigma0.ini=NULL, Triangle_c4.ini=NULL, const.ini=NULL, gamma.ini=1, 
						phase3.starting.values=NULL,
					 	proposal_cov_gammas = NULL, # should be a list with elements 'values' and 'country_codes'
						iso.unbiased = NULL, covariates = c('source', 'method'), cont_covariates = NULL, 
						source.col.name="source",
					 	seed = NULL, parallel=FALSE, nr.nodes=nr.chains, 
					 	save.all.parameters = FALSE, compression.type='None',
					 	auto.conf = list(max.loops=5, iter=62000, iter.incr=10000, nr.chains=3, thin=80, burnin=2000),
						verbose=FALSE, verbose.iter = 10, ...) 
{
  if(file.exists(output.dir)) {
		if(length(list.files(output.dir)) > 0 & !replace.output)
			stop('Non-empty directory ', output.dir, 
			' already exists.\nSet replace.output=TRUE if you want to overwrite existing results.')
		unlink(output.dir, recursive=TRUE)
	}
	dir.create(output.dir)
	
	default.auto.conf <- formals(run.tfr.mcmc)$auto.conf
	for (par in names(default.auto.conf))
		if(is.null(auto.conf[[par]])) auto.conf[[par]] <- default.auto.conf[[par]]
	auto.run <- FALSE
	if(iter == 'auto') { # defaults for auto-run (includes convergence diagnostics)
		iter <- auto.conf$iter
		nr.chains <- auto.conf$nr.chains
		auto.run <- TRUE		
	}
	
	if (verbose) {
		cat('\nStarting Bayesian Hierarchical Model for TFR - Phase II.\n')
		cat('========================================================\n')
		cat('Initialize simulation -', nr.chains, 'chain(s) in total.\n')
	}
	if(!is.null(seed)) set.seed(seed)
	
	# starting values (length of 1 or nr.chains)
	if (missing(S.ini) || is.null(S.ini)) 
		S.ini <- ifelse(rep(nr.chains==1, nr.chains), 
					 		(S.low+S.up)/2, seq(S.low, to=S.up, length=nr.chains))
	if (missing(a.ini) || is.null(a.ini)) 
		a.ini <- ifelse(rep(nr.chains==1, nr.chains), 
					 		(a.low+a.up)/2, seq(a.low, to=a.up, length=nr.chains))
	if (missing(b.ini) || is.null(b.ini)) 
		b.ini <- ifelse(rep(nr.chains==1, nr.chains), 
					 		(b.low+b.up)/2, seq(b.low, to=b.up, length=nr.chains))
	if (missing(sigma0.ini) || is.null(sigma0.ini)) 
		sigma0.ini <- ifelse(rep(nr.chains==1, nr.chains), 
					 		(sigma0.low+sigma0.up)/2, 
					 		seq(max(sigma0.low, 0.1), to=sigma0.up, length=nr.chains))
	if (missing(Triangle_c4.ini) || is.null(Triangle_c4.ini)) 
		Triangle_c4.ini <- ifelse(rep(nr.chains==1, nr.chains), 
					 		(Triangle_c4.low+Triangle_c4.up)/2, 
					 		seq(Triangle_c4.low+0.0001, to=Triangle_c4.up-0.0001, length=nr.chains))
	if (missing(const.ini) || is.null(const.ini))  
		const.ini <- ifelse(rep(nr.chains==1, nr.chains), 
					 		(const.low+const.up)/2, 
					 		seq(const.low, to=const.up, length=nr.chains))
	
	bayesTFR.mcmc.meta <- mcmc.meta.ini(
						nr.chains=nr.chains,
						start.year=start.year, present.year=present.year, 
						wpp.year=wpp.year, annual.simulation = annual,
						my.tfr.file = my.tfr.file, my.locations.file=my.locations.file,
						output.dir=output.dir, phase=2, raw.outliers = raw.outliers,
					 	U.c.low=U.c.low, U.up=U.up, U.width=U.width,
					 	mean.eps.tau0=mean.eps.tau0, sd.eps.tau0 = sd.eps.tau0, nu.tau0 = nu.tau0,                                            
        				Triangle4.0 = Triangle4.0,  
        				Triangle_c4.low = Triangle_c4.low , Triangle_c4.up = Triangle_c4.up,
        				Triangle_c4.trans.width=Triangle_c4.trans.width,
        				delta4.0 = delta4.0, nu4=nu4,
					 	S.low=S.low, S.up=S.up, S.width=S.width,
					 	a.low=a.low, a.up=a.up, a.width=a.width,
					 	b.low=b.low, b.up=b.up, b.width=b.width,
					 	sigma0.low=sigma0.low, sigma0.up=sigma0.up, sigma0.width=sigma0.width,
					 	sigma0.min=sigma0.min, 
					 	const.low=const.low, const.up=const.up, const.width=const.width,
					 	d.low=d.low, d.up=d.up, d.trans.width=d.trans.width,
					 	chi0=chi0, psi0=psi0, nu.psi0=nu.psi0,
					 	alpha0.p = alpha0.p, delta0=delta0, nu.delta0=nu.delta0,
					 	dl.p1=dl.p1, dl.p2=dl.p2, 
					 	proposal_cov_gammas = proposal_cov_gammas,
					 	buffer.size=buffer.size, compression.type=compression.type, 
					 	auto.conf=auto.conf, package.version = packageVersion("bayesTFR"),
						verbose=verbose, uncertainty=uncertainty, my.tfr.raw.file=my.tfr.raw.file, 
						ar.phase2=ar.phase2, iso.unbiased=iso.unbiased, source.col.name = source.col.name,
						use.wpp.data = use.wpp.data)
	if (uncertainty)
	{
	  bayesTFR.mcmc.meta[["covariates"]] <- covariates
	  bayesTFR.mcmc.meta[["cont_covariates"]] <- cont_covariates
	}
	store.bayesTFR.meta.object(bayesTFR.mcmc.meta, output.dir)
	
	starting.values <- NULL
	if (uncertainty)
	{
	  get.init.values <- function(range) {
	    ifelse(rep(nr.chains==1, nr.chains), sum(range)/2, 
	           #seq(range[1], to=range[2], length=nr.chains)
	           runif(nr.chains, range[1], range[2])
	    )
	  }
	  
	  dir.create(file.path(output.dir, 'phaseIII'))
	  ar.order <- if ('ar.order' %in% names(phase3.parameter)) phase3.parameter[['ar.order']] else 1
	  momentum <- isTRUE(phase3.parameter[['momentum']])
	  if(!momentum && !ar.order %in% c(1, 2)) stop('ar.order in phase3.parameter must be 1 or 2.')
	  momentum.lag <- momentum.weights <- NULL
	  if(momentum) {
	    momentum.lag <- if ('momentum.lag' %in% names(phase3.parameter)) phase3.parameter[['momentum.lag']] else 1
	    if(length(momentum.lag) != 1 || momentum.lag < 1 || momentum.lag != round(momentum.lag)) 
	      stop('momentum.lag in phase3.parameter must be a positive integer.')
	    ar.order <- momentum.lag + 1 # the momentum model is an AR(momentum.lag + 1) process
	    momentum.weights <- check.momentum.weights.phase3(phase3.parameter[['momentum.weights']], momentum.lag, 
	                                                      'momentum.weights in phase3.parameter')
	  }
	  # default prior ranges, consistent with run.tfr3.mcmc
	  prior.ranges <- list(mu=c(0, 2.1), rho=c(0,1-.Machine$double.xmin), 
	                       sigma.mu=c(1e-5,0.318), sigma.rho=c(1e-5,0.289), sigma.eps=c(1e-5, 0.5),
	                       alpha1=c(0, 1), alpha2=c(-1, 1), 
	                       sigma.alpha1=c(1e-5, 0.289), sigma.alpha2=c(1e-5, 2*0.289),
	                       beta=c(0, 1), sigma.beta=c(1e-5, 0.289))
	  # the first Phase III transitions of AR(p), p > 1, are conditioned on the last Phase II values
	  phase2.lags <- if ('phase2.lags' %in% names(phase3.parameter)) isTRUE(phase3.parameter[['phase2.lags']]) else TRUE
	  phase3.par.names <- tfr3.parameter.names(meta = list(ar.order = ar.order, momentum = momentum))
	  c.index <- 1:get.nr.countries(bayesTFR.mcmc.meta)
	  ar.start <- compute.phase3.ar.start(bayesTFR.mcmc.meta$lambda_c[c.index], ar.order, 
	                                      tfr = bayesTFR.mcmc.meta$tfr_all[, c.index, drop = FALSE], phase2.lags = phase2.lags)
	  meta <- structure(list(nr.chains=nr.chains,
	                         my.tfr.file=my.tfr.file, output.dir=output.dir,
	                         phase=3, ar.order=ar.order, momentum=momentum, momentum.lag=momentum.lag,
	                         momentum.weights=momentum.weights, phase2.lags = phase2.lags,
	                         id_phase3 = get.phase3.countries.index(bayesTFR.mcmc.meta$lambda_c[c.index], 
	                                                                bayesTFR.mcmc.meta$T_end_c[c.index], ar.order, ar.start),
	                         compression.type=compression.type, buffer.size=buffer.size, auto.conf=auto.conf
	  ), class='bayesTFR.mcmc.meta')
	  if(ar.order > 1) meta$phase3.ar.start <- ar.start
	  meta$nr.countries <- length(meta$id_phase3)
	  # truncated normal prior for mu (uniform if not given)
	  meta$mu.prior.mean <- phase3.parameter[['mu.prior.mean']]
	  meta$mu.prior.sd <- phase3.parameter[['mu.prior.sd']]
	  if(is.null(meta$mu.prior.mean) != is.null(meta$mu.prior.sd)) stop('Both mu.prior.mean and mu.prior.sd must be given in phase3.parameter.')
	  # mu fixed to a given value (not estimated)
	  meta$mu.fixed <- phase3.parameter[['mu.fixed']]
	  if(!is.null(meta$mu.fixed)) {
	    if(!is.null(meta$mu.prior.mean)) stop('Items mu.fixed and mu.prior.mean in phase3.parameter cannot be used together.')
	    if(length(meta$mu.fixed) != 1 || meta$mu.fixed <= 0) stop('mu.fixed in phase3.parameter must be a single positive value.')
	  }
	  for (varname in phase3.par.names)
	  {
	    prior.range <- paste0(varname, '.prior.range')
	    if (prior.range %in% names(phase3.parameter)) meta[[prior.range]] <- phase3.parameter[[prior.range]]
	    else meta[[prior.range]] <- prior.ranges[[varname]]
	    meta[[paste0(varname, '.ini.range')]] <- meta[[prior.range]]
	    if (paste0(varname, '.ini') %in% names(phase3.starting.values))
	      meta[[paste0(varname, '.ini')]] <- phase3.starting.values[[paste0(varname, '.ini')]]
	    else
	      meta[[paste0(varname, '.ini')]] <- get.init.values(meta[[prior.range]])
	  }
	  if(!is.null(meta$mu.fixed)) meta$mu.ini <- meta$mu.fixed
	  store.bayesTFR.meta.object(meta, file.path(output.dir, 'phaseIII'))
	  if(meta$nr.countries <= 0) run.phase3 <- FALSE else run.phase3 <- TRUE
	  for (name in names(meta))
	  {
	    if (!(name %in% names(bayesTFR.mcmc.meta)))
	    {
	      bayesTFR.mcmc.meta[[name]] <- meta[[name]]
	    }
	  }
	  bayesTFR.mcmc.meta$run.phase3 <- run.phase3
	  bayesTFR.mcmc.meta$parent <- bayesTFR.mcmc.meta
	  for (var in paste0(phase3.par.names, '.ini')) 
	    starting.values[[var]] <- rep(meta[[var]], nr.chains)[1:nr.chains]
	}
	
	# propagate initial values for all chains if needed
	for (var in c('S.ini', 'a.ini', 'b.ini', 'sigma0.ini', 'const.ini', 'gamma.ini', 'Triangle_c4.ini', 'iter')) {
		if (length(get(var)) < nr.chains) {
			if (length(get(var)) == 1) {
				assign(var, rep(get(var), nr.chains))
				} else {
				warning(var, ' has the wrong length. Either 1 or ', nr.chains, 
				' is allowed.\nValue set to ', get(var)[1], ' for all chains.')
				assign(var, rep(get(var)[1], nr.chains))
				}
			}
	}
	if (parallel) { # run chains in parallel
		chain.set <- bDem.performParallel(nr.nodes, 1:nr.chains, mcmc.run.chain, 
						initfun=init.nodes, seed = seed, meta=bayesTFR.mcmc.meta, 
						thin=thin, starting.values=starting.values, iter=iter, S.ini=S.ini, a.ini=a.ini,
						b.ini=b.ini, sigma0.ini=sigma0.ini, Triangle_c4.ini=Triangle_c4.ini, const.ini=const.ini,
						gamma.ini=gamma.ini, save.all.parameters=save.all.parameters, verbose=verbose, 
						verbose.iter=verbose.iter, uncertainty=uncertainty, iso.unbiased=iso.unbiased, 
						covariates=covariates, cont_covariates=cont_covariates, source.col.name=source.col.name, ...)
	} else { # run chains sequentially
		chain.set <- list()
		for (chain in 1:nr.chains) {
			chain.set[[chain]] <- mcmc.run.chain(chain, bayesTFR.mcmc.meta, thin=thin, starting.values=starting.values, 
					 	iter=iter, S.ini=S.ini, a.ini=a.ini, b.ini=b.ini, 
					 	sigma0.ini=sigma0.ini, Triangle_c4.ini=Triangle_c4.ini, const.ini=const.ini, 
					 	gamma.ini=gamma.ini, save.all.parameters=save.all.parameters,
					 	verbose=verbose, verbose.iter=verbose.iter, uncertainty=uncertainty, iso.unbiased=iso.unbiased, 
					 	covariates=covariates, cont_covariates=cont_covariates, source.col.name=source.col.name)
		}
	}
	names(chain.set) <- 1:nr.chains
	mcmc.set <- structure(list(meta=chain.set[[1]]$meta, mcmc.list=chain.set), class='bayesTFR.mcmc.set')
	cat('\nResults stored in', output.dir,'\n')
	
	if(auto.run) {
		diag <- try(tfr.diagnose(sim.dir=output.dir, keep.thin.mcmc=TRUE, 
						thin=auto.conf$thin, burnin=auto.conf$burnin,
						verbose=verbose))
		if(auto.conf$max.loops>1) {
			for(loop in 2:auto.conf$max.loops) {
				if(!inherits(diag, "try-error") && has.mcmc.converged(diag)) break
				mcmc.set <- continue.tfr.mcmc(iter=auto.conf$iter.incr, output.dir=output.dir, nr.nodes=nr.nodes,
										  parallel=parallel, verbose=verbose, verbose.iter=verbose.iter, ...)
				diag <- try(tfr.diagnose(sim.dir=output.dir, keep.thin.mcmc=TRUE, 
							thin=auto.conf$thin, burnin=auto.conf$burnin,
							verbose=verbose))
			}
		}
	}
	if (verbose)
		cat('\nSimulation successfully finished!!!\n')
	invisible(mcmc.set)
}


mcmc.run.chain <- function(chain.id, meta, thin=1, iter=100, starting.values=NULL, 
							S.ini, a.ini, b.ini, sigma0.ini, Triangle_c4.ini, const.ini, gamma.ini=1,
							save.all.parameters=FALSE,
							verbose=FALSE, verbose.iter=10, uncertainty=FALSE, iso.unbiased=NULL, 
							covariates=c('source', 'method'), cont_covariates=NULL, source.col.name="source") {
								
  cat('\n\nChain nr.', chain.id, '\n')
    if (verbose) {
    	cat('************\n')
    	cat('Starting values:\n')
    	sv <- c(S.ini[chain.id], a.ini[chain.id], b.ini[chain.id], sigma0.ini[chain.id], Triangle_c4.ini[chain.id],
    			const.ini[chain.id], gamma.ini[chain.id])
    	names(sv) <- c('S', 'a', 'b', 'sigma0', 'Triangle_c4', 'const', 'gamma')
    	print(sv)
    }
  
  mcmc <- mcmc.ini(chain.id, meta, iter=iter[chain.id],
	                 S.ini=S.ini[chain.id],
	                 a.ini=a.ini[chain.id],
	                 b.ini=b.ini[chain.id],
	                 sigma0.ini=sigma0.ini[chain.id],
	                 Triangle_c4.ini=Triangle_c4.ini[chain.id],
	                 const.ini=const.ini[chain.id],
	                 gamma.ini=gamma.ini[chain.id],
	                 save.all.parameters=save.all.parameters,
	                 verbose=verbose, uncertainty=uncertainty, iso.unbiased=iso.unbiased, 
	                 covariates=covariates, cont_covariates=cont_covariates,
                   source.col.name=source.col.name)
	if (uncertainty)
	{
	  this.sv <- list()
	  for(var in names(starting.values)) {
	    this.sv[[var]] <- starting.values[[var]][chain.id]
	  }
	  mcmc3 <- do.call('mcmc3.ini', c(list(chain.id, meta, iter=iter[chain.id], thin=thin, 
	                                       starting.values=this.sv, uncertainty = uncertainty) ))
	  for (name in names(mcmc3))
	  {
	    if (!(name %in% names(mcmc)))
	    {
	      mcmc[[name]] <- mcmc3[[name]]
	    }
	    else if (name == 'meta')
	    {
	      mcmc[['meta3']] <- mcmc3[['meta']]
	    }
	  }
	}
	
	if (verbose) 
		cat('Store initial values into ', mcmc$output.dir, '\n')

	store.mcmc(mcmc, append=FALSE, flush.buffer=TRUE, verbose=verbose)
	if (uncertainty) store.mcmc3(mcmc, append=FALSE, flush.buffer=TRUE, verbose=verbose)
	
	if (verbose) 
		cat('Start sampling -', mcmc$iter, 'iterations in total.\n')
	mcmc <- tfr.mcmc.sampling(mcmc, thin=thin, verbose=verbose, verbose.iter=verbose.iter, uncertainty=uncertainty)
	return(mcmc)
}
	
continue.tfr.mcmc <- function(iter, chain.ids=NULL, output.dir=file.path(getwd(), 'bayesTFR.output'), 
								parallel=FALSE, nr.nodes=NULL, auto.conf = NULL, verbose=FALSE, verbose.iter=10, 
								seed = NULL, ...) {
	mcmc.set <- get.tfr.mcmc(output.dir)
	if(!is.null(seed)) set.seed(seed)

	auto.run <- FALSE
	if(iter == 'auto') { # defaults for auto-run (includes convergence diagnostics)
		default.auto.conf <- mcmc.set$meta$auto.conf
		if(is.null(auto.conf)) auto.conf <- list()
		for (par in names(default.auto.conf))
			if(is.null(auto.conf[[par]])) auto.conf[[par]] <- default.auto.conf[[par]]
		iter <- auto.conf$iter.incr
		auto.run <- TRUE
		fiter <- sapply(mcmc.set$mcmc.list, function(x) x$finished.iter)
		if (!all(fiter== fiter[1])) stop('All chains must be of the same length if the "auto" option is used.')
	}
	if (is.null(chain.ids) || auto.run) {
		chain.ids <- names(mcmc.set$mcmc.list)
	}
	if (parallel) { # run chains in parallel
		if(is.null(nr.nodes)) nr.nodes<-length(chain.ids)
		chain.list <- bDem.performParallel(nr.nodes, chain.ids, mcmc.continue.chain, 
						initfun=init.nodes, seed=seed, mcmc.list=mcmc.set$mcmc.list, iter=iter, verbose=verbose, 
						verbose.iter=verbose.iter, ...)
		for (i in 1:length(chain.ids))
			mcmc.set$mcmc.list[[chain.ids[i]]] <- chain.list[[i]]
	} else { # run chains sequentially
		for (chain.id in chain.ids) {
			mcmc.set$mcmc.list[[chain.id]] <- mcmc.continue.chain(chain.id, mcmc.set$mcmc.list, 
												iter=iter, verbose=verbose, verbose.iter=verbose.iter)
		}
	}
	cat('\n')
	if(auto.run) {
		diag <- try(tfr.diagnose(sim.dir=output.dir, keep.thin.mcmc=TRUE, 
						thin=auto.conf$thin, burnin=auto.conf$burnin,
						verbose=verbose))
		if(auto.conf$max.loops>1) {
			for(loop in 2:auto.conf$max.loops) {
				if(!inherits(diag, "try-error") && has.mcmc.converged(diag)) break
				# no seed here, otherwise each loop would use the same random numbers
				mcmc.set <- continue.tfr.mcmc(iter=auto.conf$iter.incr, output.dir=output.dir, nr.nodes=nr.nodes,
										  parallel=parallel, verbose=verbose, verbose.iter=verbose.iter, ...)
				diag <- try(tfr.diagnose(sim.dir=output.dir, keep.thin.mcmc=TRUE, 
							thin=auto.conf$thin, burnin=auto.conf$burnin,
							verbose=verbose))
			}
		}
	}
	invisible(mcmc.set)
}
	
mcmc.continue.chain <- function(chain.id, mcmc.list, iter, verbose=FALSE, verbose.iter=10) {
	cat('\n\nChain nr.', chain.id, '\n')
	if (verbose)
		cat('************\n')
	mcmc <- mcmc.list[[chain.id]]
	mcmc$iter <- mcmc$finished.iter + iter
	uncertainty <- mcmc$uncertainty
	if (verbose) 
		cat('Continue sampling -', iter, 'additional iterations,', mcmc$iter, 'iterations in total.\n')

	mcmc <- tfr.mcmc.sampling(mcmc, thin=mcmc$thin, start.iter=mcmc$finished.iter+1, verbose=verbose, verbose.iter=verbose.iter, uncertainty=uncertainty)
	return(mcmc)
}

run.tfr.mcmc.extra <- function(sim.dir=file.path(getwd(), 'bayesTFR.output'), 
								countries = NULL, my.tfr.file = NULL, iter = NULL,
								thin=1, thin.extra=NULL, burnin=2000, parallel=FALSE, nr.nodes=NULL, 
								my.locations.file = NULL,
								uncertainty=FALSE, my.tfr.raw.file=NULL, use.wpp.data = TRUE, iso.unbiased=NULL, 
								covariates=c('source', 'method'), cont_covariates=NULL, source.col.name="source",
								average.gammas.cov = TRUE, verbose=FALSE, verbose.iter=100, seed = NULL, ...) {
  mcmc.set <- get.tfr.mcmc(sim.dir)
  if(!is.null(seed)) set.seed(seed)
  meta.old <- mcmc.set$meta
  
  if(is.null(covariates) && is.null(cont_covariates) && uncertainty)
  {
    covariates <- meta.old[['covariates']]
    cont_covariates <- meta.old[['cont_covariates']]
  }
  
  Eini <- mcmc.meta.ini.extra(mcmc.set, countries=countries, my.tfr.file=my.tfr.file, my.locations.file=my.locations.file, 
												burnin=burnin, verbose=verbose, uncertainty=uncertainty, 
												my.tfr.raw.file=my.tfr.raw.file, average.gammas.cov = average.gammas.cov,
												use.wpp.data = use.wpp.data)
	if(length(Eini$index) <= 0) {
		cat('\nNothing to be done.\n')
		return(invisible(mcmc.set))
	}
  #TODO: we should consider in the future that in the original run, no MCMC3 steps are conducted, 
  #but when running for specific countries we have that. This could possibly break the simulation.
	if (uncertainty && has.tfr3.mcmc(sim.dir))
	{
	  mcmc3.set <- get.tfr3.mcmc(sim.dir)
	  Eini$meta$ar.order <- mcmc3.set$meta$ar.order
	  Eini$meta$momentum <- mcmc3.set$meta$momentum
	  Eini$meta$momentum.lag <- mcmc3.set$meta$momentum.lag
	  Eini$meta$momentum.weights <- mcmc3.set$meta$momentum.weights
	  for (par.name in c('mu.prior.mean', 'mu.prior.sd', 'mu.fixed'))
	    Eini$meta[[par.name]] <- mcmc3.set$meta[[par.name]]
	  for (par.name in tfr3.parameter.names(meta = mcmc3.set$meta))
	  {
	    for (suffix in c('prior.range', 'ini', 'ini.range'))
	    {
	      Eini$meta[[paste0(par.name, '.', suffix)]] <- mcmc3.set$meta[[paste0(par.name, '.', suffix)]]
	    }
	  }
	  Eini$meta$parent <- mcmc3.set$meta$parent
	}
	
	meta <- Eini$meta
	chain.ids <- names(mcmc.set$mcmc.list)
	mcthin <- 1
	countries <- Eini$meta$regions$country_code[Eini$index]
	if(verbose) cat('\n')
	for (chain in chain.ids) { # update meta in each chain
		if(verbose) cat('Updating meta in chain', chain, '\n')
		mcmc.set$mcmc.list[[chain]]$meta <- meta
		mcmc.set$mcmc.list[[chain]] <- mcmc.ini.extra(mcmc.set$mcmc.list[[chain]], countries=Eini$index,
												index.replace=Eini$index.replace)
		if (uncertainty)
		{
		  mcmc.set$mcmc.list[[chain]]$meta$nr.countries <- length(Eini$meta[['id_phase3']])
		  for(varname in sub('\\.c$', '', tfr3.parameter.names.cs(meta = meta))) {
		    var <- paste(varname, 'c', sep='.')
		    range.var <- paste(varname,'ini.range', sep='.')
		    mcmc.set$mcmc.list[[chain]][[var]] <- runif(length(Eini$meta[['id_phase3']]), 
		                                                mcmc.set$mcmc.list[[chain]]$meta[[range.var]][1], 
		                                                mcmc.set$mcmc.list[[chain]]$meta[[range.var]][2])
		  }
		  if (length(Eini$meta[['id_phase3']]) > 0)
		  {
		    for (country in 1:length(Eini$meta[['id_phase3']]))
		      mcmc.set$mcmc.list[[chain]]$observations[[country]] <- 
		        get.phase3.observations(meta, meta$id_phase3[country], tfr = mcmc.set$mcmc.list[[chain]]$meta$tfr_all[, meta$id_phase3[country]])
		  }
		}
		mcthin <- max(mcthin, mcmc.set$mcmc.list[[chain]]$thin)
		if(uncertainty)
		{
		  mcmc.set$mcmc.list[[chain]] <- get.obs.estimate.diff.original(mcmc.set$mcmc.list[[chain]])
		  mcmc.set$mcmc.list[[chain]] <- estimate.bias.sd.original(mcmc.set$mcmc.list[[chain]], iso.unbiased, covariates, cont_covariates, 
		                                                           source.col.name=source.col.name, countries = Eini$index)
		  mcmc.set$mcmc.list[[chain]]$eps_unc <- list()
		  if (is.null(mcmc.set$mcmc.list[[chain]]$meta$raw_data_extra)) mcmc.set$mcmc.list[[chain]]$meta$raw_data_extra <- list()
		  for (country in countries)
		  {
		    df_country <- mcmc.set$mcmc.list[[chain]]$meta$raw_data.original
		    country.obj <- get.country.object(country, meta)
		    if (!is.null(country.obj$index))
		    {
		      df_country <- df_country[df_country$country_code == country,]
		      mcmc.set$mcmc.list[[chain]]$meta$raw_data_extra[[country.obj$index]] <- df_country
		      mcmc.set$mcmc.list[[chain]]$eps_unc[[country.obj$index]] <- df_country$eps
		    }
		  }
		}
	}
	
	meta <- mcmc.set$mcmc.list[[1]]$meta
	if(length(Eini$index_DL) <= 0 && !uncertainty) {
		cat('\nNo DL countries or regions. Nothing to be done.\n')
		store.bayesTFR.meta.object(meta, meta$output.dir)
		mcmc.set$meta <- meta
		return(invisible(mcmc.set))
	}
	mcthin <- mcmc.set$mcmc.list[[1]]$thin
	# By default, the extra MCMC stores as many draws as the parent chains (which include the initial values),
	# with the thinning of the parent simulation if uncertainty is TRUE (then the stored draws of the extra 
	# countries are used with the same burnin as the parent simulation, given in its iterations).
	# In such a case the MCMC is aligned with the parent: the i-th stored draw of the extra countries 
	# is conditioned on the hyperparameters of the i-th stored draw of the same parent chain.
	# Otherwise, the hyperparameters are sampled from their posterior distribution.
	if(is.null(thin.extra)) thin.extra <- if(uncertainty) mcthin else 1
	if(is.null(iter)) iter <- mcmc.set$mcmc.list[[1]]$length * thin.extra
	aligned <- all(sapply(mcmc.set$mcmc.list, function(mc) mc$length * thin.extra == iter))
	# posterior.sample is only used if the MCMC is not aligned
	post.idx <- if(aligned) NULL else get.posterior.index.extra(mcmc.set$mcmc.list, burnin=burnin, thin=thin)
	cntries.to.run <- if(uncertainty) Eini$index else Eini$index_DL
	if (parallel) { # run chains in parallel
		if(is.null(nr.nodes)) nr.nodes<-length(chain.ids)
		chain.list <- bDem.performParallel(nr.nodes, chain.ids, mcmc.run.chain.extra, 
						initfun=init.nodes, seed=seed, mcmc.list=mcmc.set$mcmc.list, countries=cntries.to.run, 
						posterior.sample=post.idx, iter=iter, thin = thin.extra, burnin=burnin, verbose=verbose, verbose.iter=verbose.iter, 
						uncertainty=uncertainty, aligned=aligned, ...)
		for (i in 1:length(chain.ids))
			mcmc.set$mcmc.list[[chain.ids[i]]] <- chain.list[[i]]
	} else { # run chains sequentially
		for (chain.id in chain.ids) {
			mcmc.set$mcmc.list[[chain.id]] <- mcmc.run.chain.extra(chain.id, mcmc.set$mcmc.list, 
												countries=cntries.to.run, posterior.sample=post.idx, iter=iter, thin = thin.extra,
												burnin=burnin, verbose=verbose, verbose.iter=verbose.iter, uncertainty=uncertainty,
												aligned=aligned)
		}
	}
	if(uncertainty)
	{
	  #if (!dir.exists(file.path(meta$output.dir, 'extra.meta'))) dir.create(file.path(meta$output.dir, 'extra.meta'))
	  #if (!dir.exists(file.path(meta$output.dir, 'extra.meta', countries[1]))) dir.create(file.path(meta$output.dir, 'extra.meta', countries[1]))
	  #store.bayesTFR.meta.object(meta, file.path(meta$output.dir, 'extra.meta', countries[1]))
	  for (name in c("country.ind.by.year", "ind.by.year", "raw_data.original", "covariates", "cont_covariates"))
	  {
	    meta[[name]] <- meta.old[[name]]
	  }
	  if (is.null(meta[['extra']])) meta[['extra']] <- c()
	  if (is.null(meta[['extra_iter']])) meta[['extra_iter']] <- numeric(get.nr.countries(meta))
	  if (is.null(meta[['extra_thin']])) meta[['extra_thin']] <- numeric(get.nr.countries(meta))
	  if (is.null(meta[['extra_aligned']])) meta[['extra_aligned']] <- logical(get.nr.countries(meta))
	  length(meta[['extra_aligned']]) <- get.nr.countries(meta)
	  if (is.null(meta[['extra_covariates']])) meta[['extra_covariates']] <- list()
	  if (is.null(meta[['extra_cont_covariates']])) meta[['extra_cont_covariates']] <- list()

	  for (country in countries)
	  {
	    country.idx <- get.country.object(country, meta)$index
	    if (!is.null(country.idx)) 
	    {
	      meta[['extra']] <- c(meta[['extra']], country.idx)
	      meta[['extra_iter']][country.idx] <- iter
	      meta[['extra_thin']][country.idx] <- thin.extra
	      meta[['extra_aligned']][country.idx] <- aligned
	      meta[['extra_covariates']][[country.idx]] <- covariates
	      meta[['extra_cont_covariates']][[country.idx]] <- cont_covariates
	    }
	  }
	  meta[['extra']] <- sort(unique(meta[['extra']]))
	  # unload parent for storing purposes
	  parent <- meta$parent
	  meta[["parent"]] <- NULL
	} else parent <- NULL
	
	store.bayesTFR.meta.object(meta, meta$output.dir)
	meta[["parent"]] <- parent
	mcmc.set$meta <- meta
	cat('\n')
	invisible(mcmc.set)
}
	
get.posterior.index.extra <- function(mcmc.list, burnin=0, thin=1) {
	# Row indices of the hyperparameter traces from which run.tfr.mcmc.extra samples. 
	# They refer to traces of all chains stacked together, after removing burnin from each chain.
	# Thinning is applied within each chain. 
	index <- c()
	offset <- 0
	for(mcmc in mcmc.list) {
		nr.rows <- mcmc$length - get.thinned.burnin(mcmc, burnin)
		if(nr.rows <= 0) stop('Burnin is larger than the data size.')
		index <- c(index, offset + unique(round(seq(1, nr.rows, by=max(thin/mcmc$thin, 1)))))
		offset <- offset + nr.rows
	}
	return(index)
}

mcmc.run.chain.extra <- function(chain.id, mcmc.list, countries, posterior.sample, 
												iter=NULL, burnin=2000, thin=1, verbose=FALSE, verbose.iter=100, uncertainty=FALSE,
												aligned=FALSE) {
	cat('\n\nChain nr.', chain.id, '\n')
	if (verbose)
		cat('************\n')
	mcmc <- mcmc.list[[chain.id]]
	mcmc$uncertainty <- uncertainty
	
	if (verbose) 
		cat('MCMC sampling for additional countries and regions.\n')

	mcmc <- tfr.mcmc.sampling.extra(mcmc, mcmc.list=mcmc.list, countries=countries, 
									posterior.sample=posterior.sample, 
									iter=iter, burnin=burnin, thin=thin, verbose=verbose, verbose.iter=verbose.iter, uncertainty=uncertainty,
									aligned=aligned, chain.id=chain.id)
	return(mcmc)
}


init.nodes <- function() {
	library(bayesTFR)
}

set.default.cltype <- function() {
#	if(!is.element(snow::getClusterOption("type"), c("MPI", "SOCK"))) 
#		snow::setDefaultClusterOptions(type="SOCK")
}

bDem.performParallel <- function(..., seed=NULL, cltype='SOCK') {
	set.default.cltype()
	# Passing seed=NULL would make snowFT use the same fixed seed in every run. 
	# If it is missing, the seed is drawn from the random number stream of the main process.
	if(is.null(seed)) snowFT::performParallel(..., cltype=cltype)
	else snowFT::performParallel(..., seed=seed, cltype=cltype)
}
