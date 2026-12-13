run.tfr3.mcmc <- function(sim.dir, nr.chains=3, iter=50000,
						thin=10, replace.output=FALSE,
						# meta parameters
						my.tfr.file = NULL, buffer.size=500,
						use.extra.countries=FALSE, ar.order = 1, momentum = FALSE, momentum.lag = 1, momentum.weights = NULL,
						phase2.lags = TRUE,
						mu.prior.range=c(0, 2.1), 
						# if given, the prior of mu is normal truncated to mu.prior.range, otherwise uniform
						mu.prior.mean=NULL, mu.prior.sd=NULL,
						# if given, mu is fixed to this value (or one value per chain) and not estimated
						mu.fixed=NULL,
						# if given, mu (and sigma.mu) are drawn in each iteration from these samples
						mu.sample=NULL, sigma.mu.sample=NULL,
						rho.prior.range=c(0,1-.Machine$double.xmin),
						 sigma.mu.prior.range=c(1e-5,0.318),
						 sigma.rho.prior.range=c(1e-5,0.289),
						 sigma.eps.prior.range=c(1e-5, 0.5),
						# AR(2) parameters (partial autocorrelations)
						alpha1.prior.range=c(0, 1), alpha2.prior.range=c(-1, 1),
						sigma.alpha1.prior.range=c(1e-5, 0.289),
						sigma.alpha2.prior.range=c(1e-5, 2*0.289),
						# momentum parameter (used if momentum is TRUE, together with the rho parameters)
						beta.prior.range=c(0, 1), sigma.beta.prior.range=c(1e-5, 0.289),
						# starting values (length of 1 or nr.chains)
						mu.ini = NULL, mu.ini.range=mu.prior.range, 
						rho.ini=NULL, rho.ini.range=rho.prior.range, 
						sigma.mu.ini=NULL, sigma.mu.ini.range=sigma.mu.prior.range,
						sigma.rho.ini=NULL, sigma.rho.ini.range=sigma.rho.prior.range,
						sigma.eps.ini=NULL, sigma.eps.ini.range=sigma.eps.prior.range,
						alpha1.ini=NULL, alpha1.ini.range=alpha1.prior.range,
						alpha2.ini=NULL, alpha2.ini.range=alpha2.prior.range,
						sigma.alpha1.ini=NULL, sigma.alpha1.ini.range=sigma.alpha1.prior.range,
						sigma.alpha2.ini=NULL, sigma.alpha2.ini.range=sigma.alpha2.prior.range,
						beta.ini=NULL, beta.ini.range=beta.prior.range,
						sigma.beta.ini=NULL, sigma.beta.ini.range=sigma.beta.prior.range,
					 	seed = NULL, parallel=FALSE, nr.nodes=nr.chains, 
					 	compression.type='None',
					 	auto.conf = list(max.loops=5, iter=50000, iter.incr=20000, nr.chains=3, thin=60, burnin=10000),
						verbose=FALSE, verbose.iter = 1000, ...) {
  get.init.values <- function(range) {
		ifelse(rep(nr.chains==1, nr.chains), sum(range)/2, 
				#seq(range[1], to=range[2], length=nr.chains)
				runif(nr.chains, range[1], range[2])
				)
	}
	
	if(!momentum && !ar.order %in% c(1, 2)) stop('Argument ar.order must be 1 or 2.')
	if(momentum) {
		if(length(momentum.lag) != 1 || momentum.lag < 1 || momentum.lag != round(momentum.lag)) 
			stop('momentum.lag must be a positive integer.')
		ar.order <- momentum.lag + 1 # the momentum model is an AR(momentum.lag + 1) process
		momentum.weights <- check.momentum.weights.phase3(momentum.weights, momentum.lag)
	}
	check.mu.options.phase3(mu.prior.mean=mu.prior.mean, mu.prior.sd=mu.prior.sd, mu.fixed=mu.fixed, 
	                        mu.sample=mu.sample, sigma.mu.sample=sigma.mu.sample, nr.chains=nr.chains)
	if(!is.null(mu.fixed)) mu.ini <- mu.fixed
	if(!is.null(mu.sample)) mu.ini <- median(mu.sample)
	if(!is.null(sigma.mu.sample)) sigma.mu.ini <- median(sigma.mu.sample)
	mc <- get.tfr.mcmc(sim.dir)
	output.dir <- file.path(sim.dir, 'phaseIII')
	if(file.exists(output.dir)) {
		if(!replace.output) stop('MCMCs for Phase III already exist in ', sim.dir, 
                        '.\nSet replace.output=TRUE if you want to overwrite existing results.')
        unlink(output.dir, recursive=TRUE)
	}
	dir.create(output.dir)
	default.auto.conf <- formals(run.tfr3.mcmc)$auto.conf
	for (par in names(default.auto.conf))
		if(is.null(auto.conf[[par]])) auto.conf[[par]] <- default.auto.conf[[par]]
	auto.run <- FALSE
	if(iter == 'auto') { # defaults for auto-run (includes convergence diagnostics)
		iter <- auto.conf$iter
		nr.chains <- auto.conf$nr.chains
		auto.run <- TRUE		
	}
	if (verbose) {
		cat('\nStarting Bayesian Hierarchical Model for TFR - Phase III.\n')
		cat('=========================================================\n')
		cat('Initialize simulation -', nr.chains, 'chain(s) in total.\n')
	}
	if(!is.null(seed)) set.seed(seed)
	
	# starting values
	#==============================
	par.names <- tfr3.parameter.names(meta = list(ar.order = ar.order, momentum = momentum))
	if(!momentum) momentum.lag <- momentum.weights <- NULL
	ini.names <- paste(par.names, 'ini', sep='.')
	for(varname in ini.names) {
		if(is.null(get(varname)))
			assign(varname, get.init.values(get(paste(varname, '.range', sep=''))))
	}
	
	c.index <- 1: (if(use.extra.countries) get.nr.countries(mc$meta) else get.nrest.countries(mc$meta))
	# the first Phase III transitions of AR(p), p > 1, are conditioned on the last Phase II values
	phase2.lags <- isTRUE(phase2.lags)
	ar.start <- sapply(c.index, function(country)
	    compute.phase3.ar.start(mc$meta$lambda_c[country], ar.order, phase2.lags = phase2.lags,
	                            tfr = get.observed.tfr(country, mc$meta, 'tfr_matrix_all')))
	bayesTFR.mcmc.meta <- structure(list(nr.chains=nr.chains,
								my.tfr.file=my.tfr.file, output.dir=output.dir,
								phase=3, ar.order=ar.order, momentum=momentum, momentum.lag=momentum.lag,
								momentum.weights=momentum.weights, phase2.lags = phase2.lags,
								id_phase3 = get.phase3.countries.index(mc$meta$lambda_c[c.index], mc$meta$T_end_c[c.index], ar.order, ar.start),
								compression.type=compression.type, buffer.size=buffer.size, auto.conf=auto.conf
								), class='bayesTFR.mcmc.meta')
	if(ar.order > 1) bayesTFR.mcmc.meta$phase3.ar.start <- ar.start
	bayesTFR.mcmc.meta$nr.countries <- length(bayesTFR.mcmc.meta$id_phase3)
	bayesTFR.mcmc.meta$mu.prior.mean <- mu.prior.mean
	bayesTFR.mcmc.meta$mu.prior.sd <- mu.prior.sd
	bayesTFR.mcmc.meta$mu.fixed <- mu.fixed
	bayesTFR.mcmc.meta$mu.sample <- mu.sample
	bayesTFR.mcmc.meta$sigma.mu.sample <- sigma.mu.sample
	# prior ranges, initial values and initial ranges for parameters of this AR order
	for(par in par.names) {
		for(suffix in c('prior.range', 'ini', 'ini.range')) {
			varname <- paste(par, suffix, sep='.')
			bayesTFR.mcmc.meta[[varname]] <- get(varname)
		}
	}
	store.bayesTFR.meta.object(bayesTFR.mcmc.meta, output.dir)
	meta <- bayesTFR.mcmc.meta
	if(meta$nr.countries <= 0) return(NULL)
	meta$parent <- mc$meta
	meta$regions <- mc$meta$regions
	# propagate initial values for all chains if needed
    starting.values <- list()
    for (var in c(ini.names, 'iter')) {
    	if (length(get(var)) < nr.chains) 
            assign(var, rep(get(var), nr.chains)[1:nr.chains])
        if (var != 'iter') starting.values[[var]] <- get(var)
    }

	if (parallel) { # run chains in parallel
		chain.set <- bDem.performParallel(nr.nodes, 1:nr.chains, mcmc3.run.chain, 
                                     initfun=init.nodes, meta=meta, 
                                     thin=thin, iter=iter, 
                                     starting.values=starting.values,                                     
                                     verbose=verbose, verbose.iter=verbose.iter, ...)
	} else { # run chains sequentially
		chain.set <- list()
		for (chain in 1:nr.chains) {
			chain.set[[chain]] <- mcmc3.run.chain(chain, meta, thin=thin, 
                                                iter=iter, starting.values=starting.values, 
                                                verbose=verbose, verbose.iter=verbose.iter)
		}
	}
	names(chain.set) <- 1:nr.chains
	mcmc.set <- structure(list(meta=meta, mcmc.list=chain.set), class='bayesTFR.mcmc.set')
    cat('\nResults stored in', sim.dir,'\n')
    
    if(auto.run) {
		diag <- try(tfr3.diagnose(sim.dir=sim.dir, express=TRUE, 
						thin=auto.conf$thin, burnin=auto.conf$burnin,
						verbose=verbose))
		if(auto.conf$max.loops>1) {
			for(loop in 2:auto.conf$max.loops) {
				if(!inherits(diag, "try-error") && has.mcmc.converged(diag)) break
				mcmc.set <- continue.tfr3.mcmc(sim.dir=sim.dir, iter=auto.conf$iter.incr, nr.nodes=nr.nodes,
										  parallel=parallel, verbose=verbose, verbose.iter=verbose.iter, ...)
				diag <- try(tfr3.diagnose(sim.dir=sim.dir, express=TRUE, 
							thin=auto.conf$thin, burnin=auto.conf$burnin,
							verbose=verbose))
			}
		}
	}
    if (verbose) 
		cat('\nSimulation successfully finished!!!\n')
    invisible(mcmc.set)
				
}

check.mu.options.phase3 <- function(mu.prior.mean=NULL, mu.prior.sd=NULL, mu.fixed=NULL, 
                                    mu.sample=NULL, sigma.mu.sample=NULL, nr.chains=1, what='Argument') {
	# Check the settings of the Phase III world mean mu; 'what' is used in error messages 
	# (e.g. 'Item' when the settings come from phase3.parameter of run.tfr.mcmc).
	if(is.null(mu.prior.mean) != is.null(mu.prior.sd)) stop('Both mu.prior.mean and mu.prior.sd must be given.')
	if(sum(!is.null(mu.prior.mean), !is.null(mu.fixed), !is.null(mu.sample)) > 1)
		stop(what, 's mu.prior.mean, mu.fixed and mu.sample cannot be used together.')
	if(!is.null(mu.fixed)) {
		if(!is.numeric(mu.fixed) || !length(mu.fixed) %in% c(1, nr.chains) || any(is.na(mu.fixed)) || any(mu.fixed <= 0)) 
			stop(what, ' mu.fixed must be a positive value or a vector of positive values of length nr.chains (', nr.chains, ').')
	}
	if(!is.null(sigma.mu.sample) && is.null(mu.sample)) stop(what, ' sigma.mu.sample can only be used together with mu.sample.')
	if(!is.null(mu.sample)) {
		if(!is.numeric(mu.sample) || length(mu.sample) < 1 || any(is.na(mu.sample)) || any(mu.sample <= 0))
			stop(what, ' mu.sample must be a vector of positive values.')
		if(!is.null(sigma.mu.sample) && (!is.numeric(sigma.mu.sample) || length(sigma.mu.sample) != length(mu.sample) || 
		                                 any(is.na(sigma.mu.sample)) || any(sigma.mu.sample <= 0)))
			stop(what, ' sigma.mu.sample must be a vector of positive values of the same length as mu.sample.')
	}
	invisible(TRUE)
}

mcmc3.run.chain <- function(chain.id, meta, thin=1, iter=100, starting.values=NULL,
							verbose=FALSE, verbose.iter=10) {
								
	cat('\n\nChain nr.', chain.id, '\n')
    if (verbose) 
    	cat('************\n')
    	
    this.sv <- list()
    
	for(var in names(starting.values)) {
		this.sv[[var]] <- starting.values[[var]][chain.id]
	}
    
	mcmc <- do.call('mcmc3.ini', c(list(chain.id, meta, iter=iter[chain.id], thin=thin, starting.values=this.sv) ))
	if (verbose) {
    	cat('Starting values:\n')
		print(unlist(mcmc[names(starting.values)]))
        cat('Store initial values into ', mcmc$output.dir, '\n')
	}
	
	store.mcmc3(mcmc, append=FALSE, flush.buffer=TRUE, verbose=verbose)
	
	if (verbose) 
		cat('Start sampling -', mcmc$iter, 'iterations in total.\n')
	mcmc <- tfr3.mcmc.sampling(mcmc, thin=thin, verbose=verbose, verbose.iter=verbose.iter)
	return(mcmc)
}

mcmc3.ini <- function(chain.id, mcmc.meta, iter=100, thin=1, starting.values=NULL, uncertainty = FALSE) {
                                                        
    if (!exists(".Random.seed")) runif(1)
  
	mcmc <- structure(c(starting.values, list(
        				output.dir=paste('mc', chain.id, sep=''), 
        				thin=thin, finished.iter=1, length = 1,
        				iter=iter, id=chain.id, traces=0,
        				traces.burnin=0, rng.state = .Random.seed,
        				compression.type=mcmc.meta$compression.type,
        				uncertainty = uncertainty,
        				meta = mcmc.meta)), class='bayesTFR.mcmc')
    # country-specific initial values
    cs.names <- sub('\\.c$', '', tfr3.parameter.names.cs(meta = mcmc.meta))
    for(varname in cs.names) {
    	var <- paste(varname, 'c', sep='.')
    	range.var <- paste(varname,'ini.range', sep='.')
    	mcmc[[var]] <- runif(mcmc.meta$nr.countries, mcmc.meta[[range.var]][1], mcmc.meta[[range.var]][2])
    }
    for(varname in tfr3.parameter.names(meta = mcmc.meta)) {
    	mcmc[[varname]] <- starting.values[[paste(varname,'ini', sep='.')]]
    }
    return(mcmc) 
}

continue.tfr3.mcmc <- function(sim.dir, iter, chain.ids=NULL, parallel=FALSE, nr.nodes=NULL, auto.conf = NULL, 
								verbose=FALSE, verbose.iter=1000, ...) {
	mcmc.set <- get.tfr3.mcmc(sim.dir)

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
		chain.list <- bDem.performParallel(nr.nodes, chain.ids, mcmc3.continue.chain, 
						initfun=init.nodes, mcmc.list=mcmc.set$mcmc.list, iter=iter, verbose=verbose, 
						verbose.iter=verbose.iter, ...)
		for (i in 1:length(chain.ids))
			mcmc.set$mcmc.list[[chain.ids[i]]] <- chain.list[[i]]
	} else { # run chains sequentially
		for (chain.id in chain.ids) {
			mcmc.set$mcmc.list[[chain.id]] <- mcmc3.continue.chain(chain.id, mcmc.set$mcmc.list, 
												iter=iter, verbose=verbose, verbose.iter=verbose.iter)
		}
	}
	cat('\n')
	if(auto.run) {
		diag <- try(tfr3.diagnose(sim.dir=sim.dir, express=TRUE, 
						thin=auto.conf$thin, burnin=auto.conf$burnin,
						verbose=verbose))
		if(auto.conf$max.loops>1) {
			for(loop in 2:auto.conf$max.loops) {
				if(!inherits(diag, "try-error") && has.mcmc.converged(diag)) break
				mcmc.set <- continue.tfr3.mcmc(sim.dir=sim.dir, iter=auto.conf$iter.incr, nr.nodes=nr.nodes,
										  parallel=parallel, verbose=verbose, verbose.iter=verbose.iter)
				diag <- try(tfr3.diagnose(sim.dir=sim.dir, express=TRUE, 
							thin=auto.conf$thin, burnin=auto.conf$burnin,
							verbose=verbose))
			}
		}
	}
	invisible(mcmc.set)
}
	
mcmc3.continue.chain <- function(chain.id, mcmc.list, iter, verbose=FALSE, verbose.iter=10) {
	cat('\n\nChain nr.', chain.id, '\n')
	if (verbose)
		cat('************\n')
	mcmc <- mcmc.list[[chain.id]]
	mcmc$iter <- mcmc$finished.iter + iter
	if (verbose) 
		cat('Continue sampling -', iter, 'additional iterations,', mcmc$iter, 'iterations in total.\n')

	mcmc <- tfr3.mcmc.sampling(mcmc, thin=mcmc$thin, start.iter=mcmc$finished.iter+1, verbose=verbose, verbose.iter=verbose.iter)
	return(mcmc)
}
