start.test <- function(name, wpp.year = NULL) cat('\n<=== Starting test of', name, if(!is.null(wpp.year)) paste0('(WPP ', wpp.year, ')') else '', '====\n')
test.ok <- function(name) cat('\n==== Test of', name, 'OK.===>\n')

test.load.UNtfr <- function(wpp.year=2008) {
	# read the UN TFR input file
	test.name <- 'loading UN TFR file'
	start.test(test.name, wpp.year)
	tfr <- bayesTFR:::read.UNtfr(wpp.year)
	stopifnot(length(dim(tfr$data.object$data))==2)
	stopifnot(dim(tfr$data.object$data)[1] > 150)
	stopifnot(is.element('last.observed', colnames(tfr$data.object$data)))
	stopifnot(length(tfr$data.object$replaced) == 0)
	stopifnot(length(tfr$data.object$added) == 0)
	test.ok(test.name)
}

test.load.UNtfr.and.my.tfr.file <- function() {
	# read the UN TFR input file for WPP 2019
	test.name <- 'loading UN TFR file and my_tfr_file'
	start.test(test.name)
	my.tfr.file <- file.path(find.package("bayesTFR"), 'extdata', 'my_tfr_template.txt')
	tfr <- bayesTFR:::read.UNtfr(2019, my.tfr.file=my.tfr.file)
	stopifnot(length(dim(tfr$data.object$data))==2)
	stopifnot(length(dim(tfr$suppl.data.object$data))==2)
	stopifnot(dim(tfr$data.object$data)[1] == 249)
	stopifnot(dim(tfr$suppl.data.object$data)[1] == 104)
	stopifnot(is.element('last.observed', colnames(tfr$data.object$data)))
	stopifnot(length(tfr$data.object$replaced) == 1)
	stopifnot(length(tfr$data.object$added) == 0)
	stopifnot(length(tfr$suppl.data.object$replaced) == 0)
	stopifnot(length(tfr$suppl.data.object$added) == 1)
	test.ok(test.name)
}

test.load.UNlocations <- function(wpp.year=2012) {
	test.name <- 'loading WPP location file'
	start.test(test.name, wpp.year)
	tfr <- suppressWarnings(bayesTFR:::read.UNtfr(wpp.year)) # if wpp.year=2008, there are warnings about non-existent tfr_supplemental dataset
	locs <- bayesTFR:::read.UNlocations(tfr$data.object$data, wpp.year) # this could give warnings if there are duplicates in UNlocations
	stopifnot(length(dim(locs$loc_data)) == 2)
	stopifnot(all(is.element(c('country_code', 'include_code'), colnames(locs$loc_data))))
	stopifnot(dim(locs$loc_data)[1] > 200)
	stopifnot(all(is.element(intersect(c(0,1,2), locs$loc_data[,'include_code']), c(0,1,2))))
	test.ok(test.name)
	
	test.name <- 'loading WPP location file with my.locations.file'
	start.test(test.name, wpp.year)
	new.locations <- data.frame(country_code=9999, name='my location', reg_code=9999, area_code=8888, reg_name='my region', area_name='my area', location_type=4)
	f <- tempfile()
	write.table(new.locations, file=f, sep='\t', row.names=FALSE)
	mylocs <- bayesTFR:::read.UNlocations(tfr$data.object$data, wpp.year, my.locations.file=f)
	# stopifnot(dim(mylocs$loc_data)[1] == dim(locs$loc_data)[1]+1) # has one country more
	# stopifnot(is.element(9999, mylocs$loc_data$country_code))
	e <- new.env()
	do.call("data", list("UNlocations", package=paste0("wpp", wpp.year), envir=e))
	# this for some reason causes a warning "‘match’ requires vector arguments"
	#data("UNlocations", package=paste0("wpp", wpp.year), envir=e) 
	my.locations <- e$UNlocations[1:100,]
	my.locations[which(my.locations$location_type == 4)[1],'area_code'] <- 123456
	write.table(my.locations, file=f, sep='\t', row.names=FALSE)
	mylocs <- bayesTFR:::read.UNlocations(tfr$data.object$data, wpp.year, my.locations.file=f)
	stopifnot(is.element(123456, mylocs$loc_data$area_code))
	test.ok(test.name)
	unlink(f)
}

test.create.tfr.matrix <- function(wpp.year=2008) {
	test.name <- 'creating TFR matrix'
	start.test(test.name, wpp.year)
	tfr <- bayesTFR:::read.UNtfr(wpp.year)
	locs <- bayesTFR:::read.UNlocations(tfr$data.object$data, wpp.year)
	tfr.and.regions <- bayesTFR:::get.TFRmatrix.and.regions(tfr$data.object$data, locs$loc_data, 
												present.year=2009)
	tfr.matrix <- tfr.and.regions$tfr_matrix
	stopifnot(dim(tfr.matrix)[1] == 12)
	stopifnot(rownames(tfr.matrix)[12] == '2008')
	test.ok(test.name)
}

test.run.mcmc.simulation <- function(compression='None', wpp.year = 2019) {
	sim.dir <- tempfile()

	# run MCMC
	test.name <- 'running Phase II MCMC'
	start.test(test.name, wpp.year)
	m <- run.tfr.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, start.year=1950, 
	                  compression.type=compression, wpp.year = wpp.year)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 5)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 5)
	stopifnot(bayesTFR:::tfr.set.identical(m, get.tfr.mcmc(sim.dir), include.output.dir=FALSE))
	test.ok(test.name)

	# continue MCMC
	test.name <- 'continuing Phase II MCMC'
	start.test(test.name, wpp.year)
	m <- continue.tfr.mcmc(iter=5, output.dir=sim.dir)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 10)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 10)
	stopifnot(!is.element(900, m$meta$regions$country_code)) # 'World' should not be included
	test.ok(test.name)

	# run MCMC for an aggregation
	test.name <- 'running Phase II MCMC for extra areas'
	start.test(test.name, wpp.year)
	data.dir <- file.path(find.package("bayesTFR"), 'extdata')
	m <- run.tfr.mcmc.extra(sim.dir=sim.dir, 
			my.tfr.file=file.path(data.dir, 'my_tfr_template.txt'), burnin=0)
	stopifnot(is.element(900, m$meta$regions$country_code)) # 'World' should be included
	test.ok(test.name)

	test.name <- 'running Phase III MCMC'
	start.test(test.name, wpp.year)
	m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=20, thin=1, nr.chains=2,  compression.type=compression)
	stopifnot(m3$mcmc.list[[1]]$finished.iter == 20)
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 40)
	stopifnot(bayesTFR:::tfr.set.identical(m3, get.tfr3.mcmc(sim.dir), include.output.dir=FALSE))
	test.ok(test.name)

	# continue MCMC
	test.name <- 'continuing Phase III MCMC'
	start.test(test.name, wpp.year)
	m3 <- continue.tfr3.mcmc(sim.dir=sim.dir, iter=5)
	stopifnot(m3$mcmc.list[[1]]$finished.iter == 25)
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 50)
	test.ok(test.name)

	# run prediction
	test.name <- 'running projections with classic AR(1)'
	start.test(test.name, wpp.year)
	pred <- tfr.predict(m, burnin=0, use.tfr3=FALSE, rho=NULL, sigmaAR1=NULL, verbose=FALSE)
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 10)
	stopifnot(is.na(pred$thin3))
	stopifnot(!is.element(903, pred$mcmc.set$regions$country_code))
	test.ok(test.name)
	
	rho <- pred$rho
	sigma <- pred$sigmaAR1
	mu <- pred$mu
	
	test.name <- 'running projections with BHM for phase III'
	start.test(test.name, wpp.year)
	pred <- tfr.predict(m, burnin=0, use.tfr3=TRUE, burnin3=5, verbose=FALSE, replace.output=TRUE)
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 10)
	stopifnot(pred$thin3 == 4) 
	stopifnot(!is.element(903, pred$mcmc.set$regions$country_code))
	test.ok(test.name)
	npred <- dim(pred$tfr_matrix_reconstructed)[2]

	test.name <- 'running projections with correlation'
	start.test(test.name, wpp.year)
	# stored outside of sim.dir in order not to overwrite the projections above
	cor.dirs <- c(tempfile(), tempfile())
	cpreds <- lapply(cor.dirs, function(d) tfr.predict(m, burnin=0, use.tfr3=TRUE, burnin3=5, use.correlation=TRUE,
	                                                   seed=1, output.dir=d, verbose=FALSE))
	stopifnot(summary(cpreds[[1]])$nr.traj == 10)
	stopifnot(identical(cpreds[[1]]$quantiles, cpreds[[2]]$quantiles)) # reproducible with seed
	stopifnot(min(cpreds[[1]]$quantiles, na.rm=TRUE) >= 0.5) # min.tfr
	unlink(cor.dirs, recursive=TRUE)
	test.ok(test.name)
	
	# run MCMC for another aggregation
	test.name <- 'running projections on extra areas'
	start.test(test.name, wpp.year)
	m <- run.tfr.mcmc.extra(sim.dir=sim.dir, countries=903, burnin=0)
	# run prediction only for the area 903
	pred <- tfr.predict.extra(sim.dir=sim.dir, verbose=FALSE)
	stopifnot(is.element(903, pred$mcmc.set$meta$regions$country_code))
	stopifnot(dim(pred$tfr_matrix_reconstructed)[2] == npred+1)
	stopifnot(!is.null(bayesTFR:::get.trajectories(pred, 903)$trajectories))
	stopifnot(pred$use.tfr3) 
	test.ok(test.name)

	test.name <- 'estimating AR(1) parameters'
	start.test(test.name, wpp.year)
	ar1pars <- get.ar1.parameters(mu, m$meta)
	stopifnot(rho==ar1pars$rho)
	stopifnot(sigma==ar1pars$sigmaAR1)
	test.ok(test.name)

	test.name <- 'shifting the median'
	start.test(test.name, wpp.year)
	projs <- summary(pred, country='Uganda')$projections
	tfr.traj.shift(sim.dir, country='Uganda', shift=1.5, from=2051, to=2080)
	shifted.pred <- get.tfr.prediction(sim.dir)
	shifted.projs <- summary(shifted.pred, country='Uganda')$projections
	stopifnot(all(projs[8:13,c(1,3:dim(projs)[2])]+1.5 == shifted.projs[8:13,c(1,3:dim(projs)[2])]))
	stopifnot(all(projs[c(1:7, 14:17),c(1,3:dim(projs)[2])] == shifted.projs[c(1:7, 14:17),c(1,3:dim(projs)[2])]))
	test.ok(test.name)

	test.name <- 'resetting the median'
	start.test(test.name, wpp.year)
	shifted.pred <- tfr.traj.shift(sim.dir, country='Uganda', reset = TRUE)
	shifted.projs <- summary(shifted.pred, country='Uganda')$projections
	stopifnot(all(projs[,c(1,3:dim(projs)[2])] == shifted.projs[,c(1,3:dim(projs)[2])]))
	test.ok(test.name)

	test.name <- 'setting the median'
	start.test(test.name, wpp.year)
	expert.values <- c(2.3, 2.4, 2.4)
	cobj <- get.country.object('Uganda', m$meta)
	shift <- expert.values - pred$quantiles[cobj$index, '0.5',2:4]
	mod.pred <- tfr.median.set(sim.dir, country='Uganda', values=expert.values, years=2024)
	mod.projs <- summary(mod.pred, country='Uganda')$projections
	stopifnot(all(mod.projs[2:4, c(1,3:dim(projs)[2])]==projs[2:4, c(1,3:dim(projs)[2])]+shift))
	stopifnot(all(mod.projs[c(1,5:17), c(1,3:dim(projs)[2])]==projs[c(1,5:17), c(1,3:dim(projs)[2])]))
	test.ok(test.name)
	
	test.name <- 'setting the mean'
	start.test(test.name, wpp.year)
	expert.values <- c(2.3, 2.4, 2.4)
	cobj <- get.country.object('Uganda', m$meta)
	shift <- expert.values - pred$traj.mean.sd[cobj$index, 1, 2:4]
	tfr.shift.reset(sim.dir, countries = "Uganda") # reset first
	mod.pred <- tfr.mean.set(sim.dir, country='Uganda', values=expert.values, years=2024)
	mod.projs <- summary(mod.pred, country='Uganda')$projections
	stopifnot(all(mod.projs[2:4, c(1,3:dim(projs)[2])]==projs[2:4, c(1,3:dim(projs)[2])]+shift))
	stopifnot(all(mod.projs[c(1,5:17), c(1,3:dim(projs)[2])]==projs[c(1,5:17), c(1,3:dim(projs)[2])]))
	test.ok(test.name)
	
	test.name <- 'shifting medians to WPP'
	tfr.shift.prediction.to.wpp(sim.dir)
	shifted.pred <- get.tfr.prediction(sim.dir)
	shifted.projs <- summary(shifted.pred, country='Niger')$projections
	shifted.projs.med <- data.table::data.table(shifted.projs)[, year := as.integer(rownames(shifted.projs))]
	tfr.shift.prediction.to.wpp(sim.dir, stat = "mean")
	shifted.pred <- get.tfr.prediction(sim.dir)
	shifted.projs <- summary(shifted.pred, country='Niger')$projections
	shifted.projs.mean <- data.table::data.table(shifted.projs)[, year := as.integer(rownames(shifted.projs))]
	
	e <- new.env()
	data("tfrprojMed", package = paste0("wpp", wpp.year), envir = e)
	wpptfr <- data.table::data.table(e$tfrprojMed)
	wpptfrl <- data.table::melt(wpptfr, id.vars = c("country_code", "name"), variable.name = "period")
	wpptfrl <- wpptfrl[, year := as.integer(substr(period, 1,4)) + 3][name == "Niger"]
	dat <- merge(wpptfrl, shifted.projs.med[, c("year", "50%"), with = FALSE], by = "year")
	dat <- merge(dat, shifted.projs.mean[, c("year", "mean"), with = FALSE], by = "year")
	stopifnot(all.equal(dat$value, dat[["50%"]]))
	stopifnot(all.equal(dat$value, dat[["mean"]]))
	stopifnot(!is.null(shifted.pred$traj.shift))
	stopifnot(length(shifted.pred$traj.shift) == nrow(get.countries.table(shifted.pred)))
	test.ok(test.name)
	
	test.name <- 'resetting all countries'
	tfr.shift.reset(sim.dir)
	new.pred <- get.tfr.prediction(sim.dir)
	stopifnot(is.null(new.pred$traj.shift))
	test.ok(test.name)
	
	unlink(sim.dir, recursive=TRUE)
}

test.thinned.simulation <- function(compression='None', wpp.year = 2019) {
	sim.dir <- tempfile()
	# run MCMC
	test.name <- 'running thinned Phase II MCMC'
	start.test(test.name, wpp.year)
	m <- run.tfr.mcmc(iter=10, nr.chains=2, output.dir=sim.dir, thin=2, compression.type=compression,
	                  wpp.year = wpp.year)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 10)
	stopifnot(m$mcmc.list[[1]]$length == 6)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 20)
	stopifnot(get.stored.mcmc.length(m$mcmc.list, burnin=4) == 6)
	test.ok(test.name)

	# continue MCMC
	test.name <- 'continuing thinned Phase II MCMC'
	start.test(test.name, wpp.year)
	m <- continue.tfr.mcmc(iter=10, output.dir=sim.dir)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 20)
	stopifnot(m$mcmc.list[[1]]$length == 11)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 40)
	stopifnot(get.stored.mcmc.length(m$mcmc.list, burnin=4) == 16)
	test.ok(test.name)

	# run MCMC for an aggregation
	test.name <- 'running thinned MCMC for extra areas'
	start.test(test.name, wpp.year)
	data.dir <- file.path(find.package("bayesTFR"), 'extdata')
	m <- run.tfr.mcmc.extra(sim.dir=sim.dir, my.tfr.file=file.path(data.dir, 'my_tfr_template.txt'), burnin=0)
	stopifnot(is.element(900, m$meta$regions$country_code)) # 'World' should be included
	test.ok(test.name)

	test.name <- 'running thinned Phase III MCMC'
	start.test(test.name, wpp.year)
	m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=20, nr.chains=3, thin=4, compression.type=compression)
	stopifnot(m3$mcmc.list[[1]]$finished.iter == 20)
	stopifnot(m3$mcmc.list[[1]]$length == 6)
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 60)
	stopifnot(get.stored.mcmc.length(m3$mcmc.list, burnin=4) == 12)
	test.ok(test.name)

	# continue MCMC
	test.name <- 'continuing thinned Phase III MCMC'
	start.test(test.name, wpp.year)
	m3 <- continue.tfr3.mcmc(sim.dir=sim.dir, iter=5)
	stopifnot(m3$mcmc.list[[1]]$finished.iter == 25)
	stopifnot(m3$mcmc.list[[1]]$length == 7)
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 75)
	stopifnot(get.stored.mcmc.length(m3$mcmc.list, burnin=4) == 15)
	test.ok(test.name)

	# run prediction
	test.name <- 'running thinned projections'
	start.test(test.name, wpp.year)
	pred <- tfr.predict(m, burnin=5, burnin3=3, verbose=FALSE)
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 16) # 2x8
	stopifnot(pred$thin3 == 4)
	stopifnot(pred$mcmc.set$mcmc.list[[1]]$finished.iter == 16)
	stopifnot(length(pred$mcmc.set$mcmc.list) == 1)
	npred <- dim(pred$tfr_matrix_reconstructed)[2]
	test.ok(test.name)

	test.name <- 'running thinned projections on extra areas'
	start.test(test.name, wpp.year)
	m <- run.tfr.mcmc.extra(sim.dir=sim.dir, countries=903, burnin=5)
	# run prediction only for the area 903
	pred <- tfr.predict.extra(sim.dir=sim.dir, verbose=FALSE)
	stopifnot(dim(pred$tfr_matrix_reconstructed)[2] == npred+1)
	test.ok(test.name)

	test.name <- 'plotting DL curves with thinned MCMC'
	start.test(test.name, wpp.year)
	filename <- tempfile()
	png(filename=filename)
	DLcurve.plot(m, 903, burnin=5, nr.curves=5)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)

	test.name <- 'plotting TFR trajectories with thinned MCMC'
	start.test(test.name, wpp.year)
	filename <- tempfile()
	png(filename=filename)
	tfr.trajectories.plot(pred, 900, nr.traj=5, pi=c(70,65))
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)

	test.name <- 'getting Phase II parameter traces with thinned MCMC'
	start.test(test.name, wpp.year)
	traces <- get.tfr.parameter.traces(m$mcmc.list, burnin=5, 
					thinning.index=c(1, 3, 10, 15))
	stopifnot(nrow(traces)==4)
	test.ok(test.name)
	
	test.name <- 'getting Phase III parameter traces with thinned MCMC'
	start.test(test.name, wpp.year)
	m3 <- get.tfr3.mcmc(sim.dir)
	traces <- get.tfr3.parameter.traces(m3$mcmc.list, burnin=10, 
					thinning.index=c(1, 3, 5, 10))
	stopifnot(nrow(traces)==4)
	test.ok(test.name)

	test.name <- 'plotting Phase II parameter density'
	start.test(test.name, wpp.year)
	filename <- tempfile()
	png(filename=filename)
	tfr.pardensity.plot(m, burnin=10)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
	
	test.name <- 'plotting Phase III parameter density'
	start.test(test.name, wpp.year)
	filename <- tempfile()
	png(filename=filename)
	tfr3.pardensity.plot(m3, burnin=10)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)

	unlink(sim.dir, recursive=TRUE)
}

test.run.mcmc.simulation.auto <- function() {
	sim.dir <- tempfile()
	# run MCMC
	test.name <- 'running auto Phase II MCMC'
	start.test(test.name)
	m <- run.tfr.mcmc(iter='auto', output.dir=sim.dir,
					auto.conf=list(iter=10, iter.incr=5, max.loops=3, nr.chains=2, thin=1, burnin=5))
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 40)
	test.ok(test.name)

	test.name <- 'continuing auto Phase II MCMC'
	start.test(test.name)
	m <- continue.tfr.mcmc(iter='auto', output.dir=sim.dir, auto.conf=list(max.loops=2))
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 60)
	test.ok(test.name)
	
	test.name <- 'running auto Phase III MCMC'
	start.test(test.name)
	m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter='auto', thin=1,
					auto.conf=list(iter=10, iter.incr=5, max.loops=3, nr.chains=2, thin=1, burnin=5))
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 40)
	test.ok(test.name)

	test.name <- 'continuing auto Phase III MCMC'
	start.test(test.name)
	m3 <- continue.tfr3.mcmc(sim.dir=sim.dir, iter='auto', auto.conf=list(max.loops=2))
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 60)
	test.ok(test.name)

	unlink(sim.dir, recursive=TRUE)
}

test.run.mcmc.simulation.auto.parallel <- function() {
	sim.dir <- tempfile()
	# run MCMC
	test.name <- 'running auto Phase II MCMC in parallel'
	start.test(test.name)
	m <- run.tfr.mcmc(iter='auto', output.dir=sim.dir, parallel=TRUE, cltype='SOCK',
					auto.conf=list(iter=10, iter.incr=5, max.loops=3, nr.chains=2, thin=1, burnin=5))
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 40)
	test.ok(test.name)

	test.name <- 'continuing auto Phase II MCMC in parallel'
	start.test(test.name)
	m <- continue.tfr.mcmc(iter='auto', output.dir=sim.dir, auto.conf=list(max.loops=2), parallel=TRUE, cltype='SOCK')
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 60)
	test.ok(test.name)
	
	test.name <- 'running auto Phase III MCMC in parallel'
	start.test(test.name)
	m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter='auto', thin=1, parallel=TRUE, cltype='SOCK',
					auto.conf=list(iter=10, iter.incr=5, max.loops=3, nr.chains=2, thin=1, burnin=5))
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 40)
	test.ok(test.name)

	test.name <- 'continuing auto Phase III MCMC in parallel'
	start.test(test.name)
	m3 <- continue.tfr3.mcmc(sim.dir=sim.dir, iter='auto', auto.conf=list(max.loops=2), parallel=TRUE, cltype='SOCK' )
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 60)
	test.ok(test.name)

	test.name <- 'running auto Phase II MCMC in parallel with ClusterOptions'
	start.test(test.name)
	#snow::setDefaultClusterOptions(type='SOCK')
	m <- run.tfr.mcmc(iter='auto', output.dir=sim.dir, parallel=TRUE, replace.output=TRUE,
					auto.conf=list(iter=10, iter.incr=5, max.loops=3, nr.chains=2, thin=1, burnin=5))
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 40)
	test.ok(test.name)

	unlink(sim.dir, recursive=TRUE)
}

test.imputation <- function() {
	sim.dir <- tempfile()

	# run MCMC
	test.name <- 'running MCMC with missing values'
	start.test(test.name)
	my.tfr.file <- file.path(find.package('bayesTFR'), 'extdata', 'UN2010_last_obs.txt')
	m <- run.tfr.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, my.tfr.file=my.tfr.file, wpp.year=2010, present.year=2010)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 5)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 5)
	stopifnot(bayesTFR:::tfr.set.identical(m, get.tfr.mcmc(sim.dir), include.output.dir=FALSE))
	# some countries are not DL because of the missing data
	# This was the case in UN2008 but not in UN2010
	# stopifnot(length(get.countries.index(m$meta)) != get.nr.countries(m$meta))
	
	m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=10, nr.chains=1, thin=1, my.tfr.file=my.tfr.file)
	stopifnot(m3$mcmc.list[[1]]$finished.iter == 10)
	stopifnot(get.total.iterations(m3$mcmc.list, 0) == 10)
	stopifnot(bayesTFR:::tfr.set.identical(m3, get.tfr3.mcmc(sim.dir), include.output.dir=FALSE))
	test.ok(test.name)
	
	test.name <- 'running projections with imputation'
	start.test(test.name)
	pred <- tfr.predict(m, burnin=0, burnin3=3, verbose=FALSE, seed = 1)
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 5)
	stopifnot(pred$impute.stat == "median")
	test.ok(test.name)

	test.name <- 'running projections with mean imputation'
	start.test(test.name)
	pred.mean <- tfr.predict(m, burnin=0, burnin3=3, verbose=FALSE, impute.stat = "mean", seed = 1,
	                         output.dir = file.path(sim.dir, "pred_mean"))
	stopifnot(pred.mean$impute.stat == "mean")
	# imputed values differ from the median-imputed ones, observed ones do not
	isobs <- !is.na(m$meta$tfr_matrix_observed)
	stopifnot(all.equal(pred$tfr_matrix_reconstructed[isobs], pred.mean$tfr_matrix_reconstructed[isobs]))
	stopifnot(any(pred$tfr_matrix_reconstructed[!isobs] != pred.mean$tfr_matrix_reconstructed[!isobs], na.rm = TRUE))
	test.ok(test.name)

	test.name <- 'plotting imputed TFR trajectories'
	start.test(test.name)
	filename <- tempfile()
	png(filename=filename)
	tfr.trajectories.plot(pred, 'Eritrea', pi=c(90, 54))
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)

	test.name <- 'creating parameter maps with imputation'
	filename <- tempfile()
	tfr.map(pred, device='png', par.name='Triangle_c4', device.args=list(filename=filename))
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
	
	unlink(sim.dir, recursive=TRUE)
}

test.existing.simulation <- function() {
	test.name <- 'retrieving Phase II MCMC results'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	m <- get.tfr.mcmc(sim.dir, low.memory=FALSE, burnin=25, chain.ids=1)
	stopifnot(length(m$mcmc.list)==1)
	stopifnot(dim(m$mcmc.list[[1]]$traces)[1]==35)
	test.ok(test.name)
}

test.DLcurve <- function() {
	test.name <- 'plotting DL curves'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	m <- get.tfr.mcmc(sim.dir)
	filename <- tempfile()
	png(filename=filename)
	DLcurve.plot(m, 'Burkina Faso')
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
	test.name <- 'obtaining DL curves and DL sigma'
	start.test(test.name)
	tfr <- seq(1, 8, length=100)
	dl <- tfr.country.dlcurves(tfr, m, "Nigeria", burnin=10)
	stopifnot(all(dim(dl)==c(50,100)))
	dls <- tfr.country.dlcurves(tfr, m, "Nigeria", burnin=0, return.sigma=TRUE)
	stopifnot(all(dim(dls$sigma)==c(60,100)))
	# world distribution
	dlw <- tfr.world.dlcurves(tfr, m, countryUc="Nigeria")
	stopifnot(all(dim(dlw)==c(60,100)))
	# median of the world DL in the TFR range of 3-4 is smaller than the country-specific median in that range
	# visual check:
	# DLcurve.plot(m, 'Nigeria')
	# lines(tfr, apply(dlw, 2, median))
	stopifnot(all(apply(dlw[, tfr > 3 & tfr < 4], 2, median) < apply(dls$dl[, tfr > 3 & tfr < 4], 2, median)))
	test.ok(test.name)
}

test.TFRtrajectories <- function() {
	test.name <- 'plotting TFR trajectories'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	pred <- get.tfr.prediction(sim.dir=sim.dir)
	filename <- tempfile()
	png(filename=filename)
	tfr.trajectories.plot(pred, 'Australia')
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)

	test.name <- 'tabulating TFR trajectories'
	start.test(test.name)
	t <- tfr.trajectories.table(pred, 'Australia', pi=c(90, 80, 70))
	stopifnot(all(dim(t) == c(30, 9)))
	test.ok(test.name)
}

test.plot.all <- function() {
	test.name <- 'plotting TFR trajectories and DL curves for all countries'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	pred <- get.tfr.prediction(sim.dir=sim.dir)
	mc <- get.tfr.mcmc(sim.dir)
	dir <- tempfile()
	tfr.trajectories.plot.all(pred, output.dir=dir, main='XXX trajs')
	trajf <- length(list.files(dir, pattern='png$', full.names=FALSE))
	DLcurve.plot.all(mc, output.dir=dir, main='DL XXX', output.type='jpeg')
	dlf <- length(list.files(dir, pattern='jpeg$', full.names=FALSE))
	unlink(dir, recursive=TRUE)
	stopifnot(trajf == get.nr.countries(mc$meta))
	stopifnot(dlf == length(mc$meta$id_DL))
	test.ok(test.name)
}


test.plot.density <- function() {
	test.name <- 'plotting parameter density'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	pred <- get.tfr.prediction(sim.dir=sim.dir)
	filename <- tempfile()
	png(filename=filename)
	tfr.pardensity.cs.plot('Ireland', pred)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
}

test.plot.map <- function() {
	test.name <- 'creating TFR maps via rworldmap'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	pred <- get.tfr.prediction(sim.dir=sim.dir)
	filename <- tempfile()
	tfr.map(pred, year=2043, device='png', device.args=list(filename=filename))
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
	
	test.name <- 'creating parameter maps'
	filename <- tempfile()
	tfr.map(pred, year=1985, device='png', par.name='gamma_2', device.args=list(filename=filename))
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
	
	test.name <- 'creating lambda maps'
	filename <- tempfile()
	tfr.map(pred, device='png', par.name='lambda', quantile=0.7, 
			device.args=list(filename=filename), numCats=20, catMethod="pretty")
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
	
	test.name <- 'creating TFR maps using ggplot2'
	filename <- paste0(tempfile(), ".png")
	tfr.ggmap(pred, file.name = filename)
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	tfr.ggmap(pred, same.scale = TRUE, file.name = filename)
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	tfr.ggmap(pred, same.scale = TRUE, year = 2100, file.name = filename)
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)
}
	
test.get.parameter.traces <- function() {
	test.name <- 'getting parameter traces'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	m <- get.tfr.mcmc(sim.dir, low.memory=TRUE)
	traces <- get.tfr.parameter.traces(m$mcmc.list, burnin=15, 
					thinning.index=c(4, 25, 29))
	stopifnot(nrow(traces)==3)
	m.check <- get.tfr.mcmc(sim.dir, low.memory=FALSE, burnin=15)
	stopifnot(traces[1,'chi']==m.check$mcmc.list[[1]]$traces[4,'chi'])
	#stopifnot(all(traces[c(2,3),'chi']==m.check$mcmc.list[[2]]$traces[c(10,14),'chi'])) # in case of two chains
	stopifnot(all(traces[c(2,3),'chi']==m.check$mcmc.list[[1]]$traces[c(25,29),'chi']))
	
	m.check <- get.tfr.mcmc(sim.dir, low.memory=FALSE, burnin=30)
	traces <- get.tfr.parameter.traces(m$mcmc.list, burnin=30, thin=8)
	stopifnot(nrow(traces)==4)
	stopifnot(traces[2,'psi']==m.check$mcmc.list[[1]]$traces[9,'psi'])
	#stopifnot(traces[4,'psi']==m.check$mcmc.list[[2]]$traces[10,'psi'])
	stopifnot(traces[4,'psi']==m.check$mcmc.list[[1]]$traces[25,'psi'])
	test.ok(test.name)
}

test.median.adjust <- function() {
	test.name <- 'adjusting median'
	start.test(test.name)
	sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
	m <- get.tfr.mcmc(sim.dir)
	pred.dir <- tempfile()
	pred <- tfr.predict(m, burnin=0, output.dir=pred.dir, nr.traj=10, save.as.ascii=0, verbose=FALSE, use.tfr3=FALSE)
	country.obj1 <- get.country.object('Kenya', m$meta)
	country.obj2 <- get.country.object('Mongolia', m$meta)
	new.pred <- tfr.median.adjust(pred.dir, countries=c('Kenya', 'Mongolia'))
	orig.median1 <- get.median.from.prediction(new.pred, country.obj1$index, country.obj1$code, adjusted=FALSE)
	new.median1 <- get.median.from.prediction(new.pred, country.obj1$index, country.obj1$code, adjusted=TRUE)
	orig.median2 <- get.median.from.prediction(new.pred, country.obj2$index, country.obj2$code, adjusted=FALSE)
	new.median2 <- get.median.from.prediction(new.pred, country.obj2$index, country.obj2$code, adjusted=TRUE)
	stopifnot(sum(orig.median1==new.median1)==1) # only the present year should be equal
	stopifnot(sum(orig.median2==new.median2)==1)
	test.ok(test.name)

	test.name <- 'plotting adjusted TFR trajectories'
	start.test(test.name)
	filename <- tempfile()
	png(filename=filename)
	tfr.trajectories.plot(new.pred, 'Kenya', adjusted.only=FALSE)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	test.ok(test.name)

	test.name <- 'writing summary files'
	start.test(test.name)
	write.projection.summary(sim.dir, adjusted=FALSE, output.dir=pred.dir)
	write.projection.summary(sim.dir, adjusted=TRUE, output.dir=pred.dir)
	test.ok(test.name)
	unlink(pred.dir)
}

test.shift.special.cases <- function() {
	# work on a copy of the example simulation
	tmp.dir <- tempfile()
	dir.create(tmp.dir)
	on.exit(unlink(tmp.dir, recursive=TRUE))
	file.copy(file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output'), tmp.dir, recursive=TRUE)
	sim.dir <- file.path(tmp.dir, 'bayesTFR.output')
	pred <- get.tfr.prediction(sim.dir)
	cobj <- get.country.object('Australia', pred$mcmc.set$meta)
	pred.years <- as.numeric(dimnames(pred$quantiles)[[3]])
	get.shift <- function() get.tfr.shift(cobj$code, get.tfr.prediction(sim.dir))

	test.name <- 'shifts that sum to zero'
	start.test(test.name)
	tfr.traj.shift(sim.dir, 'Australia', shift=0.1, from=2023, to=2028)
	tfr.traj.shift(sim.dir, 'Australia', shift=-0.1, from=2033, to=2038)
	should.be <- rep(0, length(pred.years))
	should.be[pred.years %in% c(2023, 2028)] <- 0.1
	should.be[pred.years %in% c(2033, 2038)] <- -0.1
	stopifnot(isTRUE(all.equal(get.shift(), should.be)))
	# undoing the shift in each period should remove it
	tfr.traj.shift(sim.dir, 'Australia', shift=-0.1, from=2023, to=2028)
	tfr.traj.shift(sim.dir, 'Australia', shift=0.1, from=2033, to=2038)
	stopifnot(is.null(get.shift()))
	# setting medians and means
	should.be <- c(0, 0.25, -0.25, rep(0, length(pred.years)-3))
	medians <- pred$quantiles[cobj$index, '0.5', 2:3]
	means <- pred$traj.mean.sd[cobj$index, 1, 2:3]
	for(func in c('tfr.median.set', 'tfr.mean.set', 'tfr.median.set.all', 'tfr.mean.set.all')) {
		values <- (if(grepl('median', func)) medians else means) + c(0.25, -0.25)
		do.call(func, list(sim.dir, 'Australia', values=values, years=pred.years[2:3]))
		stopifnot(isTRUE(all.equal(get.shift(), should.be)))
		tfr.shift.reset(sim.dir, countries='Australia')
		stopifnot(is.null(get.shift()))
	}
	test.ok(test.name)

	test.name <- 'resetting a subset of years'
	start.test(test.name)
	# country without a shift
	tfr.traj.shift(sim.dir, 'Australia', reset=TRUE, from=2023, to=2028)
	stopifnot(is.null(get.shift()))
	# country with a shift
	tfr.traj.shift(sim.dir, 'Australia', shift=0.1)
	tfr.traj.shift(sim.dir, 'Australia', reset=TRUE, from=2023, to=2028)
	stopifnot(isTRUE(all.equal(get.shift(), ifelse(pred.years <= 2028, 0, 0.1))))
	test.ok(test.name)

	test.name <- 'setting medians and means to missing values'
	start.test(test.name)
	orig.shift <- get.shift()
	for(func in c('tfr.median.set', 'tfr.mean.set', 'tfr.median.set.all', 'tfr.mean.set.all')) {
		res <- try(do.call(func, list(sim.dir, 'Australia', values=c(NA, 2), years=pred.years[2:3])), silent=TRUE)
		stopifnot(inherits(res, 'try-error') && grepl('must not contain missing values', res))
		stopifnot(identical(get.shift(), orig.shift)) # nothing changed on disk
	}
	test.ok(test.name)
}

test.estimate.mcmc.with.suppl.data <- function() {
	sim.dir <- tempfile()
   	# run MCMC
    test.name <- 'estimating MCMC using supplemental data'
    start.test(test.name)
    m <- run.tfr.mcmc(nr.chains=1, iter=30, thin=1, output.dir=sim.dir, start.year=1750, seed=1)
    stopifnot(length(m$meta$suppl.data$regions$country_code) == 103)
	stopifnot(all(dim(m$meta$suppl.data$tfr_matrix) == c(40, 103)))
    test.ok(test.name)
        
	# continue MCMC
	test.name <- 'continuing MCMC with supplemental data'
	start.test(test.name)
	m <- continue.tfr.mcmc(iter=10, output.dir=sim.dir)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 40)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 40)
	stopifnot(!is.element(900, m$meta$regions$country_code)) # 'World' should not be included
	test.ok(test.name)
        
	# run MCMC for an aggregation
	test.name <- 'estimating MCMC for extra areas with supplemental data'
	start.test(test.name)
	data.dir <- file.path(find.package("bayesTFR"), 'extdata')
	m <- run.tfr.mcmc.extra(sim.dir=sim.dir, 
                            my.tfr.file=file.path(data.dir, 'my_tfr_template.txt'), burnin=0, verbose=TRUE)
	stopifnot(is.element(900, m$meta$regions$country_code)) # 'World' should be included
	stopifnot(is.element(900, m$meta$suppl.data$regions$country_code))
	test.ok(test.name)
        
	# run prediction
	test.name <- 'running projections for simulation with supplemental data'
	start.test(test.name)
	pred <- tfr.predict(m, burnin=10, verbose=FALSE, save.as.ascii=0, rho=NULL, sigmaAR1=NULL, use.tfr3=FALSE)
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 30)
	stopifnot(!is.element(903, pred$mcmc.set$regions$country_code))
	npred <- dim(pred$tfr_matrix_reconstructed)[2]
	test.ok(test.name)
	unlink(sim.dir, recursive=TRUE)
}

test.subnational.predictions <- function() {
  sim.dir <- tempfile()
  test.name <- 'predicting subnational TFR'
  start.test(test.name)
  
  my.subtfr.file <- file.path(find.package("bayesTFR"), 'extdata', 'subnational_tfr_template.txt')
  nat.dir <- file.path(find.package("bayesTFR"), "ex-data", "bayesTFR.output")
  
  # Subnational projections for Australia and Canada; start 1 time period before national projections
  preds <- tfr.predict.subnat(c(36, 124), my.tfr.file=my.subtfr.file,
                              sim.dir=nat.dir, output.dir=sim.dir, start.year=2011)
  stopifnot(all(names(preds) %in% c("36", "124")))
  stopifnot(nrow(get.countries.table(preds[["36"]]))==8)
  filename <- tempfile()
  pdf(file=filename)
  tfr.trajectories.plot(preds[["36"]], "Queensland")
  tfr.trajectories.plot(preds[["124"]], "Quebec")
  dev.off()
  size <- file.info(filename)['size']
  unlink(filename)
  stopifnot(size > 0)
  unlink(sim.dir, recursive=TRUE)
  
  # Subnational projections for Canada; start year after the start of national projections
  sim.dir <- tempfile()
  preds <- tfr.predict.subnat("Canada", my.tfr.file=my.subtfr.file,
                              sim.dir=nat.dir, output.dir=sim.dir, start.year=2018)
  stopifnot(all(names(preds) %in% c("124")))
  spred <- summary(preds[["124"]], "Quebec")
  stopifnot(min(spred$projection.years) == 2018)
  unlink(sim.dir, recursive=TRUE)
  
  # Subnational projections for Canada with one region (Alberta) having imputed values
  sim.dir <- tempfile()
  mytfr <- read.delim(my.subtfr.file, check.names = FALSE)
  mytfr[mytfr$country_code == 124 & mytfr$reg_code == 658, "last.observed"] <- 1999
  my.subtfr.file.mis <- tempfile()
  write.table(mytfr, file = my.subtfr.file.mis, row.names = FALSE, quote = FALSE, sep = "\t")
  preds <- tfr.predict.subnat("Canada", my.tfr.file=my.subtfr.file.mis,
                              sim.dir=nat.dir, output.dir=sim.dir, start.year=2013)
  obs <- preds[["124"]]$mcmc.set$meta$tfr_matrix_observed[,"658"]
  recon <- preds[["124"]]$tfr_matrix_reconstructed[,"658"]
  stopifnot(all(is.na(obs[c("2003", "2008")]))) # observed is NA
  stopifnot(all(!is.na(obs["1998"]))) # last observed non-NA 
  stopifnot(all(!is.na(recon[c("2003", "2008")]))) # missing values were reconstructed
  unlink(sim.dir, recursive=TRUE)
  unlink(my.subtfr.file.mis)
  
  # Subnational projections for all countries in the file
  sim.dir <- tempfile()
  preds <- tfr.predict.subnat(c(36, 218, 124), my.tfr.file=my.subtfr.file, sim.dir=nat.dir, 
                              output.dir=sim.dir, end.year=2050)
  stopifnot(length(preds) == 3)
  
  # Retrieve results for all countries
  preds <- get.regtfr.prediction(sim.dir)
  stopifnot(length(preds) == 3)
  t <- tfr.trajectories.table(preds[["218"]], "Bolivar")
  stopifnot(all(dim(t) == c(17, 7)))
  
  # Retrieve results for one country
  pred <- get.regtfr.prediction(sim.dir, 218)
  spred <- summary(pred, "Loja")
  stopifnot(max(spred$projection.years) == 2048)
  
  # Retrieve trajectories
  trajs <- get.tfr.trajectories(preds[["124"]], "Alberta")
  stopifnot(all(dim(trajs) == c(7, 30)))
  
  unlink(sim.dir, recursive=TRUE)
  
  # Annual subnational projections
  my.subtfr.file.annual <- tempfile()
  dat <- data.table::fread(my.subtfr.file) # load the data and save only the last time period, pretending this is a single year data point
  dat <- dat[, .(country_code, country, reg_code, name, `2008` = `2005-2010`)]
  data.table::fwrite(dat, file = my.subtfr.file.annual, sep = "\t") # save it
  
  sim.dir <- tempfile()
  preds <- tfr.predict.subnat(c(36, 218, 124), my.tfr.file=my.subtfr.file.annual, sim.dir=nat.dir, 
                              output.dir=sim.dir, start.year = 2009, end.year=2030, annual = TRUE)

  # Retrieve trajectories
  trajs <- get.tfr.trajectories(preds[["124"]], "Alberta")
  stopifnot(all(dim(trajs) == c(23, 30))) # from 2008 to 2030
  stopifnot(all(c(2021, 2029) %in% as.integer(rownames(trajs))))
  
  pred <- get.regtfr.prediction(sim.dir, 218)
  spred <- summary(pred, "Manabi")
  stopifnot(max(spred$projection.years) == 2030)
  
  t <- tfr.trajectories.table(preds[["124"]], "Ontario")
  stopifnot(max(as.integer(rownames(t))) == 2030)
  stopifnot(all(c(2009, 2014, 2029) %in% as.integer(rownames(t))))
  
  unlink(sim.dir, recursive=TRUE)
  unlink(my.subtfr.file.annual)
  
  test.ok(test.name)
  
}

test.reproduce.simulation <- function() {
    sim.dir <- tempfile()
    test.name <- 'reproducing simulation'
    start.test(test.name)
    seed <- 1234
    m1 <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, seed = seed)
    res1 <- summary(m1)$phase2$results$statistics
    m2 <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, seed = seed, replace.output = TRUE)
    res2 <- summary(m2)$phase2$results$statistics
    stopifnot(!is.null(res1) && all(res1 == res2))
    
    m3 <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, replace.output = TRUE) # no seed
    res3 <- summary(m3)$phase2$results$statistics
    stopifnot(!all(res3 == res2))
    
    # parallel
    m1p <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, seed = seed, replace.output = TRUE, parallel = TRUE, ft_verbose = TRUE)
    res1p <- summary(m1p)$phase2$results$statistics
    m2p <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, seed = seed, replace.output = TRUE, parallel = TRUE, ft_verbose = TRUE)
    res2p <- summary(m2p)$phase2$results$statistics
    stopifnot(!is.null(res1p) && all(res1p == res2p))
    
    m3p <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, replace.output = TRUE, parallel = TRUE, ft_verbose = TRUE) # no seed
    res3p <- summary(m3p)$phase2$results$statistics
    stopifnot(!all(res3p == res2p))
    
    # with uncertainty
    mu1 <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, seed = seed, uncertainty = TRUE, replace.output = TRUE)
    resu1 <- summary(mu1)$phase2$results$statistics
    mu2 <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, seed = seed, uncertainty = TRUE, replace.output = TRUE)
    resu2 <- summary(mu2)$phase2$results$statistics
    mu3 <- run.tfr.mcmc(iter=5, nr.chains=2, output.dir=sim.dir, start.year=1950, uncertainty = TRUE, replace.output = TRUE)
    stopifnot(!is.null(resu1) && all(resu1 == resu2)) # includes both phase 2 and 3 parameters 
    stopifnot(!all(resu1 == summary(mu3)$phase2$results$statistics))
    
    test.ok(test.name)
    unlink(sim.dir, recursive=TRUE)
}

test.run.thinned.mcmc.extra.with.uncertainty <- function(wpp.year = 2019) {
    # Extra countries in a thinned simulation with uncertainty: the burnin is given in iterations
    # of the parent simulation, which must apply to the extra countries too.
    sim.dir <- tempfile()
    test.name <- 'running extra countries with uncertainty in a thinned simulation'
    start.test(test.name, wpp.year)
    m <- run.tfr.mcmc(iter = 20, thin = 2, nr.chains = 1, output.dir = sim.dir, uncertainty = TRUE,
                      wpp.year = wpp.year, seed = 1)
    stopifnot(m$mcmc.list[[1]]$length == 11)
    countries <- c(124, 840)
    # Phase III files of the countries that are not run as extra must not change
    p3.files <- list.files(file.path(sim.dir, "phaseIII", "mc1"), pattern = "_country[0-9]+\\.txt$", full.names = TRUE)
    p3.files <- p3.files[!grepl(paste0("_country(", paste(countries, collapse = "|"), ")\\.txt$"), p3.files)]
    stopifnot(length(p3.files) > 0)
    p3.before <- tools::md5sum(p3.files)
    m <- run.tfr.mcmc.extra(sim.dir = sim.dir, countries = countries, iso.unbiased = countries,
                            burnin = 0, uncertainty = TRUE)
    stopifnot(identical(tools::md5sum(p3.files), p3.before))
    m <- get.tfr.mcmc(sim.dir)
    idx <- sapply(countries, function(cntry) get.country.object(cntry, m$meta)$index)
    stopifnot(all(m$meta$extra_iter[idx] == 22)) # as many stored draws (11) as the parent chain
    stopifnot(all(m$meta$extra_thin[idx] == 2))
    stopifnot(all(m$meta$extra_aligned[idx]))
    stopifnot(file.exists(file.path(sim.dir, "phaseIII", "mc1", "mu.c_country840.txt")))
    stopifnot(length(readLines(file.path(sim.dir, "phaseIII", "mc1", "mu.c_country840.txt"))) == 11)
    tr <- get.tfr.parameter.traces.cs(m$mcmc.list, get.country.object(840, m$meta), "tfr", burnin = 0)
    stopifnot(nrow(tr) == 11)
    # a burnin of 14 iterations removes the same draws for the extra as for the other countries
    tr <- get.tfr.parameter.traces.cs(m$mcmc.list, get.country.object(840, m$meta), "tfr", burnin = 14)
    tr.main <- get.tfr.parameter.traces.cs(m$mcmc.list, get.country.object(566, m$meta), "tfr", burnin = 14)
    stopifnot(nrow(tr) == 3 && nrow(tr.main) == 3)
    # a burnin larger than the number of stored draws (11) but smaller than the iterations (20)
    pred <- tfr.predict(m, burnin = 14, burnin3 = 14, nr.traj = 3, uncertainty = TRUE, verbose = FALSE)
    stopifnot(!is.null(bayesTFR:::get.trajectories(pred, 840)$trajectories))
    stopifnot(!any(is.na(bayesTFR:::get.trajectories(pred, 840)$trajectories)))
    test.ok(test.name)
    
    test.name <- 'running extra countries with uncertainty and a different number of iterations'
    start.test(test.name, wpp.year)
    m <- run.tfr.mcmc.extra(sim.dir = sim.dir, countries = 840, iso.unbiased = 840, iter = 30,
                            burnin = 0, uncertainty = TRUE)
    stopifnot(identical(tools::md5sum(p3.files), p3.before))
    m <- get.tfr.mcmc(sim.dir)
    idx <- get.country.object(840, m$meta)$index
    stopifnot(m$meta$extra_iter[idx] == 30 && m$meta$extra_thin[idx] == 2 && !m$meta$extra_aligned[idx])
    # 15 stored draws, of which a burnin of 14 iterations removes 7
    tr <- get.tfr.parameter.traces.cs(m$mcmc.list, get.country.object(840, m$meta), "tfr", burnin = 14)
    stopifnot(nrow(tr) == 8)
    pred <- tfr.predict(m, burnin = 14, burnin3 = 14, nr.traj = 3, uncertainty = TRUE, verbose = FALSE, 
                        replace.output = TRUE)
    stopifnot(!any(is.na(bayesTFR:::get.trajectories(pred, 840)$trajectories)))
    test.ok(test.name)
    unlink(sim.dir, recursive = TRUE)
}

test.run.mcmc.simulation.with.uncertainty <- function(wpp.year = 2019, ar.order = 1, momentum = FALSE, momentum.lag = 1, 
                                                      momentum.weights = NULL) {
    sim.dir <- tempfile()
    if(momentum) ar.order <- momentum.lag + 1

    # run MCMC
    test.name <- paste0('running MCMC with uncertainty and AR(', ar.order, ')', if(momentum) ' with momentum' else '', ' in phase III')
    start.test(test.name, wpp.year)
    m <- run.tfr.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, uncertainty = TRUE, wpp.year = wpp.year,
                      phase3.parameter = list(ar.order = ar.order, momentum = momentum, momentum.lag = momentum.lag, 
                                              momentum.weights = momentum.weights))
    stopifnot(m$mcmc.list[[1]]$finished.iter == 5)
    stopifnot(get.total.iterations(m$mcmc.list, 0) == 5)
    stopifnot(bayesTFR:::tfr.set.identical(m, get.tfr.mcmc(sim.dir), include.output.dir=FALSE))
    
    # continue MCMC
    test.name <- 'continuing MCMC with uncertainty'
    start.test(test.name, wpp.year)
    m <- continue.tfr.mcmc(iter=5, output.dir=sim.dir)
    stopifnot(m$mcmc.list[[1]]$finished.iter == 10)
    stopifnot(get.total.iterations(m$mcmc.list, 0) == 10)
    stopifnot(m$mcmc.list[[1]]$uncertainty)
    test.ok(test.name)
    
    # summary of MCMC
    test.name <- 'summary of MCMC with uncertainty'
    start.test(test.name, wpp.year)
    sm <- summary(m, country = "Niger")
    # a country included in the Phase III estimation (depends on the AR order)
    sm2 <- summary(m, country = m$meta$regions$country_code[m$meta$id_phase3[1]])
    smg <- summary(m)
    stopifnot(!sm$phase3$estimation)
    stopifnot(sm2$phase3$estimation)
    stopifnot(!is.null(smg$phase3))
    test.ok(test.name)
    
    # run MCMC for an extra country
    test.name <- 'running MCMC with uncertainty for extra country'
    start.test(test.name, wpp.year)
    countries <- c(124, 840)
    m <- run.tfr.mcmc.extra(sim.dir=sim.dir, countries = countries, iso.unbiased = countries, burnin=0, uncertainty = TRUE)
    stopifnot(sum(m$meta$regions$country_code %in% countries) == length(countries)) # countries were replaced and not added
    test.ok(test.name)
    
    test.name <- 'checking Phase III with uncertainty'
    start.test(test.name, wpp.year)
    m3 <- get.tfr3.mcmc(sim.dir=sim.dir)
    stopifnot(m3$mcmc.list[[1]]$finished.iter == 10)
    stopifnot(get.total.iterations(m3$mcmc.list, 0) == 10)
    stopifnot(bayesTFR:::get.ar.order.phase3(m3$meta) == ar.order)
    stopifnot(bayesTFR:::is.momentum.phase3(m3$meta) == momentum)
    stopifnot(identical(bayesTFR:::get.momentum.weights.phase3(m3$meta), momentum.weights))
    stopifnot(all(tfr3.parameter.names(meta = m3$meta) %in% colnames(get.tfr3.parameter.traces(m3$mcmc.list))))
    if(ar.order > 1) { # Phase III data start with the last Phase II values
        id3 <- m$meta$id_phase3
        stopifnot(all(bayesTFR:::get.phase3.ar.start(m$meta, id3) == m$meta$lambda_c[id3] - ar.order + 1))
        stopifnot(all(sapply(m$mcmc.list[[1]]$observations, length) == m$meta$T_end_c[id3] - m$meta$lambda_c[id3] + ar.order))
        stopifnot(all(m$meta$T_end_c[id3] - m$meta$lambda_c[id3] >= 1))
    }
    test.ok(test.name)
    
    # run prediction
    test.name <- 'running projections with uncertainty'
    start.test(test.name, wpp.year)
    pred <- tfr.predict(m, burnin=0, burnin3=0, uncertainty = TRUE)
    spred <- summary(pred)
    stopifnot(spred$nr.traj == 10)
    test.ok(test.name)
    

    npred <- dim(pred$tfr_matrix_reconstructed)[2]
    
    # run MCMC and prediction for extra country
    test.name <- 'running projections with uncertainty for extra country'
    start.test(test.name, wpp.year)
    m <- run.tfr.mcmc.extra(sim.dir=sim.dir, countries=840, burnin=0, uncertainty = TRUE)
    # run prediction only for 840
    pred <- tfr.predict.extra(sim.dir=sim.dir, countries = 840, verbose=FALSE, uncertainty = TRUE)
    stopifnot(dim(pred$tfr_matrix_reconstructed)[2] == npred)
    stopifnot(!is.null(bayesTFR:::get.trajectories(pred, 840)$trajectories))
    stopifnot(pred$use.tfr3) 
    test.ok(test.name)

    test.name <- 'getting bias and sd models'
    start.test(test.name, wpp.year)
    bias_sd <- tfr.bias.sd(m, "Nigeria")
    stopifnot(!is.null(bias_sd))
    test.ok(test.name)
    
    test.name <- 'plotting uncertainty'
    start.test(test.name, wpp.year)
    filename <- tempfile()
    png(filename=filename)
    g <- tfr.estimation.plot(pred, "US", save.image = FALSE)
    print(g)
    dev.off()
    size <- file.info(filename)['size']
    unlink(filename)
    stopifnot(size > 0)
    test.ok(test.name)
    
    test.name <- "prediction table with mean"
    start.test(test.name, wpp.year)
    tab.med <- tfr.trajectories.table(pred, "Nigeria") # median
    tab.mean <- tfr.trajectories.table(pred, "Nigeria", main.proj = "mean") # mean
    stopifnot(colnames(tab.med)[1] == "median")
    stopifnot(colnames(tab.mean)[1] == "mean")
    stopifnot(tab.med[1,1] != tab.mean[1,1]) # historical first year should be also different
    stopifnot(tab.med[nrow(tab.med),1] != tab.mean[nrow(tab.mean),1]) # lat projection year
    test.ok(test.name)
    
    test.name <- 'write projection summary'
    start.test(test.name, wpp.year)
    write.projection.summary(sim.dir, est.uncertainty = FALSE)
    write.projection.summary(sim.dir, est.uncertainty = TRUE)
    # TODO: add a check of something
    test.ok(test.name)
    unlink(sim.dir, recursive=TRUE)
}

test.run.annual.simulation <- function(wpp.year = 2019) {
    sim.dir <- tempfile()
    
    test.name <- 'running MCMC with annual data'
    start.test(test.name, wpp.year)
    m <- run.tfr.mcmc(iter = 5, nr.chains = 1, output.dir = sim.dir, annual = TRUE, ar.phase2 = TRUE,
                      present.year = 2018, wpp.year = wpp.year)
    stopifnot(get.total.iterations(m$mcmc.list, 0) == 5)
    stopifnot(all(1953:2018 %in% rownames(m$meta$tfr_matrix)))
    stopifnot(bayesTFR:::tfr.set.identical(m, get.tfr.mcmc(sim.dir), include.output.dir=FALSE))
    stopifnot("rho_phase2" %in% tfr.parameter.names(meta = m$meta))
    test.ok(test.name)
    
    test.name <- 'running annual MCMC for extra country'
    start.test(test.name, wpp.year)
    countries <- c(900, 908)
    m <- run.tfr.mcmc.extra(sim.dir = sim.dir, countries = countries, burnin = 0)
    stopifnot(countries %in% m$meta$regions$country_code)
    test.ok(test.name)
    
    test.name <- 'running Phase III MCMC with annual data'
    start.test(test.name, wpp.year)
    m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=20, thin=1, nr.chains=2)
    stopifnot(get.total.iterations(m3$mcmc.list, 0) == 40)
    stopifnot(bayesTFR:::tfr.set.identical(m3, get.tfr3.mcmc(sim.dir), include.output.dir=FALSE))
    test.ok(test.name)
    
    test.name <- 'running annual projections'
    start.test(test.name, wpp.year)
    pred <- tfr.predict(m, burnin=0, burnin3=0)
    spred <- summary(pred)
    stopifnot(spred$nr.traj == 5)
    stopifnot(all(2019:2100 %in% spred$projection.years))
    stopifnot(all(c(908, 900) %in% get.countries.table(pred)$code))
    test.ok(test.name)
    
    unlink(sim.dir, recursive=TRUE)
}

test.outliers <- function(wpp.year = 2019) {
    # Outliers in raw data (defined via iso.unbiased and raw.outliers) are excluded from the Phase II estimation.
    # Tight thresholds are used in order to get outliers also for countries with start_c > 1 
    # and several countries with an outlier in the same year.
    data(rawTFR, package = "bayesTFR")
    vr <- unique(rawTFR$country_code[rawTFR$source == "VR"])
    for (ar in c(FALSE, TRUE)) {
        sim.dir <- tempfile()
        test.name <- paste0('running MCMC with outliers', if(ar) ' and AR(1) in Phase II' else '')
        start.test(test.name, wpp.year)
        m <- run.tfr.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, uncertainty=TRUE, annual=TRUE, ar.phase2=ar,
                          iso.unbiased=vr, raw.outliers=c(-0.3, 0.3), save.all.parameters=TRUE, 
                          wpp.year=wpp.year, seed=1)
        mc <- m$mcmc.list[[1]]
        meta <- mc$meta
        stopifnot(length(meta$indices.outliers) > 0)
        stopifnot(any(meta$start_c[as.integer(names(meta$indices.outliers))] > 1))
        # yearly.outliers must contain all countries that have an outlier in that year
        for (cn in names(meta$indices.outliers))
            for (r in meta$indices.outliers[[cn]]) 
                stopifnot(as.integer(cn) %in% meta$yearly.outliers[[as.character(r)]])
        stopifnot(sum(sapply(meta$yearly.outliers, length)) == sum(sapply(meta$indices.outliers, length)))
        # eps_Tc must be NA at excluded rows and match the unfiltered eps elsewhere
        for (country in meta$id_DL) {
            rows <- meta$start_c[country]:(meta$lambda_c[country]-1)
            excl <- !rows %in% bayesTFR:::get.eps.T.index(country, meta)$idx
            theta <- c((mc$U_c[country]-mc$Triangle_c4[country])*exp(mc$gamma_ci[country,])/sum(exp(mc$gamma_ci[country,])), 
                       mc$Triangle_c4[country], mc$d_c[country])
            all.eps <- bayesTFR:::get.eps.T(theta, country, meta, matrix.name='tfr_all', rho.phase2=mc$rho.phase2, 
                                            keep=seq_along(rows))
            stopifnot(all(is.na(mc$eps_Tc[rows[excl], country])))
            stopifnot(isTRUE(all.equal(unname(mc$eps_Tc[rows[!excl], country]), unname(all.eps[!excl]))))
        }
        test.ok(test.name)
        unlink(sim.dir, recursive=TRUE)
    }
}

test.mvn.shortcuts <- function() {
    # The MCMC and projections use precomputed decompositions instead of calling 
    # mvtnorm::rmvnorm and MASS::mvrnorm. With the same seed, they must give the same draws, 
    # otherwise results of seeded runs would change.
    test.name <- 'replicating multivariate normal functions'
    start.test(test.name)
    sim.dir <- file.path(find.package("bayesTFR"), "ex-data", 'bayesTFR.output')
    meta <- get.tfr.mcmc(sim.dir)$meta
    # proposals for gammas in MCMC
    for (country in c(1, 50, 150)) {
        sigma <- meta$proposal_cov_gammas_cii[country,,]
        mu <- c(-0.5, 0.2, 1)
        set.seed(1)
        x1 <- mvtnorm::rmvnorm(1, mu, sigma)
        set.seed(1)
        x2 <- matrix(rnorm(3), nrow=1) %*% bayesTFR:::get.proposal.gamma.factor(sigma)
        x2[1,] <- x2[1,] + mu
        stopifnot(identical(unname(x1), unname(x2)))
    }
    # correlated errors in projections
    eps.cor <- bayesTFR:::tfr.correlation(meta)
    cor.mat.na <- which(apply(is.na(eps.cor$low), 2, sum) > dim(eps.cor$low)[1]-2)
    for (hiTFR in list(integer(0), 1:50, seq(1, meta$nr_countries, by=3))) {
        # correlation matrix constructed as originally done in tfr.predict
        cor.mat <- eps.cor$low
        cor.mat[hiTFR,] <- eps.cor$high[hiTFR,]
        cor.mat[,hiTFR] <- eps.cor$high[,hiTFR]
        if (length(cor.mat.na) > 0) cor.mat <- cor.mat[-cor.mat.na, -cor.mat.na]
        if (!bayesTFR:::is.cor.positive.definite(cor.mat)) cor.mat <- bayesTFR:::zero.neg.evals(cor.mat)
        p <- nrow(cor.mat)
        set.seed(1)
        e1 <- MASS::mvrnorm(1, rep(0, p), cor.mat)
        set.seed(1)
        e2 <- drop(bayesTFR:::get.eps.cor.factor(hiTFR, eps.cor, cor.mat.na) %*% t(matrix(rnorm(p), 1)))
        stopifnot(identical(unname(e1), unname(e2)))
    }
    # likelihood of gammas (diagonal covariance)
    gamma <- c(0.3, -0.2, 0.5); alpha <- c(-1, 0.5, 1.5); delta <- c(0.3, 0.4, 0.5)
    eps <- c(0.1, -0.2); sd.eps <- c(0.2, 0.3); mean.eps <- c(0, 0)
    stopifnot(isTRUE(all.equal(bayesTFR:::log_like_gammas(gamma, eps, sd.eps, mean.eps, alpha, delta),
                               sum(dnorm(eps, mean.eps, sd.eps, log=TRUE)) + 
                                   mvtnorm::dmvnorm(gamma, alpha, diag(delta^2), log=TRUE))))
    test.ok(test.name)
}

test.buffer.size <- function(wpp.year = 2019) {
    # Trace files must not depend on how often the buffers are flushed 
    # (buffer.size=1 flushes after each iteration).
    for (unc in c(FALSE, TRUE)) {
        test.name <- paste0('storing MCMC with different buffer sizes', if(unc) ' with uncertainty' else '')
        start.test(test.name, wpp.year)
        dirs <- c(tempfile(), tempfile())
        for (i in 1:2) 
            run.tfr.mcmc(iter=5, nr.chains=1, output.dir=dirs[i], seed=1, buffer.size=c(1, 500)[i], 
                         save.all.parameters=TRUE, uncertainty=unc, wpp.year=wpp.year)
        files <- list.files(dirs[1], pattern="\\.txt$", recursive=TRUE)
        stopifnot(length(files) > 0)
        stopifnot(setequal(files, list.files(dirs[2], pattern="\\.txt$", recursive=TRUE)))
        for (f in files) 
            stopifnot(identical(readLines(file.path(dirs[1], f)), readLines(file.path(dirs[2], f))))
        test.ok(test.name)
        unlink(dirs, recursive=TRUE)
    }
}

test.estimate.ar2.phase3 <- function() {
    # Simulate AR(2) data with known parameters and check that the Phase III Gibbs sampler recovers them
    test.name <- 'recovering parameters of AR(2) in Phase III'
    start.test(test.name)
    set.seed(123)
    rtn <- function(n, mean, sd, low, high) qnorm(runif(n, pnorm(low, mean, sd), pnorm(high, mean, sd)), mean, sd)
    C <- 60; Tn <- 40; niter <- 1500; burnin <- 500
    truth <- c(mu=1.8, alpha1=0.85, alpha2=-0.3, sigma.eps=0.08)
    mu.c <- rtn(C, truth['mu'], 0.25, 0, Inf)
    alpha1.c <- rtn(C, truth['alpha1'], 0.1, 0, 1)
    alpha2.c <- rtn(C, truth['alpha2'], 0.3, -1, 1)
    obs <- list()
    for(country in 1:C) {
        rho1 <- alpha1.c[country] * (1 - alpha2.c[country])
        f <- rep(mu.c[country], Tn + 50)
        for(t in 3:length(f)) 
            f[t] <- mu.c[country] + rho1*(f[t-1] - mu.c[country]) + alpha2.c[country]*(f[t-2] - mu.c[country]) + 
                        rnorm(1, 0, truth['sigma.eps'])
        obs[[country]] <- f[-(1:50)] # remove burnin
    }
    meta <- list(nr.countries=C, ar.order=2, mu.prior.range=c(0, 2.1), sigma.mu.prior.range=c(1e-5, 0.318),
                 alpha1.prior.range=c(0, 1), alpha2.prior.range=c(-1, 1),
                 sigma.alpha1.prior.range=c(1e-5, 0.289), sigma.alpha2.prior.range=c(1e-5, 2*0.289),
                 sigma.eps.prior.range=c(1e-5, 0.5))
    mcenv <- as.environment(list(meta=meta, observations=obs, length_obs=rep(Tn, C),
                mu=1, sigma.mu=0.2, alpha1=0.5, sigma.alpha1=0.2, alpha2=0, sigma.alpha2=0.3, sigma.eps=0.2,
                mu.c=runif(C, 0, 2.1), alpha1.c=runif(C), alpha2.c=runif(C, -1, 1)))
    traces <- matrix(NA, niter, length(truth), dimnames=list(NULL, names(truth)))
    alpha2.c.mean <- 0
    for(i in 1:niter) {
        bayesTFR:::one.step.mcmc3.sampling(mcenv)
        traces[i,] <- unlist(mget(names(truth), envir=mcenv))
        if(i > burnin) alpha2.c.mean <- alpha2.c.mean + mcenv$alpha2.c/(niter - burnin)
    }
    post.mean <- colMeans(traces[-(1:burnin),])
    stopifnot(all(abs(post.mean - truth) < c(0.1, 0.1, 0.1, 0.01)))
    stopifnot(cor(alpha2.c.mean, alpha2.c) > 0.7)
    test.ok(test.name)
}

test.estimate.momentum.phase3 <- function(L = 1, weights = NULL) {
    # Simulate data from the momentum model with velocity over L years (weighted yearly changes 
    # if weights are given) and known parameters and check that the Phase III Gibbs sampler recovers them
    test.name <- paste0('recovering parameters of the momentum model (lag ', L, 
                        if(!is.null(weights)) paste0(', weights ', paste(weights, collapse=',')) else '', ') in Phase III')
    start.test(test.name)
    set.seed(321)
    rtn <- function(n, mean, sd, low, high) qnorm(runif(n, pnorm(low, mean, sd), pnorm(high, mean, sd)), mean, sd)
    # with persistence close to 1, shorter series lead (as in AR(1)) to an upward bias of rho
    C <- 60; Tn <- 80; niter <- 1500; burnin <- 500
    truth <- c(mu=1.8, rho=0.85, beta=0.3, sigma.eps=0.08)
    mu.c <- rtn(C, truth['mu'], 0.25, 0, Inf)
    rho.c <- rtn(C, truth['rho'], 0.05, 0, 1)
    beta.c <- rtn(C, truth['beta'], 0.15, 0, 1) # wider spread, as beta.c is less identified for longer lags
    w <- if(is.null(weights)) rep(1/L, L) else weights
    obs <- list()
    for(country in 1:C) {
        f <- rep(mu.c[country], Tn + 50)
        for(t in (L+2):length(f)) 
            f[t] <- mu.c[country] + rho.c[country]*(f[t-1] - mu.c[country]) + beta.c[country]*sum(w * -diff(f[(t-1):(t-1-L)])) + 
                        rnorm(1, 0, truth['sigma.eps'])
        obs[[country]] <- f[-(1:50)] # remove burnin
    }
    meta <- list(nr.countries=C, ar.order=L+1, momentum=TRUE, momentum.lag=L, momentum.weights=weights, mu.prior.range=c(0, 2.1), sigma.mu.prior.range=c(1e-5, 0.318),
                 rho.prior.range=c(0, 1), beta.prior.range=c(0, 1),
                 sigma.rho.prior.range=c(1e-5, 0.289), sigma.beta.prior.range=c(1e-5, 0.289),
                 sigma.eps.prior.range=c(1e-5, 0.5))
    stopifnot(all(c('rho', 'beta', 'sigma.beta') %in% tfr3.parameter.names(meta = meta)))
    mcenv <- as.environment(list(meta=meta, observations=obs, length_obs=rep(Tn, C),
                mu=1, sigma.mu=0.2, rho=0.5, sigma.rho=0.2, beta=0.5, sigma.beta=0.2, sigma.eps=0.2,
                mu.c=runif(C, 0, 2.1), rho.c=runif(C), beta.c=runif(C)))
    traces <- matrix(NA, niter, length(truth), dimnames=list(NULL, names(truth)))
    beta.c.mean <- 0
    for(i in 1:niter) {
        bayesTFR:::one.step.mcmc3.sampling(mcenv)
        traces[i,] <- unlist(mget(names(truth), envir=mcenv))
        if(i > burnin) beta.c.mean <- beta.c.mean + mcenv$beta.c/(niter - burnin)
    }
    post.mean <- colMeans(traces[-(1:burnin),])
    stopifnot(all(abs(post.mean - truth) < c(0.1, 0.05, 0.05, 0.01)))
    stopifnot(cor(beta.c.mean, beta.c) > 0.5)
    # conversion into AR coefficients
    coefs <- bayesTFR:::get.ar.coefs.phase3(c(0.8, 0.2), meta)
    stopifnot(all.equal(drop(coefs), c(0.8, rep(0, L)) + 0.2*diff(c(0, w, 0))))
    if(is.null(weights)) stopifnot(all.equal(drop(coefs), c(0.8 + 0.2/L, rep(0, L-1), -0.2/L)))
    test.ok(test.name)
}

test.momentum.lag.phase3.errors <- function(weights = NULL) {
    # Check that the Phase III errors used with uncertainty correspond to the momentum model 
    # with velocity over L years (weighted yearly changes if weights are given), 
    # including errors with a proposed TFR substituted at different lags
    test.name <- paste0('computing Phase III errors of the momentum model with lag 3', 
                        if(!is.null(weights)) ' and weighted velocity' else '')
    start.test(test.name)
    set.seed(1)
    L <- 3; p <- L + 1; Tn <- 20; lambda <- 4
    tfr <- cbind(1.5 + cumsum(rnorm(Tn, 0, 0.05)), 1.8 + cumsum(rnorm(Tn, 0, 0.05)))
    meta <- list(ar.order=p, momentum=TRUE, momentum.lag=L, momentum.weights=weights, tfr_all=tfr, id_phase3=1:2, 
                 lambda_c=c(lambda, lambda), nr_countries=2)
    mcmc <- list(meta=meta, mu.c=c(1.2, 1.4), rho.c=c(0.9, 0.95), beta.c=c(0.3, 0.5))
    w <- if(is.null(weights)) rep(1/L, L) else weights
    expected <- function(x, mu, rho, beta, t) 
        sapply(t, function(s) x[s+1] - mu - rho*(x[s] - mu) - beta*sum(w * -diff(x[s:(s-L)])))
    idx <- lambda:(Tn-1)
    eps <- bayesTFR:::get.eps.phase3(mcmc, 1, idx)
    is.ar <- idx >= lambda + L
    stopifnot(all(eps[!is.ar] == 0))
    stopifnot(all.equal(eps[is.ar], expected(tfr[,1], 1.2, 0.9, 0.3, idx[is.ar])))
    par3 <- bayesTFR:::get.phase3.ar.par.matrix(mcmc)
    stopifnot(ncol(par3) == p + 1)
    stopifnot(identical(bayesTFR:::get.ar.phase3.countries(mcmc, lambda + L - 1, 1:2), integer(0)))
    stopifnot(identical(bayesTFR:::get.ar.phase3.countries(mcmc, lambda + L, 1:2), 1:2))
    year.ind <- 12
    stopifnot(all.equal(bayesTFR:::get.eps.phase3.year(mcmc, year.ind, par3, 1:2),
                        c(expected(tfr[,1], 1.2, 0.9, 0.3, year.ind), expected(tfr[,2], 1.4, 0.95, 0.5, year.ind))))
    # proposed TFR substituted at lags 0, ..., p
    prop <- c(1.1, 1.3)
    for(k in 0:p) {
        tfr.k <- tfr; tfr.k[year.ind + 1 - k, ] <- prop
        stopifnot(all.equal(bayesTFR:::get.eps.phase3.year(mcmc, year.ind, par3, 1:2, prop, year.ind + 1 - k),
                            c(expected(tfr.k[,1], 1.2, 0.9, 0.3, year.ind), expected(tfr.k[,2], 1.4, 0.95, 0.5, year.ind))))
    }
    # with the last Phase II values as lags, every Phase III transition is modeled
    mcmc$meta$phase3.ar.start <- bayesTFR:::compute.phase3.ar.start(meta$lambda_c, p, tfr = tfr)
    stopifnot(all(mcmc$meta$phase3.ar.start == lambda - L))
    eps <- bayesTFR:::get.eps.phase3(mcmc, 1, idx)
    stopifnot(all.equal(eps, expected(tfr[,1], 1.2, 0.9, 0.3, idx)))
    stopifnot(identical(bayesTFR:::get.ar.phase3.countries(mcmc, lambda, 1:2), 1:2))
    stopifnot(identical(bayesTFR:::get.phase3.observations(mcmc$meta, 2, T_end = Tn), tfr[(lambda - L):Tn, 2]))
    # the start is moved forward if a lag is missing
    tfr.na <- tfr; tfr.na[lambda - 2, 1] <- NA
    stopifnot(all(bayesTFR:::compute.phase3.ar.start(meta$lambda_c, p, tfr = tfr.na) == c(lambda - 1, lambda - L)))
    stopifnot(all(bayesTFR:::compute.phase3.ar.start(meta$lambda_c, p, phase2.lags = FALSE) == lambda))
    stopifnot(all(bayesTFR:::compute.phase3.ar.start(c(2, 10), p) == c(1, 10 - L)))
    test.ok(test.name)
}

test.run.ar2.phase3.simulation <- function(wpp.year = 2019, momentum = FALSE, momentum.lag = 1, momentum.weights = NULL) {
    sim.dir <- tempfile()
    m <- run.tfr.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, wpp.year = wpp.year)
    
    ar.pars <- if(momentum) c('rho', 'beta') else c('alpha1', 'alpha2')
    ar.order <- if(momentum) momentum.lag + 1 else 2
    test.name <- paste0('running Phase III MCMC with AR(', ar.order, ')', if(momentum) ' with momentum' else '')
    start.test(test.name, wpp.year)
    m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=20, thin=1, nr.chains=2, ar.order=2, momentum=momentum, momentum.lag=momentum.lag,
                        momentum.weights=momentum.weights)
    stopifnot(bayesTFR:::is.momentum.phase3(m3$meta) == momentum)
    stopifnot(identical(bayesTFR:::get.momentum.weights.phase3(get.tfr3.mcmc(sim.dir)$meta), momentum.weights))
    stopifnot(bayesTFR:::get.ar.order.phase3(m3$meta) == ar.order)
    stopifnot(m3$mcmc.list[[1]]$finished.iter == 20)
    stopifnot(bayesTFR:::tfr.set.identical(m3, get.tfr3.mcmc(sim.dir), include.output.dir=FALSE))
    # the first Phase III transitions are conditioned on the last Phase II values: 
    # all countries with at least two Phase III observations are included
    stopifnot(m3$meta$nr.countries > 0)
    nrest <- 1:get.nrest.countries(m$meta)
    stopifnot(m3$meta$nr.countries == sum(m$meta$lambda_c[nrest] < m$meta$T_end_c[nrest]))
    id3 <- m3$meta$id_phase3
    stopifnot(all(m3$meta$phase3.ar.start[id3] == m$meta$lambda_c[id3] - ar.order + 1))
    stopifnot(all(sapply(m3$mcmc.list[[1]]$observations, length) == m$meta$T_end_c[id3] - m$meta$lambda_c[id3] + ar.order))
    traces <- get.tfr3.parameter.traces(m3$mcmc.list, burnin=5)
    stopifnot(all(c(ar.pars, paste0('sigma.', ar.pars)) %in% colnames(traces)))
    stopifnot(all(traces[,ar.pars[1]] >= 0 & traces[,ar.pars[1]] <= 1))
    stopifnot(all(traces[,ar.pars[2]] >= (if(momentum) 0 else -1) & traces[,ar.pars[2]] <= 1))
    m3 <- continue.tfr3.mcmc(sim.dir=sim.dir, iter=5)
    stopifnot(m3$mcmc.list[[1]]$finished.iter == 25)
    country <- m$meta$regions$country_code[m3$meta$id_phase3[1]]
    s <- summary(m3, country=country, burnin=5)
    stopifnot(all(paste0(c('mu.c', paste0(ar.pars, '.c')), '_c', country) %in% rownames(s$phase3$results$statistics)))
    test.ok(test.name)
    
    test.name <- paste0('running projections with AR(', ar.order, ') in Phase III')
    start.test(test.name, wpp.year)
    pred <- tfr.predict(m, burnin=0, burnin3=5, verbose=FALSE)
    stopifnot(pred$use.tfr3)
    stopifnot(bayesTFR:::get.ar.order.phase3(pred) == ar.order)
    stopifnot(!is.null(pred$rho2))
    stopifnot(length(pred$ar.coefs) == ar.order, ncol(pred$ar.coefs.c) == ar.order)
    stopifnot(all(pred$quantiles >= 0.5, na.rm=TRUE))
    stopifnot(!any(is.na(pred$quantiles[m3$meta$id_phase3,,])))
    pred <- tfr.predict(m, burnin=0, burnin3=5, use.correlation=TRUE, verbose=FALSE, replace.output=TRUE)
    stopifnot(!any(is.na(pred$quantiles[m3$meta$id_phase3,,])))
    test.ok(test.name)
    
    test.name <- paste0('running Phase III MCMC with AR(', ar.order, ') conditioned on the first Phase III observations')
    start.test(test.name, wpp.year)
    m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=10, thin=1, nr.chains=1, ar.order=2, momentum=momentum, momentum.lag=momentum.lag,
                        momentum.weights=momentum.weights, phase2.lags=FALSE, replace.output=TRUE)
    # countries need at least ar.order + 1 Phase III observations
    stopifnot(m3$meta$nr.countries > 0)
    stopifnot(all(m$meta$T_end_c[m3$meta$id_phase3] - m$meta$lambda_c[m3$meta$id_phase3] >= ar.order))
    stopifnot(m3$meta$nr.countries < sum(m$meta$lambda_c < m$meta$T_end_c))
    stopifnot(all(bayesTFR:::get.phase3.ar.start(m3$meta, m3$meta$id_phase3) == m$meta$lambda_c[m3$meta$id_phase3]))
    test.ok(test.name)
    unlink(sim.dir, recursive=TRUE)
}

test.diagnostics.constant.parameters <- function() {
    # Parameters constant in some or all chains, and chains that are too short (issue #15)
    test.name <- 'diagnostics with constant parameters'
    start.test(test.name)
    sim.dir <- tempfile()
    run.tfr.mcmc(iter=650, nr.chains=2, output.dir=sim.dir, seed=1, parallel=TRUE)
    pars <- c('psi', 'chi', 'sigma0')
    m <- get.tfr.mcmc(sim.dir, low.memory=FALSE)
    make.const <- function(m, chain, pars) {
        for (p in pars) m$mcmc.list[[chain]]$traces[,p] <- m$mcmc.list[[chain]]$traces[1,p]
        m
    }
    get.warning <- function(expr) tryCatch({expr; ''}, warning=function(w) conditionMessage(w))
    get.error <- function(expr) tryCatch({expr; ''}, error=function(e) conditionMessage(e))
    rdiag <- function(m, ...) suppressWarnings(
        tfr.raftery.diag(m, par.names=pars, par.names.cs=NULL, verbose=FALSE, ...))
    coda.const <- function(m) suppressWarnings(
        coda.list.mcmc(m, par.names=pars, par.names.cs=NULL, rm.const.pars=TRUE))
    
    # no constant parameters
    full <- rdiag(m)
    stopifnot(setequal(colnames(full$Nmedian), pars), length(full$stuck.parameters) == 0)
    # constant in one chain; the remaining parameters are not affected
    m1 <- make.const(m, 1, 'psi')
    d <- rdiag(m1)
    stopifnot(identical(d$stuck.parameters, 'psi'), length(d$constant.parameters) == 0)
    stopifnot(identical(d$Nmedian, full$Nmedian[,colnames(d$Nmedian)]), ncol(d$Nmedian) == 2)
    stopifnot(grepl('psi', get.warning(tfr.raftery.diag(m1, par.names=pars, par.names.cs=NULL, verbose=FALSE))))
    # different parameter constant in each chain; only one parameter left
    d <- rdiag(make.const(m1, 2, 'chi'))
    stopifnot(setequal(d$stuck.parameters, c('psi', 'chi')), identical(colnames(d$Nmedian), 'sigma0'))
    # constant in all chains
    d <- rdiag(make.const(m1, 2, 'psi'))
    stopifnot(length(d$stuck.parameters) == 0, identical(d$constant.parameters, 'psi'))
    # one chain completely stuck
    m2 <- make.const(m, 1, pars)
    stopifnot(setequal(rdiag(m2)$stuck.parameters, pars))
    stopifnot(grepl('No parameters left', get.error(coda.const(m2))))
    stopifnot(length(coda.const(m1)) == 2, setequal(coda::varnames(coda.const(m1)), c('chi', 'sigma0')))
    
    # the whole diagnostics, with one parameter stuck on disk
    n.res <- function(d) rownames(d$result)[is.na(d$result[,1])]
    diagnose <- function(...) suppressWarnings(tfr.diagnose(sim.dir, thin=1, verbose=FALSE, ...))
    stopifnot(length(n.res(diagnose(burnin=0, express=TRUE))) == 0)
    file <- file.path(sim.dir, 'mc1', 'psi.txt')
    values <- readLines(file)
    writeLines(rep(values[1], length(values)), file)
    d <- diagnose(burnin=0, country.sampling.prop=0.02)
    stopifnot(identical(n.res(d), 'psi'), !has.mcmc.converged(d))
    stopifnot(any(grepl('stuck', capture.output(print(summary(d))))))
    # chains too short
    msg <- get.error(diagnose(burnin=100, express=TRUE))
    stopifnot(grepl('too short', msg), grepl('550', msg), grepl('600', msg))
    test.ok(test.name)
    unlink(sim.dir, recursive=TRUE)
}

test.mu.fixed.phase3 <- function(wpp.year = 2019) {
    sim.dir <- tempfile()
    m <- run.tfr.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, wpp.year = wpp.year)
    test.name <- 'running Phase III MCMC with fixed mu'
    start.test(test.name, wpp.year)
    m3 <- run.tfr3.mcmc(sim.dir=sim.dir, iter=20, thin=1, nr.chains=2, momentum=TRUE, mu.fixed=1.1)
    stopifnot(get.tfr3.mcmc(sim.dir)$meta$mu.fixed == 1.1)
    traces <- get.tfr3.parameter.traces(m3$mcmc.list, burnin=0)
    stopifnot(all(traces[,'mu'] == 1.1))
    stopifnot(length(unique(traces[,'rho'])) > 1)
    pred <- tfr.predict(m, burnin=0, burnin3=5, verbose=FALSE)
    stopifnot(pred$mu == 1.1)
    stopifnot(inherits(try(run.tfr3.mcmc(sim.dir=sim.dir, iter=2, mu.fixed=1.1, mu.prior.mean=1, mu.prior.sd=0.1, 
                                         replace.output=TRUE), silent=TRUE), 'try-error'))
    test.ok(test.name)
    unlink(sim.dir, recursive=TRUE)
}

test.mu.prior.phase3 <- function() {
    # Check the update of the Phase III world mean mu, which integrates out mu.c, against its exact 
    # conditional posterior (computed by numerical integration over mu.c) for the uniform and 
    # the truncated normal prior
    test.name <- 'updating Phase III mu with uniform and truncated normal prior'
    start.test(test.name)
    set.seed(1)
    C <- 8; Tn <- 10; s <- 0.3; sigma.eps <- 0.1
    rho.c <- c(0.5, 0.7, 0.8, 0.9, 0.95, 0.97, 0.99, 0.6)
    level <- c(0.4, 0.6, 0.8, 1, 1.2, 1.5, 1.8, 2)
    obs <- lapply(1:C, function(country) {
        f <- rep(2.5, Tn)
        for(t in 2:Tn) f[t] <- level[country] + rho.c[country]*(f[t-1] - level[country]) + rnorm(1, 0, sigma.eps)
        f })
    log.marg <- function(m) sum(sapply(1:C, function(country) {
        f <- obs[[country]]; r <- f[-1] - rho.c[country]*f[-Tn]
        g <- function(x) sapply(x, function(xx) exp(sum(dnorm(r, (1-rho.c[country])*xx, sigma.eps, log=TRUE)) + 50)) * 
                            dnorm(x, m, s)/pnorm(m/s)
        log(integrate(g, 0, Inf, rel.tol=1e-8)$value) }))
    for(pr in list(list(range=c(0, 2.1)), list(range=c(0.5, 2.1), m=1.1, sd=0.3))) {
        mc <- as.environment(list(meta=list(nr.countries=C, mu.prior.range=pr$range, 
                                            mu.prior.mean=pr$m, mu.prior.sd=pr$sd),
                                  observations=obs, mu=1, sigma.mu=s, sigma.eps=sigma.eps, rho.c=rho.c, mu.c=level))
        stats <- bayesTFR:::get.phase3.suff.stats(mc)
        draws <- sapply(1:10000, function(i) {bayesTFR:::mcmc3.update.mu(mc, stats); mc$mu})
        g <- seq(pr$range[1], pr$range[2], length=401)
        lp <- sapply(g, log.marg) + (if(is.null(pr$m)) 0 else dnorm(g, pr$m, pr$sd, log=TRUE))
        p <- exp(lp - max(lp)); p <- p/sum(p)
        post.mean <- sum(p*g); post.sd <- sqrt(sum(p*(g - post.mean)^2))
        stopifnot(abs(mean(draws) - post.mean) < 0.05*post.sd + 0.002)
        stopifnot(abs(sd(draws) - post.sd) < 0.05*post.sd)
        stopifnot(all(draws >= pr$range[1] & draws <= pr$range[2]))
    }
    test.ok(test.name)
}

test.phase3.outlier.country <- function() {
    # A country AR parameter many sds away from the world mean (e.g. persistence 0.15 when the world
    # persistence is 0.99 with sd 0.02) made its quantile in the non-centered move underflow to 0,
    # so that the move set it to -Inf and the next update stopped with an error in slice sampling.
    test.name <- 'Phase III sampler with a country far in the tail of the world distribution'
    start.test(test.name)
    # the quantiles are recovered in both tails
    pt <- bayesTFR:::pnorm.trunc; qt <- bayesTFR:::qnorm.trunc
    for(cs in list(c(0.15, 0.99, 0.02, 0), c(0.15, 0.99, 1e-5, 0), c(0.999999, 0.5, 1e-4, 0),
                   c(0.6, 0.5, 0.001, 0), c(0.9, 0.95, 0.05, 0), c(-0.5, 0.3, 0.01, -1), c(0, 0.99, 0.02, 0))) {
        p <- pt(cs[1], cs[2], cs[3], cs[4], 1)
        stopifnot(is.finite(p$logp), abs(qt(p, cs[2], cs[3], cs[4], 1) - cs[1]) < 1e-8)
    }
    p <- pt(c(0.9, 0.97), 0.95, 0.05, 0, 1)
    u <- (pnorm(c(-1, 0.4)) - pnorm(-19))/(pnorm(1) - pnorm(-19))
    stopifnot(identical(p$lower, c(TRUE, FALSE)), abs(exp(p$logp) - c(u[1], 1 - u[2])) < 1e-12)
    # the sampler runs with such a country and keeps all parameters finite
    set.seed(1)
    C <- 6; Tn <- 30; sigma.eps <- 0.05
    rho.c <- c(0.99, 0.98, 0.99, 0.97, 0.99, 0.15)
    level <- c(1.2, 1.4, 1, 1.5, 1.3, 1.65)
    obs <- lapply(1:C, function(country) {
        f <- rep(1.8, Tn)
        for(t in 2:Tn) f[t] <- level[country] + rho.c[country]*(f[t-1] - level[country]) + rnorm(1, 0, sigma.eps)
        f })
    meta <- list(nr.countries=C, mu.prior.range=c(0, 2.1), rho.prior.range=c(0, 1-.Machine$double.xmin),
                 sigma.mu.prior.range=c(1e-5, 0.318), sigma.rho.prior.range=c(1e-5, 0.289),
                 sigma.eps.prior.range=c(1e-5, 0.5))
    mc <- as.environment(list(meta=meta, observations=obs, mu=1.3, sigma.mu=0.2, sigma.eps=sigma.eps,
                              rho=0.99, sigma.rho=0.02, rho.c=rho.c, mu.c=level))
    stats <- bayesTFR:::get.phase3.suff.stats(mc)
    # the non-centered move is made (not skipped) and keeps the country parameters finite
    moved <- 0
    for(i in 1:200) {
        mu0 <- mc$mu
        bayesTFR:::mcmc3.update.world.noncentered(mc, stats)
        stopifnot(all(is.finite(mc$rho.c)), all(mc$rho.c >= 0 & mc$rho.c < 1))
        moved <- moved + (mc$mu != mu0)
    }
    stopifnot(moved > 100)
    for(i in 1:500) {
        bayesTFR:::one.step.mcmc3.sampling(mc)
        stopifnot(all(is.finite(c(mc$mu, mc$rho, mc$sigma.rho, mc$sigma.mu, mc$sigma.eps, mc$rho.c, mc$mu.c))))
    }
    test.ok(test.name)
}

test.truncated.samplers <- function() {
    # Check rnorm.trunc and rgamma.trunc against their exact distributions, including intervals 
    # with low probability, where the draw is made by inversion after the rejection trials fail.
    # Previously, a draw inside the interval made at the last rejection trial was replaced by a bound.
    test.name <- 'sampling from truncated normal and gamma distributions'
    start.test(test.name)
    set.seed(1)
    N <- 5000
    tn.cdf <- function(m, s, l, h) function(q) (pnorm(q, m, s) - pnorm(l, m, s))/(pnorm(h, m, s) - pnorm(l, m, s))
    for(cs in list(c(1, 0.3, 0, Inf), c(1.05, 0.02, 0, 0.999999), c(-3, 0.5, 0, Inf), c(0.5, 0.3, -1, 1))) {
        x <- replicate(N, bayesTFR:::rnorm.trunc(cs[1], cs[2], cs[3], if(is.infinite(cs[4])) NA else cs[4]))
        stopifnot(all(x >= cs[3] & x <= cs[4]))
        stopifnot(suppressWarnings(ks.test(x, tn.cdf(cs[1], cs[2], cs[3], cs[4]))$p.value) > 0.001)
    }
    tg.cdf <- function(a, r, l, h) function(q) (pgamma(q, a, r) - pgamma(l, a, r))/(pgamma(h, a, r) - pgamma(l, a, r))
    # the first case is the precision of sigma.mu in Phase III with a binding upper bound on sigma.mu
    for(cs in list(c(41.5, 8, 1/0.318^2, 1e10), c(41.5, 3, 1/0.318^2, 1e10), c(5, 1, 0.01, 2))) {
        x <- replicate(N, bayesTFR:::rgamma.trunc(cs[1], cs[2], cs[3], cs[4]))
        stopifnot(all(x >= cs[3] & x <= cs[4]))
        stopifnot(sum(x == cs[4]) == 0)
        stopifnot(suppressWarnings(ks.test(x, tg.cdf(cs[1], cs[2], cs[3], cs[4]))$p.value) > 0.001)
    }
    test.ok(test.name)
}

test.random.seed <- function() {
    # Unseeded parallel runs (issue #17), seed when continuing MCMCs and the stored RNG state (issue #16)
    test.name <- 'random seed'
    start.test(test.name)
    # loading snow draws a random number, so do it before any seed is set
    loadNamespace('snowFT')
    root <- tempfile()
    dir.create(root)
    copy.sim <- function(from) {
        to <- tempfile(tmpdir=root)
        dir.create(to)
        file.copy(list.files(from, full.names=TRUE), to, recursive=TRUE)
        to
    }
    # all values of a parameter from all chains
    psi <- function(dir) sapply(get.tfr.mcmc(dir)$mcmc.list, function(mc) 
        scan(file.path(dir, mc$output.dir, 'psi.txt'), quiet=TRUE))
    mu <- function(dir) sapply(get.tfr3.mcmc(dir)$mcmc.list, function(mc) 
        scan(file.path(dir, 'phaseIII', mc$output.dir, 'mu.txt'), quiet=TRUE))
    
    # parallel runs without a seed depend on the state of the main process
    run <- function(s, ...) {
        dir <- tempfile(tmpdir=root)
        set.seed(s)
        run.tfr.mcmc(nr.chains=2, iter=5, output.dir=dir, parallel=TRUE, ...)
        psi(dir)
    }
    r1 <- run(1)
    stopifnot(identical(r1, run(1)), !any(r1[-1,] == run(2)[-1,]))
    stopifnot(identical(run(1, seed=5), run(2, seed=5)))
    
    # continuing phase II and phase III
    sim.dir <- file.path(root, 'sim')
    run.tfr.mcmc(nr.chains=2, iter=5, output.dir=sim.dir, seed=1)
    run.tfr3.mcmc(sim.dir, nr.chains=2, iter=5, thin=1, seed=1)
    cont2 <- function(dir, iter=5, ...) {continue.tfr.mcmc(iter=iter, output.dir=dir, ...); psi(dir)}
    cont3 <- function(dir, iter=5, ...) {continue.tfr3.mcmc(dir, iter=iter, ...); mu(dir)}
    auto.conf <- list(max.loops=2, iter.incr=5, thin=1, burnin=0) # never converges in this few iterations
    for (cont in list(cont2, cont3)) {
        for (parallel in c(FALSE, TRUE)) {
            go <- function(caller.seed, ..., dir=copy.sim(sim.dir)) {
                set.seed(caller.seed)
                cont(dir, parallel=parallel, ...)
            }
            s7 <- go(1, seed=7)
            stopifnot(nrow(s7) == 10, identical(s7, go(2, seed=7)), !identical(s7, go(1, seed=8)))
            # without a seed it depends on the caller
            n1 <- go(1)
            stopifnot(identical(n1, go(1)), !identical(n1, go(2)))
            # auto run is reproducible but the seed is not re-used in the second loop
            auto <- go(1, iter='auto', auto.conf=auto.conf, seed=7)
            stopifnot(nrow(auto) == 15, identical(auto, go(2, iter='auto', auto.conf=auto.conf, seed=7)))
            dir <- copy.sim(sim.dir)
            go(1, seed=7, dir=dir)
            reused <- go(1, seed=7, dir=dir)
            stopifnot(identical(auto[1:10,], reused[1:10,]), !identical(auto[11:15,], reused[11:15,]))
        }
    }
    
    # the stored state is the one at the end of the simulation
    dir <- copy.sim(sim.dir)
    state <- function(m) m$mcmc.list[[2]]$rng.state
    old2 <- state(get.tfr.mcmc(dir))
    continue.tfr.mcmc(iter=5, output.dir=dir, seed=3)
    stopifnot(identical(state(get.tfr.mcmc(dir)), get('.Random.seed', envir=globalenv())))
    stopifnot(!identical(state(get.tfr.mcmc(dir)), old2))
    continue.tfr3.mcmc(dir, iter=5, seed=3)
    stopifnot(identical(state(get.tfr3.mcmc(dir)), get('.Random.seed', envir=globalenv())))
    
    # extra countries
    extra <- function(caller.seed, ...) {
        dir <- copy.sim(sim.dir)
        set.seed(caller.seed)
        run.tfr.mcmc.extra(sim.dir=dir, countries=903, burnin=0, ...)
        files <- sort(list.files(dir, pattern='country903\\.txt', recursive=TRUE))
        stopifnot(length(files) > 0)
        lapply(file.path(dir, files), readLines)
    }
    for (parallel in c(FALSE, TRUE)) {
        e7 <- extra(1, seed=7, parallel=parallel)
        stopifnot(identical(e7, extra(2, seed=7, parallel=parallel)), 
                  !identical(e7, extra(1, seed=8, parallel=parallel)))
    }
    test.ok(test.name)
    unlink(root, recursive=TRUE)
}

test.extra.uses.all.chains <- function() {
    # Hyperparameters for extra countries are sampled from all chains (issue #18)
    test.name <- 'sampling hyperparameters for extra countries from all chains'
    start.test(test.name)
    ns <- asNamespace('bayesTFR')
    psi <- function(m, burnin) lapply(m$mcmc.list, function(mc) 
        get.tfr.parameter.traces(list(mc), 'psi', burnin=burnin)[,1])
    # run extra countries and check the psi values used in each chain
    check.extra <- function(sim.dir, burnin, thin=1, stored.thin=1) {
        chains <- psi(get.tfr.mcmc(sim.dir), burnin)
        allowed <- lapply(chains, function(x) x[seq(1, length(x), by=max(thin/stored.thin, 1))])
        used <- list()
        record <- function(x) used[[length(used)+1]] <<- x
        suppressMessages(trace('tfr.mcmc.sampling.extra', where=ns, print=FALSE,
              exit=bquote(.(record)(hyperparameters$psi))))
        on.exit(suppressMessages(untrace('tfr.mcmc.sampling.extra', where=ns)))
        run.tfr.mcmc.extra(sim.dir=sim.dir, countries=c(908, 924), burnin=burnin, thin=thin, 
                           iter=100, seed=1)
        stopifnot(length(used) == length(chains))
        for(u in used) {
            stopifnot(length(u) == 100, all(u %in% unlist(allowed)))
            for(ch in allowed) stopifnot(any(u %in% ch))
        }
    }
    sim.dir <- tempfile()
    run.tfr.mcmc(nr.chains=2, iter=20, output.dir=sim.dir, seed=1)
    check.extra(sim.dir, burnin=10)
    check.extra(sim.dir, burnin=10, thin=5)
    # chains of different length
    continue.tfr.mcmc(iter=10, chain.ids=2, output.dir=sim.dir, seed=1)
    check.extra(sim.dir, burnin=10)
    index <- bayesTFR:::get.posterior.index.extra(get.tfr.mcmc(sim.dir)$mcmc.list, burnin=10, thin=5)
    stopifnot(identical(as.numeric(index), c(1, 6, 11, 16, 21, 26)))
    unlink(sim.dir, recursive=TRUE)
    
    # thinned simulation
    sim.dir <- tempfile()
    run.tfr.mcmc(nr.chains=2, iter=40, thin=2, output.dir=sim.dir, seed=1)
    check.extra(sim.dir, burnin=10, thin=6, stored.thin=2)
    unlink(sim.dir, recursive=TRUE)
    test.ok(test.name)
}
