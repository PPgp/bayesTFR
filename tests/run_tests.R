library(bayesTFR)
source('test_functions.R')

cran <- TRUE

wpp <- 2019
test.load.UNtfr(wpp)
test.load.UNlocations(wpp)
test.create.tfr.matrix(wpp)
test.load.UNtfr.and.my.tfr.file()
test.existing.simulation()

## disable the following tests when submitting to CRAN
## to speed-up the checking procedure
if(!cran) {
	test.DLcurve()
	test.mvn.shortcuts()
	test.TFRtrajectories()
	test.plot.density()
	test.get.parameter.traces()
	test.median.adjust()
	test.shift.special.cases()
	test.diagnostics.constant.parameters()
	test.plot.map()
	test.estimate.mcmc.with.suppl.data()
	test.run.mcmc.simulation(compression='xz')
	test.imputation()
	test.thinned.simulation(compression='bz')
	test.run.mcmc.simulation.auto()
	test.run.mcmc.simulation.auto.parallel()
	test.plot.all()
	test.reproduce.simulation()
	test.random.seed()
	test.extra.uses.all.chains()
	test.subnational.predictions()
	test.buffer.size()
	test.estimate.ar2.phase3()
	test.mu.prior.phase3()
	test.truncated.samplers()
	test.phase3.outlier.country()
	test.run.ar2.phase3.simulation()
	test.run.mcmc.simulation.with.uncertainty(ar.order = 2)
	test.estimate.momentum.phase3()
	test.estimate.momentum.phase3(L = 2)
	test.momentum.lag.phase3.errors()
	test.momentum.lag.phase3.errors(weights = c(0.5, 0.3, 0.2))
	test.estimate.momentum.phase3(L = 2, weights = c(0.75, 0.25))
	test.run.ar2.phase3.simulation(momentum = TRUE)
	test.run.ar2.phase3.simulation(momentum = TRUE, momentum.lag = 2)
	test.run.mcmc.simulation.with.uncertainty(momentum = TRUE)
	test.run.mcmc.simulation.with.uncertainty(momentum = TRUE, momentum.lag = 2)
	test.run.ar2.phase3.simulation(momentum = TRUE, momentum.lag = 2, momentum.weights = c(0.75, 0.25))
	test.run.mcmc.simulation.with.uncertainty(momentum = TRUE, momentum.lag = 2, momentum.weights = c(0.75, 0.25))
	test.mu.fixed.phase3()
	test.run.thinned.mcmc.extra.with.uncertainty()
	for (wpp in c(2019, 2024)){
	    test.run.mcmc.simulation(wpp.year = wpp)
	    test.run.mcmc.simulation.with.uncertainty(wpp.year = wpp)
	    test.thinned.simulation(wpp.year = wpp)
	    test.run.annual.simulation(wpp.year = wpp)
	    test.outliers(wpp.year = wpp)
	}
	for(wpp in rev(c(2010, 2012, 2015, 2017, 2024))) { # these are either suggested packages or not on CRAN
	    test.load.UNtfr(wpp)
	    test.load.UNlocations(wpp)
	    test.create.tfr.matrix(wpp)
	}
}