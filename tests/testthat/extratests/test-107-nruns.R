LLP <- function(mod) extract.mirt(mod, 'logLik') + extract.mirt(mod, 'logPrior')

test_that('nruns in each estimation function', {
    dat <- expand.table(LSAT7)
    group <- rep(c('a', 'b'), length.out = nrow(dat))
    set.seed(1)
    bidat <- simdata(matrix(c(rep(1.2, 8), rep(1, 4), rep(0, 8), rep(1, 4)), 8), numeric(8), 400,
                     itemtype = 'dich')
    fits <- list(function(...) mirt(dat, 1, verbose=FALSE, ...),
                 function(...) mirt(dat, 1, itemtype = 'Rasch', dentype = 'mixture-2', TOL = .01,
                                    verbose=FALSE, ...),
                 function(...) bfactor(bidat, rep(1:2, each=4), quadpts = 11, TOL = .001,
                                       verbose=FALSE, ...),
                 function(...) multipleGroup(dat, 1, group = group, verbose=FALSE, ...),
                 function(...) mdirt(dat, 2, verbose=FALSE, ...))
    cls <- c('SingleGroupClass', 'MixtureClass', 'SingleGroupClass', 'MultipleGroupClass',
             'DiscreteClass')
    for(i in seq_along(fits)){
        tech <- list(set.seed = 10, warn = FALSE)
        mods <- fits[[i]](nruns = 3, return_max = FALSE, technical = tech)
        expect_type(mods, 'list')
        expect_null(dim(mods))
        expect_length(mods, 3L)
        # set.seed does not make the runs identical
        expect_false(identical(coef(mods[[1]]), coef(mods[[2]])))
        best <- fits[[i]](nruns = 3, technical = tech)
        expect_s4_class(best, cls[i])
        expect_equal(LLP(best), max(sapply(mods, LLP)))
        expect_true('nruns' %in% names(best@Call))
    }
    expect_s3_class(mirt(dat, 1, nruns = 2, pars = 'values'), 'data.frame')
    expect_output(mirt(dat, 1, nruns = 2, verbose = TRUE), 'Model log-likelihoods')
    expect_error(mirt(dat, 1, nruns = 0), 'positive integer')
})

test_that('best run with priors, and failed runs', {
    dat <- expand.table(LSAT7)
    fake <- function(logLik, logPrior){
        mod <- mirt(dat, 1, TOL = NaN)
        mod@Fit$logLik <- logLik
        mod@Fit$logPrior <- logPrior
        mod
    }
    # selected by the log-posterior, and runs without a log-likelihood are not used
    count <- 0
    runs <- list(fake(-10, -5), fake(-11, -1), fake(NaN, 0))
    fun <- function(technical){
        count <<- count + 1
        runs[[count]]
    }
    best <- mirt:::estimate_nruns(fun, nruns=3, return_max=TRUE, Call=quote(mirt()))
    expect_equal(best@Fit$logLik, -11)

    count <- 0
    fun <- function(technical){
        count <<- count + 1
        if(count == 1) stop('bad starting values')
        runs[[count]]
    }
    expect_warning(best <- mirt:::estimate_nruns(fun, nruns=2, return_max=TRUE, Call=quote(mirt())),
                   '1 of the 2 runs')
    expect_equal(best@Fit$logLik, -11)
    expect_error(mirt(dat, 1, itemtype = 'notatype', nruns = 2, verbose=FALSE), 'None of the runs')
    sv <- mirt(dat, 1, pars = 'values')
    expect_warning(mirt(dat, 1, pars = sv, nruns = 2, verbose=FALSE), 'not randomized')
})
