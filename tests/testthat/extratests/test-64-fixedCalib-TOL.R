set.seed(1)
J <- 9
dat <- simdata(matrix(1.2, J), matrix(seq(-1.5, 1.5, length.out = J)), 600, '2PL')
old <- mirt(dat[1:300, 1:7], 1, verbose = FALSE)
# the empirical histogram converges slowly, which gives a warning
calib <- function(...) fixedCalib(dat[301:600, ], 1, old, technical = list(warn = FALSE), ...)
pars <- function(mod) coef(mod, simplify = TRUE)$items

test_that('fixedCalib() accepts TOL and verbose', {
    for(PAU in c('NWU', 'OWU', 'MWU')){
        default <- calib(PAU = PAU)
        # default TOL
        expect_equal(pars(calib(PAU = !!PAU, TOL = 1e-4)), pars(default))
        expect_equal(logLik(calib(PAU = !!PAU, verbose = FALSE)), logLik(default))
        # TOL is used in the calibration
        loose <- calib(PAU = PAU, TOL = .05)
        expect_false(isTRUE(all.equal(pars(loose)[8:9, ], pars(default)[8:9, ])))
        # items from the old model stay fixed
        expect_equal(pars(loose)[1:7, ], pars(old))
    }
})
