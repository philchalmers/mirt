test_that('Oakes SEs for empirical histograms equal the numerical SEs', {
    set.seed(1)
    N <- 1000; J <- 8
    a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
    dat <- simdata(a, d, N, itemtype = '2PL')
    se <- function(...) sqrt(diag(vcov(mirt(dat, 1, SE = TRUE, verbose = FALSE, TOL = 1e-6, ...))))
    # fix the first item to identify the model
    sv <- mirt(dat, 1, dentype = 'EH', pars = 'values')
    pick <- sv$item == 'Item_1' & sv$parname %in% c('a1', 'd')
    sv$value[pick] <- c(1, 0)
    sv$est[pick] <- FALSE
    # was off by up to 4%, as the perturbed E-step table was reused as the histogram
    expect_equal(se(dentype = 'EH', pars = sv, SE.type = 'Oakes'),
                 se(dentype = 'EH', pars = sv, SE.type = 'Richardson'), tolerance = 1e-4)
    expect_equal(se(dentype = 'EHW', SE.type = 'Oakes'),
                 se(dentype = 'EHW', SE.type = 'Richardson'), tolerance = 1e-4)
    # the information matrix is symmetric before any averaging
    mod <- mirt(dat, 1, dentype = 'EH', pars = sv, SE = TRUE, verbose = FALSE, TOL = 1e-6,
                technical = list(symmetric = FALSE))
    info <- solve(vcov(mod))
    expect_equal(unname(info), unname(t(info)), tolerance = 1e-5)
})
