test_that('DIF() and lagrange() refits use the survey.weights of multipleGroup() models', {
    dat <- expand.table(LSAT7)
    group <- rep(c('G1', 'G2'), 500)
    w <- rep(1:4, 250)
    full <- dat[rep(1:1000, w), ]
    gfull <- group[rep(1:1000, w)]
    inv <- c(colnames(dat), 'free_means', 'free_var')
    m1 <- suppressMessages(multipleGroup(dat, 1, group = group, invariance = inv, TOL = 1e-6,
                                         survey.weights = w, verbose = FALSE))
    m2 <- multipleGroup(full, 1, group = gfull, invariance = inv, TOL = 1e-6,
                        verbose = FALSE)
    d1 <- suppressMessages(DIF(m1, 'd', scheme = 'drop', items2test = 1:2, TOL = 1e-6, verbose = FALSE))
    d2 <- DIF(m2, 'd', scheme = 'drop', items2test = 1:2, TOL = 1e-6, verbose = FALSE)
    expect_equal(d1$X2, d2$X2, tolerance = 1e-2)

    # score test for one of the constrained intercepts
    sv <- mod2values(m1)
    pick <- sv$parnum[sv$group == 'G2' & sv$parname == 'd'][1]
    l1 <- suppressMessages(lagrange(m1, pick))
    expect_equal(l1$X2, lagrange(m2, pick)$X2, tolerance = 1e-2)

    # add scheme
    ww <- function(...) DIF(..., which.par = 'd', items2test = 1:2, TOL = 1e-6, verbose = FALSE)
    inv <- c(colnames(dat)[3:5], 'free_means', 'free_var')
    m1 <- suppressMessages(multipleGroup(dat, 1, group = group, invariance = inv, TOL = 1e-6,
                                         survey.weights = w, verbose = FALSE))
    m2 <- multipleGroup(full, 1, group = gfull, invariance = inv, TOL = 1e-6, verbose = FALSE)
    expect_equal(suppressMessages(ww(m1))$X2, ww(m2)$X2, tolerance = 1e-2)
})
