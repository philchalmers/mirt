test_that('personfit() for multiple groups ignores rows without responses', {
    set.seed(1)
    J <- 6
    dat <- simdata(matrix(rep(1.2, J)), matrix(seq(-1, 1, length.out = J)), 300,
                   itemtype = '2PL')
    group <- sample(c('g1', 'g2'), 300, TRUE)
    empty <- c(3, 150)
    dat[empty, ] <- NA
    fit <- function(dat, group, ...)
        suppressMessages(multipleGroup(dat, 1, group, verbose = FALSE,
                                       invariance = c(colnames(dat), 'free_means'), ...))
    mod <- suppressWarnings(fit(dat, group))
    ref <- fit(dat[-empty, ], group[-empty], pars = mod2values(mod), TOL = NaN)
    for(method in c('EAP', 'ML')){
        pf <- personfit(mod, method = method)
        expect_equal(nrow(pf), 300)
        expect_true(all(is.na(pf[empty, ])))
        expect_equal(unname(as.matrix(pf[-empty, ])),
                     unname(as.matrix(personfit(ref, method = method))))
    }
    # supplied scores in all of the rows
    expect_equal(personfit(mod, Theta = fscores(mod)), personfit(mod))
})
