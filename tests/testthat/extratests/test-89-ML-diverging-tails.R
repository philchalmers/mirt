test_that('ML scores are infinite when the likelihood increases in a flat tail', {
    # nlm() stops near theta = -16.5 for this pattern, as the likelihood no longer visibly changes
    a <- c(1.12, 1.43, 1.05, 2.18, 1.49, 1.06, 1.56, 1.68, 1.6, 1.23, 2.12, 1.52)
    d <- c(-.62, -2.21, 1.12, -.04, -.02, .94, .82, .59, .92, .78, .07, -1.99)
    pattern <- as.integer(strsplit('000000100001', '')[[1L]])
    dat <- rbind(pattern, 1 - pattern, 1, 0)
    colnames(dat) <- paste0('Item_', 1:12)
    sv <- mirt(dat, 1, '3PL', pars = 'values')
    sv$value[sv$parname == 'a1'] <- a
    sv$value[sv$parname == 'd'] <- d
    sv$value[sv$parname == 'g'] <- .2
    sv$est <- FALSE
    mod <- mirt(dat, 1, '3PL', pars = sv, TOL = NaN, verbose = FALSE)

    logLik <- function(theta){
        P <- .2 + .8 * plogis(a * theta + d)
        sum(log(ifelse(pattern == 1, P, 1 - P)))
    }
    expect_true(all(logLik(-60) > sapply(seq(-10, 10, by = .1), logLik)))
    fs <- fscores(mod, method = 'ML', response.pattern = pattern)
    expect_equal(as.numeric(fs[, 'F1']), -Inf)
    expect_true(is.na(fs[, 'SE_F1']))

    # finite maximum
    pattern <- rep(0:1, 6)
    fs <- fscores(mod, method = 'ML', response.pattern = pattern)
    expect_equal(as.numeric(fs[, 'F1']), optimize(logLik, c(-6, 6), maximum = TRUE)$maximum,
                 tolerance = 1e-3)
})
