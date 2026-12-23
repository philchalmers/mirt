fit <- function(...) suppressMessages(mirt(..., verbose = FALSE, TOL = 1e-7))
set.seed(1)
N <- 2000
w <- exp(rnorm(N, sd = .7))
w <- w / mean(w)
dat <- simdata(matrix(c(1, 1, 1, 1.3, 1)), matrix(c(-1, -.5, 0, .5, 1)), N, '2PL')

test_that('lagrange() is corrected for sampling weights', {
    sfit <- function(...) fit(dat, ..., survey.weights = w, survey.weights.type = 'sampling')
    m0 <- sfit(1, 'Rasch')
    a1 <- with(mod2values(m0), parnum[parname == 'a1'])
    out <- lagrange(m0, list(a1[1], a1[4], a1[1:2]))
    LR <- lapply(c('(1, a1)', '(4, a1)', '(1, 2, a1)'), function(x)
        anova(m0, sfit(paste0('F = 1-5\nFREE = ', x), 'Rasch', SE = TRUE)))
    getX2 <- function(x) x$X2[2]
    expect_equal(out$X2, sapply(LR, getX2), tolerance = .15)
    # for one fixed parameter the scale is the ratio of the robust and the model-based variance of
    # the freed parameter, both evaluated at the constrained estimates
    ratio <- sapply(a1[c(1, 4)], function(pn){
        sv <- mod2values(m0)
        sv$est[pn] <- TRUE
        V <- lapply(c('sampling', 'frequency'), function(type)
            suppressMessages(vcov(mirt(dat, 1, pars = sv, TOL = NaN, SE = TRUE, survey.weights = w,
                                       survey.weights.type = type, verbose = FALSE))))
        nm <- paste0('a1.', pn)
        V[[1]][nm, nm] / V[[2]][nm, nm]
    })
    expect_equal(attr(out, 'X2_scale')[1:2], ratio, tolerance = 1e-4)
    expect_equal(attr(out, 'p_df')[1:2], c(1, 1))
    expect_equal(attr(out, 'p_df')[3], attr(LR[[3]], 'p_df'), tolerance = .1)
    expect_equal(out$p[1:2], pchisq(out$X2[1:2], 1, lower.tail = FALSE))

    # equality constraints
    con <- sfit('F = 1-5\nCONSTRAIN = (1-5, a1)')
    out <- lagrange(con, list(a1[4], a1[4:5], a1, a1[1:4]))
    expect_equal(out$df, c(1, 2, 4, 4))
    aov <- anova(con, sfit(1, SE = TRUE))
    expect_equal(out$X2[3], aov$X2[2], tolerance = .15)
    expect_equal(attr(out, 'X2_scale')[3], attr(aov, 'X2_scale'), tolerance = .1)
    # freeing all members is the same hypothesis as freeing all but one
    for(nm in c('X2_scale', 'p_df'))
        expect_equal(attr(out, nm)[3], attr(out, nm)[4], tolerance = 1e-3)
    expect_equal(out$X2[3], out$X2[4], tolerance = 1e-3)
})

test_that('lagrange() with sampling weights in multiple groups', {
    group <- rep(c('G1', 'G2'), N / 2)
    mfit <- function(inv, ...) suppressMessages(
        multipleGroup(dat, 1, group = group, verbose = FALSE, TOL = 1e-7, survey.weights = w,
                      survey.weights.type = 'sampling',
                      invariance = c(inv, 'free_means', 'free_var'), ...))
    mod <- mfit(colnames(dat))
    v <- mod2values(mod)
    pn <- lapply(c('G1', 'G2'), function(g)
        v$parnum[v$item == colnames(dat)[1] & v$group == g & v$parname %in% c('a1', 'd')])
    out <- lagrange(mod, pn)
    aov <- anova(mod, mfit(colnames(dat)[-1], SE = TRUE))
    expect_equal(out$X2[1], out$X2[2], tolerance = 1e-3)
    expect_equal(out$X2[1], aov$X2[2], tolerance = .15)
    expect_equal(attr(out, 'X2_scale')[1], attr(aov, 'X2_scale'), tolerance = .1)
})

test_that('other weights are not corrected', {
    m <- fit(dat, 1, 'Rasch', survey.weights = w)
    a1 <- with(mod2values(m), parnum[parname == 'a1'])
    expect_null(attr(lagrange(m, a1[1]), 'X2_scale'))
})
