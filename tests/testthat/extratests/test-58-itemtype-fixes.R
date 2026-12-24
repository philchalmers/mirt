# ULL quadrature, PRIOR with fixed parameters, coef(IRTpars = TRUE)

test_that('ULL agrees with the equivalent graded model', {
    # the graded model with a normal trait, where theta in the ULL is exp(theta)
    graded <- mirt(Science, 1, 'graded', SE=TRUE, TOL=1e-6, verbose=FALSE)
    ull <- mirt(Science, 1, 'ULL', SE=TRUE, TOL=1e-6, verbose=FALSE)
    expect_equal(logLik(ull), logLik(graded), tolerance=1e-6)
    expect_equal(unname(coef(ull, simplify=TRUE)$items),
                 unname(coef(graded, simplify=TRUE)$items), tolerance=1e-3)
    expect_equal(unname(sqrt(diag(vcov(ull)))), unname(sqrt(diag(vcov(graded)))), tolerance=1e-3)
    expect_equal(M2(ull, type='C2')$C2, M2(graded, type='C2')$C2, tolerance=1e-3)
    expect_equal(itemfit(ull)$S_X2, itemfit(graded)$S_X2, tolerance=1e-3)
    expect_equal(residuals(ull, verbose=FALSE), residuals(graded, verbose=FALSE), tolerance=1e-3)
    # E(exp(theta) | x) from the graded model
    theta <- matrix(seq(-6, 6, length.out=201))
    x <- extract.mirt(ull, 'data')[1:5, ] + 1L - extract.mirt(ull, 'mins')[1L]
    post <- sapply(1:5, function(p) dnorm(theta[,1]) * apply(sapply(1:4, function(i)
        probtrace(extract.item(graded, i), theta)[, x[p,i]]), 1, prod))
    eap <- colSums(post * exp(theta[,1])) / colSums(post)
    expect_equal(fscores(ull)[1:5, 1], eap, tolerance=1e-3)
    expect_s3_class(plot(ull, type='trace'), 'trellis')
    expect_s3_class(itemplot(ull, 1), 'trellis')
})

test_that('PRIOR does not affect fixed parameters', {
    dat <- expand.table(LSAT7)
    pars <- function(syntax, ...)
        subset(mirt(dat, syntax, ..., pars='values'), item == 'Item.1')
    pick <- function(sv, parname, col='value') sv[[col]][sv$parname == parname]
    sv <- pars('F = 1-5\nPRIOR = (1-5, g, norm, -1.5, .5)')
    expect_equal(pick(sv, 'g'), 0)
    expect_equal(as.character(pick(sv, 'g', 'prior.type')), 'none')
    # the order of the statements does not matter for FREE and FIXED
    sv <- pars('F = 1-5\nPRIOR = (1-5, g, norm, -1.5, .5)\nFREE = (1-5, g)')
    expect_equal(pick(sv, 'g'), plogis(-1.5), tolerance=1e-6)
    expect_equal(as.character(pick(sv, 'g', 'prior.type')), 'norm')
    sv <- pars('F = 1-5\nSTART = (1-5, a1, 1)\nPRIOR = (1-5, a1, lnorm, 1, .5)\nFIXED = (1-5, a1)')
    expect_equal(pick(sv, 'a1'), 1)
    # later START values are kept
    sv <- pars('F = 1-5\nPRIOR = (1-5, g, norm, -1.5, .5)\nSTART = (1-5, g, .3)', itemtype='3PL')
    expect_equal(pick(sv, 'g'), .3, tolerance=1e-6)
    m0 <- mirt(dat, 1, verbose=FALSE)
    m1 <- mirt(dat, 'F = 1-5\nPRIOR = (1-5, g, norm, -1.5, .5)', verbose=FALSE)
    expect_equal(coef(m0, simplify=TRUE)$items, coef(m1, simplify=TRUE)$items)
    expect_equal(extract.mirt(m1, 'logPrior'), 0)
    # keyed category in the mcm
    sv0 <- mirt(Science, 1, 'mcm', key=c(1, 2, 3, 4), pars='values')
    sv <- mirt(Science, 'F = 1-4\nPRIOR = (1-4, ak1, norm, 2, 1.5)', 'mcm', key=c(1, 2, 3, 4),
               pars='values')
    ak <- sv$parname == 'ak1'
    expect_equal(sv$est, sv0$est)
    expect_equal(sv$value[ak & !sv$est], sv0$value[ak & !sv0$est])
    expect_true(all(sv$value[ak & sv$est] == 2))
    # fixed parameters are not part of the hierarchical priors
    hyp <- 'F = 1-5
            FIXED = (1-2, a1)
            PRIOR = (1-5, a1, lnorm, mu, .5)
            HYPER = (mu, norm, 0, 1)'
    mod <- mirt(dat, hyp, verbose=FALSE)
    expect_equal(nrow(mod@Model$hyper$links), 3L)
    expect_error(mirt(dat, 'F = 1-5\nPRIOR = (1-5, g, norm, mu, .5)\nHYPER = (mu, norm, 0, 1)',
                      verbose=FALSE), 'freely estimated')
    # expbeta priors declared in the table of parameters
    sv <- mirt(dat, 1, '3PL', pars='values')
    g <- sv$parname == 'g'
    sv$prior.type[g] <- 'expbeta'
    sv$prior_1[g] <- 5
    sv$prior_2[g] <- 17
    sv$value[g] <- .2
    m1 <- mirt(dat, 1, '3PL', pars=sv, verbose=FALSE)
    m2 <- mirt(dat, 'F = 1-5\nPRIOR = (1-5, g, expbeta, 5, 17)', '3PL', verbose=FALSE)
    expect_equal(coef(m1, simplify=TRUE)$items, coef(m2, simplify=TRUE)$items, tolerance=1e-3)
})

test_that('coef(IRTpars = TRUE) for all itemtypes', {
    dat <- expand.table(LSAT7)
    irt <- function(mod, item=2, ...) coef(mod, IRTpars=TRUE, ...)[[item]]
    # no other parameterization
    for(it in c('CLL', 'spline', 'monospline', 'monopoly', 'ggum')){
        mod <- mirt(dat, 1, it, TOL=NaN, verbose=FALSE)
        expect_equal(irt(mod), coef(mod)[[2]])
    }
    # ULL: b is where the boundary curves equal .5
    ull <- mirt(Science, 1, 'ULL', SE=TRUE, verbose=FALSE)
    cf <- irt(ull, 1, printSE=TRUE)
    expect_equal(colnames(cf), c('a', 'b1', 'b2', 'b3'))
    expect_true(all(cf['SE', ] > 0))
    P <- probtrace(extract.item(ull, 1), matrix(cf['par', -1]))
    expect_equal(unname(c(sum(P[1, 2:4]), sum(P[2, 3:4]), P[3, 4])), rep(.5, 3), tolerance=1e-6)
    # ideal: b is the location with the highest probability
    ideal <- mirt(dat, 1, 'ideal', TOL=NaN, verbose=FALSE)
    P <- probtrace(extract.item(ideal, 2), matrix(irt(ideal)[, 'b']))
    expect_equal(unname(P[1, 2]), 1, tolerance=1e-6)
    # grsm has the same form as the graded model
    grsm <- mirt(Science, 1, 'grsm', SE=TRUE, verbose=FALSE)
    cf <- irt(grsm, printSE=TRUE)
    theta <- matrix(seq(-3, 3, length.out=9))
    PS <- sapply(2:4, function(k) plogis(cf[1, 1] * (theta - cf[1, k])))
    expect_equal(unname(1 - PS[,1]), unname(probtrace(extract.item(grsm, 2), theta)[,1]), tolerance=1e-6)
    expect_equal(PS[,3], unname(probtrace(extract.item(grsm, 2), theta)[,4]), tolerance=1e-6)
    # delta method by hand for b1 = -(b1 + c), with b1 constrained across the items
    V <- vcov(grsm)
    pick <- c(grep('^b1\\.', colnames(V)), which(colnames(V) == 'c.10'))
    expect_equal(cf['SE', 'b1'], sqrt(sum(V[pick, pick])), tolerance=1e-6)
    # unchanged for the unidimensional 2PL
    m2 <- mirt(dat, 1, SE=TRUE, verbose=FALSE)
    pc <- mirt(dat, 1, 'PC2PL', SE=TRUE, verbose=FALSE)
    expect_equal(irt(pc), irt(m2), tolerance=1e-2)
    # partially compensatory items with several traits
    set.seed(1)
    a <- rbind(c(1.5, 0), c(1, 0), c(0, 1.2), c(0, 1.4), c(1.2, 1.2), c(1.5, 1))
    theta <- matrix(rnorm(2000), 1000)
    P <- sapply(1:6, function(i) plogis(a[i,1]*theta[,1] + 1)^(a[i,1] > 0) *
                    plogis(a[i,2]*theta[,2] + 1)^(a[i,2] > 0))
    dat2 <- (P > matrix(runif(6000), 1000)) + 0
    colnames(dat2) <- paste0('i', 1:6)
    mod <- mirt(dat2, 'F1 = 1,2,5,6\nF2 = 3-6', c(rep('2PL', 4), 'PC2PL', 'PC2PL'),
                TOL=NaN, verbose=FALSE)
    slopes <- coef(mod)[[5]]
    cf <- irt(mod, 5)
    expect_equal(colnames(cf), c('a1', 'a2', 'b1', 'b2', 'g', 'u'))
    expect_equal(unname(cf[, c('b1', 'b2')]),
                 unname(-slopes[, c('d1', 'd2')] / slopes[, c('a1', 'a2')]))
    expect_equal(unname(cf[, c('g', 'u')]), c(0, 1))
    # items that cannot be converted still report g and u as probabilities
    mod <- mirt(dat2, 'F1 = 1,2,5,6\nF2 = 3-6', item_args=list(guess=.1), TOL=NaN, verbose=FALSE)
    expect_equal(unname(irt(mod, 5)[, 'g']), .1, tolerance=1e-6)
})

test_that('standard errors with constrained parameters', {
    dat <- expand.table(LSAT7)
    mod <- mirt(dat, 'F = 1-5
                      CONSTRAIN = (1-5, g)
                      PRIOR = (1-5, g, norm, -1.5, .5)', '3PL', SE=TRUE, verbose=FALSE)
    V <- vcov(mod)
    cf <- coef(mod, printSE=TRUE)
    irt <- coef(mod, IRTpars=TRUE, printSE=TRUE)
    # g is constrained and appears before the slope and intercept of item 2 in vcov()
    a <- cf[[2]]['par', 'a1']; d <- cf[[2]]['par', 'd']
    grad <- c(d / a^2, -1 / a)
    pick <- c('a1.5', 'd.6')
    expect_equal(irt[[2]]['SE', 'b'], sqrt(c(grad %*% V[pick, pick] %*% grad)), tolerance=1e-4)
})
