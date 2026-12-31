set.seed(1234)
N <- 300
J <- 15
a <- rlnorm(J, .2, .2)
d <- rnorm(J)
Theta <- matrix(rnorm(N))

# model with fixed parameters
fixed_mod <- function(dat, model, itemtype, g = 0){
    sv <- mirt(dat, model, itemtype, pars='values')
    for(nm in paste0('a', 1:2)){
        pick <- sv$parname == nm & sv$value != 0
        sv$value[pick] <- a[match(sv$item[pick], colnames(dat))]
    }
    sv$value[sv$parname == 'd'] <- d
    sv$value[sv$parname == 'g'] <- g
    sv$est <- FALSE
    mirt(dat, model, itemtype, pars=sv, TOL=NaN, verbose=FALSE)
}

test_that('WLE scores for 3PL items solve the equation in Warm (1989)', {
    g <- .2
    dat <- simdata(a, d, N, itemtype='3PL', guess=g, Theta=Theta)
    dat[1, 1:5] <- NA
    dat[2, ] <- 0
    dat[3, ] <- 1
    mod <- fixed_mod(dat, 1, '3PL', g=g)
    fs <- fscores(mod, method='WLE', full.scores.SE=TRUE)
    warm <- function(theta, x){
        L <- plogis(a * theta + d)
        P <- g + (1 - g) * L
        dP <- (1 - g) * a * L * (1 - L)
        d2P <- dP * a * (1 - 2*L)
        obs <- !is.na(x)
        sum(((x - P) * dP / (P * (1 - P)))[obs]) +
            sum((dP * d2P / (P * (1 - P)))[obs]) / (2 * sum((dP^2 / (P * (1 - P)))[obs]))
    }
    for(i in 1:20){
        est <- uniroot(warm, fs[i, 1] + c(-.5, .5), x=dat[i, ], tol=1e-9)$root
        expect_equal(unname(fs[i, 1]), est, tolerance=1e-5)
        slope <- (warm(est + 1e-4, dat[i, ]) - warm(est - 1e-4, dat[i, ])) / 2e-4
        expect_equal(unname(fs[i, 2]), 1 / sqrt(-slope), tolerance=1e-4)
    }
    # used by personfit(). For WLE scores the r0 term in Snijders (2001) is J / (2 * I), which is
    # minus the gradient of the log-likelihood
    if('Zh.star' %in% names(formals(personfit))){
        pf <- personfit(mod, Theta=fs[ ,1, drop=FALSE], Zh.star=TRUE)
        L <- t(plogis(outer(a, fs[ ,1]) + d))
        P <- g + (1 - g) * L
        dP <- t(t((1 - g) * L * (1 - L)) * a)
        d2P <- dP * t(t(1 - 2*L) * a)
        w <- log(P / (1 - P))
        r <- dP / (P * (1 - P))
        cn <- rowSums(dP * w) / rowSums(dP * r)
        r0 <- rowSums(r * d2P) / (2 * rowSums(dP * r))
        wt <- w - cn * r
        lz <- (rowSums((dat - P) * w) + cn * r0) / sqrt(rowSums(wt^2 * P * (1 - P)))
        expect_equal(pf$Zh.star[-1], unname(lz)[-1], tolerance=1e-4)
    }
})

test_that('WLE scores are unchanged where Warm (1989) maximizes the weighted likelihood', {
    dat <- simdata(a, cbind(d + 1, d - 1), N, itemtype='graded', Theta=Theta)
    mod <- mirt(dat, 1, 'graded', verbose=FALSE)
    fs <- fscores(mod, method='WLE')
    objective <- function(theta, x)
        sum(log(sapply(1:J, function(i) probtrace(extract.item(mod, i), theta)[x[i] + 1]))) +
            log(testinfo(mod, theta)) / 2
    for(i in 1:4)
        expect_equal(unname(fs[i, 1]), tolerance=1e-4,
                     optimize(objective, fs[i, 1] + c(-1, 1), x=dat[i, ], maximum=TRUE, tol=1e-8)$maximum)
})

test_that('WLE scores for several traits', {
    # with simple structure each trait has the scores from its own unidimensional model
    g <- .15
    dat <- simdata(a, d, N, itemtype='3PL', guess=g, Theta=Theta)
    dat[1, 9:15] <- NA
    dat[2, 1:3] <- NA
    mod <- fixed_mod(dat, 'F1 = 1-8
                           F2 = 9-15', '3PL', g=g)
    # nothing is known about the second trait of the first person
    expect_warning(fs <- fscores(mod, method='WLE', full.scores.SE=TRUE), 'NAs returned')
    expect_true(all(is.na(fs[1, ])))
    sv <- function(items){
        sub <- mirt(dat[ ,items], 1, '3PL', pars='values', technical=list(warn=FALSE))
        sub$value[sub$parname == 'a1'] <- a[items]
        sub$value[sub$parname == 'd'] <- d[items]
        sub$value[sub$parname == 'g'] <- g
        m <- mirt(dat[ ,items], 1, '3PL', pars=sub, TOL=NaN, verbose=FALSE,
                  technical=list(warn=FALSE))
        suppressWarnings(fscores(m, method='WLE', full.scores.SE=TRUE))
    }
    f1 <- sv(1:8)
    f2 <- sv(9:15)
    expect_equal(unname(fs[-1, ]), unname(cbind(f1[ ,1], f2[ ,1], f1[ ,2], f2[ ,2])[-1, ]),
                 tolerance=1e-5)
    acov <- suppressWarnings(fscores(mod, method='WLE', return.acov=TRUE))
    expect_equal(sqrt(diag(acov[[3]])), unname(fs[3, 3:4]), tolerance=1e-5)
})

test_that('WLE scores are less biased than ML scores for 3PL items', {
    J <- 30
    a <- rep(c(1, 1.5, 2), 10)
    d <- -a * rep(seq(-2, 2, length.out=10), each=3)
    theta <- rep(c(-1.5, 0, 1.5), each=1000)
    dat <- simdata(a, d, itemtype='3PL', guess=.2, Theta=matrix(theta))
    sv <- mirt(dat, 1, '3PL', pars='values')
    sv$value[sv$parname == 'a1'] <- a
    sv$value[sv$parname == 'd'] <- d
    sv$value[sv$parname == 'g'] <- .2
    mod <- mirt(dat, 1, '3PL', pars=sv, TOL=NaN, verbose=FALSE)
    fs <- fscores(mod, method='WLE')
    expect_true(all(abs(tapply(fs[ ,1] - theta, theta, mean)) < .06))
})

test_that('WLE scores with intercepts from an item design', {
    dat <- simdata(a, d, itemtype='2PL', Theta=Theta)
    mod <- mirt(dat, 1, '2PL', itemdesign=data.frame(x=rep(0:2, 5)), item.formula = ~ x,
                verbose=FALSE)
    fs <- fscores(mod, method='WLE')
    pars <- mod@ParObjects$pars
    slope <- sapply(1:J, function(i) pars[[i]]@par[pars[[i]]@nfixedeffects + 1])
    int <- sapply(1:J, function(i){
        k <- seq_len(pars[[i]]@nfixedeffects)
        sum(pars[[i]]@fixed.design * pars[[i]]@par[k]) + pars[[i]]@par[length(k) + 2]
    })
    for(i in 1:5){
        P <- plogis(slope * fs[i, 1] + int)
        v <- P * (1 - P)
        expect_equal(0, tolerance=1e-4, sum(slope * (dat[i, ] - P)) +
                         sum(slope^3 * v * (1 - 2*P)) / (2 * sum(slope^2 * v)))
    }
})
