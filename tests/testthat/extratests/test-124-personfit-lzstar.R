set.seed(1234)
N <- 500
J <- 12
a <- rlnorm(J, .2, .3)
d <- rnorm(J)
g <- rep(c(0, .2), J/2)

# model with fixed parameters
fixed_mod <- function(dat, a, d, g = 0){
    sv <- mirt(dat, 1, '3PL', pars='values')
    sv$value[sv$parname == 'a1'] <- a
    sv$value[sv$parname == 'd'] <- d
    sv$value[sv$parname == 'g'] <- g
    sv$est <- FALSE
    mirt(dat, 1, '3PL', pars=sv, TOL=NaN, verbose=FALSE)
}

# lz* for dichotomous items, written as in Snijders (2001) and Magis, Raiche, and Beland (2012)
snijders <- function(dat, theta, r0){
    sapply(seq_len(nrow(dat)), function(n){
        L <- plogis(a * theta[n] + d)
        P <- g + (1 - g) * L
        dP <- (1 - g) * a * L * (1 - L)
        w <- log(P / (1 - P))
        r <- dP / (P * (1 - P))
        cn <- sum(dP * w) / sum(dP * r)
        wt <- w - cn * r
        (sum((dat[n, ] - P) * w) + cn * r0[n]) / sqrt(sum(wt^2 * P * (1 - P)))
    })
}

test_that('Zh.star equals the formula in Snijders (2001)', {
    dat <- simdata(a, d, N, itemtype='3PL', guess=g)
    mod <- fixed_mod(dat, a, d, g)
    MAP <- fscores(mod, method='MAP')
    expect_equal(personfit(mod, Theta=MAP, Zh.star=TRUE)$Zh.star,
                 snijders(dat, MAP[,1], r0=-MAP[,1]), tolerance=1e-3)
    ML <- suppressWarnings(fscores(mod, method='ML'))
    pick <- is.finite(ML[,1])
    expect_equal(personfit(mod, Theta=ML, Zh.star=TRUE)$Zh.star[pick],
                 snijders(dat, ML[,1], r0=numeric(N))[pick], tolerance=1e-3)
    # the default output does not change
    expect_equal(personfit(mod, Theta=MAP), personfit(mod, Theta=MAP, Zh.star=TRUE)[ ,1:5])
})

test_that('Zh.star has the correct Type I error rate', {
    # two correlated traits with polytomous items, some of which load on both traits
    set.seed(4321)
    slopes <- cbind(rep(c(1.5, 0, 1), each=10), rep(c(0, 1.5, 1), each=10))
    Theta <- matrix(rnorm(6000), 3000) %*% chol(matrix(c(1, .4, .4, 1), 2))
    dat <- simdata(slopes, matrix(c(1, -1), 30, 2, byrow=TRUE) + rnorm(30),
                   itemtype='graded', Theta=Theta)
    mod <- mirt(dat, 'F1 = 1-10,21-30
                      F2 = 11-30
                      COV = F1*F2', verbose=FALSE)
    # exactly standardized at the true scores
    z <- personfit(mod, Theta=Theta, Zh.star=TRUE)$Zh.star
    expect_lt(abs(mean(z)), .07)
    expect_equal(sd(z), 1, tolerance=.05)
    # the SD is slightly below 1 for shrunken estimates, and approaches 1 as the test gets longer
    for(method in c('EAP', 'MAP')){
        pf <- personfit(mod, method=method, Zh.star=TRUE)
        expect_equal(sd(pf$Zh.star), 1, tolerance=.1)
        expect_lt(sd(pf$Zh), .85)
        expect_equal(mean(pf$Zh.star < -1.645), .05, tolerance=.25) # relative
        expect_lt(mean(pf$Zh < -1.645), .025)
    }
})

test_that('Zh.star with multiple groups, missing data, and undefined values', {
    dat <- simdata(a, d, N, itemtype='2PL')
    dat[1:5, 1:4] <- NA
    dat[6, -1] <- NA
    group <- rep(c('B', 'A'), N/2)
    mod <- multipleGroup(dat, 1, group, verbose=FALSE)
    pf <- personfit(mod, Zh.star=TRUE)
    expect_equal(colnames(pf), c('outfit', 'z.outfit', 'infit', 'z.infit', 'Zh', 'Zh.star'))
    for(gr in c('A', 'B'))
        expect_equal(pf$Zh.star[group == gr],
                     personfit(extract.group(mod, gr), Zh.star=TRUE)$Zh.star)
    # one response only
    expect_equal(which(is.na(pf$Zh.star)), 6)

    # missing responses are the same as a shorter test
    dat <- dat[-6, ]
    mod <- fixed_mod(dat, a, d)
    short <- fixed_mod(dat[ ,5:J], a[5:J], d[5:J])
    Theta <- matrix(seq(-1, 1, length.out=nrow(dat)))
    expect_equal(personfit(mod, Theta=Theta, Zh.star=TRUE)$Zh.star[1:5],
                 personfit(short, Theta=Theta, Zh.star=TRUE)$Zh.star[1:5])
})
