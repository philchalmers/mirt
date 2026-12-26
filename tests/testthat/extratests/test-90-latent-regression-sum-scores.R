test_that('sum-score EAPs and reliability with latent regression', {
    set.seed(12)
    N <- 1000
    covdata <- data.frame(x=rbinom(N, 1, .5), z=rnorm(N))
    Theta <- with(covdata, 1.4*x + .5*z) + rnorm(N)
    dat <- simdata(matrix(1, 10), seq(-1.5, 1, length.out=10), itemtype='2PL', Theta=matrix(Theta))
    mod <- mirt(dat, 1, 'Rasch', covdata=covdata, formula = ~ x + z, verbose=FALSE)

    # same as averaging over the predicted distribution of each person
    pars <- coef(mod, simplify=TRUE)
    mus <- as.vector(cbind(1, covdata$x, covdata$z) %*% coef(mod)$lr.betas[,1])
    theta <- seq(-7, 8, length.out=151)
    prior <- rowMeans(sapply(mus, function(m) dnorm(theta, m, sqrt(pars$cov[1]))))
    prior <- prior / sum(prior)
    like <- matrix(1, 1, length(theta))
    for(i in 1:10){
        P <- probtrace(extract.item(mod, i), matrix(theta))
        like <- rbind(t(t(like) * P[,1]), 0) + rbind(0, t(t(like) * P[,2]))
    }
    post <- t(t(like) * prior)
    fs <- fscores(mod, method='EAPsum', full.scores=FALSE, verbose=FALSE)
    expect_equal(fs$F1, as.vector(post %*% theta / rowSums(post)), tolerance=1e-3)
    expect_equal(fs$expected, N * rowSums(post), tolerance=1e-3)
    expect_true(all(fs$std.res < 3))

    # new response patterns are scored with the distribution of the fitted model
    full <- fscores(mod, method='EAPsum')
    expect_equal(fscores(mod, method='EAPsum', response.pattern=dat[1:3, ],
                         covdata=covdata[1:3, ])[, 'F1'], full[1:3, 1], tolerance=1e-6)

    # reliability uses the total variance
    var_total <- pars$cov[1] + mean((mus - mean(mus))^2)
    TI <- testinfo(mod, matrix(theta))
    expect_equal(marginal_rxx(mod), sum(TI / (TI + 1/var_total) * prior), tolerance=1e-3)
    fs <- fscores(mod, method='EAPsum', full.scores.SE=TRUE)
    expect_equal(marginal_rxx(mod), as.numeric(empirical_rxx(fs)), tolerance=.05)
})
