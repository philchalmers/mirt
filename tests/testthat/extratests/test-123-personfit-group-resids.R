set.seed(1234)
N <- 400
dat <- simdata(matrix(rlnorm(6, .2, .2)), matrix(c(1.5, -1.5), 6, 2, byrow=TRUE), N,
               itemtype='graded')
dat[1:20, 2] <- NA
group <- rep(c('B', 'A', 'B', 'B'), N/4)  # unequal and mixed order

test_that('personfit() returns residuals for multiple-group models', {
    mod <- multipleGroup(dat, 1, group, verbose=FALSE)
    Theta <- fscores(mod)
    res <- personfit(mod, return.resids=TRUE)
    expect_equal(names(res), c('resid', 'std.resid'))
    expect_equal(dim(res$resid), dim(dat))
    expect_equal(colnames(res$std.resid), colnames(dat))
    expect_equal(is.na(res$resid), is.na(dat), ignore_attr=TRUE)
    expect_equal(res, personfit(mod, Theta=Theta, return.resids=TRUE))

    # direct computation, item by item
    for(g in c('A', 'B')){
        pick <- group == g
        for(i in 1:6){
            P <- probtrace(extract.item(mod, i, group=g), Theta[pick, , drop=FALSE])
            E <- as.vector(P %*% 0:2)
            V <- as.vector(P %*% (0:2)^2) - E^2
            expect_equal(res$resid[pick, i], unname(dat[pick, i]) - E, tolerance=1e-6)
            expect_equal(res$std.resid[pick, i], (unname(dat[pick, i]) - E) / sqrt(V),
                         tolerance=1e-6)
        }
    }
})

test_that('personfit() keeps rows without any responses', {
    dat2 <- dat
    dat2[c(3, 10), ] <- NA
    mod1 <- suppressWarnings(mirt(dat2, 1, verbose=FALSE))
    mod2 <- suppressWarnings(multipleGroup(dat2, 1, group, verbose=FALSE))
    for(mod in list(mod1, mod2)){
        res <- personfit(mod, return.resids=TRUE)
        for(type in names(res))
            expect_equal(is.na(res[[type]]), is.na(dat2), ignore_attr=TRUE)
        pf <- personfit(mod)
        expect_s3_class(pf, 'data.frame')
        expect_equal(which(is.na(pf$Zh)), c(3, 10))
        expect_equal(dim(personfit(mod, stats.only=FALSE)), c(N, 11))
    }
})
