set.seed(1234)
N <- 500
a <- matrix(rlnorm(6, .2, .2))
dat2 <- simdata(a, matrix(rnorm(6)), N, itemtype='2PL')
dat3 <- simdata(a, cbind(rnorm(6, 1, .3), rnorm(6, -1, .3)), N, itemtype='graded')
lvls <- c('never', 'sometimes', 'always')
make_factors <- function(dat, labels, ...)
    as.data.frame(lapply(as.data.frame(dat), function(x)
        factor(labels[x + 1], levels=labels, ...)))
values <- function(mod) mod2values(mod)$value
fit <- function(...) mirt(..., verbose=FALSE)

test_that('logical responses', {
    ref <- fit(dat2)
    expect_equal(values(fit(dat2 == 1)), values(ref))
    mod <- fit(as.data.frame(dat2 == 1))
    expect_equal(values(mod), values(ref))
    pat <- dat2[1:4, ]
    expect_equal(fscores(mod, response.pattern=pat == 1), fscores(ref, response.pattern=pat))
    expect_equal(itemstats(dat2 == 1), itemstats(dat2))
    miss <- dat2 == 1
    miss[1:10, 1] <- NA
    expect_equal(unname(extract.mirt(fit(miss), 'data')[1:11, 1]), c(rep(NA, 10), dat2[[11, 1]]))
})

test_that('factor responses', {
    ref <- fit(dat3)
    fdat <- make_factors(dat3, lvls)
    expect_message(mod <- fit(fdat), 'never < sometimes < always')
    expect_equal(values(mod), values(ref))
    expect_no_message(fit(make_factors(dat3, lvls, ordered=TRUE)))
    expect_no_message(fit(fdat, technical=list(message=FALSE)))
    # one message for all of the runs
    msg <- capture_messages(fit(fdat, nruns=2))
    expect_equal(sum(grepl('order of their levels', msg)), 1)

    # numbers as labels are used as is, whatever the order of the levels
    num <- as.data.frame(lapply(as.data.frame(dat3 * 5), function(x) factor(as.character(x))))
    expect_equal(levels(num[[1]]), c('0', '10', '5'))
    expect_no_message(mod <- fit(num))
    expect_equal(values(mod), values(ref))

    # mixed column types
    mixed <- data.frame(dat2[ ,1:3] == 1, fdat[ ,4:6])
    expect_equal(values(suppressMessages(fit(mixed))), values(fit(cbind(dat2[ ,1:3], dat3[ ,4:6]))))
    expect_error(fit(as.matrix(fdat)), 'likert2int')
    expect_equal(itemstats(fdat)$overall$alpha, itemstats(dat3)$overall$alpha)
})

test_that('response patterns are matched by the factor labels', {
    # one of the levels was never observed
    fdat <- make_factors(dat3, lvls)
    fdat[] <- lapply(fdat, factor, levels=c('never', 'rarely', 'sometimes', 'always'))
    mod <- suppressMessages(fit(fdat))
    ref <- fit(dat3)
    fs <- fscores(ref, response.pattern=dat3[1:5, ])
    expect_equal(fscores(mod, response.pattern=fdat[1:5, ]), fs)
    # levels in another order, and only those in the new data
    pat <- as.data.frame(lapply(fdat[1:5, ], function(x) factor(as.character(x))))
    expect_equal(fscores(mod, response.pattern=pat), fs)
    expect_equal(fscores(mod, response.pattern=unname(pat)), fs)
    expect_equal(fscores(mod, response.pattern=pat[ ,6:1]), fs)
    expect_equal(fscores(mod, response.pattern=pat[1, ]), fs[1, , drop=FALSE], ignore_attr=TRUE)
    pat[1, 1] <- NA
    pat2 <- pat
    pat2[[1]] <- factor(c('rarely', as.character(pat[[1]])[-1]))
    expect_warning(fs2 <- fscores(mod, response.pattern=pat2), 'rarely')
    expect_equal(fs2, fscores(mod, response.pattern=pat))
    expect_error(fscores(ref, response.pattern=pat), 'not estimated from factors')
})

test_that('numeric and logical groups', {
    num <- rep(c(10, 2), each=N/2)
    inv <- c(colnames(dat2), 'free_means', 'free_var')
    ref <- multipleGroup(dat2, 1, factor(num), invariance=inv, verbose=FALSE)
    mod <- multipleGroup(dat2, 1, num, invariance=inv, verbose=FALSE)
    expect_equal(extract.mirt(mod, 'groupNames'), c('2', '10'))
    expect_equal(mod2values(mod), mod2values(ref))
    expect_equal(coef(extract.group(mod, '10')), coef(extract.group(ref, '10')))
    expect_equal(fscores(mod), fscores(ref))
    lgl <- multipleGroup(dat2, 1, num == 10, invariance=inv, verbose=FALSE)
    expect_equal(extract.mirt(lgl, 'groupNames'), c('FALSE', 'TRUE'))
    expect_equal(values(lgl), values(ref))

    # missing groups are removed
    num[1:5] <- NA
    expect_message(mod <- multipleGroup(dat2, 1, num, invariance=inv, verbose=FALSE), 'NA values')
    expect_equal(nrow(extract.mirt(mod, 'data')), N - 5)
    expect_error(multipleGroup(dat2, 1, num[-1], verbose=FALSE), 'group input')

    # factor responses in multiple-group models
    fdat <- make_factors(dat2, c('no', 'yes'))
    grp <- rep(1:2, each=N/2)
    expect_no_message(mod <- multipleGroup(fdat, 1, grp, invariance=inv, verbose=FALSE))
    expect_equal(fscores(extract.group(mod, '2'), response.pattern=fdat[1:3, ]),
                 fscores(extract.group(mod, '2'), response.pattern=dat2[1:3, ] + 1))
})

test_that('other estimation functions', {
    grp <- rep(0:1, each=N/2)
    fdat <- make_factors(dat2, c('no', 'yes'))
    expect_equal(values(mdirt(fdat, 2, group=grp, verbose=FALSE, technical=list(set.seed=1))),
                 values(mdirt(dat2, 2, group=factor(grp), verbose=FALSE,
                              technical=list(set.seed=1))))
    spec <- c(1,1,1,2,2,2)
    expect_equal(bfactor(fdat, spec, group=grp, pars='values', verbose=FALSE)$value,
                 bfactor(dat2, spec, group=factor(grp), pars='values', verbose=FALSE)$value)
    covdata <- data.frame(x=rnorm(N))
    expect_equal(mixedmirt(fdat, covdata, 1, fixed=~ 0 + items + x, pars='values'),
                 mixedmirt(dat2, covdata, 1, fixed=~ 0 + items + x, pars='values'))

})

test_that('fixedCalib() matches the labels to the old model', {
    dat <- simdata(matrix(1.2, 9), matrix(seq(-1, 1, length.out=9)), 1000, itemtype='2PL')
    fdat <- make_factors(dat, c('no', 'yes'))
    old <- 1:500
    new <- fdat[-old, ]
    new[1:8] <- lapply(new[1:8], factor, levels=c('yes', 'no'))
    calib <- function(data, old_mod)
        values(fixedCalib(data, 1, old_mod, PAU='NWU', verbose=FALSE))
    expect_equal(calib(new, fit(fdat[old, 1:8])),
                 calib(as.data.frame(dat[-old, ] + 1), fit(dat[old, 1:8] + 1)))
})
