set.seed(1)
J <- 6
N <- 600
a <- matrix(rep(1.2, J))
d <- cbind(seq(0, 2, length.out = J), seq(-2, 0, length.out = J))
group <- rep(c('g1', 'g2'), N / 2)
dich <- simdata(a, d[ ,1, drop = FALSE], N, itemtype = '2PL')

test_that('LD residuals work when a group is missing a category', {
    dat <- simdata(a, d, N, itemtype = 'graded')
    dat[group == 'g2' & dat[ ,1] == 2, 1] <- 1
    mod <- multipleGroup(dat, 1, group, invariance = colnames(dat), verbose = FALSE)
    LD <- residuals(mod, type = 'LD', tables = TRUE, verbose = FALSE)
    obs <- LD$g2$Item_1_Item_2$Obs
    expect_equal(dim(obs), c(3, 3))
    expect_equal(as.vector(obs), as.vector(table(factor(dat[group == 'g2', 1], levels = 0:2),
                                                 dat[group == 'g2', 2])))
    # statistic from the observed and expected tables
    Exp <- LD$g2$Item_1_Item_2$Exp
    LD <- residuals(mod, type = 'LD', verbose = FALSE)
    expect_equal(LD$g2[2, 1], sum((obs - Exp)^2 / Exp))
})

test_that('imputeMissing() works with multiple groups and empty rows', {
    dat <- dich
    dat[cbind(sample(N, 100), sample(J, 100, TRUE))] <- NA
    dat[c(3, 50), ] <- NA
    mod <- suppressWarnings(multipleGroup(dat, 1, group, invariance = colnames(dat),
                                          verbose = FALSE,
                                          technical = list(removeEmptyRows = FALSE)))
    full <- imputeMissing(mod, fscores(mod))
    expect_equal(dim(full), dim(dat))
    expect_true(all(is.na(full[c(3, 50), ])))
    expect_false(anyNA(full[-c(3, 50), ]))
    observed <- !is.na(dat)
    expect_equal(unname(full[observed]), unname(dat[observed]))
})

test_that('information plots work for two-dimensional multiple-group models', {
    a2 <- cbind(rep(c(1.2, 0), each = 3), rep(c(0, 1.2), each = 3))
    dat <- simdata(a2, d[ ,1, drop = FALSE], N, itemtype = '2PL')
    mod <- multipleGroup(dat, 'F1 = 1-3
                               F2 = 4-6', group, quadpts = 9, verbose = FALSE)
    for(type in c('info', 'infocontour', 'SE', 'RE', 'infotrace'))
        expect_s3_class(plot(mod, type = type), 'trellis')
    # information in g2 at the default angle
    p <- plot(mod, type = 'info', npts = 80)
    Theta <- as.matrix(expand.grid(seq(-6, 6, length.out = 20), seq(-6, 6, length.out = 20)))
    info <- testinfo(extract.group(mod, 'g2'), Theta, degrees = c(45, 45))
    expect_equal(as.vector(p$panel.args.common$z)[401:800], as.vector(info))
})

test_that('score plots work for three-dimensional models', {
    a3 <- cbind(1.2, rep(c(1, 0), each = 3), rep(c(0, 1), each = 3))
    dat <- simdata(a3, d[ ,1, drop = FALSE], N, itemtype = '2PL')
    mod <- bfactor(dat, rep(1:2, each = 3), quadpts = 11, verbose = FALSE)
    expect_s3_class(plot(mod, type = 'score'), 'trellis')
    expect_s3_class(plot(mod, type = 'scorecontour'), 'trellis')
})

test_that('JSI residuals use the priors and constraints of the original model', {
    mod <- mirt(dich, 'F = 1-6
                       PRIOR = (1-6, g, norm, -1.5, 0.5)', itemtype = '3PL', verbose = FALSE)
    JSI <- residuals(mod, type = 'JSI', fold = FALSE, verbose = FALSE)
    refit <- mirt(dich[ ,-6], 'F = 1-5
                               PRIOR = (1-5, g, norm, -1.5, 0.5)', itemtype = '3PL', SE = TRUE,
                  verbose = FALSE)
    slopes <- sapply(coef(refit, printSE = TRUE)[1:5], function(x) x[1:2, 'a1'])
    full <- sapply(coef(mod)[1:5], function(x) x[1, 'a1'])
    expect_equal(unname(unclass(JSI)[6, 1:5]), unname((full - slopes[1, ]) / slopes[2, ]),
                 tolerance = .02)

    # equal slopes, so the statistics are equal as well
    mod <- mirt(dich, 'F = 1-6
                       CONSTRAIN = (1-6, a1)', verbose = FALSE)
    JSI <- residuals(mod, type = 'JSI', fold = FALSE, verbose = FALSE)
    expect_equal(unname(JSI[6, 1:5]), rep(unname(JSI[6, 1]), 5), tolerance = 1e-4)

    # multiple groups
    mod <- multipleGroup(dich, 1, group, invariance = c(colnames(dich), 'free_means'),
                         verbose = FALSE)
    JSI <- residuals(mod, type = 'JSI', verbose = FALSE)
    expect_equal(names(JSI), c('g1', 'g2'))
    expect_equal(sum(is.na(JSI$g2)), J)
})

test_that('empirical item plots work for mixture models', {
    dat <- rbind(simdata(a, d[ ,1, drop = FALSE], N, itemtype = '2PL'),
                 simdata(a, d[J:1, 1, drop = FALSE] - 1.5, N, itemtype = '2PL'))
    mod <- multipleGroup(dat, 1, itemtype = 'Rasch', dentype = 'mixture-2', GenRandomPars = FALSE,
                         verbose = FALSE)
    pdf(NULL)
    on.exit(dev.off())
    expect_s3_class(itemfit(mod, empirical.plot = 1), 'gtable')
    expect_s3_class(itemfit(mod, empirical.plot = 'Item_2', empirical.poly.collapse = TRUE), 'gtable')
})
