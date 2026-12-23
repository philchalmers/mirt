# survey.weights are frequency weights, so fit statistics for collapsed data with integer
# weights must equal those of the replicated data
freq_data <- function(){
    set.seed(1)
    a <- matrix(rlnorm(6, .2, .3)); d <- cbind(1:6/3, 0:5/3 - 1)
    dat <- simdata(a, d, 400, itemtype = 'graded')
    w <- rep(1:4, 100)
    list(dat = dat, w = w, full = dat[rep(1:400, w), ])
}

test_that('fit statistics with integer weights equal the replicated data', {
    x <- freq_data()
    sv <- function(...) mirt(..., 1, verbose = FALSE, TOL = 1e-6)
    m1 <- suppressMessages(sv(x$dat, survey.weights = x$w))
    m2 <- sv(x$full)
    expect_equal(coef(m1, simplify = TRUE)$items, coef(m2, simplify = TRUE)$items, tolerance = 1e-5)
    f1 <- itemfit(m1, c('S_X2', 'Zh', 'infit'))
    f2 <- itemfit(m2, c('S_X2', 'Zh', 'infit'))
    expect_equal(as.data.frame(f1)[, -1], as.data.frame(f2)[, -1], tolerance = 1e-3)
    expect_equal(M2(m1, type = 'C2'), M2(m2, type = 'C2'), tolerance = 1e-3)
    expect_equal(M2(m1), M2(m2), tolerance = 1e-3)
    for(type in c('LD', 'LDG2', 'Q3'))
        expect_equal(c(residuals(m1, type = type, verbose = FALSE)),
                     c(residuals(m2, type = type, verbose = FALSE)), tolerance = 1e-3)
    e1 <- residuals(m1, type = 'exp'); e2 <- residuals(m2, type = 'exp')
    expect_equal(e1$std.res, e2$std.res, tolerance = 1e-3)
    # binned statistics use bins of equal weight, so they are only approximately equal
    expect_equal(itemfit(m1, 'X2')$df.X2, itemfit(m2, 'X2')$df.X2)
    # person statistics do not aggregate over respondents
    expect_equal(personfit(m1)[rep(1:400, x$w), 'Zh'], personfit(m2)$Zh, tolerance = 1e-3)
})

test_that('weighted fit statistics with missing data and multiple groups', {
    x <- freq_data()
    set.seed(2)
    x$dat[cbind(1:60, sample(1:6, 60, TRUE))] <- NA
    x$dat[400, ] <- NA # completely missing row is dropped, along with its weight
    full <- x$dat[rep(1:400, x$w), ]
    m1 <- suppressWarnings(suppressMessages(mirt(x$dat, 1, survey.weights = x$w, verbose = FALSE, TOL = 1e-6)))
    m2 <- suppressWarnings(mirt(full, 1, verbose = FALSE, TOL = 1e-6))
    expect_equal(M2(m1, type = 'C2'), M2(m2, type = 'C2'), tolerance = 1e-3)
    expect_equal(as.data.frame(suppressMessages(itemfit(m1, na.rm = TRUE)))[, -1],
                 as.data.frame(suppressMessages(itemfit(m2, na.rm = TRUE)))[, -1], tolerance = 1e-3)
    x <- freq_data()
    group <- rep(c('G1', 'G2'), each = 200)
    inv <- c(colnames(x$dat), 'free_means', 'free_var')
    g1 <- suppressMessages(multipleGroup(x$dat, 1, group = group, survey.weights = x$w,
                                         invariance = inv, verbose = FALSE, TOL = 1e-6))
    g2 <- multipleGroup(x$full, 1, group = group[rep(1:400, x$w)], invariance = inv,
                        verbose = FALSE, TOL = 1e-6)
    expect_equal(M2(g1, type = 'C2'), M2(g2, type = 'C2'), tolerance = 1e-3)
    f1 <- itemfit(g1); f2 <- itemfit(g2)
    expect_equal(f1$G2$S_X2, f2$G2$S_X2, tolerance = 1e-3)
    expect_equal(c(residuals(g1)$G2), c(residuals(g2)$G2), tolerance = 1e-3)
})

test_that('non-integer weights give a message', {
    x <- freq_data()
    set.seed(3)
    w <- runif(400, .5, 1.5); w <- w / mean(w)
    m <- mirt(x$dat, 1, survey.weights = w, verbose = FALSE)
    expect_message(itemfit(m), 'frequency weights')
    expect_message(M2(m, type = 'C2'), 'frequency weights')
    expect_message(residuals(m, verbose = FALSE), 'frequency weights')
    expect_no_message(personfit(m))
    m1 <- mirt(x$dat, 1, survey.weights = rep(1, 400), verbose = FALSE)
    expect_no_message(itemfit(m1))
})
