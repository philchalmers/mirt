quiet <- function(expr) suppressMessages(expr)
fit <- function(...) quiet(mirt(..., verbose = FALSE, TOL = 1e-6))

# schools within strata, with a school effect on theta
set.seed(1)
J <- 6; nc <- 60; m <- 15
N <- nc * m
school <- rep(1:nc, each = m)
stratum <- rep(rep(1:4, length.out = nc), each = m)
w <- rep(exp(rnorm(nc, sd = .4)), each = m) * exp(rnorm(N, sd = .3))
w <- w / mean(w)
theta <- rep(rnorm(nc, sd = .6), each = m) + .3 * (stratum - 2.5) + rnorm(N, sd = .7)
dat <- simdata(matrix(rep(1.3, J)), matrix(seq(-1, 1, length.out = J)), N, '2PL', Theta = matrix(theta))
group <- rep(c('G1', 'G2'), N / 2)
samp <- function(...) fit(dat, ..., survey.weights = w, survey.weights.type = 'sampling')

test_that('robust covariance uses the strata and clusters', {
    f <- fit(dat, 1, survey.weights = w, SE = TRUE)
    s <- estfun.AllModelClass(f)
    B_design <- function(h, cl){
        B <- 0
        for(k in unique(h)){
            z <- sapply(split(which(h == k), cl[h == k]), function(i) colSums(s[i, , drop = FALSE]))
            B <- B + ncol(z) * cov(t(z)) # n / (n - 1) times the sum of squares
        }
        B
    }
    check <- function(mod, B) expect_equal(vcov(mod), vcov(f) %*% B %*% vcov(f), tolerance = 1e-3,
                                           ignore_attr = TRUE)
    check(samp(1, SE = TRUE, survey.clusters = school), B_design(rep(1, N), school))
    m2 <- samp(1, SE = TRUE, survey.clusters = school, survey.strata = stratum)
    check(m2, B_design(stratum, school))
    check(samp(1, SE = TRUE, survey.strata = stratum), B_design(stratum, 1:N))
    expect_equal(extract.mirt(m2, 'survey.clusters'), school)

    # labels can be reused across the strata
    m3 <- samp(1, SE = TRUE, survey.strata = stratum,
               survey.clusters = paste0('school', ave(school, stratum, FUN = function(x) match(x, unique(x)))))
    expect_equal(vcov(m3), vcov(m2))
})

test_that('designs without weights, with missing rows, and invalid input', {
    m <- fit(dat, 1, SE = TRUE, survey.clusters = school)
    expect_equal(extract.mirt(m, 'survey.weights.type'), 'sampling')
    expect_equal(logLik(m), logLik(fit(dat, 1)), tolerance = 1e-6)
    # clusters of one person are the usual sandwich
    one <- fit(dat, 1, SE = TRUE, survey.clusters = 1:N)
    s <- fit(dat, 1, SE = TRUE, SE.type = 'sandwich')
    expect_equal(vcov(one), vcov(s), tolerance = 1e-2)

    dat2 <- dat
    dat2[c(3, 50), ] <- NA
    a <- suppressWarnings(fit(dat2, 1, SE = TRUE, survey.clusters = school, survey.strata = stratum))
    b <- fit(dat[-c(3, 50), ], 1, SE = TRUE, survey.clusters = school[-c(3, 50)],
             survey.strata = stratum[-c(3, 50)])
    expect_equal(vcov(a), vcov(b), tolerance = 1e-3)
    x <- rnorm(N)
    x[c(3, 50)] <- NA
    lr <- function(pick) fit(dat[pick, ], 1, 'Rasch', covdata = data.frame(x = x[pick]), formula = ~ x,
                             SE = TRUE, survey.clusters = school[pick])
    expect_equal(vcov(lr(1:N)), vcov(lr(!is.na(x))), tolerance = 1e-6)

    expect_message(mirt(dat, 1, survey.strata = replace(stratum, school == 1, 9), survey.clusters = school,
                        verbose = FALSE, TOL = 1e-3), 'only one cluster')
    expect_error(fit(dat, 1, survey.weights = w, survey.clusters = school), 'survey.weights.type')
    expect_error(fit(dat, 1, survey.clusters = school[-1]), 'one non-missing value')
    expect_error(fit(dat, 1, survey.clusters = rep(1, N)), 'at least two')
})

test_that('LR, Lagrange, and DIF tests use the design', {
    cl <- function(...) samp(..., survey.clusters = school, survey.strata = stratum)
    m0 <- cl(1, 'Rasch', SE = TRUE); m1 <- cl(1, SE = TRUE)
    aov <- anova(m0, m1)
    # same without SE = TRUE, where the models are evaluated again
    aov2 <- anova(cl(1, 'Rasch'), cl(1))
    for(nm in c('X2_scale', 'p_df')) expect_equal(attr(aov, nm), attr(aov2, nm), tolerance = 1e-2)
    expect_equal(aov$BIC, aov2$BIC, tolerance = 1e-4)
    expect_false(isTRUE(all.equal(attr(aov, 'X2_scale'), attr(anova(samp(1, 'Rasch'), samp(1)), 'X2_scale'),
                                  tolerance = 1e-2)))
    a1 <- with(mod2values(m0), parnum[parname == 'a1'])
    L <- lagrange(m0, list(a1[1]))
    aov1 <- anova(m0, cl('F = 1-6\nFREE = (1, a1)', 'Rasch', SE = TRUE))
    expect_equal(attr(L, 'X2_scale'), attr(aov1, 'X2_scale'), tolerance = .15)

    # clusters that contain members from both groups
    mg <- quiet(multipleGroup(dat, 1, group = group, survey.weights = w, survey.weights.type = 'sampling',
                              survey.clusters = school, verbose = FALSE, SE = TRUE,
                              invariance = c(colnames(dat), 'free_means', 'free_var')))
    D <- quiet(DIF(mg, 'd', scheme = 'drop', items2test = 1, verbose = FALSE))
    expect_true(is.finite(D$X2) && is.finite(D$p))
    expect_true(is.finite(quiet(M2(mg))$X2))
})

test_that('information criteria use the effective number of parameters', {
    f <- fit(dat, 1, survey.weights = w, SE = TRUE)
    mod <- samp(1, SE = TRUE)
    p <- sum(vcov(f) * crossprod(estfun.AllModelClass(f)))
    dev <- -2 * extract.mirt(f, 'logLik')
    n <- N / (sum(w^2) / sum(w))
    aov <- anova(mod)
    expect_equal(aov$AIC, dev + 2 * p, tolerance = 1e-5)
    expect_equal(aov$BIC, dev + log(n) * p, tolerance = 1e-5)
    expect_equal(aov$HQ, dev + 2 * log(log(n)) * p, tolerance = 1e-5)
    expect_equal(extract.mirt(mod, 'BIC'), aov$BIC)
    expect_output(print(mod), paste0('AIC = ', format(aov$AIC)), fixed = TRUE)
    noSE <- samp(1)
    expect_equal(extract.mirt(noSE, 'AIC'), aov$AIC, tolerance = 1e-5)
    expect_output(print(noSE), 'see anova()', fixed = TRUE)
    expect_equal(anova(samp(1, 'Rasch'), mod)$AIC[2], aov$AIC)

    # frequency weights and unweighted models are unchanged
    k <- extract.mirt(f, 'nestpars')
    expect_equal(extract.mirt(f, 'AIC'), dev + 2 * k)
    expect_equal(extract.mirt(f, 'BIC'), dev + log(N) * k)
    # not available
    D <- samp(1, dentype = 'Davidian-2')
    expect_message(ic <- extract.mirt(D, 'AIC'), 'design effect')
    expect_equal(ic, -2 * extract.mirt(D, 'logLik') +
                     2 * extract.mirt(D, 'nestpars') * sum(w^2) / sum(w), tolerance = 1e-6)
})

test_that('M2 uses the design', {
    base <- M2(samp(1))
    out <- M2(samp(1, survey.clusters = school, survey.strata = stratum), calcNull = TRUE)
    expect_equal(out$df, base$df)
    expect_equal(out$SRMSR, base$SRMSR, tolerance = 1e-6)
    expect_true(out$X2 > 0 && out$X2 != base$X2)
    expect_true(is.finite(out$CFI))
    # simple random sampling requires (almost) no correction
    m <- fit(dat, 1)
    expect_equal(M2(fit(dat, 1, survey.clusters = 1:N))$X2, M2(m)$X2, tolerance = .15)
    # polytomous items with missing data
    sci <- as.matrix(Science)
    sci[cbind(1:40, rep(1:4, 10))] <- NA
    s1 <- fit(sci, 1); s2 <- fit(sci, 1, survey.clusters = 1:392)
    expect_equal(M2(s2, 'C2')$X2, M2(s1, 'C2')$X2, tolerance = .3)
    expect_message(residuals(s2, verbose = FALSE), 'not for survey.strata')
})
