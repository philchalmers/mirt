fit <- function(...) suppressMessages(mirt(..., verbose = FALSE, TOL = 1e-6))
SEs <- function(mod) sqrt(diag(vcov(mod)))

test_that('sampling weights use the squared weights in the sandwich', {
    dat <- expand.table(LSAT7)
    set.seed(1)
    w <- exp(rnorm(nrow(dat), sd = .7))
    m <- fit(dat, 1, survey.weights = w, survey.weights.type = 'sampling', SE = TRUE)
    expect_equal(sum(extract.mirt(m, 'survey.weights')), nrow(dat))
    expect_equal(extract.mirt(m, 'survey.weights.type'), 'sampling')

    # same estimates as frequency weights, with the covariance computed by hand
    f <- fit(dat, 1, survey.weights = w / mean(w), SE = TRUE)
    expect_equal(extract.mirt(f, 'survey.weights.type'), 'frequency')
    expect_equal(extract.mirt(m, 'parvec'), extract.mirt(f, 'parvec'), tolerance = 1e-6)
    B <- crossprod(estfun.AllModelClass(f)) # sum of w^2 * s %*% t(s)
    expect_equal(vcov(m), vcov(f) %*% B %*% vcov(f), tolerance = 1e-3, ignore_attr = TRUE)

    # scale of the weights is irrelevant, and 'sandwich' is the same as 'Oakes'
    m2 <- fit(dat, 1, survey.weights = 10 * w, survey.weights.type = 'sampling', SE = TRUE,
              SE.type = 'sandwich')
    expect_equal(vcov(m2), vcov(m), tolerance = 1e-6)
    expect_equal(logLik(m2), logLik(m), tolerance = 1e-8)
    expect_warning(fit(dat, 1, survey.weights = w, survey.weights.type = 'sampling', SE = TRUE,
                       SE.type = 'crossprod'), 'does not account for sampling weights')
    expect_error(fit(dat, 1, survey.weights = w, survey.weights.type = 'other'))
})

test_that('unit sampling weights equal the unweighted sandwich', {
    set.seed(2)
    a <- matrix(rlnorm(8, .2, .3)); d <- cbind(1:8/4, 0:7/4 - 1)
    dat <- simdata(a, d, 600, itemtype = 'graded')
    dat[cbind(1:100, sample(1:8, 100, TRUE))] <- NA
    one <- rep(1, 600)
    m <- fit(dat, 1, survey.weights = one, survey.weights.type = 'sampling', SE = TRUE)
    s <- fit(dat, 1, SE = TRUE, SE.type = 'sandwich')
    expect_equal(vcov(m), vcov(s), tolerance = 1e-3)

    # priors
    syntax <- 'F = 1-8\nPRIOR = (1-8, a1, lnorm, .2, .5)'
    m <- fit(dat, syntax, survey.weights = one, survey.weights.type = 'sampling', SE = TRUE)
    s <- fit(dat, syntax, SE = TRUE, SE.type = 'sandwich')
    expect_equal(vcov(m), vcov(s), tolerance = 1e-3)

    # multiple groups with constraints
    group <- rep(c('G1', 'G2'), each = 300)
    mg <- function(...) multipleGroup(dat, 1, group = group, SE = TRUE, verbose = FALSE, TOL = 1e-6,
                                      invariance = c(colnames(dat), 'free_means', 'free_var'), ...)
    m <- mg(survey.weights = one, survey.weights.type = 'sampling')
    s <- mg(SE.type = 'sandwich')
    expect_equal(vcov(m), vcov(s), tolerance = 1e-2)

    # bifactor, with the covariance computed by hand
    bf <- function(...) bfactor(dat, rep(1:2, each = 4), survey.weights = one, SE = TRUE,
                                verbose = FALSE, ...)
    m <- bf(survey.weights.type = 'sampling')
    f <- bf()
    B <- crossprod(estfun.AllModelClass(f))
    expect_equal(vcov(m), vcov(f) %*% B %*% vcov(f), tolerance = 1e-2, ignore_attr = TRUE)
})

test_that('sampling weights with latent regression models', {
    set.seed(3)
    N <- 400
    x <- rnorm(N)
    dat <- simdata(matrix(rep(1.2, 8)), matrix(seq(-1, 1, length.out = 8)), N, itemtype = '2PL',
                   Theta = matrix(.5 * x + rnorm(N)))
    w <- exp(rnorm(N, sd = .5))
    covdata <- data.frame(x = x)
    lr <- function(...) fit(dat, 1, 'Rasch', covdata = covdata, formula = ~ x, SE = TRUE, ...)
    m <- lr(survey.weights = w, survey.weights.type = 'sampling')
    f <- lr(survey.weights = w / mean(w))
    expect_equal(extract.mirt(m, 'parvec'), extract.mirt(f, 'parvec'), tolerance = 1e-6)
    # information equality holds for a correct model, so the ratio is near sqrt(deff)
    deff <- sum(w^2) / sum(w) / mean(w)
    expect_equal(mean(SEs(m) / SEs(f)), sqrt(deff), tolerance = .1)
})

test_that('fit statistics are divided by the design effect', {
    set.seed(4)
    a <- matrix(rlnorm(8, .2, .3)); d <- cbind(1:8/4, 0:7/4 - 1)
    dat <- simdata(a, d, 1000, itemtype = 'graded')
    w <- exp(rnorm(1000, sd = .6)); w <- w / mean(w)
    deff <- sum(w^2) / sum(w)
    m <- fit(dat, 1, survey.weights = w, survey.weights.type = 'sampling')
    f <- fit(dat, 1, survey.weights = w)
    expect_no_message(m2 <- M2(m, type = 'C2'))
    f2 <- suppressMessages(M2(f, type = 'C2'))
    expect_equal(m2$X2, f2$X2 / deff, tolerance = 1e-4)
    expect_equal(m2$df, f2$df)
    expect_equal(m2$SRMSR, f2$SRMSR, tolerance = 1e-5)
    expect_no_message(r <- residuals(m, df.p = TRUE, verbose = FALSE))
    rf <- suppressMessages(residuals(f, df.p = TRUE, verbose = FALSE))
    low <- lower.tri(r$LD)
    expect_equal(r$LD[low], rf$LD[low] / deff, tolerance = 1e-3)
    e1 <- residuals(m, type = 'exp', verbose = FALSE); e2 <- residuals(f, type = 'exp', verbose = FALSE)
    expect_equal(e1$std.res, e2$std.res / sqrt(deff), tolerance = 1e-4)
    expect_true(all(is.finite(itemfit(m)$S_X2)))

    # groups use their own design effect
    group <- rep(c('G1', 'G2'), each = 500)
    mg <- function(type) suppressMessages(multipleGroup(dat, 1, group = group, survey.weights = w,
                                                        survey.weights.type = type, verbose = FALSE))
    m <- mg('sampling'); f <- mg('frequency')
    g2 <- 501:1000
    deff2 <- sum(w[g2]^2) / sum(w[g2])
    low <- lower.tri(diag(8))
    expect_equal(residuals(m)$G2[low], suppressMessages(residuals(f))$G2[low] / deff2, tolerance = 1e-3)
    expect_true(is.finite(M2(m, type = 'C2')$X2))
})

test_that('refitted models use the sampling weights', {
    dat <- expand.table(LSAT7)
    set.seed(5)
    w <- exp(rnorm(1000, sd = .5))
    group <- rep(c('G1', 'G2'), 500)
    m <- suppressMessages(multipleGroup(dat, 1, group = group, survey.weights = w, TOL = 1e-6,
                                        survey.weights.type = 'sampling', verbose = FALSE, SE = TRUE,
                                        invariance = c(colnames(dat)[-1], 'free_means', 'free_var')))
    expect_identical(mirt:::refit_settings(m)$survey.weights.type, 'sampling')
    W <- DIF(m, c('a1', 'd'), Wald = TRUE, items2test = 1, verbose = FALSE)
    expect_true(is.finite(W$W))
    L <- DIF(m, 'd', scheme = 'drop', items2test = 2, verbose = FALSE)
    expect_true(L$X2 >= 0 && L$X2 < 30)
})
