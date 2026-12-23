fit <- function(..., type = 'sampling') suppressMessages(
    mirt(..., survey.weights = w, survey.weights.type = type, verbose = FALSE, TOL = 1e-6))
scale_of <- function(x) attr(x, 'X2_scale')

set.seed(1)
N <- 800
w <- exp(rnorm(N, sd = .7))
w <- w / mean(w)
group <- rep(c('G1', 'G2'), each = N / 2)
dat <- simdata(matrix(seq(.8, 1.5, length.out = 8)), matrix(seq(-1, 1, length.out = 8)), N,
               itemtype = '2PL')

test_that('LR test is corrected with the case-wise scores', {
    m0 <- fit(dat, 1, 'Rasch', SE = TRUE); m1 <- fit(dat, 1, SE = TRUE)
    f0 <- fit(dat, 1, 'Rasch', SE = TRUE, type = 'frequency')
    f1 <- fit(dat, 1, SE = TRUE, type = 'frequency')
    # the eigenvalues that define the distribution of the LR statistic, computed by hand
    hat <- function(x) estfun.AllModelClass(x) %*% vcov(x) %*% t(estfun.AllModelClass(x))
    M <- hat(f1) - hat(f0)
    c1 <- sum(diag(M)) / 7
    nu <- sum(diag(M))^2 / sum(M^2)
    aov <- anova(m0, m1); raw <- anova(f0, f1)
    expect_equal(scale_of(aov), c1, tolerance = 1e-3)
    expect_equal(aov$X2[2], raw$X2[2] / c1, tolerance = 1e-3)
    expect_equal(attr(aov, 'p_df'), nu, tolerance = 1e-3)
    expect_true(nu > 5 && nu <= 7)
    expect_equal(aov$p[2], pchisq(raw$X2[2] * nu / (7 * c1), nu, lower.tail = FALSE), tolerance = 1e-2)
    expect_equal(aov$logLik, raw$logLik, tolerance = 1e-6)
    expect_null(scale_of(raw))
    expect_error(anova(f0, m1), 'cannot be compared')

    # same without SE = TRUE, and for several models
    m0b <- fit(dat, 1, 'Rasch'); m1b <- fit(dat, 1)
    expect_no_message(aov2 <- anova(m0b, m1b))
    expect_equal(scale_of(aov2), scale_of(aov), tolerance = 1e-3)
    m2 <- fit(dat, 2, SE = TRUE)
    aov3 <- anova(m0, m1, m2)
    expect_equal(scale_of(aov3)[1], scale_of(aov))
    expect_length(scale_of(aov3), 2)
})

test_that('LR scale does not require SE = TRUE', {
    same <- function(fn, args0, args1){
        a <- anova(do.call(fn, c(args0, SE = TRUE)), do.call(fn, c(args1, SE = TRUE)))
        expect_no_message(b <- anova(do.call(fn, args0), do.call(fn, args1)))
        expect_equal(scale_of(b), scale_of(a), tolerance = 1e-2)
        expect_equal(attr(b, 'p_df'), attr(a, 'p_df'), tolerance = 1e-2)
    }
    eq <- 'F = 1-8\nCONSTRAIN = (1-8, a1)'
    same(fit, list(dat, eq), list(dat, 1))
    same(fit, list(dat, 1, 'Rasch', quadpts = 41, technical = list(theta_lim = c(-5, 5))),
         list(dat, 1, quadpts = 41, technical = list(theta_lim = c(-5, 5))))
    cd <- data.frame(x = rep(0:3, N / 4))
    same(fit, list(dat, 1, 'Rasch'), list(dat, 1, 'Rasch', covdata = cd, formula = ~ x))
    mg <- function(...) multipleGroup(dat, 1, group = group, survey.weights = w, verbose = FALSE,
                                      survey.weights.type = 'sampling', TOL = 1e-6, ...)
    same(mg, list(invariance = c(colnames(dat), 'free_means', 'free_var')),
         list(invariance = c(colnames(dat)[-1], 'free_means', 'free_var')))
    bf <- function(specific, ...) bfactor(dat, specific, survey.weights = w, verbose = FALSE,
                                          survey.weights.type = 'sampling', TOL = 1e-5, ...)
    same(bf, list(c(1, 1, 1, NA, NA, NA, NA, NA)), list(c(1, 1, 1, NA, NA, 2, 2, 2)))
})

test_that('person scores match for collapsed and full data, groups, and missing responses', {
    info <- function(x) mirt:::sampling_info(x)$scores
    dat[cbind(1:100, rep(1:8, length.out = 100))] <- NA
    old <- w
    on.exit(w <<- old)
    w[1:10] <<- 0
    m <- fit(dat, 1, SE = TRUE)
    s <- info(m)
    expect_equal(dim(s), c(N, 16))
    expect_true(all(s[1:10, ] == 0))
    expect_equal(colSums(s), numeric(16), tolerance = 1e-2)
    # latent regression models use every row, and here the covariate has no effect
    cd <- data.frame(x = rep(0:1, N / 2))
    lr <- fit(dat, 1, SE = TRUE, covdata = cd, formula = ~ x)
    expect_gt(min(diag(cor(s[-(1:10), ], info(lr)[-(1:10), 1:16]))), .95)
    # fully constrained groups are the same model as a single group
    mg <- suppressMessages(multipleGroup(dat, 1, group = rev(group), invariance = colnames(dat),
                                         survey.weights = w, survey.weights.type = 'sampling',
                                         SE = TRUE, verbose = FALSE, TOL = 1e-6))
    expect_equal(info(mg), s, tolerance = 1e-3, ignore_attr = TRUE)
})

test_that('design effect is used when the scale is not available', {
    m0 <- fit(dat, 1, dentype = 'Davidian-2'); m1 <- fit(dat, 1, dentype = 'Davidian-4')
    expect_message(aov <- anova(m0, m1), 'design effect')
    expect_equal(scale_of(aov), sum(w^2) / sum(w), tolerance = 1e-6)
})

test_that('DIF() uses the scaled LR test', {
    mg <- suppressMessages(multipleGroup(dat, 1, group = group, survey.weights = w, TOL = 1e-6,
                                         survey.weights.type = 'sampling', verbose = FALSE, SE = TRUE,
                                         invariance = c(colnames(dat), 'free_means', 'free_var')))
    res <- DIF(mg, c('a1', 'd'), scheme = 'drop', items2test = 1, verbose = FALSE)
    free <- DIF(mg, c('a1', 'd'), scheme = 'drop', items2test = 1, verbose = FALSE,
                return_models = TRUE)[[1]]
    aov <- anova(mg, free)
    expect_equal(res$X2, aov$X2[2], tolerance = 1e-4)
    raw <- 2 * (extract.mirt(free, 'logLik') - extract.mirt(mg, 'logLik'))
    expect_equal(res$X2 * scale_of(aov), raw, tolerance = 1e-4)
})
