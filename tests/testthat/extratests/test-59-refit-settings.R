# functions that refit models should reuse the original estimation settings
fit <- function(...) suppressMessages(mirt(..., verbose = FALSE))
fitMG <- function(...) suppressMessages(multipleGroup(..., verbose = FALSE))

set.seed(1)
J <- 8
a <- matrix(rep(c(.8, 1.2), J/2))
d <- matrix(seq(-1.5, 1.5, length.out = J))
Theta <- matrix(scale(rexp(800)))
dat <- simdata(a, d, itemtype = '2PL', Theta = Theta)
w <- exp(rnorm(nrow(dat), sd = .7))
group <- rep(c('A', 'B'), each = 400)
P <- function(par, Theta, ncat){
    P1 <- plogis(par[1] * (Theta - par[2]))
    cbind(1 - P1, P1)
}
my2PL <- createItem('my2PL', par = c(a = 1, b = 0), est = c(TRUE, TRUE), P = P)
itemtype <- c(rep('2PL', J - 1), 'my2PL')
custom <- fit(dat, 1, itemtype = itemtype, customItems = list(my2PL = my2PL))
standard <- fit(dat, 1)
# the location of the histogram is only weakly identified, so EM converges slowly and warns that the
# log-likelihood may still be increasing. The tests below do not require the exact maximum
eh <- fit(dat, 1, dentype = 'EH', technical = list(warn = FALSE))
x <- Theta[, 1] + rnorm(nrow(dat))
lr <- fit(dat, 1, 'Rasch', covdata = data.frame(x = x), formula = ~ x)

info <- function(mod) c(LL = extract.mirt(mod, 'logLik'), quadpts = mod@Options$quadpts,
                        sumw = sum(extract.mirt(mod, 'survey.weights')))
# the first element of boot() is the statistic for the original data
t0 <- function(mod, ...)
    suppressMessages(suppressWarnings(boot.mirt(mod, R = 1, boot.fun = info, ...)))$t0

test_that('refit_settings() omits settings that do not apply', {
    mh <- fit(dat[, 1:4], 1, 'Rasch', method = 'MHRM')
    expect_null(mirt:::refit_settings(mh)$quadpts)
    expect_null(mirt:::refit_settings(mh)$method)
    grid <- matrix(seq(-5, 5, length.out = 25))
    ct <- fit(dat, 1, technical = list(customTheta = grid))
    expect_null(mirt:::refit_settings(ct)$quadpts)
    expect_equal(mirt:::refit_technical(ct, list(warn = FALSE))$customTheta, grid)
    expect_equal(t0(ct)[1:2], info(ct)[1:2], tolerance = 1e-5)
    expect_s4_class(mirt:::refit_settings(fit(dat, 1, customGroup =
        createGroup(c(m = 0), FALSE, function(obj, Theta) dnorm(Theta, obj@par[1]), 1)))$customGroup,
        'GroupPars')
})

test_that('boot.mirt() reuses the settings', {
    mods <- list(EH = eh,
                 weights = fit(dat, 1, survey.weights = w),
                 quadpts = fit(dat, 1, quadpts = 11),
                 custom = custom,
                 covariate = lr,
                 MG = fitMG(dat, 1, group = group, quadpts = 21, survey.weights = w))
    for(nm in names(mods))
        expect_equal(t0(mods[[!!nm]]), info(mods[[!!nm]]), tolerance = 1e-4)

    # weights and covariates follow the resampled rows
    set.seed(3)
    b <- suppressMessages(boot.mirt(mods$weights, R = 2, boot.fun = info))
    ind <- boot::boot.array(b, indices = TRUE)
    expect_equal(b$t[, 3], c(sum(w[ind[1, ]]), sum(w[ind[2, ]])))
    m <- fit(dat[ind[1, ], ], 1, survey.weights = w[ind[1, ]])
    expect_equal(b$t[1, 1], logLik(m), tolerance = 1e-5)
    # ... replaces the original settings
    expect_equal(unname(t0(mods$quadpts, quadpts = 15)['quadpts']), 15)
})

test_that('boot.mirt() supports bifactor, latent class, mixture, and item design models', {
    set.seed(2)
    a <- cbind(1.2, rep(c(1.5, 0), each = 4), rep(c(0, 1.5), each = 4))
    bdat <- simdata(a, d, 1500, '2PL')
    bf <- suppressMessages(bfactor(bdat, rep(1:2, each = 4), verbose = FALSE, quadpts = 11))
    expect_equal(t0(bf), info(bf), tolerance = 1e-4)
    refit <- suppressWarnings(boot.mirt(bf, R = 1, boot.fun = function(mod)
        as.numeric(mod@Options$dentype == 'bfactor')))
    expect_equal(refit$t0, 1)

    lca <- mdirt(dat, 2, verbose = FALSE)
    expect_equal(t0(lca), info(lca), tolerance = 1e-4)
    grid <- cbind(1, c(-1, 0, 1))
    str <- mdirt(dat, 'F1 = 1-8
                       F2 = 1-8', customTheta = grid, structure = ~ V2, verbose = FALSE)
    expect_equal(t0(str), info(str), tolerance = 1e-4)

    mdat <- rbind(simdata(matrix(1, J), 2 * d, 400, '2PL'), simdata(matrix(1, J), -2 * d, 400, '2PL'))
    mix <- fitMG(mdat, 1, itemtype = 'Rasch', dentype = 'mixture-2')
    expect_equal(t0(mix), info(mix), tolerance = 1e-4)

    des <- fit(dat, 1, 'Rasch', itemdesign = data.frame(x = seq_len(J)), item.formula = ~ x)
    expect_equal(t0(des), info(des), tolerance = 1e-4)
    # only some items in the design
    des2 <- fit(dat, 1, 'Rasch', item.formula = ~ x,
                itemdesign = data.frame(x = 1:5, row.names = colnames(dat)[4:8]))
    expect_equal(t0(des2), info(des2), tolerance = 1e-4)
})

test_that('PLCI.mirt() reuses the settings', {
    # integer weights are the same as repeated rows
    freq <- rep(1:2, length.out = nrow(dat))
    mw <- fit(dat, 1, survey.weights = freq, TOL = 1e-6)
    mr <- fit(dat[rep(seq_len(nrow(dat)), freq), ], 1, TOL = 1e-6)
    ci <- PLCI.mirt(mw, parnum = 2, verbose = FALSE)
    expect_true(ci$lower_conv && ci$upper_conv)
    expect_equal(ci, PLCI.mirt(mr, parnum = 2, verbose = FALSE), tolerance = 1e-3)

    # custom version of the 2PL
    ci <- PLCI.mirt(custom, parnum = 2, verbose = FALSE)
    expect_equal(ci[, 5:7], PLCI.mirt(standard, parnum = 2, verbose = FALSE)[, 5:7],
                 tolerance = 1e-2)
})

test_that('itemfit() bootstraps reuse the settings', {
    fs <- function(mod, stat, ...){
        set.seed(1)
        suppressWarnings(itemfit(mod, stat, which.items = 1:2, ...))
    }
    expect_equal(fs(custom, 'X2*', boot = 3), fs(standard, 'X2*', boot = 3), tolerance = 1e-2)
    expect_equal(fs(custom, 'PV_Q1*', boot = 2, pv_draws = 3)$p.PV_Q1_star,
                 fs(standard, 'PV_Q1*', boot = 2, pv_draws = 3)$p.PV_Q1_star)
    expect_true(all(is.finite(fs(lr, 'X2*', boot = 2)$p.X2_star)))

    # observed counts are based on the estimated histogram
    set.seed(1)
    tab <- itemfit(eh, 'X2*', which.items = 1, return.tables = TRUE, ETrange = c(-6, 6), ETpoints = 121)
    expect_equal(J * as.numeric(rowSums(tab$O)), eh@Internals$thetaPosterior[[1]]$posterior,
                 tolerance = 1e-3)
    # equality constraints in the syntax are only added once
    con <- fit(dat, 'F = 1-8
                     CONSTRAIN = (1-8, a1)')
    expect_true(all(is.finite(fs(con, 'X2*', boot = 2)$p.X2_star)))
})

test_that('simulated data use the estimated latent density', {
    post <- eh@Internals$thetaPosterior[[1]]
    grid <- post$Theta
    expect_equal(mirt:::refit_prior(eh)[[1]](matrix(grid)), as.vector(eh@Internals$Prior[[1]]),
                 tolerance = 1e-10)
    expect_null(mirt:::refit_prior(standard))
    set.seed(1)
    expect_equal(dim(mirt:::refit_simdata(eh)), dim(dat))
    # expected total score depends on the covariate
    expect_gt(cor(rowSums(mirt:::refit_simdata(lr)), x), .3)
})

test_that('boot.LR() uses the settings of each model', {
    rasch <- fit(dat, 1, 'Rasch')
    set.seed(1)
    p1 <- boot.LR(rasch, custom, R = 3, verbose = FALSE)
    set.seed(1)
    expect_equal(p1, boot.LR(rasch, standard, R = 3, verbose = FALSE))
})

test_that('residuals() reuses the settings', {
    full <- function(mod) residuals(mod, type = 'expfull', verbose = FALSE)$exp
    expect_equal(full(custom), full(standard), tolerance = 1e-2)
    ro <- residuals(eh, type = 'exp', verbose = FALSE)
    rf <- residuals(eh, type = 'expfull', verbose = FALSE)
    key <- function(x) apply(x[, 1:J], 1, paste, collapse = '')
    expect_equal(rf$exp[match(key(ro), key(rf))], ro$exp, tolerance = 1e-6)

    # item removed from the settings that hold one element per item
    settings <- list(itemtype = letters[1:3], key = 1:3, survey.weights = 1:3,
                     item_args = list(guess = c(0, .1, .2), upper = .9, B = list(x = 1), C = list(x = 2)))
    ret <- mirt:::refit_drop_item(settings, item = 2, itemnames = c('A', 'B', 'C'))
    expect_equal(ret, list(itemtype = c('a', 'c'), key = c(1L, 3L), survey.weights = 1:3,
                           item_args = list(guess = c(0, .2), upper = .9, C = list(x = 2))))
    g <- fit(dat, 1, item_args = list(guess = seq(0, .14, length.out = J)))
    jsi <- residuals(g, type = 'JSI', verbose = FALSE, fold = FALSE)
    m <- fit(dat[, -1], 1, item_args = list(guess = seq(0, .14, length.out = J)[-1]), SE = TRUE)
    z <- (coef(g)[[2]][1, 'a1'] - coef(m)[[1]][1, 'a1']) / coef(m, printSE = TRUE)[[1]][2, 'a1']
    expect_equal(jsi[1, 2], unname(z), tolerance = 1e-4)
})

test_that('extract.group(), DRF(), and RMSD_DIF() reuse the settings', {
    mg <- fitMG(dat, 1, group = group, itemtype = itemtype, customItems = list(my2PL = my2PL))
    mg2 <- fitMG(dat, 1, group = group)
    expect_equal(fscores(extract.group(mg, 'B')), fscores(extract.group(mg2, 'B')), tolerance = 1e-2)
    expect_equal(DRF(mg)$sDRF, DRF(mg2)$sDRF, tolerance = 1e-2)
    expect_equal(RMSD_DIF(mg)$B[J, 1], RMSD_DIF(mg2)$B[J, 1], tolerance = .1)

    # group log-likelihoods sum to the total, including with weights and empirical histograms
    for(den in c('Gaussian', 'EH')){
        m <- suppressWarnings(fitMG(dat, 1, group = group, dentype = den, survey.weights = w))
        gs <- suppressMessages(lapply(c('A', 'B'), function(g) extract.group(m, g)))
        expect_equal(sum(sapply(gs, logLik)), logLik(m), tolerance = 1e-5)
        expect_equal(gs[[2]]@Options$quadpts, m@Options$quadpts)
        expect_equal(gs[[2]]@Options$odentype, m@Options$odentype)
        expect_null(gs[[2]]@Options$technical$customPriorFun)
    }
    # stochastic estimation does not require quadrature
    mh <- fitMG(dat[, 1:4], 1, group = group, itemtype = 'Rasch', method = 'MHRM')
    expect_s4_class(extract.group(mh, 'A'), 'SingleGroupClass')
})

test_that('DIF() and lagrange() support bifactor and MHRM models', {
    set.seed(2)
    a <- cbind(1.2, rep(1:0, each = 4), rep(0:1, each = 4))
    bdat <- simdata(a, d, 800, '2PL')
    m <- suppressMessages(bfactor(bdat, rep(1:2, each = 4), group = group, quadpts = 9, verbose = FALSE))
    ret <- suppressMessages(DIF(m, 'd', items2test = 1, return_models = TRUE))[[1]]
    expect_equal(ret@Options$quadpts, 9)
    expect_equal(ret@Options$dentype, 'bfactor')
    expect_lte(logLik(ret), logLik(m) + 1e-3)

    mh <- fit(dat[, 1:5], 1, 'Rasch', method = 'MHRM')
    em <- fit(dat[, 1:5], 1, 'Rasch')
    expect_equal(lagrange(mh, 1)$X2, lagrange(em, 1)$X2, tolerance = .2)
})

test_that('fixedCalib() uses the item settings of the old model', {
    old <- fit(dat[1:400, 1:7], 1, itemtype = c(rep('2PL', 6), 'my2PL'),
               customItems = list(my2PL = my2PL))
    new <- fixedCalib(dat[401:800, ], 1, old, itemtype = c(rep('2PL', 6), 'my2PL', '2PL'),
                      customItems = list(my2PL = my2PL), technical = list(warn = FALSE))
    expect_equal(coef(new)[[7]], coef(old)[[7]], ignore_attr = TRUE)
    expect_true(is.finite(coef(new)[[8]][1, 'a1']))
})
