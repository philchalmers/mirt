hyper_data <- function(){
    set.seed(1234)
    a <- exp(rnorm(15, .2, .3))
    d <- rnorm(15, 0, 1)
    simdata(matrix(a), d, 800, itemtype = '2PL')
}

test_that('HYPER syntax parses in named and positional forms', {
    named <- mirt.model("F = 1-15
        PRIOR = (items=1-15, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a)
        HYPER = (name=mu_a, prior=norm, mean=0, sd=1), (name=sd_a, prior=invgamma, shape=2, scale=.1)")
    positional <- mirt.model("F = 1-15
        PRIOR = (1-15, a1, lnorm, mu_a, sd_a)
        HYPER = (mu_a, norm, 0, 1), (sd_a, invgamma, 2, .1)")
    expect_equal(named$entries$HYPER, positional$entries$HYPER)
    expect_equal(named$entries$HYPER[[2L]],
                 list(name='sd_a', prior='invgamma', shape='2', scale='.1'))
    expect_equal(named$entries$PRIOR[[1L]]$meanlog, 'mu_a')
    flat <- mirt.model("F = 1-15
        PRIOR = (1-15, d, norm, mu_d, 1)
        HYPER = (name=mu_d, prior=none)")
    expect_equal(flat$entries$HYPER[[1L]], list(name='mu_d', prior='none'))

    bad <- list(
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)", "must be declared in HYPER"),
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)\n HYPER = (mu_a, none), (mu_b, none)",
          "not used in any PRIOR"),
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)\n HYPER = (mu_a, none), (mu_a, none)",
          "more than once"),
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)\n HYPER = (mu_a, invgamma, 1, 1)",
          "must be none or norm"),
        c("PRIOR = (1-15, a1, lnorm, 0, sd_a)\n HYPER = (sd_a, norm, 0, 1)",
          "must be none or invgamma"),
        c("PRIOR = (1-15, a1, lnorm, h, h)\n HYPER = (h, none)",
          "both as a prior mean and as a prior SD"),
        c("PRIOR = (1-15, g, beta, a_g, 2)\n HYPER = (a_g, none)",
          "only available for the norm and lnorm"),
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)\n HYPER = (mu_a, gamma, 1, 1)",
          "prior 'gamma' is not available"),
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)\n HYPER = (name=mu_a, prior=norm, mean=0)",
          "argument 'sd' is missing"),
        c("PRIOR = (1-15, a1, lnorm, mu_a, .3)\n HYPER = (name=mu_a, prior=none, mean=0)",
          "not used by prior 'none'"),
        c("PRIOR [G1] = (1-15, a1, lnorm, mu_a, .3)\n HYPER [G1] = (mu_a, none)",
          "cannot be given group brackets"))
    for(b in bad)
        expect_error(mirt.model(paste0("F = 1-15\n", b[1L])), b[2L], fixed=TRUE)
})

test_that('fixed hyperparameters reproduce numeric priors', {
    dat <- hyper_data()
    model <- "F = 1-15
        PRIOR = (1-15, a1, lnorm, mu_a, sd_a), (1-15, d, norm, mu_d, sd_d)
        HYPER = (mu_a, none), (sd_a, none), (mu_d, none), (sd_d, none)"
    sv <- mirt(dat, model, pars = 'values')
    expect_equal(sv$parname[sv$item == 'HYPER'], c('mu_a', 'sd_a', 'mu_d', 'sd_d'))
    expect_equal(as.character(sv$class[sv$item == 'HYPER']), rep('HyperPars', 4L))
    expect_equal(sv$prior_1_hyper[sv$item == 'Item_1'], c('mu_a', 'mu_d', NA, NA))
    expect_equal(sv$prior_2_hyper[sv$item == 'Item_1'], c('sd_a', 'sd_d', NA, NA))
    hyp <- sv$item == 'HYPER'
    sv$value[hyp] <- c(.2, .3, 0, 1)
    sv$est[hyp] <- FALSE
    mod <- mirt(dat, model, pars = sv, verbose = FALSE)
    sv2 <- mirt(dat, "F = 1-15
        PRIOR = (1-15, a1, lnorm, .2, .3), (1-15, d, norm, 0, 1)", pars = 'values')
    sv2$value <- sv$value[!hyp]
    mod2 <- mirt(dat, "F = 1-15
        PRIOR = (1-15, a1, lnorm, .2, .3), (1-15, d, norm, 0, 1)", pars = sv2, verbose = FALSE)
    expect_equal(logLik(mod), logLik(mod2), tolerance = 1e-6)
    expect_equal(extract.mirt(mod, 'logPrior'), extract.mirt(mod2, 'logPrior'), tolerance = 1e-6)
    expect_equal(coef(mod, simplify = TRUE)$items, coef(mod2, simplify = TRUE)$items,
                 tolerance = 1e-6)
    expect_equal(coef(mod)$HYPER, c(mu_a = .2, sd_a = .3, mu_d = 0, sd_d = 1))
    expect_equal(extract.mirt(mod, 'nest'), extract.mirt(mod2, 'nest'))
})

test_that('estimated prior means are the precision weighted average', {
    dat <- hyper_data()
    mod <- mirt(dat, "F = 1-15
        PRIOR = (1-15, a1, lnorm, mu_a, .3)
        HYPER = (mu_a, norm, 0, 1)", verbose = FALSE)
    la <- log(coef(mod, simplify = TRUE)$items[, 'a1'])
    mu <- unname(coef(mod)$HYPER)
    expect_equal(mu, (sum(la) / .3^2 + 0 / 1) / (15 / .3^2 + 1), tolerance = 1e-4)
    expect_equal(extract.mirt(mod, 'HYPER'), coef(mod)$HYPER)
    # each item uses the estimate as its prior mean
    sv <- mod2values(mod)
    expect_equal(unique(sv$prior_1[sv$parname == 'a1']), mu)
    expect_equal(extract.mirt(mod, 'nest'), 31L)
    # the hyperprior is part of the log-posterior
    lp <- sum(dlnorm(exp(la), mu, .3, log = TRUE)) + dnorm(mu, 0, 1, log = TRUE)
    expect_equal(extract.mirt(mod, 'logPrior'), lp, tolerance = 1e-4)
})

test_that('estimated prior means and SDs', {
    dat <- hyper_data()
    model <- "F = 1-15
        PRIOR = (items=1-15, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a),
                (items=1-15, parname=d,  prior=norm,  mean=mu_d,    sd=sd_d)
        HYPER = (name=mu_a, prior=none), (name=sd_a, prior=none),
                (name=mu_d, prior=none), (name=sd_d, prior=none)"
    mod <- mirt(dat, model, verbose = FALSE)
    hyp <- coef(mod)$HYPER
    expect_equal(unname(hyp), c(0.03657, 0.28455, -0.27633, 0.92571), tolerance = 1e-3)
    expect_equal(extract.mirt(mod, 'nest'), 34L)
    # the SDs are a fixed point of the marginal update
    cfs <- coef(mod, simplify = TRUE)$items
    expect_true(hyp['sd_a']^2 > mean((log(cfs[, 'a1']) - hyp['mu_a'])^2))
    expect_equal(unname(hyp['mu_d']), mean(cfs[, 'd']), tolerance = 1e-4)

    # starting from the estimates, the estimates do not move
    mod2 <- suppressWarnings(mirt(dat, model, pars = mod2values(mod), verbose = FALSE))
    expect_equal(coef(mod2)$HYPER, hyp, tolerance = 1e-4)

    # invgamma hyperprior on the SD
    mod3 <- mirt(dat, "F = 1-15
        PRIOR = (1-15, a1, lnorm, mu_a, sd_a)
        HYPER = (mu_a, none), (sd_a, invgamma, 2, .1)", verbose = FALSE)
    expect_true(coef(mod3)$HYPER['sd_a'] > 0)

    # standard errors are computed with the final hyperparameters
    mod4 <- mirt(dat, model, SE = TRUE, verbose = FALSE)
    expect_true(all(is.finite(extract.mirt(mod4, 'vcov'))))
    expect_equal(coef(mod4)$HYPER, hyp, tolerance = 1e-4)

    # other EM methods
    mod5 <- mirt(dat, model, method = 'QMCEM', verbose = FALSE)
    expect_equal(coef(mod5)$HYPER, hyp, tolerance = .02)
})

test_that('hyperparameters shared across groups', {
    dat <- hyper_data()
    group <- rep(c('G1', 'G2'), each = 400)
    model <- "F = 1-15
        PRIOR [G1] = (items=1-15, parname=d, prior=norm, mean=mu_d_G1, sd=sd_d)
        PRIOR [G2] = (items=1-15, parname=d, prior=norm, mean=mu_d_G2, sd=sd_d)
        HYPER = (name=mu_d_G1, prior=none), (name=mu_d_G2, prior=none), (name=sd_d, prior=none)"
    mod <- multipleGroup(dat, model, group = group, verbose = FALSE)
    hyp <- coef(mod)$HYPER
    expect_equal(names(hyp), c('mu_d_G1', 'mu_d_G2', 'sd_d'))
    cf <- coef(mod, simplify = TRUE)
    expect_equal(unname(hyp['mu_d_G1']), mean(cf$G1$items[, 'd']), tolerance = 1e-4)
    expect_equal(unname(hyp['mu_d_G2']), mean(cf$G2$items[, 'd']), tolerance = 1e-4)
    sv <- mod2values(mod)
    expect_equal(sum(sv$item == 'HYPER'), 3L)
    expect_equal(unique(sv$prior_2_hyper[sv$parname == 'd']), 'sd_d')
    expect_equal(unique(sv$prior_1_hyper[sv$parname == 'd' & sv$group == 'G2']), 'mu_d_G2')
})

test_that('unsupported settings give errors', {
    dat <- hyper_data()
    model <- "F = 1-15
        PRIOR = (1-15, a1, lnorm, mu_a, .3)
        HYPER = (mu_a, none)"
    expect_error(mirt(dat, model, method = 'MHRM', verbose = FALSE), 'only supported for method')
    expect_error(mirt(dat, model, method = 'BL', verbose = FALSE), 'only supported for method')
    expect_error(mirt(dat, "F = 1-15
        PRIOR = (1-15, a1, lnorm, mu_a, .3)
        HYPER = (mu_a, none)
        CONSTRAIN = (1, 2, a1)", verbose = FALSE), 'equality constraint')
    sv <- mirt(dat, model, pars = 'values')
    expect_error(mirt(dat, 1, pars = sv, verbose = FALSE), 'does not declare HYPER')
})
