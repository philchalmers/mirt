hyper_syntax <- "F = 1-10
    PRIOR = (1-10, a1, lnorm, mu_a, sd_a), (1-10, d, norm, mu_d, sd_d)
    HYPER = (mu_a, none), (sd_a, none), (mu_d, none), (sd_d, none)"

hyper_constrain_data <- function(N = 400, dif = 0){
    set.seed(1)
    a <- exp(rnorm(10, .2, .3))
    d <- rnorm(10)
    d2 <- d
    d2[10] <- d2[10] + dif
    list(dat = rbind(simdata(matrix(a), d, N, itemtype = '2PL'),
                     simdata(matrix(a), d2, N, itemtype = '2PL')),
         group = rep(c('A', 'B'), each = N))
}

# The prior SDs satisfy sd^2 = mean[(z - mu)^2 + V], where V are the complete-data variances
# of the unique parameters, which vcov() returns when SE.type = 'complete'
expect_fixed_point <- function(mod, mean, sd, n, log = FALSE){
    v <- mod2values(mod)
    links <- v[which(v$prior_2_hyper == sd), ]
    expect_equal(nrow(links), n)
    vars <- diag(vcov(mod))
    nums <- strsplit(names(vars), '.', fixed = TRUE)
    V <- sapply(links$parnum, function(pn) vars[sapply(nums, function(x) pn %in% x[-1L])])
    z <- links$value
    if(log){
        V <- V / z^2
        z <- log(z)
    }
    hyp <- coef(mod)$HYPER
    expect_equal(hyp[[mean]], mean(z), tolerance = 1e-4)
    expect_equal(hyp[[sd]], sqrt(mean((z - hyp[[mean]])^2 + V)), tolerance = 1e-4)
}

test_that('groups with equal parameters match the single group model', {
    X <- hyper_constrain_data()
    mod <- mirt(X$dat, hyper_syntax, TOL = 1e-6, SE = TRUE, verbose = FALSE)
    mg <- multipleGroup(X$dat, hyper_syntax, group = X$group, invariance = c('slopes', 'intercepts'),
                        TOL = 1e-6, SE = TRUE, verbose = FALSE)
    expect_equal(coef(mg)$HYPER, coef(mod)$HYPER, tolerance = 1e-5)
    expect_equal(coef(mg, simplify = TRUE)$B$items, coef(mod, simplify = TRUE)$items, tolerance = 1e-5)
    expect_equal(logLik(mg), logLik(mod), tolerance = 1e-7)
    expect_equal(extract.mirt(mg, 'logPrior'), extract.mirt(mod, 'logPrior'), tolerance = 1e-5)
    expect_equal(extract.mirt(mg, 'nest'), extract.mirt(mod, 'nest'))
    expect_equal(unname(diag(vcov(mg))), unname(diag(vcov(mod))), tolerance = 1e-4)
})

test_that('constrained parameters are linked once', {
    X <- hyper_constrain_data()
    mod <- mirt(X$dat, paste0(hyper_syntax, "\nCONSTRAIN = (1-3, a1), (4, 5, d), (5, 6, a1)"),
                TOL = 1e-6, SE = TRUE, SE.type = 'complete', verbose = FALSE)
    expect_fixed_point(mod, 'mu_a', 'sd_a', n = 7L, log = TRUE)
    expect_fixed_point(mod, 'mu_d', 'sd_d', n = 9L)

    mg <- multipleGroup(X$dat, paste0(hyper_syntax, "\nCONSTRAINB = (1-6, a1), (1-6, d)"),
                        group = X$group, invariance = c('free_means', 'free_var'),
                        TOL = 1e-6, SE = TRUE, SE.type = 'complete', verbose = FALSE)
    expect_fixed_point(mg, 'mu_a', 'sd_a', n = 14L, log = TRUE)
    expect_fixed_point(mg, 'mu_d', 'sd_d', n = 14L)

    # parameters with opposite signs
    sv <- mirt(X$dat, 1, pars = 'values')
    pair <- list(sv$parnum[sv$parname == 'd'][1:2])
    neg <- mirt(X$dat, sub('1-10, d', '2-10, d', hyper_syntax), technical = list(nconstrain = pair),
                TOL = 1e-6, SE = TRUE, SE.type = 'complete', verbose = FALSE)
    expect_fixed_point(neg, 'mu_d', 'sd_d', n = 9L)
    expect_error(mirt(X$dat, hyper_syntax, technical = list(nconstrain = pair), verbose = FALSE),
                 'cannot both have hierarchical priors')

    # itemdesign uses equality constraints across the items
    des <- data.frame(x = seq(-1, 1, length.out = 10))
    lltm <- mirt(X$dat, "F = 1-10
        PRIOR = (1-10, a1, lnorm, mu_a, sd_a)
        HYPER = (mu_a, none), (sd_a, none)", itemdesign = des, item.formula = ~ x,
        TOL = 1e-6, SE = TRUE, SE.type = 'complete', verbose = FALSE)
    expect_fixed_point(lltm, 'mu_a', 'sd_a', n = 10L, log = TRUE)
})

test_that('group-specific priors with equality constraints', {
    X <- hyper_constrain_data()
    syntax <- "F = 1-10
        PRIOR [A] = (1-10, d, norm, mu_A, 1)
        PRIOR [B] = (1-10, d, norm, mu_B, 1)
        HYPER = (mu_A, none), (mu_B, none)"
    mod <- multipleGroup(X$dat, paste0(syntax, "\nCONSTRAINB = (1-6, d)"), group = X$group,
                         verbose = FALSE)
    v <- mod2values(mod)
    expect_equal(sum(v$prior_1_hyper == 'mu_A', na.rm = TRUE), 10L)
    expect_equal(v$item[which(v$prior_1_hyper == 'mu_B')], paste0('Item_', 7:10))
    expect_error(multipleGroup(X$dat, syntax, group = X$group, invariance = 'intercepts',
                               verbose = FALSE), "'mu_B' is not used")
    # prior given to the second group only
    mod2 <- multipleGroup(X$dat, "F = 1-10
        PRIOR [B] = (1-10, a1, lnorm, mu_a, sd_a)
        HYPER = (mu_a, none), (sd_a, none)
        CONSTRAINB = (1-10, a1), (1-10, d)", group = X$group, TOL = 1e-6, verbose = FALSE)
    mod3 <- mirt(X$dat, "F = 1-10
        PRIOR = (1-10, a1, lnorm, mu_a, sd_a)
        HYPER = (mu_a, none), (sd_a, none)", TOL = 1e-6, verbose = FALSE)
    expect_equal(coef(mod2)$HYPER, coef(mod3)$HYPER, tolerance = 1e-5)
})

test_that('DIF() with hierarchical priors and anchor items', {
    X <- hyper_constrain_data(N = 600, dif = 1)
    items <- colnames(X$dat)
    latent <- c('free_means', 'free_var')
    mod <- multipleGroup(X$dat, hyper_syntax, group = X$group, invariance = c(items[1:4], latent),
                         verbose = FALSE)
    res <- DIF(mod, c('a1', 'd'), items2test = 9:10, verbose = FALSE)
    expect_equal(res$df, c(2, 2))
    expect_true(res$SABIC[1L] > 0 && res$SABIC[2L] < 0)
    # same as fitting the comparison model directly
    con <- multipleGroup(X$dat, hyper_syntax, group = X$group, invariance = c(items[c(1:4, 9)], latent),
                         verbose = FALSE)
    expect_equal(res$SABIC[1L], extract.mirt(mod, 'SABIC') - extract.mirt(con, 'SABIC'),
                 tolerance = .05)

    full <- multipleGroup(X$dat, hyper_syntax, group = X$group, invariance = c(items, latent),
                          verbose = FALSE)
    drop <- DIF(full, 'd', items2test = 10, scheme = 'drop', return_models = TRUE,
                verbose = FALSE)[[1L]]
    v <- mod2values(drop)
    pick <- v$item == 'Item_10' & v$parname == 'd'
    expect_equal(as.character(v$prior.type[pick]), c('norm', 'norm'))
    expect_equal(v$prior_2_hyper[pick], c('sd_d', 'sd_d'))
    expect_equal(sum(v$prior_2_hyper == 'sd_d', na.rm = TRUE), 11L)
    seq_drop <- DIF(full, c('a1', 'd'), items2test = 9:10, scheme = 'drop_sequential', verbose = FALSE)
    expect_equal(rownames(seq_drop), 'Item_10')
})

test_that('numeric priors with equality constraints', {
    X <- hyper_constrain_data()
    first <- mirt(X$dat, "F = 1-10
        PRIOR = (1, a1, lnorm, 0, .1)
        CONSTRAIN = (1, 2, a1)", verbose = FALSE)
    second <- mirt(X$dat, "F = 1-10
        PRIOR = (2, a1, lnorm, 0, .1)
        CONSTRAIN = (1, 2, a1)", verbose = FALSE)
    both <- mirt(X$dat, "F = 1-10
        PRIOR = (1, 2, a1, lnorm, 0, .1)
        CONSTRAIN = (1, 2, a1)", verbose = FALSE)
    a1 <- coef(first)$Item_1[1L, 'a1']
    expect_equal(extract.mirt(first, 'logPrior'), dlnorm(a1[[1L]], 0, .1, log = TRUE), tolerance = 1e-5)
    expect_equal(coef(second)$Item_1, coef(first)$Item_1, tolerance = 1e-3)
    expect_equal(extract.mirt(second, 'logPrior'), extract.mirt(first, 'logPrior'), tolerance = 1e-3)
    expect_equal(logLik(both), logLik(first), tolerance = 1e-6)

    # parameters released by DIF() keep their priors
    full <- multipleGroup(X$dat, "F = 1-10
        PRIOR = (1-10, d, norm, 0, .3)", group = X$group,
        invariance = c('slopes', 'intercepts', 'free_means', 'free_var'), verbose = FALSE)
    drop <- DIF(full, 'd', items2test = 1, scheme = 'drop', return_models = TRUE, verbose = FALSE)[[1L]]
    v <- mod2values(drop)
    expect_equal(as.character(v$prior.type[v$item == 'Item_1' & v$parname == 'd']), c('norm', 'norm'))
})

test_that('gen.difficulty() omits the hyperparameters', {
    X <- hyper_constrain_data()
    mod <- mirt(X$dat, hyper_syntax, verbose = FALSE)
    expect_equal(names(gen.difficulty(mod, type = 'mean')), colnames(X$dat))
})
