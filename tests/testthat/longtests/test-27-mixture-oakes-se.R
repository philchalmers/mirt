test_that('mixture Oakes SEs match a numerical Hessian', {
    set.seed(1)
    J <- 8; N <- 3000
    a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
    cls <- rbinom(N, 1, .4)
    dat <- simdata(a, d, N, '2PL', Theta = matrix(ifelse(cls == 1, rnorm(N, 1.5, .6), rnorm(N))))
    inv <- c(colnames(dat), 'free_means', 'free_var')
    fit <- function(pars = NULL, TOL = 1e-10, SE = FALSE)
        multipleGroup(dat, 1, dentype = 'mixture-2', invariance = inv, pars = pars, TOL = TOL,
                      SE = SE, verbose = FALSE, technical = list(set.seed = 1, NCYCLES = 20000))
    mod <- fit(SE = TRUE)
    sv <- mod2values(mod); est <- which(sv$est)
    cons <- extract.mirt(mod, 'constrain')
    free <- est[!(sv$parnum[est] %in% unlist(lapply(cons, function(x) x[-1L])))]
    setp <- function(p){
        sv2 <- sv; sv2$value[free] <- p
        for(cc in cons) sv2$value[sv2$parnum %in% cc] <- sv2$value[sv2$parnum == cc[1L]]
        sv2
    }
    ll <- function(p) extract.mirt(fit(pars = setp(p), TOL = NaN), 'logLik')
    # EM ends at a stationary point of the reported log-likelihood
    expect_true(max(abs(numerical_deriv(sv$value[free], ll))) < 0.01)
    H <- numerical_deriv(sv$value[free], ll, gradient = FALSE, delta = 1e-4)
    ratio <- sqrt(diag(vcov(mod))) / sqrt(diag(solve(-H)))
    expect_equal(unname(ratio), rep(1, length(free)), tolerance = 1e-3)
})

test_that('supplied latent mean starts are kept with free_means', {
    set.seed(2)
    a <- matrix(rlnorm(6, .2, .3)); d <- matrix(rnorm(6))
    dat <- rbind(simdata(a, d, 500, '2PL'), simdata(a, d, 500, '2PL', mu = 1))
    group <- rep(c('a', 'b'), each = 500)
    inv <- c(colnames(dat), 'free_means', 'free_var')
    sv <- multipleGroup(dat, 1, group = group, invariance = inv, pars = 'values')
    sv$value[sv$group == 'b' & sv$parname == 'MEAN_1'] <- 0.37
    mod <- multipleGroup(dat, 1, group = group, invariance = inv, pars = sv, TOL = NaN,
                         verbose = FALSE)
    expect_equal(unname(coef(mod)$b$GroupPars[1L]), 0.37)
})
