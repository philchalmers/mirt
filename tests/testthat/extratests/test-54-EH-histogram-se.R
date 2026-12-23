se <- function(mod) sqrt(diag(vcov(mod)))

test_that('EH standard errors account for the estimated histogram', {
    set.seed(1)
    N <- 2000; J <- 8
    a <- c(1, rlnorm(J-1, .2, .3)); d <- c(0, rnorm(J-1))
    dat <- simdata(matrix(a), matrix(d), N, itemtype = '2PL')
    sv <- mirt(dat, 1, dentype = 'EH', pars = 'values')
    pick <- sv$item == 'Item_1' & sv$parname %in% c('a1', 'd')
    sv$value[pick] <- c(1, 0)
    sv$est[pick] <- FALSE
    sv$est[sv$parname %in% c('MEAN_1', 'COV_11')] <- TRUE
    # with few nodes the item parameters and histogram can be estimated jointly
    mod <- mirt(dat, 1, dentype = 'EH', pars = sv, SE = TRUE, verbose = FALSE, TOL = 1e-7,
                quadpts = 5, technical = list(theta_lim = c(-2, 2), NCYCLES = 20000))
    theta <- as.vector(mod@Model$Theta)
    prior <- as.vector(mod@Internals$Prior[[1]])
    vals <- mod2values(mod)
    slopes <- vals$value[vals$parname == 'a1']
    ints <- vals$value[vals$parname == 'd']
    nll <- function(p){
        A <- c(1, p[1:7]); D <- c(0, p[8:14])
        w <- exp(c(p[15:18], 0)); w <- w / sum(w)
        P <- plogis(outer(theta, A) + rep(D, each=5), log.p = TRUE)
        Q <- plogis(-outer(theta, A) - rep(D, each=5), log.p = TRUE)
        -sum(log(exp(dat %*% t(P) + (1 - dat) %*% t(Q)) %*% w))
    }
    p <- c(slopes[-1], ints[-1], log(prior[1:4] / prior[5]))
    acov <- solve(numDeriv::hessian(nll, p))
    moments <- function(p){
        w <- exp(c(p, 0)); w <- w / sum(w)
        c(sum(w * theta), sum(w * theta^2) - sum(w * theta)^2)
    }
    expect_equal(unname(coef(mod, simplify=TRUE)$means), moments(p[15:18])[1], tolerance = 1e-3)
    jac <- numDeriv::jacobian(moments, p[15:18])
    SEs <- se(mod)
    expect_equal(unname(SEs[seq(1, 13, by=2)]), sqrt(diag(acov))[1:7], tolerance = 1e-3)
    expect_equal(unname(SEs[seq(2, 14, by=2)]), sqrt(diag(acov))[8:14], tolerance = 1e-3)
    expect_equal(unname(SEs[15:16]), sqrt(diag(jac %*% acov[15:18, 15:18] %*% t(jac))),
                 tolerance = 1e-3)
})

test_that('SE types agree for multiple-group EH and EHW models', {
    set.seed(1)
    J <- 8
    a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
    group <- rep(c('D1', 'D2'), each=500)
    dat <- rbind(simdata(a, d, 500, itemtype = '2PL'),
                 simdata(a, d, 500, itemtype = '2PL', mu = .5, sigma = matrix(.64)))
    for(dentype in c('EH', 'EHW')){
        fit <- function(SE.type)
            multipleGroup(dat, 1, group, invariance = c('slopes', 'intercepts', 'free_means', 'free_var'),
                          dentype = dentype, SE = TRUE, SE.type = SE.type, verbose = FALSE,
                          quadpts = 41, TOL = 1e-3)
        # EHW failed with Oakes, as the latent mean and variance were not counted as estimated
        oakes <- se(fit('Oakes'))
        expect_length(oakes, 2*J + 2)
        expect_true(all(is.finite(oakes)))
        expect_equal(oakes, se(fit('Richardson')), tolerance = .005)
        expect_equal(oakes, se(fit('Louis')), tolerance = .005)
        expect_equal(oakes, se(fit('crossprod')), tolerance = .5)
        # treating the histogram as known gives smaller SEs
        expect_true(all(oakes[1:(2*J)] > se(fit('complete'))[1:(2*J)]))
    }
})
