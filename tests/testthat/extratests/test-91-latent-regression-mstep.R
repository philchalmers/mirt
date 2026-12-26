test_that('latent regression estimates are the maximum with different predictors', {
    set.seed(3)
    N <- 600
    covdata <- data.frame(x1=rnorm(N), x2=rbinom(N, 1, .6))
    e <- matrix(rnorm(N*2), N) %*% chol(matrix(c(1, .6, .6, 1), 2))
    Theta <- cbind(.7*covdata$x1, .8*covdata$x2) + e
    a <- matrix(0, 10, 2)
    a[1:5, 1] <- a[6:10, 2] <- 1.3
    dat <- simdata(a, rep(seq(-1, 1, length.out=5), 2), itemtype='2PL', Theta=Theta)
    fit <- function(model, formula, ...)
        mirt(dat, model, covdata=covdata, formula=formula, quadpts=15, verbose=FALSE, ...)
    # derivatives of the log-likelihood for the latent parameters
    gradient <- function(mod, ...){
        sv <- mod2values(mod)
        pick <- which(sv$est & sv$class %in% c('GroupPars', 'lrPars'))
        LL <- function(i, h){
            sv$value[i] <- sv$value[i] + h
            extract.mirt(fit(..., pars=sv, TOL=NaN), 'logLik')
        }
        sapply(pick, function(i) (LL(i, .01) - LL(i, -.01)) / .02)
    }
    model <- mirt.model('F1 = 1-5
                         F2 = 6-10
                         COV = F1*F2')
    formula <- list(F1 = ~ x1, F2 = ~ x2)
    mod <- fit(model, formula, TOL=1e-5)
    expect_true(all(abs(gradient(mod, model, formula)) < .1))

    # fixed item parameters
    sv <- mirt(dat, 1, covdata=covdata, formula = ~ x1 + x2, pars='values')
    items <- !(sv$item %in% c('GROUP', 'BETA'))
    sv$est[items] <- FALSE
    sv$value[sv$parname == 'a1'] <- 1.2
    sv$value[sv$parname == 'd'] <- rep(seq(-.5, 1.5, length.out=5), 2)
    for(free_var in c(FALSE, TRUE)){
        sv$est[sv$parname == 'COV_11'] <- free_var
        mod <- fit(1, ~ x1 + x2, pars=sv, TOL=1e-6, SE=TRUE)
        expect_true(all(abs(gradient(mod, 1, ~ x1 + x2)) < .1))
        expect_true(all(is.finite(sqrt(diag(vcov(mod))))))
    }
})
