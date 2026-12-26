test_that('mdirt() with covariates', {
    set.seed(1)
    N <- 1500
    covdata <- data.frame(x=rnorm(N), z=rbinom(N, 1, .5))
    sample_rows <- function(eta) apply(exp(eta), 1, function(p) sample(length(p), 1, prob=p))
    respond <- function(P){
        ret <- (matrix(runif(length(P)), nrow(P)) < P) * 1
        colnames(ret) <- paste0('Item', 1:ncol(P))
        ret
    }
    check <- function(dat, ...){
        fit <- function(...) mdirt(dat, covdata=covdata, verbose=FALSE, ...)
        mod <- fit(..., TOL=1e-6, SE=TRUE)
        sv <- mod2values(mod)
        LL <- function(i, h){
            sv$value[i] <- sv$value[i] + h
            extract.mirt(fit(..., pars=sv, TOL=NaN), 'logLik')
        }
        pick <- which(sv$est & sv$item %in% c('GROUP', 'BETA'))
        gradient <- sapply(pick, function(i) (LL(i, .01) - LL(i, -.01)) / .02)
        expect_true(all(abs(gradient) < .05))
        numerical <- fit(..., TOL=1e-6, SE=TRUE, SE.type='Richardson')
        expect_equal(diag(vcov(mod)), diag(vcov(numerical)), tolerance=1e-3)
        mod
    }

    # three latent classes
    class <- sample_rows(with(covdata, cbind(.5 + x, -.3 + .8*z, 0)))
    P <- rbind(rep(c(.85, .15), each=4), rep(c(.85, .15), 4), rep(c(.2, .85), each=4))
    dat <- respond(P[class, ])
    mod <- check(dat, model=3, formula = ~ x + z)
    est <- coef(mod)$lr.betas$betas
    expect_equal(unname(as.matrix(est)), cbind(c(.374, 1.007, .198), c(-.244, .104, .731), 0),
                 tolerance=.01)
    expect_equal(sum(summary(mod, verbose=FALSE)$Class.Probability$prob), 1, tolerance=1e-6)
    mod2 <- check(dat, model=3, formula = list(F1 = ~ x, F2 = ~ z))
    expect_equal(anova(mod2, mod)$df[2], 2)

    # sum scores, item fit and residuals use the class probabilities of the whole sample
    fs <- fscores(mod, method='EAPsum', full.scores=FALSE, verbose=FALSE)
    expect_equal(sum(fs$expected), N, tolerance=1e-3)
    expect_true(all(is.finite(itemfit(mod)$S_X2)))
    res <- residuals(mod, verbose=FALSE)
    expect_true(all(abs(res[upper.tri(res)]) < .1))
    expect_error(M2(mod), 'Latent regression')

    # two binary attributes
    Theta <- as.matrix(expand.grid(A1=0:1, A2=0:1))
    class <- sample_rows(with(covdata, cbind(0, -.2 + .9*x, -.5 + .7*z, .4 + .9*x + .7*z)))
    P <- cbind(matrix(ifelse(Theta[class, 1] == 1, .85, .5), N, 5),
               matrix(ifelse(Theta[class, 2] == 1, .8, .5), N, 5))
    dat <- respond(P)
    mod <- check(dat, model='A1 = 1-5
                             A2 = 6-10', customTheta=Theta, formula = list(A1 = ~ x, A2 = ~ z))
    est <- as.matrix(coef(mod)$lr.betas$betas)
    expect_equal(c(est[2, 1], est[3, 2]), c(.9, .7), tolerance=.4)
    expect_equal(sum(est != 0), 2)
})
