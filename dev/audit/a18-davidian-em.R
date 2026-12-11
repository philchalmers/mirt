## a18: dentype = 'Davidian-k' EM is not monotone and stops below the maximum.
## Independent checks: (1) the EM log-likelihood history must never decrease;
## (2) at the reported solution, the observed log-likelihood (mirt's own value from a
## fixed-parameter refit, TOL = NaN) should be stationary: no direction should improve
## it. optim() over all free parameters, started at the EM solution, measures the gap.
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
set.seed(1)
N <- 3000; J <- 15
Theta <- matrix(scale(rchisq(N, 4)))          # skewed latent trait
a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
dat <- simdata(a, d, N, '2PL', Theta = Theta)
mod <- mirt(dat, 1, dentype = 'Davidian-3', verbose = FALSE, TOL = 1e-6,
            technical = list(NCYCLES = 5000))
LLh <- extract.mirt(mod, 'LLhistory')
cat('EM cycles:', length(LLh), ' largest decrease in logLik history:',
    max(-diff(LLh)), '\n')
sv <- mod2values(mod)
est <- which(sv$est)
ll <- function(p){
    sv2 <- sv; sv2$value[est] <- p
    m <- try(mirt(dat, 1, dentype = 'Davidian-3', pars = sv2, TOL = NaN, verbose = FALSE),
             silent = TRUE)
    if(inherits(m, 'try-error')) return(-Inf)
    extract.mirt(m, 'logLik')
}
cat('logLik at EM solution:', extract.mirt(mod, 'logLik'), ' refit:', ll(sv$value[est]), '\n')
g <- numerical_deriv(sv$value[est], ll)
cat('max |numerical gradient| at EM solution:', max(abs(g)), ' (parameter',
    paste(sv$item[est][which.max(abs(g))], sv$name[est][which.max(abs(g))]), ')\n')
o <- optim(sv$value[est], function(p) -ll(p), method = 'BFGS',
           control = list(maxit = 500, reltol = 1e-12))
cat('logLik after optim from the EM solution:', -o$value,
    ' gain:', -o$value - extract.mirt(mod, 'logLik'), '\n')
print(sv[sv$item == 'GROUP', c('name', 'value', 'est')])
cat('Gaussian 2PL logLik for comparison:', extract.mirt(mirt(dat, 1, verbose = FALSE), 'logLik'), '\n')

## Results (2026-12-11), same data:
## Davidian-3  main:  logLik decreased by 1.28 during EM, ended at -23248.52 with a
##                    gradient of 55.9 in PHI_1; optim() from there reached -23231.88.
##             fixed: monotone, -23231.88, gradient 0.002, optim() gains 3e-9.
## Davidian-2  main:  stays at N(0, 1) (PHI_1 = pi/2): -23315.96, the Gaussian logLik;
##                    that point is stationary, so optim() cannot leave it either.
##             fixed: monotone, -23235.18, gradient 0.003, optim() gains 1e-8.
