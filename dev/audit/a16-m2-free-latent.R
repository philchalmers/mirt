## a16: M2() leaves free latent mean/variance parameters out of the Jacobian (delta),
## while df still subtracts them.
## Independent check: the same model in two parameterizations must give the same M2.
##   (A) Rasch: slopes fixed at 1, latent variance free
##   (B) 1PL:   one common slope (equality constrained), latent variance fixed at 1
## Before the fix (A) has one Jacobian column fewer than (B).
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
set.seed(1)
a <- matrix(rlnorm(10, 0, .4)); d <- matrix(rnorm(10))
dat <- simdata(a, d, 3000, '2PL')     # misfitting for a Rasch model, so M2 is large
modA <- mirt(dat, 1, 'Rasch', verbose = FALSE, TOL = 1e-10)
modB <- mirt(dat, 'F = 1-10
                   CONSTRAIN = (1-10, a1)', verbose = FALSE, TOL = 1e-10)
cat('logLik A/B:', extract.mirt(modA, 'logLik'), extract.mirt(modB, 'logLik'), '\n')
for(type in c('M2*', 'C2')){
    fA <- M2(modA, type = type, calcNull = FALSE)
    fB <- M2(modB, type = type, calcNull = FALSE)
    cat(sprintf('%-4s Rasch: M2 = %.5f df = %d   1PL: M2 = %.5f df = %d\n',
                type, fA$M2, fA$df, fB$M2, fB$df))
}
## QMC integration (nodes move with the latent variance)
fA <- M2(modA, QMC = TRUE, calcNull = FALSE); fB <- M2(modB, QMC = TRUE, calcNull = FALSE)
cat(sprintf('QMC  Rasch: M2 = %.5f   1PL: M2 = %.5f\n', fA$M2, fB$M2))
