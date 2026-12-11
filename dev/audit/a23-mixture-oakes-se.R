## a23: Oakes SEs for mixture models (dentype = 'mixture-k')
## Independent check: inverse of a numerical Hessian of the observed marginal
## log-likelihood, each value from mirt's own fixed-parameter refit (TOL = NaN).
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
set.seed(1)
J <- 12; N <- 3000
a <- matrix(rlnorm(J, .2, .3)); d <- matrix(rnorm(J))
cls <- rbinom(N, 1, .4)
Theta <- matrix(ifelse(cls == 1, rnorm(N, 1.5, 0.6), rnorm(N)))
dat <- simdata(a, d, N, '2PL', Theta = Theta)
inv <- c(colnames(dat), 'free_means', 'free_var')
mod <- multipleGroup(dat, 1, dentype = 'mixture-2', invariance = inv, SE = TRUE,
                     verbose = FALSE, TOL = 1e-8, technical = list(set.seed = 1, NCYCLES = 20000))
sv <- mod2values(mod)
est <- which(sv$est)
cons <- extract.mirt(mod, 'constrain')
# free parameters, one per equality constraint set
free <- est[!(sv$parnum[est] %in% unlist(lapply(cons, function(x) x[-1L])))]
setp <- function(p){
    sv2 <- sv
    sv2$value[match(sv$parnum[free], sv2$parnum)] <- p
    for(cc in cons) sv2$value[sv2$parnum %in% cc] <- sv2$value[sv2$parnum == cc[1L]]
    # keep est/constraints as fitted; TOL = NaN evaluates without EM steps
    sv2
}
ll <- function(p){
    m <- multipleGroup(dat, 1, dentype = 'mixture-2', pars = setp(p), TOL = NaN, invariance = inv,
                       verbose = FALSE, technical = list(set.seed = 1))
    extract.mirt(m, 'logLik')
}
cat('logLik check:', ll(sv$value[free]), 'vs', extract.mirt(mod, 'logLik'), '\n')
H <- numerical_deriv(sv$value[free], ll, gradient = FALSE, delta = 1e-4)
se_num <- sqrt(diag(solve(-H)))
vc <- vcov(mod)
stopifnot(ncol(vc) == length(free))   # vcov columns are the free parameters, in order
se_oakes <- sqrt(diag(vc))
out <- data.frame(par = paste(sv$group[free], sv$name[free], sep = '.'),
                  oakes = se_oakes, numerical = se_num, ratio = se_oakes / se_num)
print(out, digits = 4, row.names = FALSE)
cat('ratio range:', range(out$ratio), '\n')
## the numerical gradient at the reported solution should be ~0 for this comparison
cat('max |numerical gradient| at the EM solution:', max(abs(numerical_deriv(sv$value[free], ll))), '\n')
print(coef(mod, simplify = TRUE)[[2]][c('means', 'cov', 'class_proportion')])

## Findings (2026-12-11), this script as is:
## - main: Oakes/numerical SE ratios 0.07-0.44; the latent SEs are 4-14 times too small
##   (MEAN_1 0.068 vs 0.286, COV_11 0.061 vs 0.612, PI 0.039 vs 0.557), and the
##   numerical gradient at the EM solution is 1.29.
## - Two causes:
##   1. Deriv.mix() and the latent complete-data block of the Oakes Hessian were wrong
##      (takuizum's a23 logic fixes these).
##   2. updatePrior() renormalized each class's normal density on the quadrature grid,
##      while the M-step and the Oakes derivatives use the plain normal density. The
##      E-step model and the M-step model differed, so EM converged to a point that is not
##      the maximum of the reported logLik and the Oakes identity did not hold. The
##      mixture likelihood is very flat in (MEAN, COV, PI), so this small mismatch moves
##      the estimates and inflates the SE error. Now all classes are scaled by one
##      common constant (the standard normal's grid sum).
## - fixed: ratios 1.0000 for all 27 parameters; numerical gradient 0.0006.
## - logLik is not comparable across versions (-18052.59 main, -18052.81 fixed): the
##   class densities are no longer renormalized, so tail mass outside the grid is lost
##   instead of being redistributed.
