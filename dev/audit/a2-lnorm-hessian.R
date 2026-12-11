## a2: lnorm prior Hessian sign (R DerivativePriors() and C++ d_priors())
## Independent check: Oakes SEs (analytic prior Hessian) vs the inverse of a
## numerical Hessian of the full log-posterior, where the log-posterior at each
## point is mirt's own logLik + logPrior from a fixed-parameter refit (TOL = NaN).
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
dat <- expand.table(LSAT7)
mm <- mirt.model('F = 1-5
                  PRIOR = (1-5, a1, lnorm, 0.2, 0.3)')
mod <- mirt(dat, mm, SE = TRUE, verbose = FALSE)            # default SE.type = 'Oakes'
sv <- mod2values(mod)
est <- which(sv$est)
logpost <- function(p){
    sv2 <- sv; sv2$value[est] <- p; sv2$est <- FALSE
    m <- mirt(dat, mm, pars = sv2, TOL = NaN, verbose = FALSE)
    extract.mirt(m, 'logLik') + extract.mirt(m, 'logPrior')
}
H <- numerical_deriv(sv$value[est], logpost, gradient = FALSE, delta = 1e-4)
se_num <- sqrt(diag(solve(-H)))
se_oakes <- sqrt(diag(vcov(mod)))
out <- data.frame(par = colnames(vcov(mod)), oakes = se_oakes, numerical = se_num,
                  ratio = se_oakes / se_num)
print(out, digits = 5)
cat('max |ratio - 1| over a1 SEs:', max(abs(out$ratio[grepl('^a1', out$par)] - 1)), '\n')

## direct check of the prior's second derivative (no model needed)
lp <- function(a, mu = 0.2, s = 0.3) dlnorm(a, mu, s, log = TRUE)
item <- extract.item(mod, 1)
for(a in c(0.5, 1, 3)){
    item@par[1] <- a
    np <- length(item@par)
    dp <- mirt:::DerivativePriors(item, grad = numeric(np), hess = matrix(0, np, np))
    cat('a =', a, ' R prior hess:', dp$hess[1, 1],
        ' numeric:', numerical_deriv(a, lp, gradient = FALSE), '\n')
}
