## a3: BL.LL() ignores item priors, so SE.type = 'Richardson' / 'forward' /
## 'central' and method = 'BL' work on the likelihood only, even for MAP fits.
## Independent check: numerical Hessian of logLik + logPrior (each evaluated by a
## fixed-parameter refit with TOL = NaN), and the exact MAP found by optim().
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
dat <- expand.table(LSAT7)
mm <- mirt.model('F = 1-5
                  PRIOR = (1-5, a1, norm, 1, 0.3), (1-5, d, norm, 0, 1)')
mod <- mirt(dat, mm, SE = TRUE, SE.type = 'Richardson', verbose = FALSE)
modO <- mirt(dat, mm, SE = TRUE, SE.type = 'Oakes', verbose = FALSE)
sv <- mod2values(mod)
est <- which(sv$est)
logpost <- function(p){
    sv2 <- sv; sv2$value[est] <- p; sv2$est <- FALSE
    m <- mirt(dat, mm, pars = sv2, TOL = NaN, verbose = FALSE)
    extract.mirt(m, 'logLik') + extract.mirt(m, 'logPrior')
}
H <- numerical_deriv(sv$value[est], logpost, gradient = FALSE, delta = 1e-4)
se_num <- sqrt(diag(solve(-H)))
out <- data.frame(par = colnames(vcov(mod)), Richardson = sqrt(diag(vcov(mod))),
                  Oakes = sqrt(diag(vcov(modO))), numerical = se_num)
out$R_ratio <- out$Richardson / out$numerical
out$O_ratio <- out$Oakes / out$numerical
print(out, digits = 5)
cat('max |Richardson/numerical - 1|:', max(abs(out$R_ratio - 1)), '\n')

## method = 'BL' should find the MAP (same as EM with priors)
modBL <- mirt(dat, mm, method = 'BL', verbose = FALSE)
opt <- optim(sv$value[est], function(p) -logpost(p), method = 'BFGS',
             control = list(reltol = 1e-12))
cat('max |BL - MAP| :', max(abs(mod2values(modBL)$value[est] - opt$par)), '\n')
cat('max |EM - MAP| :', max(abs(sv$value[est] - opt$par)), '\n')
