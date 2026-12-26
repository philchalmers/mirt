test_that('DeltaMethod() with several values and wald() with supplied estimates', {
    set.seed(1)
    x <- 1:100
    g <- rep(0:1, each=50)
    lmod <- lm(y ~ x + g, data.frame(y=rnorm(100, 4*x, 5), x=x, g=g))
    B <- coef(lmod)
    acov <- vcov(lmod)

    # several values, compared with the analytic derivatives
    fn <- function(par, power = 1) c(1 / sum(par[1:2])^power, 1 / sum(par[1:3])^power)
    out <- DeltaMethod(fn, B, acov, return.jacobian=TRUE)
    J <- rbind(c(-1, -1, 0) / sum(B[1:2])^2, -1 / sum(B)^2)
    expect_equal(out$jacobian, J, tolerance=1e-6)
    expect_equal(out$acov, J %*% acov %*% t(J), tolerance=1e-6)
    expect_equal(out$se, sqrt(diag(out$acov)))
    for(i in 1:2){
        single <- DeltaMethod(function(par) fn(par)[i], B, acov)
        expect_equal(single$fn_par, out$fn_par[i])
        expect_equal(single$se, out$se[i])
        expect_null(single$jacobian)
    }
    # arguments of fn() are still passed along
    expect_equal(DeltaMethod(fn, B, acov, power=2)$fn_par, out$fn_par^2)
    expect_equal(DeltaMethod(fn, B, acov, type='central')$se, out$se, tolerance=1e-4)

    # Wald tests from the estimates and their covariance matrix
    slope <- wald(L='x = 4', B=B, acov=acov)
    expect_equal(slope$W, unname((B['x'] - 4)^2 / acov['x', 'x']))
    expect_equal(slope, wald(L=matrix(c(0, 1, 0), 1), C=4, B=unname(B), acov=unname(acov)))
    expect_equal(wald(L='x = g', B=unname(B), acov=acov), wald(L='x = g', B=B, acov=unname(acov)))
    expect_equal(wald(L=matrix(c(1, -1), 1), B=out$fn_par, acov=out$acov)$W,
                 diff(out$fn_par)^2 / (out$acov[1, 1] + out$acov[2, 2] - 2*out$acov[1, 2]))

    # same as using the model, which can also be combined with another covariance matrix
    mod <- mirt(expand.table(LSAT7), 1, SE=TRUE, verbose=FALSE)
    B2 <- extract.mirt(mod, 'parvec')
    expect_equal(wald(L='a1.1 = a1.5', B=B2, acov=vcov(mod)), wald(mod, 'a1.1 = a1.5'))
    expect_equal(wald(B=B2, acov=vcov(mod)), wald(mod))
    expect_equal(wald(mod, 'a1.5 = 0', acov=2*vcov(mod))$W, wald(mod, 'a1.5 = 0')$W / 2)

    expect_error(wald(L='x = 4', B=B), 'must both be supplied')
    expect_error(wald(L='x = 4', B=rev(B), acov=acov), 'do not match')
    expect_error(wald(L='x = 4', B=B[-1], acov=acov), 'one row and one column')
    expect_error(wald(L='x = 4', B=unname(B), acov=unname(acov)), 'must be named')
})
