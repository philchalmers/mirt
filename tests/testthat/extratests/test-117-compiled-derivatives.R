central <- function(f, x, h = 1e-5)
    sapply(seq_along(x), function(i){
        d <- replace(numeric(length(x)), i, h)
        (f(x + d) - f(x - d)) / (2 * h)
    })

test_that('Hessian of the general factors in bfactor()', {
    set.seed(1)
    dat <- simdata(matrix(1, 8), matrix(seq(-1, 1, length.out=8)), 500, '2PL')
    model <- 'G = 1-4
              H = 5-8
              COV = G*H, G*G
              FREE = (GROUP, MEAN_1)
              FIXED = (1, a1), (1, d)'
    specific <- c(1, 1, 2, 2, 1, 1, 2, 2)
    fit <- function(...) bfactor(dat, specific, model, verbose=FALSE, quadpts=7, ...)
    mod <- suppressWarnings(fit(technical=list(NCYCLES=3)))
    pars <- extract.mirt(mod, 'pars')
    group <- pars[[9L]]
    expect_true(group@BFACTOR)
    # arbitrary expected counts and parameters
    group@rrb <- seq(1, 5, length.out=nrow(group@Thetabetween))
    group@rrs <- matrix(seq(1, 3, length.out=length(group@theta) * 2), ncol=2L)
    par <- group@par
    par[names(group@est) %in% c('MEAN_1', 'COV_11', 'COV_21')] <- c(.2, 1.3, .3)
    Theta <- extract.mirt(mod, 'Theta')
    deriv <- function(par){
        group@par[] <- par
        .Call('dgroup', group, Theta, matrix(0L), TRUE, FALSE, TRUE, TRUE)
    }
    pick <- which(names(group@est) %in% c('MEAN_1', 'MEAN_2', 'COV_11', 'COV_21', 'COV_22'))
    hess <- central(function(par) deriv(par)$grad, par)
    expect_equal(deriv(par)$hess[pick, pick], hess[pick, pick], tolerance=1e-5,
                 ignore_attr=TRUE)
})

test_that('gradient with itemdesign uses the design at every node', {
    set.seed(1)
    J <- 6L
    dat <- simdata(matrix(1, J), matrix(seq(-1, 1, length.out=J)), 300, '2PL')
    design <- data.frame(x=c(-1.5, -.5, .3, .8, 1.2, 2))
    mod <- suppressWarnings(mirt(dat, 1, '2PL', itemdesign=design, item.formula = ~ x,
                                 verbose=FALSE, technical=list(NCYCLES=3)))
    pars <- extract.mirt(mod, 'pars')
    item <- pars[[3L]]
    Theta <- matrix(seq(-2, 2, length.out=5))
    for(i in seq_len(J)) pars[[i]]@dat <- matrix(0, 5, 2)
    for(node in c(1L, 5L)){
        pars[[3L]]@dat[] <- 0
        pars[[3L]]@dat[node, ] <- c(3, 7)
        grad <- .Call('computeDPars', list(pars), list(Theta), matrix(0, 1L, J),
                      max(pars[[J + 1L]]@parnum), 0L, TRUE, 0L, TRUE)$grad[item@parnum]
        LL <- function(par){
            item@par[] <- par
            P <- mirt:::computeItemtrace(list(item), Theta, c(1L, 3L), CUSTOM.IND=integer())
            sum(pars[[3L]]@dat * log(P))
        }
        num <- central(LL, item@par)
        expect_equal(grad[1:4], num[1:4], tolerance=1e-5)
        expect_true(all(num[1:2] != 0))
    }
})

test_that('ggum gradient', {
    for(nfact in 1:2){
        mod <- mirt(Science, nfact, 'ggum', TOL=NaN, verbose=FALSE)
        item <- extract.item(mod, 1)
        theta <- seq(-3, 3, length.out=7)
        Theta <- as.matrix(expand.grid(rep(list(theta), nfact)))
        par <- c(1.2, .8)[1:nfact]
        par <- c(par, c(.3, -.5)[1:nfact], -1.5, -1, -.4)
        item@dat <- matrix(1 + seq_len(nrow(Theta) * 4) %% 5, ncol=4)
        item@any.prior <- FALSE
        LL <- function(par){
            item@par[] <- par
            sum(item@dat * log(mirt:::ProbTrace(item, Theta)))
        }
        num <- central(LL, par)
        item@par[] <- par
        expect_equal(as.vector(mirt:::Deriv(item, Theta)$grad), num, tolerance=1e-6)
        # a node located exactly at the item
        item@par[nfact + 1:nfact] <- 0
        expect_true(all(is.finite(mirt:::Deriv(item, Theta)$grad)))
    }
})

test_that('Louis and crossprod standard errors', {
    set.seed(12)
    a <- matrix(c(1, 1.2, .8, 1.5, 1))
    d <- rbind(c(1.5, 0, -1), c(1, 0, -1.2), c(2, .5, -1), c(.5, NA, NA), c(-.3, NA, NA))
    dat <- simdata(a, d, 600, c(rep('graded', 3), rep('2PL', 2)))
    dat[cbind(sample(600, 100, TRUE), sample(4, 100, TRUE))] <- NA
    group <- rep(c('A', 'B'), length.out=nrow(dat))
    se <- function(type){
        mod <- multipleGroup(dat, 1, c(rep('graded', 3), rep('2PL', 2)), group=group, SE=TRUE, SE.type=type,
                             invariance=c('slopes', 'intercepts', 'free_means', 'free_var'),
                             verbose=FALSE, TOL=1e-6)
        sqrt(diag(vcov(mod)))
    }
    expect_equal(se('Louis'),
        c(0.154459, 0.138756, 0.113835, 0.127205, 0.201979, 0.141716, 0.128867, 0.151481, 0.143386,
        0.148221, 0.107905, 0.116876, 0.28292, 0.149165, 0.150012, 0.101784, 0.107326, 0.23064),
        tolerance=1e-4, ignore_attr=TRUE)
    expect_equal(se('crossprod'),
        c(0.159159, 0.141989, 0.115597, 0.129927, 0.206426, 0.143742, 0.131635, 0.152427, 0.139441,
        0.145639, 0.107555, 0.11638, 0.296953, 0.148102, 0.14648, 0.102507, 0.109092, 0.232453),
        tolerance=1e-4, ignore_attr=TRUE)
    # latent classes
    lca <- mdirt(expand.table(LSAT7), 2, SE=TRUE, SE.type='crossprod', verbose=FALSE)
    expect_equal(sqrt(diag(vcov(lca))),
        c(0.175737, 0.220426, 0.23183, 0.16172, 0.236558, 0.323366, 0.188969, 0.119226, 0.177605,
        0.18477, 0.239007),
        tolerance=1e-4, ignore_attr=TRUE)
})
