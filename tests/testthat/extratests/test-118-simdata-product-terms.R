# simdata(model = ) for models with product terms, such as (F1*F2)

# a model evaluated at fixed parameter values
fixed_model <- function(dat, syntax, itemtype, slopes){
    sv <- mirt(dat, syntax, itemtype=itemtype, pars='values')
    for(nm in names(slopes)) sv$value[sv$parname == nm & sv$est] <- slopes[[nm]]
    mirt(dat, syntax, itemtype=itemtype, pars=sv, TOL=NaN, quadpts=11, verbose=FALSE)
}

# category proportions of the simulated data against the trace lines computed with the products
expect_trace <- function(mod, theta, products, N = 20000){
    Theta <- matrix(theta, N, length(theta), byrow=TRUE)
    set.seed(1)
    dat <- simdata(model=mod, Theta=Theta)
    full <- matrix(c(theta, products), 1)
    for(i in seq_len(ncol(dat))){
        P <- as.vector(probtrace(extract.item(mod, i), full))
        obs <- as.vector(table(factor(dat[,i], levels=seq_along(P) - 1 + mod@Data$mins[i]))) / N
        expect_lt(max(abs(obs - P)), .02)
    }
}

syntax <- 'F1 = 1-4
           F2 = 3-6
           (F1*F2) = 1-6'
slopes <- c(a1=.8, a2=.6, a3=1.2)
set.seed(1)
binary <- matrix(rbinom(3000, 1, .5), 500, 6)
poly <- matrix(sample(0:3, 3000, TRUE), 500, 6)
colnames(binary) <- colnames(poly) <- paste0('Item_', 1:6)

test_that('product terms are used for each itemtype', {
    for(itemtype in c('2PL', '3PL'))
        expect_trace(fixed_model(binary, syntax, itemtype, slopes), c(1.2, -1), -1.2)
    for(itemtype in c('graded', 'gpcm', 'nominal', 'sequential'))
        expect_trace(fixed_model(poly, syntax, itemtype, slopes), c(1.2, -1), -1.2)
})

test_that('quadratic and several product terms', {
    mod <- fixed_model(binary, 'F = 1-6
                                (F*F) = 1-3
                                (F*F*F) = 2-4', '2PL', c(a1=1, a2=.7, a3=-.4))
    expect_trace(mod, -1.3, c(1.3^2, -1.3^3))
})

test_that('count items with product terms', {
    dat <- matrix(rpois(3000, 1), 500, 6, dimnames=list(NULL, colnames(binary)))
    mod <- fixed_model(dat, syntax, 'poisson', c(a1=.4, a2=.3, a3=.5))
    set.seed(1)
    sim <- simdata(model=mod, Theta=matrix(c(1, -1), 20000, 2, byrow=TRUE))
    cfs <- coef(mod, simplify=TRUE)$items
    expect_equal(unname(colMeans(sim)), unname(exp(cfs[,'a1'] - cfs[,'a2'] - cfs[,'a3'] + cfs[,'d'])),
                 tolerance=.03)
})

test_that('Theta input', {
    mod <- fixed_model(binary, syntax, '2PL', slopes)
    Theta <- matrix(rnorm(200), 100)
    sim <- function(Theta){
        set.seed(2)
        simdata(model=mod, Theta=Theta, equal.K=FALSE)
    }
    expect_equal(sim(Theta), sim(cbind(Theta, Theta[,1] * Theta[,2])))
    expect_error(sim(Theta[,1]), 'Theta must have 2 column')
    expect_equal(dim(simdata(model=mod, N=50, which.items=2:3)), c(50, 2))
})

test_that('parameters are recovered from the simulated data', {
    mod <- fixed_model(binary, 'F = 1-6
                                (F*F) = 1-3', '2PL', c(a1=1, a2=.7))
    set.seed(4)
    dat <- simdata(model=mod, N=5000)
    mod2 <- mirt(dat, 'F = 1-6
                       (F*F) = 1-3', verbose=FALSE)
    expect_true(extract.mirt(mod2, 'converged'))
    expect_equal(coef(mod2, simplify=TRUE)$items[,1:3], coef(mod, simplify=TRUE)$items[,1:3],
                 tolerance=.15)
})
