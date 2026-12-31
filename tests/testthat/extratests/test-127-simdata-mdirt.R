# simdata(model = ) for models from mdirt()

J <- 6
N <- 40000

# probability of each category in each latent class, using the parameters in coef(). Theta has one
# row per class, and the Q-matrix is the default
class_trace <- function(mod, item, Theta){
    cfs <- coef(mod, simplify=TRUE)$items
    a <- cfs[item, , drop=FALSE]
    a <- matrix(a[!is.na(a)], ncol=ncol(Theta), byrow=TRUE)
    num <- cbind(1, exp(Theta %*% t(a)))
    num / rowSums(num)
}

# proportion of each category, and the joint proportions of a pair of items
expect_marginal <- function(dat, mod, Theta, probs, mins = 0, tol = .015){
    P <- lapply(1:ncol(dat), function(i) class_trace(mod, i, Theta))
    f <- function(i) factor(dat[,i], levels=seq_len(ncol(P[[i]])) - 1 + mins)
    for(i in 1:ncol(dat))
        expect_lt(max(abs(as.vector(table(f(i))) / nrow(dat) - as.vector(probs %*% P[[i]]))), tol)
    joint <- crossprod(P[[1]] * probs, P[[2]])
    expect_lt(max(abs(unclass(table(f(1), f(2))) / nrow(dat) - joint)), tol)
}

set.seed(1)
class <- sample(1:2, 1000, TRUE, c(.3, .7))
p <- rbind(seq(.2, .5, length.out=J), seq(.9, .6, length.out=J))
binary <- sapply(1:J, function(j) rbinom(1000, 1, p[class, j]))
colnames(binary) <- paste0('Item_', 1:J)
mod <- mdirt(binary, 2, verbose=FALSE)

test_that('latent class models', {
    probs <- summary(mod)$Class.Probability$prob
    set.seed(2)
    dat <- simdata(model=mod, N=N)
    expect_equal(colnames(dat), colnames(binary))
    expect_marginal(dat, mod, diag(2), probs)
    expect_equal(dim(simdata(model=mod)), dim(binary))
    expect_equal(dim(simdata(model=mod, N=50, which.items=2:3)), c(50, 2))

    # parameters are recovered
    mod2 <- mdirt(dat[1:5000,], 2, pars=mod2values(mod), verbose=FALSE)
    expect_true(extract.mirt(mod2, 'converged'))
    expect_equal(class_trace(mod2, 1, diag(2)), class_trace(mod, 1, diag(2)), tolerance=.1)
})

test_that('Theta input and errors', {
    set.seed(3)
    dat <- simdata(model=mod, Theta=matrix(c(0, 1), N, 2, byrow=TRUE))
    expect_marginal(dat, mod, diag(2), c(0, 1))
    expect_error(simdata(model=mod, Theta=matrix(0, 5, 3)), 'Theta must have 2 column')
    expect_error(simdata(model=mod, N=50, mu=1), 'mu and sigma do not apply')
    mg <- mdirt(binary, 2, group=rep(c('a', 'b'), 500), pars='values', verbose=FALSE)
    mg <- mdirt(binary, 2, group=rep(c('a', 'b'), 500), pars=mg, TOL=NaN, verbose=FALSE)
    expect_error(simdata(model=mg), 'multiple-group')
})

test_that('polytomous items and minimum categories', {
    mod <- mdirt(Science, 2, verbose=FALSE)
    set.seed(4)
    dat <- simdata(model=mod, N=N)
    expect_marginal(dat, mod, diag(2), summary(mod)$Class.Probability$prob, mins=1)
})

test_that('attribute profiles, with a structural model', {
    theta <- cbind(1, thetaComb(0:1, 2))
    theta <- cbind(theta, theta[,2] * theta[,3])
    colnames(theta) <- c('Intercept', 'A1', 'A2', 'A1A2')
    model <- mirt.model('Intercept = 1-6
                         A1 = 1-2
                         A2 = 3-4
                         A1A2 = 5-6')
    for(structure in list(NULL, ~ A1 + A2)){
        mod <- mdirt(binary, model, customTheta=theta, structure=structure, TOL=NaN, verbose=FALSE)
        sv <- mod2values(mod)
        sv$value[sv$parname == 'c1'] <- .7
        mod <- mdirt(binary, model, customTheta=theta, structure=structure, pars=sv, TOL=NaN,
                     verbose=FALSE)
        set.seed(5)
        expect_marginal(simdata(model=mod, N=N), mod, theta, summary(mod)$Class.Probability$prob)
    }
})

test_that('covariates', {
    set.seed(6)
    n <- 2000
    covdata <- data.frame(x=rnorm(n))
    class <- 1 + rbinom(n, 1, plogis(1.5 * covdata$x))
    dat <- sapply(1:J, function(j) rbinom(n, 1, p[class, j]))
    colnames(dat) <- colnames(binary)
    mod <- mdirt(dat, 2, covdata=covdata, formula = ~ x, verbose=FALSE)

    # people keep their own covariates, so the regression is recovered from the simulated data
    sim <- simdata(model=mod)
    mod2 <- mdirt(sim, 2, covdata=covdata, formula = ~ x, pars=mod2values(mod), verbose=FALSE)
    slope <- function(mod) mod@ParObjects$lrPars@beta['x', 1]
    expect_gt(abs(slope(mod)), 1)
    expect_equal(slope(mod2), slope(mod), tolerance=.2)

    # other sample sizes follow the average class probabilities
    expect_marginal(simdata(model=mod, N=N), mod, diag(2), summary(mod)$Class.Probability$prob)
})
