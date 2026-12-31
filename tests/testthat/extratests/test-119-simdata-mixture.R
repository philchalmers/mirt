# simdata(model = ) for mixture models

# mixture model evaluated at fixed parameter values, with a list of values for each class
fixed_mixture <- function(dat, model, values, itemtype = '2PL', ...){
    fit <- function(...) multipleGroup(dat, model, itemtype=itemtype, verbose=FALSE,
                                       dentype=paste0('mixture-', length(values)), ...)
    sv <- fit(pars='values', ...)
    classes <- unique(sv$group)
    for(g in seq_along(values))
        for(nm in names(values[[g]])){
            pick <- sv$group == classes[g] & sv$parname == nm
            sv$value[pick] <- values[[g]][[nm]]
        }
    fit(pars=sv, TOL=NaN, ...)
}

J <- 6
N <- 40000
set.seed(1)
binary <- matrix(rbinom(500*J, 1, .5), 500, J, dimnames=list(NULL, paste0('Item_', 1:J)))
d <- seq(-1.5, 1.5, length.out=J)
values <- list(list(a1=1, d=d, PI=0), list(a1=1.5, d=-d, PI=log(3)))
mod <- fixed_mixture(binary, 1, values)
pis <- c(.25, .75)

# P(correct) for each item in one class, given theta
trace <- function(g, theta, vals = values)
    plogis(outer(theta, rep(vals[[g]]$a1, J)) + rep(vals[[g]]$d, each=length(theta)))

test_that('responses follow the mixture distribution', {
    expect_equal(extract.mirt(mod, 'pis'), pis, tolerance=1e-6)
    set.seed(2)
    dat <- simdata(model=mod, N=N)
    expect_equal(dim(dat), c(N, J))
    expect_equal(colnames(dat), colnames(binary))

    # expected proportions correct, for the items and for pairs of items
    theta <- seq(-6, 6, length.out=201)
    w <- dnorm(theta) / sum(dnorm(theta))
    joint <- Reduce(`+`, lapply(1:2, function(g) pis[g] * crossprod(trace(g, theta) * w, trace(g, theta))))
    means <- Reduce(`+`, lapply(1:2, function(g) pis[g] * colSums(trace(g, theta) * w)))
    expect_lt(max(abs(colMeans(dat) - means)), .015)
    obs <- crossprod(dat) / N
    expect_lt(max(abs(obs - joint)[lower.tri(joint)]), .015)
})

test_that('N, which.items, and Theta inputs', {
    expect_equal(dim(simdata(model=mod)), dim(binary))
    expect_equal(dim(simdata(model=mod, N=30, which.items=c(2, 4))), c(30, 2))
    set.seed(3)
    dat <- simdata(model=mod, Theta=matrix(.5, N))
    expected <- pis[1] * trace(1, .5) + pis[2] * trace(2, .5)
    expect_lt(max(abs(colMeans(dat) - as.vector(expected))), .015)
    expect_error(simdata(model=mod, Theta=matrix(0, 10, 2)), 'Theta must have 1 column')

    # mu replaces the mean in every class
    dat <- simdata(model=mod, N=100, mu=20, equal.K=FALSE)
    expect_true(all(dat == 1))
})

test_that('latent densities that differ between the classes', {
    # the first two items are equal in both classes to identify the model
    vals <- list(list(a1=1, d=d, PI=0), list(a1=1, d=c(d[1:2], -d[3:J]), PI=log(3)))
    vals[[2]]$MEAN_1 <- 1
    vals[[2]]$COV_11 <- .5
    mod <- fixed_mixture(binary, 1, vals, invariance=c('Item_1', 'Item_2', 'free_means', 'free_var'))
    # with Theta, the class probabilities depend on the densities at this value
    post <- pis * dnorm(1.5, c(0, 1), sqrt(c(1, .5)))
    post <- post / sum(post)
    set.seed(4)
    dat <- simdata(model=mod, Theta=matrix(1.5, N))
    expected <- post[1] * trace(1, 1.5, vals) + post[2] * trace(2, 1.5, vals)
    expect_lt(max(abs(colMeans(dat) - as.vector(expected))), .015)
    # drawing Theta first gives the same distribution as drawing the class first
    class <- sample(1:2, N, TRUE, pis)
    Theta <- matrix(rnorm(N, c(0, 1)[class], sqrt(c(1, .5))[class]))
    expect_lt(max(abs(colMeans(simdata(model=mod, Theta=Theta)) -
                          colMeans(simdata(model=mod, N=N)))), .02)
})

test_that('two factors, polytomous items, and product terms', {
    set.seed(5)
    poly <- matrix(sample(1:3, 500*J, TRUE), 500, J, dimnames=dimnames(binary))
    model <- mirt.model('F1 = 1-3
                         F2 = 4-6
                         (F1*F2) = 1,4')
    vals <- list(list(d1=1, d2=-1, PI=0), list(d1=2, d2=.5, PI=0))
    mod <- fixed_mixture(poly, model, vals, itemtype='graded', quadpts=11)
    dat <- simdata(model=mod, Theta=matrix(c(1, -1), N, 2, byrow=TRUE))
    for(i in 1:J){
        P <- rowMeans(sapply(1:2, function(g)
            probtrace(extract.item(mod, i, group=g), matrix(c(1, -1, -1), 1))))
        expect_lt(max(abs(as.vector(table(factor(dat[,i], 1:3))) / N - P)), .015)
    }
})

test_that('parameters are recovered from the simulated data', {
    set.seed(6)
    dat <- simdata(model=mod, N=3000)
    sv <- mod2values(mod) # start at the generating values, which also fixes the class labels
    mod2 <- multipleGroup(dat, 1, dentype='mixture-2', pars=sv, verbose=FALSE)
    expect_true(extract.mirt(mod2, 'converged'))
    expect_equal(extract.mirt(mod2, 'pis'), pis, tolerance=.15)
    cfs <- coef(mod2, simplify=TRUE)
    expect_gt(cor(cfs[[1]]$items[,'d'], d), .95)
    expect_gt(cor(cfs[[2]]$items[,'d'], -d), .95)
})

test_that('count items', {
    set.seed(7)
    dat <- matrix(rpois(500*J, 1), 500, J, dimnames=dimnames(binary))
    mod <- fixed_mixture(dat, 1, list(list(a1=.5, d=0, PI=0), list(a1=.5, d=1, PI=0)),
                         itemtype='poisson')
    sim <- simdata(model=mod, Theta=matrix(0, N))
    expect_equal(unname(colMeans(sim)), rep((1 + exp(1)) / 2, J), tolerance=.03)
})

test_that('models with an itemdesign', {
    sim <- function(mod, ...){
        set.seed(9)
        simdata(model=mod, ...)
    }
    # effects for each item give the same model as the usual intercepts
    itemdesign <- data.frame(item = factor(1:J))
    mod <- mirt(binary, 1, '2PL', verbose=FALSE)
    mod2 <- mirt(binary, 1, '2PL', itemdesign=itemdesign, item.formula = ~ 0 + item, verbose=FALSE)
    expect_equal(logLik(mod), logLik(mod2), tolerance=1e-4)
    expect_gt(mean(sim(mod, N=2000) == sim(mod2, N=2000)), .99)

    # only some of the items have a design, with more than one factor and a product term
    model <- mirt.model('F1 = 1-3
                         F2 = 4-6
                         (F1*F2) = 1,4')
    itemdesign <- data.frame(x = c(-1, 1, .5, 2), row.names=colnames(binary)[1:4])
    mod <- mirt(binary, model, '2PL', itemdesign=itemdesign, item.formula = ~ 0 + x,
                quadpts=11, verbose=FALSE)
    dat <- sim(mod, Theta=matrix(c(1, -1, -1), N, 3, byrow=TRUE))
    for(i in 1:J){
        item <- extract.item(mod, i)
        design <- if(item@nfixedeffects > 0) item@fixed.design else NULL
        P <- mirt:::ProbTrace(item, matrix(c(design, 1, -1, -1), 1))
        expect_lt(max(abs(as.vector(table(factor(dat[,i], 0:1))) / N - P)), .015)
    }

    # mixture model
    mod <- multipleGroup(binary, 1, dentype='mixture-2', verbose=FALSE, TOL=NaN,
                         itemdesign=data.frame(item = factor(1:J)), item.formula = ~ 0 + item)
    dat <- sim(mod, Theta=matrix(1, N))
    P <- rowMeans(sapply(1:2, function(g) sapply(1:J, function(i){
        item <- extract.item(mod, i, group=g)
        mirt:::ProbTrace(item, matrix(c(item@fixed.design, 1), 1))[1, 2]
    })))
    expect_lt(max(abs(colMeans(dat) - P)), .015)
})
