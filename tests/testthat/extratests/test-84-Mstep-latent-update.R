# Bounded latent means and (co)variances are updated separately from the items in the M-step.
# optimizer = 'nlminb' updates all parameters jointly, and must reach the same solution
expect_same_fit <- function(fit, tolerance = 1e-3){
    new <- fit()
    joint <- fit(optimizer = 'nlminb')
    expect_true(extract.mirt(new, 'converged') && extract.mirt(joint, 'converged'))
    expect_equal(logLik(new), logLik(joint), tolerance = 1e-7)
    expect_equal(mod2values(new)$value, mod2values(joint)$value, tolerance = tolerance)
    invisible(new)
}

set.seed(1)
J <- 8
N <- 1200
group <- rep(c('g1', 'g2', 'g3'), each = N/3)
theta <- cbind(rnorm(N, rep(c(0, .5, -.3), each = N/3), rep(c(1, 1.3, .8), each = N/3)))
a <- matrix(seq(.8, 1.6, length.out = J))
d <- seq(-1, 1, length.out = J)
dich <- simdata(a, matrix(d), itemtype = '2PL', Theta = theta)
poly <- simdata(a, cbind(d + 1, d - 1), itemtype = 'graded', Theta = theta)
items <- colnames(dich)
free <- c('free_means', 'free_var')

theta2 <- cbind(theta + rnorm(N, sd = .7), theta + rnorm(N, sd = .7))
a2 <- cbind(rep(c(1.2, 0), each = J/2), rep(c(0, 1.2), each = J/2))
dich2 <- simdata(a2, matrix(d), itemtype = '2PL', Theta = theta2)

test_that('closed-form latent updates match the joint M-step', {
    mod <- expect_same_fit(function(...)
        multipleGroup(dich, 1, group, invariance = c(items, free), TOL = 1e-5, verbose = FALSE, ...))
    cfs <- coef(mod, simplify = TRUE)
    expect_equal(unname(c(cfs$g1$means, cfs$g1$cov)), c(0, 1))
    expect_true(cfs$g2$means > 0 && cfs$g3$means < 0 && cfs$g2$cov > cfs$g3$cov)
    expect_same_fit(function(...)
        multipleGroup(poly, 1, group, invariance = c(items[1:3], free), TOL = 1e-5,
                      verbose = FALSE, ...))
    expect_same_fit(function(...)
        multipleGroup(dich, 1, group, invariance = c(items, 'free_var'), TOL = 1e-5,
                      verbose = FALSE, ...))
    expect_same_fit(function(...) mirt(dich, 1, 'Rasch', TOL = 1e-5, verbose = FALSE, ...))
})

test_that('latent updates without a closed form match the joint M-step', {
    # equal latent variances in the second and third groups
    sv <- multipleGroup(dich, 1, group, invariance = c(items, free), pars = 'values')
    parnum <- sv$parnum[sv$parname == 'COV_11' & sv$group != 'g1']
    mod <- expect_same_fit(function(...)
        multipleGroup(dich, 1, group, invariance = c(items, free), constrain = list(parnum),
                      TOL = 1e-5, verbose = FALSE, ...))
    value <- mod2values(mod)$value[parnum]
    expect_equal(value[1], value[2])
    expect_false(isTRUE(all.equal(value[1], 1)))

    # fixed variances with a free covariance in the first group, all free in the others
    model <- 'F1 = 1-4
              F2 = 5-8
              COV = F1*F2'
    expect_same_fit(function(...)
        multipleGroup(dich2, model, group, invariance = c(items, free), quadpts = 15, TOL = 1e-5,
                      verbose = FALSE, ...))
})

test_that('latent gradient matches numerical derivatives', {
    gp <- multipleGroup(dich2, 'F1 = 1-4
                                F2 = 5-8
                                COV = F1*F2', group, TOL = NaN, quadpts = 9, verbose = FALSE)
    gp <- extract.mirt(extract.group(gp, 1), 'pars')[[J + 1]]
    gp@parnum <- 1:5
    stats <- list(list(n = 100, m = c(.2, -.1), S = matrix(c(1.2, .4, .4, .9), 2)))
    fn <- function(p) mirt:::latent_LL(p, pick = rep(TRUE, 5), longpars = p, gps = list(gp),
                                       stats = stats, constrain = list(), nconstrain = NULL)
    p <- c(.1, .1, 1.1, .3, 1)
    grad <- mirt:::latent_grad(p, pick = rep(TRUE, 5), longpars = p, gps = list(gp),
                               stats = stats, constrain = list(), nconstrain = NULL)
    expect_equal(grad, numerical_deriv(p, fn), tolerance = 1e-5)
})
