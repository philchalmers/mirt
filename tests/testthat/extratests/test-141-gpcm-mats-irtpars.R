library(mirt)

# b values from the trait values where the adjacent category curves cross
crossings <- function(mod, item, Theta = function(theta) matrix(theta)){
    x <- extract.item(mod, item)
    logratio <- function(theta, k){
        P <- probtrace(x, Theta(theta))
        log(P[, k + 1L] / P[, k])
    }
    sapply(seq_len(x@ncat - 1L), function(k) uniroot(logratio, c(-20, 20), k=k, tol=1e-10)$root)
}

test_that('coef(IRTpars = TRUE) uses the scores in gpcm_mats', {
    fit <- function(scores, ...)
        mirt(Science, 1, 'gpcm', item_args=list(gpcm_mats=replicate(4, scores, simplify=FALSE)),
             verbose=FALSE, ...)
    bs <- paste0('b', 1:3)

    # repeating the default scores changes nothing
    default <- mirt(Science, 1, 'gpcm', SE=TRUE, verbose=FALSE)
    repeated <- fit(matrix(0:3), SE=TRUE)
    expect_equal(coef(repeated, IRTpars=TRUE, printSE=TRUE)[1:4],
                 coef(default, IRTpars=TRUE, printSE=TRUE)[1:4], tolerance=1e-3)
    expect_equal(unname(coef(default, IRTpars=TRUE)[[1]]['par', bs]), crossings(default, 1), tolerance=1e-6)

    # doubling the scores halves the slopes, and leaves the locations and their SEs alone
    double <- fit(matrix(c(0, 2, 4, 6)), SE=TRUE)
    cfs <- coef(double, IRTpars=TRUE, printSE=TRUE)[[1]]
    cfs0 <- coef(default, IRTpars=TRUE, printSE=TRUE)[[1]]
    expect_equal(cfs[, bs], cfs0[, bs], tolerance=1e-2)
    expect_equal(cfs[, 'a'], cfs0[, 'a'] / 2, tolerance=1e-2)

    uneven <- fit(matrix(c(0, 1, 3, 4)))
    expect_equal(unname(coef(uneven, IRTpars=TRUE, simplify=TRUE)$items[2, bs]), crossings(uneven, 2),
                 tolerance=1e-6)

    # categories with the same score never cross
    tied <- fit(matrix(c(0, 1, 1, 2)), SE=TRUE)
    org <- coef(tied, printSE=TRUE)[[1]]['par', ]
    irt <- coef(tied, IRTpars=TRUE, printSE=TRUE)[[1]]
    expect_equal(colnames(irt), c('a', bs))
    expect_true(all(is.na(irt[, 'b2'])))
    expect_equal(unname(irt['par', c('b1', 'b3')]),
                 unname(c(-org['d1'], org['d2'] - org['d3']) / org['a1']))
    expect_true(all(irt['SE', c('a', 'b1', 'b3')] > 0))
})

test_that('coef(IRTpars = TRUE) uses gpcm_mats in models with simple structure', {
    set.seed(1)
    a <- cbind(c(1, 1.2, 1.4, 0, 0, 0), c(0, 0, 0, 1, 1.2, 1.4))
    d <- matrix(c(0, .5, -.3), 6, 3, byrow=TRUE)
    dat <- simdata(a, d, 500, itemtype='gpcm')
    mats <- replicate(6, cbind(c(0, 1, 3), c(0, 2, 3)), simplify=FALSE)
    sv <- mirt(dat, 'F1 = 1-3
                     F2 = 4-6', 'gpcm', item_args=list(gpcm_mats=mats), pars='values')
    mod <- mirt(dat, 'F1 = 1-3
                      F2 = 4-6', 'gpcm', item_args=list(gpcm_mats=mats), pars=sv, TOL=NaN, verbose=FALSE)
    items <- coef(mod, IRTpars=TRUE, simplify=TRUE)$items
    expect_equal(colnames(items), c('a1', 'a2', 'b1', 'b2'))
    expect_equal(unname(items[1, 3:4]), crossings(mod, 1, function(theta) cbind(theta, 0)), tolerance=1e-6)
    expect_equal(unname(items[6, 3:4]), crossings(mod, 6, function(theta) cbind(0, theta)), tolerance=1e-6)
})
