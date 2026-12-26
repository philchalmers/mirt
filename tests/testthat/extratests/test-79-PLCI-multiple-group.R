# refit with the parameter fixed at each limit: the log-likelihood must drop by qchisq(.95, 1)/2
expect_limits <- function(mod, parnum, group, n = NULL){
    res <- PLCI.mirt(mod, parnum, verbose = FALSE)
    expect_equal(nrow(res), if(is.null(n)) length(parnum) else n)
    values <- mod2values(mod)
    constrain <- extract.mirt(mod, 'constrain')
    for(i in seq_len(nrow(res))){
        expect_equal(as.character(res$group[i]), as.character(values$group[res$parnum[i]]))
        same <- vapply(constrain, function(x) res$parnum[i] %in% x, logical(1))
        fixed <- c(res$parnum[i], unlist(constrain[same]))
        for(limit in c(res$lower_2.5[i], res$upper_97.5[i])){
            sv <- values
            sv$est[fixed] <- FALSE
            sv$value[fixed] <- limit
            sv$const <- 'none' # constraints are passed below
            refit <- multipleGroup(extract.mirt(mod, 'data'), 1, group, pars = sv,
                                   constrain = constrain[!same], verbose = FALSE)
            expect_equal(logLik(mod) - logLik(refit), qchisq(.95, 1) / 2, tolerance = .005)
        }
    }
}

set.seed(1)
J <- 5
a <- matrix(rep(1.2, J))
d <- cbind(seq(0, 2, length.out = J), seq(-2, 0, length.out = J))
group <- rep(c('g1', 'g2'), 400)
dat <- simdata(a, d, 800, itemtype = 'graded')

test_that('PLCI.mirt() works with multiple groups', {
    mod <- multipleGroup(dat, 1, group, verbose = FALSE,
                         invariance = c(colnames(dat)[1:3], 'free_means', 'free_var'))
    values <- mod2values(mod)
    latent <- values$parnum[values$item == 'GROUP' & values$est]
    item5 <- values$parnum[values$item == 'Item_5' & values$parname == 'd2']
    item1 <- values$parnum[values$item == 'Item_1' & values$parname == 'd1']
    expect_limits(mod, c(latent, item5), group)
    # equal across the groups, so listed once
    expect_limits(mod, item1, group, n = 1)
})

test_that('PLCI.mirt() gives an error for unsupported models', {
    mod <- mdirt(dat, 2, verbose = FALSE, technical = list(NCYCLES = 2000))
    expect_error(PLCI.mirt(mod, 1), 'are supported')
})
