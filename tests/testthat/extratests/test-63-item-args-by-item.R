test_that('item_args indexed by item name', {
    vals <- function(...) mirt(..., pars='values')
    mat <- matrix(c(0, 1, 1, 2), 4, 1)
    ia <- list(Comfort=list(guess=.1), Work=list(gpcm_mat=mat), Benefit=list(monopoly.k=2))
    type <- c('2PL', 'gpcm', 'graded', 'monopoly')
    dat <- Science
    dat$Comfort <- as.integer(dat$Comfort > 3)
    sv <- vals(dat, 1, type, item_args=ia)
    expect_equal(sv$value[sv$item == 'Comfort' & sv$parname == 'g'], .1)
    expect_equal(sv$value[sv$item == 'Work' & grepl('^ak', sv$parname)], as.vector(mat))
    expect_equal(sum(sv$item == 'Benefit' & grepl('alpha', sv$parname)), 2)

    # same model as the form for all items
    all_items <- list(guess=c(.1, 0, 0, 0), monopoly.k=c(1, 1, 1, 2),
                      gpcm_mats=list(NULL, mat, NULL, NULL))
    expect_equal(sv, vals(dat, 1, type, item_args=all_items))
    names(ia$Work) <- 'gpcm_mats'
    expect_equal(sv, vals(dat, 1, type, item_args=ia))

    sv <- vals(expand.table(LSAT7), 1, item_args=list(Item.2=list(guess=.1), Item.4=list(guess=.2, upper=.9)))
    expect_equal(sv$value[sv$parname == 'g'], c(0, .1, 0, .2, 0))
    expect_equal(sv$value[sv$parname == 'u'], c(1, 1, 1, .9, 1))

    expect_error(vals(dat, 1, type, item_args=list(Work=list(gpcm_mat=mat, gpcm_mats=mat))), 'Only one')
    expect_error(vals(dat, 1, type, item_args=list(Work=list(gpcm_mat=1:4))), 'must be a matrix')
    expect_error(vals(dat, 1, type, item_args=list(Comfort=list(gues=.1))), 'Comfort.*gues')
})

test_that('settings by item are kept when the model is refitted', {
    dat <- expand.table(LSAT7)
    group <- rep(c('A', 'B'), length.out=nrow(dat))
    mod <- multipleGroup(dat, 1, group, item_args=list(Item.2=list(guess=.1)), verbose=FALSE,
                         invariance=c('slopes', 'intercepts', 'free_means', 'free_var'))
    refit <- DIF(mod, 'd', items2test=1, scheme='drop', return_models=TRUE, verbose=FALSE)[[1]]
    for(g in coef(refit, simplify=TRUE)) expect_equal(unname(g$items[, 'g']), c(0, .1, 0, 0, 0))
})
