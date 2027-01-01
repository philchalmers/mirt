direct_slopes <- function(...){
    sv <- mirt(..., itemtype='nominal', pars='values')
    for(item in setdiff(unique(sv$item), 'GROUP')){
        pick <- which(sv$item == item)
        a <- pick[grepl('^a[0-9]', sv$parname[pick]) & sv$est[pick]][1L]
        ak <- pick[grepl('^ak', sv$parname[pick])]
        sv$value[a] <- 1
        sv$est[a] <- FALSE
        sv$est[ak[length(ak)]] <- TRUE
    }
    sv
}

test_that('large ak estimates in nominal models give a warning', {
    dat <- as.matrix(SAT12[, 16:30])
    dat[dat == 8] <- NA
    expect_warning(mod <- mirt(dat, 1, 'nominal', verbose=FALSE), 'large ak estimates')
    expect_no_warning(mirt(dat, 1, 'nominal', verbose=FALSE, technical=list(warn=FALSE)))

    # the suggested model has the same number of parameters and a better solution
    expect_no_warning(mod2 <- mirt(dat, 1, 'nominal', pars=direct_slopes(dat, 1), verbose=FALSE))
    expect_equal(extract.mirt(mod, 'nest'), extract.mirt(mod2, 'nest'))
    expect_gt(logLik(mod2), logLik(mod) + 5)
    expect_equal(logLik(mod2), -8487.12, tolerance=1e-5)
})

test_that('the message names rarely used categories when the last ak is estimated', {
    dat <- as.matrix(SAT12[, 1:15])
    dat[dat == 8] <- NA
    # one respondent selected the last category of Item.11
    msgs <- character()
    withCallingHandlers(mirt(dat, 1, 'nominal', pars=direct_slopes(dat, 1), verbose=FALSE),
                        warning = function(w){
                            msgs <<- c(msgs, conditionMessage(w))
                            invokeRestart('muffleWarning')
                        })
    expect_true(any(grepl('Item.11.*very few responses', msgs)))
    expect_false(any(grepl('similar slopes', msgs)))
})

test_that('no warning for stable or fixed scoring coefficients', {
    expect_no_warning(mirt(Science, 1, 'nominal', verbose=FALSE))
    expect_no_warning(mirt(Science, 1, 'gpcm', verbose=FALSE))
})
