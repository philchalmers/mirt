# the M2 column of M2() was renamed X2; the old name is a deprecated alias
test_that('the M2 column of M2() still works under its old name', {
    env <- mirt:::mirt_M2_env
    on.exit(env$warned <- TRUE)
    mod <- mirt(expand.table(LSAT7), 1, verbose=FALSE)
    out <- M2(mod)
    expect_s3_class(out, 'mirt_M2')
    expect_s3_class(out, 'mirt_df')
    expect_equal(names(out)[1:3], c('X2', 'df', 'p'))

    env$warned <- FALSE
    expect_warning(old <- out$M2, "renamed to 'X2'")
    expect_equal(old, out$X2)
    expect_no_warning(old <- out$M2)   # once per session
    expect_equal(old, out$X2)
    expect_equal(out[['M2']], out$X2)
    expect_equal(out['M2'], out['X2'])
    expect_equal(out[ ,'M2'], out$X2)
    expect_equal(out[ ,c('M2', 'df')], out[ ,c('X2', 'df')])
    expect_equal(out['M2*', 'M2'], out$X2)

    # no alias, and no warning, for anything else
    env$warned <- FALSE
    expect_no_warning({
        expect_null(out$other)
        expect_equal(out[[1]], out$X2)
        expect_equal(dim(out[1, ]), dim(out))
        expect_equal(round(out, 2)$X2, round(out$X2, 2))
        expect_equal(as.data.frame(rbind(out, out))$X2, rep(out$X2, 2))
        expect_output(print(out), 'X2')
        plain <- data.frame(M2=1, X2=2)
        expect_equal(mirt:::as.mirt_M2(plain)$M2, 1)
    })
})
