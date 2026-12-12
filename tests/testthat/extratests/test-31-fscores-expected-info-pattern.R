test_that('expected.info is used with response.pattern inputs', {
    m <- mirt(Science, 1, verbose = FALSE)
    rp <- as.matrix(Science[1:3, ])
    full <- fscores(m, method = 'ML', expected.info = TRUE, full.scores.SE = TRUE)[1:3, ]
    pat <- fscores(m, method = 'ML', expected.info = TRUE, response.pattern = rp)
    expect_equal(unname(pat[, c('F1', 'SE_F1')]), unname(full), tolerance = 1e-6)
    obs <- fscores(m, method = 'ML', response.pattern = rp)
    expect_false(isTRUE(all.equal(pat[, 'SE_F1'], obs[, 'SE_F1'])))

    # pattern with missing responses (separate scoring path)
    rp[1, 2] <- NA
    pat <- fscores(m, method = 'ML', expected.info = TRUE, response.pattern = rp)
    obs <- fscores(m, method = 'ML', response.pattern = rp)
    expect_equal(pat[, 'F1'], obs[, 'F1'], tolerance = 1e-6)
    expect_false(isTRUE(all.equal(pat[1, 'SE_F1'], obs[1, 'SE_F1'])))
})
