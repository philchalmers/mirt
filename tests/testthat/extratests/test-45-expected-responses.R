test_that('expected.responses matches expected.test and personfit', {
    mod <- mirt(Science, 1, verbose = FALSE)
    Theta <- fscores(mod)
    E <- expected.responses(mod, Theta)
    expect_equal(dim(E), dim(Science))
    expect_equal(colnames(E), colnames(Science))
    expect_equal(unname(E), unname(expected.test(mod, Theta, individual = TRUE)))
    # standard error columns are ignored
    expect_equal(expected.responses(mod, fscores(mod, full.scores.SE = TRUE)), E)

    out <- expected.responses(mod, Theta, aberrant = TRUE, cutoff = 1)
    expect_equal(nrow(out), length(as.matrix(Science)))
    expect_false(is.unsorted(out$prob))
    ind <- cbind(out$person, match(out$item, colnames(Science)))
    expect_equal(out$observed, as.matrix(Science)[ind])
    expect_equal(out$expected, unname(E[ind]))
    resid <- personfit(mod, Theta = Theta, return.resids = TRUE)$resid
    expect_equal(out$observed - out$expected, resid[ind])

    # by hand for one response
    P <- probtrace(extract.item(mod, 1), Theta[1, , drop = FALSE])
    e <- sum(P * 1:4)
    y <- Science[1, 1]
    pick <- out$person == 1 & out$item == colnames(Science)[1]
    expect_equal(out$prob[pick], if(y < e) sum(P[1:4 <= y]) else sum(P[1:4 >= y]))
    expect_equal(out$std.resid[pick], (y - e) / sqrt(sum(P * (1:4 - e)^2)))

    sub <- expected.responses(mod, Theta, aberrant = TRUE, cutoff = .05)
    expect_true(nrow(sub) > 0 && all(sub$prob <= .05))
    expect_equal(sub, out[out$prob <= .05, ])

    expect_error(expected.responses(mod, Theta[1:2, , drop = FALSE], aberrant = TRUE),
                 'response.pattern')
    expect_error(expected.responses(mod, Theta[1:2, , drop = FALSE], matrix(9, 2, 4),
                                    aberrant = TRUE), 'not defined by the model')
    expect_error(expected.responses(mod, unname(cbind(Theta, Theta))), 'Theta must be')
})

test_that('expected.responses finds aberrant responses', {
    set.seed(1)
    a <- matrix(rlnorm(20, .2, .2))
    d <- matrix(seq(-2, 2, length.out = 20))
    dat <- simdata(a, d, 1000, itemtype = '2PL')
    dat[1, ] <- c(rep(1, 19), 0)      # misses only the easiest item
    dat[2, ] <- c(1, rep(0, 19))      # answers only the hardest item
    dat[3, ] <- NA
    dat[4, 5] <- NA
    mod <- suppressWarnings(mirt(dat, 1, verbose = FALSE))
    Theta <- fscores(mod)
    out <- expected.responses(mod, Theta, aberrant = TRUE)
    expect_equal(out$item[out$person == 1], 'Item_20')
    expect_equal(out$item[out$person == 2], 'Item_1')
    expect_lt(out$std.resid[out$person == 1], -2)
    expect_gt(out$std.resid[out$person == 2], 2)
    # for dichotomous items the probability is that of the observed response
    expect_equal(out$prob, ifelse(out$observed == 1, out$expected, 1 - out$expected))

    # missing data
    E <- expected.responses(mod, Theta)
    expect_true(all(is.na(E[3, ])))
    expect_false(anyNA(E[-3, ]))
    all_out <- expected.responses(mod, Theta, aberrant = TRUE, cutoff = 1)
    expect_equal(nrow(all_out), sum(!is.na(dat)))

    # infinite ML estimates
    rp <- rbind(rep(1, 20), rep(0, 20))
    ML <- fscores(mod, response.pattern = rp, method = 'ML')
    expect_true(all(is.infinite(ML[, 'F1'])))
    expect_equal(unname(expected.responses(mod, ML)), rp, tolerance = 1e-4)

    # new response patterns
    Theta2 <- fscores(mod, response.pattern = dat[1:2, ])
    out2 <- expected.responses(mod, Theta2, response.pattern = dat[1:2, ], aberrant = TRUE)
    expect_equal(out2, out[out$person %in% 1:2, ], tolerance = 1e-3, ignore_attr = TRUE)
})

test_that('expected.responses with other model classes', {
    # exploratory models do not depend on the rotation
    mod <- mirt(Science, 2, verbose = FALSE)
    E <- expected.responses(mod, fscores(mod))
    Theta <- fscores(mod, rotate = 'none')
    E0 <- expected.responses(mod, Theta, rotate = 'none')
    expect_equal(E, E0, tolerance = 1e-3)
    expect_equal(unname(E0), unname(expected.test(mod, Theta, individual = TRUE)))

    # multiple groups
    dat <- as.matrix(expand.table(LSAT7))
    dat[3, ] <- NA
    group <- rep(c('A', 'B'), 500)
    mg <- suppressWarnings(multipleGroup(dat, 1, group = group, verbose = FALSE))
    Theta <- fscores(mg)
    E <- expected.responses(mg, Theta)
    for(g in c('A', 'B')){
        pick <- group == g & !is.na(Theta[, 1])
        expect_equal(unname(E[pick, ]),
                     unname(expected.test(mg, Theta[pick, , drop = FALSE], group = g,
                                          individual = TRUE)))
        expect_equal(expected.responses(extract.group(mg, g), Theta[pick, , drop = FALSE]),
                     E[pick, ], ignore_attr = TRUE)
    }
    expect_true(all(is.na(E[3, ])))
    out <- expected.responses(mg, Theta, aberrant = TRUE, cutoff = 1)
    expect_equal(out$observed, unname(dat[cbind(out$person, match(out$item, colnames(dat)))]))
    expect_error(expected.responses(mg, Theta[1:5, , drop = FALSE]), 'extract.group')

    # latent product terms
    syntax <- mirt.model('F = 1-5
                          (F*F) = 1-3')
    mod <- suppressWarnings(mirt(expand.table(LSAT7), syntax, verbose = FALSE, TOL = .01))
    Theta <- fscores(mod)
    expect_equal(unname(expected.responses(mod, Theta)),
                 unname(expected.test(mod, cbind(Theta, Theta^2), individual = TRUE)))
    mg <- suppressWarnings(multipleGroup(expand.table(LSAT7), syntax, group = group,
                                         verbose = FALSE, TOL = .01))
    Theta <- fscores(mg)
    pick <- group == 'B'
    expect_equal(unname(expected.responses(mg, Theta)[pick, ]),
                 unname(expected.test(mg, cbind(Theta, Theta^2)[pick, ], group = 'B',
                                      individual = TRUE)))

    # latent classes: averages over the posterior recover the observed proportions
    dat <- expand.table(LSAT7)
    lca <- mdirt(dat, 2, verbose = FALSE)
    E <- expected.responses(lca, fscores(lca))
    expect_equal(colMeans(E), colMeans(dat), tolerance = 1e-3)

    expect_error(expected.responses(mod, list(Theta, Theta)), 'not a list')
})
