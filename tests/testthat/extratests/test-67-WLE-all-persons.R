set.seed(1)
J <- 8
dat <- simdata(matrix(rlnorm(J, .3, .2)), matrix(c(1.5, 0, -1.5), J, 3, byrow = TRUE), 400,
               itemtype = 'graded')
dat[cbind(1:200, rep(1:J, 25))] <- NA
dat[201, ] <- 0
dat[202, ] <- 3
mod <- mirt(dat, 1, itemtype = c('graded', rep('gpcm', 3), rep('nominal', 2), 'graded', 'graded'),
            verbose = FALSE, technical = list(warn = FALSE))

test_that('WLE scores match the person-by-person estimates', {
    # iterlim is an argument for nlm(), which is only used for one person at a time
    old <- fscores(mod, method = 'WLE', full.scores.SE = TRUE, iterlim = 200, verbose = FALSE)
    new <- fscores(mod, method = 'WLE', full.scores.SE = TRUE, verbose = FALSE)
    expect_equal(new[, 'F1'], old[, 'F1'], tolerance = 1e-5)
    expect_equal(new[, 'SE_F1'], old[, 'SE_F1'], tolerance = 1e-3)
    acov <- fscores(mod, method = 'WLE', return.acov = TRUE, verbose = FALSE)
    expect_equal(sqrt(unlist(acov)), unname(new[, 'SE_F1']), tolerance = 1e-6, ignore_attr = TRUE)
    single <- fscores(mod, method = 'WLE', response.pattern = dat[1, ], verbose = FALSE)
    expect_equal(single[1, 'F1'], new[1, 'F1'], tolerance = 1e-5)
})

test_that('WLE scores use the correct missing responses with multiple groups', {
    group <- rep(c('a', 'b'), 200)
    mg <- multipleGroup(dat, 1, group, itemtype = 'graded', verbose = FALSE,
                        invariance = c('slopes', 'intercepts', 'free_means', 'free_var'),
                        technical = list(warn = FALSE))
    # WLE scores do not use the latent distribution, so one group with the same item
    # parameters gives the same scores
    values <- mod2values(mg)
    sv <- mirt(dat, 1, itemtype = 'graded', pars = 'values')
    sv$value <- values$value[values$group == 'a']
    sg <- mirt(dat, 1, itemtype = 'graded', pars = sv, TOL = NaN, verbose = FALSE)
    expect_equal(as.numeric(fscores(mg, method = 'WLE', verbose = FALSE)),
                 as.numeric(fscores(sg, method = 'WLE', verbose = FALSE)), tolerance = 1e-6)
})
