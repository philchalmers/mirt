# draw_parameters() with ordered intercepts and a number of groups other than two
set.seed(1)
J <- 5
dat <- simdata(matrix(rep(1.3, J)), matrix(c(1.5, 0, -1.5), J, 3, byrow = TRUE), 900,
               itemtype = 'graded')

expect_valid_draws <- function(mod){
    values <- mod2values(mod)
    draws <- draw_parameters(mod, draws = 20)
    expect_equal(dim(draws), c(20, nrow(values)))
    expect_true(all(is.finite(draws[ ,values$est])))
    expect_true(all(apply(draws[ ,values$est], 2, sd) > 0))
    for(item in unique(paste(values$group, values$item))){
        pick <- paste(values$group, values$item) == item & grepl('^d[0-9]', values$parname)
        if(any(pick)) expect_true(all(apply(draws[ ,pick], 1, diff) < 0))
    }
}

test_that('draw_parameters() works with one group', {
    expect_valid_draws(mirt(dat, 1, SE = TRUE, verbose = FALSE))
})

test_that('draw_parameters() works with three groups', {
    expect_valid_draws(multipleGroup(dat, 1, rep(c('g1', 'g2', 'g3'), 300), SE = TRUE,
                                     verbose = FALSE))
})
