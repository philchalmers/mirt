test_that('plot_cors handles symmetric and J x K matrices', {
    set.seed(1)
    X <- matrix(rnorm(500), 100, 5)
    out <- plot_cors(X)                     # raw data -> correlations
    expect_s3_class(out, "trellis")
    expect_equal(dim(out$panel.args.common$z), NULL)
    expect_equal(length(out$panel.args.common$z), 25L)

    L <- matrix(runif(30, -.2, .9), 10, 3,
                dimnames = list(paste0('Item', 1:10), paste0('F', 1:3)))
    out <- plot_cors(L, symmetric = FALSE)  # loadings plotted as given
    expect_equal(length(out$panel.args.common$z), 30L)
    expect_equal(out$panel.args.common$z, as.vector(L))
    expect_equal(out$y.limits, c(10.5, .5))

    out <- plot_cors(L, symmetric = FALSE, select = 1:4,
                     pval = matrix(.001, 10, 3), stars = TRUE)
    expect_equal(length(out$panel.args.common$z), 12L)
    expect_error(plot_cors(L, symmetric = FALSE, pval = matrix(.01, 3, 3)))
})

test_that('empirical_plot type = "cor" accepts classed loadings matrices', {
    set.seed(1)
    L <- matrix(runif(30, -.2, .9), 10, 3)
    class(L) <- 'loadings'              # as returned by GPArotation / summary()$rotF
    out <- empirical_plot(L, type = 'cor', symmetric = FALSE)
    expect_equal(length(out$panel.args.common$z), 30L)
    out <- empirical_plot(L, which.items = 1:2, type = 'cor', symmetric = FALSE)
    expect_equal(length(out$panel.args.common$z), 20L)
    X <- matrix(rnorm(400), 100, 4)
    out <- empirical_plot(X, type = 'cordiff', group = rep(c('a', 'b'), 50))
    expect_equal(length(out$panel.args.common$z), 16L)
})
