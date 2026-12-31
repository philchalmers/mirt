test_that('WLE scores are computed for models with product terms', {
    set.seed(1)
    Theta <- matrix(rnorm(300))
    a <- cbind(1.3, rep(c(-.4, 0), c(3, 5)))
    dat <- simdata(a, matrix(seq(-1, 1, length.out = 8)), Theta = cbind(Theta, Theta^2),
                   itemtype = '2PL')
    model <- 'F = 1-8
              (F*F) = 1-3'
    mod <- mirt(dat, model, verbose = FALSE)
    wle <- fscores(mod, method = 'WLE')
    expect_true(all(is.finite(wle)))

    # maximum of the weighted log-likelihood in Warm (1989) over a grid, with numerical
    # derivatives of the probabilities with respect to the latent trait
    grid <- seq(-4, 4, by = .005)
    P <- function(theta) sapply(1:8, function(i)
        probtrace(extract.item(mod, i), cbind(theta, theta^2))[ ,2])
    p <- P(grid)
    dp <- (P(grid + 1e-5) - P(grid - 1e-5)) / 2e-5
    d2p <- (P(grid + 1e-3) - 2 * p + P(grid - 1e-3)) / 1e-6
    penalty <- cumsum(rowSums(dp * d2p / (p * (1 - p))) /
                          (2 * rowSums(dp^2 / (p * (1 - p))))) * .005
    for(i in c(1, 10, 25)){
        LL <- log(p) %*% dat[i, ] + log(1 - p) %*% (1 - dat[i, ])
        expect_equal(as.numeric(wle[i, 1]), grid[which.max(LL + penalty)], tolerance = .01)
    }
})
