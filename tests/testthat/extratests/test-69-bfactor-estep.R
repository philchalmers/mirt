test_that('bfactor() E-step matches the same computations on the full grid', {
    set.seed(1)
    J <- 6
    specific <- rep(1:2, each = 3)
    theta <- seq(-3, 3, length.out = 7)
    Q <- length(theta)
    pr <- dnorm(theta) / sum(dnorm(theta))
    a <- rlnorm(J, .2, .2)
    d <- rnorm(J)
    trace <- function(tG, tS){
        P <- sapply(1:J, function(i) plogis(a[i] * tG + (specific[i] == 1) * tS[[1]] +
                                                (specific[i] == 2) * tS[[2]] + d[i]))
        cbind(1 - P, P)[, as.vector(rbind(1:J, 1:J + J))]
    }
    x <- matrix(rbinom(50 * J, 1, .5), 50)
    x[sample(length(x), 40)] <- NA
    tabdata <- matrix(0L, 50, 2 * J)
    tabdata[, seq(1, 2 * J, by = 2)] <- as.integer(!is.na(x) & x == 0)
    tabdata[, seq(2, 2 * J, by = 2)] <- as.integer(!is.na(x) & x == 1)
    freq <- runif(50, .5, 3)
    wmiss <- rep(1, 50)

    # general and specific factor grid
    grid2 <- expand.grid(G = theta, S = theta)
    sitems <- cbind(rep(specific == 1, each = 2), rep(specific == 2, each = 2)) + 0L
    storage.mode(sitems) <- 'integer'
    bf <- function(omp_threads = 1L)
        mirt:::Estep.bfactor(NULL, tabdata = tabdata, freq = freq, prior = cbind(pr, pr),
                             Priorbetween = pr, wmiss = wmiss, sitems = sitems,
                             omp_threads = omp_threads,
                             itemtrace = trace(grid2$G, list(grid2$S, grid2$S)))
    res <- bf()

    # three-dimensional grid
    grid3 <- expand.grid(G = theta, S1 = theta, S2 = theta)
    prior3 <- as.vector(outer(outer(pr, pr), pr))
    itemtrace3 <- trace(grid3$G, list(grid3$S1, grid3$S2))
    logL <- tabdata %*% t(log(itemtrace3))
    joint <- exp(logL) * rep(prior3, each = 50)
    expect_equal(as.vector(res$expected), rowSums(joint), tolerance = 1e-10)
    post <- freq * joint / rowSums(joint)
    r1 <- sapply(1:(2 * J), function(k){
        w <- array(colSums(post * tabdata[, k]), c(Q, Q, Q))
        as.vector(apply(w, c(1, 1 + specific[ceiling(k / 2)]), sum))
    })
    expect_equal(res$r1, r1, tolerance = 1e-10, ignore_attr = TRUE)
    w <- array(colSums(post), c(Q, Q, Q))
    expect_equal(as.vector(res$r2), apply(w, 1, sum), tolerance = 1e-10)
    expect_equal(res$r3, cbind(apply(w, 2, sum), apply(w, 3, sum)), tolerance = 1e-10,
                 ignore_attr = TRUE)

    # several threads
    expect_equal(bf(2L), res, tolerance = 1e-10)
    bf(1L)
})
