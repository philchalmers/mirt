test_that('MHRM standard errors do not depend strongly on the seed', {
    set.seed(2)
    a <- matrix(0, 8, 2)
    a[1:4, 1] <- a[5:8, 2] <- 1.4
    dat <- simdata(a, seq(-1, 1, length.out = 8), 1000, itemtype = '2PL',
                   sigma = matrix(c(1, .4, .4, 1), 2))
    model <- mirt.model('F1 = 1-4
                         F2 = 5-8
                         COV = F1*F2')
    se <- function(mod) sqrt(diag(vcov(mod)))
    oakes <- se(mirt(dat, model, SE = TRUE, quadpts = 21, verbose = FALSE))
    for(seed in 1:3){
        mod <- mirt(dat, model, method = 'MHRM', SE = TRUE, verbose = FALSE, draws = 10,
                    technical = list(set.seed = seed))
        ratio <- se(mod) / oakes
        expect_true(all(ratio > .85 & ratio < 1.15))
    }
})

test_that('information from blocks of persons', {
    # person-level gradients with covariance S, in 4 blocks of 50 persons, and independent draws
    set.seed(1)
    S <- matrix(c(1, .5, .5, 2), 2)
    batches <- lapply(1:20, function(b){
        ret <- list(n = 50, H = 0, G = 0)
        for(i in 1:50){
            G <- 2 + sqrt(50) * matrix(rnorm(8), 4) %*% chol(S)
            ret$H <- ret$H + 1000 * diag(2) - crossprod(G)
            ret$G <- ret$G + G
        }
        ret
    })
    info <- 1000 * diag(2) - 200 * S
    expect_equal(mirt:::MHRM_information(batches), info, tolerance = .05)
    err <- mirt:::MHRM_SE_error(batches)
    expect_true(err > 0 && err < .05)
    expect_gt(mirt:::MHRM_SE_error(batches[1:5]), err)
    singular <- lapply(1:5, function(b) list(n = 50, H = matrix(0, 2, 2), G = matrix(0, 4, 2)))
    expect_identical(mirt:::MHRM_SE_error(singular), Inf)
})
