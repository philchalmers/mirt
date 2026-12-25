# Trace lines computed with several OpenMP threads must equal the serial ones. Threads are only
# used when (number of items) x (rows of Theta) is at least 10000, and the calls are repeated
# since allocating R objects within the threads only crashes some of the time
thread_test <- function(itemtype, K, nfact = 1L, J = 10L, reps = 20L){
    set.seed(1)
    dat <- matrix(sample(0:(K - 1L), 300 * J, TRUE), 300, J,
                  dimnames = list(NULL, paste0('Item.', 1:J)))
    args <- list(data = dat, model = nfact, itemtype = itemtype, TOL = NaN, verbose = FALSE)
    if(itemtype %in% c('2PLNRM')) args$key <- rep(1L, J)
    mod <- do.call(mirt, args)
    pars <- mod@ParObjects$pars
    Theta <- matrix(rnorm(2000 * nfact), 2000, nfact)
    trace <- function(threads)
        mirt:::computeItemtrace(pars, Theta, mod@Model$itemloc, CUSTOM.IND = mod@Internals$CUSTOM.IND,
                                omp_threads = threads)
    serial <- trace(1L)
    ok <- all(vapply(seq_len(reps), function(i) identical(trace(4L), serial), TRUE))
    expect_true(ok, info = itemtype)
}

test_that('threaded trace lines match the serial ones', {
    thread_test('2PL', 2L)
    thread_test('graded', 5L)
    thread_test('graded', 5L, nfact = 3L)
    thread_test('gpcm', 5L)
    thread_test('nominal', 5L)
    thread_test('gpcmIRT', 5L)
    thread_test('ggum', 5L)
    thread_test('monopoly', 5L)
    thread_test('2PLNRM', 5L)
    thread_test('ideal', 2L)
})

test_that('models can be estimated with several threads', {
    set.seed(1)
    J <- 9
    a <- matrix(0, J, 3)
    a[cbind(1:J, rep(1:3, each = 3))] <- 1.5
    d <- matrix(c(2, .7, -.7, -2), J, 4, byrow = TRUE)
    dat <- simdata(a, d, 500, itemtype = 'graded')
    fit <- function() mirt(dat, 3, verbose = FALSE, quadpts = 15,
                           technical = list(NCYCLES = 5, warn = FALSE, message = FALSE))
    serial <- fit()
    mirtCluster(spec = NULL, omp_threads = 4)
    on.exit(mirtCluster(spec = NULL, omp_threads = 1))
    threaded <- fit()
    expect_equal(logLik(threaded), logLik(serial), tolerance = 1e-8)
    expect_equal(coef(threaded, simplify = TRUE), coef(serial, simplify = TRUE), tolerance = 1e-5)
})
