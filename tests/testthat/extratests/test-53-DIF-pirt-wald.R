test_that('DIF() uses Wald tests for pirt() models', {
    set.seed(1234)
    J <- 9
    a <- matrix(0, J, 4)
    a[, 1] <- seq(1, 1.8, length.out=J)
    for(k in 1:3) a[(k-1)*3 + 1:3, k+1] <- .8
    d <- matrix(seq(-1, 1, length.out=J))
    d2 <- d
    d2[8] <- d2[8] + 1    # DIF in Item_8
    dat <- rbind(simdata(a, d, 1000, itemtype='2PL'),
                 simdata(a, d2, 1000, itemtype='2PL'))
    group <- rep(c('G1', 'G2'), each=1000)
    inv <- c(colnames(dat)[1:5], 'free_means', 'free_var')
    mod <- bfactor(dat, rep(1:3, each=3), group=group, invariance=inv,
                   quadpts=15, TOL=1e-3, verbose=FALSE,
                   technical=list(warn=FALSE))
    pmod <- pirt(mod, invariance=inv)

    # Wald tests by default, and identical to a hand-computed Wald statistic
    expect_message(out <- DIF(pmod, c('a1', 'd'), items2test=6:9, verbose=TRUE), 'Wald')
    expect_true(all(c('W', 'df', 'p') %in% colnames(out)))
    expect_false('X2' %in% colnames(out))
    expect_equal(out, DIF(pmod, c('a1', 'd'), items2test=6:9, Wald=TRUE))
    sv <- mod2values(pmod)
    pick <- sv$item == 'Item_8' & sv$parname %in% c('a1', 'd')
    vals <- matrix(sv$value[pick], 2)
    V <- vcov(pmod)
    loc <- match(paste0(sv$parname, '.', sv$parnum)[pick], colnames(V))
    expect_false(anyNA(loc))
    L <- cbind(diag(2), -diag(2))
    delta <- vals[, 1] - vals[, 2]
    W <- drop(t(delta) %*% solve(L %*% V[loc, loc] %*% t(L)) %*% delta)
    expect_equal(as.numeric(out['Item_8', 'W']), W, tolerance=1e-3)
    expect_lt(out['Item_8', 'p'], 1e-4)
    expect_equal(rownames(out)[which.min(out$p)], 'Item_8')

    # plotdif flags the DIF item (and only that item) from its Wald test
    pdf(NULL)
    plotted <- NULL
    trace_fn <- function(...) plotted <<- list(...)$which.items
    with_mocked_bindings(
        expect_silent(DIF(pmod, 'd', items2test=6:9, plotdif=TRUE, verbose=FALSE)),
        plot=trace_fn, print=function(x, ...) invisible(x), .package='mirt')
    dev.off()
    expect_equal(plotted, 8)

    # pairwise input reaches the same tests
    pw <- DIF(pmod, 'd', items2test=8, pairwise=TRUE)
    expect_equal(pw$W, DIF(pmod, 'd', items2test=8)$W)

    # likelihood-based tests are refused
    expect_error(DIF(pmod, 'd', items2test=8, Wald=FALSE), 'not appropriate for pirt')
    expect_error(DIF(pmod, 'd', items2test=8, scheme='drop'), 'scheme')
    expect_error(DIF(pmod, 'd', items2test=8, scheme='add_sequential'), 'scheme')

    # ordinary models still default to likelihood ratio tests
    umod <- multipleGroup(dat, 1, group=group, invariance=inv, verbose=FALSE)
    expect_true('X2' %in% colnames(DIF(umod, 'd', items2test=8)))
})
