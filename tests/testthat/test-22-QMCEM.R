test_that('QMCEM matches grid EM across dimensions, SE methods, and multiple groups', {
    # 1. Unidimensional 2PL: slopes must match grid EM (no sqrt(2) inflation)
    dat1 <- expand.table(LSAT7)
    m1_em <- mirt(dat1, 1, itemtype = '2PL', method = 'EM', quadpts = 61,
                  SE = TRUE, SE.type = 'Oakes', TOL = 1e-6, verbose = FALSE)
    m1_qmc <- mirt(dat1, 1, itemtype = '2PL', method = 'QMCEM', quadpts = 5000,
                   SE = TRUE, SE.type = 'Oakes', TOL = 1e-6, verbose = FALSE)
    expect_equal(logLik(m1_qmc), logLik(m1_em), tolerance = 1e-2)
    expect_equal(coef(m1_qmc, simplify = TRUE)$items,
                 coef(m1_em, simplify = TRUE)$items, tolerance = 5e-3)
    expect_equal(sqrt(diag(vcov(m1_qmc))),
                 sqrt(diag(vcov(m1_em))), tolerance = 1e-2)

    # 2. Correlated 3-factor confirmatory 2PL + Oakes & Richardson SEs + randomized QMC
    set.seed(20261128)
    J <- 12L; N <- 1200L; D <- 3L
    a3 <- matrix(0, J, D)
    for(m in seq_len(D)) a3[(4L * (m - 1L) + 1L):(4L * m), m] <- seq(1.1, 1.7, length.out = 4L)
    d3 <- matrix(seq(-1.0, 1.0, length.out = J))
    sig3 <- matrix(c(1.0, 0.5, 0.35,
                     0.5, 1.0, 0.45,
                     0.35, 0.45, 1.0), D, D, byrow = TRUE)
    dat3 <- as.data.frame(simdata(a3, d3, N, itemtype = '2PL', sigma = sig3))
    spec3 <- mirt.model('F1 = 1-4\nF2 = 5-8\nF3 = 9-12\nCOV = F1*F2*F3', quiet = TRUE)

    m3_em <- mirt(dat3, spec3, itemtype = '2PL', method = 'EM', quadpts = 15,
                  SE = TRUE, SE.type = 'Oakes', TOL = 1e-5, verbose = FALSE)
    m3_qmc <- mirt(dat3, spec3, itemtype = '2PL', method = 'QMCEM', quadpts = 5000,
                   SE = TRUE, SE.type = 'Oakes', TOL = 1e-5, verbose = FALSE)
    m3_qmc_rich <- mirt(dat3, spec3, itemtype = '2PL', method = 'QMCEM', quadpts = 5000,
                        SE = TRUE, SE.type = 'Richardson', TOL = 1e-5, verbose = FALSE)

    expect_true(extract.mirt(m3_qmc, 'converged'))
    expect_true(extract.mirt(m3_qmc, 'secondordertest'))
    expect_equal(as.numeric(logLik(m3_qmc)), as.numeric(logLik(m3_em)), tolerance = 0.5)
    expect_equal(coef(m3_qmc, simplify = TRUE)$items,
                 coef(m3_em, simplify = TRUE)$items, tolerance = 2e-2)
    expect_equal(coef(m3_qmc, simplify = TRUE)$cov,
                 coef(m3_em, simplify = TRUE)$cov, tolerance = 1e-2)
    se_em <- sqrt(diag(vcov(m3_em)))
    se_qmc_oakes <- sqrt(diag(vcov(m3_qmc)))
    se_qmc_rich <- sqrt(diag(vcov(m3_qmc_rich)))
    expect_equal(se_qmc_oakes, se_em, tolerance = 2e-2)
    expect_equal(se_qmc_oakes, se_qmc_rich, tolerance = 1e-2)

    # Randomized QMC sequences converge without cycle-to-cycle drift
    set.seed(42)
    m3_scram <- mirt(dat3, spec3, itemtype = '2PL', method = 'QMCEM', quadpts = 5000,
                     TOL = 1e-4, verbose = FALSE, technical = list(QMC.type = 'scramble'))
    expect_true(extract.mirt(m3_scram, 'converged'))
    expect_equal(coef(m3_scram, simplify = TRUE)$cov,
                 coef(m3_em, simplify = TRUE)$cov, tolerance = 1.5e-2)

    # 3. Multiple-group scalar invariance with non-zero focal mean & non-unit focal covariance
    #    (verifies Theta_meanSigma_shift scales before shifting mean)
    set.seed(99)
    a2 <- cbind(c(1.2, 1.5, 1.1, 1.4, 0, 0, 0, 0),
                c(0, 0, 0, 0, 1.3, 1.1, 1.6, 1.2))
    d2 <- matrix(seq(-0.8, 0.8, length.out = 8L))
    mu_focal <- c(-0.5, 0.6)
    sig_focal <- matrix(c(1.6, 0.6, 0.6, 0.7), 2, 2)
    g1 <- simdata(a2, d2, 800, itemtype = '2PL')
    g2 <- simdata(a2, d2, 800, itemtype = '2PL', mu = mu_focal, sigma = sig_focal)
    mg_dat <- as.data.frame(rbind(g1, g2))
    grp <- rep(c('ref', 'focal'), each = 800)
    spec2 <- mirt.model('F1 = 1-4\nF2 = 5-8\nCOV = F1*F2', quiet = TRUE)

    mg_em <- multipleGroup(mg_dat, spec2, group = grp, itemtype = '2PL',
                           invariance = c(colnames(mg_dat), 'free_means', 'free_var'),
                           method = 'EM', quadpts = 25, TOL = 1e-5, verbose = FALSE)
    mg_qmc <- multipleGroup(mg_dat, spec2, group = grp, itemtype = '2PL',
                            invariance = c(colnames(mg_dat), 'free_means', 'free_var'),
                            method = 'QMCEM', quadpts = 5000, TOL = 1e-5, verbose = FALSE)
    cf_mg_em <- coef(mg_em, simplify = TRUE)$focal
    cf_mg_qmc <- coef(mg_qmc, simplify = TRUE)$focal
    expect_equal(cf_mg_qmc$means, cf_mg_em$means, tolerance = 1e-2)
    expect_equal(cf_mg_qmc$cov, cf_mg_em$cov, tolerance = 2e-2)
})
