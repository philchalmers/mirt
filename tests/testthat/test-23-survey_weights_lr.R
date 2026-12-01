test_that('survey.weights works with latent regression models (#291)', {
    # 1. Unit weights reproduce unweighted estimates, logLik, and vcov identically;
    #    non-uniform weights change estimates and logLik
    set.seed(1)
    N <- 250L
    x <- rnorm(N)
    z <- rbinom(N, 1L, 0.5)
    th <- matrix(0.6 * x - 0.4 * z + rnorm(N))
    dat <- simdata(matrix(c(1.2, 0.9, 1.5, 1.1, 0.8, 1.3)),
                   matrix(c(-0.5, 0.2, 0.8, -0.2, 0.0, 0.4)),
                   N, itemtype = '2PL', Theta = th)
    covdata <- data.frame(x = x, z = z)
    k <- ifelse(x > 0, 3L, 1L)

    m_unw <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                  SE = TRUE, TOL = 1e-6, verbose = FALSE)
    m_one <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                  survey.weights = rep(1, N), SE = TRUE, TOL = 1e-6, verbose = FALSE)
    expect_equal(extract.mirt(m_one, 'parvec'), extract.mirt(m_unw, 'parvec'), tolerance = 1e-10)
    expect_equal(as.numeric(logLik(m_one)), as.numeric(logLik(m_unw)), tolerance = 1e-10)
    expect_equal(vcov(m_one), vcov(m_unw), tolerance = 1e-10)

    # 2. Frequency-replication equivalence: integer weights k must match expanded rows
    idx_rep <- rep(seq_len(N), times = k)
    dat_rep <- dat[idx_rep, , drop = FALSE]
    cov_rep <- covdata[idx_rep, , drop = FALSE]

    m_rep <- mirt(dat_rep, 1, covdata = cov_rep, formula = ~ x + z,
                  SE = TRUE, SE.type = 'Oakes', TOL = 1e-6, verbose = FALSE)
    m_wt  <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                  survey.weights = k, SE = TRUE, SE.type = 'Oakes', TOL = 1e-6, verbose = FALSE)
    expect_false(isTRUE(all.equal(extract.mirt(m_wt, 'parvec'), extract.mirt(m_unw, 'parvec'))))
    expect_equal(extract.mirt(m_wt, 'parvec'), extract.mirt(m_rep, 'parvec'), tolerance = 1e-4)
    expect_equal(as.numeric(logLik(m_wt)), as.numeric(logLik(m_rep)), tolerance = 1e-4)
    expect_equal(sqrt(diag(vcov(m_wt))), sqrt(diag(vcov(m_rep))), tolerance = 1e-4)

    # Numerical (Richardson) SEs also match replicated dataset
    m_rep_rich <- mirt(dat_rep, 1, covdata = cov_rep, formula = ~ x + z,
                       SE = TRUE, SE.type = 'Richardson', TOL = 1e-6, verbose = FALSE)
    m_wt_rich  <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                       survey.weights = k, SE = TRUE, SE.type = 'Richardson', TOL = 1e-6, verbose = FALSE)
    expect_equal(sqrt(diag(vcov(m_wt_rich))), sqrt(diag(vcov(m_rep_rich))), tolerance = 1e-4)

    # Sample-size-normalized weights preserve point estimates and scale logLik & vcov
    scale_f <- N / sum(k)
    w_norm <- k * scale_f
    m_wt_norm <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                      survey.weights = w_norm, SE = TRUE, TOL = 1e-6, verbose = FALSE)
    expect_equal(extract.mirt(m_wt_norm, 'parvec'), extract.mirt(m_rep, 'parvec'), tolerance = 1e-4)
    expect_equal(as.numeric(logLik(m_wt_norm)), as.numeric(logLik(m_rep)) * scale_f, tolerance = 1e-4)
    expect_equal(sqrt(diag(vcov(m_wt_norm))), sqrt(diag(vcov(m_rep) / scale_f)), tolerance = 1e-4)

    # 3. Rasch latent regression (freely estimated residual variance COV_11)
    m_rasch_rep <- mirt(dat_rep, 1, itemtype = 'Rasch', covdata = cov_rep, formula = ~ x + z,
                        SE = TRUE, TOL = 1e-6, verbose = FALSE)
    m_rasch_wt  <- mirt(dat, 1, itemtype = 'Rasch', covdata = covdata, formula = ~ x + z,
                        survey.weights = k, SE = TRUE, TOL = 1e-6, verbose = FALSE)
    expect_equal(extract.mirt(m_rasch_wt, 'parvec'), extract.mirt(m_rasch_rep, 'parvec'), tolerance = 1e-4)
    expect_equal(sqrt(diag(vcov(m_rasch_wt))), sqrt(diag(vcov(m_rasch_rep))), tolerance = 1e-4)

    # 4. Multidimensional (2-factor) latent regression with EM and QMCEM
    set.seed(2)
    th2 <- cbind(0.6 * x + rnorm(N, sd = 0.8),
                 -0.4 * z + 0.3 * x + rnorm(N, sd = 0.8))
    a2 <- cbind(c(1.3, 1.1, 1.5, 0, 0, 0),
                c(0, 0, 0, 1.2, 1.4, 1.0))
    d2 <- matrix(c(-0.4, 0.2, 0.6, -0.3, 0.1, 0.5))
    dat2 <- simdata(a2, d2, N, itemtype = '2PL', Theta = th2)
    dat2_rep <- dat2[idx_rep, , drop = FALSE]
    spec2 <- mirt.model('F1 = 1-3\nF2 = 4-6\nCOV = F1*F2', quiet = TRUE)

    m2_rep <- mirt(dat2_rep, spec2, covdata = cov_rep, formula = ~ x + z,
                   quadpts = 21, TOL = 1e-5, verbose = FALSE,
                   technical = list(NCYCLES = 2000))
    m2_wt  <- mirt(dat2, spec2, covdata = covdata, formula = ~ x + z,
                   survey.weights = k, quadpts = 21, TOL = 1e-5, verbose = FALSE,
                   technical = list(NCYCLES = 2000))
    expect_equal(extract.mirt(m2_wt, 'parvec'), extract.mirt(m2_rep, 'parvec'), tolerance = 2e-3)
    expect_equal(as.numeric(logLik(m2_wt)), as.numeric(logLik(m2_rep)), tolerance = 1e-3)

    m2_qmc_rep <- mirt(dat2_rep, spec2, covdata = cov_rep, formula = ~ x + z,
                       method = 'QMCEM', quadpts = 1000, TOL = 1e-4, verbose = FALSE)
    m2_qmc_wt  <- mirt(dat2, spec2, covdata = covdata, formula = ~ x + z,
                       survey.weights = k, method = 'QMCEM', quadpts = 1000, TOL = 1e-4, verbose = FALSE)
    expect_equal(extract.mirt(m2_qmc_wt, 'parvec'), extract.mirt(m2_qmc_rep, 'parvec'), tolerance = 2e-3)

    # 5. NA scrubbing alignment (NA in covdata and all-NA response rows)
    dat_na <- rbind(dat[1:2, ], dat)
    cov_na <- rbind(covdata[1:2, ], covdata)
    k_na   <- c(99, 99, k)
    cov_na$x[1] <- NA
    dat_na[2, ] <- NA
    suppressWarnings(suppressMessages(
        m_na <- mirt(dat_na, 1, covdata = cov_na, formula = ~ x + z,
                     survey.weights = k_na, TOL = 1e-6, verbose = FALSE)
    ))
    expect_equal(extract.mirt(m_na, 'parvec'), extract.mirt(m_wt, 'parvec'), tolerance = 1e-5)
})
