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
    suppressMessages(m_wt  <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                  survey.weights = k, SE = TRUE, SE.type = 'Oakes', TOL = 1e-6, verbose = FALSE))
    expect_false(isTRUE(all.equal(extract.mirt(m_wt, 'parvec'), extract.mirt(m_unw, 'parvec'))))
    expect_equal(extract.mirt(m_wt, 'parvec'), extract.mirt(m_rep, 'parvec'), tolerance = 1e-4)
    expect_equal(as.numeric(logLik(m_wt)), as.numeric(logLik(m_rep)), tolerance = 1e-4)
    expect_equal(sqrt(diag(vcov(m_wt))), sqrt(diag(vcov(m_rep))), tolerance = 1e-4)

    # Numerical (Richardson) SEs also match replicated dataset
    m_rep_rich <- mirt(dat_rep, 1, covdata = cov_rep, formula = ~ x + z,
                       SE = TRUE, SE.type = 'Richardson', TOL = 1e-6, verbose = FALSE)
    suppressMessages(m_wt_rich  <- mirt(dat, 1, covdata = covdata, formula = ~ x + z,
                       survey.weights = k, SE = TRUE, SE.type = 'Richardson', TOL = 1e-6, verbose = FALSE))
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
    suppressMessages(m_rasch_wt  <- mirt(dat, 1, itemtype = 'Rasch', covdata = covdata, formula = ~ x + z,
                        survey.weights = k, SE = TRUE, TOL = 1e-6, verbose = FALSE))
    expect_equal(extract.mirt(m_rasch_wt, 'parvec'), extract.mirt(m_rasch_rep, 'parvec'), tolerance = 1e-4)
    expect_equal(sqrt(diag(vcov(m_rasch_wt))), sqrt(diag(vcov(m_rasch_rep))), tolerance = 1e-4)

    # 4. Multidimensional (2-factor) latent regression with EM and QMCEM
    set.seed(2)
    N2 <- 150L
    x2 <- x[seq_len(N2)]
    z2 <- z[seq_len(N2)]
    k2 <- k[seq_len(N2)]
    cov2 <- covdata[seq_len(N2), , drop = FALSE]
    idx2 <- rep(seq_len(N2), times = k2)
    cov2_rep <- cov2[idx2, , drop = FALSE]
    th2 <- cbind(0.6 * x2 + rnorm(N2, sd = 0.8),
                 -0.4 * z2 + 0.3 * x2 + rnorm(N2, sd = 0.8))
    a2 <- cbind(c(1, 1, 1, 1, 0, 0, 0, 0),
                c(0, 0, 0, 0, 1, 1, 1, 1))
    d2 <- matrix(seq(-0.7, 0.7, length.out = 8L))
    dat2 <- simdata(a2, d2, N2, itemtype = '2PL', Theta = th2)
    dat2_rep <- dat2[idx2, , drop = FALSE]
    spec2 <- mirt.model('F1 = 1-4\nF2 = 5-8\nCOV = F1*F1, F2*F2, F1*F2', quiet = TRUE)

    m2_rep <- mirt(dat2_rep, spec2, itemtype = 'Rasch', covdata = cov2_rep, formula = ~ x + z,
                   quadpts = 15, TOL = 1e-5, verbose = FALSE)
    suppressMessages(m2_wt  <- mirt(dat2, spec2, itemtype = 'Rasch', covdata = cov2, formula = ~ x + z,
                   survey.weights = k2, quadpts = 15, TOL = 1e-5, verbose = FALSE))
    expect_equal(extract.mirt(m2_wt, 'parvec'), extract.mirt(m2_rep, 'parvec'), tolerance = 5e-4)
    expect_equal(as.numeric(logLik(m2_wt)), as.numeric(logLik(m2_rep)), tolerance = 5e-4)

    spec2_qmc <- mirt.model('F1 = 1-4\nF2 = 5-8', quiet = TRUE)
    m2_qmc_rep <- mirt(dat2_rep, spec2_qmc, itemtype = '2PL', covdata = cov2_rep, formula = ~ x + z,
                       method = 'QMCEM', quadpts = 1000, TOL = 1e-4, verbose = FALSE,
                       technical = list(warn = FALSE))
    suppressMessages(m2_qmc_wt  <- mirt(dat2, spec2_qmc, itemtype = '2PL', covdata = cov2, formula = ~ x + z,
                       survey.weights = k2, method = 'QMCEM', quadpts = 1000, TOL = 1e-4,
                       verbose = FALSE, technical = list(warn = FALSE)))
    expect_equal(extract.mirt(m2_qmc_wt, 'parvec'), extract.mirt(m2_qmc_rep, 'parvec'), tolerance = 1e-3)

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

    # fit stats with survey weights
    dat <- expand.table(LSAT7)
    set.seed(1)
    w <- runif(nrow(dat), .5, 2)
    suppressMessages(mod <- mirt(dat, 1, survey.weights = w, verbose = FALSE))
    expect_message(itemfit(mod), 'survey.weights')
    expect_message(M2(mod), 'survey.weights')
    expect_message(residuals(mod, verbose = FALSE), 'survey.weights')
    expect_warning(suppressMessages(itemfit(mod, 'X2*', boot = 2)), 'survey.weights')
    mod1 <- mirt(dat, 1, survey.weights = rep(1, nrow(dat)), verbose = FALSE)
    expect_no_warning(itemfit(mod1))
})
