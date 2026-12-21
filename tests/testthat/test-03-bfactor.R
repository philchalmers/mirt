expect_class <- function(x, class) expect_true(inherits(x, class))

test_that('dich data', {
    key <- c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5)
    data <- key2binary(SAT12, key)
    specific <- c(2,3,2,3,3,2,1,2,1,1,1,3,1,3,1,2,1,1,3,3,1,1,3,1,3,3,1,3,2,3,1,2)
    mod1 <- bfactor(data, specific, verbose=FALSE, SE = TRUE, SE.type = 'crossprod')
    expect_class(mod1, 'SingleGroupClass')
    expect_equal(extract.mirt(mod1, 'df'), 4294967199)
    cfs <- do.call(c, coef(mod1))
    cfs <- as.numeric(na.omit(cfs[cfs != 0 & cfs != 1]))
    expect_equal(cfs, c(0.7849, 0.5151, 1.0546, 0.4341, 0.007059, 0.861, -1.0716, -1.3097, -0.8335, 1.4893, 1.066, 1.9130, 0.8155, 0.3083, 1.3227, 0.471, 0.1911, 0.7507, 1.1474, 0.8267, 1.4680, -0.1546, -0.5549, 0.2456, -1.1729, -1.4360, -0.9098, 0.5262, 0.2948, 0.7576, 0.5810, 0.1592, 1.0027, -0.5574, -0.7683, -0.3465, 0.967, 0.6681, 1.2667, 0.5152, 0.1001, 0.9303, 0.6283, 0.3893, 0.8672, 1.1356, 0.8023, 1.4690, 0.5761, 0.0208, 1.1314, -2.1251, -2.5130, -1.7372, 1.0434, 0.6611, 1.4258, 0.9257, 0.3136, 1.5377, 1.5560, 1.1831, 1.9289, 0.6729, 0.3994, 0.9465, 0.5174, 0.01108, 1.0238, -1.569, -1.8523, -1.2849, 0.4540, 0.05426, 0.8538, 1.1088, 0.2297, 1.9879, 2.5250, 1.8542, 3.1958, 1.0476, 0.7118, 1.3833, 0.8196, 0.2960, 1.343, -0.4049, -0.6462, -0.1636, 1.5916, 0.1729, 3.0102, 0.8172, -0.9868, 2.6212, 5.3860, 3.4263, 7.3457, 0.1209, -0.0932, 0.3349, 0.2751, -0.0621, 0.6124, -0.3507, -0.5323, -0.1691, 1.1000, 0.7551, 1.4450, 0.5779, 0.1179, 1.0378, 0.8843, 0.629, 1.1399, 1.0875, 0.6896, 1.4853, 1.036, 0.4304, 1.641, 1.3600, 1.0080, 1.712, 1.3331, 0.9100, 1.7562, 0.5337, 0.01453, 1.0528, 2.0110, 1.6287, 2.3932, 0.7360, 0.4781, 0.9939, 0.3858, 0.004095, 0.7676, -0.3906, -0.5962, -0.185, 1.5292, 0.7797, 2.279, 0.2698, -0.570, 1.1098, 4.1833, 3.3299, 5.0368, 1.7577, 1.3201, 2.1953, 0.1903, -0.3471, 0.7278, -0.8750, -1.1654, -0.5845, 0.8625, 0.5772, 1.1477, 0.03787, -0.3025, 0.3782, 0.2386, 0.03023, 0.4469, 1.5303, 0.9792, 2.0814, 0.4171, -0.1360, 0.9702, 2.6496, 2.1180, 3.1811, 0.5335, 0.0893, 0.9777, 0.6550, -0.1225, 1.4326, 2.6527, 2.1634, 3.1420, 1.6817, 0.8703, 2.4931, -0.0686, -0.7794, 0.6422, 3.6239, 2.7764, 4.4713, 0.6065, 0.3632, 0.8499, 0.4981, 0.0907, 0.9056, -0.8818, -1.1078, -0.6558, 1.2374, 0.8580, 1.6168, 0.2172, -0.1763, 0.6106, 1.2885, 1.0024, 1.5746, 0.7324, 0.473, 0.9916, 0.6473, 0.2191, 1.0755, -0.5999, -0.8255, -0.3742, 1.4872, 1.0970, 1.8773, 0.4915, 0.0539, 0.9291, -0.1727, -0.4280, 0.08265, 1.9095, 1.3111, 2.508, 0.4018, -0.1826, 0.9862, 2.8067, 2.2379, 3.376, 1.0557, 0.760, 1.3513, 0.1522, -0.2299, 0.5344, 0.1723, -0.04146, 0.3861, 1.2634, -0.0732, 2.6001, 2.1491, -1.3932, 5.6915, -1.2199, -2.499, 0.05894, 0.4331, 0.1939, 0.6722, -0.1689, -0.5199, 0.1821, -0.2521, -0.4382, -0.06586, 2.5990, 1.5569, 3.6410, -0.273, -0.9599, 0.4137, 3.0114, 2.0726, 3.9501, 0.1332, -0.1173, 0.3838, 0.02735, -0.3685, 0.4232, -1.6522, -1.8929, -1.4114),
                 tolerance = 1e-2)
    fs <- suppressWarnings(fscores(mod1, verbose = FALSE, full.scores=FALSE, method='MAP'))
    expect_class(fs, 'matrix')
    expect_equal(fs[1:6,'G'], c(-1.0103793, -0.7807428, -1.2088350, -1.4099888, -2.0074429, -1.2226505), tolerance = 1e-2)
    cof <- coef(mod1, verbose = FALSE)
    expect_class(cof, 'list')
    sum <- summary(mod1, verbose = FALSE)
    expect_class(sum, 'list')
    fs <- suppressWarnings(fscores(mod1, method = 'EAPsum', verbose = FALSE, full.scores=FALSE))
    expect_equal(fs[1:3,'G'], c(-3.153628, -2.974464, -2.787013), tolerance = 1e-4)
    expect_equal(fs[1:3,'S1'], c(-1.317960, -1.096223, -0.892490), tolerance = 1e-4)
    fit <- suppressWarnings(M2(mod1))
    expect_equal(fit$X2, 553.6781, tolerance = 1e-2)
    expect_equal(fit$df, 432, tolerance = 1e-2)
    pfit1 <- suppressWarnings(personfit(mod1))
    expect_class(pfit1, 'data.frame')
    ifit <- suppressWarnings(itemfit(mod1))
    expect_class(ifit, 'data.frame')
    mod2 <- bfactor(data, specific, pars=mod2values(mod1), TOL=NaN,
                    verbose=FALSE, SE = TRUE, SE.type = 'Oakes')
    expect_equal(extract.mirt(mod2, 'condnum'), 703.8282, tolerance = 1e-4)

    #nestlogit
    scoredSAT12 <- data
    scoredSAT12[,1:5] <- as.matrix(SAT12[,1:5])
    scoredSAT12[scoredSAT12 == 8] <- NA
    nestmod <- mirt(scoredSAT12, 1, c(rep('2PLNRM',5),rep('2PL', 27)), key=key, verbose=FALSE)
    cfs <- as.numeric(do.call(c, coef(nestmod)))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_equal(cfs, c(0.8075,-1.0421,-0.5669,-0.5737,-3.0614,0.2125,0.0698,-5.3709,1.5103,0.444,-0.9065,-0.3884,-0.2221,-2.9412,-1.3382,-0.6365,1.0693,-1.1192,0.1294,-0.1866,-0.332,0.1263,0.4042,-0.624,0.576,-0.5181,0.0332,-0.0055,0.1145,-0.0994,0.0384,-0.2303,0.9778,0.6075,0.4063,0.0481,-0.0747,0.6153,0.0278,-0.7043,1.1276,-2.0376,1.0278,1.3932,0.7003,-1.5112,0.5251,2.1404,1.003,-0.3598,1.7028,5.2068,0.1643,-0.3455,1.0956,0.8494,1.0374,1.1747,1.3068,1.9325,0.7252,-0.3815,1.4946,4.1057,1.7048,-0.8517,0.8311,0.2367,1.5509,2.6202,0.6068,2.5177,1.5574,3.4923,0.6458,-0.8513,1.2023,1.2685,0.7725,-0.5667,1.5348,-0.1701,1.8923,2.7513,1.0725,0.1742,0.832,-0.7494,0.3767,-0.2478,2.4171,2.8476,0.1256,-1.6512),
                 tolerance = 1e-2)
    expect_equal(extract.mirt(nestmod, 'logLik'), -11626.06, tolerance = 1e-4)

    #simulate data
    if(FALSE){
        rm(list=ls())

        set.seed(1234)
        a <- matrix(c(
            1,0.5,NA,
            1,0.5,NA,
            1,0.5,NA,
            1,0.5,NA,
            1,0.5,NA,
            1,0.5,NA,
            1,0.5,NA,
            1,NA,0.5,
            1,NA,0.5,
            1,NA,0.5,
            1,NA,0.5,
            1,NA,0.5,
            1,NA,0.5,
            1,NA,0.5),ncol=3,byrow=TRUE)

        d <- matrix(c(
            -1.0,NA,NA,
            -1.5,NA,NA,
            1.5,NA,NA,
            0.0,NA,NA,
            0.0,-1.0,1.5,
            0.0,2.0,-0.5,
            3.0,2.0,-0.5,
            3.0,2.0,-0.5,
            2.5,1.0,-1,
            2.0,0.0,NA,
            -1.0,NA,NA,
            -1.5,NA,NA,
            1.5,NA,NA,
            0.0,NA,NA),ncol=3,byrow=TRUE)

        nominal <- matrix(NA, nrow(d), ncol(d))
        nominal[5, ] <- c(0,1.2,2)
        sigma <- diag(3)
        set.seed(1234)
        items <- itemtype <- c(rep('dich', 4), 'nominal', 'gpcm', rep('graded',4),rep('dich', 4))
        dataset <- simdata(a,d,3000,itemtype, sigma=sigma, nominal=nominal)

        save(dataset, items, file = 'tests/tests/testdata/bfactor1.rds')
    }
    load('testdata/bfactor1.rds')
    specific <- c(rep(1,7),rep(2,7))
    items[items == 'dich'] <- '2PL'
    simmod <- bfactor(dataset, specific, itemtype = items, verbose=FALSE, TOL=3e-3, technical=list(warn=FALSE))
    expect_class(simmod, 'SingleGroupClass')
    expect_equal(extract.mirt(simmod, 'df'), 442315)
    cfs <- as.numeric(do.call(c, coef(simmod)))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_equal(cfs, c(0.9336,0.6975,-0.9818,0.9105,0.4485,-1.4454,1.0832,0.5553,1.495,0.9833,0.4433,0.0846,1.062,0.5301,1.0833,2,-0.9409,1.4898,1.0732,0.4348,2,1.9718,-0.5391,0.9738,0.4775,2.8693,1.8961,-0.5221,1.0478,0.4884,3.0804,2.0606,-0.5033,0.9921,0.5407,2.5673,1.1235,-0.9224,0.955,0.5072,1.9868,-0.0063,1.115,0.4878,-0.9547,1.0441,0.655,-1.4294,1.008,0.4946,1.4922,1.0458,0.5287,0.0506),
                 tolerance = 1e-2)
    specific[1] <- NA
    simmod2 <- bfactor(dataset, specific, itemtype = items, verbose=FALSE, TOL=3e-3, technical=list(warn=FALSE))
    expect_class(simmod2, 'SingleGroupClass')
    expect_equal(extract.mirt(simmod2, 'df'), 442316)
    cfs <- as.numeric(do.call(c, coef(simmod2)))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_equal(cfs, c(1.0905,-0.9601,1.0223,-0.0369,-1.4489,1.2195,-0.0022,1.4959,1.092,-0.014,0.0848,1.2755,0.4096,1.0859,2,-0.8057,1.6183,1.2266,-0.2,2,2.0288,-0.5539,1.0768,0.333,2.9025,1.9204,-0.5287,0.9394,0.6695,3.0785,2.0591,-0.5033,0.8864,0.7024,2.5682,1.1235,-0.9231,0.8554,0.6607,1.9864,-0.0067,0.9996,0.6903,-0.9545,0.9342,0.8017,-1.4291,0.9083,0.6546,1.4906,0.932,0.7122,0.0501),
                 tolerance = 1e-2)
    fs <- fscores(simmod, verbose = FALSE, full.scores=FALSE)
    expect_true(mirt:::closeEnough(fs[1:6,'G'] - c(-2.6461, -2.0541, -2.3838, -2.4061, -1.7492, -1.8682), -1e-2, 1e-2))
    expect_class(fs, 'matrix')

    res <- residuals(simmod, verbose = FALSE, QMC=TRUE)
    expect_class(res, 'matrix')
    expect_equal(res[2,1], 0.07797336, tolerance = 1e-2)
    sum <- summary(simmod, verbose = FALSE)
    expect_class(sum, 'list')

    #two-tier
    if(FALSE){
        rm(list=ls())
        set.seed(1234)
        a <- matrix(c(
            0,1,0.5,NA,NA,
            0,1,0.5,NA,NA,
            0,1,0.5,NA,NA,
            0,1,0.5,NA,NA,
            0,1,0.5,NA,NA,
            0,1,NA,0.5,NA,
            0,1,NA,0.5,NA,
            0,1,NA,0.5,NA,
            1,0,NA,0.5,NA,
            1,0,NA,0.5,NA,
            1,0,NA,0.5,NA,
            1,0,NA,NA,0.5,
            1,0,NA,NA,0.5,
            1,0,NA,NA,0.5,
            1,0,NA,NA,0.5,
            1,0,NA,NA,0.5),ncol=5,byrow=TRUE)

        d <- matrix(rnorm(16))
        items <- rep('dich', 16)

        sigma <- diag(5)
        sigma[1,2] <- sigma[2,1] <- .7
        dataset <- simdata(a,d,2000,itemtype=items,sigma=sigma)

        save(dataset, items, file = 'tests/tests/testdata/bfactor2.rds')
    }
    load('testdata/bfactor2.rds')
    specific <- c(rep(1,5),rep(2,6),rep(3,5))
    model <- mirt.model('
        G1 = 1-8
        G2 = 9-16
        COV = G1*G2')

    simmod <- bfactor(dataset, specific, model, quadpts = 11, TOL = 1e-2, verbose=FALSE,
                      technical = list(warn=FALSE))
    expect_class(simmod, 'SingleGroupClass')
    expect_equal(extract.mirt(simmod, 'df'), 65486)
    cfs <- as.numeric(do.call(c, coef(simmod)))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_equal(cfs, c(1.014,0.3654,-1.1222,1.0028,0.3867,0.3248,0.9736,0.4333,1.0799,0.9276,0.6708,-2.2706,1.002,0.7353,0.5082,0.9243,0.5424,0.4103,1.1482,0.5269,-0.659,0.9209,0.5934,-0.6195,0.8717,0.4396,-0.5551,1.0235,0.6562,-0.9677,1.1029,0.4787,-0.5439,1.0948,0.6413,-0.987,1.0947,0.4871,-0.706,1.0222,0.4093,-0.0148,0.9406,0.4599,0.8405,0.9952,0.6163,-0.074,0.6361),
                 tolerance = 1e-2)
})
