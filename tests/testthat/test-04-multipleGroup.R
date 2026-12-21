expect_class <- function(x, class) expect_true(inherits(x, class))

test_that('one factor', {
    if(FALSE){
        rm(list=ls())
        set.seed(12345)
        a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
        d <- matrix(rnorm(15,0,.7),ncol=1)
        itemtype <- rep('dich', nrow(a))
        N <- 1000
        dataset1 <- simdata(a, d, N, itemtype)
        dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
        dat <- rbind(dataset1, dataset2)
        group <- c(rep('D1', N), rep('D2', N))
        save(dat, group, file = 'tests/tests/testdata/MG1.rds')
    }
    load('testdata/MG1.rds')

    MGmodel1 <- 'F1 = 1-15'
    models <- mirt.model(MGmodel1, quiet = TRUE)

    mod_Rasch <- multipleGroup(dat, models, itemtype = 'Rasch', SE=TRUE, SE.type = 'crossprod',
                               group = group, verbose = FALSE, method = 'EM')
    cfs <- as.numeric(na.omit(do.call(rbind, coef(mod_Rasch, printSE=TRUE, as.data.frame=TRUE))))
    expect_equal(cfs, c(0.5116698,-0.6522073,-0.1905068,0.8651635,0.1235676,0.7636483,0.919669,-0.3367473,-1.0904,-1.166159,1.242589,-0.2147728,0.4069149,0.4466409,-0.06474946,0.9783792,0.5880477,-0.4385498,-0.2643517,1.060335,0.2625935,0.7648064,0.9712697,-0.3590464,-0.9936327,-1.248645,1.270672,-0.09205005,0.4425358,0.4746364,-0.03480865,1.496147,0.07893867,0.0792895,0.07720629,0.08119347,0.07785767,0.0798737,0.08224574,0.07738347,0.08298824,0.08428115,0.08508337,0.07769511,0.07803545,0.07844748,0.07726093,0.0671328,0.08577857,0.08527442,0.08357395,0.08807036,0.08421204,0.0865046,0.08779314,0.08364731,0.08749941,0.0896606,0.09115384,0.08363036,0.08487376,0.08502025,0.0834237,0.1013833),
                 tolerance = 1e-2)
    expect_equal(logLik(mod_Rasch), -18007.78, tolerance = 1e-4)
    EAP <- fscores(mod_Rasch, full.scores=TRUE)
    expect_equal(cor(EAP, rowSums(dat))[1], .99, tolerance = 1e-2)
    pf <- personfit(mod_Rasch, Theta=EAP)
    pffit <- c(as.numeric(as.matrix(head(pf))), as.numeric(as.matrix(tail(pf))))
    expect_equal(pffit, c(0.950921,1.142593,0.5986253,0.4390725,0.8847643,0.6006911,-0.1580319,0.4765587,-1.366033,-1.688994,-0.1716739,-1.356961,0.9657947,0.9039326,0.6798182,0.5300499,0.820473,0.6796108,-0.12207,-0.2349138,-1.365052,-1.825028,-0.5448986,-1.366125,0.1942611,0.1375458,1.282308,1.543602,0.5053975,1.280061,0.9206344,1.182217,1.033595,1.287318,0.4910474,0.365361,-0.2859851,0.6103204,0.2228756,0.8827224,-1.29217,-0.998842,0.9182596,1.20314,1.062435,1.285586,0.6090764,0.5207685,-0.37187,0.8019668,0.4074629,1.176899,-1.291869,-1.025544,0.4027076,-0.6934658,-0.2963764,-1.118536,1.201121,0.9925202),
                 tolerance = 1e-3)
    mod_QMCEM <- multipleGroup(dat, models, group=group, method = 'QMCEM', verbose=FALSE,
                               optimizer='NR')
    expect_equal(extract.mirt(mod_QMCEM, 'logLik'), -17903.76, tolerance=1e-2)
    mod_configural <- multipleGroup(dat, models, SE=TRUE, SE.type = 'crossprod', optimizer='NR',
                                    group = group, verbose = FALSE, method = 'EM')
    expect_class(mod_configural, 'MultipleGroupClass')
    expect_equal(logLik(mod_configural), -17903.76, tolerance = 1e-4)
    cfs <- as.numeric(do.call(c, coef(mod_configural)[[1L]]))
    cfs <- as.numeric(na.omit(cfs[cfs != 0 & cfs != 1]))
    expect_equal(cfs, c(1.0706,0.8462,1.295,0.524,0.3627,0.6852,1.217,0.9668,1.4672,-0.6995,-0.8745,-0.5244,0.9488,0.7445,1.1532,-0.1877,-0.3385,-0.037,0.8975,0.6948,1.1002,0.8423,0.681,1.0036,1.097,0.8781,1.316,0.1274,-0.0294,0.2841,0.5648,0.3916,0.7381,0.6824,0.5383,0.8266,1.2742,1.0146,1.5337,1.0016,0.8129,1.1904,0.9249,0.7242,1.1255,-0.3298,-0.4801,-0.1794,0.8903,0.6815,1.0992,-1.0591,-1.2284,-0.8897,0.723,0.5272,0.9188,-1.0828,-1.2463,-0.9192,0.8303,0.6252,1.0354,1.1879,1.0155,1.3604,1.4757,1.1986,1.7528,-0.252,-0.429,-0.0749,1.2905,1.0339,1.5471,0.4451,0.2742,0.616,1.0348,0.8239,1.2457,0.4526,0.2955,0.6096,0.8637,0.665,1.0624,-0.0617,-0.2093,0.0859),
                 tolerance = 1e-2)
    expect_equal(extract.mirt(mod_configural, 'df'), 65474)
    mod_metric <- multipleGroup(dat, models, group = group, invariance=c('slopes'), verbose = FALSE,
                                method = 'EM', optimizer = 'NR')
    expect_class(mod_metric, 'MultipleGroupClass')
    expect_equal(extract.mirt(mod_metric, 'df'), 65489)
    mod_scalar2 <- multipleGroup(dat, models, group = group, verbose = FALSE, method = 'EM',
                                 invariance=c('slopes', 'intercepts', 'free_var','free_means'))
    expect_equal(logLik(mod_scalar2), -17915.33, tolerance = 1e-4)
    cfs <- as.numeric(do.call(c, coef(mod_scalar2)[[1L]]))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_equal(cfs, c(1.104323,0.5385656,1.20104,-0.6295554,1.061246,-0.2649867,0.8824239,0.9004537,1.081875,0.1640334,0.4445889,0.636301,1.180488,0.9758879,0.977318,-0.3768236,0.8786338,-1.034887,0.6847666,-1.117687,0.948221,1.213217,1.389262,-0.2233858,1.261964,0.4288545,1.153485,0.4531765,0.7745967,-0.06987377),
                 tolerance = 1e-2)
    expect_class(mod_scalar2, 'MultipleGroupClass')
    expect_equal(extract.mirt(mod_scalar2, 'df'), 65502)
    newmodel <- mirt.model('F = 1-15
                            CONSTRAINB = (1-15, a1), (1,2,3-15,d)')
    mod_scalar1 <- multipleGroup(dat, newmodel, group = group, verbose = FALSE, invariance='free_var')
    expect_class(mod_scalar1, 'MultipleGroupClass')
    mod_EH <- multipleGroup(dat, models, group = group, verbose = FALSE, method = 'EM',
                            dentype="empiricalhist", optimizer = 'NR', technical=list(warn=FALSE))
    expect_class(mod_EH, 'MultipleGroupClass')
    cfs <- as.numeric(do.call(c, coef(mod_EH)[[1L]]))
    expect_equal(cfs, c(1.0044229,0.5285833,0,1,1.186468,-0.6972339,0,1,0.8923878,-0.1808729,0,1,0.8557766,0.8504609,0,1,1.055944,0.1342130,0,1,0.5403032,0.687097,0,1,1.201846,1.006423,0,1,0.8961194,-0.3251283,0,1,0.8316206,-1.049521,0,1,0.6778847,-1.080550,0,1,0.7766438,1.191905,0,1,1.402273,-0.2467251,0,1,1.223807,0.4504758,0,1,0.977247,0.4583421,0,1,0.8235138,-0.05598334,0,1,0,1),
                 tolerance = 1e-2)
    set.seed(1)
    mod_mixture <- suppressWarnings(multipleGroup(dat, 1, itemtype = 'Rasch', GenRandomPars = TRUE,
                                 verbose = FALSE, dentype = 'mixture-2', SE=TRUE))
    expect_equal(extract.mirt(mod_mixture, 'condnum'), 122.63546, tolerance=1e-4)
    so <- summary(mod_mixture, verbose=FALSE)
    expect_equal(so[[1]]$class_proportion, .5104716, tolerance=1e-4)
    fs <- fscores(mod_mixture)
    expect_equal(fs[1:3], c(-0.04600241,  0.48125920,  0.39123595), tolerance=1e-4)
    expect_equal(colnames(fs), 'F1')
    fss <- fscores(mod_mixture, method='EAPsum', full.scores=FALSE, verbose=FALSE)
    fsp <- fscores(mod_mixture, full.scores=FALSE, verbose=FALSE)
    J <- ncol(dat)
    expect_equal(fss$F1[1], unname(fsp[rowSums(fsp[,1:J]) == 0, 'F1']), tolerance=1e-6)
    expect_equal(fss$F1[nrow(fss)], unname(fsp[rowSums(fsp[,1:J]) == J, 'F1']), tolerance=1e-6)
    expect_equal(ncol(fscores(mod_mixture, method='plausible', verbose=FALSE)), 1L)

    dat[1,1] <- dat[2,2] <- NA
    mod_missing <- multipleGroup(dat, models, group = group, verbose = FALSE, method = 'EM',
                                 invariance=c('slopes', 'intercepts', 'free_var'))
    expect_class(mod_missing, 'MultipleGroupClass')
    expect_equal(extract.mirt(mod_missing, 'df'), 65503)
    out1 <- M2(mod_missing)
    out2 <- suppressMessages(itemfit(mod_missing, na.rm=TRUE))
    out3 <- fscores(mod_missing, na.rm=TRUE, method = 'EAPsum', full.scores=FALSE, verbose = FALSE)
    expect_equal(out1$M2, 165.99481, tolerance=1e-4)
    expect_equal(out2$D1$S_X2[1], 7.633155, tolerance=1e-4)
    expect_equal(out3$D1$expected[1], 5.258545, tolerance=1e-2)

    fs1 <- fscores(mod_metric, verbose = FALSE, full.scores=FALSE)
    expect_true(mirt:::closeEnough(fs1[[1]][1:6, 'F1'] - c(-2.083008, -1.653961, -1.405526, -1.573013, -1.723711, -1.324450), -1e-2, 1e-2))
    fs2 <- fscores(mod_metric, full.scores = TRUE, full.scores.SE=TRUE, method = 'ML')
    expect_equal(as.numeric(head(fs2)), c(0.3827467,1.358339,0.83162,1.289526,1.286425,1.067579,0.4827119,0.6292271,0.531026,0.6137522,0.613074,0.5693166),
                tolerance = 1e-2)
    fs3 <- fscores(mod_missing, verbose = FALSE, full.scores=FALSE)
    fs4 <- fscores(mod_missing, full.scores = TRUE)
    fs5 <- fscores(mod_metric, full.scores = TRUE, scores.only=TRUE)
    expect_class(fs1, 'list')
    expect_class(fs2, 'matrix')
    expect_class(fs3, 'list')
    expect_class(fs4, 'matrix')

    fit1 <- M2(mod_metric)
    expect_class(fit1, 'data.frame')
    expect_true(mirt:::closeEnough(fit1$M2 - 184.5311, -1e-2, 1e-2))
    expect_equal(fit1$SRMSR.D1, 0.04055562, tolerance = 1e-4)
    expect_equal(fit1$TLI, 1.001405, tolerance = 1e-4)
    expect_true(mirt:::closeEnough(fit1$df - 195, -1e-4, 1e-4))
    fit2 <- itemfit(mod_metric, c('S_X2', 'Zh'))
    expect_class(fit2, 'list')
    expect_equal(as.numeric(fit2[[1]][1L,-1L]), c(2.733099, 7.851266, 11.000000, 0, 0.726562),
                 tolerance = 1e-4)
    fit3 <- M2(mod_scalar2)
    expect_true(mirt:::closeEnough(fit3$M2 - 165.1210, -1e-2, 1e-2))
    expect_equal(fit3$SRMSR.D1, 0.02754769, tolerance = 1e-4)
    expect_equal(fit3$TLI, 1.00559, tolerance = 1e-2)
    expect_true(mirt:::closeEnough(fit3$df - 208, -1e-4, 1e-4))

    # missing by design
    dat[group == 'D1',1:2] <- NA
    dat[group == 'D2',14:15] <- NA
    mod <- multipleGroup(dat, 1, group, invariance = c('slopes', 'intercepts', 'free_means',
                                                       'free_var'), verbose=FALSE)
    cfs <- coef(mod, simplify=TRUE)
    expect_equal(as.vector(cfs$D1$items[1:3,1:2]), c(c(1.13997217,1.192487309,1.09388710,0.56470914,-0.538445,-0.26157010)
),
                 tolerance=1e-4)
    expect_equal(as.vector(fscores(mod)[1:3,]), c(0.7325525, 0.9279133, 0.5071795), tolerance=1e-4)
    expect_class(plot(mod, type = 'trace'), 'trellis')
    ifit <- itemfit(mod, 'X2')
    expect_equal(as.vector(ifit$D1$p.X2[1:4]), c(NaN,NaN,0.0002541653, 0.0009022802), tolerance=1e-4)

    #missing data
    if(FALSE){
        rm(list=ls())
        set.seed(1234)
        Theta1 <- rnorm(1000, -1)
        Theta2 <- rnorm(1000, 1)
        Theta <- matrix(rbind(Theta1, Theta2))
        d <- rnorm(10,4)
        d <- cbind(d, d-1, d-2, d-3, d-4, d-5, d-6)
        a <- matrix(rlnorm(10, meanlog=.1))
        dat <- simdata(a,d,2000, itemtype = rep('graded', 10), Theta=Theta)
        save(dat, file = 'tests/tests/testdata/MG2.rds')
    }
    load('testdata/MG2.rds')
    group <- factor(c(rep('g1',1000), rep('g2',1000)))
    x <- multipleGroup(dat, 1, group=group, method='EM', verbose = FALSE)
    expect_class(x, 'MultipleGroupClass')
    out <- empirical_ES(x)
    expect_equal(as.numeric(out[1,]), c(-0.02143607,0.1399050,-0.02168795,0.1391327,-0.03665083,-2.686173,-0.4673340,3.53406,3.555499), tolerance=1e-4)
    out2 <- empirical_ES(x, DIF = FALSE)
    expect_equal(as.numeric(out2$Value), c(-0.8815493,1.285932,0.9409764,-0.06104607,-0.8970707,1.294511,0.9660771,-1.713442,-1.381555), tolerance=1e-4)

    dat[1,1] <- dat[2,2] <- NA
    x2 <- multipleGroup(dat, 1, group=group, method='EM', verbose = FALSE)
    expect_class(x2, 'MultipleGroupClass')
    cfs <- as.numeric(do.call(c, coef(x2)[[1L]]))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_true(mirt:::closeEnough(cfs - c(0.54559,2.87963,2.09834,1.04898,0.08764,-1.01597,-1.88808,-2.80774,0.5721,3.66458,2.86098,2.07309,0.97108,-0.04591,-1.13943,-2.04077,2.19508,3.985,2.93076,1.92402,0.93888,-3e-04,-0.92533,-2.15966,2.75051,5.52755,4.54548,3.22867,2.2928,1.26823,0.37394,-0.49598,0.40521,2.24053,1.23686,0.3006,-0.65966,-1.68032,-2.71625,-3.65993,5.18399,3.21456,2.30067,1.19408,0.1821,-0.8039,-1.83942,-2.96744,2.50677,2.45572,1.40808,0.48888,-0.67763,-1.67403,-2.61442,-3.75363,1.90942,4.6516,3.56213,2.57738,1.45019,0.65221,-0.43677,-1.41043,2.0672,3.3566,2.50567,1.64636,0.6884,-0.28202,-1.35771,-2.31969,2.54578,2.31928,1.26861,0.29768,-0.87537,-1.86427,-2.76917,-3.71823), -1e-2, 1e-2))

    # three factor
    if(FALSE){
        rm(list=ls())
        set.seed(12345)
        a <- matrix(c(abs(rnorm(5,1,.3)), rep(0,15),abs(rnorm(5,1,.3)),
                  rep(0,15),abs(rnorm(5,1,.3))), 15, 3)
        d <- matrix(rnorm(15,0,.7),ncol=1)
        mu <- c(-.4, -.7, .1)
        sigma <- matrix(c(1.21,.297,1.232,.297,.81,.252,1.232,.252,1.96),3,3)
        itemtype <- rep('dich', nrow(a))
        N <- 1000
        dataset1 <- simdata(a, d, N, itemtype)
        dataset2 <- simdata(a, d, N, itemtype, mu = mu, sigma = sigma)
        dat <- rbind(dataset1, dataset2)
        group <- c(rep('D1', N), rep('D2', N))
        save(dat, group, file = 'tests/tests/testdata/MG3.rds')
    }
    load('testdata/MG3.rds')

    MGmodelg1 <- '
    F1 = 1-5
    F2 = 6-10
    F3 = 11-15'

    MGmodelg2 <- '
    F1 = 1-5
    F2 = 6-10
    F3 = 11-15
    COV = F1*F2, F1*F3, F2*F3'

    mod_metric <- multipleGroup(dat, MGmodelg2, group = group, invariance=c('slopes'), method = 'MHRM',
                                                 verbose = FALSE, draws = 10)
    expect_class(mod_metric, 'MultipleGroupClass')
    cfs <- as.numeric(do.call(c, coef(mod_metric)[[1]]))[1:20]
    expect_equal(cfs, c(1.223844,0,0,0.5986703,0,1,1.478027,0,0,-0.542961,0,1,1.090491,0,0,-0.2585476,0,1,0.8359449,0),
                 tolerance = 1e-2)
    mod_configural <- multipleGroup(dat, MGmodelg1, group = group, verbose = FALSE, method = 'EM', SE=TRUE,
                                    optimizer = 'NR')
    expect_class(mod_configural, 'MultipleGroupClass')
    cfs <- as.numeric(do.call(c, coef(mod_configural)[[1]]))
    cfs <- cfs[cfs != 0 & cfs != 1]
    expect_equal(as.numeric(na.exclude(cfs)), c(1.175122,0.8723134,1.47793,0.5905031,0.4203281,0.7606781,1.432219,1.051584,1.812853,-0.5385373,-0.7236171,-0.3534576,1.054938,0.7785073,1.331368,-0.2574002,-0.4120382,-0.1027621,0.9510795,0.6902863,1.211873,0.8776461,0.7088456,1.046447,1.147247,0.8538526,1.440642,0.2582053,0.09907628,0.4173343,0.6090205,0.3766148,0.8414262,0.5171881,0.3763434,0.6580327,1.590855,0.9590698,2.22264,1.129202,0.8384696,1.419934,1.058027,0.7076615,1.408393,-0.5338947,-0.6989874,-0.368802,0.8613521,0.5565073,1.166197,-1.216261,-1.405812,-1.026709,0.5272607,0.2895619,0.7649595,-1.023556,-1.178142,-0.8689692,1.00044,0.707042,1.293839,1.302659,1.102789,1.502529,1.459818,1.046385,1.873251,-0.5183716,-0.7054787,-0.3312645,1.027813,0.7488713,1.306755,0.4739741,0.3155796,0.6323687,1.425603,1.026227,1.824979,0.4233488,0.2429515,0.6037461,0.6053667,0.397785,0.8129484,-0.1520328,-0.2869917,-0.01707401),
                 tolerance = 1e-2)

    fs1 <- fscores(mod_metric, verbose = FALSE, full.scores=FALSE)
    expect_class(fs1, 'list')
    expect_equal(fs1[[1L]][1:6, 'F3'],
                 c(-0.36817499, -0.45410998, -0.19616041,  0.07609491,  0.33779790, -0.44366024), tolerance = 1e-2)

    mod_scalar <- multipleGroup(dat, MGmodelg2, group = group,
                                invariance=c(colnames(dat), 'free_means', 'free_var'),
                                quadpts=26, TOL=.01, technical=list(warn=FALSE))
    expect_equal(logLik(mod_scalar), -18249.273, tolerance = 1e-2)
    cfs <- coef(mod_scalar, simplify=TRUE)
    gmeans <- sapply(cfs, \(x) x$means) |> t()
    expect_equal(unname(gmeans[2,]), c(-0.46614210, -0.65088349, 0.06840406), tolerance = 1e-2)
    so <- summary(mod_scalar, verbose=FALSE)
    expect_equal(so[[2]]$fcor[c(2,3,6)], c(0.3240661, 0.7799120, 0.1971916), tolerance = 1e-2)

})

test_that('multipleGroup propagates within-group constraints for grsm/grsmIRT/rsm', {
    set.seed(1234)
    group2 <- rep(c('G1', 'G2'), length.out = nrow(Science))

    # 1. Configural grsm should match separate single-group grsm fits
    mg_grsm <- multipleGroup(Science, 1, group = group2, itemtype = 'grsm', verbose = FALSE)
    sg1 <- mirt(Science[group2 == 'G1', ], 1, itemtype = 'grsm', verbose = FALSE)
    sg2 <- mirt(Science[group2 == 'G2', ], 1, itemtype = 'grsm', verbose = FALSE)

    cfs_mg <- coef(mg_grsm, simplify = TRUE)
    cfs_sg1 <- coef(sg1, simplify = TRUE)$items
    cfs_sg2 <- coef(sg2, simplify = TRUE)$items

    # Category thresholds b1..b3 must be equal across items within each group
    for(g in c('G1', 'G2')){
        bmat <- cfs_mg[[g]]$items[, c('b1', 'b2', 'b3'), drop = FALSE]
        expect_true(all(apply(bmat, 2L, function(x) max(abs(x - x[1L])) < 1e-8)))
    }
    expect_equal(as.numeric(logLik(mg_grsm)),
                 as.numeric(logLik(sg1) + logLik(sg2)), tolerance = 1e-3)
    expect_equal(cfs_mg$G1$items, cfs_sg1, tolerance = 1e-2)
    expect_equal(cfs_mg$G2$items, cfs_sg2, tolerance = 1e-2)

    # 2. pars = 'values' round-trip preserves within-group constraints in focal groups
    sv <- multipleGroup(Science, 1, group = group2, itemtype = 'grsm', pars = 'values')
    expect_true(all(sv$const[sv$group == 'G2' & sv$parname %in% c('b1', 'b2', 'b3')] != 'none'))
    mg_grsm_sv <- multipleGroup(Science, 1, group = group2, itemtype = 'grsm',
                                pars = sv, verbose = FALSE)
    expect_equal(as.numeric(logLik(mg_grsm_sv)), as.numeric(logLik(mg_grsm)), tolerance = 1e-4)

    # 3. Metric invariance with grsm (equal slopes across groups, separate rating scales within groups)
    mg_metric <- multipleGroup(Science, 1, group = group2, itemtype = 'grsm',
                               invariance = c('slopes', 'free_var'), verbose = FALSE)
    cfs_metric <- coef(mg_metric, simplify = TRUE)
    expect_equal(cfs_metric$G1$items[, 'a1'], cfs_metric$G2$items[, 'a1'], tolerance = 1e-8)
    for(g in c('G1', 'G2')){
        bmat <- cfs_metric[[g]]$items[, c('b1', 'b2', 'b3'), drop = FALSE]
        expect_true(all(apply(bmat, 2L, function(x) max(abs(x - x[1L])) < 1e-8)))
    }

    # 4. Configural rsm should also propagate within-group constraints to focal groups
    mg_rsm <- multipleGroup(Science, 1, group = group2, itemtype = 'rsm', verbose = FALSE)
    rsm1 <- mirt(Science[group2 == 'G1', ], 1, itemtype = 'rsm', verbose = FALSE)
    rsm2 <- mirt(Science[group2 == 'G2', ], 1, itemtype = 'rsm', verbose = FALSE)
    cfs_rsm <- coef(mg_rsm, simplify = TRUE)
    for(g in c('G1', 'G2')){
        bmat <- cfs_rsm[[g]]$items[, c('b1', 'b2', 'b3'), drop = FALSE]
        expect_true(all(apply(bmat, 2L, function(x) max(abs(x - x[1L])) < 1e-8)))
    }
    expect_equal(as.numeric(logLik(mg_rsm)),
                 as.numeric(logLik(rsm1) + logLik(rsm2)), tolerance = 1e-3)

    # 5. Matrix itemtype (group-specific PrepData path)
    itmat <- rbind(rep('grsm', ncol(Science)), rep('grsm', ncol(Science)))
    mg_mat <- multipleGroup(Science, 1, group = group2, itemtype = itmat, verbose = FALSE)
    cfs_mat <- coef(mg_mat, simplify = TRUE)
    for(g in c('G1', 'G2')){
        bmat <- cfs_mat[[g]]$items[, c('b1', 'b2', 'b3'), drop = FALSE]
        expect_true(all(apply(bmat, 2L, function(x) max(abs(x - x[1L])) < 1e-8)))
    }
    expect_equal(cfs_mat$G2$items, cfs_sg2, tolerance = 1e-2)
})

test_that('expected.test for multiple-group and mixture models', {
    dat <- expand.table(LSAT7)
    group <- rep(c('a', 'b'), length.out=nrow(dat))
    mg <- multipleGroup(dat, 1, group, verbose=FALSE)
    Theta <- c(-1, 0, 1)
    eb <- expected.test(mg, Theta, group='b')
    expect_equal(eb, expected.test(extract.group(mg, 'b'), Theta))
    expect_equal(eb, expected.test(mg, Theta, group=2))
    expect_false(isTRUE(all.equal(eb, expected.test(mg, Theta, group='a'))))
    expect_error(expected.test(mg, Theta), 'group input must be supplied')
    expect_error(expected.test(mg, Theta, group='c'), 'does not match')
    set.seed(1)
    mx <- multipleGroup(dat, 1, dentype='mixture-2', verbose=FALSE)
    expect_equal(length(expected.test(mx, Theta, group=2)), 3L)
})
