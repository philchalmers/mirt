# information functions, and other functions with a Theta input, for models with product terms. The
# expected information uses numerical derivatives with respect to the latent traits

set.seed(1)
N <- 600
Theta <- matrix(rnorm(2*N), N)
a <- cbind(c(1.2,1,1.4,.8,0,0,0,0,1,.9), c(0,0,0,0,1.2,1,1.4,.8,.7,1), rep(c(0, .6, -.5), c(8, 1, 1)))
d <- rnorm(10, 0, .7)
dat <- (plogis(cbind(Theta, Theta[,1]*Theta[,2]) %*% t(a) + rep(d, each=N)) > runif(N*10)) * 1L
colnames(dat) <- paste0('i', 1:10)
group <- rep(c('A', 'B'), each=N/2)
poly <- cbind(dat[,1:7], i8=dat[,8] + dat[,9] + dat[,10], i9=dat[,1] + dat[,9] + dat[,4])

int_syntax <- 'F1 = 1-4,9,10
               F2 = 5-10
               (F1*F2) = 9,10'
quad_syntax <- 'F = 1-9
                (F*F) = 8,9'
int <- mirt(dat, int_syntax, verbose=FALSE)
quad <- mirt(poly, quad_syntax, verbose=FALSE, TOL=1e-3)
mg <- multipleGroup(dat, int_syntax, group=group, verbose=FALSE, SE=FALSE,
                    invariance=c('slopes', 'intercepts', 'free_means', 'free_var'))

add_product <- function(Theta)
    cbind(Theta, if(ncol(Theta) == 2L) Theta[,1] * Theta[,2] else Theta[,1]^2)
# sum over the categories of (dP/dt)^2 / P, where t is the distance moved in the given direction
num_info <- function(mod, i, Theta, degrees = 0, h = 1e-4){
    item <- extract.item(mod, i)
    step <- matrix(h * cos(degrees * pi/180), nrow(Theta), ncol(Theta), byrow=TRUE)
    P <- function(Theta) probtrace(item, add_product(Theta))
    unname(rowSums(((P(Theta + step) - P(Theta - step)) / (2*h))^2 / P(Theta)))
}
theta2 <- cbind(c(-2, -.5, 1, 1.5), c(.3, 1, -1, 2))
theta1 <- matrix(c(-2, -.5, 0, 1.5))

test_that('testinfo()', {
    for(degrees in list(c(45, 45), c(0, 90), c(30, 60))){
        info <- testinfo(int, theta2, degrees=degrees, individual=TRUE)
        expect_equal(info, sapply(1:10, function(i) num_info(int, i, theta2, degrees)), tolerance=1e-5)
    }
    info <- testinfo(quad, theta1)
    expect_equal(info, rowSums(sapply(1:9, function(i) num_info(quad, i, theta1))), tolerance=1e-5)
    # the product columns are optional
    expect_equal(testinfo(quad, add_product(theta1)), info)
    expect_error(testinfo(int, theta2, degrees=rep(45, 3)), 'degrees vector')
    expect_equal(testinfo(mg, theta2, group='B', degrees=c(45, 45)),
                 testinfo(extract.group(mg, 'B'), theta2, degrees=c(45, 45)))
})

test_that('several and higher-order product terms', {
    prodlist <- list(c(1, 2), c(1, 1), c(1, 1, 2))
    w <- mirt:::prodterms_direction(theta2, prodlist, c(.6, .8))
    for(n in 1:nrow(theta2))
        expect_equal(w[n, ], as.vector(mirt:::prodterms_jacobian(theta2[n, ], prodlist) %*% c(.6, .8)))
})

test_that('WLE scores when a product does not include every latent trait', {
    mod <- mirt(dat, 'F1 = 1-4,9,10
                      F2 = 5-10
                      (F1*F1) = 1-3', TOL=NaN)
    scores <- fscores(mod, method='WLE', response.pattern=dat[1:3, ], append_response.pattern=FALSE)
    expect_true(all(is.finite(scores)))
})

test_that('category information', {
    # -P * d2log(P) for each category, which sums to the total information
    item <- extract.item(quad, 8)
    prodlist <- extract.mirt(quad, 'prodlist')
    info <- mirt:::iteminfo_products(item, theta1, prodlist, total.info=FALSE)
    h <- 1e-3
    P <- function(Theta) probtrace(item, add_product(Theta))
    d2 <- (log(P(theta1 + h)) - 2*log(P(theta1)) + log(P(theta1 - h))) / h^2
    expect_equal(unname(info), unname(-P(theta1) * d2), tolerance=1e-4)
    expect_equal(rowSums(info), num_info(quad, 8, theta1), tolerance=1e-4)
})

test_that('marginal_rxx() and areainfo()', {
    fn <- function(theta){
        info <- rowSums(sapply(1:9, function(i) num_info(quad, i, matrix(theta))))
        info / (info + 1) * dnorm(theta)
    }
    expect_equal(marginal_rxx(quad), integrate(fn, -6, 6)$value, tolerance=1e-4)
    area <- areainfo(quad, c(-1, 1), which.items=8:9)
    expect_equal(area$Info, integrate(function(theta) num_info(quad, 8, matrix(theta)) +
                                          num_info(quad, 9, matrix(theta)), -1, 1)$value, tolerance=1e-4)
    expect_equal(area$TotalInfo, integrate(function(theta) num_info(quad, 8, matrix(theta)) +
                                               num_info(quad, 9, matrix(theta)), -10, 10)$value,
                 tolerance=1e-3)
})

test_that('probtrace() and imputeMissing()', {
    P <- probtrace(int, theta2)
    expect_equal(unname(P[ ,c('i9.P.0', 'i9.P.1')]),
                 unname(probtrace(extract.item(int, 9), add_product(theta2))))
    expect_equal(probtrace(int, add_product(theta2)), P)
    expect_equal(probtrace(quad, as.vector(theta1)), probtrace(quad, theta1))
    expect_equal(names(probtrace(mg, theta2)), c('A', 'B'))

    missing <- dat
    missing[1:300, 9] <- NA
    sv <- mod2values(int)
    sv$value[sv$item == 'i9' & sv$parname %in% c('a1', 'a2', 'a3', 'd')] <- c(0, 0, 50, 0)
    mod <- mirt(missing, int_syntax, pars=sv, TOL=NaN, verbose=FALSE)
    imputed <- imputeMissing(mod, Theta)
    expect_false(anyNA(imputed))
    pick <- abs(Theta[1:300, 1] * Theta[1:300, 2]) > .2
    expect_equal(unname(imputed[1:300, 9][pick]), as.numeric(Theta[1:300, 1] * Theta[1:300, 2] > 0)[pick])
    mg_missing <- multipleGroup(missing, int_syntax, group=group, pars=mod2values(mg), TOL=NaN,
                                verbose=FALSE)
    expect_equal(dim(imputeMissing(mg_missing, Theta)), dim(dat))
})

test_that('information plots', {
    plt <- plot(int, type='info', npts=20, theta_lim=c(-2, 2))
    grid <- as.matrix(expand.grid(rep(list(seq(-2, 2, length.out=5)), 2)))
    expect_equal(plt$panel.args.common$z,
                 rowSums(sapply(1:10, function(i) num_info(int, i, grid, c(45, 45)))), tolerance=1e-5)
    plt <- plot(int, type='info', npts=20, theta_lim=c(-2, 2), degrees=c(0, 90))
    expect_equal(plt$panel.args.common$z,
                 rowSums(sapply(1:10, function(i) num_info(int, i, grid, c(0, 90)))), tolerance=1e-5)
    plt <- itemplot(int, 9, type='info', npts=20, theta_lim=c(-2, 2))
    expect_equal(plt$panel.args.common$z, num_info(int, 9, grid, c(45, 45)), tolerance=1e-5)

    theta <- matrix(seq(-2, 2, length.out=20))
    info8 <- num_info(quad, 8, theta)
    expect_equal(itemplot(quad, 8, type='info', npts=20, theta_lim=c(-2, 2))$panel.args[[1]]$y,
                 info8, tolerance=1e-5)
    expect_equal(plot(quad, type='infotrace', npts=20, theta_lim=c(-2, 2),
                      which.items=8)$panel.args[[1]]$y, info8, tolerance=1e-5)
    expect_s3_class(itemplot(quad, 8, type='infocat'), 'trellis')
    for(type in c('info', 'SE', 'rxx', 'infotrace', 'infoSE'))
        expect_s3_class(plot(quad, type=type), 'trellis')
})

test_that('multiple-group plots have one panel for each group', {
    grid <- as.matrix(expand.grid(rep(list(seq(-2, 2, length.out=5)), 2)))
    for(type in c('info', 'score', 'infocontour', 'SE', 'RE')){
        plt <- plot(mg, type=type, npts=20, theta_lim=c(-2, 2))
        expect_equal(plt$condlevels[[1]], c('A', 'B'))
    }
    plt <- plot(mg, type='score', npts=20, theta_lim=c(-2, 2))
    expect_equal(plt$panel.args.common$z[26:50], expected.test(mg, grid, group='B'), tolerance=1e-6)
    mg1 <- multipleGroup(poly, quad_syntax, group=group, verbose=FALSE, TOL=1e-3,
                         invariance=c('slopes', 'intercepts'))
    for(type in c('info', 'score', 'trace', 'infotrace', 'itemscore', 'SE'))
        expect_s3_class(plot(mg1, type=type), 'trellis')
    plt <- plot(mg1, type='infotrace', npts=20, theta_lim=c(-2, 2), which.items=8)
    expect_equal(plt$panel.args[[1]]$y[1:20],
                 num_info(extract.group(mg1, 'A'), 8, matrix(seq(-2, 2, length.out=20))),
                 tolerance=1e-5)
})
