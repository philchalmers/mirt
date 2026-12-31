# post-estimation functions for models with product terms, such as (F1*F2). The expected results are
# computed directly from the slopes and intercepts

set.seed(1)
N <- 600
Theta <- matrix(rnorm(2*N), N)
a <- cbind(c(1.2,1,1.4,.8,0,0,0,0,1,.9), c(0,0,0,0,1.2,1,1.4,.8,.7,1), rep(c(0, .6, -.5), c(8, 1, 1)))
d <- rnorm(10, 0, .7)
dat <- (plogis(cbind(Theta, Theta[,1]*Theta[,2]) %*% t(a) + rep(d, each=N)) > runif(N*10)) * 1L
colnames(dat) <- paste0('i', 1:10)
group <- rep(c('A', 'B'), each=N/2)

int_syntax <- 'F1 = 1-4,9,10
               F2 = 5-10
               (F1*F2) = 9,10'
quad_syntax <- 'F = 1-9
                (F*F) = 8,9'
int <- mirt(dat, int_syntax, verbose=FALSE)
quad <- mirt(dat[,1:9], quad_syntax, verbose=FALSE)
mg <- multipleGroup(dat, int_syntax, group=group, verbose=FALSE,
                    invariance=c('slopes', 'intercepts', 'free_means', 'free_var'))

add_product <- function(Theta)
    cbind(Theta, if(ncol(Theta) == 2L) Theta[,1] * Theta[,2] else Theta[,1]^2)
prob <- function(items, Theta)
    plogis(add_product(Theta) %*% t(items[ ,grepl('^a', colnames(items))]) +
               rep(items[ ,'d'], each=nrow(Theta)))
trace_lines <- function(mod, Theta) prob(coef(mod, simplify=TRUE)$items, Theta)
loglik_dev <- function(x, P) x*log(P) + (1-x)*log(1-P) - P*log(P) - (1-P)*log(1-P)

check_personfit <- function(fit, x, P){
    V <- P * (1-P)
    expect_equal(fit$outfit, unname(rowMeans((x-P)^2 / V)), tolerance=1e-6)
    expect_equal(fit$infit, unname(rowSums((x-P)^2) / rowSums(V)), tolerance=1e-6)
    expect_equal(fit$Zh, unname(rowSums(loglik_dev(x, P)) / sqrt(rowSums(V * qlogis(P)^2))),
                 tolerance=1e-6)
}

test_that('personfit()', {
    for(mod in list(int, quad)){
        x <- extract.mirt(mod, 'data')
        scores <- fscores(mod)
        P <- trace_lines(mod, scores)
        fit <- personfit(mod, Zh.star=TRUE)
        check_personfit(fit, x, P)
        expect_true(all(is.finite(fit$Zh.star)))
        # Theta can include the columns for the product terms
        expect_equal(personfit(mod, Theta=add_product(scores), Zh.star=TRUE), fit)
        expect_equal(unname(as.matrix(personfit(mod, return.resids=TRUE)$resid)), unname(x - P),
                     tolerance=1e-6)
    }
    scores <- fscores(mg)
    cfs <- coef(mg, simplify=TRUE)
    P <- rbind(prob(cfs$A$items, scores[group == 'A', ]), prob(cfs$B$items, scores[group == 'B', ]))
    check_personfit(personfit(mg), dat, P)
})

test_that('Zh.star uses the derivatives of the latent traits', {
    # the slopes of (F*F) contribute 2*F*a2 to the derivative
    scores <- fscores(quad)
    cfs <- coef(quad, simplify=TRUE)$items
    x <- extract.mirt(quad, 'data')
    P <- trace_lines(quad, scores)
    V <- P * (1-P)
    slope <- t(cfs[,'a1'] + 2 * cfs[,'a2'] %*% t(scores))
    S <- rowSums((x-P) * slope)
    b <- rowSums(qlogis(P) * V * slope)
    info <- rowSums(V * slope^2)
    Zh.star <- (rowSums(loglik_dev(x, P)) - b*S/info) / sqrt(rowSums(V * qlogis(P)^2) - b^2/info)
    expect_equal(personfit(quad, Zh.star=TRUE)$Zh.star, unname(Zh.star), tolerance=1e-4)
})

test_that('itemfit()', {
    for(mod in list(int, quad)){
        x <- extract.mirt(mod, 'data')
        P <- trace_lines(mod, fscores(mod))
        V <- P * (1-P)
        fit <- itemfit(mod, c('infit', 'Zh'))
        expect_equal(fit$infit, unname(colSums((x-P)^2) / colSums(V)), tolerance=1e-6)
        expect_equal(fit$outfit, unname(colMeans((x-P)^2 / V)), tolerance=1e-6)
        expect_equal(fit$Zh, unname(colSums(loglik_dev(x, P)) / sqrt(colSums(V * qlogis(P)^2))),
                     tolerance=1e-6)
    }
    tab <- itemfit(quad, 'X2', which.items=9, return.tables=TRUE)
    bins <- as.numeric(sub('theta = ', '', names(tab)))
    expect_equal(unname(sapply(tab, function(x) x$Expected[2] / sum(x$Expected))),
                 trace_lines(quad, matrix(bins))[ ,9], tolerance=1e-3)
    set.seed(1)
    fit <- itemfit(quad, 'X2*', boot=2, which.items=8:9)
    expect_true(all(is.finite(fit$X2_star)))
})

test_that('residuals()', {
    for(mod in list(int, quad)){
        x <- extract.mirt(mod, 'data')
        Q3 <- residuals(mod, type='Q3', verbose=FALSE)
        expect_equal(unname(unclass(Q3)), unname(cor(x - trace_lines(mod, fscores(mod)))),
                     tolerance=1e-6)
        theta <- as.matrix(expand.grid(rep(list(seq(-6, 6, length.out=61)),
                                           extract.mirt(mod, 'nfact'))))
        w <- apply(dnorm(theta), 1, prod)
        P <- trace_lines(mod, theta)
        tab <- residuals(mod, type='LD', tables=TRUE, verbose=FALSE)$i1_i9
        expect_equal(tab$Exp[2,2], N * sum(P[,1] * P[,9] * w) / sum(w), tolerance=1e-4)
    }
    # items refitted without item 1 keep the quadratic term
    JSI <- residuals(quad, type='JSI', verbose=FALSE, fold=FALSE)
    drop1 <- mirt(dat[,2:9], 'F = 1-8
                              (F*F) = 7,8', SE=TRUE, verbose=FALSE)
    new <- coef(drop1, printSE=TRUE)$i9[ ,'a1']
    expect_equal(JSI[1,9], unname((coef(quad)$i9[1,'a1'] - new[1]) / new[2]), tolerance=.02)
})

test_that('EAPsum scores', {
    for(mod in list(int, quad)){
        scores <- fscores(mod, method='EAPsum', full.scores=FALSE, verbose=FALSE)
        factors <- extract.mirt(mod, 'factorNames')[seq_len(extract.mirt(mod, 'nfact'))]
        expect_true(all(paste0('rxx_', factors) %in% colnames(attr(scores, 'fit'))))
        expect_equal(sum(scores$expected), N, tolerance=1e-6)
        full <- fscores(mod, method='EAPsum')
        x <- extract.mirt(mod, 'data')
        expect_equal(unname(full), unname(as.matrix(scores[rowSums(x) + 1, factors, drop=FALSE])))
    }
})

test_that('expected total scores and extract.group()', {
    scores <- fscores(mg)[group == 'B', ]
    P <- prob(coef(mg, simplify=TRUE)$B$items, scores)
    expect_equal(expected.test(mg, scores, group='B'), unname(rowSums(P)), tolerance=1e-6)
    expect_equal(expected.test(mg, add_product(scores), group='B'), unname(rowSums(P)),
                 tolerance=1e-6)
    single <- extract.group(mg, 'B')
    expect_equal(coef(single, simplify=TRUE)$items, coef(mg, simplify=TRUE)$B$items)
    expect_equal(extract.mirt(extract.group(mg, 'A'), 'logLik') + extract.mirt(single, 'logLik'),
                 extract.mirt(mg, 'logLik'), tolerance=1e-6)
    # expected score and test information plots include the product terms
    plt <- plot(mg, type='score')
    expect_s3_class(plt, 'trellis')
    moments <- marginal_moments(quad)
    expect_equal(sum(marginal_moments(quad, bundle=FALSE)$MEAN), moments$MEAN, tolerance=1e-6)
})
