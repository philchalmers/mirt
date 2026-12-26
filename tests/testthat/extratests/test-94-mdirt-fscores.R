test_that('fscores() returns every latent class', {
    set.seed(1)
    N <- 1500
    respond <- function(P){
        ret <- (matrix(runif(length(P)), nrow(P)) < P) * 1
        colnames(ret) <- paste0('Item', 1:ncol(P))
        ret
    }
    posterior <- function(mod, dat, g = 1){
        Theta <- mod@Model$Theta
        P <- sapply(1:ncol(dat), function(i){
            item <- extract.item(mod, i, group = if(extract.mirt(mod, 'ngroups') > 1) g)
            probtrace(item, Theta)[ ,2]
        })
        L <- sapply(1:nrow(Theta), function(q)
            apply(dat, 1, function(x) prod(ifelse(x == 1, P[q, ], 1 - P[q, ]))))
        L <- t(t(L) * mod@Internals$Prior[[g]])
        L / rowSums(L)
    }

    # more classes than attributes
    Theta <- as.matrix(expand.grid(A1=0:1, A2=0:1))
    attributes <- Theta[sample(4, N, TRUE), ]
    dat <- respond(cbind(matrix(ifelse(attributes[ ,1] == 1, .9, .2), N, 3),
                         matrix(ifelse(attributes[ ,2] == 1, .85, .1), N, 3)))
    model <- 'A1 = 1-3
              A2 = 4-6'
    mod <- mdirt(dat, model, customTheta=Theta, verbose=FALSE)
    fs <- fscores(mod)
    expect_equal(colnames(fs), paste0('Class_', 1:4))
    expect_equal(unname(unclass(fs)), posterior(mod, dat), tolerance=1e-6, ignore_attr=TRUE)
    patterns <- fscores(mod, full.scores=FALSE)
    expect_equal(colnames(patterns), c(colnames(dat), paste0('Class_', 1:4)))
    expect_equal(rowSums(patterns[ ,7:10]), rep(1, nrow(patterns)), ignore_attr=TRUE)
    expect_equal(dim(fscores(mod, plausible.draws=2)[[1]]), c(N, 4))

    # sum scores: average the posterior over all of the response patterns with the same total
    all_patterns <- as.matrix(expand.grid(rep(list(0:1), 6)))
    L <- sapply(1:4, function(q){
        P <- sapply(1:6, function(i) probtrace(extract.item(mod, i), Theta)[q, 2])
        apply(all_patterns, 1, function(x) prod(ifelse(x == 1, P, 1 - P)))
    })
    L <- rowsum(t(t(L) * mod@Internals$Prior[[1]]), rowSums(all_patterns))
    sums <- fscores(mod, method='EAPsum', full.scores=FALSE, verbose=FALSE)
    expect_equal(as.matrix(sums[ ,paste0('Class_', 1:4)]), L / rowSums(L), tolerance=1e-6,
                 ignore_attr=TRUE)
    full <- fscores(mod, method='EAPsum')
    expect_equal(colnames(full), paste0('Class_', 1:4))
    expect_equal(unname(unclass(full)), unname((L / rowSums(L))[rowSums(dat) + 1, ]),
                 tolerance=1e-6, ignore_attr=TRUE)

    # fewer classes than columns in customTheta
    Theta <- cbind(Intercept=1, A1=0:1, A2=0:1)
    mod <- mdirt(dat, 'Intercept = 1-6
                       A1 = 1-3
                       A2 = 4-6', customTheta=Theta, verbose=FALSE)
    fs <- fscores(mod)
    expect_equal(unname(unclass(fs)), posterior(mod, dat), tolerance=1e-6, ignore_attr=TRUE)
    expect_equal(ncol(fscores(mod, method='EAPsum')), 2)
})
