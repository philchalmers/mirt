## a4: coef(IRTpars = TRUE, printSE = TRUE) for gpcm items, b_k SEs
## Independent check: delta method by hand from vcov(mod).
## In mirt's gpcm parameterization (ak fixed at 0:(K-1)), b_k = -(d_k - d_{k-1}) / a.
if(!exists('.mirt_loaded')) suppressMessages(devtools::load_all(quiet = TRUE))
mod <- mirt(Science, 1, 'gpcm', SE = TRUE, verbose = FALSE)
vc <- vcov(mod)
cf <- coef(mod, IRTpars = TRUE, printSE = TRUE)
out <- NULL
for(j in 1:4){
    it <- extract.item(mod, j)
    nms <- names(it@parnum)[it@est]               # a1, d1, d2, d3
    pn <- it@parnum[it@est]
    V <- vc[paste0(nms, '.', pn), paste0(nms, '.', pn)]
    p <- setNames(it@par, names(it@parnum)); a <- p[["a1"]]; d <- p[c("d0","d1","d2","d3")]
    K <- length(d) - 1L
    se <- numeric(K)
    for(k in 1:K){
        # gradient of b_k wrt (a, d1, d2, d3); d0 is fixed at 0
        g <- numeric(1L + K)
        g[1] <- (d[k+1] - d[k]) / a^2
        g[1 + k] <- -1 / a
        if(k > 1) g[k] <- 1 / a
        se[k] <- sqrt(drop(t(g) %*% V %*% g))
    }
    out <- rbind(out, data.frame(item = j, b = paste0('b', 1:K),
                                 mirt = cf[[j]]['SE', paste0('b', 1:K)], hand = se))
}
out$ratio <- out$mirt / out$hand
print(out, digits = 5)
cat('max |ratio - 1|:', max(abs(out$ratio - 1)), '\n')
