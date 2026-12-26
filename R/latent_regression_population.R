has_lr_population <- function(mod) .hasSlot(mod@ParObjects$lrPars, 'beta')

# Latent distribution of the whole sample in latent regression models: a mixture of normal
# densities with the predicted mean of each person. Persons with the same mean are combined
lr_population <- function(mod){
    lrPars <- mod@ParObjects$lrPars
    pop <- attr(lrPars, 'population') # of the fitted model when scoring new response patterns
    if(!is.null(pop)) return(pop)
    mus <- lrPars@X %*% lrPars@beta
    w <- fit_weights(mod)
    if(is.null(w) || length(w) != nrow(mus)) w <- rep(1, nrow(mus))
    id <- do.call(paste, c(as.data.frame(signif(mus, 8)), sep='/'))
    first <- !duplicated(id)
    w <- as.vector(rowsum(as.numeric(w), group=match(id, id[first])))
    list(mus=mus[first, , drop=FALSE], w=w / sum(w))
}

# the same distribution at the quadrature nodes. With QMC the nodes in Theta are draws from
# N(0, sigma), so each node is moved to the mean of a person instead
lr_population_prior <- function(mod, Theta, sigma, QMC = FALSE){
    pop <- lr_population(mod)
    if(QMC){
        u <- (seq_len(nrow(Theta)) * 0.6180339887498949) %% 1 # evenly spread over persons
        pick <- findInterval(u, cumsum(pop$w), left.open=TRUE) + 1L
        Theta <- Theta + pop$mus[pmin(pick, length(pop$w)), , drop=FALSE]
        return(list(Theta=Theta, prior=rep(1/nrow(Theta), nrow(Theta))))
    }
    prior <- numeric(nrow(Theta))
    for(i in seq_along(pop$w)){
        den <- mirt_dmvnorm(Theta, mean=pop$mus[i, ], sigma=sigma)
        prior <- prior + pop$w[i] * den / sum(den)
    }
    list(Theta=Theta, prior=prior)
}
