setMethod(
	f = "calcLogLik",
	signature = signature(object = 'SingleGroupClass'),
	definition = function(object, draws = 5000, G2 = TRUE, lrPars=NULL)
	{
        LLdraws <- function(LLDUMMY=NULL, nfact, N, grp, prodlist, fulldata, object, J, random, ot,
                            CUSTOM.IND, lrPars, pars, itemloc, lr.random){
            theta <- mirt_rmvnorm(N,grp$gmeans, grp$gcov)
            if(length(lr.random)){
                mus <- matrix(0, N, length(lr.random))
                for(i in seq_len(length(lr.random))){
                    mat <- matrix(0, lr.random[[i]]@ndim, lr.random[[i]]@ndim)
                    mat[lower.tri(mat, TRUE)] <- lr.random[[i]]@par
                    mat <- makeSymMat(mat)
                    mus[,i] <- mirt_rmvnorm(nrow(lr.random[[i]]@drawvals), sigma = mat)[lr.random[[i]]@mtch]
                }
                mus <- rowSums(mus) + lrPars@mus
                theta <- theta + mus
            } else {
                if(length(lrPars)) theta <- theta + lrPars@mus
            }
            if(length(prodlist) > 0L)
                theta <- prodterms(theta,prodlist)
            if(length(random) > 0L){
                for(i in seq_len(length(random))){
                    mat <- matrix(0, random[[i]]@ndim, random[[i]]@ndim)
                    mat[lower.tri(mat, TRUE)] <- random[[i]]@par
                    mat <- makeSymMat(mat)
                    random[[i]]@drawvals <- mirt_rmvnorm(nrow(random[[i]]@drawvals), sigma = mat)
                }
                ot <- OffTerm(random, J=J, N=N)
            }
            itemtrace <- computeItemtrace(pars=pars, Theta=theta, itemloc=itemloc, offterm=ot,
                                          CUSTOM.IND=CUSTOM.IND)
            ret <- rowSums(log(itemtrace)*fulldata)
            for(i in crm_cont_ind(pars))
                ret <- ret + crm_logdens_person(pars[[i]], theta,
                                                offterm=if(nrow(ot) > 1L) ot[, i] else 0)
            return(ret)
        }
        pars <- object@ParObjects$pars
        fulldata <- object@Data$fulldata
        prodlist <- object@Model$prodlist
        itemloc <- object@Model$itemloc
        N <- nrow(fulldata)
	    J <- length(pars)-1L
	    nfact <- length(ExtractLambdas(pars[[1L]])) - length(object@Model$prodlist) - pars[[1L]]@nfixedeffects
        grp <- ExtractGroupPars(pars[[length(pars)]])
        LL <- quad_logLik(pars=pars, fulldata=fulldata, grp=grp, prodlist=prodlist,
                          itemloc=itemloc, CUSTOM.IND=object@Internals$CUSTOM.IND, lrPars=lrPars,
                          random=c(object@ParObjects$random, object@ParObjects$lr.random))
        if(!is.null(LL)){
            rwmeans <- exp(LL)
            logLik <- sum(LL)
            SElogLik <- 0
        } else {
            LL <- matrix(0, N, draws)
            if(length(object@ParObjects$random) == 0L){
                ot <- matrix(0, 1L, J)
            } else ot <- OffTerm(object@ParObjects$random, J=J, N=N)
            LL <- t(myApply(X=LL, MARGIN=2L, FUN=LLdraws, nfact=nfact, lrPars=lrPars, pars=pars, itemloc=itemloc,
                            N=N, grp=grp, prodlist=prodlist, fulldata=fulldata, object=object, J=J,
                            random=object@ParObjects$random, ot=ot, CUSTOM.IND=object@Internals$CUSTOM.IND,
                            lr.random=object@ParObjects$lr.random))
            LL <- exp(LL)
            LL[is.nan(LL)] <- 0
            rwmeans <- rowMeans(LL)
            logLik <- sum(log(rwmeans))
            SElogLik <- sqrt(var(log(rowMeans(LL))) / draws)
        }
        logLikpre <- 0
        if(G2 == 'return'){
            logLikpre <- logLik
            G2 <- TRUE
        }
		data <- object@Data$data
        tabdata <- cbind(object@Data$tabdata, object@Data$Freq[[1L]])
        r <- object@Data$Freq[[1L]]
        expected <- .Call('sumExpected', t(data), tabdata, rwmeans, J)
		tabdata <- cbind(tabdata,expected*N)
        object@Internals$Pl <- expected
        nestpars <- nconstr <- 0L
        for(i in seq_len(length(pars)))
            nestpars <- nestpars + sum(pars[[i]]@est)
        if(length(object@Model$constrain))
            for(i in seq_len(length(object@Model$constrain)))
                nconstr <- nconstr + length(object@Model$constrain[[i]]) - 1L
        nfact <- object@Model$nfact - length(prodlist)
        Fit <- object@Fit
		if(G2){
			if(any(is.na(data))){
			    Fit$G2 <- NaN
			} else {
                pick <- r != 0L
                r <- r[pick]
                expected <- expected[pick]
				G2 <- 2 * sum(r*log(r/(sum(r)*expected)))
				Fit$G2 <- G2
			}
		}
		Fit$logLik <- logLik
        if(logLikpre < 0)
            Fit$logLik <- logLikpre
		Fit$SElogLik <- SElogLik
		LP <- 0
		if(length(lrPars))
		    if(lrPars@any.prior)
		        LP <- LL.Priors(x=lrPars, LL=LP)
		if(length(object@ParObjects$random))
		    for(i in seq_len(length(object@ParObjects$random)))
		        if(object@ParObjects$random[[i]]@any.prior)
		            LP <- LL.Priors(x=object@ParObjects$random[[i]], LL=LP)
		for(i in seq_len(length(pars)))
		    if(pars[[i]]@any.prior)
		        LP <- LL.Priors(x=pars[[i]], LL=LP)
		Fit$logPrior <- unname(LP)
		object@Fit <- Fit
		return(object)
	}
)

setMethod(
    f = "calcLogLik",
    signature = signature(object = 'MixedClass'),
    definition = function(object, draws = 5000)
    {
        class(object) <- 'SingleGroupClass'
        ret <- calcLogLik(object, draws=draws, G2=FALSE, lrPars=object@Model$lrPars)
        class(ret) <- 'MixedClass'
        return(ret)

    }
)

# log-likelihood of each person by numerical integration, for models with at most three latent
# dimensions (one with latent regression effects). Returns NULL when Monte Carlo integration is
# required instead
quad_logLik <- function(pars, fulldata, grp, prodlist, itemloc, CUSTOM.IND, lrPars, random){
    nfact <- length(grp$gmeans)
    if(nfact > (if(length(lrPars)) 1L else 3L) || length(random) ||
       any(vapply(pars[-length(pars)], function(x) x@nfixedeffects > 0, logical(1L)) |
           seq_along(pars[-length(pars)]) %in% crm_cont_ind(pars))) return(NULL)
    N <- nrow(fulldata)
    if(length(lrPars)){
        # person-specific prior means on a grid covering all of them
        mus <- lrPars@mus[, 1L]
        s <- sqrt(grp$gcov[1L, 1L])
        if(s < 1e-4) return(NULL)
        Theta <- matrix(seq(min(mus) - 6 * s, max(mus) + 6 * s,
                            length.out=201L + ceiling(17 * diff(range(mus)) / s)))
        prior <- outer(mus, Theta[, 1L], function(m, t) dnorm(t, m, s))
        prior <- prior / rowSums(prior)
    } else {
        # nodes for independent N(0,1) variables, rotated and scaled to the latent distribution
        Theta <- thetaComb(seq(-6, 6, length.out=c(201L, 61L, 31L)[nfact]), nfact)
        prior <- exp(rowSums(dnorm(Theta, log=TRUE)))
        prior <- prior / sum(prior)
        ev <- eigen(grp$gcov, symmetric=TRUE)
        root <- ev$vectors %*% (sqrt(pmax(ev$values, 0)) * t(ev$vectors))
        Theta <- sweep(Theta %*% root, 2L, grp$gmeans, '+')
    }
    if(length(prodlist))
        Theta <- prodterms(Theta, prodlist)
    rlist <- Estep.mirt(pars=pars, tabdata=fulldata, freq=rep(1, N), Theta=Theta, prior=prior,
                        itemloc=itemloc, CUSTOM.IND=CUSTOM.IND, wmiss=rep(1, N),
                        full=length(lrPars) > 0L, omp_threads=1L, Etable=FALSE)
    logExpected(rlist)
}
