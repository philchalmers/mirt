# Missing information matrix for the Oakes standard errors in one pass over the response
# patterns (see src/missing_info.cpp), instead of two E-steps per parameter in SE.Oakes(). Used
# for models with Gaussian latent traits and category response items, including bfactor() models
# (see missing_info_bfactor()). The derivatives of the log
# trace lines and of the log latent density are numerical, so every itemtype is supported.
# Returns NULL if these are not finite, in which case SE.Oakes() is used
missing_info_onepass <- function(pars, L, est, gTheta, Prior, Data, J, itemloc, CUSTOM.IND,
                                 omp_threads, h, sitems = NULL, prior = NULL,
                                 Priorbetween = NULL){
    ncats <- itemloc[J + 1L] - 1L
    item <- rep(seq_len(J), diff(itemloc))
    info <- matrix(0, ncol(L), ncol(L))
    for(g in seq_along(pars)){
        gpars <- pars[[g]]
        Theta <- gTheta[[g]]
        trace <- function(x)
            computeItemtrace(pars=x, Theta=Theta, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                             omp_threads=omp_threads)
        itemtrace <- trace(gpars)
        npars <- sapply(gpars, function(x) length(x@par))
        # the k-th parameter is moved in all of the items at once
        dlogp <- array(0, c(nrow(Theta), ncats, max(npars[seq_len(J)])))
        for(k in seq_len(dim(dlogp)[3L])){
            items <- which(sapply(gpars[seq_len(J)], function(x) isTRUE(unname(x@est[k]))))
            if(!length(items)) next
            move <- function(d){
                for(i in items) gpars[[i]]@par[k] <- gpars[[i]]@par[k] + d
                trace(gpars)
            }
            cols <- item %in% items
            dlogp[ , cols, k] <- ((move(h) - move(-h)) / (2 * h * itemtrace))[ , cols]
        }
        gp <- gpars[[J + 1L]]
        # with sitems, the general factors followed by a column for each specific factor
        logden <- function(par){
            Thetabetween <- gp@Thetabetween
            theta <- as.vector(gp@theta)
            gp@par <- par
            gp <- ExtractGroupPars(gp)
            if(!is.null(sitems)){
                G <- seq_len(ncol(Thetabetween))
                S <- seq_len(ncol(sitems)) + ncol(Thetabetween)
                return(c(mirt_dmvnorm(Thetabetween, gp$gmeans[G], gp$gcov[G, G, drop=FALSE],
                                      log=TRUE),
                         sapply(S, function(s)
                             dnorm(theta, gp$gmeans[s], sqrt(gp$gcov[s, s]), log=TRUE))))
            }
            mirt_dmvnorm(Theta[ , seq_along(gp$gmeans), drop=FALSE], gp$gmeans, gp$gcov, log=TRUE)
        }
        dlogg <- matrix(0, length(logden(gp@par)), length(gp@par))
        for(k in which(gp@est)){
            d <- replace(numeric(length(gp@par)), k, h)
            dlogg[ , k] <- (logden(gp@par + d) - logden(gp@par - d)) / (2 * h)
        }
        if(any(!is.finite(dlogp)) || any(!is.finite(dlogg))) return(NULL)
        first <- sapply(gpars, function(x) x@parnum[1L])
        cols <- first[1L]:max(gp@parnum)
        first <- as.integer(first - first[1L])
        info[cols, cols] <- if(!is.null(sitems))
            missing_info_bfactor(itemtrace, prior[[g]], Priorbetween[[g]], Data$tabdatalong,
                                 as.numeric(Data$Freq[[g]]), dlogp, item, first, npars, dlogg,
                                 sitems)
        else .Call('missingInfo', itemtrace, Prior[[g]], Data$tabdatalong,
                                  as.numeric(Data$Freq[[g]]), dlogp, item - 1L,
                                  first[seq_len(J)], npars[seq_len(J)], dlogg, first[J + 1L])
    }
    L <- as.matrix(L[ , est, drop=FALSE])
    crossprod(L, info %*% L)
}

# Same quantity as src/missing_info.cpp for one group in a bfactor() model, using the dimension
# reduction. Given the general factors the specific factors are independent, so with s_f the
# scores of the items (and latent variance) of specific factor f, and m the sum of the E(s_f)
# conditional on the general factors (plus the score of their density),
#   Cov(s) = E(m m') - E(m) E(m)' + sum_f E[E(s_f s_f') - E(s_f) E(s_f)']
# where the first and last expectations are over the posterior of the general factors
missing_info_bfactor <- function(itemtrace, prior, Priorbetween, X, r, dlogp, item, first,
                                 npars, dlogg, sitems){
    J <- length(first) - 1L
    nb <- length(Priorbetween)
    nq <- nrow(prior)
    nquad <- nb * nq
    dlogb <- dlogg[seq_len(nb), , drop=FALSE]
    # estimated parameters of the items, and derivatives in nodes x (category, parameter) form
    free <- lapply(seq_len(J), function(i)
        which(apply(dlogp[ , item == i, , drop=FALSE] != 0, 3L, any)))
    gfree <- which(colSums(dlogg != 0) > 0)
    ends <- cumsum(c(lengths(free), length(gfree)))
    index <- split(seq_len(ends[J + 1L]), factor(findInterval(seq_len(ends[J + 1L]) - 1L, ends),
                                                 levels = 0:J))
    factors <- lapply(seq_len(ncol(sitems)), function(f){
        cats <- which(sitems[ , f] == 1L)
        items <- unique(item[cats])
        design <- do.call(rbind, lapply(items, function(i)
            expand.grid(cat=which(item == i), par=seq_along(free[[i]]))))
        its <- item[design$cat]
        d <- vapply(seq_along(its), function(k)
            dlogp[ , design$cat[k], free[[its[k]]][design$par[k]]], numeric(nquad))
        dg <- dlogg[nb + (f - 1L) * nq + seq_len(nq), gfree, drop=FALSE]
        pick <- which(colSums(dg != 0) > 0)
        list(cats=cats, items=items, cat=design$cat, d=d,
             col=vapply(seq_along(its), function(k) index[[its[k]]][design$par[k]], 1L),
             dg=dg[rep(seq_len(nq), each=nb), pick, drop=FALSE], gcol=index[[J + 1L]][pick])
    })
    logtrace <- log(itemtrace)
    P <- ends[J + 1L]
    info <- matrix(0, P, P)
    # patterns are split into blocks to limit the memory
    pats <- which(r > 0)
    size <- max(50, floor(1e7 / (nb * max(nq * length(factors), P))))
    for(block in split(pats, ceiling(seq_along(pats) / size))){
        n <- length(block)
        Y <- X[block, , drop=FALSE]
        # posterior of each specific factor given the general factors, and of the latter
        logpost <- rep(log(Priorbetween), each=n)
        post <- vector('list', length(factors))
        for(f in seq_along(factors)){
            cats <- factors[[f]]$cats
            ll <- tcrossprod(Y[ , cats, drop=FALSE], logtrace[ , cats, drop=FALSE]) +
                rep(log(prior[ , f]), each=n * nb)
            dim(ll) <- c(n * nb, nq)
            mx <- ll[cbind(seq_len(n * nb), max.col(ll, 'first'))]
            ll <- exp(ll - mx)
            sums <- rowSums(ll)
            post[[f]] <- ll / sums
            logpost <- logpost + mx + log(sums)
        }
        dim(logpost) <- c(n, nb)
        between <- exp(logpost - logpost[cbind(seq_len(n), max.col(logpost, 'first'))])
        between <- as.vector(between / rowSums(between))
        w <- r[block] * between
        m <- matrix(0, n * nb, P)
        m[ , index[[J + 1L]]] <- dlogb[rep(seq_len(nb), each=n), gfree]
        for(f in seq_along(factors)){
            fac <- factors[[f]]
            # E(s_f) for each person (rows) and node of the general factors (stacked)
            cols <- unique(fac$col)
            add <- outer(fac$col, cols, '==') + 0
            Yf <- Y[ , fac$cat, drop=FALSE]
            mf <- matrix(0, n * nb, length(cols))
            for(b in seq_len(nb)){
                rows <- seq_len(n) + (b - 1L) * n
                mf[rows, ] <- ((post[[f]][rows, , drop=FALSE] %*%
                    fac$d[b + nb * (seq_len(nq) - 1L), , drop=FALSE]) * Yf) %*% add
            }
            cols <- c(cols, fac$gcol)
            mf <- cbind(mf, post[[f]] %*% fac$dg[1L + nb * (seq_len(nq) - 1L), , drop=FALSE])
            m[ , cols] <- m[ , cols] + mf
            info[cols, cols] <- info[cols, cols] - crossprod(mf * sqrt(w))

            # E(s_f s_f') from the expected number of persons in each pair of categories
            joint <- w * post[[f]]
            dim(joint) <- c(n, nquad)
            resp <- sapply(fac$items, function(i) as.vector(Y[ , item == i, drop=FALSE] %*%
                                                                which(item == i)))
            resp <- matrix(resp, n)
            for(i in seq_along(fac$items)){
                for(j in seq_len(i)){
                    pick <- resp[ , i] > 0 & resp[ , j] > 0
                    if(!any(pick)) next
                    code <- (resp[pick, i] - 1) * length(item) + resp[pick, j] - 1
                    tab <- rowsum(joint[pick, , drop=FALSE], code, reorder=FALSE)
                    code <- unique(code)
                    derivs <- function(k, cat)
                        matrix(aperm(dlogp[ , cat, free[[k]], drop=FALSE], c(2L, 1L, 3L)),
                               length(tab))
                    di <- derivs(fac$items[i], code %/% length(item) + 1) * as.vector(tab)
                    dj <- derivs(fac$items[j], code %% length(item) + 1)
                    ci <- index[[fac$items[i]]]
                    cj <- index[[fac$items[j]]]
                    val <- crossprod(di, dj)
                    info[ci, cj] <- info[ci, cj] + val
                    if(i != j) info[cj, ci] <- info[cj, ci] + t(val)
                    else if(length(fac$gcol)){
                        val <- crossprod(di, fac$dg[rep(seq_len(nquad), each=nrow(tab)), ])
                        info[ci, fac$gcol] <- info[ci, fac$gcol] + val
                        info[fac$gcol, ci] <- info[fac$gcol, ci] + t(val)
                    }
                }
            }
            info[fac$gcol, fac$gcol] <- info[fac$gcol, fac$gcol] +
                crossprod(fac$dg * colSums(joint), fac$dg)
        }
        info <- info + crossprod(m * sqrt(w)) -
            crossprod(rowsum(m * between, rep(seq_len(n), nb)) * sqrt(r[block]))
    }
    ret <- matrix(0, first[J + 1L] + ncol(dlogg), first[J + 1L] + ncol(dlogg))
    cols <- c(unlist(Map('+', first[seq_len(J)], free)), first[J + 1L] + gfree)
    ret[cols, cols] <- info
    ret
}
