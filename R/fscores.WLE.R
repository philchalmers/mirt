# Weighted likelihood estimates (Warm, 1989) for all persons at once. With l the log-likelihood
# and I the expected test information, the estimates solve
#
#   dl/dtheta_r + 1/2 * sum_st( [I^-1]_st * J_rst ) = 0,
#   J_rst = sum_items sum_k( dP_k/dtheta_r * d^2 P_k/(dtheta_s dtheta_t) / P_k )
#
# which removes the first-order bias of the ML estimates (Warm, 1989, for dichotomous items;
# Samejima, 1993, for polytomous items; Firth, 1993, and Wang, 2015, for several traits). The second
# term equals the gradient of log(det(I))/2 for some models (e.g., 2PL, graded, gpcm, nominal; Magis
# and Raiche, 2012; Magis, 2015), but not for others (e.g., 3PL, product terms), so in general there
# is no simple function to maximize and the equations are solved directly.

# derivatives of the category probabilities with respect to the latent traits (list with one
# nrow(Theta) x ncat matrix per trait), where Theta does not contain the product terms
WLE_dP <- function(x, Theta, prodlist){
    nfact <- ncol(Theta)
    ThetaFull <- if(length(prodlist)) prodterms(Theta, prodlist) else Theta
    nfixed <- if(length(x@nfixedeffects)) x@nfixedeffects else 0L
    X <- if(nfixed > 0L)
        cbind(x@fixed.design[rep(1L, nrow(Theta)), , drop=FALSE], ThetaFull) else ThetaFull
    deriv <- NULL
    dP <- if(is(x, 'custom') || !existsMethod('DerivTheta', signature(class(x), 'matrix'))){
        # no analytic derivatives; use central differences for all rows at once
        lapply(seq_len(ncol(ThetaFull)), function(r, h = 1e-3){
            trace <- function(by){
                X[ ,nfixed + r] <- X[ ,nfixed + r] + by
                ProbTrace(x, X)
            }
            unname(8 * (trace(h) - trace(-h)) - (trace(2*h) - trace(-2*h))) / (12*h)
        })
    } else {
        deriv <- DerivTheta(x, X)
        grad <- deriv$grad
        lapply(seq_len(ncol(ThetaFull)), function(r)
            do.call(cbind, lapply(grad, function(dk) dk[ ,nfixed + r])))
    }
    ret <- dP[seq_len(nfact)]
    # second derivatives, if they are already available
    if(ncol(ThetaFull) == 1L && !is.null(deriv))
        attr(ret, 'd2P') <- list(list(do.call(cbind, lapply(deriv$hess, function(dk) dk[ ,nfixed + 1L]))))
    # chain rule for the product terms
    for(p in seq_along(prodlist)){
        terms <- prodlist[[p]]
        for(j in seq_along(terms)){
            others <- Theta[ ,terms[-j], drop=FALSE]
            mult <- if(ncol(others)) apply(others, 1L, prod) else 1
            ret[[terms[j]]] <- ret[[terms[j]]] + mult * dP[[nfact + p]]
        }
    }
    ret
}

# left-hand side of the equations above for the persons in idx (N x nfact), and the test
# information (N x nfact x nfact). NA is returned where the information matrix is singular
WLE_equations <- function(Theta, idx, pars, tabdata, itemloc, prodlist, CUSTOM.IND,
                          item_weights, h = 1e-4){
    N <- nrow(Theta)
    nfact <- ncol(Theta)
    itemtrace <- computeItemtrace(pars=pars, itemloc=itemloc, CUSTOM.IND=CUSTOM.IND,
                                  Theta=if(length(prodlist)) prodterms(Theta, prodlist) else Theta)
    score <- matrix(0, N, nfact)
    info <- array(0, c(N, nfact, nfact))
    bias <- array(0, c(N, nfact, nfact, nfact))
    for(i in seq_len(length(itemloc) - 1L)){
        ind <- itemloc[i]:(itemloc[i+1L] - 1L)
        dat <- tabdata[idx, ind, drop=FALSE]
        obs <- which(rowSums(dat) > 0)
        # items with a weight of w count as w copies of the item
        w <- item_weights[i]
        if(!length(obs) || w == 0) next
        x <- pars[[i]]
        if(is(x, 'crm')){
            # normal density with a constant variance, for which the J terms are 0
            p <- crm_abalpha(x)
            z <- x@z[idx[obs]]
            score[obs, 1L] <- score[obs, 1L] - w * p[1L]^2 * (Theta[obs, 1L] - p[2L] - z / p[3L])
            info[obs, 1L, 1L] <- info[obs, 1L, 1L] + w * p[1L]^2
            next
        }
        Th <- Theta[obs, , drop=FALSE]
        P <- pmax(itemtrace[obs, ind, drop=FALSE], .Machine$double.xmin)
        dP <- WLE_dP(x, Th, prodlist)
        d2P <- attr(dP, 'd2P')
        if(is.null(d2P)) d2P <- lapply(seq_len(nfact), function(s){
            up <- down <- Th
            up[ ,s] <- up[ ,s] + h
            down[ ,s] <- down[ ,s] - h
            Map(function(u, d) (u - d) / (2*h), WLE_dP(x, up, prodlist), WLE_dP(x, down, prodlist))
        })
        for(r in seq_len(nfact)){
            dlogP <- dP[[r]] / P
            score[obs, r] <- score[obs, r] + w * rowSums(dat[obs, , drop=FALSE] * dlogP)
            for(s in seq_len(nfact)){
                info[obs, r, s] <- info[obs, r, s] + w * rowSums(dlogP * dP[[s]])
                for(t in seq_len(nfact))
                    bias[obs, r, s, t] <- bias[obs, r, s, t] + w * rowSums(dlogP * d2P[[s]][[t]])
            }
        }
    }
    g <- matrix(NA_real_, N, nfact)
    if(nfact == 1L){
        pick <- which(info[ ,1L,1L] > 0)
        g[pick, 1L] <- score[pick, 1L] + bias[pick,1L,1L,1L] / (2 * info[pick,1L,1L])
    } else {
        for(n in seq_len(N)){
            inv <- WLE_solve(matrix(info[n, , ], nfact), diag(nfact))
            if(is.null(inv)) next
            for(r in seq_len(nfact))
                g[n, r] <- score[n, r] + sum(inv * bias[n, r, , ]) / 2
        }
    }
    list(g=g, info=info)
}

# solve(A, b) for a symmetric matrix, or NULL if A is not positive definite
WLE_solve <- function(A, b){
    if(any(!is.finite(A)) || any(diag(A) <= 0)) return(NULL)
    if(length(A) == 1L) return(b / A[1L])
    sds <- sqrt(diag(A)) # scaled, so that the check does not depend on the size of A
    A <- A / outer(sds, sds)
    if(min(eigen(A, symmetric=TRUE, only.values=TRUE)$values) < 1e-10) return(NULL)
    solve(A, b / sds) / sds
}

# Newton-Raphson iterations that start from scores, where steps that move away from a solution are
# halved. Returns one row per person: the estimates, standard errors (from the observed information,
# including the correction term), and a code (1 = converged, 4 = iteration limit reached). If
# return.acov = TRUE the rows contain the asymptotic covariance matrices instead
WLE <- function(scores, pars, tabdata, itemloc, prodlist, CUSTOM.IND, item_weights,
                max_theta, hessian = TRUE, return.acov = FALSE, iterlim = 100L, ...){
    N <- nrow(scores)
    nfact <- ncol(scores)
    fn <- function(Theta, idx)
        WLE_equations(Theta, idx=idx, pars=pars, tabdata=tabdata, itemloc=itemloc,
                      prodlist=prodlist, CUSTOM.IND=CUSTOM.IND, item_weights=item_weights)
    # minus the derivatives of the equations (made symmetric, as they differ slightly from the
    # second derivatives of a function if nfact > 1)
    neg_jacobian <- function(Theta, idx, h = 1e-3){
        ret <- array(0, c(nrow(Theta), nfact, nfact))
        for(s in seq_len(nfact)){
            up <- down <- Theta
            up[ ,s] <- up[ ,s] + h
            down[ ,s] <- down[ ,s] - h
            ret[ , ,s] <- (fn(down, idx)$g - fn(up, idx)$g) / (2*h)
        }
        (ret + aperm(ret, c(1L, 3L, 2L))) / 2
    }
    Theta <- pmax(pmin(unname(as.matrix(scores)), max_theta), -max_theta)
    done <- rowSums(is.na(Theta)) > 0
    code <- ifelse(done, NA, 4)
    g <- matrix(NA_real_, N, nfact)
    info <- array(NA_real_, c(N, nfact, nfact))
    radius <- rep(1, N) # largest step
    idx <- which(!done)
    if(length(idx)){
        tmp <- fn(Theta[idx, , drop=FALSE], idx)
        g[idx, ] <- tmp$g
        info[idx, , ] <- tmp$info
        # no unique estimate, such as when a trait is not measured by the observed responses
        bad <- idx[rowSums(is.na(tmp$g)) > 0]
        Theta[bad, ] <- NA
        done[bad] <- TRUE
        code[bad] <- NA
    }
    for(iter in seq_len(iterlim)){
        idx <- which(!done)
        if(!length(idx)) break
        th <- Theta[idx, , drop=FALSE]
        g0 <- g[idx, , drop=FALSE]
        H <- neg_jacobian(th, idx)
        step <- matrix(0, length(idx), nfact)
        for(n in seq_along(idx)){
            s <- WLE_solve(matrix(H[n, , ], nfact), g0[n, ])
            if(is.null(s)) s <- WLE_solve(matrix(info[idx[n], , ], nfact), g0[n, ])
            step[n, ] <- s * min(1, radius[idx[n]] / sqrt(sum(s^2)), na.rm=TRUE)
        }
        new <- th
        gnew <- g0
        infonew <- info[idx, , , drop=FALSE]
        left <- seq_along(idx)
        for(k in 0L:20L){
            new[left, ] <- pmax(pmin(th[left, ] + step[left, ] / 2^k, max_theta), -max_theta)
            tmp <- fn(new[left, , drop=FALSE], idx[left])
            gnew[left, ] <- tmp$g
            infonew[left, , ] <- tmp$info
            # approximate line integral of the equations along the step
            gain <- rowSums((g0 + gnew) * (new - th))[left] / 2
            left <- left[!is.finite(gain) | gain < -1e-10]
            if(!length(left)) break
        }
        new[left, ] <- th[left, ]
        gnew[left, ] <- g0[left, ]
        infonew[left, , ] <- info[idx[left], , ]
        Theta[idx, ] <- new
        g[idx, ] <- gnew
        info[idx, , ] <- infonew
        # smaller steps after passing a solution, as very steep trace lines can otherwise cause cycles
        past <- which(rowSums(gnew * (new - th)) < 0)
        radius[idx[past]] <- sqrt(rowSums((new - th)[past, , drop=FALSE]^2)) / 2
        conv <- apply(abs(new - th), 1L, max) < 1e-6
        done[idx[conv]] <- TRUE
        code[idx[conv]] <- 1
    }
    vcov <- matrix(NA_real_, N, nfact^2)
    idx <- which(!is.na(code))
    if((hessian || return.acov) && length(idx)){
        H <- neg_jacobian(Theta[idx, , drop=FALSE], idx)
        for(n in seq_along(idx)){
            inv <- WLE_solve(matrix(H[n, , ], nfact), diag(nfact))
            if(!is.null(inv)) vcov[idx[n], ] <- inv
        }
    }
    if(return.acov) return(vcov)
    cbind(Theta, sqrt(vcov[ ,seq(1L, nfact^2, by=nfact + 1L), drop=FALSE]), code, deparse.level=0)
}
