# Rotated loadings for exploratory models, along with their delta method standard errors
# (used by the summary() and coef() methods). The suppress and verbose arguments only affect
# printing, and are listed so that they are not passed to the rotation function
rotated_solution <- function(object, rotate, Target = NULL, SE = TRUE, suppress = 0,
                             suppress.cor = 0, verbose = TRUE, ...){
    pars <- object@ParObjects$pars
    F <- Lambdas(pars, Names=extract.mirt(object, 'itemnames'))
    colnames(F) <- extract.mirt(object, 'factorNames')
    rotF <- Rotate(F, rotate, Target=Target, ...)
    Phi <- if(rotF$orthogonal) diag(ncol(F)) else rotF$Phi
    colnames(Phi) <- rownames(Phi) <- colnames(F)
    ret <- list(rotF=rotF$loadings, h2=matrix(rowSums(F^2), dimnames=list(NULL, 'h2')), fcor=Phi)
    if(SE)
        ret <- c(ret, SE.Rotate(pars, vcov(object), F=F, rotF=rotF, rotate=rotate,
                                Target=Target, lrPars=object@Model$lrPars, ...))
    ret
}

# Latent means for the rotated slopes (a), given the unrotated slopes (a0)
rotate_means <- function(a, a0, means)
    if(all(means == 0)) means else as.vector(MPinv(a) %*% a0 %*% means)

# Same for the means predicted by a latent regression model
rotate_lrPars <- function(object, a, a0){
    tM <- t(MPinv(a) %*% a0)
    rotate_beta <- function(lrPars){
        if(!.hasSlot(lrPars, 'beta')) return(lrPars)
        beta <- lrPars@beta
        beta[] <- beta %*% tM
        slot(lrPars, 'beta', check=FALSE) <- beta # the class can be missing in object@Model
        pop <- attr(lrPars, 'population')
        if(!is.null(pop)){
            pop$mus <- pop$mus %*% tM
            attr(lrPars, 'population') <- pop
        }
        lrPars
    }
    object@Model$lrPars <- rotate_beta(object@Model$lrPars)
    object@ParObjects$lrPars <- rotate_beta(object@ParObjects$lrPars)
    object
}

# Delta method standard errors for the rotated loadings, factor correlations, slopes, means, and
# latent regression coefficients.
#
# The rotation matrix T depends on the unrotated loadings F, though only implicitly: it is the value
# at which the rotation criterion is stationary, r(T, F) = 0. Differentiating this condition gives
# dT = -(dr/dT)^-1 (dr/dF) dF (Jennrich, 1973), so the rotation is not repeated for each parameter.
# Returns NULL if there is no parameter covariance matrix, or if the condition does not
# determine T (e.g., the rotation did not converge, or many rotations are equally good)
SE.Rotate <- function(pars, acov, F, rotF, rotate, Target = NULL, lrPars = NULL, ...){
    if(!valid_vcov(acov)) return(NULL)
    dots <- list(...)
    F <- unclass(F)
    J <- nrow(F)
    nfact <- ncol(F)
    delta <- 1e-5

    # derivatives of the unrotated loadings, slopes and means, stacked in one vector
    if(!.hasSlot(lrPars, 'beta')) lrPars <- NULL
    dFB <- dUnrotated(pars, acov, nfact, lrPars)
    FB <- c(F, unrotated_slopes(pars, F), unrotated_means(pars[[J + 1L]], lrPars))
    nmeans <- length(FB) - 2*J*nfact
    getF <- function(FB) matrix(FB[seq_len(J*nfact)], J)
    getB <- function(FB) matrix(FB[J*nfact + seq_len(J*nfact)], J)
    getmeans <- function(FB) matrix(FB[-seq_len(2*J*nfact)], ncol=nfact)

    # promax transforms the varimax solution, so there the stationary condition is for varimax
    promax <- rotate == 'promax'
    if(promax){
        T0 <- varimax(F, eps=1e-12)$rotmat
        orthogonal <- TRUE
        normalize <- TRUE
        criterion <- 'varimax'
        dots <- list()
        power <- if(is.null(list(...)$m)) 4 else list(...)$m
    } else {
        T0 <- rotF$Th
        orthogonal <- rotF$orthogonal
        normalize <- if(is.null(dots$normalize)) FALSE else dots$normalize
        criterion <- rotate
    }
    dots[c('normalize', 'Tmat', 'eps', 'maxit', 'randomStarts')] <- NULL

    # T near T0, given the free elements in x
    free <- if(orthogonal) lower.tri(diag(nfact)) else !diag(TRUE, nfact)
    getT <- function(x){
        X <- matrix(0, nfact, nfact)
        X[free] <- x
        if(orthogonal) return(T0 %*% (diag(nfact) + X - t(X)))
        Tmat <- T0 %*% (diag(nfact) + X)
        t(t(Tmat) / sqrt(colSums(Tmat^2)))
    }
    # GPArotation returns the gradient of the criterion (Gq) at the supplied Tmat when eps = Inf
    residual <- function(x, FB){
        Tmat <- getT(x)
        A <- normalize_rows(getF(FB), normalize)
        Gq <- do.call(Rotate, c(list(A, rotate=criterion, Target=Target, Tmat=Tmat,
                                     eps=Inf, maxit=0), dots))$Gq
        if(orthogonal){
            M <- crossprod(A %*% Tmat, Gq)
            return((M - t(M))[free])
        }
        (crossprod(A %*% t(solve(Tmat)), Gq) %*% solve(crossprod(Tmat)))[free]
    }
    # rotated loadings, slopes, factor correlations, and means (signs match those in Rotate())
    output <- function(x, FB){
        Tmat <- getT(x)
        Phi <- diag(nfact)
        if(promax){
            V <- getF(FB) %*% Tmat
            U <- lm.fit(V, V * abs(V)^(power - 1))$coefficients
            U <- U %*% diag(sqrt(diag(solve(crossprod(U)))))
            M <- Tmat %*% U
            Phi <- tcrossprod(solve(U))
        } else if(orthogonal){
            M <- Tmat
        } else {
            M <- t(solve(Tmat))
            Phi <- crossprod(Tmat)
        }
        s <- rotF$signs
        c(getF(FB) %*% M %*% diag(s), getB(FB) %*% M %*% diag(s), diag(s) %*% Phi %*% diag(s),
          getmeans(FB) %*% t(solve(M)) %*% diag(s))
    }
    central <- function(fn, x, dx, FB, dFB)
        (fn(x + delta*dx, FB + delta*dFB) - fn(x - delta*dx, FB - delta*dFB)) / (2*delta)

    q <- sum(free)
    x0 <- numeric(q)
    dr_x <- vapply(seq_len(q), \(i) central(residual, x0, diag(q)[i, ], FB, 0), numeric(q))
    dr_x <- matrix(dr_x, q)
    if(!all(is.finite(dr_x)) || rcond(dr_x) < 1e-7) return(NULL)
    # distance to the stationary point
    if(max(abs(solve(dr_x, residual(x0, FB)))) > .01) return(NULL)
    np <- ncol(dFB)
    dr_F <- matrix(vapply(seq_len(np), \(p) central(residual, x0, x0, FB, dFB[ ,p]), numeric(q)), q)
    dx <- -solve(dr_x, dr_F)
    jac <- vapply(seq_len(np), \(p) central(output, x0, dx[ ,p], FB, dFB[ ,p]),
                  numeric(2*J*nfact + nfact^2 + nmeans))
    vars <- rowSums((jac %*% acov) * jac)
    vars[vars < 0] <- NA
    SEs <- sqrt(vars)
    SE.F <- as.mirt_matrix(matrix(SEs[seq_len(J*nfact)], J,
                                  dimnames=list(rownames(F), paste0('SE.', colnames(F)))))
    SE.a <- matrix(SEs[J*nfact + seq_len(J*nfact)], J)
    SE.fcor <- NULL
    if(!rotF$orthogonal){
        SE.fcor <- matrix(SEs[2*J*nfact + seq_len(nfact^2)], nfact,
                          dimnames=list(colnames(F), colnames(F)))
        diag(SE.fcor) <- NA
        SE.fcor <- as.mirt_matrix(SE.fcor)
    }
    SE.means <- matrix(SEs[-seq_len(2*J*nfact + nfact^2)], ncol=nfact)
    est <- rbind(pars[[J + 1L]]@est[seq_len(nfact)],
                 if(!is.null(lrPars)) matrix(lrPars@est, ncol=nfact))
    SE.means[rowSums(est | getmeans(FB) != 0) == 0, ] <- NA # fixed at 0
    list(SE.F=SE.F, SE.fcor=SE.fcor, SE.a=SE.a, SE.means=SE.means[1L, ],
         SE.betas=SE.means[-1L, , drop=FALSE])
}

# row weights used by the normalize argument in GPArotation
normalize_rows <- function(A, normalize){
    if(is.function(normalize)) normalize <- normalize(A)
    if(is.logical(normalize)){
        if(!normalize) return(A)
        normalize <- sqrt(rowSums(A^2))
        normalize[normalize == 0] <- .Machine$double.eps
    }
    A / as.vector(normalize)
}

# slopes for latent traits with a variance of 1
unrotated_slopes <- function(pars, F)
    F / sqrt(1 - rowSums(F^2)) / Lambdas_scale(pars, nfact=ncol(F)) * 1.702

# means (first row) and latent regression coefficients for latent traits with a variance of 1
unrotated_means <- function(gpars, lrPars = NULL){
    gp <- ExtractGroupPars(gpars)
    ret <- rbind(gp$gmeans, if(!is.null(lrPars)) lrPars@beta)
    t(t(ret) / sqrt(diag(gp$gcov)))
}

# Jacobian of the unrotated loadings, slopes and means with respect to the columns of acov
dUnrotated <- function(pars, acov, nfact, lrPars = NULL){
    J <- length(pars) - 1L
    nbetas <- if(is.null(lrPars)) 0L else nrow(lrPars@beta)
    nmeans <- (1L + nbetas) * nfact
    ret <- matrix(0, 2L*J*nfact + nmeans, ncol(acov))
    nums <- lapply(strsplit(colnames(acov), "\\."), function(x)
        suppressWarnings(as.integer(x[-1L])))
    column <- function(num) which(vapply(nums, function(x) num %in% x, TRUE))[1L]
    rowvals <- function(ipars){
        F <- unclass(Lambdas(ipars, 'dummy'))
        c(F, unrotated_slopes(ipars, F), unrotated_means(ipars[[2L]], lrPars))
    }
    for(i in seq_len(J)){
        ipars <- pars[c(i, J + 1L)]
        rows <- c(i + J*(seq_len(2L*nfact) - 1L), 2L*J*nfact + seq_len(nmeans))
        for(k in 1:2){
            # the means only depend on the group parameters, so are added for the first item only
            if(k == 2L && i > 1L) rows <- rows[seq_len(2L*nfact)]
            for(j in which(ipars[[k]]@est)){
                col <- column(ipars[[k]]@parnum[j])
                if(is.na(col)) next
                delta <- 1e-5 * max(1, abs(ipars[[k]]@par[j]))
                up <- down <- ipars
                up[[k]]@par[j] <- up[[k]]@par[j] + delta
                down[[k]]@par[j] <- down[[k]]@par[j] - delta
                # constrained parameters share a column, so their contributions are added
                ret[rows, col] <- ret[rows, col] + ((rowvals(up) - rowvals(down)) / (2*delta))[seq_along(rows)]
            }
        }
    }
    if(nbetas > 0L){
        sds <- sqrt(diag(ExtractGroupPars(pars[[J + 1L]])$gcov))
        rows <- matrix(2L*J*nfact + seq_len(nmeans), ncol=nfact)[-1L, , drop=FALSE]
        for(j in which(lrPars@est)){
            col <- column(lrPars@parnum[j])
            if(is.na(col)) next
            ret[rows[j], col] <- ret[rows[j], col] + 1 / sds[col(rows)[j]]
        }
    }
    ret
}
