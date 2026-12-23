# Correction of the likelihood-ratio test for sampling weights, or NULL when the models do not
# use sampling weights.
#
# With A the weighted information and B = sum(w^2 * s %*% t(s)), the difference in the
# weighted log-likelihoods is asymptotically a weighted sum of 1-df chi-squares with weights
# lambda, the non-zero eigenvalues of S1 A1^-1 S1' - S0 A0^-1 S0' where S are the weighted
# case-wise scores (cf. Vuong, 1989). Only the traces of this matrix and of its square are needed:
#   scale = sum(lambda) / df            (first-order correction, matches the mean)
#   df    = sum(lambda)^2 / sum(lambda^2)   (second-order correction, matches the variance)
# as in Rao and Scott (1984) and Satorra and Bentler (2001). When all lambda are equal the
# second is the usual df.
sampling_LR <- function(mod0, mod1, s0 = sampling_info(mod0), s1 = sampling_info(mod1)){
    sampling <- vapply(list(mod0, mod1), function(x) isTRUE(x@Data$sampling_weights), logical(1L))
    if(!any(sampling)) return(NULL)
    if(!all(sampling))
        stop('Models with and without sampling weights cannot be compared', call.=FALSE)
    df <- mod0@Fit$df - mod1@Fit$df
    if(is.nan(df)) df <- extract.mirt(mod1, 'nestpars') - extract.mirt(mod0, 'nestpars')
    # design effect of the weights, as used by the fit statistics
    ret <- c(scale=design_effect(unlist(mod0@Data$sw)), df=abs(df))
    if(df == 0) return(ret)
    tr1 <- NaN
    if(!is.null(s0) && !is.null(s1) && ncol(s1$scores) - ncol(s0$scores) == df){
        B0 <- crossprod(s0$scores) %*% s0$bread
        B1 <- crossprod(s1$scores) %*% s1$bread
        B10 <- crossprod(s1$scores, s0$scores)
        tr1 <- (sum(diag(B1)) - sum(diag(B0))) * sign(df)
        tr2 <- sum(B1 * t(B1)) + sum(B0 * t(B0)) -
            2 * sum((s1$bread %*% B10 %*% s0$bread) * B10)
    }
    # the difference can be negative in small samples
    if(!is.finite(tr1) || tr1 <= 0){
        message('The correction of the likelihood-ratio test for the sampling weights could not be ',
                'computed,\nso the design effect of the weights was used instead. ',
                'Fitting the models with\nSE = TRUE may avoid this')
        return(ret)
    }
    ret['scale'] <- tr1 / abs(df)
    if(tr2 > 0) ret['df'] <- min(tr1^2 / tr2, abs(df))
    ret
}

# Weighted case-wise scores (one row per person) from the scores of the response patterns
# with positive weight. Persons with a weight of 0 have scores of 0
person_scores <- function(scores, pick, groups, full, Data){
    key <- function(x) do.call(paste, c(as.data.frame(x), sep='/'))
    ret <- matrix(0, nrow(Data$data), nrow(scores))
    col <- integer(length(pick))
    col[pick] <- seq_len(ncol(scores))
    for(g in groups){
        persons <- if(length(groups) == 1L) seq_len(nrow(Data$data))
            else which(Data$group == Data$groupNames[g])
        w <- Data$sw[[g]]
        size <- if(full) length(w) else length(Data$Freq[[g]])
        ind <- col[seq_len(size)]
        col <- col[-seq_len(size)]
        # identical patterns can be in more than one row when these were not collapsed
        id <- if(full) ind else ind[ind > 0L][match(key(Data$fulldata[[g]]),
                                                    key(Data$tabdatalong[ind > 0L, , drop=FALSE]))]
        use <- w > 0
        ret[persons[use], ] <- w[use] * t(scores[ , id[use], drop=FALSE])
    }
    ret
}

# Inverse of the weighted information and the weighted case-wise scores. Stored when the model
# was fitted with SE = TRUE, and otherwise computed by evaluating the model at its estimates
sampling_info <- function(mod){
    if(!isTRUE(mod@Data$sampling_weights)) return(NULL)
    ret <- mod@Internals$sampling_info
    if(!is.null(ret)) return(ret)
    if(mod@Options$odentype %in% c('discrete', 'mixture')) return(NULL)
    # anova() treats all models as 'SingleGroupClass'
    MG <- mod@Data$ngroups > 1L
    if(MG) class(mod) <- 'MultipleGroupClass'
    args <- refit_settings(mod)
    model <- extract.mirt(mod, 'model')
    # equality constraints are supplied by the 'const' column of the parameter table
    if(is(model, 'mirt.model'))
        model$x <- model$x[!(model$x[ ,1L] %in% c('CONSTRAIN', 'CONSTRAINB')), , drop=FALSE]
    args <- c(list(data=extract.mirt(mod, 'data')), args,
              list(pars=mod2values(mod), TOL=NaN, SE=TRUE, SE.type='Oakes', calcNull=FALSE,
                   verbose=FALSE,
                   technical=list(message=FALSE, warn=FALSE, theta_lim=mod@Internals$theta_lim)))
    if(MG) args$group <- extract.mirt(mod, 'group')
    fun <- if(MG) mirt::multipleGroup else mirt::mirt
    specific <- attr(model, 'specific')
    if(extract.mirt(mod, 'dentype') == 'bfactor' && !is.null(specific)){
        fun <- mirt::bfactor
        args$method <- args$BFACTOR <- NULL # set by bfactor()
        args <- c(args, list(model=specific, model2=model))
    } else args$model <- model
    mod2 <- try(suppressWarnings(suppressMessages(do.call(fun, args))), silent=TRUE)
    if(is(mod2, 'try-error')) return(NULL)
    # settings that could not be recovered give a different likelihood
    if(!isTRUE(all.equal(mod2@Fit$logLik, mod@Fit$logLik, tolerance=1e-5))) return(NULL)
    mod2@Internals$sampling_info
}

# Score (Lagrange multiplier) statistic with the same corrections as sampling_LR(), for a model
# evaluated at the estimates of a constrained model with parameters J %*% theta0. The
# statistic score %*% M %*% score, with M = A^-1 - J (J' A J)^-1 J', is a weighted sum of
# chi-squares whose weights are the non-zero eigenvalues of M B.
# Returns the corrected X2, the scaling factor, and the df for the p-value
sampling_LM <- function(mod, score, J, df){
    info <- mod@Internals$sampling_info
    if(is.null(info))
        stop('Could not compute the correction for the sampling weights', call.=FALSE)
    AJ <- solve(info$bread, J)
    M <- info$bread - if(ncol(J)) J %*% solve(crossprod(J, AJ), t(J)) else 0
    MB <- M %*% crossprod(info$scores)
    tr1 <- sum(diag(MB))
    tr2 <- sum(MB * t(MB))
    scale <- tr1 / df
    c(as.numeric(score %*% M %*% score) / scale, scale, min(tr1^2 / tr2, df))
}
