# Hierarchical priors: the mean or SD of a norm or lnorm PRIOR may be a named
# hyperparameter declared in HYPER = ..., and estimated with the items.
#
# A hyper object is a list with two data.frames:
#   pars:  one row per hyperparameter (name, role 'mean' or 'sd', value, est, bounds,
#          hyperprior type and its two values)
#   links: one row per item parameter that uses a hyperparameter (group, item, index of
#          the parameter within the item, slot 1 = prior mean or 2 = prior SD, family).
#          Parameters constrained to be equal are one parameter, with one row
#
# Within an EM cycle each item sees an ordinary numeric prior. After each M-step the
# hyperparameters are updated given the item parameters and written into the items'
# prior_1/prior_2 slots:
#   means: the conditional mode (precision weighted average, optionally with a normal
#          hyperprior), so the cycle is an ECM step
#   SDs:   the marginal (empirical Bayes) EM update
#              sigma^2 = (sum_k [(z_k - mu_k)^2 + V_k] + 2 beta) / (K + 2 alpha + 2)
#          where z_k are the item parameters on the prior's scale (log scale for lnorm),
#          V_k their posterior variances from the item Hessian (summed over the items that
#          are connected by equality constraints), and (alpha, beta) the
#          shape and scale of an inverse-gamma hyperprior on sigma^2 (alpha = -1, beta = 0
#          when there is none). The joint mode of sigma is at 0, so it is not used.

hyper_class_name <- function() 'HyperPars'

# Build the hyper object from the PRIOR and HYPER rows of a model (after
# buildModelSyntax()), and fill the starting values into the items. Returns NULL when
# the model has no hyperparameters.
init_hyper <- function(model, PrepList, groupNames){
    if(is.numeric(model) || !any(model$x[, 1L] == 'HYPER')) return(NULL)
    nitems <- length(PrepList[[1L]]$pars) - 1L
    groupNames <- as.character(groupNames)
    decl <- list()
    for(row in which(model$x[, 1L] == 'HYPER'))
        decl <- c(decl, syntax_parse_keyword('HYPER', model$x[row, 2L]))
    links <- list()
    for(row in which(model$x[, 1L] == 'PRIOR')){
        groupsPicked <- strsplit(model$x[row, 'OptionalGroups'], split=',')[[1L]]
        groupsPicked <- which(groupNames %in% groupsPicked)
        for(e in syntax_parse_keyword('PRIOR', model$x[row, 2L])){
            h <- syntax_prior_hypers(e)
            if(all(is.na(h))) next
            pick <- syntax_expand_items(e$items, nitems, 'PRIOR')
            for(g in groupsPicked){
                for(i in pick){
                    idx <- which(names(PrepList[[g]]$pars[[i]]@est) == e$parname)
                    # as with other priors, fixed parameters are not included
                    if(!is(PrepList[[g]]$pars[[i]], 'GroupPars') &&
                       !any(PrepList[[g]]$pars[[i]]@est[idx])) next
                    for(j in which(!is.na(h)))
                        links[[length(links) + 1L]] <-
                            data.frame(name=h[j], group=g, item=i, parname=e$parname, index=idx,
                                       slot=j, family=e$prior, stringsAsFactors=FALSE)
                }
            }
        }
    }
    links <- do.call(rbind, links)
    nms <- vapply(decl, function(e) e$name, character(1L))
    if(!all(nms %in% links$name))
        stop('HYPER = ... hyperparameter \'', setdiff(nms, links$name)[1L],
             '\' is not used in the PRIOR of any freely estimated parameter', call.=FALSE)
    role <- ifelse(nms %in% links$name[links$slot == 1L], 'mean', 'sd')
    ptype <- vapply(decl, function(e) e$prior, character(1L))
    h1 <- vapply(decl, function(e) if(e$prior == 'none') NA_real_
                 else as.numeric(e[[mirt.model_prior_formals('HYPER')[[e$prior]][1L]]]), numeric(1L))
    h2 <- vapply(decl, function(e) if(e$prior == 'none') NA_real_
                 else as.numeric(e[[mirt.model_prior_formals('HYPER')[[e$prior]][2L]]]), numeric(1L))
    if(any(ptype == 'norm' & !(h2 > 0)) || any(ptype == 'invgamma' & !(h1 > 0 & h2 > 0)))
        stop('HYPER = ... hyperprior values must be positive (sd for norm; shape and scale for invgamma)',
             call.=FALSE)
    pars <- data.frame(name=nms, role=role, value=NA_real_, est=TRUE,
                       lbound=ifelse(role == 'sd', 0, -Inf), ubound=Inf,
                       prior.type=ptype, prior_1=h1, prior_2=h2, stringsAsFactors=FALSE)
    hyper <- list(pars=pars, links=links)
    class(hyper) <- 'mirt_hyper'
    # starting values: means at the average of their members' starting values (on the
    # prior's scale); SDs at a default for the parameter type
    for(k in which(pars$role == 'mean')){
        z <- hyper_member_z(hyper, PrepList_pars(PrepList), name=pars$name[k])
        hyper$pars$value[k] <- if(all(is.finite(z))) mean(z) else 0
    }
    for(k in which(pars$role == 'sd')){
        lk <- links[links$name == pars$name[k], , drop=FALSE][1L, ]
        hyper$pars$value[k] <- if(lk$family == 'lnorm') .5
            else if(lk$parname %in% c('g', 'u')) 1 else 1.5
    }
    hyper
}

PrepList_pars <- function(PrepList) lapply(PrepList, function(x) x$pars)

# item parameters linked to a hyperparameter, on the prior's scale
hyper_member_z <- function(hyper, pars, name){
    lk <- hyper$links[hyper$links$name == name, , drop=FALSE]
    z <- numeric(nrow(lk))
    for(m in seq_len(nrow(lk))){
        val <- pars[[lk$group[m]]][[lk$item[m]]]@par[lk$index[m]]
        z[m] <- if(lk$family[m] == 'lnorm') log(max(val, 1e-10)) else val
    }
    z
}

# write the current hyperparameter values into the linked prior slots
apply_hyper <- function(hyper, pars){
    if(is.null(hyper)) return(pars)
    vals <- setNames(hyper$pars$value, hyper$pars$name)
    lk <- hyper$links
    for(m in seq_len(nrow(lk))){
        x <- pars[[lk$group[m]]][[lk$item[m]]]
        if(lk$slot[m] == 1L) x@prior_1[lk$index[m]] <- vals[[lk$name[m]]]
        else x@prior_2[lk$index[m]] <- vals[[lk$name[m]]]
        pars[[lk$group[m]]][[lk$item[m]]] <- x
    }
    pars
}

apply_hyper_PrepList <- function(hyper, PrepList){
    if(is.null(hyper)) return(PrepList)
    pars <- apply_hyper(hyper, PrepList_pars(PrepList))
    # The links are taken from the syntax, while a supplied table lists no prior for parameters
    # that were constrained in a previous model but are free in this one (e.g., in DIF())
    lk <- hyper$links
    for(m in seq_len(nrow(lk))){
        x <- pars[[lk$group[m]]][[lk$item[m]]]
        x@prior.type[lk$index[m]] <- if(lk$family[m] == 'lnorm') 2L else 1L
        x@any.prior <- TRUE
        pars[[lk$group[m]]][[lk$item[m]]] <- x
    }
    for(g in seq_along(PrepList)) PrepList[[g]]$pars <- pars[[g]]
    PrepList
}

hyper_values <- function(hyper){
    if(is.null(hyper)) return(numeric(0L))
    setNames(hyper$pars$value, hyper$pars$name)
}

# hyperparameters on an unbounded scale (log for SDs), used by the EM acceleration
hyper_scale <- function(hyper){
    v <- hyper$pars$value
    sd <- hyper$pars$role == 'sd'
    v[sd] <- log(v[sd])
    v
}

hyper_rescale <- function(hyper, x){
    est <- hyper$pars$est
    sd <- hyper$pars$role == 'sd'
    x[sd] <- exp(x[sd])
    hyper$pars$value[est] <- pmin(pmax(x[est], hyper$pars$lbound[est]), hyper$pars$ubound[est])
    hyper
}

# log density of the hyperpriors (added to the reported log-posterior)
hyper_logprior <- function(hyper){
    if(is.null(hyper)) return(0)
    p <- hyper$pars
    ret <- 0
    for(k in seq_len(nrow(p))){
        if(p$prior.type[k] == 'norm'){
            ret <- ret + dnorm(p$value[k], p$prior_1[k], p$prior_2[k], log=TRUE)
        } else if(p$prior.type[k] == 'invgamma'){
            a <- p$prior_1[k]; b <- p$prior_2[k]; s2 <- p$value[k]^2
            ret <- ret + a * log(b) - lgamma(a) - (a + 1) * log(s2) - b / s2
        }
    }
    ret
}

# Items connected by equality constraints share parameters, so the posterior variances of
# their parameters come from their joint Hessian. Returns one element per set of connected
# items that contains a parameter linked to an estimated prior SD:
#   items: matrix with the group and item locations
#   pos:   location of each item's parameters in the joint Hessian
#   Tmat:  the joint item parameters as a function of the unique, freely estimated ones
#   links: rows of hyper$links, and their location in the joint Hessian
hyper_blocks <- function(hyper, pars, constrain, nconstrain = NULL){
    if(!hyper_has_est_sd(hyper)) return(NULL)
    lk <- hyper$links
    sds <- hyper$pars$name[hyper$pars$role == 'sd' & hyper$pars$est]
    lk_rows <- which(lk$name %in% sds)
    J <- length(pars[[1L]]) - 1L
    loc <- parnum_locations(pars)
    est <- unlist(lapply(unlist(pars), function(x) x@est))
    keep <- loc[, 'item'] <= J
    loc <- loc[keep, , drop=FALSE]; est <- est[keep]
    node <- (loc[, 'group'] - 1L) * J + loc[, 'item']
    # each parameter equals sgn times the first member of its set
    first <- seq_len(nrow(loc)); sgn <- rep(1, nrow(loc))
    for(set in constrain){
        pick <- match(set, loc[, 'parnum'])
        if(!anyNA(pick)) first[pick] <- pick[1L]
    }
    for(set in nconstrain){
        pick <- match(set, loc[, 'parnum'])
        if(anyNA(pick)) next
        first[pick[2L]] <- first[pick[1L]]; sgn[pick[2L]] <- -sgn[pick[1L]]
    }
    block <- seq_len(length(pars) * J)
    for(k in which(first != seq_along(first))){
        b <- block[c(node[k], node[first[k]])]
        if(b[1L] != b[2L]) block[block == b[1L]] <- b[2L]
    }
    lk_node <- (lk$group - 1L) * J + lk$item
    lk_rows <- lk_rows[lk$item[lk_rows] <= J]
    lapply(unique(block[lk_node[lk_rows]]), function(b){
        nodes <- which(block == b)
        rows <- which(node %in% nodes)
        free <- unique(first[rows][est[rows]])
        Tmat <- matrix(0, length(rows), length(free))
        pick <- which(est[rows])
        Tmat[cbind(pick, match(first[rows][pick], free))] <- sgn[rows][pick]
        links <- lk_rows[block[lk_node[lk_rows]] == b]
        list(items=cbind(group=(nodes - 1L) %/% J + 1L, item=(nodes - 1L) %% J + 1L),
             pos=lapply(nodes, function(n) which(node[rows] == n)), Tmat=Tmat, links=links,
             links_pos=vapply(links, function(m)
                 which(node[rows] == lk_node[m] & loc[rows, 'index'] == lk$index[m]), integer(1L)))
    })
}

# posterior variances of the parameters linked to one hyperparameter (on the prior's scale),
# from the items' Hessians with the expected counts of the last E-step
hyper_member_V <- function(hyper, name, blocks, pars, gTheta, DERIV){
    lk <- hyper$links
    V <- numeric(nrow(lk))
    for(b in blocks){
        whc <- which(lk$name[b$links] == name)
        if(!length(whc)) next
        n <- nrow(b$Tmat)
        H <- matrix(0, n, n)
        ok <- TRUE
        for(k in seq_len(nrow(b$items))){
            g <- b$items[k, 'group']; i <- b$items[k, 'item']
            x <- pars[[g]][[i]]
            Theta <- gTheta[[g]]
            if(x@nfixedeffects > 0)
                Theta <- cbind(x@fixed.design[rep(1L, nrow(Theta)), , drop=FALSE], Theta)
            h <- try(DERIV[[g]][[i]](x=x, Theta=Theta, estHess=TRUE)$hess, silent=TRUE)
            if(is(h, 'try-error')){
                ok <- FALSE
                break
            }
            H[b$pos[[k]], b$pos[[k]]] <- h
        }
        if(!ok) next
        info <- -crossprod(b$Tmat, H %*% b$Tmat)
        inv <- try(solve(info), silent=TRUE)
        for(w in whc){
            m <- b$links[w]
            tt <- b$Tmat[b$links_pos[w], ]
            if(all(tt == 0)) next # fixed
            v <- if(!is(inv, 'try-error')) sum(tt * (inv %*% tt)) else NA
            if(!is.finite(v) || v <= 0){
                v <- sum(tt * (info %*% tt))
                v <- if(v > 0) 1 / v else 0
            }
            if(lk$family[m] == 'lnorm')
                v <- v / max(pars[[lk$group[m]]][[lk$item[m]]]@par[lk$index[m]], 1e-10)^2
            V[m] <- v
        }
    }
    V[lk$name == name]
}

# one conditional update of all estimated hyperparameters (means first, then SDs)
update_hyper <- function(hyper, pars, gTheta, DERIV, blocks){
    p <- hyper$pars
    for(k in which(p$role == 'mean' & p$est)){
        lk <- hyper$links[hyper$links$name == p$name[k], , drop=FALSE]
        z <- hyper_member_z(hyper, pars, p$name[k])
        s2 <- vapply(seq_len(nrow(lk)), function(m)
            pars[[lk$group[m]]][[lk$item[m]]]@prior_2[lk$index[m]], numeric(1L))^2
        num <- sum(z / s2); den <- sum(1 / s2)
        if(p$prior.type[k] == 'norm'){
            num <- num + p$prior_1[k] / p$prior_2[k]^2
            den <- den + 1 / p$prior_2[k]^2
        }
        hyper$pars$value[k] <- num / den
        pars <- apply_hyper(hyper, pars)
    }
    for(k in which(p$role == 'sd' & p$est)){
        lk <- hyper$links[hyper$links$name == p$name[k], , drop=FALSE]
        z <- hyper_member_z(hyper, pars, p$name[k])
        mu <- vapply(seq_len(nrow(lk)), function(m)
            pars[[lk$group[m]]][[lk$item[m]]]@prior_1[lk$index[m]], numeric(1L))
        V <- hyper_member_V(hyper, p$name[k], blocks=blocks, pars=pars, gTheta=gTheta, DERIV=DERIV)
        a <- -1; b <- 0
        if(p$prior.type[k] == 'invgamma'){
            a <- p$prior_1[k]; b <- p$prior_2[k]
        }
        s2 <- (sum((z - mu)^2 + V) + 2 * b) / (length(z) + 2 * a + 2)
        hyper$pars$value[k] <- sqrt(max(s2, 1e-8))
        pars <- apply_hyper(hyper, pars)
    }
    list(hyper=hyper, pars=pars)
}

hyper_has_est_sd <- function(hyper)
    !is.null(hyper) && any(hyper$pars$role == 'sd' & hyper$pars$est)

# An estimated prior SD near 0 means the linked parameters vary no more than their
# sampling error suggests; the marginal estimate is then at (or moving slowly toward) its
# boundary of 0
hyper_check_boundary <- function(hyper, tol = .02){
    if(!hyper_has_est_sd(hyper)) return(invisible(TRUE))
    p <- hyper$pars
    pick <- p$role == 'sd' & p$est & p$value < tol & p$prior.type != 'invgamma'
    if(any(pick))
        warning(sprintf(paste0("Estimated prior SD '%s' is close to 0 (%.4f), so the linked ",
                               "parameters vary no more than their sampling error suggests and ",
                               "the estimate may be at its boundary of 0. Consider fixing it or ",
                               "using an invgamma hyperprior"),
                        p$name[pick][1L], p$value[pick][1L]), call.=FALSE)
    invisible(TRUE)
}

# errors for settings that do not support hierarchical priors (yet)
hyper_check_method <- function(hyper, method, dentype){
    if(is.null(hyper)) return(invisible(TRUE))
    if(!(method %in% c('EM', 'QMCEM', 'MCEM', 'AQEM')))
        stop('Hierarchical priors (HYPER = ...) are only supported for method = \'EM\', \'QMCEM\', \'MCEM\', or \'AQEM\'',
             call.=FALSE)
    if(dentype == 'mixture')
        stop('Hierarchical priors (HYPER = ...) are not supported for mixture models', call.=FALSE)
    invisible(TRUE)
}

# Parameters constrained to be equal are one parameter with one prior (see
# resetPriorConstrain()), so they are linked to the hyperparameters once
hyper_constrain <- function(hyper, pars, constrain, nconstrain = NULL){
    if(is.null(hyper)) return(NULL)
    lk <- hyper$links
    lk_parnum <- function(lk) vapply(seq_len(nrow(lk)), function(m)
        as.integer(pars[[lk$group[m]]][[lk$item[m]]]@parnum[lk$index[m]]), integer(1L))
    pn <- lk_parnum(lk)
    drop <- logical(nrow(lk))
    for(set in constrain_priors(pars, constrain)){
        source <- pn == set$source[['parnum']]
        drop[pn %in% c(set$first[['parnum']], set$rest[, 'parnum']) & !source] <- TRUE
        lk$group[source] <- set$first[['group']]
        lk$item[source] <- set$first[['item']]
        lk$index[source] <- set$first[['index']]
        lk$parname[source] <- pars[[set$first[['group']]]][[set$first[['item']]]]@parnames[set$first[['index']]]
    }
    lk <- lk[!drop, , drop=FALSE]
    rownames(lk) <- NULL
    unused <- setdiff(hyper$pars$name, lk$name)
    if(length(unused))
        stop(sprintf(paste0("HYPER = ... hyperparameter '%s' is not used, as all of its parameters are ",
                            "constrained to be equal to parameters with other priors. Use the same ",
                            "hyperparameter for parameters that are constrained to be equal"),
                     unused[1L]), call.=FALSE)
    pn <- lk_parnum(lk)
    for(set in nconstrain)
        if(all(set %in% pn))
            stop('Parameters in nconstrain cannot both have hierarchical priors (HYPER = ...); use the prior for one of the two',
                 call.=FALSE)
    hyper$links <- lk
    hyper
}

# rows of a pars = 'values' table for the hyperparameters
hyper_values_rows <- function(hyper, parnum_start){
    p <- hyper$pars
    data.frame(group='all', item='HYPER', class=hyper_class_name(), parname=p$name,
               parnum=as.integer(parnum_start + seq_len(nrow(p)) - 1L),
               value=p$value, lbound=p$lbound, ubound=p$ubound, est=p$est,
               const='none', nconst='none', prior.type=p$prior.type,
               prior_1=p$prior_1, prior_2=p$prior_2, stringsAsFactors=FALSE)
}

# Add the hyperparameter rows, and the prior_1_hyper/prior_2_hyper columns naming the
# hyperparameter used by each item row, to a pars = 'values' table. The item rows are
# matched by group, item location, and parameter location.
add_hyper_values <- function(ret, hyper, groupNames, itemnames){
    if(is.null(hyper)) return(ret)
    ret$prior_1_hyper <- ret$prior_2_hyper <- NA_character_
    lk <- hyper$links
    for(m in seq_len(nrow(lk))){
        rows <- which(ret$group == groupNames[lk$group[m]] &
                          ret$item == c(itemnames, 'GROUP')[lk$item[m]])
        r <- rows[lk$index[m]]
        if(lk$slot[m] == 1L) ret$prior_1_hyper[r] <- lk$name[m]
        else ret$prior_2_hyper[r] <- lk$name[m]
    }
    ret <- ret[, c(setdiff(colnames(ret), c('prior_1_hyper', 'prior_2_hyper')),
                   'prior_1_hyper', 'prior_2_hyper')]
    hrows <- hyper_values_rows(hyper, max(ret$parnum) + 1L)
    hrows$prior_1_hyper <- hrows$prior_2_hyper <- NA_character_
    att <- attributes(ret)
    ret <- rbind(as.data.frame(ret), hrows[, colnames(ret)])
    rownames(ret) <- NULL
    ret <- as.mirt_values(ret)
    attr(ret, 'itemtype') <- att$itemtype
    ret
}

# Split the hyperparameter rows (and columns) from a supplied pars data.frame, and update
# the hyper object from them
split_hyper_values <- function(pars, hyper){
    is_hyper <- pars$class == hyper_class_name()
    if(any(is_hyper) && is.null(hyper))
        stop('pars input contains HYPER rows, but the model does not declare HYPER = ...', call.=FALSE)
    if(!is.null(hyper)){
        hp <- pars[is_hyper, , drop=FALSE]
        if(nrow(hp) != nrow(hyper$pars) || !all(hp$parname == hyper$pars$name))
            stop('HYPER rows in pars do not match the HYPER = ... declarations of the model',
                 call.=FALSE)
        if(!all(hp$prior.type %in% c('none', 'norm', 'invgamma')))
            stop('prior.type of HYPER rows in pars must be none, norm, or invgamma', call.=FALSE)
        hyper$pars$value <- as.numeric(hp$value)
        hyper$pars$est <- as.logical(hp$est)
        hyper$pars$lbound <- hp$lbound
        hyper$pars$ubound <- hp$ubound
        hyper$pars$prior.type <- hp$prior.type
        hyper$pars$prior_1 <- hp$prior_1
        hyper$pars$prior_2 <- hp$prior_2
        if(any(hyper$pars$role == 'sd' & !(hyper$pars$value > 0)))
            stop('HYPER rows in pars: values of prior SDs must be positive', call.=FALSE)
    }
    att <- attributes(pars)
    pars <- pars[!is_hyper, setdiff(colnames(pars), c('prior_1_hyper', 'prior_2_hyper')),
                 drop=FALSE]
    rownames(pars) <- NULL
    pars <- as.mirt_values(as.data.frame(pars))
    attr(pars, 'itemtype') <- att$itemtype
    list(pars=pars, hyper=hyper)
}
