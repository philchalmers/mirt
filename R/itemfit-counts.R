# Helpers for itemfit() with count items (binomial trials, inverse binomial, Poisson, negative
# binomial, and Conway-Maxwell-Poisson). These have many possible responses, several of which are
# typically rare or unobserved

has_raw_counts <- function(x)
    any(extract.mirt(x, 'itemtype') %in% raw_count_itemtypes())

# Number of unique observed responses equals the number of categories? Count items do not need to
# have every count observed
all_categories_observed <- function(dat, K, itemtype){
    Kobs <- apply(dat, 2L, function(x) length(unique(na.omit(x))))
    all((K == Kobs)[!(rep_len(itemtype, length(K)) %in% raw_count_itemtypes())])
}

# Number of categories for the count items when refitting the model to parametric bootstrap data, where
# the largest count will often differ. Binomial trials items keep their number of trials and inverse
# binomial items their cap, while the unbounded counts can grow
boot_customK <- function(mod, dat){
    K <- extract.mirt(mod, 'K')
    itemtype <- extract.mirt(mod, 'itemtype')
    itemnames <- extract.mirt(mod, 'itemnames')
    args <- extract.mirt(mod, 'item_args')
    for(i in which(itemtype == 'ibm')){
        cap <- ibm_cap(args[[itemnames[i]]], itemnames[i])
        K[i] <- max(K[i], min(max(dat[,i], na.rm=TRUE) + 2, cap + 1))
    }
    K
}

# Models with unbounded counts store the counts up to the largest one observed, followed by the
# tail probability. For S-X2 the exact distribution of the total scores up to the largest one
# observed (smax) is required, so the counts are extended until the tail is impossible given
# these totals, or (to save computations) has a negligible probability
extend_count_items <- function(x, smax, tol = 1e-15){
    nitems <- extract.mirt(x, 'nitems')
    mixture <- is(x, 'MixtureClass')
    groups <- if(mixture) seq_along(x@ParObjects$pars) else 1L
    K <- x@Data$K
    Theta <- x@Model$Theta
    getitem <- function(g, i) if(mixture) x@ParObjects$pars[[g]]@ParObjects$pars[[i]]
        else x@ParObjects$pars[[i]]
    for(i in seq_len(nitems)){
        item <- getitem(1L, i)
        if(!(is(item, 'countIRT') || is(item, 'ibm'))) next
        # capped (right-censored) inverse binomial counts
        if(any(x@Data$data[,i] == K[i] - 1L, na.rm=TRUE)) next
        ncat <- as.integer(max(smax + 2L, K[i]))
        need <- K[i]
        for(g in groups){
            item <- getitem(g, i)
            item@ncat <- ncat
            prior <- if(length(x@Internals$Prior) >= g) as.vector(x@Internals$Prior[[g]])
            # not available for all estimation methods
            if(is.null(Theta) || length(prior) != nrow(Theta) ||
               ncol(Theta) != item@nfact - item@nfixedeffects){
                need <- ncat
                break
            }
            Thetas <- Theta
            if(item@nfixedeffects > 0 && nrow(item@fixed.design) == 1L)
                Thetas <- cbind(item@fixed.design[rep(1L, nrow(Theta)), , drop=FALSE], Theta)
            P <- colSums(ProbTrace(item, Thetas) * prior / sum(prior))
            tail <- rev(cumsum(rev(P)))
            need <- max(need, sum(tail > tol) + 1L)
        }
        K[i] <- as.integer(min(need, ncat))
        for(g in groups){
            if(mixture) x@ParObjects$pars[[g]]@ParObjects$pars[[i]]@ncat <- K[i]
            else x@ParObjects$pars[[i]]@ncat <- K[i]
        }
    }
    x@Data$K <- K
    x@Model$itemloc <- as.integer(c(1, cumsum(K) + 1))
    x
}

# Observed (weighted) frequencies for each item response (columns) given the total scores 1, ..., smax
observed_count_tables <- function(dat, K, which.items, w, smax){
    total <- rowSums(dat)
    pick <- total >= 1 & total <= smax
    ret <- vector('list', ncol(dat))
    for(i in which.items){
        tab <- matrix(0, smax, K[i], dimnames=list(seq_len(smax), seq_len(K[i]) - 1L))
        cell <- total[pick] + smax * dat[pick, i]
        sums <- rowsum(w[pick], cell)
        tab[as.integer(rownames(sums))] <- sums
        ret[[i]] <- tab
    }
    ret
}

# Probability of each item response (columns) given the total scores 1, ..., smax. The total scores
# without item i combine the totals for the items before and after i, where only the scores up to smax
# are retained. itemtrace has one row for each category and one column for each node
expected_count_tables <- function(itemtrace, prior, itemloc, which.items, smax){
    J <- length(itemloc) - 1L
    trace <- lapply(seq_len(J), function(i)
        itemtrace[itemloc[i]:(itemloc[i+1L] - 1L), , drop=FALSE])
    # distribution of the sum of two scores, given each node
    combine <- function(A, B) .Call('combine_scores_cpp', A, B, as.integer(smax + 1L))
    none <- matrix(1, 1L, ncol(itemtrace)) # score of 0 with a probability of 1
    after <- vector('list', J + 1L)
    after[[J + 1L]] <- none
    for(i in J:1L) after[[i]] <- combine(after[[i+1L]], trace[[i]])
    before <- none
    ret <- vector('list', J)
    total <- after[[1L]] %*% prior
    for(i in seq_len(J)){
        if(i %in% which.items){
            rest <- combine(before, after[[i+1L]])
            tab <- matrix(NA_real_, smax + 1L, nrow(trace[[i]]))
            for(k in seq_len(min(ncol(tab), smax + 1L))){
                rows <- seq_len(min(nrow(rest), smax - k + 2L))
                tab[rows + k - 1L, k] <- rest[rows, , drop=FALSE] %*% (trace[[i]][k, ] * prior) /
                    total[rows + k - 1L]
            }
            ret[[i]] <- tab[-1L, , drop=FALSE]
        }
        before <- combine(before, trace[[i]])
    }
    ret
}

# Combine neighbouring cells of one row until all of the expected values are at least mincell. The
# rare responses at each end are combined first, followed by the cell with the smallest expected value.
# Returns the cell that each category belongs to
pool_categories <- function(E, mincell){
    n <- length(E)
    low <- which(cumsum(E) >= mincell)[1L]
    high <- n + 1L - which(cumsum(rev(E)) >= mincell)[1L]
    if(is.na(low) || is.na(high) || low >= high) return(rep(1L, n))
    cell <- pmin(pmax(seq_len(n), low), high) - low + 1L
    E <- as.vector(rowsum(E, cell))
    while(length(E) > 1L && min(E) < mincell){
        p <- which.min(E)
        to <- if(p == 1L) 2L
            else if(p == length(E)) p - 1L
            else if(E[p-1L] <= E[p+1L]) p - 1L else p + 1L
        first <- min(p, to)
        E[first] <- E[p] + E[to]
        E <- E[-(first + 1L)]
        cell[cell > first] <- cell[cell > first] - 1L
    }
    cell
}

# As collapseCells(), however neighbouring total scores are combined first so that the same categories
# are always added together, and then neighbouring categories within each of these rows. The pooling
# depends on the row totals and expected values only, and not on the observed responses to the item
collapseCounts <- function(O, E, mincell = 1){
    for(i in seq_along(O)){
        if(is.null(O[[i]]) || is.null(E[[i]])) next
        On <- O[[i]]
        En <- E[[i]]
        En[!is.finite(En)] <- 0
        keep <- rowSums(On) > 0 & rowSums(En) > 0
        On <- On[keep, , drop=FALSE]
        En <- En[keep, , drop=FALSE]
        rows_O <- rows_E <- list()
        o <- e <- numeric(ncol(En))
        for(j in seq_len(nrow(En))){
            o <- o + On[j, ]
            e <- e + En[j, ]
            if(max(pool_categories(e, mincell)) == 1L){
                if(j < nrow(En) || !length(rows_E)) next
                # not enough information left for a separate row
                o <- o + rows_O[[length(rows_O)]]
                e <- e + rows_E[[length(rows_E)]]
                rows_O[[length(rows_O)]] <- o
                rows_E[[length(rows_E)]] <- e
            } else {
                rows_O[[length(rows_O) + 1L]] <- o
                rows_E[[length(rows_E) + 1L]] <- e
                o <- e <- numeric(ncol(En))
            }
        }
        cells <- lapply(rows_E, pool_categories, mincell=mincell)
        ncell <- max(0L, vapply(cells, max, numeric(1L)))
        fill <- function(rows, empty) do.call(rbind, Map(function(row, cell){
            tmp <- as.vector(rowsum(row, cell))
            c(tmp, rep(empty, ncell - length(tmp)))
        }, rows, cells))
        O[i] <- list(fill(rows_O, 0))
        E[i] <- list(fill(rows_E, NA))
    }
    list(O=O, E=E)
}

# combine the rare categories at each node for the X2* statistics
pool_table <- function(O, E, mincell){
    ret <- lapply(seq_len(nrow(E)), function(j){
        cell <- pool_categories(E[j, ], mincell)
        list(O=as.vector(rowsum(O[j, ], cell)), E=as.vector(rowsum(E[j, ], cell)))
    })
    list(O=unlist(lapply(ret, `[[`, 'O')), E=unlist(lapply(ret, `[[`, 'E')))
}
