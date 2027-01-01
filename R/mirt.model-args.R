# Parsing of the bracketed keyword entries in mirt.model() syntax, such as
#   PRIOR = (1-10, a1, norm, 0, 1), (items=11-20, parname=d, prior=norm, mean=0, sd=2)
#
# Every bracketed keyword has a fixed list of formal arguments. Entries are matched the
# way R matches function arguments: exact names first, then unique partial (prefix)
# names, then unnamed values fill the remaining formals from left to right. Entries
# that contain no '=' use the original positional form, where the leading values are
# a variable-length list of items.

# formal arguments of each bracketed keyword, in positional order
mirt.model_formals <- function(keyword){
    switch(keyword,
           CONSTRAIN = c('items', 'parname'),
           CONSTRAINB = c('items', 'parname'),
           START = c('items', 'parname', 'value'),
           LBOUND = c('items', 'parname', 'value'),
           UBOUND = c('items', 'parname', 'value'),
           FIXED = c('items', 'parname'),
           FREE = c('items', 'parname'),
           PRIOR = c('items', 'parname', 'prior'),
           HYPER = c('name', 'prior'),
           NULL)
}

# distribution-specific arguments of PRIOR, in positional order. The beta arguments
# alpha and beta are the shape1 and shape2 arguments of stats::dbeta()
mirt.model_prior_formals <- function(keyword = 'PRIOR'){
    if(keyword == 'HYPER'){
        # hyperpriors: none (flat), norm for means, invgamma (on the variance) for SDs
        return(list(none = character(0L),
                    norm = c('mean', 'sd'),
                    invgamma = c('shape', 'scale')))
    }
    list(norm = c('mean', 'sd'),
         lnorm = c('meanlog', 'sdlog'),
         beta = c('alpha', 'beta'),
         expbeta = c('alpha', 'beta'))
}

# keywords whose entries are followed by the arguments of a chosen distribution
mirt.model_dist_keywords <- function() c('PRIOR', 'HYPER')

mirt.model_bracket_keywords <- function()
    c('CONSTRAIN', 'CONSTRAINB', 'START', 'LBOUND', 'UBOUND', 'FIXED', 'FREE', 'PRIOR', 'HYPER')

# valid name of a hyperparameter: starts with a letter, then letters, digits, '.' or '_'
syntax_is_hypername <- function(x)
    grepl('^[[:alpha:]][[:alnum:]._]*$', x)

# position of every character of x that is not inside () or [] brackets
syntax_top_level <- function(x){
    chars <- strsplit(x, '')[[1L]]
    depth <- cumsum((chars %in% c('(', '[')) - (chars %in% c(')', ']')))
    # an opening bracket is itself at depth > 0, a closing bracket at the outer depth
    open <- chars %in% c('(', '[')
    list(chars = chars, top = (depth - open) == 0L, depth = depth)
}

# split x at every 'sep' character that is not inside brackets
syntax_split_top <- function(x, sep = ','){
    if(!nchar(x)) return(character(0L))
    tl <- syntax_top_level(x)
    if(any(tl$depth < 0L) || tl$depth[length(tl$depth)] != 0L)
        stop('Unbalanced brackets in mirt.model() syntax: ', x, call.=FALSE)
    cuts <- which(tl$chars == sep & tl$top)
    starts <- c(1L, cuts + 1L)
    ends <- c(cuts - 1L, length(tl$chars))
    substring(x, starts, ends)
}

syntax_repair_brackets <- function(x, keyword){
    chars <- strsplit(x, '')[[1L]]
    open <- sum(chars %in% c('(', '[')) - sum(chars %in% c(')', ']'))
    if(open == 1L) fixed <- paste0(x, ')')
    else if(open == -1L && !startsWith(x, '(')) fixed <- paste0('(', x)
    else if(open == -1L && endsWith(x, ')')) fixed <- substr(x, 1L, nchar(x) - 1L)
    else return(x)
    parts <- try(syntax_split_top(fixed, ','), silent=TRUE)
    if(is(parts, 'try-error') || !all(grepl('^\\(.*\\)$', parts))) return(x)
    # within an entry a bracket can only follow c, as in items=c(1,2)
    if(any(grepl('(^|[^c])\\(', substr(parts, 2L, nchar(parts) - 1L)))) return(x)
    # a named argument inside c() means that the c() is what was left open, as in
    # (items=c(1-5,parname=d), so closing the entry would give the wrong meaning
    if(any(grepl('c\\([^)]*=', parts))) return(x)
    warning(sprintf("Unbalanced brackets in mirt.model() syntax: %s = %s was read as %s = %s",
                    keyword, x, keyword, fixed), call.=FALSE)
    fixed
}

# location of the first '=' that is not inside brackets (0 when there is none)
syntax_first_top_equal <- function(x){
    if(!nchar(x)) return(0L)
    tl <- syntax_top_level(x)
    pick <- which(tl$chars == '=' & tl$top)
    if(length(pick)) pick[1L] else 0L
}

# Combine the lines of a mirt.model() definition into statements and split each
# statement at its first '=' that is not inside brackets. A line continues the previous
# statement when that statement still has open brackets, or when the line has no '='
# outside brackets.
mirt.model_statements <- function(lines){
    lines <- gsub('#.*$', '', lines)
    lines <- trimws(lines)
    lines <- lines[nchar(lines) > 0L]
    stmts <- character(0L)
    open <- 0L
    # a line that starts with a keyword is always a new statement, also when the previous
    # statement is missing a closing bracket
    new_stmt <- grepl(paste0('^(', paste0(mirt.model_keywords(), collapse='|'),
                             ')[[:space:]]*(\\[[^]]*\\])?[[:space:]]*='), lines)
    for(i in seq_along(lines)){
        line <- lines[i]
        if(length(stmts) && !new_stmt[i] && (open > 0L || syntax_first_top_equal(line) == 0L)){
            stmts[length(stmts)] <- paste(stmts[length(stmts)], line)
        } else stmts <- c(stmts, line)
        chars <- strsplit(stmts[length(stmts)], '')[[1L]]
        open <- sum(chars %in% c('(', '[')) - sum(chars %in% c(')', ']'))
    }
    type <- pars <- character(length(stmts))
    for(i in seq_along(stmts)){
        loc <- syntax_first_top_equal(stmts[i])
        if(loc == 0L){
            type[i] <- trimws(stmts[i])
            pars[i] <- ''
        } else {
            type[i] <- trimws(substr(stmts[i], 1L, loc - 1L))
            pars[i] <- substr(stmts[i], loc + 1L, nchar(stmts[i]))
        }
    }
    pars <- gsub('[[:space:]]', '', pars)
    keyword <- trimws(gsub('\\[.*$', '', type))
    for(i in which(keyword %in% mirt.model_bracket_keywords()))
        pars[i] <- syntax_repair_brackets(pars[i], keyword=type[i])
    ret <- cbind(type, pars)
    colnames(ret) <- c("Type", "Parameters")
    ret
}

# expand 'c(a,b)' into c('a', 'b'); other values are returned as is
syntax_unvec <- function(x){
    if(length(x) == 1L && grepl('^c\\(.*\\)$', x)){
        x <- substr(x, 3L, nchar(x) - 1L)
        x <- syntax_split_top(x, ',')
    }
    x
}

# split the right hand side of a bracketed keyword into the contents of each entry
syntax_entry_strings <- function(input, keyword){
    parts <- syntax_split_top(input, ',')
    wrapped <- grepl('^\\(.*\\)$', parts)
    # a single entry may also be written without its brackets, e.g. CONSTRAIN = 1-5, a1
    parts <- if(length(parts) && all(wrapped)) substr(parts, 2L, nchar(parts) - 1L) else input
    if(any(!nchar(parts)))
        stop(keyword, ' = ... contains an empty entry', call.=FALSE)
    parts
}

# match the names of an entry to the formals: exact first, then unique partial
syntax_match_names <- function(nms, formals, allnames, keyword){
    ret <- rep(NA_character_, length(nms))
    exact <- nms %in% formals
    ret[exact] <- nms[exact]
    for(i in which(!exact)){
        # an exact name of another argument is never partially matched to this set
        if(nms[i] %in% allnames) next
        cand <- formals[startsWith(formals, nms[i])]
        cand_all <- allnames[startsWith(allnames, nms[i])]
        if(length(cand_all) > 1L && length(cand) >= 1L)
            stop(sprintf("%s = ... argument '%s' is ambiguous; it could be any of: %s",
                         keyword, nms[i], paste0(cand_all, collapse=', ')), call.=FALSE)
        if(length(cand) == 1L) ret[i] <- cand
    }
    ret
}

# The legacy positional form of an entry (no '=' anywhere). The leading values are a
# variable-length list of items, followed by a fixed number of trailing values.
syntax_entry_positional <- function(tokens, keyword){
    n <- length(tokens)
    ret <- list()
    if(keyword == 'CONSTRAIN'){
        if(n < 2L)
            stop('CONSTRAIN = ... has not been supplied enough arguments', call.=FALSE)
        # parameter names are the values that are not item numbers/ranges/GROUP
        isitem <- grepl('^[0-9]+(-[0-9]+)?$', tokens) | tokens == 'GROUP'
        isitem[n] <- FALSE
        ret$items <- tokens[isitem]
        ret$parname <- tokens[!isitem]
        return(ret)
    }
    if(keyword == 'HYPER'){
        if(n < 2L)
            stop('HYPER = ... has not been supplied enough arguments', call.=FALSE)
        ret$name <- tokens[1L]
        ret$prior <- tokens[2L]
        pf <- mirt.model_prior_formals('HYPER')[[ret$prior]]
        if(is.null(pf))
            stop(sprintf("HYPER = ... prior '%s' is not available (use none, norm, or invgamma)",
                         ret$prior), call.=FALSE)
        if(n != 2L + length(pf))
            stop(sprintf("HYPER = ... prior '%s' takes %i values: (%s)", ret$prior,
                         length(pf), paste0(tokens, collapse=',')), call.=FALSE)
        for(j in seq_along(pf)) ret[[pf[j]]] <- tokens[2L + j]
        return(ret)
    }
    nlast <- switch(keyword, CONSTRAINB = 1L, START = 2L, LBOUND = 2L, UBOUND = 2L,
                    FIXED = 1L, FREE = 1L, PRIOR = 4L)
    if(n < nlast + 1L)
        stop(keyword, ' = ... has not been supplied enough arguments', call.=FALSE)
    ret$items <- tokens[seq_len(n - nlast)]
    last <- tokens[(n - nlast + 1L):n]
    if(keyword == 'PRIOR'){
        ret$parname <- last[1L]
        ret$prior <- last[2L]
        pf <- mirt.model_prior_formals()[[ret$prior]]
        if(is.null(pf))
            stop('Prior type specified in PRIOR = ... not available', call.=FALSE)
        ret[[pf[1L]]] <- last[3L]
        ret[[pf[2L]]] <- last[4L]
    } else {
        ret$parname <- last[1L]
        if(nlast == 2L) ret$value <- last[2L]
    }
    ret
}

# Parse one entry (the text inside its brackets) into a named list of arguments
syntax_parse_entry <- function(entry, keyword){
    tokens <- syntax_split_top(entry, ',')
    if(any(!nchar(tokens)))
        stop(keyword, ' = ... contains an empty argument: (', entry, ')', call.=FALSE)
    loc <- vapply(tokens, syntax_first_top_equal, integer(1L), USE.NAMES=FALSE)
    if(all(loc == 0L))
        return(syntax_entry_positional(tokens, keyword))
    nms <- ifelse(loc > 0L, substr(tokens, 1L, loc - 1L), '')
    vals <- ifelse(loc > 0L, substr(tokens, loc + 1L, nchar(tokens)), tokens)
    if(any(loc > 0L & (!nchar(nms) | !nchar(vals))))
        stop(keyword, ' = ... contains an incomplete name=value argument: (', entry, ')',
             call.=FALSE)
    formals <- mirt.model_formals(keyword)
    pformals <- if(keyword %in% mirt.model_dist_keywords())
        unique(unlist(mirt.model_prior_formals(keyword))) else character(0L)
    allnames <- c(formals, pformals)
    named <- nchar(nms) > 0L
    matched <- rep(NA_character_, length(tokens))
    # stage 1: the keyword's own formals
    matched[named] <- syntax_match_names(nms[named], formals, allnames, keyword)
    unnamed <- which(!named)
    ret <- list()
    for(i in which(!is.na(matched))){
        if(!is.null(ret[[matched[i]]]))
            stop(sprintf("%s = ... argument '%s' was supplied more than once", keyword, matched[i]),
                 call.=FALSE)
        ret[[matched[i]]] <- vals[i]
    }
    fill <- function(ret, formals, unnamed){
        for(f in formals){
            if(!is.null(ret[[f]])) next
            if(!length(unnamed)) break
            ret[[f]] <- vals[unnamed[1L]]
            unnamed <- unnamed[-1L]
        }
        list(ret=ret, unnamed=unnamed)
    }
    tmp <- fill(ret, formals, unnamed)
    ret <- tmp$ret; unnamed <- tmp$unnamed
    deferred <- which(named & is.na(matched))
    if(keyword %in% mirt.model_dist_keywords()){
        # stage 2: the arguments of the chosen distribution
        if(is.null(ret$prior))
            stop(keyword, ' = ... argument \'prior\' is missing: (', entry, ')', call.=FALSE)
        pf <- mirt.model_prior_formals(keyword)[[ret$prior]]
        if(is.null(pf))
            stop(sprintf("%s = ... prior '%s' is not available (use %s)", keyword, ret$prior,
                         paste0(names(mirt.model_prior_formals(keyword)), collapse=', ')),
                 call.=FALSE)
        if(length(deferred)){
            m2 <- if(length(pf)) syntax_match_names(nms[deferred], pf, pf, keyword)
                else rep(NA_character_, length(deferred))
            bad <- is.na(m2)
            if(any(bad))
                stop(sprintf("%s = ... argument '%s' is not used by prior '%s' (arguments: %s)",
                             keyword, nms[deferred][bad][1L], ret$prior,
                             if(length(pf)) paste0(pf, collapse=', ') else 'none'),
                     call.=FALSE)
            for(i in seq_along(deferred)){
                if(!is.null(ret[[m2[i]]]))
                    stop(sprintf("%s = ... argument '%s' was supplied more than once", keyword, m2[i]),
                         call.=FALSE)
                ret[[m2[i]]] <- vals[deferred[i]]
            }
            deferred <- integer(0L)
        }
        tmp <- fill(ret, pf, unnamed)
        ret <- tmp$ret; unnamed <- tmp$unnamed
        formals <- c(formals, pf)
    }
    if(length(deferred))
        stop(sprintf("%s = ... has no argument called '%s' (arguments: %s)", keyword,
                     nms[deferred[1L]], paste0(formals, collapse=', ')), call.=FALSE)
    if(length(unnamed))
        stop(keyword, ' = ... was supplied too many arguments: (', entry, ')', call.=FALSE)
    missing <- setdiff(formals, names(ret))
    if(length(missing))
        stop(sprintf("%s = ... argument '%s' is missing: (%s)", keyword, missing[1L], entry),
             call.=FALSE)
    if(keyword == 'HYPER'){
        if(!syntax_is_hypername(ret$name))
            stop(sprintf("HYPER = ... name '%s' is not valid; names must start with a letter",
                         ret$name), call.=FALSE)
        return(ret[c(formals, setdiff(names(ret), formals))])
    }
    ret$items <- syntax_unvec(ret$items)
    ret$parname <- syntax_unvec(ret$parname)
    if(keyword != 'CONSTRAIN' && length(ret$parname) != 1L)
        stop(keyword, ' = ... takes only one parname per entry', call.=FALSE)
    ret[c(formals, setdiff(names(ret), formals))]
}

# Parse the right hand side of a bracketed keyword into a list of entries
syntax_parse_keyword <- function(keyword, input){
    entries <- unname(syntax_entry_strings(unname(input), keyword))
    ret <- lapply(entries, syntax_parse_entry, keyword=keyword)
    if(keyword %in% c('START', 'LBOUND', 'UBOUND')){
        for(i in seq_along(ret))
            syntax_check_numeric(ret[[i]]$value, keyword, 'value')
    } else if(keyword == 'PRIOR'){
        # norm and lnorm values may also name a hyperparameter declared in HYPER
        pfs <- mirt.model_prior_formals()
        for(i in seq_along(ret)){
            hier <- ret[[i]]$prior %in% c('norm', 'lnorm')
            for(f in pfs[[ret[[i]]$prior]]){
                val <- ret[[i]][[f]]
                isnum <- !is.na(suppressWarnings(as.numeric(val)))
                if(!isnum && syntax_is_hypername(val)){
                    if(hier) next
                    stop(sprintf("PRIOR = ... argument '%s' names hyperparameter '%s', but hierarchical priors are only available for the norm and lnorm priors",
                                 f, val), call.=FALSE)
                }
                syntax_check_numeric(val, keyword, f)
            }
        }
    } else if(keyword == 'HYPER'){
        pfs <- mirt.model_prior_formals('HYPER')
        for(i in seq_along(ret))
            for(f in pfs[[ret[[i]]$prior]])
                syntax_check_numeric(ret[[i]][[f]], keyword, f)
    }
    ret
}

syntax_check_numeric <- function(x, keyword, argname){
    if(is.na(suppressWarnings(as.numeric(x))))
        stop(sprintf("%s = ... argument '%s' must be a number, not '%s'", keyword, argname, x),
             call.=FALSE)
    invisible(TRUE)
}

# Convert item values (numbers, ranges such as 1-5, and GROUP) into item locations.
# nitems is the number of items, so GROUP is located at nitems + 1. Group names given
# in the item list also refer to the group parameters.
syntax_expand_items <- function(items, nitems, keyword, groupNames = NULL){
    ret <- integer(0L)
    for(x in items){
        if(x == 'GROUP' || (!is.null(groupNames) && x %in% groupNames)){
            ret <- c(ret, nitems + 1L)
        } else if(grepl('^[0-9]+-[0-9]+$', x)){
            tmp <- as.integer(strsplit(x, '-')[[1L]])
            ret <- c(ret, tmp[1L]:tmp[2L])
        } else if(grepl('^[0-9]+$', x)){
            ret <- c(ret, as.integer(x))
        } else {
            stop(sprintf("%s = ... item '%s' was not recognized; use item locations, ranges such as 1-5, item names (when known), or GROUP",
                         keyword, x), call.=FALSE)
        }
    }
    ret
}

# Parsed entries of every bracketed keyword row in a mirt.model() definition. The list
# is parallel to the rows of the syntax matrix, with NULL for rows that are not
# bracketed keywords (factor definitions, COV, MEAN, NEXPLORE)
mirt.model_entries <- function(x){
    keywords <- trimws(sub('\\[.*$', '', x[, 'Type']))
    ret <- vector('list', nrow(x))
    for(i in seq_len(nrow(x))){
        if(keywords[i] %in% mirt.model_bracket_keywords())
            ret[i] <- list(syntax_parse_keyword(keywords[i], x[i, 'Parameters']))
    }
    names(ret) <- x[, 'Type']
    mirt.model_check_hyper(ret)
    ret
}

# names of the hyperparameters used in a parsed PRIOR entry, by slot (1 = mean, 2 = SD)
syntax_prior_hypers <- function(e){
    pf <- mirt.model_prior_formals()[[e$prior]]
    ret <- c(NA_character_, NA_character_)
    if(!(e$prior %in% c('norm', 'lnorm'))) return(ret)
    for(j in 1L:2L){
        val <- e[[pf[j]]]
        if(is.na(suppressWarnings(as.numeric(val)))) ret[j] <- val
    }
    ret
}

# Check that the hyperparameters named in PRIOR and those declared in HYPER agree
mirt.model_check_hyper <- function(entries){
    types <- names(entries)
    keywords <- trimws(sub('\\[.*$', '', types))
    hyper <- which(keywords == 'HYPER')
    used <- list()
    for(i in which(keywords == 'PRIOR')){
        for(e in entries[[i]]){
            h <- syntax_prior_hypers(e)
            for(j in which(!is.na(h)))
                used[[length(used) + 1L]] <- c(name=h[j], role=c('mean', 'sd')[j])
        }
    }
    used <- if(length(used)) do.call(rbind, used) else matrix(character(0L), 0L, 2L,
                                                             dimnames=list(NULL, c('name', 'role')))
    if(!length(hyper)){
        if(nrow(used))
            stop(sprintf("PRIOR = ... uses hyperparameter '%s', which must be declared in HYPER = ...",
                         used[1L, 'name']), call.=FALSE)
        return(invisible(TRUE))
    }
    if(any(types[hyper] != 'HYPER'))
        stop('HYPER = ... applies to all groups; it cannot be given group brackets', call.=FALSE)
    decl <- do.call(c, entries[hyper])
    nms <- vapply(decl, function(e) e$name, character(1L))
    if(anyDuplicated(nms))
        stop(sprintf("HYPER = ... declares '%s' more than once", nms[anyDuplicated(nms)]),
             call.=FALSE)
    undeclared <- setdiff(used[, 'name'], nms)
    if(length(undeclared))
        stop(sprintf("PRIOR = ... uses hyperparameter '%s', which must be declared in HYPER = ...",
                     undeclared[1L]), call.=FALSE)
    unused <- setdiff(nms, used[, 'name'])
    if(length(unused))
        stop(sprintf("HYPER = ... declares '%s', which is not used in any PRIOR = ... entry",
                     unused[1L]), call.=FALSE)
    for(k in seq_along(decl)){
        roles <- unique(used[used[, 'name'] == nms[k], 'role'])
        if(length(roles) > 1L)
            stop(sprintf("hyperparameter '%s' is used both as a prior mean and as a prior SD",
                         nms[k]), call.=FALSE)
        if(roles == 'mean' && decl[[k]]$prior == 'invgamma')
            stop(sprintf("hyperparameter '%s' is a prior mean, so its hyperprior must be none or norm",
                         nms[k]), call.=FALSE)
        if(roles == 'sd' && decl[[k]]$prior == 'norm')
            stop(sprintf("hyperparameter '%s' is a prior SD, so its hyperprior must be none or invgamma",
                         nms[k]), call.=FALSE)
    }
    invisible(TRUE)
}

#' @method print mirt.model
#' @export
print.mirt.model <- function(x, ...){
    print(x$x, ...)
    entries <- x$entries
    if(length(entries) && any(!vapply(entries, is.null, logical(1L)))){
        cat('\nParsed keyword entries:\n')
        for(i in seq_along(entries)){
            if(is.null(entries[[i]])) next
            for(e in entries[[i]]){
                vals <- vapply(e, function(v)
                    if(length(v) > 1L) paste0('c(', paste0(v, collapse=', '), ')') else v,
                    character(1L))
                cat(sprintf('  %s: (%s)\n', names(entries)[i],
                            paste0(names(e), '=', vals, collapse=', ')))
            }
        }
    }
    invisible(x)
}
