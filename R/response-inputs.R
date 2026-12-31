# Logical and factor responses. Logical responses are scored FALSE = 0 and TRUE = 1. Factors with
# numbers as labels use these numbers, while the categories of the other factors are 1, 2, ..., in
# the order of the levels (as in likert2int()).

# is this column a factor whose labels are not numbers?
is_text_factor <- function(x){
    if(!is.factor(x)) return(FALSE)
    anyNA(suppressWarnings(as.numeric(setdiff(levels(x), NA))))
}

has_text_factors <- function(data)
    is.data.frame(data) && any(vapply(data, is_text_factor, logical(1L)))

numeric_column <- function(x){
    if(is.logical(x)) return(as.integer(x))
    if(!is.factor(x)) return(x)
    if(is_text_factor(x)) as.integer(x) else as.numeric(as.character(x))
}

# replace the logical and factor responses, and leave everything else as is
numeric_responses <- function(data){
    if(is.data.frame(data)){
        for(i in which(vapply(data, function(x) is.logical(x) || is.factor(x), logical(1L))))
            data[[i]] <- numeric_column(data[[i]])
    } else if(is.logical(data)) storage.mode(data) <- 'integer'
    data
}

# the order of the categories may be accidental (e.g., alphabetical) if the factor is not ordered
message_level_order <- function(data){
    pick <- vapply(data, function(x) is_text_factor(x) && !is.ordered(x) && nlevels(x) > 2L,
                   logical(1L))
    lvls <- unique(lapply(data[pick], levels))
    if(length(lvls))
        message('Factor responses were scored in the order of their levels:\n',
                paste0('  ', vapply(lvls, paste0, character(1L), collapse=' < '), collapse='\n'))
    invisible(NULL)
}

# levels of the text factors, with NULL for the other items
text_levels <- function(data)
    lapply(data, function(x) if(is_text_factor(x)) levels(x))

# For each text factor, the category used by the model for every observed label. data contains the
# numeric responses, and remapped is FALSE if gaps between the categories are kept
response_labels <- function(lvls, data, remapped = TRUE){
    ret <- lapply(seq_along(lvls), function(i){
        obs <- sort(unique(data[ ,i]))
        if(is.null(lvls[[i]]) || !length(obs)) return(NULL)
        setNames(if(remapped) obs[1L] + seq_along(obs) - 1L else obs, lvls[[i]][obs])
    })
    names(ret) <- colnames(data)
    ret
}

# Responses to items in a fitted model, where factor labels must have the same meaning as in the
# model even if the levels differ. Columns that are not in the model are treated as new items
model_responses <- function(data, mod){
    if(has_text_factors(data)){
        itemnames <- extract.mirt(mod, 'itemnames')
        nms <- colnames(data)
        if(!any(nms %in% itemnames) && ncol(data) == length(itemnames)) nms <- itemnames
        labels <- mod@Data$labels
        for(i in which(vapply(data, is_text_factor, logical(1L)) & nms %in% itemnames)){
            lab <- labels[[nms[i]]]
            if(is.null(lab))
                stop('The factor labels of ', nms[i], ' cannot be matched to the categories of the ',
                     'fitted model, which was not estimated from factors. Please use the integer ',
                     'responses instead', call.=FALSE)
            x <- as.character(data[[i]])
            new <- setdiff(x, c(names(lab), NA))
            if(length(new))
                warning('The following labels of ', nms[i], ' are not categories of the fitted ',
                        'model, and are treated as missing: ', paste0(new, collapse=', '),
                        call.=FALSE)
            data[[i]] <- unname(lab[x])
        }
    }
    numeric_responses(data)
}
