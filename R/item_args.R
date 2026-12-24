# Item settings that used to be separate arguments of the estimation functions. They are now
# elements of item_args, supplied for all items at once, item_args = list(guess = .2), or for
# single items, item_args = list(Item.1 = list(guess = .2)). The values are the defaults
shared_item_args <- function()
    list(guess=0, upper=1, gpcm_mats=list(), grsm.block=NULL, rsm.block=NULL, monopoly.k=1L)

item_args_env <- new.env()

# the older arguments still work, but print a message once per session (for each argument)
item_args_deprecation <- function(nms){
    nms <- setdiff(nms, item_args_env$shown)
    if(!length(nms)) return(invisible(NULL))
    item_args_env$shown <- c(item_args_env$shown, nms)
    message(sprintf(paste0('Passing %s as %s is deprecated. ',
                           'Please use item_args = list(%s) instead. ',
                           'This message is shown once per session.'),
                    paste0('\'', nms, '\'', collapse=', '), if(length(nms) > 1L) 'separate arguments' else 'a separate argument',
                    paste0(nms, ' = ...', collapse=', ')))
}

# item_args: user input containing shared settings and/or lists named after the items
# old: list of the older separate arguments (NULL if not supplied), which take precedence
# Returns
#   shared: the value of every shared_item_args() setting
#   items: the remaining item-specific options (see resolve_item_args())
#   input: item_args input that reproduces these settings when the model is refitted
split_item_args <- function(item_args, itemnames, old = list(), message = TRUE){
    old <- old[!vapply(old, is.null, logical(1L))]
    if(length(old) && message) item_args_deprecation(names(old))
    if(is.null(item_args)) item_args <- list()
    if(!is.list(item_args))
        stop('item_args must be a list (e.g., item_args = list(guess = 0.2))', call.=FALSE)
    J <- length(itemnames)
    defaults <- shared_item_args()
    nms <- names(item_args)
    if(is.null(nms)) nms <- character(length(item_args))
    # an item may have the same name as a setting, in which case it holds a named list
    is_item <- nms %in% itemnames &
        vapply(item_args, function(x) is.list(x) && !is.null(names(x)), logical(1L))
    is_shared <- nms %in% names(defaults) & !is_item
    if(anyDuplicated(nms[is_shared]))
        stop('item_args contains repeated elements: ',
             paste0(unique(nms[is_shared][duplicated(nms[is_shared])]), collapse=', '), call.=FALSE)
    supplied <- item_args[is_shared]
    supplied[names(old)] <- old
    items <- item_args[!is_shared]
    # a single item has one scoring matrix, so gpcm_mat is accepted as well
    for(i in which(names(items) %in% itemnames)){
        pick <- which(names(items[[i]]) %in% c('gpcm_mat', 'gpcm_mats'))
        if(length(pick) > 1L)
            stop(sprintf('Only one gpcm_mat can be given for item %s', names(items)[i]), call.=FALSE)
        if(length(pick)) names(items[[i]])[pick] <- 'gpcm_mats'
    }
    shared <- defaults
    for(nm in names(defaults)){
        value <- if(is.null(supplied[[nm]])) defaults[[nm]] else supplied[[nm]]
        if(nm == 'gpcm_mats'){
            if(!is.list(value) || !(length(value) %in% c(0L, J)))
                stop('gpcm_mats must be a list with one element per item', call.=FALSE)
        } else if(!is.null(value) && (is.list(value) || !(length(value) %in% c(1L, J)))){
            stop(sprintf('%s must contain a single value or one value per item', nm), call.=FALSE)
        }
        # settings given for single items replace the shared value
        has <- which(vapply(items, function(x) is.list(x) && !is.null(x[[nm, exact=TRUE]]),
                            logical(1L)))
        has <- has[names(items)[has] %in% itemnames]
        if(length(has)){
            if(nm == 'gpcm_mats'){
                if(!length(value)) value <- vector('list', J)
            } else {
                if(is.null(value)) value <- 1L
                value <- rep_len(value, J)
            }
            for(i in has){
                item_value <- items[[i]][[nm, exact=TRUE]]
                if(nm == 'gpcm_mats'){
                    if(!is.matrix(item_value))
                        stop(sprintf('gpcm_mat for item %s must be a matrix', names(items)[i]),
                             call.=FALSE)
                } else if(is.list(item_value) || length(item_value) != 1L){
                    stop(sprintf('%s for item %s must be a single value', nm, names(items)[i]),
                         call.=FALSE)
                }
                value[[match(names(items)[i], itemnames)]] <- item_value
                items[[i]][[nm]] <- NULL
            }
        }
        if(!is.null(value)) shared[[nm]] <- value
    }
    # items with only shared settings have no options left
    if(!is.null(names(items)))
        items <- items[!(names(items) %in% itemnames & lengths(items) == 0L)]
    changed <- vapply(names(defaults), function(nm)
        !(is.null(shared[[nm]]) || identical(shared[[nm]], defaults[[nm]]) ||
              (is.numeric(shared[[nm]]) && is.numeric(defaults[[nm]]) &&
                   isTRUE(all(shared[[nm]] == defaults[[nm]])))), logical(1L))
    list(shared=shared, items=items, input=c(shared[names(defaults)[changed]], items))
}
