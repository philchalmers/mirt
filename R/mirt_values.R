# The parameter tables returned by mod2values() and pars = 'values' have class
# 'mirt_values'. Their parameter-name column was called 'name' before it was renamed
# to 'parname'; the methods below keep 'name' working as a deprecated alias.

as.mirt_values <- function(df){
    class(df) <- c('mirt_values', 'mirt_df', setdiff(class(df), c('mirt_values', 'mirt_df')))
    df
}

mirt_values_env <- new.env()

# warns once per session
mirt_values_deprecation <- function(){
    if(isTRUE(mirt_values_env$warned)) return(invisible(NULL))
    mirt_values_env$warned <- TRUE
    warning(paste0("The 'name' column of mod2values() and pars = 'values' objects has been ",
                   "renamed to 'parname'. Please use 'parname' instead; the 'name' alias ",
                   "will be removed in a future version of mirt. ",
                   "This warning is shown once per session."), call.=FALSE)
}

# map a request for the old 'name' column onto 'parname'
mirt_values_alias <- function(x, i){
    if(is.character(i) && any(i == 'name', na.rm=TRUE)){
        cnms <- names(x)
        if(!('name' %in% cnms) && 'parname' %in% cnms){
            mirt_values_deprecation()
            i[!is.na(i) & i == 'name'] <- 'parname'
        }
    }
    i
}

# rename the 'name' column of a pars = 'values' table created by an older version of mirt.
# This is silent: saved tables need no change by the user, so it can stay after the
# 'name' alias above is removed
mirt_values_compat <- function(pars){
    if(is.data.frame(pars) && 'name' %in% names(pars) && !('parname' %in% names(pars)))
        names(pars)[names(pars) == 'name'] <- 'parname'
    pars
}

#' @export
`$.mirt_values` <- function(x, name){
    .subset2(x, mirt_values_alias(x, name))
}

#' @export
`[[.mirt_values` <- function(x, i, ...){
    if(!missing(i)) i <- mirt_values_alias(x, i)
    NextMethod()
}

#' @export
`[.mirt_values` <- function(x, i, j, ...){
    if(nargs() == 2L){
        if(!missing(i)) i <- mirt_values_alias(x, i)
    } else if(!missing(j)) j <- mirt_values_alias(x, j)
    NextMethod()
}
