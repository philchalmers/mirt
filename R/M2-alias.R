# M2() returns a data.frame of class 'mirt_M2'. The column with the statistic was called 'M2'
# before it was renamed to 'X2' in version 1.50; the methods below keep 'M2' working as a
# deprecated alias.

as.mirt_M2 <- function(df){
    df <- as.mirt_df(df)
    class(df) <- c('mirt_M2', class(df))
    df
}

mirt_M2_env <- new.env()

# warns once per session
mirt_M2_deprecation <- function(){
    if(isTRUE(mirt_M2_env$warned)) return(invisible(NULL))
    mirt_M2_env$warned <- TRUE
    warning(paste0("The 'M2' column of M2() objects has been renamed to 'X2'. Please use 'X2' ",
                   "instead; the 'M2' alias will be removed in a future version of mirt. ",
                   "This warning is shown once per session."), call.=FALSE)
}

# map a request for the old 'M2' column onto 'X2'
mirt_M2_alias <- function(x, i){
    if(is.character(i) && any(i == 'M2', na.rm=TRUE)){
        cnms <- names(x)
        if(!('M2' %in% cnms) && 'X2' %in% cnms){
            mirt_M2_deprecation()
            i[!is.na(i) & i == 'M2'] <- 'X2'
        }
    }
    i
}

#' @export
`$.mirt_M2` <- function(x, name){
    .subset2(x, mirt_M2_alias(x, name), exact=FALSE)
}

#' @export
`[[.mirt_M2` <- function(x, i, ...){
    if(!missing(i)) i <- mirt_M2_alias(x, i)
    NextMethod()
}

#' @export
`[.mirt_M2` <- function(x, i, j, ...){
    if(nargs() == 2L){
        if(!missing(i)) i <- mirt_M2_alias(x, i)
    } else if(!missing(j)) j <- mirt_M2_alias(x, j)
    NextMethod()
}
