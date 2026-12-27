#' Expand a table of response patterns to a full dataset
#'
#' Converts a summary table, where each unique response pattern is listed once with the
#' number of times it was observed, into a full dataset with one row per person. By default the
#' frequencies are assumed to be in the rightmost column, though this can be modified.
#'
#' @param tabdata An object of class \code{data.frame} or \code{matrix}
#'   with the unique response patterns and their frequencies
#'   in the rightmost column (though see \code{freq} for details on how to omit this
#'   column)
#' @param freq either a character string giving the name of the column in \code{tabdata}
#'   that contains the frequencies (defaults to the rightmost column), or an integer vector of
#'   length \code{nrow(tabdata)} containing the frequencies themselves. For the latter,
#'   \code{tabdata} should only include the unique response patterns
#' @param sample logical; randomly reorder the rows in the expanded table? This only changes the
#'   order of the rows, not their content
#' @return a numeric matrix with one row per person
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords data
#' @export expand.table
#' @examples
#'
#' data(LSAT7)
#' head(LSAT7) # frequency in right-most column
#' LSAT7full <- expand.table(LSAT7)
#' head(LSAT7full)
#' dim(LSAT7full)
#'
#' # randomly switch rows in the expanded response table
#' LSAT7samp <- expand.table(LSAT7, sample = TRUE)
#' head(LSAT7samp)
#' colMeans(LSAT7full)
#' colMeans(LSAT7samp) #equal
#'
#' #--------
#'
#' \donttest{
#' # Generate data from separate response pattern matrix and freq vector
#' # The following uses Table 2.1 from de Ayala (2009)
#' f <- c(691,2280,242,235,158,184,1685,1053,134,462,92,65,571,79,87,41,1682,702,
#'        370,63,626,412,166,52,28,15,2095,1219,500,187,40,3385)
#'
#' pat <- matrix(c(
#'    0, 0, 0, 0, 0,
#'    1, 0, 0, 0, 0,
#'    0, 1, 0, 0, 0,
#'    0, 0, 1, 0, 0,
#'    0, 0, 0, 1, 0,
#'    0, 0, 0, 0, 1,
#'    1, 1, 0, 0, 0,
#'    1, 0, 1, 0, 0,
#'    0, 1, 1, 0, 0,
#'    1, 0, 0, 1, 0,
#'    0, 1, 0, 1, 0,
#'    0, 0, 1, 1, 0,
#'    1, 0, 0, 0, 1,
#'    0, 1, 0, 0, 1,
#'    0, 0, 1, 0, 1,
#'    0, 0, 0, 1, 1,
#'    1, 1, 1, 0, 0,
#'    1, 1, 0, 1, 0,
#'    1, 0, 1, 1, 0,
#'    0, 1, 1, 1, 0,
#'    1, 1, 0, 0, 1,
#'    1, 0, 1, 0, 1,
#'    1, 0, 0, 1, 1,
#'    0, 1, 1, 0, 1,
#'    0, 1, 0, 1, 1,
#'    0, 0, 1, 1, 1,
#'    1, 1, 1, 1, 0,
#'    1, 1, 1, 0, 1,
#'    1, 1, 0, 1, 1,
#'    1, 0, 1, 1, 1,
#'    0, 1, 1, 1, 1,
#'    1, 1, 1, 1, 1), ncol=5, byrow=TRUE)
#'
#' colnames(pat) <- paste0('Item.', 1:5)
#' head(pat)
#'
#' table2.1 <- expand.table(pat, freq = f)
#' dim(table2.1)
#'
#' }
#'
#'
expand.table <- function(tabdata, freq = colnames(tabdata)[ncol(tabdata)],
                         sample = FALSE) {
    if(missing(tabdata)) missingMsg('tabdata')
    if(is.null(colnames(tabdata)) && is.null(freq))
        stop('Please either supply colnames to tabdata or provide a vector of counts in freq', call.=FALSE)
    stopifnot(is.data.frame(tabdata) || is.matrix(tabdata))
    tabdat <- as.matrix(tabdata)
    if(is.character(freq)){
        stopifnot(length(freq) == 1L)
        tmp <- tabdata[,freq]
        tabdata <- tabdata[, colnames(tabdata) != freq, drop=FALSE]
        freq <- tmp
    }
    stopifnot(length(freq) == nrow(tabdata))
    fulldata <- vector('list', nrow(tabdata))
    for (i in seq_len(nrow(tabdata)))
        fulldata[[i]] <- tabdata[rep(i, freq[i]), , drop=FALSE]
    fulldata <- do.call(rbind, fulldata)
    if(sample) fulldata <- fulldata[sample(seq_len(nrow(fulldata))), , drop=FALSE]
    rownames(fulldata) <- seq_len(nrow(fulldata))
    fulldata
}

