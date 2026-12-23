#' Run mirt computations in parallel
#'
#' Sets up a cluster of processor cores on your computer that functions in this package will then use
#' automatically to speed up slower computations. Call this once per session, before running the
#' analysis, and use \code{mirtCluster(remove = TRUE)} when you are finished.
#'
#' The cluster is created with either \code{mirai::make_cluster()} (the default) or
#' \code{parallel::makeCluster()}. It is not recommended to define a \code{mirtCluster} when you are
#' already running code in parallel in some other way (e.g., within a simulation study).
#'
#' @aliases mirtCluster
#' @param spec input that is passed to \code{parallel::makeCluster()}, typically the number of cores to
#'   use. If no input is given the
#'   maximum number of available local cores minus 1 will be used.
#'   Setting this to NULL will skip a new definition (allows \code{omp_threads} to be used independently)
#' @param omp_threads number of OpenMP threads to use for the parts of the estimation that are written
#'   in C++. Not used when argument input is missing
#' @param use_mirai logical; use the \code{mirai} cluster definition instead of \code{parallel}?
#' @param ... additional arguments to pass to \code{parallel::makeCluster}
#' @param remove logical; remove previously defined \code{mirtCluster()}?
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords parallel
#' @export mirtCluster
#' @examples
#'
#' \dontrun{
#' if(interactive()){
#'   # use all available cores
#'   mirtCluster()
#'   mirtCluster(remove = TRUE)
#'
#'   # make 4 cores available for parallel computing
#'   mirtCluster(4)
#'   mirtCluster(remove = TRUE)
#'
#'   # create 3 core architecture in R, and 4 thread architecture with OpenMP
#'   mirtCluster(spec = 3, omp_threads = 4)
#'
#'   # leave previous multicore objects, but change omp_threads
#'   mirtCluster(spec = NULL, omp_threads = 2)
#' }
#'
#' }
mirtCluster <- function(spec, omp_threads, remove = FALSE, use_mirai = TRUE, ...){
    if(!missing(omp_threads)){
        stopifnot(is.numeric(omp_threads))
        .mirtClusterEnv$omp_threads <- omp_threads
    }
    if(!missing(spec) && is.null(spec))
        return(invisible(NULL))
    if(requireNamespace("parallel", quietly = TRUE)){
        if(missing(spec))
            spec <- parallel::detectCores() - 1L
    }
    if(remove){
        if(is.null(.mirtClusterEnv$MIRTCLUSTER)){
            message('There is no visible mirtCluster() definition')
            return(invisible(NULL))
        }
        if(.mirtClusterEnv$MIRAI){
            if(requireNamespace("mirai", quietly = TRUE)){
                mirai::stop_cluster(.mirtClusterEnv$MIRTCLUSTER)
            }
        } else {
            if(requireNamespace("parallel", quietly = TRUE)){
                parallel::stopCluster(.mirtClusterEnv$MIRTCLUSTER)
            }
        }
        .mirtClusterEnv$MIRTCLUSTER <- NULL
        .mirtClusterEnv$MIRAI <- NULL
        .mirtClusterEnv$ncores <- 1L
        .mirtClusterEnv$omp_threads <- 1L
        return(invisible(NULL))
    }

    if(!is.null(.mirtClusterEnv$MIRTCLUSTER)){
        message(
            sprintf('mirtCluster() previously defined for %i clusters',
                    .mirtClusterEnv$ncores))
        return(invisible(NULL))
    }

    if(use_mirai){
        if(requireNamespace("mirai", quietly = TRUE)){
            if(is.numeric(spec))
                .mirtClusterEnv$MIRTCLUSTER <- mirai::make_cluster(spec, ...)
            else .mirtClusterEnv$MIRTCLUSTER <- spec
            .mirtClusterEnv$MIRAI <- TRUE
            .mirtClusterEnv$ncores <- length(.mirtClusterEnv$MIRTCLUSTER)
            mySapply(1L:.mirtClusterEnv$ncores*2L, function(x) invisible(NULL))
        }
    } else {
        if(requireNamespace("parallel", quietly = TRUE)){
            if(is.numeric(spec))
                .mirtClusterEnv$MIRTCLUSTER <- parallel::makeCluster(spec, ...)
            else .mirtClusterEnv$MIRTCLUSTER <- spec
            .mirtClusterEnv$MIRAI <- FALSE
            .mirtClusterEnv$ncores <- length(.mirtClusterEnv$MIRTCLUSTER)
            mySapply(1L:.mirtClusterEnv$ncores*2L, function(x) invisible(NULL))
        }
    }
    return(invisible(NULL))
}
