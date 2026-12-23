#' Standard errors for transformed parameters (delta method)
#'
#' Computes the standard error of a quantity that is calculated from estimated parameters, such as
#' a ratio or difference of two estimates. You supply an R function that performs the
#' transformation, and the required derivatives are found numerically
#' (via \code{\link{numerical_deriv}}), so no formulas need to be worked out by hand. This can also be
#' useful for checking results that were derived analytically.
#'
#' @param fn a function that computes the new quantity of interest from the parameters.
#'   Must be of the form \code{fn(par, ...)}, or more simply
#'   \code{fn(par)}, and return a numeric vector with one element
#' @param par numeric vector of parameter estimates passed to \code{fn(par)}
#'   (typically maximum-likelihood estimates)
#' @param acov the covariance matrix of the parameter estimates (e.g., from \code{vcov()})
#' @param ... additional arguments passed to \code{fn}
#'
#' @export
#' @return a list with the transformed parameter, its sampling variance,
#'   and its standard error
#'
#' @examples
#'
#' # Slightly modified example from ?msm::deltamethod
#' # Multiple linear regression, E(y) = alpha + beta1 x + beta2 g
#' x <- 1:100
#' g <- rep(0:1, each=50)
#' y <- rnorm(100, 4*x, 5)
#' toy.lm <- lm(y ~ x + g)
#' estmean <- coef(toy.lm)
#' estvar <- vcov(toy.lm)
#'
#' # Estimate of (1 / (b0 + b1)) and (1 / (b0 + b1 + b2))
#' 1 / (estmean[1] + estmean[2])
#' 1 / (estmean[1] + estmean[2] + estmean[3])
#'
#' \dontrun{
#' ## Approximate standard error
#' msm::deltamethod (~ 1 / (x1 + x2), estmean, estvar)
#' msm::deltamethod (~ 1 / (x1 + x2 + x3), estmean, estvar)
#' }
#'
#' # with DeltaMethod
#' fn <- function(par) 1 / sum(par[1:2])
#' fn2 <- function(par) 1 / sum(par[1:3])
#' DeltaMethod(fn, estmean, estvar)$se
#' DeltaMethod(fn2, estmean, estvar)$se
#'
#' # index argument for easier flexibility
#' fn <- function(par, index) 1 / sum(par[index])
#' DeltaMethod(fn, estmean, estvar, index=1:2)$se
#' DeltaMethod(fn, estmean, estvar, index=1:3)$se
#'
DeltaMethod <- function(fn, par, acov, ...){
    stopifnot(length(par) == ncol(acov))
    vals <- unname(fn(par, ...))
    dfn <- matrix(numerical_deriv(par, fn, ...), 1)
    acov_vals <- dfn %*% acov %*% t(dfn)
    ret <- list(fn_par=vals, acov=acov_vals,
                se=sqrt(diag(acov_vals)))
    ret
}
