# valid itemtype inputs

Luo2001Set <- function(){
    nms <- c('alm', 'hcm', 'paralla', 'sslm')
    ret <- c(paste0('g', nms), nms)
    ret
}

#--------------------------------------------------------------------
# Item model definitions
# Only the classes not tied to one response format are defined here (custom, experimental).
# The others are in 02c-items-dichotomous.R, 02d-items-polytomous.R, and
# 02e-items-continuous.R

# item_args: a list with elements named after the items, each a list of options for that item.
# Returns one (validated, completed) list per item; NULL for items without item_args options
resolve_item_args <- function(item_args, itemnames, itemtype){
    if(is.null(item_args)) item_args <- list()
    if(!is.list(item_args))
        stop('item_args must be a list', call.=FALSE)
    if(length(item_args)){
        nms <- names(item_args)
        if(is.null(nms) || any(nms == ''))
            stop('All elements of item_args must be named after the items they apply to',
                 call.=FALSE)
        bad <- setdiff(nms, itemnames)
        if(length(bad))
            stop('item_args names do not match any item or shared setting (',
                 paste(names(shared_item_args()), collapse=', '), '): ', paste(bad, collapse=', '),
                 call.=FALSE)
    }
    ret <- vector('list', length(itemnames))
    for(i in seq_along(itemnames)){
        args <- item_args[[itemnames[i]]]
        FUN <- itemtype_definition(itemtype[i])$item_args
        if(!is.null(FUN)){
            ret[[i]] <- FUN(args, itemnames[i])
        } else if(length(args)){
            stop(sprintf('item_args not supported for itemtype \'%s\' (item %s): %s',
                         itemtype[i], itemnames[i],
                         paste(if(is.null(names(args))) 'unnamed' else names(args), collapse=', ')),
                 call.=FALSE)
        }
    }
    ret
}

# ----------------------------------------------------------------

setClass('custom', contains = 'AllItemsClass',
         representation = representation(name='character',
                                         P='function',
                                         gr='function',
                                         usegr='logical',
                                         hss='function',
                                         gen='function',
                                         usehss='logical',
                                         userdata='list',
                                         useuserdata='logical',
                                         derivType='character',
                                         derivType.hss='character'))

setMethod(
    f = "print",
    signature = signature(x = 'custom'),
    definition = function(x, ...){
        cat('Custom item object named:', x@name)
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'custom'),
    definition = function(object){
        print(object)
    }
)

# x is the object from createItem(), which has its parameters
setMethod(
    f = "InitItem",
    signature = signature(x = 'custom'),
    definition = function(x, item){
        x@itemclass <- 9L
        x@ncat <- item$K
        if(x@useuserdata) x@userdata <- list(item$test$customItemsData[[item$i]])
        x
    }
)

# the fixed effects are not used by custom items
setMethod(
    f = "AddFixedEffects",
    signature = signature(x = 'custom'),
    definition = function(x, item){
        set_fixed_design(x, item)
    }
)

setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'custom'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        a <- rep(.001, length(pick))
        a
    }
)

setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'custom'),
    definition = function(x){
    	stop('not written')
    }
)

setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'custom'),
    definition = function(x){
        x@par <- x@gen(x)
        x
    }
)

setMethod(
    f = "set_null_model",
    signature = signature(x = 'custom'),
    definition = function(x){
        stop('calculating null models for custom item types is ambiguous.',
             call. = FALSE)
    }
)

setMethod(
    f = "ProbTrace",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta, useDesign = TRUE, ot=0){
        if(x@useuserdata) return(x@P(x@par, Theta, x@ncat, x@userdata[[1L]]))
        else return(x@P(x@par, Theta, x@ncat))
    }
)

setMethod("initialize",
          'custom',
          function(.Object, name, par, est, parnames, lbound, ubound,
                   P, gr, hss, gen, userdata, derivType, derivType.hss, dps, dps2) {
              dummyfun <- function(...) return(NULL)
              names(est) <- names(par)
              usegr <- usehss <- useuserdata <- TRUE
              .Object@name <- name
              .Object@par <- par
              .Object@est <- est
              .Object@parnames <- parnames
              .Object@P <- P
              .Object@derivType <- derivType
              .Object@derivType.hss <- derivType.hss
              .Object@itemclass <- 999L
              .Object@dps <- dps
              .Object@dps2 <- dps2
              if(is.null(gr)){
                  .Object@gr <- dummyfun
                  usegr <- FALSE
              } else .Object@gr <- gr
              if(is.null(hss)){
                  .Object@hss <- dummyfun
                  usehss <- FALSE
              } else .Object@hss <- hss
              if(is.null(gen)){
                  .Object@gen <- function(object) object@par
              } else .Object@gen <- gen
              if(is.null(userdata)){
                  .Object@userdata <- list()
                  useuserdata <- FALSE
              } else .Object@userdata <- userdata
              .Object@usegr <- usegr
              .Object@usehss <- usehss
              .Object@useuserdata <- useuserdata
              .Object@lbound <- if(!is.null(lbound)) lbound else rep(-Inf, length(par))
              .Object@ubound <- if(!is.null(ubound)) ubound else rep(Inf, length(par))
              .Object
          }
)

setMethod(
    f = "Deriv",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        grad <- rep(0, length(x@par))
        hess <- matrix(0, length(x@par), length(x@par))
        if(x@usegr) grad <- x@gr(x, Theta)
        else grad[x@est] <- numerical_deriv(x@par[x@est], EML, obj=x,
                                            Theta=Theta, type=x@derivType)
        if(estHess){
            if(x@usehss) hess <- x@hss(x, Theta)
            else hess[x@est, x@est] <- numerical_deriv(x@par[x@est], EML, obj=x,
                                                       Theta=Theta, type=x@derivType.hss,
                                                       gradient=FALSE)
        }
        return(list(grad = grad, hess=hess))
    }
)

setMethod(
    f = "DerivTheta",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_DerivTheta(x, Theta)
    }
)

setMethod(
    f = "dP",
    signature = signature(x = 'custom', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_dP(x, Theta)
    }
)

# ----------------------------------------------------------------

# experimental itemtype (used as a template to create itemtypes). Edit this if you want to
# experiment with your own IRT models. See 01b-itemtype-definitions.R for the other options of
# define_itemtype(), and for the default methods, which can be replaced for this class (e.g., with
# analytical derivatives)

setClass("experimental", contains = 'AllItemsClass',
         representation = representation())

define_itemtype('experimental', ncat=2L, unidimensional=TRUE, null_itemtype=NA)

# parameter names, starting values, and which of the parameters are estimated
setMethod(
    f = "InitItem",
    signature = signature(x = 'experimental'),
    definition = function(x, item){
        set_pars(x, par=c(a=1, b=0), est=c(TRUE, TRUE))
    }
)

# probability trace line function. Must return a matrix with a trace line for each category
setMethod(
    f = "ProbTrace",
    signature = signature(x = 'experimental', Theta = 'matrix'),
    definition = function(x, Theta){
        a <- x@par[1L]
        b <- x@par[2L]
        p <- exp(a * (Theta - b)) / (1 + exp(a * (Theta - b)))
        p <- ifelse(p < 1e-10, 1e-10, p) #numerical constraints to avoid log() problems
        p <- ifelse(p > 1 - 1e-10, 1 - 1e-10, p)
        P <- cbind(1-p, p)
        return(P)
    }
)
