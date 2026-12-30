# Every itemtype is defined by one call to define_itemtype(), placed next to its S4 class in
# 02b-item_methods.R to 02e-items-continuous.R. To add an itemtype:
#
#   1. setClass('myitem', contains='AllItemsClass')
#   2. a ProbTrace() method that returns the category probabilities. The other methods have
#      defaults (below), with numerical derivatives. Replace these when they are too slow or, for
#      ExtractLambdas(), ExtractZetas(), and set_null_model(), when the parameters are not
#      ordered as c(slopes, other parameters)
#   3. define_itemtype('myitem', start=function(item) ...), with the parameter names, starting
#      values, and which of the parameters are estimated
#
# See 'experimental' in 02b-item_methods.R for a complete example. The equations and advice for
# users go in the help page, itemtypes.R.

itemtype_definitions <- new.env()

# name: the itemtype(s) that users supply. The same definition is used for all of the names
# class: S4 class of the item. If there are two, the first is for items with 2 categories and the
#   second is for items with more
# start: function(item) that returns a list with the elements
#     par     named vector of starting values, without the fixed effects of mixedmirt()/itemdesign
#     est     logical, whether each parameter is estimated
#     lbound, ubound   (optional) bounds of the parameters. Default is -Inf and Inf
#     slots   (optional) list of values for the additional slots of the class
#   See item_input() for the contents of item
# finish: function(pars, item) to modify the output of start() after the fixed effects are added
# create: function(item) that returns the S4 object. Only for items that do not use start()
# setup: function(test) for starting values that depend on all of the items. Run once, and
#   available as item$setup
# item_args: function(args, itemname) that checks the item_args input and adds the defaults
# categories: function(x, ncat, args, itemname) that returns the possible responses for the data
#   x of the item, when these are not the observed values. ncat is technical$customK or NULL
# itemclass: integer code of the item in the C++ code (see traceLinePts.cpp and dpars.cpp), one for
#   each class. 9 for items without C++ code (shared with 'ideal', the only compiled item with 9)
# compiled: which of the 'trace' lines and 'deriv'atives are available in C++
# ncat: required number of categories
# min_ncat: smallest number of categories
# unidimensional: only available for models with one factor?
# fixed_effects: are fixed effects of the items or persons (fixed.design slot) supported? TRUE, FALSE,
#   'itemdesign' if only with the itemdesign input of mirt(), or 'mixedmirt' if only in mixedmirt().
#   ProbTrace() and the derivatives then receive cbind(fixed.design, Theta), while x@nfact and the
#   first elements of x@par include the fixed effects
# intercepts: how the data-based item$intercepts are computed. One of 'cumulative', 'adjacent'
#   (categories are compared to the first category), or 'keyed' (the keyed category)
# key: 'required' or 'optional' if the item uses the scoring key
# start_guess, start_upper: replace default bounds of 0 and 1 by starting values of .15 and .85?
# null_itemtype: itemtype used in the null model (CFI and TLI). NULL to use the itemtype itself, and
#   NA if the null model is not computed
# free_variance: is the latent variance estimated when all items have this type (Rasch models)?
# ordinal: do the categories have an order, so that the total scores are informative?
# raw_counts: are the responses counts, which are not recoded to consecutive integers?
# count: count models without an upper limit
# continuous: continuous responses
# spline: spline-based item, which needs a fixed quadrature grid
define_itemtype <- function(name, class = name, start = NULL, finish = NULL, create = NULL,
                            setup = NULL, item_args = NULL, categories = NULL,
                            itemclass = 9L, compiled = character(), ncat = NULL, min_ncat = 2L,
                            unidimensional = FALSE, fixed_effects = FALSE,
                            intercepts = 'cumulative', key = NULL,
                            start_guess = FALSE, start_upper = FALSE,
                            null_itemtype = NULL, free_variance = FALSE, ordinal = FALSE,
                            raw_counts = FALSE, count = FALSE, continuous = FALSE, spline = FALSE){
    stopifnot(is.function(start) || is.function(create))
    stopifnot(length(itemclass) == length(class))
    stopifnot(fixed_effects %in% c(TRUE, 'itemdesign', 'mixedmirt', FALSE))
    stopifnot(intercepts %in% c('cumulative', 'adjacent', 'keyed'))
    stopifnot(all(compiled %in% c('trace', 'deriv')))
    definition <- as.list(environment())
    for(nm in name){
        if(exists(nm, envir=itemtype_definitions, inherits=FALSE))
            stop('itemtype \'', nm, '\' is already defined', call.=FALSE)
        definition$name <- nm
        assign(nm, definition, envir=itemtype_definitions)
    }
    invisible(NULL)
}

# NULL for itemtypes that are not defined (e.g., the names in customItems)
itemtype_definition <- function(itemtype)
    get0(itemtype, envir=itemtype_definitions, inherits=FALSE)

# does each itemtype have this property? For example, itemtype_is(itemtype, 'raw_counts')
itemtype_is <- function(itemtype, property, value = TRUE)
    itemtype %in% itemtypes_with(property, value)

# names of the itemtypes with this property
itemtypes_with <- function(property, value = TRUE){
    pick <- vapply(as.list(itemtype_definitions, all.names=TRUE), function(x)
        !is.null(x[[property]]) && isTRUE(x[[property]] %in% value), logical(1L))
    sort(names(pick)[pick])
}

Valid_iteminputs <- function() sort(names(itemtype_definitions))

# classes of the itemtypes for which FUN(definition) is TRUE
itemtype_classes <- function(FUN){
    ret <- lapply(as.list(itemtype_definitions, all.names=TRUE), function(x) if(FUN(x)) x$class)
    unique(unlist(ret, use.names=FALSE))
}

ordinal_classes <- function() itemtype_classes(function(x) x$ordinal)

# classes that use the R functions instead of those written in C++
Use_R_ProbTrace <- function()
    c('custom', itemtype_classes(function(x) !('trace' %in% x$compiled)))

Use_R_Deriv <- function()
    c('custom', itemtype_classes(function(x) !('deriv' %in% x$compiled)))

continuous_itemtypes <- function() itemtypes_with('continuous')

count_itemtypes <- function() itemtypes_with('count')

# itemtypes that keep their raw counts as categories (no remapping, minimum of 0)
raw_count_itemtypes <- function() itemtypes_with('raw_counts')

# itemtypes used for the null model. NA if the null model is not available
null_itemtypes <- function(itemtype)
    vapply(itemtype, function(x){
        ret <- itemtype_definition(x)$null_itemtype
        if(is.null(ret)) x else as.character(ret)
    }, character(1L), USE.NAMES=FALSE)

#--------------------------------------------------------------------
# Creating the items

# The input of the start(), finish(), and create() functions
#   i, name, itemtype, K (number of categories)
#   nfact: number of factors, without fixed effects
#   slopes, est_slopes: starting values and pattern of the factor loadings
#   intercepts: data-based intercepts
#   guess, upper: lower and upper bounds, on the logit scale
#   args: output of the item_args() function of the itemtype
#   gpcm_mat, monopoly.k, key, item.Q, spline_args: other settings of this item (NULL if not used)
#   setup: output of the setup() function of the itemtype
#   test: list with the values for all of the items (see LoadPars())
# and, only for finish() and create(),
#   nfixedeffects, fixed.design
item_input <- function(i, test, setup){
    list(i=i, name=test$itemnames[i], itemtype=test$itemtype[i], K=as.integer(test$K[i]),
         nfact=test$nfact, slopes=test$lambdas[i, ], est_slopes=test$estLambdas[i, ],
         intercepts=test$zetas[[i]], guess=test$guess[i], upper=test$upper[i],
         args=test$item_args[[i]],
         gpcm_mat=if(length(test$gpcm_mats)) test$gpcm_mats[[i]],
         monopoly.k=test$monopoly.k[i], key=test$key[i],
         item.Q=if(length(test$item.Q)) test$item.Q[[i]],
         spline_args=test$spline_args[[test$itemnames[i]]],
         setup=setup, test=test)
}

# parameter names for the slopes
slope_names <- function(nfact) paste0('a', seq_len(nfact))

# create an item from the output of start(), after the fixed effects were added
new_item <- function(definition, pars, item){
    pick <- if(length(definition$class) == 2L && item$K > 2L) 2L else 1L
    np <- length(pars$par)
    bound <- function(x, default){
        if(is.null(x)) return(rep(default, np))
        c(rep(default, np - length(x)), unname(x))
    }
    args <- list(definition$class[pick], par=pars$par, est=pars$est, parnames=names(pars$est),
                 lbound=bound(pars$lbound, -Inf), ubound=bound(pars$ubound, Inf))
    do.call(new, c(args, item_slots(definition$itemclass[pick], np, item), pars$slots))
}

# slots that every item needs
item_slots <- function(itemclass, npars, item)
    list(itemclass=itemclass, nfact=as.integer(item$nfact + item$nfixedeffects), ncat=item$K,
         nfixedeffects=item$nfixedeffects, fixed.design=item$fixed.design, any.prior=FALSE,
         prior.type=rep(0L, npars), prior_1=rep(NaN, npars), prior_2=rep(NaN, npars))

# user-defined item from createItem()
load_custom_item <- function(x, item, userdata){
    slots <- item_slots(9L, length(x@par), item)
    for(nm in names(slots)) slot(x, nm) <- slots[[nm]]
    if(x@useuserdata) x@userdata <- list(userdata)
    x
}

# Stop if the itemtypes cannot be used with this model
check_itemtypes <- function(definitions, itemtype, K, nfact, nfixedeffects, mixedmirt){
    for(i in seq_along(definitions)){
        x <- definitions[[i]]
        if(is.null(x)) next
        if(x$unidimensional && nfact > 1L)
            stop(sprintf('Multidimensional model not supported (itemtype \'%s\' is unidimensional)',
                         itemtype[i]), call.=FALSE)
        if(nfixedeffects > 0L &&
           !(x$fixed_effects %in% c(TRUE, if(mixedmirt) 'mixedmirt' else 'itemdesign')))
            stop(sprintf('itemtype \'%s\' does not currently support %s', itemtype[i],
                         if(mixedmirt) 'fixed effects in mixedmirt()' else 'the itemdesign input'),
                 call.=FALSE)
        if(!is.null(x$ncat) && K[i] != x$ncat)
            stop(sprintf('Item %i requires exactly %i unique categories', i, x$ncat), call.=FALSE)
        if(K[i] < x$min_ncat)
            stop(sprintf('Item %i requires at least %i categories (itemtype \'%s\')', i, x$min_ncat,
                         itemtype[i]), call.=FALSE)
    }
    invisible(NULL)
}

#--------------------------------------------------------------------
# Default methods. These assume that the first nfact parameters are the slopes, and that
# larger values of the slopes and traits are related to the responses

setMethod(
    f = "print",
    signature = signature(x = 'AllItemsClass'),
    definition = function(x, ...){
        cat('Item object of class:', class(x))
    }
)

setMethod(
    f = "show",
    signature = signature(object = 'AllItemsClass'),
    definition = function(object){
        print(object)
    }
)

# the slopes (a vector of length nfact)
setMethod(
    f = "ExtractLambdas",
    signature = signature(x = 'AllItemsClass'),
    definition = function(x, include_fixed = TRUE){
        pick <- if(include_fixed)
            seq_len(x@nfact) else (x@nfixedeffects + 1):x@nfact
        x@par[pick]
    }
)

# the intercepts
setMethod(
    f = "ExtractZetas",
    signature = signature(x = 'AllItemsClass'),
    definition = function(x){
        x@par[-seq_len(x@nfact)]
    }
)

# random starting values, e.g., for mirt(..., GenRandomPars = TRUE)
setMethod(
    f = "GenRandomPars",
    signature = signature(x = 'AllItemsClass'),
    definition = function(x){
        nother <- length(x@par) - x@nfact
        par <- c(rlnorm(x@nfact, .2, .2), x@par[-seq_len(x@nfact)] + rnorm(nother, sd=.5))
        par <- pmin(pmax(par, x@lbound), x@ubound)
        x@par[x@est] <- par[x@est]
        x
    }
)

# model without a latent trait, used for CFI and TLI
setMethod(
    f = "set_null_model",
    signature = signature(x = 'AllItemsClass'),
    definition = function(x){
        x@par[seq_len(x@nfact)] <- 0
        x@est[seq_len(x@nfact)] <- FALSE
        x
    }
)

# complete-data gradient and Hessian of the item parameters
setMethod(
    f = "Deriv",
    signature = signature(x = 'AllItemsClass', Theta = 'matrix'),
    definition = function(x, Theta, estHess = FALSE, offterm = numeric(1L)){
        grad <- rep(0, length(x@par))
        hess <- matrix(0, length(x@par), length(x@par))
        if(any(x@est)){
            grad[x@est] <- numerical_deriv(x@par[x@est], EML, obj=x, Theta=Theta)
            if(estHess)
                hess[x@est, x@est] <- numerical_deriv(x@par[x@est], EML, obj=x, Theta=Theta,
                                                      gradient=FALSE)
        }
        list(grad=grad, hess=hess)
    }
)

# first and second derivatives of the trace lines with respect to Theta
setMethod(
    f = "DerivTheta",
    signature = signature(x = 'AllItemsClass', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_DerivTheta(x, Theta)
    }
)

# derivatives of the expected score with respect to the item parameters
setMethod(
    f = "dP",
    signature = signature(x = 'AllItemsClass', Theta = 'matrix'),
    definition = function(x, Theta){
        numDeriv_dP(x, Theta)
    }
)
