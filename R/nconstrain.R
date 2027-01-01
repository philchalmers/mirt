# Equality constraints with a negative sign, technical = list(nconstrain = ). Within the estimation
# functions these are added to the equality constraints, and marked with an attribute so that the
# second parameter is set to the negative of the first. Fitted models store them separately
signed_constrain <- function(constrain, nconstrain){
    c(as.list(constrain), lapply(nconstrain, function(x) structure(x, negative=TRUE)))
}

constrain_sign <- function(con) if(isTRUE(attr(con, 'negative'))) -1 else 1

# equality constraints only
positive_constrain <- function(constrain){
    Filter(function(con) constrain_sign(con) == 1, constrain)
}

# constraints of a fitted model, including those with a negative sign
model_constrain <- function(mod) signed_constrain(mod@Model$constrain, mod@Model$nconstrain)
