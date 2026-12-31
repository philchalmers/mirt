# Information that an item (from extract.item()) provides about the latent traits when the model has
# product terms, such as (F1*F2). Theta only contains the latent traits. The products are functions of
# these traits rather than separate dimensions, so the slope of each response curve in the direction
# given by degrees uses the chain rule. Equivalent to iteminfo() when there are no product terms
iteminfo_products <- function(x, Theta, prodlist, degrees = NULL, total.info = TRUE){
    if(!length(prodlist))
        return(iteminfo(x, Theta, degrees=degrees, total.info=total.info))
    if(ncol(Theta) == 1L) degrees <- 0
    if(is.null(degrees))
        stop('Multidimensional information requires pre-specified angles in degrees', call.=FALSE)
    if(length(degrees) != ncol(Theta))
        stop('length of the degrees vector not equal to the number of factors', call.=FALSE)
    slopes <- function(Theta) # change in the response curves in this direction
        do.call(cbind, lapply(DerivTheta_latent(x, prodterms(Theta, prodlist))$grad, function(dP)
            rowSums(dP * prodterms_direction(Theta, prodlist, cos(d2r(degrees))))))
    P <- ProbTrace(x, add_item_design(x, prodterms(Theta, prodlist)))
    info <- slopes(Theta)^2 / P
    # trace lines are bounded near 0, where the slopes of products are otherwise unbounded in Theta
    info[P < 1.0001e-10] <- 0
    if(total.info) return(rowSums(info))
    if(ncol(Theta) == 1L){ # category information, as in ItemInfo2()
        h <- 1e-5
        info <- info - (slopes(Theta + h) - slopes(Theta - h)) / (2*h)
    }
    info
}

# change in the columns of prodterms(Theta, prodlist) when moving in the direction cosangle
prodterms_direction <- function(Theta, prodlist, cosangle){
    products <- matrix(0, nrow(Theta), length(prodlist))
    for(i in seq_along(prodlist)){
        tmp <- prodlist[[i]]
        for(j in seq_along(tmp)) # product rule
            products[ ,i] <- products[ ,i] + cosangle[tmp[j]] *
                apply(Theta[ , tmp[-j], drop=FALSE], 1L, prod)
    }
    cbind(matrix(cosangle, nrow(Theta), length(cosangle), byrow=TRUE), products)
}
