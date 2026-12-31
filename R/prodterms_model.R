# Model input for refitting (mod) with fixed values, or the values from refit_values(). Without
# product terms this is the number of latent traits. With product terms, such as (F1*F2), the syntax
# only declares the terms (here for the first item) because the parameter table supplied to pars
# contains the slopes that are estimated
prodterms_model <- function(mod, nitems = extract.mirt(mod, 'nitems')){
    nfact <- extract.mirt(mod, 'nfact')
    prodlist <- extract.mirt(mod, 'prodlist')
    if(!length(prodlist)) return(nfact)
    fnames <- extract.mirt(mod, 'factorNames')[seq_len(nfact)]
    terms <- sapply(prodlist, function(p) paste0('(', paste(fnames[p], collapse='*'), ')'))
    paste(c(paste0(fnames, ' = 1-', nitems), paste0(terms, ' = 1')), collapse='\n')
}
