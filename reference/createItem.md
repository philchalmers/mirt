# Create a user-defined item type

Defines a new type of item for use when none of the `itemtype`s built
into [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) are
suitable. At a minimum, you supply starting values for the parameters
and a function that returns the probability of each response category.
The object returned can then be passed to the estimation functions with
`mirt(..., customItems = list())`, where each element in the list has a
unique name that is also used in the `itemtype` input (see the examples
below).

## Usage

``` r
createItem(
  name,
  par,
  est,
  P,
  gr = NULL,
  hss = NULL,
  gen = NULL,
  lbound = NULL,
  ubound = NULL,
  derivType = "Richardson",
  derivType.hss = "Richardson",
  bytecompile = TRUE
)
```

## Arguments

- name:

  a character string giving the name of the new item type

- par:

  a named vector of the starting values for the parameters

- est:

  a logical vector indicating which parameters should be freely
  estimated by default

- P:

  the probability function for the item, written in one of the following
  forms:

  `function(par, Theta, ncat){...}`

  or

  `function(par, Theta, ncat, itemdata){...}`

  where `par` is the vector of item parameters, `Theta` is a matrix of
  latent trait values, `ncat` is the number of response categories, and
  `itemdata` (optional) is the additional information supplied for the
  item through the `customItemsData` input in estimation functions such
  as [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md).
  Other argument names may be used, provided that they are in this
  order.

  The function must return a `matrix` of probabilities with one row for
  each row in `Theta` and one column for each response category (first
  column is category 1, second is category 2, etc)

- gr:

  an optional function returning the gradient (vector of first
  derivatives) of the log-likelihood, which can make the estimation
  faster. The function must be of the form `gr(x, Theta)`, where `x` is
  the object defined by `createItem()` and `Theta` is a matrix of latent
  trait parameters. Tabulated (EM) or raw (MHRM) data are located in the
  `x@dat` slot, and are used to form the complete data log-likelihood.
  If not specified a numeric approximation will be used

- hss:

  an optional function returning the Hessian (matrix of second
  derivatives) of the log-likelihood. If not specified a numeric
  approximation will be used (required for the MH-RM algorithm only).
  The input is identical to the `gr` argument

- gen:

  a function used when `GenRandomPars = TRUE` is passed to the
  estimation function to generate random starting values. Function must
  be of the form `function(object) ...` and must return a vector with
  properties equivalent to the `par` object. If NULL, parameters will
  remain at the defined starting values by default

- lbound:

  optional vector indicating the lower bounds of the parameters. If not
  specified then the bounds will be set to -Inf

- ubound:

  optional vector indicating the upper bounds of the parameters. If not
  specified then the bounds will be set to Inf

- derivType:

  how to compute the gradient when `gr` is not specified. Default is the
  numerical `'Richardson'` extrapolation method; see
  [`numerical_deriv`](https://philchalmers.github.io/mirt/reference/numerical_deriv.md)
  for details and other options. Can also be `'symbolic'` to derive the
  gradient directly from the code in `P`, which is potentially the most
  accurate method, though it may fail depending on how `P` was written

- derivType.hss:

  same as `derivType`, but for computing the Hessian when `hss` is not
  specified

- bytecompile:

  logical; where applicable, byte compile the functions provided so that
  they run faster? Default is `TRUE`

## Details

If the same item definition should be reused with different information
for each item (e.g., with different Q-matrices), this information can be
supplied with `mirt(..., customItemsData = list())`, where the list has
the same length as the number of items. For further examples of how this
function can be used, such as for fitting unfolding-type models, see Liu
and Chalmers (2018).

Note that [`summary()`](https://rdrr.io/r/base/summary.html) cannot
compute standardized loadings for user-defined items, because these may
not have any slope parameters. Loadings of .001 are shown as
place-holders instead.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Liu, C.-W. and Chalmers, R. P. (2018). Fitting item response unfolding
models to Likert-scale data using mirt in R. *PLoS ONE, 13*, 5.
[doi:10.1371/journal.pone.0196292](https://doi.org/10.1371/journal.pone.0196292)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

name <- 'old2PL'
par <- c(a = .5, b = -2)
est <- c(TRUE, TRUE)
P.old2PL <- function(par,Theta, ncat){
     a <- par[1]
     b <- par[2]
     P1 <- 1 / (1 + exp(-1*a*(Theta - b)))
     cbind(1-P1, P1)
}

x <- createItem(name, par=par, est=est, P=P.old2PL)

# So, let's estimate it!
dat <- expand.table(LSAT7)
sv <- mirt(dat, 1, c(rep('2PL',4), 'old2PL'), customItems=list(old2PL=x), pars = 'values')
tail(sv) #looks good
#>    group   item     class parname parnum value lbound ubound   est const nconst
#> 15   all Item.4      dich       g     15   0.0      0      1 FALSE  none   none
#> 16   all Item.4      dich       u     16   1.0      0      1 FALSE  none   none
#> 17   all Item.5    custom       a     17   0.5   -Inf    Inf  TRUE  none   none
#> 18   all Item.5    custom       b     18  -2.0   -Inf    Inf  TRUE  none   none
#> 19   all  GROUP GroupPars  MEAN_1     19   0.0   -Inf    Inf FALSE  none   none
#> 20   all  GROUP GroupPars  COV_11     20   1.0      0    Inf FALSE  none   none
#>    prior.type prior_1 prior_2
#> 15       none     NaN     NaN
#> 16       none     NaN     NaN
#> 17       none     NaN     NaN
#> 18       none     NaN     NaN
#> 19       none     NaN     NaN
#> 20       none     NaN     NaN
mod <- mirt(dat, 1, c(rep('2PL',4), 'old2PL'), customItems=list(old2PL=x))
coef(mod)
#> $Item.1
#>        a1     d g u
#> par 0.988 1.856 0 1
#> 
#> $Item.2
#>        a1     d g u
#> par 1.081 0.808 0 1
#> 
#> $Item.3
#>        a1     d g u
#> par 1.707 1.805 0 1
#> 
#> $Item.4
#>        a1     d g u
#> par 0.765 0.486 0 1
#> 
#> $Item.5
#>         a     b
#> par 0.736 -2.52
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 
mod2 <- mirt(dat, 1, c(rep('2PL',4), 'old2PL'), customItems=list(old2PL=x), method = 'MHRM')
coef(mod2)
#> $Item.1
#>        a1     d g u
#> par 0.965 1.842 0 1
#> 
#> $Item.2
#>        a1     d g u
#> par 1.093 0.809 0 1
#> 
#> $Item.3
#>        a1     d g u
#> par 1.747 1.822 0 1
#> 
#> $Item.4
#>        a1     d g u
#> par 0.779 0.487 0 1
#> 
#> $Item.5
#>         a      b
#> par 0.752 -2.474
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 

# same definition as above, but using symbolic derivative computations
# (can be more accurate/stable)
xs <- createItem(name, par=par, est=est, P=P.old2PL, derivType = 'symbolic')
mod <- mirt(dat, 1, c(rep('2PL',4), 'old2PL'), customItems=list(old2PL=xs))
coef(mod, simplify=TRUE)
#> $items
#>           a1     d  g  u     a     b
#> Item.1 0.988 1.856  0  1    NA    NA
#> Item.2 1.081 0.808  0  1    NA    NA
#> Item.3 1.707 1.805  0  1    NA    NA
#> Item.4 0.765 0.486  0  1    NA    NA
#> Item.5    NA    NA NA NA 0.736 -2.52
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

# several secondary functions supported
M2(mod, calcNull=FALSE)
#>         X2 df     p RMSEA RMSEA_5 RMSEA_95 SRMSR
#> M2* 11.938  5 0.036 0.037   0.009    0.065 0.032
itemfit(mod)
#>     item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1 Item.1  4.751       2      0.037  0.093
#> 2 Item.2 14.451       2      0.079  0.001
#> 3 Item.3  1.272       2      0.000  0.529
#> 4 Item.4  5.237       2      0.040  0.073
#> 5 Item.5  0.941       2      0.000  0.625
fscores(mod, full.scores=FALSE)
#>       Item.1 Item.2 Item.3 Item.4 Item.5     F1 SE_F1
#>  [1,]      0      0      0      0      0 -1.870 0.693
#>  [2,]      0      0      0      0      1 -1.527 0.674
#>  [3,]      0      0      0      1      0 -1.514 0.673
#>  [4,]      0      0      0      1      1 -1.185 0.665
#>  [5,]      0      0      1      0      0 -1.094 0.665
#>  [6,]      0      0      1      0      1 -0.766 0.672
#>  [7,]      0      0      1      1      0 -0.753 0.673
#>  [8,]      0      0      1      1      1 -0.411 0.692
#>  [9,]      0      1      0      0      0 -1.372 0.668
#> [10,]      0      1      0      0      1 -1.046 0.665
#> [11,]      0      1      0      1      0 -1.033 0.665
#> [12,]      0      1      0      1      1 -0.703 0.675
#> [13,]      0      1      1      0      0 -0.609 0.680
#> [14,]      0      1      1      0      1 -0.258 0.704
#> [15,]      0      1      1      1      0 -0.243 0.705
#> [16,]      0      1      1      1      1  0.141 0.741
#> [17,]      1      0      0      0      0 -1.414 0.670
#> [18,]      1      0      0      0      1 -1.087 0.665
#> [19,]      1      0      0      1      0 -1.074 0.665
#> [20,]      1      0      0      1      1 -0.746 0.673
#> [21,]      1      0      1      0      0 -0.652 0.677
#> [22,]      1      0      1      0      1 -0.303 0.700
#> [23,]      1      0      1      1      0 -0.289 0.702
#> [24,]      1      0      1      1      1  0.090 0.736
#> [25,]      1      1      0      0      0 -0.934 0.667
#> [26,]      1      1      0      0      1 -0.601 0.680
#> [27,]      1      1      0      1      0 -0.588 0.681
#> [28,]      1      1      0      1      1 -0.235 0.706
#> [29,]      1      1      1      0      0 -0.131 0.715
#> [30,]      1      1      1      0      1  0.265 0.754
#> [31,]      1      1      1      1      0  0.282 0.755
#> [32,]      1      1      1      1      1  0.727 0.801
plot(mod)


# fit the same model, but specify gradient function explicitly (use of a browser() may be helpful)
gr <- function(x, Theta){
     # browser()
     a <- x@par[1]
     b <- x@par[2]
     P <- probtrace(x, Theta)
     PQ <- apply(P, 1, prod)
     r_P <- x@dat / P
     grad <- numeric(2)
     grad[2] <- sum(-a * PQ * (r_P[,2] - r_P[,1]))
     grad[1] <- sum((Theta - b) * PQ * (r_P[,2] - r_P[,1]))

     ## check with internal numerical form to be safe
     # numerical_deriv(x@par[x@est], mirt:::EML, obj=x, Theta=Theta)
     grad
}

x <- createItem(name, par=par, est=est, P=P.old2PL, gr=gr)
mod <- mirt(dat, 1, c(rep('2PL',4), 'old2PL'), customItems=list(old2PL=x))
coef(mod, simplify=TRUE)
#> $items
#>           a1     d  g  u     a     b
#> Item.1 0.988 1.856  0  1    NA    NA
#> Item.2 1.081 0.808  0  1    NA    NA
#> Item.3 1.707 1.805  0  1    NA    NA
#> Item.4 0.765 0.486  0  1    NA    NA
#> Item.5    NA    NA NA NA 0.736 -2.52
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

### non-linear
name <- 'nonlin'
par <- c(a1 = .5, a2 = .1, d = 0)
est <- c(TRUE, TRUE, TRUE)
P.nonlin <- function(par,Theta, ncat=2){
     a1 <- par[1]
     a2 <- par[2]
     d <- par[3]
     P1 <- 1 / (1 + exp(-1*(a1*Theta + a2*Theta^2 + d)))
     cbind(1-P1, P1)
}

x2 <- createItem(name, par=par, est=est, P=P.nonlin)

mod <- mirt(dat, 1, c(rep('2PL',4), 'nonlin'), customItems=list(nonlin=x2))
coef(mod)
#> $Item.1
#>        a1     d g u
#> par 0.983 1.853 0 1
#> 
#> $Item.2
#>        a1     d g u
#> par 1.087 0.809 0 1
#> 
#> $Item.3
#>        a1     d g u
#> par 1.708 1.805 0 1
#> 
#> $Item.4
#>        a1     d g u
#> par 0.762 0.486 0 1
#> 
#> $Item.5
#>        a1    a2     d
#> par 0.807 0.066 1.818
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 

### nominal response model (Bock 1972 version)
Tnom.dev <- function(ncat) {
   T <- matrix(1/ncat, ncat, ncat - 1)
   diag(T[-1, ]) <-  diag(T[-1, ]) - 1
   return(T)
}

name <- 'nom'
par <- c(alp=c(3,0,-3),gam=rep(.4,3))
est <- rep(TRUE, length(par))
P.nom <- function(par, Theta, ncat){
   alp <- par[1:(ncat-1)]
   gam <- par[ncat:length(par)]
   a <- Tnom.dev(ncat) %*% alp
   c <- Tnom.dev(ncat) %*% gam
   z <- matrix(0, nrow(Theta), ncat)
   for(i in 1:ncat)
       z[,i] <- a[i] * Theta + c[i]
   P <- exp(z) / rowSums(exp(z))
   P
}

nom1 <- createItem(name, par=par, est=est, P=P.nom)
# }

if (FALSE) { # \dontrun{
nommod <- mirt(Science, 1, 'nom1', customItems=list(nom1=nom1))
coef(nommod)
Tnom.dev(4) %*% coef(nommod)[[1]][1:3] #a
Tnom.dev(4) %*% coef(nommod)[[1]][4:6] #d

} # }
```
