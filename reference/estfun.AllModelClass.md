# Extract Empirical Estimating Functions

A function for extracting the empirical estimating functions of a fitted
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md),
or [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md)
model. This is the derivative of the log-likelihood with respect to the
parameter vector, evaluated at the observed (case-wise) data. In other
words, this function returns the case-wise scores, evaluated at the
fitted model parameters. Currently, models fitted via the `EM` or `BL`
method are supported. For the computations, the internal `Theta` grid of
the model is being used which was already used during the estimation of
the model itself along with its matching normalized density.

## Usage

``` r
estfun.AllModelClass(
  x,
  weights = extract.mirt(x, "survey.weights"),
  centering = FALSE
)
```

## Arguments

- x:

  a fitted model object of class `SingleGroupClass`,
  `MultipleGroupClass`, or `DiscreteClass`

- weights:

  by default, the `survey.weights` which were (optionally) specified
  when fitting the model are included to calculate the scores. If
  specified by the user, this should be a numeric vector of length equal
  to the total sample size. Note that if not all cases were weighted
  equally when fitting the model, the weights must be corrected by
  taking their square root if the scores are being used to compute the
  outer product of gradients (OPG) estimate of the variance-covariance
  matrix (see examples below).

- centering:

  a boolean variable that allows the centering of the case-wise scores
  (i.e., setting their expected values to 0). If the case-wise scores
  were obtained from maximum likelihood estimates, this setting does not
  affect the result.

## Value

An n x k matrix corresponding to n observations and k parameters

## See also

[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md),
[`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md)

## Author

Lennart Schneider <lennart.sch@web.de> and Phil Chalmers; centering
argument contributed by Rudolf Debelak
(<rudolf.debelak@psychologie.uzh.ch>)

## Examples

``` r

# \donttest{
# fit a 2PL on the LSAT7 data and get the scores
mod1 <- mirt(expand.table(LSAT7), 1, SE = TRUE, SE.type = "crossprod")
sc1 <- estfun.AllModelClass(mod1)
# get the gradient
colSums(sc1)
#>          a1.1           d.2          a1.5           d.6          a1.9 
#> -0.0012980573  0.0016522448 -0.0009592083  0.0014817857  0.0030153768 
#>          d.10         a1.13          d.14         a1.17          d.18 
#>  0.0014214207 -0.0050953381  0.0016403741 -0.0024369453  0.0019000063 
# calculate the OPG estimate of the variance-covariance matrix "by hand"
vc1 <- vcov(mod1)
all.equal(crossprod(sc1), chol2inv(chol(vc1)), check.attributes = FALSE)
#> [1] TRUE

# Discrete group
modd <- mdirt(expand.table(LSAT7), 2, SE = TRUE, SE.type = "crossprod")
sc1 <- estfun.AllModelClass(modd)
# get the gradient
colSums(sc1)
#>        a1.1        a2.2        a1.3        a2.4        a1.5        a2.6 
#> 0.010556100 0.012533394 0.015994245 0.016832573 0.021043233 0.020842513 
#>        a1.7        a2.8        a1.9       a2.10       c1.11 
#> 0.013694253 0.011470847 0.007827056 0.009231532 0.059032787 
# calculate the OPG estimate of the variance-covariance matrix "by hand"
vc1 <- vcov(modd)
all.equal(crossprod(sc1), chol2inv(chol(vc1)), check.attributes = FALSE)
#> [1] TRUE

# fit a multiple group 2PL and do the same as above
group <- rep(c("G1", "G2"), 500)
mod2 <- multipleGroup(expand.table(LSAT7), 1, group, SE = TRUE,
  SE.type = "crossprod")
sc2 <- estfun.AllModelClass(mod2)
colSums(sc2)
#>          a1.1           d.2          a1.5           d.6          a1.9 
#> -1.195090e-04 -2.782673e-04  2.122656e-04 -5.219543e-04  1.431370e-03 
#>          d.10         a1.13          d.14         a1.17          d.18 
#>  9.335597e-04  1.008345e-03 -1.991258e-04 -2.199985e-04 -5.078022e-04 
#>         a1.23          d.24         a1.27          d.28         a1.31 
#> -3.221901e-04 -6.303950e-04  1.672133e-04 -3.271195e-04  1.200294e-04 
#>          d.32         a1.35          d.36         a1.39          d.40 
#> -3.263198e-05  7.541576e-04 -1.426995e-04  4.545310e-04  2.953387e-04 
vc2 <- vcov(mod2)
all.equal(crossprod(sc2), chol2inv(chol(vc2)), check.attributes = FALSE)
#> [1] TRUE

# fit a bifactor model with 2 specific factors and do the same as above
mod3 <- bfactor(expand.table(LSAT7), c(2, 2, 1, 1, 2), SE = TRUE,
  SE.type = "crossprod")
#> 
#> 
#> Calculating information matrix...
sc3 <- estfun.AllModelClass(mod3)
colSums(sc3)
#>          a1.1          a3.3           d.4          a1.7          a3.9 
#>  1.419507e-03  3.368176e-04 -1.508604e-05  6.068012e-04 -7.148554e-03 
#>          d.10         a1.13         a2.14          d.16         a1.19 
#>  4.858443e-04  9.747999e-05 -1.191961e-02  1.879968e-04  9.324793e-04 
#>         a2.20          d.22         a1.25         a3.27          d.28 
#> -6.281691e-03 -5.622772e-05 -6.933449e-04 -5.367476e-03  1.437887e-04 
vc3 <- vcov(mod3)
all.equal(crossprod(sc3), chol2inv(chol(vc3)), check.attributes = FALSE)
#> [1] TRUE

# fit a 2PL not weighting all cases equally
survey.weights <- c(rep(2, sum(LSAT7$freq) / 2), rep(1, sum(LSAT7$freq) / 2))
survey.weights <- survey.weights / sum(survey.weights) * sum(LSAT7$freq)
mod4 <- mirt(expand.table(LSAT7), 1, SE = TRUE, SE.type = "crossprod",
  survey.weights = survey.weights)
sc4 <- estfun.AllModelClass(mod4,
  weights = extract.mirt(mod4, "survey.weights"))
# get the gradient
colSums(sc4)
#>          a1.1           d.2          a1.5           d.6          a1.9 
#> -3.647537e-03 -8.615222e-05  1.476165e-03 -8.672373e-05  5.583740e-03 
#>          d.10         a1.13          d.14         a1.17          d.18 
#> -2.396016e-04 -2.456277e-03 -1.567722e-04 -2.287025e-03  8.947433e-05 
# to calculate the OPG estimate of the variance-covariance matrix "by hand",
# the weights must be adjusted by taking their square root
sc4_crp <- estfun.AllModelClass(mod4,
  weights = sqrt(extract.mirt(mod4, "survey.weights")))
vc4 <- vcov(mod4)
all.equal(crossprod(sc4_crp), chol2inv(chol(vc4)), check.attributes = FALSE)
#> [1] TRUE

# }
```
