# Export parameters to the plink package

Converts the item parameters from a fitted model to the format used by
the `plink` package, which can be used for linking and equating tests.

## Usage

``` r
read.mirt(x, as.irt.pars = TRUE, ...)
```

## Arguments

- x:

  a single object (or list of objects) returned from `mirt, bfactor`, or
  a single object returned by `multipleGroup`

- as.irt.pars:

  if `TRUE`, the parameters will be output as an `irt.pars` object

- ...:

  additional arguments to be passed to
  [`coef()`](https://rdrr.io/r/stats/coef.html)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

## unidimensional
library(plink)

data <- expand.table(LSAT7)
(mod1 <- mirt(data, 1))
#> 
#> Call:
#> mirt(data = data, model = 1)
#> 
#> Full-information item factor analysis with 1 factor(s).
#> Converged within 1e-04 tolerance after 16 EM iterations.
#> mirt version: 1.49.10 
#> M-step optimizer: BFGS 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 61
#> Latent density type: Gaussian 
#> 
#> Log-likelihood = -2658.805
#> Estimated parameters: 10 
#> AIC = 5337.61
#> BIC = 5386.688; SABIC = 5354.927
#> G2 (21) = 31.7, p = 0.0628
#> RMSEA = 0.023, CFI = NaN, TLI = NaN
plinkpars <- read.mirt(mod1)
plot(plinkpars)

plot(mod1, type = 'trace')


# graded
mod2 <- mirt(Science, 1)
plinkpars <- read.mirt(mod2)
plot(plinkpars)

plot(mod2, type = 'trace')


# gpcm
mod3 <- mirt(Science, 1, itemtype = 'gpcm')
plinkpars <- read.mirt(mod3)
plot(plinkpars)

plot(mod3, type = 'trace')


# nominal
mod4 <- mirt(Science, 1, itemtype = 'nominal')
plinkpars <- read.mirt(mod4)
plot(plinkpars)

plot(mod4, type = 'trace')


## multidimensional

data <- expand.table(LSAT7)
(mod1 <- mirt(data, 2))
#> 
#> Call:
#> mirt(data = data, model = 2)
#> 
#> Full-information item factor analysis with 2 factor(s).
#> Converged within 1e-04 tolerance after 273 EM iterations.
#> mirt version: 1.49.10 
#> M-step optimizer: BFGS 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 31
#> Latent density type: Gaussian 
#> 
#> Log-likelihood = -2653.518
#> Estimated parameters: 14 
#> AIC = 5335.036
#> BIC = 5403.745; SABIC = 5359.28
#> G2 (17) = 21.13, p = 0.2207
#> RMSEA = 0.016, CFI = NaN, TLI = NaN
plinkpars <- read.mirt(mod1)
plinkpars
#> An object of class "irt.pars"
#> Slot "pars":
#>              a1          a2            
#> [1,] -2.0236233  0.88192883 2.6630566 0
#> [2,] -0.8437169 -0.51109048 0.7853224 0
#> [3,] -2.2242242 -1.91748360 2.5521242 0
#> [4,] -0.7537377 -0.02594168 0.4844280 0
#> [5,] -0.7556792  0.00000000 1.8634016 0
#> 
#> Slot "cat":
#> [1] 2 2 2 2 2
#> 
#> Slot "poly.mod":
#> An object of class "poly.mod"
#> Slot "model":
#> [1] "drm"
#> 
#> Slot "items":
#> $drm
#> [1] 1 2 3 4 5
#> 
#> 
#> 
#> Slot "common":
#> NULL
#> 
#> Slot "location":
#> [1] FALSE
#> 
#> Slot "groups":
#> [1] 1
#> 
#> Slot "dimensions":
#> [1] 2
#> 
plot(plinkpars)

plot(mod1, type = 'trace')


cmod <- mirt.model('
   F1 = 1,4,5
   F2 = 2-4')
model <- mirt(data, cmod)
plot(read.mirt(model))

itemplot(model, 1)


# graded
mod2 <- mirt(Science, 2)
plinkpars <- read.mirt(mod2)
plinkpars
#> An object of class "irt.pars"
#> Slot "pars":
#>             a1         a2       b1       b2        b3
#> [1,] -1.336267 0.09506174 5.212057 2.866430 -1.603316
#> [2,] -0.898458 1.93531440 3.792484 1.181996 -2.975287
#> [3,] -1.458898 1.13256568 4.626798 1.939558 -1.721037
#> [4,] -1.720745 0.00000000 3.987364 1.194665 -2.043138
#> 
#> Slot "cat":
#> [1] 4 4 4 4
#> 
#> Slot "poly.mod":
#> An object of class "poly.mod"
#> Slot "model":
#> [1] "grm"
#> 
#> Slot "items":
#> $grm
#> [1] 1 2 3 4
#> 
#> 
#> 
#> Slot "common":
#> NULL
#> 
#> Slot "location":
#> [1] FALSE
#> 
#> Slot "groups":
#> [1] 1
#> 
#> Slot "dimensions":
#> [1] 2
#> 
plot(plinkpars)

plot(mod2, type = 'trace')


### multiple group equating example
set.seed(1234)
dat <- expand.table(LSAT7)
group <- sample(c('g1', 'g2'), nrow(dat), TRUE)
dat1 <- dat[group == 'g1', ]
dat2 <- dat[group == 'g2', ]
mod1 <- mirt(dat1, 1)
mod2 <- mirt(dat2, 1)

# convert and combine pars
plinkMG <- read.mirt(list(g1=mod1, g2=mod2))

# equivalently:
# mod <- multipleGroup(dat, 1, group)
# plinkMG <- read.mirt(mod)

combine <- matrix(1:5, 5, 2)
comb <- combine.pars(plinkMG, combine, grp.names=unique(group))
out <- plink(comb, rescale="SL")
equate(out)
#> Maximum iterations reached for true score: 0 
#> $tse
#>         theta g2       g1
#> 1 -160.786280  0 0.000000
#> 2   -3.234536  1 0.973335
#> 3   -1.910110  2 2.023540
#> 4   -0.998980  3 3.021965
#> 5    0.048208  4 3.973557
#> 6   57.512035  5 5.000000
#> 
#> $ose
#> $ose$scores
#>   eap.theta.g2 eap.sd.g2 g2        g1
#> 1    -1.896300  0.698797  0 0.0000000
#> 2    -1.474516  0.697550  1 0.9893573
#> 3    -1.003078  0.715994  2 1.9956923
#> 4    -0.455602  0.747759  3 2.9912218
#> 5     0.123446  0.782771  4 3.9901178
#> 6     0.678707  0.812768  5 4.9949004
#> 
#> $ose$dist
#> $ose$dist$g2
#>      score       pop1       pop2        syn
#> [1,]     0 0.03272203 0.03272203 0.03272203
#> [2,]     1 0.17343856 0.17343856 0.17343856
#> [3,]     2 0.48733821 0.48733821 0.48733821
#> [4,]     3 0.99869219 0.99869219 0.99869219
#> [5,]     4 1.61803334 1.61803334 1.61803334
#> [6,]     5 1.56458258 1.56458258 1.56458258
#> 
#> $ose$dist$g1
#>      score       pop1       pop2        syn
#> [1,]     0 0.03386732 0.03386732 0.03386732
#> [2,]     1 0.17487015 0.17487015 0.17487015
#> [3,]     2 0.48637477 0.48637477 0.48637477
#> [4,]     3 1.01325445 1.01325445 1.01325445
#> [5,]     4 1.61765398 1.61765398 1.61765398
#> [6,]     5 1.54878623 1.54878623 1.54878623
#> 
#> 
#> 
equate(out, method = 'OSE')
#> $scores
#>   eap.theta.g2 eap.sd.g2 g2        g1
#> 1    -1.896300  0.698797  0 0.0000000
#> 2    -1.474516  0.697550  1 0.9893573
#> 3    -1.003078  0.715994  2 1.9956923
#> 4    -0.455602  0.747759  3 2.9912218
#> 5     0.123446  0.782771  4 3.9901178
#> 6     0.678707  0.812768  5 4.9949004
#> 
#> $dist
#> $dist$g2
#>      score       pop1       pop2        syn
#> [1,]     0 0.03272203 0.03272203 0.03272203
#> [2,]     1 0.17343856 0.17343856 0.17343856
#> [3,]     2 0.48733821 0.48733821 0.48733821
#> [4,]     3 0.99869219 0.99869219 0.99869219
#> [5,]     4 1.61803334 1.61803334 1.61803334
#> [6,]     5 1.56458258 1.56458258 1.56458258
#> 
#> $dist$g1
#>      score       pop1       pop2        syn
#> [1,]     0 0.03386732 0.03386732 0.03386732
#> [2,]     1 0.17487015 0.17487015 0.17487015
#> [3,]     2 0.48637477 0.48637477 0.48637477
#> [4,]     3 1.01325445 1.01325445 1.01325445
#> [5,]     4 1.61765398 1.61765398 1.61765398
#> [6,]     5 1.54878623 1.54878623 1.54878623
#> 
#> 

# }
```
