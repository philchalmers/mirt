# Calculate bootstrapped standard errors for estimated models

Given an internal mirt object estimate the bootstrapped standard errors.
It may be beneficial to run the computations using multi-core
architecture (e.g., the `parallel` package). Parameters are organized
from the freely estimated values in `mod2values(x)` (equality
constraints will also be returned in the bootstrapped estimates).

## Usage

``` r
boot.mirt(x, R = 100, boot.fun = NULL, technical = NULL, ...)
```

## Arguments

- x:

  an estimated model object

- R:

  number of draws to use (passed to the `boot()` function)

- boot.fun:

  a user-defined function used to extract the information from the
  bootstrap fitted models. Must be of the form `boot.fun(x)`, where `x`
  is the bootstrap fitted model under investigation, and the return must
  be a numeric vector. If omitted a default function will be defined
  internally that returns the estimated parameters from the `mod`
  object, resulting in bootstrapped parameter estimate results

- technical:

  technical arguments passed to estimation engine. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details

- ...:

  additional arguments to be passed on to `boot(...)` and mirt's
  estimation engine

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

# standard
mod <- mirt(Science, 1)
booted <- boot.mirt(mod, R=20)
plot(booted)

booted
#> 
#> ORDINARY NONPARAMETRIC BOOTSTRAP
#> 
#> 
#> Call:
#> boot.mirt(x = mod, R = 20)
#> 
#> 
#> Bootstrap Statistics :
#>        original        bias    std. error
#> t1*   1.0407954  0.0403162408   0.2299168
#> t2*   4.8628793  0.0114295316   0.3896573
#> t3*   2.6392720  0.0302011999   0.1862463
#> t4*  -1.4655210 -0.0056831844   0.1857974
#> t5*   1.2258398  0.0599225841   0.1783752
#> t6*   2.9240132  0.0352769584   0.1881846
#> t7*   0.9011381 -0.0006207069   0.1218432
#> t8*  -2.2664362 -0.1019755559   0.2160623
#> t9*   2.2997030 -0.0744083751   0.4470830
#> t10*  5.2439422 -0.0527165806   0.6318137
#> t11*  2.2180719 -0.0616288697   0.3464188
#> t12* -1.9670083  0.0437987150   0.2393105
#> t13*  1.0939625  0.0669668643   0.2606641
#> t14*  3.3470277  0.1351453616   0.3106233
#> t15*  0.9914663  0.0051871687   0.1119050
#> t16* -1.6876151 -0.0465860433   0.2644850

if (FALSE) { # \dontrun{
#run in parallel using snow back-end using all available cores
mod <- mirt(Science, 1)
booted <- boot.mirt(mod, parallel = 'snow', ncpus = parallel::detectCores())
booted
} # }

####
# bootstrapped CIs for standardized factor loadings
boot.fun <- function(mod){
  so <- summary(mod, verbose=FALSE)
  as.vector(so$rotF)
}

# test to see if it works before running
boot.fun(mod)
#> [1] 0.5216997 0.5844303 0.8038052 0.5406945

# run
booted.loads <- boot.mirt(mod, boot.fun=boot.fun)
booted.loads
#> 
#> ORDINARY NONPARAMETRIC BOOTSTRAP
#> 
#> 
#> Call:
#> boot.mirt(x = mod, boot.fun = boot.fun)
#> 
#> 
#> Bootstrap Statistics :
#>      original        bias    std. error
#> t1* 0.5216997 -0.0008247054  0.08673255
#> t2* 0.5844303 -0.0016722008  0.06900093
#> t3* 0.8038052 -0.0045728606  0.06850228
#> t4* 0.5406945  0.0112260043  0.07591630

# }
```
