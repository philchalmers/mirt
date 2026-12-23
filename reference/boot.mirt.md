# Bootstrap standard errors for estimated models

Computes standard errors by resampling the rows of the data with
replacement and refitting the model to each new sample. This is an
alternative to the standard errors obtained with `SE = TRUE` in
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md), and can
also be used to study other quantities computed from a fitted model (see
`boot.fun`).

## Usage

``` r
boot.mirt(x, R = 100, boot.fun = NULL, technical = NULL, ...)
```

## Arguments

- x:

  an estimated model object

- R:

  number of bootstrap samples to draw (passed to the `boot()` function)

- boot.fun:

  an optional function that extracts the information of interest from
  each fitted model. Must be of the form `boot.fun(x)`, where `x` is the
  model fitted to the bootstrap sample, and must return a numeric
  vector. If omitted, the estimated parameters of the model are used

- technical:

  technical arguments passed to estimation engine. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details

- ...:

  additional arguments to be passed on to `boot(...)` and mirt's
  estimation engine

## Details

Because the model is refitted many times this function can be slow, so
it may help to run the computations in parallel (e.g., using the
`parallel` package; see
[`boot`](https://rdrr.io/pkg/boot/man/boot.html)). By default, results
are returned for the freely estimated parameters in the order they
appear in `mod2values(x)`, including parameters that were constrained to
be equal.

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
#>        original       bias    std. error
#> t1*   1.0407954  0.054032865   0.2225398
#> t2*   4.8628793  0.221234997   0.3702111
#> t3*   2.6392720  0.078293514   0.2637887
#> t4*  -1.4655210 -0.025790959   0.1734109
#> t5*   1.2258398  0.053635738   0.2251098
#> t6*   2.9240132  0.089522697   0.2513115
#> t7*   0.9011381  0.072109471   0.1618048
#> t8*  -2.2664362 -0.053458760   0.2180677
#> t9*   2.2997030  0.220599668   0.5354008
#> t10*  5.2439422  0.439489646   0.9325326
#> t11*  2.2180719  0.187180245   0.4344451
#> t12* -1.9670083 -0.075797522   0.3246106
#> t13*  1.0939625  0.029372311   0.1045529
#> t14*  3.3470277  0.114978571   0.3276899
#> t15*  0.9914663  0.007997313   0.1198071
#> t16* -1.6876151 -0.027363548   0.1288879

if (FALSE) { # \dontrun{
#run in parallel using snow back-end using all available cores
mod <- mirt(Science, 1)
booted <- boot.mirt(mod, parallel = 'snow', ncpus = parallel::detectCores())
booted
} # }

# }

if (FALSE) { # \dontrun{
####
# bootstrapped CIs for standardized factor loadings
boot.fun <- function(mod){
  so <- summary(mod, verbose=FALSE)
  as.vector(so$rotF)
}

# test to see if it works before running
boot.fun(mod)

# run
booted.loads <- boot.mirt(mod, boot.fun=boot.fun)
booted.loads

} # }
```
