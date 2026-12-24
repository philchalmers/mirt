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

The model is refitted with the settings used to estimate `x` (e.g.,
`quadpts`, `dentype`, and custom items), which can be replaced using
`...`. Any `survey.weights` and person covariates are resampled together
with the rows of the data. Persons are resampled individually, so the
strata and clusters of a survey design are ignored.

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
#> t1*   1.0407954 -0.0854971734   0.2383921
#> t2*   4.8628793  0.1085791480   0.6431028
#> t3*   2.6392720 -0.0280039586   0.2733539
#> t4*  -1.4655210  0.0203142938   0.1440760
#> t5*   1.2258398 -0.0915742658   0.1110031
#> t6*   2.9240132 -0.0337034116   0.2179441
#> t7*   0.9011381 -0.0178061392   0.1422009
#> t8*  -2.2664362 -0.0176830290   0.1875844
#> t9*   2.2997030  0.4931234555   0.8541557
#> t10*  5.2439422  0.9122663645   1.5556947
#> t11*  2.2180719  0.3231655445   0.4894587
#> t12* -1.9670083 -0.2877337888   0.5336646
#> t13*  1.0939625 -0.0387830401   0.2525381
#> t14*  3.3470277 -0.0006414797   0.2899443
#> t15*  0.9914663 -0.0035569096   0.1218755
#> t16* -1.6876151  0.0126659831   0.1845617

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
