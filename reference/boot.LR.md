# Compare two models with a bootstrap likelihood-ratio test

Tests whether a less restrictive model fits significantly better than a
more restrictive one. Instead of relying on a theoretical chi-squared
distribution, new datasets are repeatedly simulated from the more
restrictive model, and both models are refitted to each of them to see
how large the improvement in fit would typically be by chance alone.

## Usage

``` r
boot.LR(mod, mod2, R = 1000, verbose = interactive())
```

## Arguments

- mod:

  an estimated model object, more constrained than `mod2`

- mod2:

  an estimated model object

- R:

  number of bootstrap datasets to generate

- verbose:

  logical; include additional information in the console?

## Value

a p-value evaluating whether the more restrictive model fits
significantly worse than the less restrictive model

## Details

The test can also be used when prior parameter distributions are
included in either model. As both models are fitted many times this
function can be slow, so consider defining a
[`mirtCluster`](https://philchalmers.github.io/mirt/reference/mirtCluster.md)
beforehand to run the computations in parallel.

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
dat <- expand.table(LSAT7)
mod1 <- mirt(dat, 1)
mod2 <- mirt(dat, 1, '3PL')

# standard LR test
anova(mod1, mod2)
#>           AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> mod1 5337.610 5354.927 5356.263 5386.688 -2658.805               
#> mod2 5346.109 5372.084 5374.088 5419.725 -2658.054 1.502  5 0.913

# }

if (FALSE) { # \dontrun{
# bootstrap LR test (run in parallel to save time)
if(interactive()) mirtCluster()
boot.LR(mod1, mod2, R=200)

} # }
```
