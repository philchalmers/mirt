# Marginal reliability implied by a model

Computes a single value that summarizes how reliably a test is expected
to measure the people in the population, according to the fitted model
(Thissen and Wainer, 2001). Unlike
[`empirical_rxx`](https://philchalmers.github.io/mirt/reference/empirical_rxx.md),
no latent trait estimates are required. Only available for
unidimensional tests.

## Usage

``` r
marginal_rxx(mod, density = dnorm, ...)
```

## Arguments

- mod:

  an object of class `'SingleGroupClass'` or `'MultipleGroupClass'`

- density:

  a density function describing the latent trait distribution. Default
  assumes a normal distribution

- ...:

  additional arguments passed to the density function

## Value

a single reliability estimate, generally between 0 and 1. When using the
default normal density the mean and variance of the latent trait are
taken from `mod`, unless `mean` or `sd` are supplied through `...`. For
latent regression models the density is that of the whole sample, which
includes the differences between people explained by the covariates. For
multiple-group models a named vector with one estimate for each group,
where each group uses its own item parameters, latent mean, and latent
variance

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Thissen, D. and Wainer, H. (2001). Test Scoring. Lawrence Erlbaum
Associates.

## See also

[`empirical_rxx`](https://philchalmers.github.io/mirt/reference/empirical_rxx.md),
[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md),
[`testinfo`](https://philchalmers.github.io/mirt/reference/testinfo.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r


dat <- expand.table(deAyala)
mod <- mirt(dat)

# marginal estimate treating item parameters as known
marginal_rxx(mod)
#> [1] 0.6092987

# compare to alpha
itemstats(dat)$overall$alpha
#> [1] 0.6077281

# \donttest{

# empirical estimate (assuming the same prior)
fscores(mod, returnER = TRUE)
#>        F1 
#> 0.6200791 

# empirical rxx the alternative way, given theta scores and SEs
fs <- fscores(mod, full.scores.SE=TRUE)
head(fs)
#>             F1     SE_F1
#> [1,] -1.580132 0.6699338
#> [2,] -1.580132 0.6699338
#> [3,] -1.580132 0.6699338
#> [4,] -1.580132 0.6699338
#> [5,] -1.580132 0.6699338
#> [6,] -1.580132 0.6699338
empirical_rxx(fs)
#>        F1 
#> 0.6200791 

#############
# example demonstrating correlation attenuation

theta <- rnorm(1000)
X <- theta + rnorm(1000, sd=2)
cor(X, theta)    # correlation without measurement error (what you want)
#> [1] 0.4505407

# measured with a 10 item GRM test
nitems <- 10
a <- matrix(rlnorm(nitems,.2,.3))
diffs <- t(apply(matrix(runif(nitems*4, .3, 1), nitems), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d <- diffs + rnorm(nitems)
dat <- simdata(a, d, itemtype = 'graded', Theta=matrix(theta))

# correlation with total score (attenuated)
cor(rowSums(dat), X)
#> [1] 0.4275615

# fit single group model
mod <- mirt(dat)

# EAP correlation (also attenuated)
fs <- fscores(mod)
cor(fs, X)
#>         [,1]
#> F1 0.4238207

# correction for attenuation, r_x.theta = r_x.theta.hat / sqrt(rxx_theta.hat)
(rxx <- marginal_rxx(mod))  # alternatively, could use empirical_rxx()
#> [1] 0.7443399
cor(fs, X) / sqrt(rxx)  # correction estimate
#>         [,1]
#> F1 0.4912432
cor(X, theta)           # compare to true correlation
#> [1] 0.4505407

#############
# multiple-group models return one estimate for each group

group <- rep(c('G1', 'G2'), each = 500)
mod_mg <- multipleGroup(dat, 1, group = group,
                        invariance = c(colnames(dat), 'free_means', 'free_var'))
marginal_rxx(mod_mg)
#>        G1        G2 
#> 0.7503603 0.7378580 

# }
```
