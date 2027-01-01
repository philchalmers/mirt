# Fill in missing responses with plausible values

Replaces missing responses with values randomly drawn from the fitted
model, given each person's latent trait estimate. Returns the original
data with no `NA` values. This is useful for functions that require
complete data. If a list of `Theta` values is supplied then a list of
complete datasets is returned instead, which can be used for multiple
imputation (see
[`averageMI`](https://philchalmers.github.io/mirt/reference/averageMI.md)).

## Usage

``` r
imputeMissing(x, Theta, warn = TRUE, ...)
```

## Arguments

- x:

  an estimated model from the mirt package

- Theta:

  a matrix containing the estimates of the latent trait scores (e.g.,
  via
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md))

- warn:

  logical; print warning messages?

- ...:

  additional arguments to pass

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{
dat <- expand.table(LSAT7)
(original <- mirt(dat, 1))
#> 
#> Call:
#> mirt(data = dat, model = 1)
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
NAperson <- sample(1:nrow(dat), 20, replace = TRUE)
NAitem <- sample(1:ncol(dat), 20, replace = TRUE)
for(i in 1:20)
    dat[NAperson[i], NAitem[i]] <- NA
(mod <- mirt(dat, 1))
#> 
#> Call:
#> mirt(data = dat, model = 1)
#> 
#> Full-information item factor analysis with 1 factor(s).
#> Converged within 1e-04 tolerance after 16 EM iterations.
#> mirt version: 1.49.10 
#> M-step optimizer: BFGS 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 61
#> Latent density type: Gaussian 
#> 
#> Log-likelihood = -2647.22
#> Estimated parameters: 10 
#> AIC = 5314.44
#> BIC = 5363.518; SABIC = 5331.757
#> 
scores <- fscores(mod, method = 'MAP')

# re-estimate imputed dataset (good to do this multiple times and average over)
fulldata <- imputeMissing(mod, scores)
(fullmod <- mirt(fulldata, 1))
#> 
#> Call:
#> mirt(data = fulldata, model = 1)
#> 
#> Full-information item factor analysis with 1 factor(s).
#> Converged within 1e-04 tolerance after 16 EM iterations.
#> mirt version: 1.49.10 
#> M-step optimizer: BFGS 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 61
#> Latent density type: Gaussian 
#> 
#> Log-likelihood = -2657.56
#> Estimated parameters: 10 
#> AIC = 5335.119
#> BIC = 5384.197; SABIC = 5352.436
#> G2 (21) = 32.36, p = 0.0539
#> RMSEA = 0.023, CFI = NaN, TLI = NaN

# with multipleGroup
set.seed(1)
group <- sample(c('group1', 'group2'), 1000, TRUE)
mod2 <- multipleGroup(dat, 1, group, TOL=1e-2)
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -2642.699, -2642.619, -2642.517
fs <- fscores(mod2)
fulldata2 <- imputeMissing(mod2, fs)

# }
```
