# Check whether a model has properly converged (second-order test)

Tests whether the solution that was found is a (possibly local) maximum
of the likelihood, as opposed to a point where the estimation merely
stopped. This is done by checking that the Hessian, or information
matrix, is positive definite.

## Usage

``` r
secondOrderTest(mat, ..., method = "eigen")
```

## Arguments

- mat:

  symmetric matrix to test for positive definiteness (typically the
  information matrix evaluated at the parameter estimates, such as the
  inverse of [`vcov()`](https://rdrr.io/r/stats/vcov.html))

- ...:

  arguments passed to either
  [`eigen`](https://rdrr.io/r/base/eigen.html),
  [`chol`](https://rdrr.io/r/base/chol.html), or
  [`det`](https://rdrr.io/r/base/det.html), depending on the `method`

- method:

  how to test for positive definiteness. Can be `'eigen'` (default) to
  check that all eigenvalues are positive, `'chol'` to check that a
  Cholesky decomposition can be computed, or `'det'` to check that the
  determinant is greater than 0

## Value

`TRUE` if the matrix is positive definite, and `FALSE` otherwise

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

# PD matrix
mod <- mirt(Science, 1, SE=TRUE)
info <- solve(vcov(mod))   ## observed information
secondOrderTest(info)
#> [1] TRUE
secondOrderTest(info, method = 'chol')
#> [1] TRUE
secondOrderTest(info, method = 'det')
#> [1] TRUE

# non-PD matrix
mat <- matrix(c(1,0,0,0,1,1,0,1,1), ncol=3)
mat
#>      [,1] [,2] [,3]
#> [1,]    1    0    0
#> [2,]    0    1    1
#> [3,]    0    1    1
secondOrderTest(mat)
#> [1] FALSE
secondOrderTest(mat, method = 'chol')
#> [1] FALSE
secondOrderTest(mat, method = 'det')
#> [1] FALSE

# }
```
