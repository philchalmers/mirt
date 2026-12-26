# Standard errors for transformed parameters (delta method)

Computes the standard error of a quantity that is calculated from
estimated parameters, such as a ratio or difference of two estimates.
You supply an R function that performs the transformation, and the
required derivatives are found numerically (via
[`numerical_deriv`](https://philchalmers.github.io/mirt/reference/numerical_deriv.md)),
so no formulas need to be worked out by hand. This can also be useful
for checking results that were derived analytically.

## Usage

``` r
DeltaMethod(fn, par, acov, ..., type = "Richardson", return.jacobian = FALSE)
```

## Arguments

- fn:

  a function that computes the new quantity of interest from the
  parameters. Must be of the form `fn(par, ...)`, or more simply
  `fn(par)`, and return a numeric vector with one or more elements

- par:

  numeric vector of parameter estimates passed to `fn(par)` (typically
  maximum-likelihood estimates)

- acov:

  the covariance matrix of the parameter estimates (e.g., from
  [`vcov()`](https://rdrr.io/r/stats/vcov.html))

- ...:

  additional arguments passed to `fn`

- type:

  type of numerical derivative to use; see
  [`numerical_deriv`](https://philchalmers.github.io/mirt/reference/numerical_deriv.md)

- return.jacobian:

  logical; also return the matrix of derivatives (one row for each
  element returned by `fn`, one column for each parameter)?

## Value

a list with the transformed parameters (`fn_par`), their sampling
covariance matrix (`acov`), and their standard errors (`se`). If
`return.jacobian = TRUE` then the derivatives are included as well
(`jacobian`)

## Examples

``` r

# Slightly modified example from ?msm::deltamethod
# Multiple linear regression, E(y) = alpha + beta1 x + beta2 g
x <- 1:100
g <- rep(0:1, each=50)
y <- rnorm(100, 4*x, 5)
toy.lm <- lm(y ~ x + g)
estmean <- coef(toy.lm)
estvar <- vcov(toy.lm)

# Estimate of (1 / (b0 + b1)) and (1 / (b0 + b1 + b2))
1 / (estmean[1] + estmean[2])
#> (Intercept) 
#>   0.1908922 
1 / (estmean[1] + estmean[2] + estmean[3])
#> (Intercept) 
#>   0.1436236 

if (FALSE) { # \dontrun{
## Approximate standard error
msm::deltamethod (~ 1 / (x1 + x2), estmean, estvar)
msm::deltamethod (~ 1 / (x1 + x2 + x3), estmean, estvar)
} # }

# with DeltaMethod
fn <- function(par) 1 / sum(par[1:2])
fn2 <- function(par) 1 / sum(par[1:3])
DeltaMethod(fn, estmean, estvar)$se
#> [1] 0.0379759
DeltaMethod(fn2, estmean, estvar)$se
#> [1] 0.05207695

# index argument for easier flexibility
fn <- function(par, index) 1 / sum(par[index])
DeltaMethod(fn, estmean, estvar, index=1:2)$se
#> [1] 0.0379759
DeltaMethod(fn, estmean, estvar, index=1:3)$se
#> [1] 0.05207695

# both quantities at once, which also gives their sampling covariance
fn <- function(par) c(1 / sum(par[1:2]), 1 / sum(par[1:3]))
(out <- DeltaMethod(fn, estmean, estvar))
#> $fn_par
#> [1] 0.1908922 0.1436236
#> 
#> $acov
#>             [,1]        [,2]
#> [1,] 0.001442169 0.001465548
#> [2,] 0.001465548 0.002712009
#> 
#> $se
#> [1] 0.03797590 0.05207695
#> 

# test whether the two quantities are equal
wald(L = matrix(c(1, -1), 1), B = out$fn_par, acov = out$acov)
#>       W df     p
#> 1 1.827  1 0.177
```
