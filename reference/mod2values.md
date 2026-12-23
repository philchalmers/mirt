# Convert an estimated model to a table of parameters

Returns a data.frame listing every parameter in a fitted model,
including its number, current value, bounds, prior distribution, and
whether it was freely estimated. This has the same structure as the
table of starting values obtained with `pars = 'values'`, so it can be
modified and passed to the `pars` input when fitting a new model. It is
also useful for looking up parameter numbers (`parnum`).

## Usage

``` r
mod2values(x)

m2v(x)
```

## Arguments

- x:

  an estimated model from the mirt package

## Value

a `data.frame` (of class `'mirt_values'`) with one row per parameter.
The parameter names are in the `parname` column, which was called `name`
in earlier versions of `mirt`; `name` still works as a deprecated alias
(e.g., `values$name`), with a warning, and `pars` inputs saved with the
old column name are still accepted

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`extract.mirt`](https://philchalmers.github.io/mirt/reference/extract.mirt.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{
dat <- expand.table(LSAT7)
mod <- mirt(dat, "F=1-5
                  CONSTRAIN=(1-5, a1)")
values <- m2v(mod)
head(values)
#>   group   item class parname parnum value lbound ubound   est const nconst
#> 1   all Item.1  dich      a1      1 1.011   -Inf    Inf  TRUE     1   none
#> 2   all Item.1  dich       d      2 1.868   -Inf    Inf  TRUE  none   none
#> 3   all Item.1  dich       g      3 0.000      0      1 FALSE  none   none
#> 4   all Item.1  dich       u      4 1.000      0      1 FALSE  none   none
#> 5   all Item.2  dich      a1      5 1.011   -Inf    Inf  TRUE     1   none
#> 6   all Item.2  dich       d      6 0.791   -Inf    Inf  TRUE  none   none
#>   prior.type prior_1 prior_2
#> 1       none     NaN     NaN
#> 2       none     NaN     NaN
#> 3       none     NaN     NaN
#> 4       none     NaN     NaN
#> 5       none     NaN     NaN
#> 6       none     NaN     NaN

# alias
values <- m2v(mod)
head(values)
#>   group   item class parname parnum value lbound ubound   est const nconst
#> 1   all Item.1  dich      a1      1 1.011   -Inf    Inf  TRUE     1   none
#> 2   all Item.1  dich       d      2 1.868   -Inf    Inf  TRUE  none   none
#> 3   all Item.1  dich       g      3 0.000      0      1 FALSE  none   none
#> 4   all Item.1  dich       u      4 1.000      0      1 FALSE  none   none
#> 5   all Item.2  dich      a1      5 1.011   -Inf    Inf  TRUE     1   none
#> 6   all Item.2  dich       d      6 0.791   -Inf    Inf  TRUE  none   none
#>   prior.type prior_1 prior_2
#> 1       none     NaN     NaN
#> 2       none     NaN     NaN
#> 3       none     NaN     NaN
#> 4       none     NaN     NaN
#> 5       none     NaN     NaN
#> 6       none     NaN     NaN

# use the converted values as starting values in a new model, and reduce TOL
mod2 <- mirt(dat, 1, pars = values, TOL=1e-5)
coef(mod2, simplify=TRUE)
#> $items
#>           a1     d g u
#> Item.1 1.011 1.868 0 1
#> Item.2 1.011 0.791 0 1
#> Item.3 1.011 1.461 0 1
#> Item.4 1.011 0.522 0 1
#> Item.5 1.011 1.993 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

# use parameters on different dataset
mod3 <- mirt(expand.table(LSAT6), pars=values)
coef(mod3, simplify=TRUE)
#> $items
#>           a1     d g u
#> Item_1 0.755 2.730 0 1
#> Item_2 0.755 0.999 0 1
#> Item_3 0.755 0.240 0 1
#> Item_4 0.755 1.306 0 1
#> Item_5 0.755 2.099 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

# supports differing itemtypes on second model
sv <- mirt(Science, itemtype=c('graded', rep('gpcm', 3)), pars='values')
mod3 <- mirt(Science, pars = sv)  # itemtype omitted
coef(mod3, simplify=TRUE)$items
#>                a1       d1       d2         d3 ak0 ak1 ak2 ak3 d0
#> Comfort 1.0250318 4.839890 2.627799 -1.4595886  NA  NA  NA  NA NA
#> Work    0.8615444 1.735430 2.607974  0.8618955   0   1   2   3  0
#> Future  2.1602702 4.538405 6.666747  4.8533366   0   1   2   3  0
#> Benefit 0.7187651 2.093600 2.891739  1.7174683   0   1   2   3  0
extract.mirt(mod3, 'itemtype')
#> [1] "graded" "gpcm"   "gpcm"   "gpcm"  


# }
```
