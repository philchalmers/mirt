# Remove gaps between response categories

The functions in this package require that the response categories of
each item are consecutive integers (e.g., 1 through 5). If a category
was never selected then there will be a gap, and the categories above it
must be shifted down (e.g., 1, 2, 4 becomes 1, 2, 3). The estimation
functions (e.g.,
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)) do this
automatically. This function performs the same step on its own, so that
you can see how the data are affected.

## Usage

``` r
remap.distance(data, message = TRUE)
```

## Arguments

- data:

  the response data to remap as a data.frame or matrix

- message:

  logical; print a message indicating which items were remapped?

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# category 2 for item 1 missing
dat <- Science
dat[,1] <- ifelse(Science[,1] == 2, 1, Science[,1])
apply(dat, 2, table)
#> $Comfort
#> 
#>   1   3   4 
#>  37 266  89 
#> 
#> $Work
#> 
#>   1   2   3   4 
#>  33  98 206  55 
#> 
#> $Future
#> 
#>   1   2   3   4 
#>  14  72 210  96 
#> 
#> $Benefit
#> 
#>   1   2   3   4 
#>  21 100 193  78 
#> 

# mirt() automatically remaps categories
mod <- mirt(dat, 1)
coef(mod, simplify=TRUE)
#> $items
#>            a1    d1     d2     d3
#> Comfort 0.994 2.626 -1.447     NA
#> Work    1.231 2.928  0.903 -2.270
#> Future  2.343 5.301  2.249 -1.992
#> Benefit 1.078 3.333  0.988 -1.680
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

# this is the transformed data used by mirt()
remap_dat <- remap.distance(dat)
#> "Comfort" re-mapped to ensure all categories have a distance of 1
apply(remap_dat, 2, table)
#> $Comfort
#> 
#>   1   2   3 
#>  37 266  89 
#> 
#> $Work
#> 
#>   1   2   3   4 
#>  33  98 206  55 
#> 
#> $Future
#> 
#>   1   2   3   4 
#>  14  72 210  96 
#> 
#> $Benefit
#> 
#>   1   2   3   4 
#>  21 100 193  78 
#> 

```
