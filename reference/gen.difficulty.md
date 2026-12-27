# Overall difficulty of polytomous items

Items with more than two categories have several difficulty (threshold)
parameters. This function summarizes them as a single value per item,
indicating how difficult the item is overall, using the four methods
described by Ali, Chang, and Anderson (2015).

## Usage

``` r
gen.difficulty(mod, type = "IRF", interval = c(-30, 30), ...)
```

## Arguments

- mod:

  a single factor model estimated by
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) or
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md).
  With several groups a matrix is returned, with one column per group

- type:

  how the overall difficulty is computed. Can be `'IRF'` (default) for
  the latent trait value at which half of the maximum item score is
  expected, `'mean'` for the average of the difficulty estimates,
  `'median'` for the median of the difficulty estimates, and `'trimmed'`
  for the average after removing the lowest and highest difficulty
  estimates

- interval:

  range of latent trait values to search when using the `'IRF'` type

- ...:

  additional arguments to pass to
  [`uniroot`](https://rdrr.io/r/stats/uniroot.html)

## References

Ali, U. S., Chang, H.-H., & Anderson, C. J. (2015). *Location indices
for ordinal polytomous items based on item response theory* (Research
Report No. RR-15-20). Princeton, NJ: Educational Testing Service.
http://dx.doi.org/10.1002/ets2.12065

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

mod <- mirt(Science, 1)
coef(mod, simplify=TRUE, IRTpars = TRUE)$items
#>                a        b1         b2        b3
#> Comfort 1.040795 -4.672272 -2.5358221 1.4080779
#> Work    1.225840 -2.385314 -0.7351190 1.8488844
#> Future  2.299703 -2.280269 -0.9645037 0.8553315
#> Benefit 1.093962 -3.059545 -0.9063074 1.5426627

gen.difficulty(mod)
#>    Comfort       Work     Future    Benefit 
#> -2.3103354 -0.5741879 -0.9202659 -0.8536011 
gen.difficulty(mod, type = 'mean')
#>    Comfort       Work     Future    Benefit 
#> -1.9333388 -0.4238496 -0.7964805 -0.8077300 

# also works for dichotomous items (though this is unnecessary)
dat <- expand.table(LSAT7)
mod <- mirt(dat, 1)
coef(mod, simplify=TRUE, IRTpars = TRUE)$items
#>                a          b g u
#> Item.1 0.9876446 -1.8791018 0 1
#> Item.2 1.0808513 -0.7475175 0 1
#> Item.3 1.7070221 -1.0573547 0 1
#> Item.4 0.7651173 -0.6351996 0 1
#> Item.5 0.7357343 -2.5205608 0 1

gen.difficulty(mod)
#>     Item.1     Item.2     Item.3     Item.4     Item.5 
#> -1.8791010 -0.7475197 -1.0573547 -0.6352239 -2.5205632 
gen.difficulty(mod, type = 'mean')
#>     Item.1     Item.2     Item.3     Item.4     Item.5 
#> -1.8791018 -0.7475175 -1.0573547 -0.6351996 -2.5205608 

# }
```
