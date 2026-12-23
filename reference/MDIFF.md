# Multidimensional difficulty (MDIFF)

Computes a single overall difficulty value for each item threshold in a
multidimensional model (Reckase, 2009). These values are the
multidimensional counterpart to the difficulty parameters in
unidimensional models. Only supported for items of class 'dich' and
'graded'.

## Usage

``` r
MDIFF(x, which.items = NULL, group = NULL)
```

## Arguments

- x:

  an object of class 'SingleGroupClass', or an object of class
  'MultipleGroupClass' if a suitable `group` input is supplied

- which.items:

  a vector indicating which items to select. If NULL (the default) then
  MDIFF will be computed for all items

- group:

  the group to use, passed to
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md).
  Required when the input object is a multiple-group model

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Reckase, M. D. (2009). Multidimensional Item Response Theory. Springer.

## See also

[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md),
[`MDISC`](https://philchalmers.github.io/mirt/reference/MDISC.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

mod <- mirt(Science, 2)
MDIFF(mod)
#>           MDIFF_1    MDIFF_2   MDIFF_3
#> Comfort -3.890627 -2.1396946 1.1968220
#> Work    -1.777423 -0.5539656 1.3944272
#> Future  -2.505152 -1.0501618 0.9318449
#> Benefit -2.317231 -0.6942718 1.1873563

mod <- mirt(expand.table(LSAT7), 2)
MDIFF(mod)
#>           MDIFF_1
#> Item.1 -1.2063933
#> Item.2 -0.7961145
#> Item.3 -0.8690595
#> Item.4 -0.6423207
#> Item.5 -2.4658635

# }
```
