# Multidimensional discrimination (MDISC)

Computes a single overall discrimination value for each item in a
multidimensional model (Reckase, 2009), which combines the item's slopes
across the dimensions. These values are the multidimensional counterpart
to the discrimination parameter in unidimensional models.

## Usage

``` r
MDISC(x, group = NULL)
```

## Arguments

- x:

  an object of class 'SingleGroupClass', or an object of class
  'MultipleGroupClass' if a suitable `group` input is supplied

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

[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

mod <- mirt(Science, 2)
MDISC(mod)
#>  Comfort     Work   Future  Benefit 
#> 1.339644 2.133698 1.846913 1.720745 

# }
```
