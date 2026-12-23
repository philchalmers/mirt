# Extract an item from an estimated model

Extracts a single item from a fitted model. The object returned can be
passed to functions that work with individual items, such as
[`iteminfo`](https://philchalmers.github.io/mirt/reference/iteminfo.md),
[`probtrace`](https://philchalmers.github.io/mirt/reference/probtrace.md),
and
[`expected.item`](https://philchalmers.github.io/mirt/reference/expected.item.md).

## Usage

``` r
extract.item(x, item, group = NULL, drop.zeros = FALSE)
```

## Arguments

- x:

  mirt model of class `'SingleGroupClass'`, `'MultipleGroupClass'`, or
  `'MixtureClass'`

- item:

  a number or character signifying which item to extract

- group:

  which group the item should be extracted from (applies to
  `'MultipleGroupClass'` and `'MixtureClass'` only). Can be a numeric
  value or the name of the group to be extracted

- drop.zeros:

  logical; drop the dimensions on which the item has a slope of (near)
  zero? Useful for objects returned from
  [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md)
  or other confirmatory models, where each item only loads on some of
  the factors

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md),
[`extract.mirt`](https://philchalmers.github.io/mirt/reference/extract.mirt.md)

## Examples

``` r

# \donttest{
mod <- mirt(Science, 1)
extr.1 <- extract.item(mod, 1)
# }
```
