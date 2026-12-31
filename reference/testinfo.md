# Test information

Computes how much information a test, or a selection of its items,
provides at different latent trait values. Higher information means that
people at that trait level are measured more precisely; the associated
standard error is `1/sqrt(information)`.

## Usage

``` r
testinfo(
  x,
  Theta,
  degrees = NULL,
  group = NULL,
  individual = FALSE,
  which.items = 1:extract.mirt(x, "nitems")
)
```

## Arguments

- x:

  an object of class 'SingleGroupClass', or an object of class
  'MultipleGroupClass' if a suitable `group` input is supplied

- Theta:

  a matrix of latent trait values. For models with product terms, such
  as `(F1*F2)`, only the latent traits are needed, and the information
  returned is about these traits

- degrees:

  a vector of angles in degrees that are between 0 and 90, indicating
  the direction in the latent trait space in which the information is
  computed. Only applicable when the input object is multidimensional

- group:

  the group to use, passed to
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md).
  Required when the input object is a multiple-group model

- individual:

  logical; return a data.frame with the information for each item?

- which.items:

  an integer vector indicating which items to include. Default uses all
  possible items

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

dat <- expand.table(deAyala)
(mirt(dat, 1, '2PL', pars = 'values'))
#>    group   item     class parname parnum  value lbound ubound   est const
#> 1    all Item.1      dich      a1      1  0.851   -Inf    Inf  TRUE  none
#> 2    all Item.1      dich       d      2  2.384   -Inf    Inf  TRUE  none
#> 3    all Item.1      dich       g      3  0.000      0      1 FALSE  none
#> 4    all Item.1      dich       u      4  1.000      0      1 FALSE  none
#> 5    all Item.2      dich      a1      5  0.851   -Inf    Inf  TRUE  none
#> 6    all Item.2      dich       d      6  0.726   -Inf    Inf  TRUE  none
#> 7    all Item.2      dich       g      7  0.000      0      1 FALSE  none
#> 8    all Item.2      dich       u      8  1.000      0      1 FALSE  none
#> 9    all Item.3      dich      a1      9  0.851   -Inf    Inf  TRUE  none
#> 10   all Item.3      dich       d     10  0.327   -Inf    Inf  TRUE  none
#> 11   all Item.3      dich       g     11  0.000      0      1 FALSE  none
#> 12   all Item.3      dich       u     12  1.000      0      1 FALSE  none
#> 13   all Item.4      dich      a1     13  0.851   -Inf    Inf  TRUE  none
#> 14   all Item.4      dich       d     14 -0.362   -Inf    Inf  TRUE  none
#> 15   all Item.4      dich       g     15  0.000      0      1 FALSE  none
#> 16   all Item.4      dich       u     16  1.000      0      1 FALSE  none
#> 17   all Item.5      dich      a1     17  0.851   -Inf    Inf  TRUE  none
#> 18   all Item.5      dich       d     18 -0.563   -Inf    Inf  TRUE  none
#> 19   all Item.5      dich       g     19  0.000      0      1 FALSE  none
#> 20   all Item.5      dich       u     20  1.000      0      1 FALSE  none
#> 21   all  GROUP GroupPars  MEAN_1     21  0.000   -Inf    Inf FALSE  none
#> 22   all  GROUP GroupPars  COV_11     22  1.000      0    Inf FALSE  none
#>    nconst prior.type prior_1 prior_2
#> 1    none       none     NaN     NaN
#> 2    none       none     NaN     NaN
#> 3    none       none     NaN     NaN
#> 4    none       none     NaN     NaN
#> 5    none       none     NaN     NaN
#> 6    none       none     NaN     NaN
#> 7    none       none     NaN     NaN
#> 8    none       none     NaN     NaN
#> 9    none       none     NaN     NaN
#> 10   none       none     NaN     NaN
#> 11   none       none     NaN     NaN
#> 12   none       none     NaN     NaN
#> 13   none       none     NaN     NaN
#> 14   none       none     NaN     NaN
#> 15   none       none     NaN     NaN
#> 16   none       none     NaN     NaN
#> 17   none       none     NaN     NaN
#> 18   none       none     NaN     NaN
#> 19   none       none     NaN     NaN
#> 20   none       none     NaN     NaN
#> 21   none       none     NaN     NaN
#> 22   none       none     NaN     NaN
mod <- mirt(dat, 1, '2PL', constrain = list(c(1,5,9,13,17)))

Theta <- matrix(seq(-4,4,.01))
tinfo <- testinfo(mod, Theta)
plot(Theta, tinfo, type = 'l')


# \donttest{

# compare information loss between two tests
tinfo_smaller <- testinfo(mod, Theta, which.items = 3:5)

# removed item informations
plot(Theta, iteminfo(extract.item(mod, 1), Theta), type = 'l')

plot(Theta, iteminfo(extract.item(mod, 2), Theta), type = 'l')


# most loss of info around -1 when removing items 1 and 2; expected given item info functions
plot(Theta, tinfo_smaller - tinfo, type = 'l')



# }
```
