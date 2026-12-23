# Area under the information curve

Computes how much information a test, or a selection of its items,
provides within a given range of the latent trait. This is useful for
judging how well a test measures people in a region of interest (e.g.,
between -1 and 1), and what proportion of the total information falls
there. Only available for unidimensional models.

## Usage

``` r
areainfo(
  x,
  theta_lim,
  which.items = 1:extract.mirt(x, "nitems"),
  group = NULL,
  ...
)
```

## Arguments

- x:

  an object of class 'SingleGroupClass', or an object of class
  'MultipleGroupClass' if a suitable `group` input is supplied

- theta_lim:

  a vector of two values giving the lower and upper limits of the latent
  trait range of interest

- which.items:

  an integer vector indicating which items to include. Default uses all
  items

- group:

  the group to use, passed to
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md).
  Required when the input object is a multiple-group model

- ...:

  additional arguments passed to
  [`integrate`](https://rdrr.io/r/stats/integrate.html)

## Value

a `data.frame` with the lower and upper limits of the range
(`LowerBound` and `UpperBound`), the information within this range
(`Info`), the total information across the whole latent trait
(`TotalInfo`), the proportion of the total information that falls within
the range (`Proportion`), and the number of items included (`nitems`)

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

dat <- expand.table(LSAT7)
mod <- mirt(dat, 1)

areainfo(mod, c(-2,0), which.items = 1) #item 1
#>  LowerBound UpperBound      Info TotalInfo Proportion nitems
#>          -2          0 0.3897564 0.9876446  0.3946323      1
# \donttest{
areainfo(mod, c(-2,0), which.items = 1:3) #items 1 to 3
#>  LowerBound UpperBound    Info TotalInfo Proportion nitems
#>          -2          0 2.09682  3.775518  0.5553729      3
areainfo(mod, c(-2,0)) # all items (total test information)
#>  LowerBound UpperBound     Info TotalInfo Proportion nitems
#>          -2          0 2.570056   5.27637   0.487088      5

# plot the area
area <- areainfo(mod, c(-2,0))
Theta <- matrix(seq(-3,3, length.out=1000))
info <- testinfo(mod, Theta)
plot(info ~ Theta, type = 'l')

pick <- Theta >= -2 & Theta <=0
polygon(c(-2, Theta[pick], 0), c(0, info[pick], 0), col='lightblue')
text(x = 2, y = 0.5, labels = paste("Total Information:", round(area$TotalInfo, 3),
           "\n\nInformation in (-2, 0):", round(area$Info, 3),
           paste("(", round(100 * area$Proportion, 2), "%)", sep = "")), cex = 1.2)


# }
```
