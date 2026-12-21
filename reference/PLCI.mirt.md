# Compute profiled-likelihood (or posterior) confidence intervals

Computes profiled-likelihood based confidence intervals. Supports the
inclusion of equality constraints. Object returns the confidence
intervals and whether the respective interval could be found.

## Usage

``` r
PLCI.mirt(
  mod,
  parnum = NULL,
  alpha = 0.05,
  search_bound = TRUE,
  step = 0.5,
  lower = TRUE,
  upper = TRUE,
  inf2val = 30,
  NealeMiller = FALSE,
  verbose = interactive(),
  ...
)
```

## Arguments

- mod:

  a converged mirt model

- parnum:

  a numeric vector indicating which parameters to estimate. Use
  [`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md)
  to determine parameter numbers. If `NULL`, all possible parameters are
  used

- alpha:

  two-tailed alpha critical level

- search_bound:

  logical; use a fixed grid of values around the ML estimate to
  determine more suitable optimization bounds? Using this has much
  better behaviour than setting fixed upper/lower bound values and
  searching from more extreme ends

- step:

  magnitude of steps used when `search_bound` is `TRUE`. Smaller values
  create more points to search a suitable bound for (up to the lower
  bound value visible with
  [`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md)).
  When upper/lower bounds are detected this value will be adjusted
  accordingly

- lower:

  logical; search for the lower CI?

- upper:

  logical; search for the upper CI?

- inf2val:

  a numeric used to change parameter bounds which are infinity to a
  finite number. Decreasing this too much may not allow a suitable bound
  to be located. Default is 30

- NealeMiller:

  logical; use the Neale and Miller (1997) approximation? Default is
  `FALSE`

- verbose:

  logical; include additional information in the console?

- ...:

  additional arguments to pass to the estimation functions

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P., Pek, J., & Liu, Y. (2017). Profile-likelihood
Confidence Intervals in Item Response Theory Models. *Multivariate
Behavioral Research, 52*, 533-550.
[doi:10.1080/00273171.2017.1329082](https://doi.org/10.1080/00273171.2017.1329082)

Neale, M. C. & Miller, M. B. (1997). The use of likelihood-based
confidence intervals in genetic models. *Behavior Genetics, 27*,
113-120.

## See also

[`boot.mirt`](https://philchalmers.github.io/mirt/reference/boot.mirt.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{
if(interactive()) mirtCluster() #use all available cores to estimate CI's in parallel
dat <- expand.table(LSAT7)
mod <- mirt(dat, 1)

result <- PLCI.mirt(mod)
result
#>      Item class parname parnum     value lower_2.5 upper_97.5 lower_conv
#> 1  Item.1  dich      a1      1 0.9876446 0.6705379  1.3819753       TRUE
#> 2  Item.1  dich       d      2 1.8558847 1.6203331  2.1474205       TRUE
#> 3  Item.2  dich      a1      5 1.0808513 0.7816284  1.4614706       TRUE
#> 4  Item.2  dich       d      6 0.8079553 0.6373158  0.9994387       TRUE
#> 5  Item.3  dich      a1      9 1.7070221 1.1965709  2.6063082       TRUE
#> 6  Item.3  dich       d     10 1.8049279 1.4754055  2.3765488       TRUE
#> 7  Item.4  dich      a1     13 0.7651173 0.5211910  1.0554399       TRUE
#> 8  Item.4  dich       d     14 0.4860022 0.3417043  0.6365805       TRUE
#> 9  Item.5  dich      a1     17 0.7357343 0.4551544  1.0555075       TRUE
#> 10 Item.5  dich       d     18 1.8544629 1.6438381  2.0976036       TRUE
#>    upper_conv
#> 1        TRUE
#> 2        TRUE
#> 3        TRUE
#> 4        TRUE
#> 5        TRUE
#> 6        TRUE
#> 7        TRUE
#> 8        TRUE
#> 9        TRUE
#> 10       TRUE


mod2 <- mirt(Science, 1)
result2 <- PLCI.mirt(mod2)
result2
#>       Item  class parname parnum      value  lower_2.5 upper_97.5 lower_conv
#> 1  Comfort graded      a1      1  1.0407954  0.7008453   1.453032       TRUE
#> 2  Comfort graded      d1      2  4.8628793  4.0112251   5.966765       TRUE
#> 3  Comfort graded      d2      3  2.6392720  2.2332746   3.115839       TRUE
#> 4  Comfort graded      d3      4 -1.4655210 -1.7996353  -1.171328       TRUE
#> 5     Work graded      a1      5  1.2258398  0.8942257   1.620986       TRUE
#> 6     Work graded      d1      6  2.9240132  2.4851446   3.430744       TRUE
#> 7     Work graded      d2      7  0.9011381  0.6308016   1.195234       TRUE
#> 8     Work graded      d3      8 -2.2664362 -2.6975878  -1.893558       TRUE
#> 9   Future graded      a1      9  2.2997030  1.5687509   3.986884       TRUE
#> 10  Future graded      d1     10  5.2439422  4.1280245   7.822208       TRUE
#> 11  Future graded      d2     11  2.2180719  1.6589574   3.416473       TRUE
#> 12  Future graded      d3     12 -1.9670083 -3.0256376  -1.453925       TRUE
#> 13 Benefit graded      a1     13  1.0939625  0.7658977   1.501984       TRUE
#> 14 Benefit graded      d1     14  3.3470277  2.8453829   3.940585       TRUE
#> 15 Benefit graded      d2     15  0.9914663  0.7267304   1.282504       TRUE
#> 16 Benefit graded      d3     16 -1.6876151 -2.0443838  -1.375838       TRUE
#>    upper_conv
#> 1        TRUE
#> 2        TRUE
#> 3        TRUE
#> 4        TRUE
#> 5        TRUE
#> 6        TRUE
#> 7        TRUE
#> 8        TRUE
#> 9        TRUE
#> 10       TRUE
#> 11       TRUE
#> 12       TRUE
#> 13       TRUE
#> 14       TRUE
#> 15       TRUE
#> 16       TRUE

# only estimate CI's slopes
sv <- m2v(mod2)
parnum <- sv$parnum[sv$parname == 'a1']
result3 <- PLCI.mirt(mod2, parnum)
result3
#>      Item  class parname parnum    value lower_2.5 upper_97.5 lower_conv
#> 1 Comfort graded      a1      1 1.040795 0.7008453   1.453032       TRUE
#> 2    Work graded      a1      5 1.225840 0.8942257   1.620986       TRUE
#> 3  Future graded      a1      9 2.299703 1.5687509   3.986884       TRUE
#> 4 Benefit graded      a1     13 1.093962 0.7658977   1.501984       TRUE
#>   upper_conv
#> 1       TRUE
#> 2       TRUE
#> 3       TRUE
#> 4       TRUE

# }
```
