# Profile-likelihood confidence intervals

Computes confidence intervals for the model parameters by finding how
far each parameter can move away from its estimate before the model fits
significantly worse. Unlike the usual intervals based on standard
errors, these do not need to be symmetric around the estimate, and are
often more accurate, particularly in smaller samples. However, they take
longer to compute.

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

  a numeric vector indicating which parameters to compute intervals for.
  Use
  [`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md)
  to determine parameter numbers. If `NULL`, all possible parameters are
  used

- alpha:

  two-tailed alpha critical level (e.g., .05 gives 95 percent confidence
  intervals)

- search_bound:

  logical; first search a grid of values around the estimate to locate
  where each limit is? This generally works much better than searching
  between fixed upper and lower bounds

- step:

  size of the steps used when `search_bound` is `TRUE`. Smaller values
  search in finer detail. The value is adjusted when the parameter has
  upper/lower bounds (see
  [`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md))

- lower:

  logical; search for the lower CI?

- upper:

  logical; search for the upper CI?

- inf2val:

  a finite number that replaces any infinite parameter bounds during the
  search. Decreasing this too much may not allow a suitable limit to be
  located. Default is 30

- NealeMiller:

  logical; use the Neale and Miller (1997) approximation? Default is
  `FALSE`

- verbose:

  logical; include additional information in the console?

- ...:

  additional arguments to pass to the estimation functions

## Details

The model is refitted with the settings used to estimate `mod` (e.g.,
`quadpts`, `dentype`, and `survey.weights`), which can be replaced using
`...`.

For models with prior distributions on the parameters the intervals are
based on the profiled log-posterior instead of the log-likelihood. They
then contain the values for which the log-posterior is within
`qchisq(1-alpha, 1)/2` of its maximum.

The output contains the confidence intervals, and indicates whether each
limit could be found. Models with equality constraints and
multiple-group models are supported. Parameters that are constrained to
be equal (e.g., across groups) are listed once. Not available for
projective IRT models from
[`pirt`](https://philchalmers.github.io/mirt/reference/pirt.md), as
these are not fitted by maximizing the likelihood of the observed data;
use the Wald-based intervals from
[`coef-method`](https://philchalmers.github.io/mirt/reference/coef-method.md)
instead. Also not available for models with `dentype = 'EH'`, because
the mean and variance of the empirical histogram are not fixed, which
leaves the limits undefined; use `dentype = 'EHW'` instead.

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
#> 1  Item.1  dich      a1      1 0.9876446 0.6705380  1.3819514       TRUE
#> 2  Item.1  dich       d      2 1.8558847 1.6203330  2.1474205       TRUE
#> 3  Item.2  dich      a1      5 1.0808513 0.7816282  1.4614914       TRUE
#> 4  Item.2  dich       d      6 0.8079553 0.6373156  0.9994387       TRUE
#> 5  Item.3  dich      a1      9 1.7070221 1.1965648  2.6063267       TRUE
#> 6  Item.3  dich       d     10 1.8049279 1.4754054  2.3765373       TRUE
#> 7  Item.4  dich      a1     13 0.7651173 0.5211911  1.0554400       TRUE
#> 8  Item.4  dich       d     14 0.4860022 0.3417043  0.6365804       TRUE
#> 9  Item.5  dich      a1     17 0.7357343 0.4551542  1.0555076       TRUE
#> 10 Item.5  dich       d     18 1.8544629 1.6438381  2.0976037       TRUE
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

# }

if (FALSE) { # \dontrun{
mod2 <- mirt(Science, 1)
result2 <- PLCI.mirt(mod2)
result2

# only estimate CI's slopes
sv <- m2v(mod2)
parnum <- sv$parnum[sv$parname == 'a1']
result3 <- PLCI.mirt(mod2, parnum)
result3

# multiple-group model: latent mean and variance in the second group
group <- rep(c('G1', 'G2'), length.out = nrow(Science))
mod3 <- multipleGroup(Science, 1, group = group,
                      invariance = c('slopes', 'intercepts', 'free_means', 'free_var'))
sv <- mod2values(mod3)
PLCI.mirt(mod3, parnum = sv$parnum[sv$group == 'G2' & sv$item == 'GROUP'])

} # }
```
