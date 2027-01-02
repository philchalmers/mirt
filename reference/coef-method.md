# Extract the model parameters

Returns the estimated item parameters, along with the means and
covariances of the latent traits. If the model was fitted with
`SE = TRUE` then confidence intervals (or standard errors; see
`printSE`) are included as well.

## Usage

``` r
# S4 method for class 'SingleGroupClass'
coef(
  object,
  CI = 0.95,
  printSE = FALSE,
  rotate = "none",
  Target = NULL,
  IRTpars = FALSE,
  rawug = FALSE,
  as.data.frame = FALSE,
  simplify = FALSE,
  unique = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- object:

  an object of class `SingleGroupClass`, `MultipleGroupClass`, or
  `MixedClass`

- CI:

  the width of the confidence intervals; default is .95 for 95 percent
  confidence intervals

- printSE:

  logical; print the standard errors instead of the confidence
  intervals?

- rotate:

  see `summary` method for details, including how the standard errors of
  the rotated slopes are obtained. The latent means and latent
  regression coefficients are rotated as well. The default rotation is
  `'none'`

- Target:

  a matrix indicating a target rotation pattern

- IRTpars:

  logical; convert slope intercept parameters into traditional IRT
  parameters? Only applicable to unidimensional models or models with
  simple structure (i.e., only one non-zero slope), and to the partially
  compensatory itemtypes. Items without a traditional parameterization,
  or that are already in this form (e.g., `'ggum'`, `'monopoly'`,
  `'spline'`), are returned unchanged. Fixed effects from `itemdesign`
  are not converted, so they remain additive on the logit scale. For
  `'gpcm'` items, each `b` is the trait value where the curves of two
  adjacent categories cross, and the scores in `gpcm_mats` are taken
  into account. Adjacent categories with the same score never cross, so
  their `b` is `NA`. Confidence intervals (or standard errors) are
  included if the model was fitted with `SE = TRUE`, and are computed
  using the delta method where applicable

- rawug:

  logical; return the untransformed internal g and u parameters? If
  `FALSE`, these are returned as probabilities, along with delta method
  standard errors

- as.data.frame:

  logical; convert list output to a data.frame instead?

- simplify:

  logical; collapse the item parameters into a single matrix? Returns a
  list containing a matrix of item parameters and the group-level
  estimates

- unique:

  logical; return the vector of uniquely estimated parameters?

- verbose:

  logical; allow information to be printed to the console?

- ...:

  additional arguments to be passed

## Details

By default a list with one element per item is returned. Use
`simplify = TRUE` for a more compact table with one row per item, and
`IRTpars = TRUE` to obtain the traditional discrimination and difficulty
parameters instead of mirt's slopes and intercepts.

The values printed to the console are rounded, while those in the
returned object are not (e.g., `cfs <- coef(mod); cfs[[1]]`).

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)

## Examples

``` r

# \donttest{
dat <- expand.table(LSAT7)
x <- mirt(dat, 1)
coef(x)
#> $Item.1
#>        a1     d g u
#> par 0.988 1.856 0 1
#> 
#> $Item.2
#>        a1     d g u
#> par 1.081 0.808 0 1
#> 
#> $Item.3
#>        a1     d g u
#> par 1.707 1.805 0 1
#> 
#> $Item.4
#>        a1     d g u
#> par 0.765 0.486 0 1
#> 
#> $Item.5
#>        a1     d g u
#> par 0.736 1.854 0 1
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 
coef(x, IRTpars = TRUE)
#> $Item.1
#>         a      b g u
#> par 0.988 -1.879 0 1
#> 
#> $Item.2
#>         a      b g u
#> par 1.081 -0.748 0 1
#> 
#> $Item.3
#>         a      b g u
#> par 1.707 -1.057 0 1
#> 
#> $Item.4
#>         a      b g u
#> par 0.765 -0.635 0 1
#> 
#> $Item.5
#>         a      b g u
#> par 0.736 -2.521 0 1
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 
coef(x, simplify = TRUE)
#> $items
#>           a1     d g u
#> Item.1 0.988 1.856 0 1
#> Item.2 1.081 0.808 0 1
#> Item.3 1.707 1.805 0 1
#> Item.4 0.765 0.486 0 1
#> Item.5 0.736 1.854 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

#with computed information matrix
x <- mirt(dat, 1, SE = TRUE)
coef(x)
#> $Item.1
#>            a1     d  g  u
#> par     0.988 1.856  0  1
#> CI_2.5  0.640 1.598 NA NA
#> CI_97.5 1.335 2.114 NA NA
#> 
#> $Item.2
#>            a1     d  g  u
#> par     1.081 0.808  0  1
#> CI_2.5  0.750 0.629 NA NA
#> CI_97.5 1.412 0.987 NA NA
#> 
#> $Item.3
#>            a1     d  g  u
#> par     1.707 1.805  0  1
#> CI_2.5  1.078 1.404 NA NA
#> CI_97.5 2.336 2.206 NA NA
#> 
#> $Item.4
#>            a1     d  g  u
#> par     0.765 0.486  0  1
#> CI_2.5  0.502 0.339 NA NA
#> CI_97.5 1.028 0.633 NA NA
#> 
#> $Item.5
#>            a1     d  g  u
#> par     0.736 1.854  0  1
#> CI_2.5  0.440 1.630 NA NA
#> CI_97.5 1.032 2.079 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0      1
#> CI_2.5      NA     NA
#> CI_97.5     NA     NA
#> 
coef(x, printSE = TRUE)
#> $Item.1
#>        a1     d logit(g) logit(u)
#> par 0.988 1.856     -999      999
#> SE  0.177 0.131       NA       NA
#> 
#> $Item.2
#>        a1     d logit(g) logit(u)
#> par 1.081 0.808     -999      999
#> SE  0.169 0.091       NA       NA
#> 
#> $Item.3
#>        a1     d logit(g) logit(u)
#> par 1.707 1.805     -999      999
#> SE  0.321 0.205       NA       NA
#> 
#> $Item.4
#>        a1     d logit(g) logit(u)
#> par 0.765 0.486     -999      999
#> SE  0.134 0.075       NA       NA
#> 
#> $Item.5
#>        a1     d logit(g) logit(u)
#> par 0.736 1.854     -999      999
#> SE  0.151 0.114       NA       NA
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> SE      NA     NA
#> 
coef(x, as.data.frame = TRUE)
#>                        par    CI_2.5   CI_97.5
#> Item.1.a1        0.9876446 0.6403289 1.3349603
#> Item.1.d         1.8558847 1.5982341 2.1135354
#> Item.1.g         0.0000000        NA        NA
#> Item.1.u         1.0000000        NA        NA
#> Item.2.a1        1.0808513 0.7500591 1.4116434
#> Item.2.d         0.8079553 0.6291139 0.9867967
#> Item.2.g         0.0000000        NA        NA
#> Item.2.u         1.0000000        NA        NA
#> Item.3.a1        1.7070221 1.0780769 2.3359674
#> Item.3.d         1.8049279 1.4036987 2.2061572
#> Item.3.g         0.0000000        NA        NA
#> Item.3.u         1.0000000        NA        NA
#> Item.4.a1        0.7651173 0.5022141 1.0280206
#> Item.4.d         0.4860022 0.3391690 0.6328354
#> Item.4.g         0.0000000        NA        NA
#> Item.4.u         1.0000000        NA        NA
#> Item.5.a1        0.7357343 0.4395031 1.0319654
#> Item.5.d         1.8544629 1.6302197 2.0787062
#> Item.5.g         0.0000000        NA        NA
#> Item.5.u         1.0000000        NA        NA
#> GroupPars.MEAN_1 0.0000000        NA        NA
#> GroupPars.COV_11 1.0000000        NA        NA

#two factors
x2 <- mirt(Science, 2)
coef(x2)
#> $Comfort
#>         a1    a2    d1    d2     d3
#> par -1.336 0.095 5.212 2.866 -1.603
#> 
#> $Work
#>         a1    a2    d1    d2     d3
#> par -0.898 1.935 3.792 1.182 -2.975
#> 
#> $Future
#>         a1    a2    d1   d2     d3
#> par -1.459 1.133 4.627 1.94 -1.721
#> 
#> $Benefit
#>         a1 a2    d1    d2     d3
#> par -1.721  0 3.987 1.195 -2.043
#> 
#> $GroupPars
#>     MEAN_1 MEAN_2 COV_11 COV_21 COV_22
#> par      0      0      1      0      1
#> 
coef(x2, rotate = 'varimax')
#> 
#> Rotation:  varimax 
#> 
#> $Comfort
#>        a1    a2    d1    d2     d3
#> par 1.259 0.458 5.212 2.866 -1.603
#> 
#> $Work
#>        a1    a2    d1    d2     d3
#> par 0.332 2.108 3.792 1.182 -2.975
#> 
#> $Future
#>        a1   a2    d1   d2     d3
#> par 1.092 1.49 4.627 1.94 -1.721
#> 
#> $Benefit
#>        a1    a2    d1    d2     d3
#> par 1.655 0.473 3.987 1.195 -2.043
#> 
#> $GroupPars
#>     MEAN_1 MEAN_2 COV_11 COV_21 COV_22
#> par      0      0      1      0      1
#> 

# }
```
