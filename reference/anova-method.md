# Compare the fit of models

Compares two or more fitted models. For nested models, a likelihood
ratio test (X2) indicates whether the more complex model fits
significantly better. Information criteria (AIC, SABIC, HQ, and BIC) are
also reported, where lower values indicate a better balance between fit
and complexity. The models should be fitted to the same data, and be
given in order from the most constrained to the least constrained. If a
single model is supplied then only its fit information is returned.

## Usage

``` r
# S4 method for class 'SingleGroupClass'
anova(
  object,
  object2,
  ...,
  bounded = FALSE,
  mix = 0.5,
  frame = 1,
  verbose = FALSE
)
```

## Arguments

- object:

  an object of class `SingleGroupClass`, `MultipleGroupClass`, or
  `MixedClass`, reflecting the most constrained model fitted

- object2:

  a second model estimated from any of the mirt package estimation
  methods

- ...:

  additional less constrained model objects to be compared sequentially
  to the previous model

- bounded:

  logical; does the simpler model fix a parameter at its lowest or
  highest possible value (e.g., comparing a single 2PL and 3PL model
  with 1 df)? If `TRUE` then a mixture of chi-squared distributions is
  used to obtain a more accurate p-value

- mix:

  proportion used in the chi-squared mixture when `bounded = TRUE`.
  Default is 0.5

- frame:

  (internal parameter not for standard use)

- verbose:

  (deprecated argument)

## Value

a `data.frame`/`mirt_df` object

## Details

Not available for projective IRT models from
[`pirt`](https://philchalmers.github.io/mirt/reference/pirt.md), as
these are fitted to projected expected counts rather than by maximizing
the likelihood of the observed data, and therefore likelihood-based
statistics are not meaningful. Use
[`wald`](https://philchalmers.github.io/mirt/reference/wald.md) instead.

## Sampling weights

With `survey.weights.type = 'sampling'` (see
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)) the
difference between the weighted log-likelihoods does not follow a
chi-squared distribution, and is usually too large. The reported X2 is
therefore divided by the scaling factor \$\$c = \frac{tr(A_1^{-1} B_1) -
tr(A_0^{-1} B_0)}{df}\$\$ where \\A\\ is the weighted information
matrix, \\B = \sum_i w_i^2 s_i s_i'\\ is based on the case-wise scores,
and the subscripts are for the less (1) and more (0) constrained models.
This gives X2 the same mean as the chi-squared distribution when the
more constrained model is correct (Rao & Scott, 1984; Satorra & Bentler,
2001).

When the weights affect some parameters more than others the scaled X2
is also more variable than a chi-squared variable. The p-value is
therefore based on \\X2 \cdot \nu / df\\ with \\\nu\\ degrees of
freedom, which matches the variance as well (the second-order correction
of Rao & Scott, 1984), where \\\nu \le df\\ is computed from the
case-wise scores of both models. This is not done when `bounded = TRUE`.
The values of \\c\\ and \\\nu\\ are stored in the attributes
`'X2_scale'` and `'p_df'` of the result, and multiplying X2 by \\c\\
gives the uncorrected value.

The matrices are available when the models were fitted with `SE = TRUE`,
and are otherwise computed by
[`anova()`](https://rdrr.io/r/stats/anova.html), which takes longer. If
this is not possible, or \\c\\ is not positive, then the design effect
\\\sum w^2 / \sum w\\ is used in its place and a message is printed.

In the information criteria the number of parameters is replaced by the
effective number of parameters \\p = tr(A^{-1} B)\\, which is about
equal to the number of parameters when there are no weights and the
model is correct. This gives the design-based AIC of Lumley and Scott
(2015), \\-2 \log L + 2 p\\. The BIC, SABIC, and HQ use the same \\p\\,
and replace the sample size by \\N\\ divided by the design effect \\\sum
w^2 / \sum w\\ (e.g., \\BIC = -2 \log L + p \log(N^\*)\\). Note that
this is simpler than the BIC of Lumley and Scott (2015), which requires
a maximal model that contains all of the others. If strata or clusters
were supplied to
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) then
these are included in \\B\\.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Lumley, T., & Scott, A. (2015). AIC and BIC for modeling with complex
survey data. *Journal of Survey Statistics and Methodology, 3*, 1-18.

Rao, J. N. K., & Scott, A. J. (1984). On chi-squared tests for multiway
contingency tables with cell proportions estimated from survey data.
*The Annals of Statistics, 12*, 46-60.

Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square
test statistic for moment structure analysis. *Psychometrika, 66*,
507-514.

## Examples

``` r

# \donttest{
x <- mirt(Science, 1)
x2 <- mirt(Science, 2)
anova(x, x2)
#>         AIC    SABIC       HQ      BIC    logLik     X2 df     p
#> x  3249.739 3262.512 3274.921 3313.279 -1608.869                
#> x2 3241.935 3257.103 3271.839 3317.389 -1601.967 13.804  3 0.003

# compare three models sequentially (X2 not always meaningful)
x3 <- mirt(Science, 1, 'gpcm')
x4 <- mirt(Science, 1, 'nominal')
anova(x, x2, x3, x4)
#>         AIC    SABIC       HQ      BIC    logLik      X2 df     p
#> x  3249.739 3262.512 3274.921 3313.279 -1608.869                 
#> x2 3241.935 3257.103 3271.839 3317.389 -1601.967  13.804  3 0.003
#> x3 3257.363 3270.136 3282.546 3320.903 -1612.682 -21.428  3   NaN
#> x4 3264.904 3284.063 3302.678 3360.214 -1608.452   8.459  8  0.39

# in isolation
anova(x)
#>        AIC    SABIC       HQ      BIC    logLik
#> x 3249.739 3262.512 3274.921 3313.279 -1608.869

# with priors on first model
model <- "Theta = 1-4
          PRIOR = (1-4, a1, lnorm, 0, 10)"
xp <- mirt(Science, model)
anova(xp, x2)
#>         AIC    SABIC       HQ      BIC    logLik   logPost df
#> xp 3249.829 3262.602 3275.012 3313.369 -1608.915 -1622.881 NA
#> x2 3241.935 3257.103 3271.839 3317.389 -1601.967 -1601.967  3
anova(xp)
#>         AIC    SABIC       HQ      BIC    logLik   logPost
#> xp 3249.829 3262.602 3275.012 3313.369 -1608.915 -1622.881

# bounded parameter
dat <- expand.table(LSAT7)
mod <- mirt(dat, 1)
mod2 <- mirt(dat, 1, itemtype = c(rep('2PL', 4), '3PL'))
anova(mod, mod2) #unbounded test
#>           AIC    SABIC       HQ      BIC    logLik    X2 df    p
#> mod  5337.610 5354.927 5356.263 5386.688 -2658.805              
#> mod2 5339.559 5358.607 5360.077 5393.544 -2658.779 0.052  1 0.82
anova(mod, mod2, bounded = TRUE) #bounded
#>           AIC    SABIC       HQ      BIC    logLik    X2 df    p
#> mod  5337.610 5354.927 5356.263 5386.688 -2658.805              
#> mod2 5339.559 5358.607 5360.077 5393.544 -2658.779 0.052  1 0.41

# priors
model <- 'F = 1-5
          PRIOR = (5, g, norm, -1, 1)'
mod1b <- mirt(dat, model, itemtype = c(rep('2PL', 4), '3PL'))
anova(mod1b)
#>            AIC   SABIC       HQ      BIC    logLik   logPost
#> mod1b 5339.571 5358.62 5360.089 5393.556 -2658.786 -2659.705

model2 <- 'F = 1-5
          PRIOR = (1-5, g, norm, -1, 1)'
mod2b <- mirt(dat, model2, itemtype = '3PL')
anova(mod1b, mod2b)
#>            AIC    SABIC       HQ      BIC    logLik   logPost df
#> mod1b 5339.571 5358.620 5360.089 5393.556 -2658.786 -2659.705 NA
#> mod2b 5348.307 5374.282 5376.286 5421.923 -2659.153 -2664.007  4

# sampling weights, where X2 is corrected
w <- rep(c(.5, 1.5), length.out = nrow(dat))
rasch <- mirt(dat, 1, itemtype = 'Rasch', survey.weights = w,
              survey.weights.type = 'sampling', SE = TRUE)
twopl <- mirt(dat, 1, survey.weights = w,
              survey.weights.type = 'sampling', SE = TRUE)
(res <- anova(rasch, twopl))
#>            AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> rasch 5339.809 5351.158 5353.344 5375.041 -2662.383               
#> twopl 5339.126 5358.324 5362.021 5398.724 -2656.841 8.525  4 0.081
attr(res, 'X2_scale') # X2 was divided by this value
#> [1] 1.300312
attr(res, 'p_df')     # degrees of freedom used for the p-value
#> [1] 3.632109

# }
```
