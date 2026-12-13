# Tutorial 2: Models for polytomous items

Items with ordered response categories, such as rating scales, have
several IRT models that differ in how they build the category
probabilities. This tutorial

1.  introduces the graded response model and the (generalized) partial
    credit family
2.  fits the rating scale, partial credit, generalized partial credit,
    graded and nominal models
3.  compares nested models with likelihood-ratio tests and non-nested
    ones with information criteria
4.  uses the nominal model to check whether the categories are ordered
    as intended
5.  plots category curves and information, and checks fit
6.  fits the graded rating scale model and merges a sparse category

``` r

library(mirt)
```

    Loading required package: stats4

    Loading required package: lattice

## 1. The data

`Science` contains four items from the Consumer Protection and
Perceptions of Science and Technology section of the 1992 Euro-Barometer
survey, answered by 392 people in Great Britain on a four-point
agreement scale (1 = strongly disagree, 4 = strongly agree).

``` r

head(Science)
```

      Comfort Work Future Benefit
    1       4    4      3       2
    2       3    3      3       3
    3       3    2      2       3
    4       3    2      2       3
    5       3    4      4       1
    6       4    4      3       3

``` r

sapply(Science, table)
```

      Comfort Work Future Benefit
    1       5   33     14      21
    2      32   98     72     100
    3     266  206    210     193
    4      89   55     96      78

The lowest category is rare, particularly for `Comfort` (5 responses),
which will matter for the threshold estimates.

## 2. Two ways to build category probabilities

For an item with categories \\k = 0, \dots, K\\:

**Graded response model (GRM;** Samejima, 1969**).** Model the
cumulative probabilities with 2PL curves that share a slope,

\\ P(y \ge k \mid \theta) = \sigma(a\theta + d_k), \qquad d_1 \> d_2 \>
\cdots \> d_K, \\

and take differences: \\P(y = k \mid \theta) = P(y \ge k \mid \theta) -
P(y \ge k + 1 \mid \theta)\\. The thresholds \\b_k = -d_k / a\\ are the
points where \\P(y \ge k) = 0.5\\, and they are always ordered.

**Generalized partial credit model (GPCM;** Muraki, 1992**).** Model
each pair of adjacent categories with a logistic curve, \\\log\\P(y = k)
/ P(y = k - 1)\\ = a\theta + \delta_k\\, which gives

\\ P(y = k \mid \theta) = \frac{\exp(k a \theta + \sum\_{m=1}^{k}
\delta_m)} {\sum\_{h=0}^{K} \exp(h a \theta + \sum\_{m=1}^{h}
\delta_m)}. \\

Here the step parameters need not be ordered. Constraining the GPCM
gives two Rasch-family models: the **partial credit model** (PCM), with
\\a = 1\\ for every item and the latent variance estimated
(`itemtype = "Rasch"` for polytomous data), and the **rating scale
model** (RSM), which also forces every item to share the same step
pattern, shifted by an item location \\c_j\\.

The **nominal response model** (Bock, 1972) frees the scoring of the
categories: \\P(y = k \mid \theta) \propto \exp(a\\ s_k\\ \theta +
d_k)\\, where the scoring coefficients \\s_k\\ (`ak0`–`ak3` in `mirt`)
are estimated, apart from \\s_0 = 0\\ and \\s_K = K\\ fixed for
identification. The GPCM is the nominal model with \\s_k = k\\.

## 3. Fitting the models

``` r

mod_rsm  <- mirt(Science, 1, itemtype = "rsm", verbose = FALSE)
mod_pcm  <- mirt(Science, 1, itemtype = "Rasch", verbose = FALSE)
mod_gpcm <- mirt(Science, 1, itemtype = "gpcm", verbose = FALSE)
mod_grm  <- mirt(Science, 1, itemtype = "graded", verbose = FALSE)
mod_nom  <- mirt(Science, 1, itemtype = "nominal", verbose = FALSE)
```

The RSM, PCM, GPCM and nominal models are nested in that order, so each
step can be tested:

``` r

anova(mod_rsm, mod_pcm)
```

             AIC SABIC   HQ  BIC logLik     X2 df p
    mod_rsm 3288  3293 3299 3316  -1637            
    mod_pcm 3265  3275 3285 3316  -1619 35.269  6 0

``` r

anova(mod_pcm, mod_gpcm)
```

              AIC SABIC   HQ  BIC logLik     X2 df     p
    mod_pcm  3265  3275 3285 3316  -1619                
    mod_gpcm 3257  3270 3283 3321  -1613 13.182  3 0.004

``` r

anova(mod_gpcm, mod_nom)
```

              AIC SABIC   HQ  BIC logLik    X2 df    p
    mod_gpcm 3257  3270 3283 3321  -1613              
    mod_nom  3265  3284 3303 3360  -1608 8.456  8 0.39

The rating scale constraint is rejected, and so are equal slopes.
Freeing the category scores (the nominal model) does not improve on the
GPCM (\\p = 0.39\\), so the categories behave like ordered, equally
spaced scores.

The GRM and the GPCM have the same number of parameters but are not
nested, so only the information criteria compare them:

``` r

anova(mod_grm, mod_gpcm)[, c("AIC", "SABIC", "BIC", "logLik")]
```

              AIC SABIC  BIC logLik
    mod_grm  3250  3263 3313  -1609
    mod_gpcm 3257  3270 3321  -1613

The GRM has the higher log-likelihood and therefore the lower AIC and
BIC. The remaining sections use the GRM.

## 4. Reading the parameters

``` r

coef(mod_grm, IRTpars = TRUE, simplify = TRUE)$items
```

                a     b1      b2     b3
    Comfort 1.042 -4.669 -2.5341 1.4073
    Work    1.226 -2.385 -0.7351 1.8488
    Future  2.293 -2.282 -0.9653 0.8563
    Benefit 1.095 -3.058 -0.9057 1.5419

`Future` has by far the largest slope. Every item’s first threshold is
far below the mean (\\b_1 \< -2\\): disagreeing strongly is rare. The
first threshold of `Comfort` (\\b_1 = -4.7\\) rests on 5 responses, so
it is poorly determined.

For the GPCM, `IRTpars = TRUE` gives the step locations \\b_k =
-\delta_k / a\\, where the curves of adjacent categories cross:

``` r

coef(mod_gpcm, IRTpars = TRUE, simplify = TRUE)$items
```

                 a     b1      b2     b3
    Comfort 0.8653 -3.271 -2.8817 1.5329
    Work    0.8409 -2.034 -1.0320 2.0580
    Future  2.2043 -2.087 -0.9791 0.8352
    Benefit 0.7238 -2.900 -1.1052 1.6270

The GPCM steps of `Comfort` are almost equal (\\b_1 = -3.27\\, \\b_2 =
-2.88\\). Steps close together, or reversed (\\b\_{k+1} \< b_k\\), mean
that category \\k\\ is never the most likely response at any \\\theta\\.
This does not by itself mean the categories are out of order: the steps
describe adjacent-category comparisons, not cumulative ones.

## 5. Checking the category order with the nominal model

The nominal model’s scoring coefficients answer the ordering question
directly. If the categories are ordered and equally spaced, the
estimates are near \\0, 1, 2, 3\\:

``` r

coef(mod_nom, simplify = TRUE)$items[, c("a1", "ak0", "ak1", "ak2", "ak3")]
```

                a1 ak0    ak1   ak2 ak3
    Comfort 1.0080   0 1.5406 1.999   3
    Work    0.8408   0 0.6890 1.500   3
    Future  2.0407   0 0.7615 1.861   3
    Benefit 0.7790   0 1.0362 1.742   3

All four items have increasing scores, so higher categories reflect
higher \\\theta\\, as the scale intends. Unequal spacing (for example
`Comfort`, whose second category scores closer to the third) is within
what the likelihood-ratio test above could not distinguish from equal
spacing.

## 6. Category curves and information

``` r

plot(mod_grm, type = "trace")
```

![](figures/tutorial-02-polytomous-unnamed-chunk-9-1.png)

The information of a polytomous item is

\\ I_j(\theta) = \sum\_{k}
\frac{\\P'\_{jk}(\theta)\\^2}{P\_{jk}(\theta)}, \\

where \\P'\_{jk}\\ is the derivative with respect to \\\theta\\. With
several thresholds, the information is spread over a wider range of
\\\theta\\ than for a dichotomous item.

``` r

plot(mod_grm, type = "infotrace", facet_items = FALSE)
```

![](figures/tutorial-02-polytomous-unnamed-chunk-10-1.png)

``` r

plot(mod_grm, type = "rxx")
```

![](figures/tutorial-02-polytomous-unnamed-chunk-10-2.png)

`Future` contributes most of the information. The conditional
reliability \\I(\theta) / \\I(\theta) + 1\\\\ peaks at about 0.71, stays
above 0.6 from roughly \\\theta = -3\\ to \\\theta = 1.7\\, and falls
quickly above that: four agree/disagree items cannot separate people in
the top of the distribution, because the highest category is easy to
reach.

``` r

marginal_rxx(mod_grm)
```

    [1] 0.6688

## 7. Fit

\\S\text{-}X^2\\ extends to polytomous items by comparing observed and
expected category frequencies within summed-score groups:

``` r

itemfit(mod_grm)
```

         item  S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
    1 Comfort 4.774       6          0  0.573
    2    Work 8.756       9          0  0.460
    3  Future 7.543       8          0  0.479
    4 Benefit 9.928      11          0  0.537

No item misfits. For overall fit, four items with four categories leave
too few degrees of freedom for the default \\M_2\\; `type = "C2"`
collapses the categories into univariate and bivariate moments of the
item scores, which needs fewer:

``` r

M2(mod_grm, type = "C2")
```

             M2 df p RMSEA RMSEA_5 RMSEA_95 SRMSR  TLI  CFI
    stats 19.18  2 0 0.148   0.092    0.212 0.073 0.73 0.91

The test rejects exact fit, but with only 2 degrees of freedom it cannot
say where the misfit lies, and the RMSEA’s confidence interval is wide.
The SRMSR (0.07) shows that the residual correlations are modest. The
item-level statistics and the nominal model above are the more
informative checks for a scale this short.

## 8. A rating scale version of the GRM

The rating scale model constrains the GPCM so that all items share one
set of step parameters. The graded rating scale model
(`itemtype = "grsm"`; Muraki, 1990) does the same for the GRM: the
category parameters (`b1`–`b3` below) are common to all items, each
item’s are shifted by a single location parameter `c` (fixed at 0 for
the first item), and the slopes stay free. It suits scales whose items
share a response format, as here.

``` r

mod_grsm <- mirt(Science, 1, itemtype = "grsm", verbose = FALSE)
coef(mod_grsm, simplify = TRUE)$items
```

               a1    b1    b2      b3       c
    Comfort 1.718 3.549 1.683 -0.9554  0.0000
    Work    1.117 3.549 1.683 -0.9554 -0.9469
    Future  1.245 3.549 1.683 -0.9554 -0.2943
    Benefit 1.114 3.549 1.683 -0.9554 -0.6830

``` r

anova(mod_grsm, mod_grm)
```

              AIC SABIC   HQ  BIC logLik     X2 df p
    mod_grsm 3264  3272 3280 3304  -1622            
    mod_grm  3250  3263 3275 3313  -1609 26.174  6 0

As with the RSM in section 3, the common-threshold constraint is
rejected: the items differ in the spacing of their categories, not only
in their location.

## 9. Merging a sparse category

Only 5 people chose the lowest category of `Comfort`, so its first
threshold has a large standard error:

``` r

mod_grm_se <- mirt(Science, 1, SE = TRUE, verbose = FALSE)
coef(mod_grm_se, IRTpars = TRUE, printSE = TRUE)$Comfort
```

             a     b1      b2     b3
    par 1.0418 -4.669 -2.5341 1.4073
    SE  0.1883  0.813  0.3914 0.2307

Merging categories 1 and 2 of that item removes the poorly determined
threshold. The item then has three categories while the others keep
four, which
[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md)
handles without any change to the call:

``` r

sci_merged <- Science
sci_merged$Comfort[sci_merged$Comfort == 1] <- 2
mod_merged <- mirt(sci_merged, 1, SE = TRUE, verbose = FALSE)
coef(mod_merged, IRTpars = TRUE, printSE = TRUE)$Comfort
```

             a      b1     b2
    par 0.9950 -2.6392 1.4541
    SE  0.1806  0.4144 0.2424

``` r

c(original = marginal_rxx(mod_grm), merged = marginal_rxx(mod_merged))
```

    original   merged 
      0.6688   0.6694 

``` r

cor(fscores(mod_grm), fscores(mod_merged))
```

           F1
    F1 0.9998

The remaining thresholds and the slope of `Comfort` hardly change, the
reliability is the same, and the scores correlate almost perfectly.
Merging costs nothing here and removes an unstable parameter; with a
larger sample the rare category could be kept. Note that the two models
are fitted to different data, so their likelihoods and information
criteria cannot be compared.

## References

- Bock, R. D. (1972). Estimating item parameters and latent ability when
  responses are scored in two or more nominal categories.
  *Psychometrika, 37*(1), 29–51.
- Cai, L., & Hansen, M. (2013). Limited-information goodness-of-fit
  testing of hierarchical item factor models. *British Journal of
  Mathematical and Statistical Psychology, 66*(2), 245–276.
- Masters, G. N. (1982). A Rasch model for partial credit scoring.
  *Psychometrika, 47*(2), 149–174.
- Muraki, E. (1990). Fitting a polytomous item response model to
  Likert-type data. *Applied Psychological Measurement, 14*(1), 59–71.
- Muraki, E. (1992). A generalized partial credit model: Application of
  an EM algorithm. *Applied Psychological Measurement, 16*(2), 159–176.
- Samejima, F. (1969). Estimation of latent ability using a response
  pattern of graded scores. *Psychometrika Monograph Supplement, 34*(4,
  Pt. 2).
- Thissen, D., Cai, L., & Bock, R. D. (2010). The nominal categories
  item response model. In M. L. Nering & R. Ostini (Eds.), *Handbook of
  polytomous item response theory models* (pp. 43–75). Routledge.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
