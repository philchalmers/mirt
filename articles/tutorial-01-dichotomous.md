# Tutorial 1: Models for right/wrong items

Tests scored right/wrong can be modelled with the Rasch, 2PL, 3PL or 4PL
model. The choice rests on more than an information criterion: it also
depends on whether each item fits, on whether local independence holds,
and on whether the data can support the extra parameters at all. This
tutorial

1.  scores a multiple-choice test with its answer key
2.  fits the Rasch, 2PL and 3PL models, the last with a prior on the
    guessing parameter
3.  compares them with likelihood-ratio tests, information criteria and
    \\M_2\\
4.  checks item fit (\\S\text{-}X^2\\, infit and outfit) and local
    dependence
5.  looks at two items with almost no slope, and checks the key of one
    with the nominal response model
6.  tries a 4PL with priors on both asymptotes

``` r

library(mirt)
```

## 1. Scoring the data

`SAT12` holds the chosen options (1 to 5) of 600 students on 32
multiple-choice items of a 12th-grade science test; a value of 8 marks
an omitted item.
[`key2binary()`](https://philchalmers.github.io/mirt/reference/key2binary.md)
scores each response as 1 if it matches the key and 0 otherwise, so
omissions are scored as wrong.

``` r

key <- c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5)
dat <- key2binary(SAT12, key)
dim(dat)
```

    [1] 600  32

``` r

round(colMeans(dat), 2)
```

     Item.1  Item.2  Item.3  Item.4  Item.5  Item.6  Item.7  Item.8  Item.9 Item.10 
       0.28    0.57    0.28    0.38    0.62    0.16    0.76    0.20    0.88    0.42 
    Item.11 Item.12 Item.13 Item.14 Item.15 Item.16 Item.17 Item.18 Item.19 Item.20 
       0.98    0.42    0.66    0.72    0.82    0.41    0.96    0.35    0.55    0.87 
    Item.21 Item.22 Item.23 Item.24 Item.25 Item.26 Item.27 Item.28 Item.29 Item.30 
       0.92    0.94    0.31    0.73    0.38    0.46    0.86    0.53    0.34    0.44 
    Item.31 Item.32 
       0.83    0.16 

The proportions correct range from 0.16 to 0.98.

## 2. Three models

Writing \\\sigma(x) = 1 / (1 + e^{-x})\\ for the logistic function,

- **Rasch**: \\P(y\_{ij} = 1 \mid \theta_i) = \sigma(\theta_i + d_j)\\
  with \\\theta_i \sim N(0, \sigma^2\_\theta)\\. All slopes are 1 and
  the latent variance is estimated; the summed score is a sufficient
  statistic for \\\theta\\.
- **2PL**: \\\sigma(a_j \theta_i + d_j)\\ with \\\theta_i \sim N(0,
  1)\\. Each item has its own slope.
- **3PL**: \\g_j + (1 - g_j)\\\sigma(a_j \theta_i + d_j)\\. The lower
  asymptote \\g_j\\ is the probability that a student of very low
  ability answers correctly, for instance by guessing.

The 3PL is hard to estimate by maximum likelihood: only the few students
at the bottom of the distribution carry information about \\g_j\\, and
\\g_j\\ trades off against \\a_j\\ and \\d_j\\. `mirt` estimates \\g_j\\
on the logit scale, so a prior on \\\operatorname{logit}(g_j)\\ can be
added in the model syntax. With five options, \\g_j \approx 1/5\\ is a
natural centre, and \\\operatorname{logit}(0.2) \approx -1.4\\. A prior
\\N(-1.4, 0.5^2)\\ keeps most of its mass between \\g = 0.1\\ and \\g =
0.35\\. The `PRIOR` line applies it to items 1 to 32, and estimation
becomes maximum a posteriori (MAP) for those parameters.

``` r

mod_rasch <- mirt(dat, 1, itemtype = "Rasch", verbose = FALSE)
mod_2pl   <- mirt(dat, 1, itemtype = "2PL", verbose = FALSE)

spec_3pl <- mirt.model("
  F = 1-32
  PRIOR = (1-32, g, norm, -1.4, 0.5)")
mod_3pl  <- mirt(dat, spec_3pl, itemtype = "3PL", verbose = FALSE)
```

For comparison, the 3PL without a prior:

``` r

mod_3pl_ml <- mirt(dat, 1, itemtype = "3PL", verbose = FALSE)
g_ml  <- coef(mod_3pl_ml, simplify = TRUE)$items[, "g"]
g_map <- coef(mod_3pl, simplify = TRUE)$items[, "g"]
round(rbind(ML = summary(g_ml), MAP = summary(g_map)), 3)
```

         Min. 1st Qu. Median  Mean 3rd Qu.  Max.
    ML  0.001   0.020  0.139 0.151   0.209 0.495
    MAP 0.082   0.174  0.190 0.185   0.197 0.270

Without the prior, several lower asymptotes are pushed to the boundary
at 0 (4 below 0.01) and others to values near 0.5, which are implausible
for five-option items. With the prior the estimates stay between 0.08
and 0.27.

## 3. Comparing the models

The Rasch model is the 2PL with equal slopes, so the likelihood-ratio
test applies:

``` r

anova(mod_rasch, mod_2pl)
```

                AIC SABIC    HQ   BIC logLik      X2 df p
    mod_rasch 19353 19393 19409 19498  -9643             
    mod_2pl   19106 19184 19215 19387  -9489 309.029 31 0

The 2PL fits far better (\\X^2 = 309\\ on 31 degrees of freedom), and
every information criterion agrees: the items differ in how well they
discriminate.

The 3PL fit with a prior is a MAP estimate, so its log-likelihood is not
maximised and the likelihood-ratio statistic does not have its usual
distribution. [`anova()`](https://rdrr.io/r/stats/anova.html) reports
both the log-likelihood and the log-posterior, but no test:

``` r

anova(mod_2pl, mod_3pl)
```

              AIC SABIC    HQ   BIC logLik logPost df
    mod_2pl 19106 19184 19215 19387  -9489   -9489 NA
    mod_3pl 19075 19192 19239 19497  -9441   -9454 32

A fairer comparison is limited-information fit. \\M_2\\ uses the
proportion correct for every item and the joint proportion correct for
every pair, and its RMSEA and SRMSR measure the size of the misfit:

``` r

rbind(Rasch = M2(mod_rasch), `2PL` = M2(mod_2pl), `3PL` = M2(mod_3pl))
```

             M2  df p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
    Rasch 992.4 495 0 0.041   0.037    0.045 0.070 0.893 0.894
    2PL   684.0 464 0 0.028   0.024    0.032 0.045 0.950 0.953
    3PL   558.4 432 0 0.022   0.016    0.027 0.040 0.969 0.973

The exact-fit test rejects all three models, which is common with 32
items and 496 pairwise moments. RMSEA and SRMSR both improve from the
Rasch to the 2PL, and a little more for the 3PL. Whether that last step
is worth 32 parameters, most of them shaped by the prior, is a judgement
call; the item-level checks below are done on the 2PL.

## 4. Item fit

### \\S\text{-}X^2\\

[`itemfit()`](https://philchalmers.github.io/mirt/reference/itemfit.md)
computes Orlando and Thissen’s \\S\text{-}X^2\\ by default. For each
item and each summed score \\s\\, it compares the observed proportion
correct with the model-implied proportion

\\ E(y_j \mid S = s) = \frac{\int P_j(\theta)\\ f^{\*j}(s - 1 \mid
\theta)\\ \phi(\theta)\\ d\theta} {\int f(s \mid \theta)\\
\phi(\theta)\\ d\theta}, \\

where \\f(s \mid \theta)\\ is the distribution of the summed score given
\\\theta\\ and \\f^{\*j}\\ the same distribution without item \\j\\,
both computed by the Lord–Wingersky recursion. With 32 items there are
many tests, so the \\p\\-values are adjusted for the false discovery
rate:

``` r

fit_2pl <- itemfit(mod_2pl, p.adjust = "fdr")
fit_2pl[fit_2pl$p.S_X2 < 0.05, ]
```

          item S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
    25 Item.25 46.1      19      0.049  0.015

Only item 25 misfits after the adjustment, and its RMSEA is small.

### Infit and outfit

For the Rasch model the traditional statistics are infit and outfit.
With \\z\_{ij} = (y\_{ij} - P\_{ij}) / \sqrt{P\_{ij}(1 - P\_{ij})}\\ and
\\\hat\theta_i\\ plugged in, outfit is the mean of \\z\_{ij}^2\\ over
people and infit is \\\sum_i (y\_{ij} - P\_{ij})^2 / \sum_i P\_{ij}(1 -
P\_{ij})\\, which down-weights the responses of people far from the
item. Both have expectation 1; values well below 1 mean the item
discriminates more than the model allows and values above 1 mean less.

``` r

rasch_fit <- itemfit(mod_rasch, fit_stats = "infit")
rasch_fit[order(rasch_fit$infit), ][c(1:3, 30:32), ]
```

          item outfit z.outfit infit z.infit
    18 Item.18  0.766   -5.144 0.811  -5.446
    26 Item.26  0.794   -5.998 0.826  -6.395
    2   Item.2  0.797   -5.446 0.845  -5.720
    30 Item.30  1.097    2.472 1.086   2.817
    32 Item.32  1.400    3.261 1.138   1.783
    12 Item.12  1.187    4.391 1.152   4.644

The items with the lowest infit are those the 2PL gives the largest
slopes; the items with the highest infit are those it gives the
smallest. Infit and outfit here tell the same story as the
likelihood-ratio test above.

## 5. Local dependence

[`residuals()`](https://rdrr.io/r/stats/residuals.html) with
`type = "Q3"` gives Yen’s \\Q_3\\: the correlation, across people, of
the residuals \\y\_{ij} - P_j(\hat\theta_i)\\ of two items. With \\J\\
items its expected value under local independence is about \\-1/(J - 1)
\approx -0.03\\, and values above about 0.2 are often taken as a sign of
dependence.

``` r

q3 <- residuals(mod_2pl, type = "Q3", verbose = FALSE)
q3[lower.tri(q3, diag = TRUE)] <- NA
round(range(q3, na.rm = TRUE), 3)
```

    [1] -0.178  0.114

No pair of items shows positive dependence of note. The largest values
in absolute size are negative, which is the usual pattern on a long
test.

## 6. Items with almost no slope

The 2PL slopes, sorted:

``` r

a <- coef(mod_2pl, simplify = TRUE)$items[, "a1"]
round(sort(a), 2)
```

    Item.32 Item.12 Item.30  Item.9  Item.4 Item.21 Item.23  Item.8 Item.16 Item.25 
       0.13    0.16    0.39    0.53    0.58    0.61    0.64    0.69    0.73    0.77 
     Item.1 Item.29 Item.19  Item.5  Item.7 Item.10 Item.14 Item.28  Item.3 Item.13 
       0.80    0.84    0.84    0.99    1.00    1.01    1.04    1.07    1.07    1.10 
     Item.6 Item.24 Item.15  Item.2 Item.26 Item.20 Item.22 Item.17 Item.18 Item.11 
       1.15    1.21    1.29    1.50    1.53    1.54    1.54    1.55    1.70    1.73 
    Item.27 Item.31 
       1.92    2.34 

Items 32 and 12 have slopes near zero: whether a student answers them
correctly says almost nothing about the student’s ability. Plotting the
curves of the weakest and strongest items makes the difference visible:

``` r

plot(mod_2pl, type = "trace", which.items = c(12, 32, 31, 2), facet_items = FALSE)
```

![](figures/tutorial-01-dichotomous-unnamed-chunk-12-1.png)

Near-zero slopes on a multiple-choice test are often caused by a
miskeyed item or by a distractor that attracts able students. The
proportion choosing each option, split by the summed score on the other
items, is a quick check:

``` r

total <- rowSums(dat[, -32])
grp <- cut(total, quantile(total, 0:4 / 4), include.lowest = TRUE)
round(prop.table(table(grp, option = SAT12[, 32]), 1), 2)
```

             option
    grp          1    2    3    4    5    8
      [4,14]  0.11 0.25 0.35 0.08 0.18 0.03
      (14,18] 0.15 0.25 0.36 0.08 0.14 0.01
      (18,22] 0.15 0.13 0.49 0.08 0.14 0.00
      (22,31] 0.07 0.07 0.63 0.04 0.20 0.00

For item 32 the keyed option, 5, is chosen by about the same share of
students in every group, while option 3 rises from about a third of the
lowest quarter to almost two thirds of the highest. That is the pattern
of a miskeyed item. The key used here is the one distributed with the
original TESTFACT analyses of these data, and, as the
[`?SAT12`](https://philchalmers.github.io/mirt/reference/SAT12.md) help
page notes, the key for item 32 should probably be 3 rather than 5. With
real data, a pattern like this is a reason to check the key and the
item’s content before any further analysis. \## 7. Checking the key with
the nominal response model

The nominal response model (see [Tutorial
2](https://philchalmers.github.io/mirt/articles/tutorial-02-polytomous.md))
can be fitted to the chosen options of item 32 directly, while the other
31 items stay scored right/wrong. Each option \\k\\ gets its own slope
\\a\\s_k\\ and intercept \\d_k\\, \\P(y = k \mid \theta) \propto \exp(a
s_k \theta + d_k)\\, so the option that is chosen more often as
\\\theta\\ increases is the one with the largest slope, whatever the key
says. Omitted responses are treated as missing.

``` r

item32 <- SAT12[, 32]
item32[item32 == 8] <- NA
mixdat <- data.frame(dat[, -32], Item.32 = item32)
mod_nom32 <- mirt(mixdat, 1, itemtype = c(rep("2PL", 31), "nominal"), verbose = FALSE)
cf32 <- coef(mod_nom32)$Item.32
option_slopes <- cf32[1, "a1"] * cf32[1, paste0("ak", 0:4)]
names(option_slopes) <- paste("option", 1:5)
round(option_slopes, 3)
```

    option 1 option 2 option 3 option 4 option 5 
       0.000   -0.442    0.393   -0.194    0.244 

Option 3 has the largest slope, and the keyed option 5 is barely above
the reference option 1. The trace lines show the same thing:

``` r

itemplot(mod_nom32, 32)
```

![](figures/tutorial-01-dichotomous-unnamed-chunk-15-1.png)

Rescoring item 32 with option 3 as the correct answer and refitting the
2PL:

``` r

dat_rekey <- dat
dat_rekey[, 32] <- as.integer(SAT12[, 32] == 3)
mod_rekey <- mirt(dat_rekey, 1, verbose = FALSE)
rbind(original_key = coef(mod_2pl, simplify = TRUE)$items[32, c("a1", "d")],
      key_3        = coef(mod_rekey, simplify = TRUE)$items[32, c("a1", "d")])
```

                     a1       d
    original_key 0.1295 -1.6516
    key_3        0.4903 -0.2372

``` r

itemfit(mod_rekey)[32, ]
```

          item  S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
    32 Item.32 23.51      20      0.017  0.265

The slope rises from 0.13 to 0.49 and the item fits. Whether 3 is the
right key is a question about the item’s content, but the model has made
the case for asking it.

## 8. An upper asymptote: the 4PL

The 4PL adds an upper asymptote \\u_j\\, \\P = g_j + (u_j -
g_j)\\\sigma(a_j\theta + d_j)\\, for items that even very able students
sometimes miss through carelessness. Like \\g_j\\, \\u_j\\ is informed
only by the few people at one end of the scale, so a prior is
essentially required. Here \\\operatorname{logit}(u_j) \sim N(3,
0.5^2)\\, which centres \\u_j\\ near 0.95:

``` r

spec_4pl <- mirt.model("
  F = 1-32
  PRIOR = (1-32, g, norm, -1.4, 0.5), (1-32, u, norm, 3, 0.5)")
mod_4pl <- mirt(dat, spec_4pl, itemtype = "4PL", verbose = FALSE)
summary(coef(mod_4pl, simplify = TRUE)$items[, "u"])
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
      0.941   0.953   0.955   0.959   0.961   0.982 

``` r

M2(mod_4pl)
```

             M2  df     p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
    stats 497.2 400 0.001  0.02   0.014    0.026 0.042 0.974 0.979

\\M_2\\ improves a little over the 3PL, but the upper asymptotes barely
move from the centre of the prior: with 600 students the data say almost
nothing about \\u_j\\, and the improvement in fit is bought with 32
parameters that the prior, not the data, determines. For this test the
2PL (or a 3PL with a prior) is the defensible choice.

## References

- Orlando, M., & Thissen, D. (2000). Likelihood-based item-fit indices
  for dichotomous item response theory models. *Applied Psychological
  Measurement, 24*(1), 50–64.
- Maydeu-Olivares, A., & Joe, H. (2006). Limited information
  goodness-of-fit testing in multidimensional contingency tables.
  *Psychometrika, 71*(4), 713–732.
- Wright, B. D., & Masters, G. N. (1982). *Rating scale analysis*. MESA
  Press.
- Yen, W. M. (1984). Effects of local item dependence on the fit and
  equating performance of the three-parameter logistic model. *Applied
  Psychological Measurement, 8*(2), 125–145.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
