# Tutorial 0: Quickstart

This tutorial fits a single item response model from start to finish:

1.  read and summarise the data
2.  fit a two-parameter logistic (2PL) model and read its parameters
3.  compare it with the Rasch model
4.  check overall, item-level, and pairwise fit
5.  plot the item curves and the test information
6.  estimate the latent trait scores and their reliability

Later tutorials take each of these steps further. Every tutorial uses
only data shipped with `mirt` (or simulated in the tutorial), so the
code runs as-is once the package is installed.

``` r

library(mirt)
```

    Loading required package: stats4

    Loading required package: lattice

``` r

packageVersion("mirt")
```

    [1] '1.49'

## 1. The data

`LSAT7` contains five dichotomously scored items from Section 7 of the
Law School Admission Test (Bock & Lieberman, 1970), stored as a table of
the \\2^5 = 32\\ response patterns and their frequencies.
[`expand.table()`](https://philchalmers.github.io/mirt/reference/expand.table.md)
turns the table into one row per examinee.

``` r

head(LSAT7)
```

      Item.1 Item.2 Item.3 Item.4 Item.5 freq
    1      0      0      0      0      0   12
    2      0      0      0      0      1   19
    3      0      0      0      1      0    1
    4      0      0      0      1      1    7
    5      0      0      1      0      0    3
    6      0      0      1      0      1   19

``` r

dat <- expand.table(LSAT7)
dim(dat)
```

    [1] 1000    5

[`itemstats()`](https://philchalmers.github.io/mirt/reference/itemstats.md)
gives the classical item statistics: the proportion correct (`mean`),
the corrected item–total correlation (`cor_if_rm`), and coefficient
alpha with each item removed.

``` r

itemstats(dat)
```

    $overall
        N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
     1000      3.707    1.199     0.456 0.453     0.886  0.143 0.052

    $itemstats
              N K  mean    sd cor_if_rm   smc alpha_if_rm
    Item.1 1000 2 0.828 0.378     0.246 0.063       0.396
    Item.2 1000 2 0.658 0.475     0.247 0.081       0.394
    Item.3 1000 2 0.772 0.420     0.313 0.106       0.345
    Item.4 1000 2 0.606 0.489     0.223 0.053       0.415
    Item.5 1000 2 0.843 0.364     0.175 0.038       0.438

All items are easy (proportions correct from 0.61 to 0.84), and with
only five items alpha is low (0.45). Item 3 has the strongest item–total
correlation, so we can expect it to have the largest slope below.

## 2. The 2PL model

In `mirt` the 2PL is written in *slope–intercept* form,

\\ P(y\_{ij} = 1 \mid \theta_i) = \frac{1}{1 + \exp\\-(a_j \theta_i +
d_j)\\}, \qquad \theta_i \sim N(0, 1), \\

where \\a_j\\ is the slope and \\d_j\\ the intercept of item \\j\\. The
more familiar *difficulty* is \\b_j = -d_j / a_j\\, the value of
\\\theta\\ at which \\P = 0.5\\. The slope–intercept form is used
because it extends directly to more than one dimension
(\\\mathbf{a}\_j^\top \boldsymbol{\theta}\_i + d_j\\), where a single
difficulty is no longer defined.

The parameters are estimated by maximising the *marginal* likelihood, in
which \\\theta\\ is integrated out:

\\ L(\mathbf{a}, \mathbf{d}) = \prod\_{i=1}^{N} \int \prod\_{j=1}^{J}
P_j(\theta)^{y\_{ij}} \\ \\1 - P_j(\theta)\\^{1 - y\_{ij}} \\
\phi(\theta) \\ d\theta . \\

[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md)
approximates the integral with a fixed grid of quadrature points (61 for
one dimension) and maximises it with the EM algorithm of Bock & Aitkin
(1981). The E-step computes, for every examinee, the posterior weight of
each quadrature node; the M-step then fits each item separately as a
weighted logistic regression on those nodes. The second argument, `1`,
asks for one latent dimension; `itemtype = "2PL"` is the default for
dichotomous items. `SE = TRUE` adds standard errors from the observed
information matrix.

``` r

m2pl <- mirt(dat, 1, SE = TRUE, verbose = FALSE)
m2pl
```


    Call:
    mirt(data = dat, model = 1, SE = TRUE, verbose = FALSE)

    Full-information item factor analysis with 1 factor(s).
    Converged within 1e-04 tolerance after 28 EM iterations.
    mirt version: 1.49 
    M-step optimizer: BFGS 
    EM acceleration: Ramsay 
    Number of rectangular quadrature: 61
    Latent density type: Gaussian 

    Information matrix estimated with method: Oakes
    Second-order test: model is a possible local maximum
    Condition number of information matrix =  30.23

    Log-likelihood = -2659
    Estimated parameters: 10 
    AIC = 5338
    BIC = 5387; SABIC = 5355
    G2 (21) = 31.7, p = 0.0628
    RMSEA = 0.023, CFI = NaN, TLI = NaN

The output reports convergence (28 EM cycles), the method used for the
information matrix and its condition number, information criteria, and
the \\G^2\\ statistic against the saturated multinomial model. \\G^2\\
is only valid here because all \\2^5\\ patterns have reasonable expected
counts; with more items it is not, and the \\M_2\\ statistic in section
4 is used instead.

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the estimates.
With `simplify = TRUE` the items are collected in one matrix; the
columns `g` and `u` are the lower and upper asymptotes, fixed at 0 and 1
in the 2PL.

``` r

coef(m2pl, simplify = TRUE)
```

    $items
              a1     d g u
    Item.1 0.988 1.856 0 1
    Item.2 1.081 0.808 0 1
    Item.3 1.706 1.804 0 1
    Item.4 0.765 0.486 0 1
    Item.5 0.736 1.855 0 1

    $means
    F1 
     0 

    $cov
       F1
    F1  1

`IRTpars = TRUE` converts the intercepts to difficulties \\b_j = -d_j /
a_j\\:

``` r

coef(m2pl, IRTpars = TRUE, simplify = TRUE)$items
```

                a       b g u
    Item.1 0.9879 -1.8787 0 1
    Item.2 1.0809 -0.7475 0 1
    Item.3 1.7058 -1.0577 0 1
    Item.4 0.7652 -0.6351 0 1
    Item.5 0.7358 -2.5204 0 1

Item 3 discriminates most (\\a = 1.71\\); item 5 is the easiest (\\b =
-2.52\\). Standard errors for each item are printed with
`printSE = TRUE` (on the slope–intercept scale; with `IRTpars = TRUE`
they are transformed with the delta method):

``` r

coef(m2pl, printSE = TRUE)$Item.3
```

            a1      d logit(g) logit(u)
    par 1.7058 1.8042     -999      999
    SE  0.3204 0.2044       NA       NA

``` r

coef(m2pl, printSE = TRUE, IRTpars = TRUE)$Item.3
```

             a       b  g  u
    par 1.7058 -1.0577  0  1
    SE  0.3204  0.1154 NA NA

## 3. Comparing with the Rasch model

The Rasch model sets every slope to 1, \\P(y\_{ij}=1\mid\theta_i) =
1/(1+\exp\\-(\theta_i + d_j)\\)\\, and estimates the variance of
\\\theta\\ instead. It is nested in the 2PL (it is the 2PL with \\a_1 =
\cdots = a_J\\), so the two can be compared with a likelihood-ratio
test.

``` r

mrasch <- mirt(dat, 1, itemtype = "Rasch", verbose = FALSE)
coef(mrasch, simplify = TRUE)
```

    $items
           a1     d g u
    Item.1  1 1.868 0 1
    Item.2  1 0.791 0 1
    Item.3  1 1.461 0 1
    Item.4  1 0.521 0 1
    Item.5  1 1.993 0 1

    $means
    F1 
     0 

    $cov
          F1
    F1 1.022

``` r

anova(mrasch, m2pl)
```

            AIC SABIC   HQ  BIC logLik     X2 df     p
    mrasch 5342  5352 5353 5371  -2665                
    m2pl   5338  5355 5356 5387  -2659 12.192  4 0.016

The likelihood-ratio statistic is \\X^2 = 2(\ell\_{2PL} - \ell\_{Rasch})
= 12.2\\ on 4 degrees of freedom (\\p = 0.016\\), and AIC favours the
2PL, while BIC and SABIC, which penalise the four extra slopes more
heavily, favour the Rasch model. With \\N = 1000\\ the evidence against
equal slopes is modest; we continue with the 2PL.

## 4. Model fit

### Overall fit: \\M_2\\

\\M_2\\ (Maydeu-Olivares & Joe, 2006) is a limited-information statistic
built from the univariate and bivariate margins (proportions correct and
joint proportions for every pair of items). Unlike \\G^2\\, it stays
well behaved when most response patterns are rare.

``` r

M2(m2pl)
```

             M2 df     p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
    stats 11.94  5 0.036 0.037   0.009    0.065 0.032 0.937 0.968

``` r

M2(mrasch)
```

             M2 df     p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
    stats 23.17  9 0.006  0.04    0.02     0.06 0.047 0.928 0.936

Both models have small RMSEA values (below 0.05), and the 2PL has the
smaller SRMSR (the root mean square of the residual correlations).

### Item fit: \\S\text{-}X^2\\

[`itemfit()`](https://philchalmers.github.io/mirt/reference/itemfit.md)
computes Orlando & Thissen’s (2000) \\S\text{-}X^2\\ by default. For
each item it compares the observed proportion correct within each
summed-score group with the proportion the model implies, where the
model-implied proportions come from the Lord–Wingersky recursion.

``` r

itemfit(m2pl)
```

        item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
    1 Item.1  4.749       2      0.037  0.093
    2 Item.2 14.453       2      0.079  0.001
    3 Item.3  1.270       2      0.000  0.530
    4 Item.4  5.238       2      0.040  0.073
    5 Item.5  0.941       2      0.000  0.625

Item 2 is the only item that fits poorly (\\S\text{-}X^2 = 14.5\\, \\df
= 2\\, \\p = 0.001\\), although its RMSEA (0.079) shows the misfit is
moderate in size. With only five items there are just six summed-score
groups, so the statistic has 2 degrees of freedom and limited power;
later tutorials look at item fit on longer tests, where `empirical.plot`
and other diagnostics become more informative.

### Local dependence

The model assumes local independence: given \\\theta\\, the responses
are independent. [`residuals()`](https://rdrr.io/r/stats/residuals.html)
gives Chen & Thissen’s (1997) LD \\X^2\\ for each pair in the lower
triangle and the signed Cramér’s V in the upper triangle; `type = "Q3"`
gives Yen’s (1984) \\Q_3\\, the correlation between the residuals
\\y\_{ij} - P_j(\hat\theta_i)\\ of two items.

``` r

residuals(m2pl)
```

    LD matrix (lower triangle) and standardized residual correlations (upper triangle)

    Upper triangle summary:
       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
     -0.037  -0.020  -0.007   0.001   0.024   0.051 

           Item.1 Item.2 Item.3 Item.4 Item.5
    Item.1        -0.021 -0.029  0.051  0.049
    Item.2  0.453         0.033 -0.016 -0.037
    Item.3  0.854  1.060        -0.012 -0.002
    Item.4  2.572  0.267  0.153         0.000
    Item.5  2.389  1.384  0.003  0.000       

``` r

residuals(m2pl, type = "Q3")
```

    Q3 summary statistics:
       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
     -0.214  -0.156  -0.129  -0.111  -0.070   0.009 

           Item.1 Item.2 Item.3 Item.4 Item.5
    Item.1  1.000 -0.135 -0.214 -0.012  0.009
    Item.2 -0.135  1.000 -0.163 -0.134 -0.125
    Item.3 -0.214 -0.163  1.000 -0.170 -0.115
    Item.4 -0.012 -0.134 -0.170  1.000 -0.055
    Item.5  0.009 -0.125 -0.115 -0.055  1.000

No LD \\X^2\\ value exceeds the critical \\\chi^2_1\\ value of 3.84.
With \\J\\ items, \\Q_3\\ has an expected value near \\-1/(J-1) =
-0.25\\ under local independence, so the mildly negative values here are
not a concern.

## 5. Item curves and information

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
test-level curves, and
[`itemplot()`](https://philchalmers.github.io/mirt/reference/itemplot.md)
a single item. The item characteristic (trace) curves are drawn with
`type = "trace"`:

``` r

plot(m2pl, type = "trace", facet_items = FALSE)
```

![](figures/tutorial-00-quickstart-unnamed-chunk-13-1.png)

The Fisher information that item \\j\\ contributes at \\\theta\\ is, for
the 2PL,

\\ I_j(\theta) = a_j^2 \\ P_j(\theta) \\ \\1 - P_j(\theta)\\, \\

which peaks at \\\theta = b_j\\ with height \\a_j^2 / 4\\. The test
information is the sum over items, and the conditional standard error of
\\\hat\theta\\ is approximately \\1 / \sqrt{I(\theta)}\\.

``` r

plot(m2pl, type = "infoSE")
```

![](figures/tutorial-00-quickstart-unnamed-chunk-14-1.png)

``` r

itemplot(m2pl, 3, type = "infotrace")
```

![](figures/tutorial-00-quickstart-unnamed-chunk-15-1.png)

The test is most precise below the mean: all items are easy, so they
discriminate best among examinees of low ability; the test information
peaks at about \\\theta = -1.1\\. Even there it is only about 1.47, so
the standard error never drops below about 0.83. Five items cannot
measure any examinee precisely.

The expected summed score, \\E(S \mid \theta) = \sum_j P_j(\theta)\\,
links the latent scale back to the number-correct scale.
`plot(type = "score")` draws it, and
[`expected.test()`](https://philchalmers.github.io/mirt/reference/expected.test.md)
evaluates it at chosen values of \\\theta\\:

``` r

plot(m2pl, type = "score")
```

![](figures/tutorial-00-quickstart-unnamed-chunk-16-1.png)

``` r

expected.test(m2pl, matrix(c(-2, -1, 0, 1, 2)))
```

    [1] 1.697 2.846 3.899 4.492 4.772

An examinee at the mean is expected to answer about 3.9 of the 5 items
correctly, which is another view of how easy the test is.

Finally, [`summary()`](https://rdrr.io/r/base/summary.html) re-expresses
the slopes as standardized factor loadings, \\\lambda_j = (a_j / 1.702)
/ \sqrt{1 + (a_j / 1.702)^2}\\, the metric of item factor analysis (see
[Tutorial
5](https://philchalmers.github.io/mirt/articles/tutorial-05-multidimensional.md)):

``` r

summary(m2pl)
```

              F1    h2
    Item.1 0.502 0.252
    Item.2 0.536 0.287
    Item.3 0.708 0.501
    Item.4 0.410 0.168
    Item.5 0.397 0.157

           SE.F1
    Item.1 0.067
    Item.2 0.060
    Item.3 0.066
    Item.4 0.060
    Item.5 0.069

    SS loadings:  1.366 
    Proportion Var:  0.273 

    Factor correlations: 

       F1
    F1  1

## 6. Scores and reliability

[`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
estimates \\\theta\\ for each examinee. The default is the expected a
posteriori (EAP) estimate, the mean of the posterior \\p(\theta \mid
\mathbf{y}\_i) \propto \phi(\theta) \prod_j
P_j(\theta)^{y\_{ij}}\\1-P_j(\theta)\\^{1-y\_{ij}}\\, with the posterior
standard deviation as its standard error. Other estimators are available
through `method` (`"MAP"`, `"ML"`, `"WLE"`, `"EAPsum"`, and plausible
values with `plausible.draws`).

``` r

fs <- fscores(m2pl, full.scores.SE = TRUE)
head(cbind(dat, fs))
```

      Item.1 Item.2 Item.3 Item.4 Item.5    F1  SE_F1
    1      0      0      0      0      0 -1.87 0.6927
    2      0      0      0      0      0 -1.87 0.6927
    3      0      0      0      0      0 -1.87 0.6927
    4      0      0      0      0      0 -1.87 0.6927
    5      0      0      0      0      0 -1.87 0.6927
    6      0      0      0      0      0 -1.87 0.6927

Because the 2PL weights the items by their slopes, examinees with the
same summed score but different patterns get different EAP estimates.
`method = "EAPsum"` instead gives one estimate per summed score, which
is convenient for score-conversion tables, and also compares the
observed and expected frequencies of each summed score:

``` r

fscores(m2pl, method = "EAPsum", full.scores = FALSE)
```

      Sum.Scores     F1 SE_F1 observed expected std.res
    0          0 -1.870 0.693       12    10.09   0.601
    1          1 -1.432 0.684       40    44.66   0.697
    2          2 -0.949 0.694      114   109.77   0.403
    3          3 -0.413 0.721      205   207.75   0.191
    4          4  0.152 0.759      321   319.18   0.102
    5          5  0.727 0.801      308   308.55   0.031

Two reliability coefficients summarise the precision of the scores.
[`empirical_rxx()`](https://philchalmers.github.io/mirt/reference/empirical_rxx.md)
uses the estimates themselves, \\\hat\rho =
\operatorname{Var}(\hat\theta) / \\\operatorname{Var}(\hat\theta) +
\overline{SE^2}\\\\;
[`marginal_rxx()`](https://philchalmers.github.io/mirt/reference/marginal_rxx.md)
integrates the test information over the latent density.

``` r

empirical_rxx(fs)
```

        F1 
    0.4522 

``` r

marginal_rxx(m2pl)
```

    [1] 0.4418

Both agree with coefficient alpha from section 1 (about 0.45): five
items give low reliability, whatever the model.

## 7. Saving and reusing a fit

A fitted model is an S4 object that can be saved with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and loaded later.
[`extract.mirt()`](https://philchalmers.github.io/mirt/reference/extract.mirt.md)
pulls out individual pieces, and
[`extract.item()`](https://philchalmers.github.io/mirt/reference/extract.item.md)
returns a single item that can be passed to functions such as
[`probtrace()`](https://philchalmers.github.io/mirt/reference/probtrace.md)
and
[`iteminfo()`](https://philchalmers.github.io/mirt/reference/iteminfo.md).

``` r

extract.mirt(m2pl, "logLik")
```

    [1] -2659

``` r

item3 <- extract.item(m2pl, 3)
theta <- matrix(c(-2, 0, 2))
probtrace(item3, theta)
```

              P.0    P.1
    [1,] 0.833048 0.1670
    [2,] 0.141338 0.8587
    [3,] 0.005401 0.9946

``` r

iteminfo(item3, theta)
```

    [1] 0.40469 0.35313 0.01563

``` r

saveRDS(m2pl, "m2pl.rds")
m2pl <- readRDS("m2pl.rds")
```

## 8. Where next

- [Tutorial
  1](https://philchalmers.github.io/mirt/articles/tutorial-01-dichotomous.md)
  compares the Rasch, 2PL, 3PL and 4PL models on a longer test and goes
  further into item fit.
- [Tutorial
  2](https://philchalmers.github.io/mirt/articles/tutorial-02-polytomous.md)
  covers items with ordered categories.
- [Tutorial
  3](https://philchalmers.github.io/mirt/articles/tutorial-03-scoring.md)
  compares the scoring methods of
  [`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
  in detail.
- [Tutorials
  4–9](https://philchalmers.github.io/mirt/articles/tutorials.md) cover
  multiple groups and DIF, multidimensional models, non-normal latent
  densities, constraints and custom items, inference and simulation, and
  latent class and mixture models.

## References

- Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood
  estimation of item parameters: Application of an EM algorithm.
  *Psychometrika, 46*(4), 443–459.
- Bock, R. D., & Lieberman, M. (1970). Fitting a response model for *n*
  dichotomously scored items. *Psychometrika, 35*(2), 179–197.
- Chalmers, R. P. (2012). mirt: A multidimensional item response theory
  package for the R environment. *Journal of Statistical Software,
  48*(6), 1–29.
- Chen, W.-H., & Thissen, D. (1997). Local dependence indexes for item
  pairs using item response theory. *Journal of Educational and
  Behavioral Statistics, 22*(3), 265–289.
- Maydeu-Olivares, A., & Joe, H. (2006). Limited information
  goodness-of-fit testing in multidimensional contingency tables.
  *Psychometrika, 71*(4), 713–732.
- Orlando, M., & Thissen, D. (2000). Likelihood-based item-fit indices
  for dichotomous item response theory models. *Applied Psychological
  Measurement, 24*(1), 50–64.
- Yen, W. M. (1984). Effects of local item dependence on the fit and
  equating performance of the three-parameter logistic model. *Applied
  Psychological Measurement, 8*(2), 125–145.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
