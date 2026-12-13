# Tutorial 4: Multiple groups and differential item functioning

An item shows differential item functioning (DIF) when people from
different groups with the same \\\theta\\ have different probabilities
of answering it correctly. DIF matters for two reasons: it makes
individual scores unfair, and it biases comparisons of group means. This
tutorial uses simulated data, so the true DIF is known, and

1.  explains how
    [`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
    identifies the scale across groups
2.  screens all items for DIF from a fully constrained model
3.  purifies the anchor and refits with the anchor items, testing the
    suspect items
4.  measures the size of DIF with the compensatory and non-compensatory
    DRF statistics
5.  shows how ignoring DIF changes the estimated group difference

``` r

library(mirt)
```

## 1. Simulated data

Two groups of 1000 people answer 15 2PL items. The focal group’s mean is
0.3 lower than the reference group’s. Items 1 and 2 are 0.6 logits
harder for the focal group (uniform DIF), and item 3 has a larger slope
in the focal group (non-uniform DIF). The other 12 items work the same
in both groups.

``` r

J <- 15; N <- 1000
a <- matrix(rlnorm(J, 0.2, 0.3)); d <- matrix(rnorm(J))
a_foc <- a; d_foc <- d
d_foc[1:2] <- d_foc[1:2] - 0.6
a_foc[3]   <- a_foc[3] + 0.8

dat <- rbind(simdata(a, d, N, itemtype = "2PL"),
             simdata(a_foc, d_foc, N, itemtype = "2PL", mu = -0.3))
group <- factor(rep(c("ref", "foc"), each = N), levels = c("ref", "foc"))
```

## 2. Identifying the scale across groups

In a single group the scale is fixed by \\\theta \sim N(0, 1)\\. With
two groups, freeing both groups’ means and variances is only possible if
some item parameters are held equal across groups: these *anchor* items
carry the link. Formally, if every item parameter were free, the
transformation \\\theta^\* = (\theta - \mu_F)/\sigma_F\\ in the focal
group, with \\a^\* = a\sigma_F\\ and \\d^\* = d + a\mu_F\\, would leave
the likelihood unchanged.

[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
sets the first level of `group` as the reference, with mean 0 and
variance 1. The `invariance` argument lists the items whose parameters
are constrained equal, plus `"free_means"` and `"free_var"` to estimate
the focal group’s mean and variance.

## 3. Screening every item

With no prior knowledge of which items are clean, a common start is the
fully constrained model: all items equal across groups, focal mean and
variance free.

``` r

mod_conf <- multipleGroup(dat, 1, group,
                          invariance = c(colnames(dat), "free_means", "free_var"),
                          verbose = FALSE)
coef(mod_conf, simplify = TRUE)$foc[c("means", "cov")]
```

    $means
         F1 
    -0.3418 

    $cov
          F1
    F1 1.087

[`DIF()`](https://philchalmers.github.io/mirt/reference/DIF.md) with
`scheme = "drop"` frees the slope and intercept of one item at a time
and reports the likelihood-ratio test and the change in information
criteria (negative AIC and BIC values favour the freed model):

``` r

dif_drop <- DIF(mod_conf, which.par = c("a1", "d"), scheme = "drop",
                p.adjust = "fdr", verbose = FALSE)
dif_drop
```

             groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
    Item_1  ref,foc      TRUE -47.404 -42.556 -43.291 -36.202 51.404  2     0 0.000
    Item_2  ref,foc      TRUE -26.943 -22.095 -22.830 -15.741 30.943  2     0 0.000
    Item_3  ref,foc      TRUE -19.403 -14.556 -15.290  -8.202 23.403  2     0 0.000
    Item_4  ref,foc      TRUE   3.959   8.806   8.072  15.160  0.041  2  0.98 0.980
    Item_5  ref,foc      TRUE   3.247   8.094   7.360  14.448  0.753  2 0.686 0.792
    Item_6  ref,foc      TRUE   2.414   7.262   6.527  13.616  1.586  2 0.452 0.613
    Item_7  ref,foc      TRUE   3.525   8.373   7.638  14.727  0.475  2 0.789 0.845
    Item_8  ref,foc      TRUE   1.074   5.922   5.187  12.276  2.926  2 0.232 0.498
    Item_9  ref,foc      TRUE  -0.982   3.866   3.131  10.220  4.982  2 0.083 0.279
    Item_10 ref,foc      TRUE   2.403   7.250   6.516  13.604  1.597  2  0.45 0.613
    Item_11 ref,foc      TRUE   1.127   5.975   5.240  12.329  2.873  2 0.238 0.498
    Item_12 ref,foc      TRUE  -0.751   4.096   3.362  10.451  4.751  2 0.093 0.279
    Item_13 ref,foc      TRUE   1.583   6.431   5.696  12.785  2.417  2 0.299 0.498
    Item_14 ref,foc      TRUE   2.575   7.422   6.688  13.776  1.425  2  0.49 0.613
    Item_15 ref,foc      TRUE   1.442   6.290   5.555  12.644  2.558  2 0.278 0.498

Items 1–3 are flagged; the others are not. In real data the flagged set
is less clear-cut, and DIF items left in the anchor bias the tests of
the other items. The usual remedy is *purification*: free the flagged
items, test the rest again against the smaller anchor, and repeat until
no new item is flagged. `scheme = "drop_sequential"` automates the loop:

``` r

dif_seq <- DIF(mod_conf, which.par = c("a1", "d"), scheme = "drop_sequential",
               seq_stat = 0.05, p.adjust = "fdr", verbose = FALSE)
dif_seq
```

            groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
    Item_1 ref,foc      TRUE -49.297 -44.450 -45.184 -38.096 53.297  2     0 0.000
    Item_2 ref,foc      TRUE -27.637 -22.789 -23.524 -16.435 31.637  2     0 0.000
    Item_3 ref,foc      TRUE  -9.859  -5.012  -5.746   1.343 13.859  2 0.001 0.001

The loop ends with the same three items, now tested against a clean
anchor of the other 12.

## 4. Testing with an anchor

The 12 unflagged items become the anchor, and the three suspects are
free in both groups:

``` r

anchors <- colnames(dat)[4:15]
mod_anc <- multipleGroup(dat, 1, group,
                         invariance = c(anchors, "free_means", "free_var"),
                         SE = TRUE, verbose = FALSE)
coef(mod_anc, simplify = TRUE)$foc[c("means", "cov")]
```

    $means
         F1 
    -0.2722 

    $cov
         F1
    F1 1.05

[`DIF()`](https://philchalmers.github.io/mirt/reference/DIF.md) with the
default `scheme = "add"` now constrains each suspect in turn and tests
the loss of fit:

``` r

DIF(mod_anc, which.par = c("a1", "d"), items2test = 1:3, verbose = FALSE)
```

            groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
    Item_1 ref,foc      TRUE -49.297 -44.450 -45.184 -38.096 53.297  2     0 0.000
    Item_2 ref,foc      TRUE -27.637 -22.789 -23.524 -16.435 31.637  2     0 0.000
    Item_3 ref,foc      TRUE  -9.859  -5.012  -5.746   1.343 13.859  2 0.001 0.001

All three items show DIF. Testing the slopes and the intercepts
separately tells uniform from non-uniform DIF:

``` r

DIF(mod_anc, which.par = "a1", items2test = 1:3, verbose = FALSE)
```

            groups converged    AIC  SABIC     HQ    BIC     X2 df     p adj_p
    Item_1 ref,foc      TRUE  1.313  3.737  3.370  6.914  0.687  1 0.407 0.755
    Item_2 ref,foc      TRUE  1.221  3.645  3.278  6.822  0.779  1 0.378 0.755
    Item_3 ref,foc      TRUE -9.773 -7.350 -7.717 -4.173 11.773  1 0.001 0.002

``` r

DIF(mod_anc, which.par = "d", items2test = 1:3, verbose = FALSE)
```

            groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
    Item_1 ref,foc      TRUE -50.995 -48.571 -48.938 -45.394 52.995  1     0 0.000
    Item_2 ref,foc      TRUE -25.179 -22.755 -23.122 -19.578 27.179  1     0 0.000
    Item_3 ref,foc      TRUE   1.988   4.412   4.045   7.589  0.012  1 0.914 0.914

Items 1 and 2 differ only in their intercepts (uniform DIF) and item 3
only in its slope (non-uniform DIF), as simulated. The item curves by
group make the difference visible:

``` r

itemplot(mod_anc, 1)
```

![](figures/tutorial-04-dif-unnamed-chunk-9-1.png)

``` r

itemplot(mod_anc, 3)
```

![](figures/tutorial-04-dif-unnamed-chunk-9-2.png)

## 5. How large is the DIF?

A significant test does not say whether DIF matters in practice. The DRF
statistics of Chalmers (2018) compare the expected score functions
\\S_F(\theta)\\ and \\S_R(\theta)\\ of the focal and reference groups,
integrated over a latent density \\f(\theta)\\ (by default an empirical
histogram estimated from the data):

\\ \text{sDRF} = \int \\S_F(\theta) - S_R(\theta)\\ f(\theta)\\ d\theta,
\qquad \text{uDRF} = \int \|S_F(\theta) - S_R(\theta)\|\\ f(\theta)\\
d\theta. \\

The signed version (sDRF) allows differences in opposite directions to
cancel, the unsigned version (uDRF) does not, and dDRF is the root mean
square. For an item, \\S(\theta)\\ is the expected item score, so the
values are on the probability scale; for the test, \\S\\ is the expected
summed score. The starred columns divide by the pooled standard
deviation of the score, giving a Cohen’s \\d\\-type effect size.

``` r

DRF(mod_anc, DIF = TRUE, plot = FALSE)[1:4, ]
```

       groups   item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
    1 ref,foc Item_1 -0.154 0.154 0.161 -0.920 0.920 0.958
    2 ref,foc Item_2 -0.109 0.109 0.124 -0.513 0.513 0.580
    3 ref,foc Item_3  0.031 0.071 0.091  0.103 0.239 0.304
    4 ref,foc Item_4  0.000 0.000 0.000  0.000 0.000 0.000

``` r

DRF(mod_anc)
```

       groups n_focal_items   sDRF  uDRF  dDRF  sDRF* uDRF* dDRF*
    1 ref,foc            15 -0.233 0.233 0.242 -0.081 0.081 0.084

Item 1 lowers the focal group’s expected score by about 0.15 at the same
\\\theta\\, and item 2 by about 0.11. For item 3 the signed value is
small, because the larger slope helps focal people above the crossing
point and hurts those below it, while the unsigned value is larger. Over
the whole test, a focal person is expected to score about a quarter of a
point lower than a reference person with the same \\\theta\\.

These are point estimates. With `draws`,
[`DRF()`](https://philchalmers.github.io/mirt/reference/DRF.md) takes
draws from the sampling distribution of the parameters (using the
estimated covariance matrix, hence `SE = TRUE` above) and reports
confidence intervals and tests of \\\text{sDRF} = 0\\ and \\\text{uDRF}
= 0\\:

``` r

DRF(mod_anc, draws = 500)
```

          groups n_focal_items   stat CI_2.5 CI_97.5     X2 df p
    sDRF ref,foc            15 -0.233 -0.314  -0.158 35.552  1 0
    uDRF ref,foc            15  0.233  0.158   0.312  72.66  2 0
    dDRF ref,foc            15  0.242  0.168   0.325            

``` r

DRF(mod_anc, DIF = TRUE, focal_items = 1:3, draws = 500)
```

    $sDIF
       groups   item   sDIF CI_2.5 CI_97.5     X2 df     p
    1 ref,foc Item_1 -0.154 -0.200  -0.118 51.185  1     0
    2 ref,foc Item_2 -0.109 -0.151  -0.068 30.938  1     0
    3 ref,foc Item_3  0.031 -0.008   0.062   2.86  1 0.091

    $uDIF
       groups   item  uDIF CI_2.5 CI_97.5      X2 df p
    1 ref,foc Item_1 0.154  0.117   0.200 104.566  2 0
    2 ref,foc Item_2 0.109  0.071   0.151  63.308  2 0
    3 ref,foc Item_3 0.071  0.032   0.111  16.713  2 0

    $dDIF
       groups   item  dDIF CI_2.5 CI_97.5
    1 ref,foc Item_1 0.161  0.124   0.207
    2 ref,foc Item_2 0.124  0.086   0.168
    3 ref,foc Item_3 0.091  0.041   0.134

The intervals for items 1 and 2 are well away from 0. For item 3 the
signed interval covers 0 but the unsigned one does not: the item
functions differently in the two groups, but the differences cancel when
averaged over the focal group’s distribution, so the item does not
favour either group overall. This is the distinction between the
compensatory (signed) and non-compensatory (unsigned) statistics.

## 6. What DIF does to the group comparison

The true focal mean is \\-0.3\\. The fully constrained model, which
treats the DIF items as clean, attributes their extra difficulty to the
focal group’s ability:

``` r

c(constrained = coef(mod_conf, simplify = TRUE)$foc$means,
  anchored    = coef(mod_anc, simplify = TRUE)$foc$means)
```

    constrained.F1    anchored.F1 
           -0.3418        -0.2722 

The constrained estimate is about 0.07 lower than the anchored one: the
extra difficulty of items 1 and 2 for the focal group has been read as
lower ability. Both estimates also differ from \\-0.3\\ by sampling
error (the standard error of the mean difference is about 0.05 here),
but the constrained model’s error has a direction, and it grows with the
number of DIF items and the size of their DIF. In real data, where the
truth is unknown, comparing the group difference under the constrained
and anchored models is a direct way to see whether DIF changes the
substantive conclusion.

## References

- Chalmers, R. P. (2018). Model-based measures for detecting and
  quantifying response bias. *Psychometrika, 83*(3), 696–732.
- Chalmers, R. P., Counsell, A., & Flora, D. B. (2016). It might not
  make a big DIF: Improved differential test functioning statistics that
  account for sampling variability. *Educational and Psychological
  Measurement, 76*(1), 114–140.
- Thissen, D., Steinberg, L., & Wainer, H. (1993). Detection of
  differential item functioning using the parameters of item response
  models. In P. W. Holland & H. Wainer (Eds.), *Differential item
  functioning* (pp. 67–113). Erlbaum.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
