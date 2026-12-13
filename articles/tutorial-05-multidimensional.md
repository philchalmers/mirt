# Tutorial 5: Multidimensional and bifactor models

`mirt` stands for *multidimensional* IRT, and every model in the earlier
tutorials is a special case with one factor. This tutorial uses
simulated data with a known structure and

1.  writes the multidimensional 2PL and its link to factor analysis
2.  fits exploratory models and rotates them
3.  specifies a confirmatory model with
    [`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
4.  fits a bifactor model with
    [`bfactor()`](https://philchalmers.github.io/mirt/reference/bfactor.md)
5.  shows how a unidimensional model overstates the reliability of
    bifactor data

``` r

library(mirt)
```

    Loading required package: stats4

    Loading required package: lattice

## 1. The multidimensional 2PL

With \\D\\ factors, the 2PL becomes

\\ P(y\_{ij} = 1 \mid \boldsymbol\theta_i) = \sigma(\mathbf a_j^\top
\boldsymbol\theta_i + d_j), \qquad \boldsymbol\theta_i \sim N(\mathbf 0,
\boldsymbol\Sigma). \\

This is the normal-ogive item factor analysis model up to the logistic
link. With the scaling constant \\1.702\\ that maps the logistic to the
normal ogive, the slopes convert to the standardized loadings of factor
analysis on the underlying continuous responses:

\\ \lambda\_{jk} = \frac{a\_{jk}/1.702}{\sqrt{1 + \mathbf a_j^\top
\boldsymbol\Sigma\\ \mathbf a_j / 1.702^2}}, \qquad h^2_j =
\boldsymbol\lambda_j^\top \boldsymbol\Sigma\\ \boldsymbol\lambda_j . \\

[`summary()`](https://rdrr.io/r/base/summary.html) reports these
loadings and communalities;
[`coef()`](https://rdrr.io/r/stats/coef.html) reports the slopes.

The marginal likelihood now has a \\D\\-dimensional integral. With fixed
quadrature, the number of nodes grows as \\Q^D\\, so
[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md)
reduces the number of points per dimension as \\D\\ grows, and for more
than three or four factors the quasi-Monte Carlo EM (`method = "QMCEM"`)
or the Metropolis–Hastings Robbins–Monro algorithm (`method = "MHRM"`)
are better choices.

## 2. Simulated two-factor data

Twenty items load on two correlated factors (\\\rho = 0.5\\): items 1–10
on the first and 11–20 on the second, except items 5 and 15, which load
on both.

``` r

N <- 1500
a <- matrix(0, 20, 2)
a[1:10, 1]  <- rlnorm(10, 0.2, 0.25)
a[11:20, 2] <- rlnorm(10, 0.2, 0.25)
a[c(5, 15), ] <- c(0.7, 0.7, 0.6, 0.8)
d <- matrix(rnorm(20))
sigma <- matrix(c(1, 0.5, 0.5, 1), 2)
dat <- simdata(a, d, N, itemtype = "2PL", sigma = sigma)
```

## 3. Exploratory models

Passing a number of factors fits an exploratory model. The slopes of a
\\D\\-factor model are only identified up to a rotation, so
[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md) fixes
\\D(D-1)/2\\ of them to zero during estimation, sets \\\boldsymbol\Sigma
= \mathbf I\\, and the solution is rotated afterwards.

``` r

mod1 <- mirt(dat, 1, verbose = FALSE)
```

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -17653.35, -17653.349, -17653.347

``` r

mod2 <- mirt(dat, 2, verbose = FALSE)
anova(mod1, mod2)
```

           AIC SABIC    HQ   BIC logLik      X2 df p
    mod1 35387 35472 35466 35599 -17653             
    mod2 34968 35095 35085 35282 -17425 456.213 19 0

``` r

rbind(`1 factor` = M2(mod1), `2 factors` = M2(mod2))
```

                 M2  df     p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
    1 factor  815.9 170     0  0.05   0.047    0.054 0.046 0.897 0.908
    2 factors 122.1 151 0.959  0.00   0.000    0.000 0.017 1.005 1.000

The second factor improves the fit greatly, and \\M_2\\ no longer
rejects the two-factor model.
[`summary()`](https://rdrr.io/r/base/summary.html) rotates the loadings;
an oblique rotation such as oblimin also estimates the factor
correlation:

``` r

summary(mod2, rotate = "oblimin")
```


    Rotation:  oblimin 

    Rotated factor loadings: 

                F1     F2    h2
    Item_1  -0.038  0.535 0.266
    Item_2   0.002  0.604 0.366
    Item_3   0.047  0.636 0.438
    Item_4  -0.069  0.470 0.191
    Item_5   0.243  0.328 0.252
    Item_6  -0.006  0.646 0.414
    Item_7  -0.022  0.561 0.302
    Item_8  -0.047  0.572 0.300
    Item_9   0.047  0.469 0.246
    Item_10  0.047  0.441 0.219
    Item_11  0.469  0.039 0.241
    Item_12  0.468  0.111 0.287
    Item_13  0.540 -0.017 0.282
    Item_14  0.638 -0.040 0.381
    Item_15  0.415  0.326 0.423
    Item_16  0.682 -0.016 0.453
    Item_17  0.533  0.023 0.297
    Item_18  0.518 -0.026 0.254
    Item_19  0.512 -0.008 0.258
    Item_20  0.775 -0.013 0.590

    Rotated SS loadings:  3.263 2.981 

    Factor correlations: 

          F1 F2
    F1 1.000   
    F2 0.535  1

The rotation recovers the structure: two blocks of ten items, items 5
and 15 loading on both, and a factor correlation near 0.5. The order and
sign of rotated factors are arbitrary, so here the second rotated factor
corresponds to the first simulated one.

### How many factors?

The number of factors is itself a modelling choice. A third factor can
be added and judged in the same way:

``` r

mod3 <- mirt(dat, 3, verbose = FALSE)
sapply(list(`1` = mod1, `2` = mod2, `3` = mod3), function(m)
  c(logLik = extract.mirt(m, "logLik"), AIC = extract.mirt(m, "AIC"),
    BIC = extract.mirt(m, "BIC")))
```

                1      2      3
    logLik -17653 -17425 -17411
    AIC     35387  34968  34976
    BIC     35599  35282  35385

``` r

head(round(summary(mod3, rotate = "oblimin", verbose = FALSE)$rotF, 2))
```

              F1   F2    F3
    Item_1 -0.04 0.49  0.24
    Item_2  0.01 0.57  0.11
    Item_3  0.07 0.63 -0.02
    Item_4 -0.06 0.48 -0.06
    Item_5  0.25 0.32  0.01
    Item_6  0.01 0.68 -0.14

``` r

colSums(summary(mod3, rotate = "oblimin", verbose = FALSE)$rotF^2)
```

        F1     F2     F3 
    3.2603 2.8776 0.3242 

AIC and BIC both prefer two factors. The third rotated factor has small
loadings everywhere (its sum of squared loadings is a tenth of the
others’): it is fitting noise. \\M_2\\ would not help here, since the
two-factor model already fits.

### Estimation in more dimensions

With three factors the default EM uses \\15^3 = 3375\\ quadrature nodes.
Two alternatives scale better. Quasi-Monte Carlo EM (`method = "QMCEM"`)
replaces the grid with a fixed set of low-discrepancy points (5000 by
default, whatever the dimension). The Metropolis–Hastings Robbins–Monro
algorithm (`method = "MHRM"`; Cai, 2010) draws imputations of
\\\boldsymbol\theta\\ by Metropolis–Hastings and updates the parameters
with stochastic approximation, so its cost grows only linearly with the
number of factors. Its log-likelihood is not a by-product of the
algorithm and is estimated afterwards by Monte Carlo integration.

``` r

mod3_qmc  <- mirt(dat, 3, method = "QMCEM", verbose = FALSE)
mod3_mhrm <- mirt(dat, 3, method = "MHRM", verbose = FALSE)
sapply(list(EM = mod3, QMCEM = mod3_qmc, MHRM = mod3_mhrm), function(m)
  c(logLik = extract.mirt(m, "logLik"), BIC = extract.mirt(m, "BIC")))
```

               EM  QMCEM   MHRM
    logLik -17411 -17411 -17415
    BIC     35385  35386  35393

All three reach practically the same solution. For four or more factors,
fixed quadrature becomes impractical and QMCEM or MHRM is the way to go.

## 4. Confirmatory models

[`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
specifies which items load on which factor, and `COV` names the factor
covariances to estimate:

``` r

spec <- mirt.model("
  F1 = 1-10, 15
  F2 = 5, 11-20
  COV = F1*F2")
mod_cfa <- mirt(dat, spec, verbose = FALSE)
summary(mod_cfa)
```

               F1    F2    h2
    Item_1  0.506       0.256
    Item_2  0.607       0.369
    Item_3  0.671       0.450
    Item_4  0.421       0.177
    Item_5  0.346 0.251 0.183
    Item_6  0.641       0.411
    Item_7  0.544       0.296
    Item_8  0.538       0.290
    Item_9  0.500       0.250
    Item_10 0.473       0.224
    Item_11       0.496 0.246
    Item_12       0.542 0.294
    Item_13       0.528 0.279
    Item_14       0.609 0.371
    Item_15 0.356 0.444 0.325
    Item_16       0.669 0.447
    Item_17       0.547 0.300
    Item_18       0.502 0.252
    Item_19       0.505 0.255
    Item_20       0.766 0.586

    SS loadings:  2.97 3.291 
    Proportion Var:  0.149 0.165 

    Factor correlations: 

          F1 F2
    F1 1.000   
    F2 0.537  1

The confirmatory model fixes 18 of the 40 slopes to zero and estimates
the factor correlation, 16 fewer parameters than the exploratory model.
It is nested in the exploratory model (with the same number of factors,
the exploratory model is the saturated slope pattern), so the
likelihood-ratio test applies:

``` r

anova(mod_cfa, mod2)
```

              AIC SABIC    HQ   BIC logLik     X2 df     p
    mod_cfa 34952 35044 35037 35180 -17433                
    mod2    34968 35095 35085 35282 -17425 15.265 16 0.505

The restrictions are not rejected.
[`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
also takes `CONSTRAIN`, `FIXED`, `START`, `PRIOR`, `MEAN`, and other
keywords; [Tutorial
7](https://philchalmers.github.io/mirt/articles/tutorial-07-constraints-lltm-custom.md)
uses several of them.

## 5. Bifactor models

In a bifactor model every item loads on a general factor \\G\\ and on
one of several specific factors \\S_1, \dots, S_K\\, all uncorrelated.
It suits tests built from item clusters such as reading passages
(testlets), where items in the same cluster share variance beyond what
\\G\\ explains. Gibbons and Hedeker (1992) showed that, because each
item loads on at most two factors, the \\(K+1)\\-dimensional integral
reduces to \\K\\ two-dimensional ones, so the model can be fitted with
many specific factors at the cost of a two-dimensional model.

The simulated data have 18 items in three clusters of six:

``` r

ab <- matrix(0, 18, 4)
ab[, 1] <- rlnorm(18, 0.2, 0.2)
for (k in 1:3) ab[(1:6) + 6 * (k - 1), k + 1] <- runif(6, 0.6, 1.4)
db <- matrix(rnorm(18))
datb <- simdata(ab, db, N, itemtype = "2PL")
```

[`bfactor()`](https://philchalmers.github.io/mirt/reference/bfactor.md)
takes a vector that assigns each item to a specific factor:

``` r

mod_bf  <- bfactor(datb, rep(1:3, each = 6), verbose = FALSE)
mod_uni <- mirt(datb, 1, verbose = FALSE)
anova(mod_uni, mod_bf)
```

              AIC SABIC    HQ   BIC logLik      X2 df p
    mod_uni 30587 30664 30659 30779 -15258             
    mod_bf  29766 29882 29873 30053 -14829 857.336 18 0

``` r

summary(mod_bf)
```

                G    S1    S2    S3    h2
    Item_1  0.423 0.520             0.449
    Item_2  0.396 0.665             0.599
    Item_3  0.535 0.454             0.493
    Item_4  0.445 0.592             0.549
    Item_5  0.478 0.519             0.498
    Item_6  0.603 0.318             0.465
    Item_7  0.504       0.391       0.406
    Item_8  0.456       0.467       0.425
    Item_9  0.643       0.414       0.585
    Item_10 0.630       0.359       0.526
    Item_11 0.447       0.562       0.516
    Item_12 0.398       0.508       0.417
    Item_13 0.261             0.536 0.355
    Item_14 0.553             0.383 0.453
    Item_15 0.546             0.517 0.565
    Item_16 0.638             0.310 0.503
    Item_17 0.455             0.520 0.478
    Item_18 0.512             0.361 0.393

    SS loadings:  4.59 1.64 1.244 1.199 
    Proportion Var:  0.255 0.091 0.069 0.067 

    Factor correlations: 

       G S1 S2 S3
    G  1         
    S1 0  1      
    S2 0  0  1   
    S3 0  0  0  1

The explained common variance (ECV), the share of the common variance
due to \\G\\, is the general factor’s sum of squared loadings divided by
the total:

``` r

ss <- colSums(summary(mod_bf, verbose = FALSE)$rotF^2)
ss["G"] / sum(ss)
```

         G 
    0.5292 

About half of the common variance is general; the rest is specific to
the clusters.

## 6. What the unidimensional model gets wrong

Fitting one factor to bifactor data treats the cluster variance as if it
were general. The scores of the two models rank people almost
identically, but the unidimensional model claims more precision than the
data contain:

``` r

fs_uni <- fscores(mod_uni, full.scores.SE = TRUE)
fs_bf  <- fscores(mod_bf, full.scores.SE = TRUE, QMC = TRUE)
cor(fs_uni[, "F1"], fs_bf[, "G"])
```

    [1] 0.9846

``` r

c(unidimensional = mean(fs_uni[, "SE_F1"]), bifactor_G = mean(fs_bf[, "SE_G"]))
```

    unidimensional     bifactor_G 
            0.4437         0.5703 

``` r

c(unidimensional = empirical_rxx(fs_uni), bifactor_G = empirical_rxx(fs_bf)["G"])
```

    unidimensional.F1      bifactor_G.G 
               0.8019            0.6735 

The unidimensional reliability is noticeably higher than the reliability
of the general factor, because local dependence within each cluster
makes six items look like more independent pieces of information than
they are. The same overstatement affects test information and anything
built from it, such as standard errors and classification accuracy.

## References

- Gibbons, R. D., & Hedeker, D. R. (1992). Full-information item
  bi-factor analysis. *Psychometrika, 57*(3), 423–436.
- Reckase, M. D. (2009). *Multidimensional item response theory*.
  Springer.
- Reise, S. P. (2012). The rediscovery of bifactor measurement models.
  *Multivariate Behavioral Research, 47*(5), 667–696.
- Cai, L. (2010). High-dimensional exploratory item factor analysis by a
  Metropolis–Hastings Robbins–Monro algorithm. *Psychometrika, 75*(1),
  33–57.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
