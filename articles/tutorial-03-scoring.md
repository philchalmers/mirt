# Tutorial 3: Scoring and reporting

Once a model is chosen,
[`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
turns each response pattern into an estimate of \\\theta\\. The
estimators differ in how they treat the prior, in their bias and in how
they handle extreme patterns. This tutorial

1.  compares the EAP, MAP, ML and WLE estimators, with missing answers
2.  explains why the EAP estimates are shrunk and how their variance
    relates to reliability
3.  builds a summed-score conversion table with EAPsum
4.  draws plausible values for secondary analyses
5.  scores new response patterns and screens for person misfit
6.  simulates the bias and accuracy of each estimator across the scale

``` r

library(mirt)
```

## 1. Data and model

We use the 32 items of `SAT12` scored with the key (see [Tutorial
1](https://philchalmers.github.io/mirt/articles/tutorial-01-dichotomous.md)),
and delete 10% of the responses completely at random so that the
estimators must handle missing answers. Missing responses are simply
left out of each person’s likelihood.

``` r

key <- c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5)
full <- key2binary(SAT12, key)
dat <- full
dat[sample(length(dat), 0.1 * length(dat))] <- NA
mod <- mirt(dat, 1, verbose = FALSE)
```

## 2. Four estimators

Let \\L_i(\theta) = \prod\_{j \in \text{obs}(i)}
P_j(\theta)^{y\_{ij}}\\1 - P_j(\theta)\\^{1-y\_{ij}}\\ be the likelihood
of person \\i\\’s observed responses.

| `method` | Estimate | Standard error |
|----|----|----|
| `"ML"` | \\\arg\max\_\theta L_i(\theta)\\ | \\1/\sqrt{I(\hat\theta)}\\ |
| `"WLE"` | root of \\\partial \log L_i / \partial\theta + J(\theta) / \\2I(\theta)\\ = 0\\ (Warm, 1989) | \\1/\sqrt{I(\hat\theta)}\\ (approx.) |
| `"MAP"` | \\\arg\max\_\theta L_i(\theta)\phi(\theta)\\ | \\1/\sqrt{-\partial^2 \log\\L_i\phi\\/\partial\theta^2}\\ |
| `"EAP"` (default) | \\\int \theta\\ L_i(\theta)\phi(\theta)\\d\theta \\/\\ \int L_i(\theta)\phi(\theta)\\d\theta\\ | posterior SD |

Here \\I(\theta)\\ is the test information and \\J(\theta) = \sum_j
P'\_j P''\_j / \\P_j(1-P_j)\\\\; Warm’s correction removes the
\\O(1/n)\\ bias of the ML estimate. EAP and MAP use the latent density
of the model, here \\N(0, 1)\\, as a prior.

``` r

methods <- c("EAP", "MAP", "ML", "WLE")
est <- lapply(methods, function(m) fscores(mod, method = m, full.scores.SE = TRUE))
```

    Warning: The following factor score estimates failed to converge successfully:
        168

``` r

theta <- sapply(est, function(x) x[, 1])
se    <- sapply(est, function(x) x[, 2])
colnames(theta) <- colnames(se) <- methods
head(round(cbind(theta, se), 3))
```

            EAP    MAP     ML    WLE   EAP   MAP    ML   WLE
    [1,]  2.520  2.442    Inf  6.163 0.630 0.627    NA 3.012
    [2,] -0.116 -0.132 -0.155 -0.175 0.391 0.389 0.421 0.420
    [3,]  0.204  0.184  0.221  0.195 0.408 0.404 0.444 0.438
    [4,] -0.530 -0.541 -0.628 -0.643 0.374 0.372 0.398 0.396
    [5,]  0.807  0.773  1.001  0.936 0.473 0.469 0.557 0.547
    [6,]  0.377  0.356  0.440  0.407 0.441 0.436 0.490 0.479

The first student answered every observed item correctly. Their
likelihood increases without bound, so the ML estimate is \\+\infty\\,
and WLE gives a large but finite value. EAP and MAP are pulled back
toward the mean by the prior. With `max_theta` (default 20) and
`theta_lim` these limits can be changed, but a perfect score never
carries an ML estimate.

``` r

colSums(!is.finite(theta))
```

    EAP MAP  ML WLE 
      0   0   3   0 

``` r

finite <- apply(is.finite(theta), 1, all)
round(cor(theta[finite, ]), 3)
```

          EAP   MAP    ML   WLE
    EAP 1.000 1.000 0.973 0.990
    MAP 1.000 1.000 0.972 0.990
    ML  0.973 0.972 1.000 0.995
    WLE 0.990 0.990 0.995 1.000

On the 597 students with finite ML estimates, the four estimators
correlate above 0.97; EAP and MAP are almost identical. They differ
mostly in spread:

``` r

round(apply(theta[finite, ], 2, sd), 3)
```

      EAP   MAP    ML   WLE 
    0.891 0.875 1.222 1.127 

``` r

round(colMeans(se[finite, ]), 3)
```

      EAP   MAP    ML   WLE 
    0.418 0.414 0.491 0.472 

ML and WLE spread out further and have larger standard errors, because
they do not borrow strength from the prior. EAP and MAP are biased
toward 0 at the ends of the scale, but have smaller mean squared error
across the population.

## 3. Shrinkage and reliability

For EAP estimates, the law of total variance gives

\\ \operatorname{Var}(\theta) = \operatorname{Var}\\E(\theta \mid
\mathbf y)\\ + E\\\operatorname{Var}(\theta \mid \mathbf y)\\, \\

so the variance of the EAP estimates plus the mean squared posterior SD
should be close to the latent variance, 1:

``` r

var(theta[, "EAP"]) + mean(se[, "EAP"]^2)
```

    [1] 1.001

The first term is the variance the scores capture and the second the
part they miss, so the ratio is a reliability coefficient.
[`empirical_rxx()`](https://philchalmers.github.io/mirt/reference/empirical_rxx.md)
computes it from the estimates and
[`marginal_rxx()`](https://philchalmers.github.io/mirt/reference/marginal_rxx.md)
from the test information:

``` r

empirical_rxx(est[[1]])
```

       F1 
    0.822 

``` r

marginal_rxx(mod)
```

    [1] 0.8364

## 4. Summed-score conversion tables

Reporting often needs one score for each summed score rather than for
each response pattern. The EAP for summed score \\s\\ uses the
Lord–Wingersky recursion to get \\P(S = s \mid \theta)\\ and then
averages over the posterior: \\\hat\theta_s = \int \theta\\ P(S = s \mid
\theta)\phi(\theta)\\ d\theta / P(S = s)\\.

A summed score is only meaningful when everyone answered the same items,
so the table is built from a fit to the complete data:

``` r

mod_full <- mirt(full, 1, verbose = FALSE)
tab <- fscores(mod_full, method = "EAPsum", full.scores = FALSE)
tab[c(1, 6, 11, 16, 21, 26, 31), ]
```

       Sum.Scores     F1 SE_F1 observed expected std.res
    0           0 -3.372 0.524        0    0.013   0.112
    5           5 -2.273 0.436        2    2.569   0.355
    10         10 -1.377 0.393       14   14.112   0.030
    15         15 -0.562 0.400       45   33.780   1.931
    20         20  0.264 0.432       44   43.579   0.064
    25         25  1.195 0.496       18   24.421   1.299
    30         30  2.286 0.598        3    1.455   1.281

The table also compares the observed and model-implied frequencies of
each summed score, which is a check of the model’s fit to the score
distribution. A linear transformation of `F1` turns the table into a
reporting scale, for example \\500 + 100\hat\theta_s\\.

## 5. Plausible values

Point estimates of \\\theta\\ are a poor input to secondary analyses:
EAP estimates are shrunk, ML estimates are noisy, and in both cases
means, variances and regression slopes computed from them are biased.
Plausible values are draws from each person’s posterior; their variance
matches the latent variance on average, and an analysis repeated over
several draws and combined with Rubin’s rules carries the measurement
error correctly.

``` r

pv <- fscores(mod, plausible.draws = 5)
round(sapply(pv, function(x) c(mean = mean(x), var = var(x))), 3)
```

           [,1]  [,2]  [,3]   [,4]   [,5]
    mean -0.002 0.016 0.013 -0.003 -0.001
    var   0.974 0.966 0.979  0.986  1.037

Each set of draws has variance near 1, unlike the EAP estimates
(variance 0.823). With `plausible.type = "MH"` the draws are made by
Metropolis–Hastings rather than from a normal approximation of the
posterior.

## 6. Scoring new data and person fit

[`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
scores response patterns that were not in the calibration sample through
`response.pattern`, using the item parameters of the fitted model:

``` r

new <- rbind(rep(c(1, 0), 16), c(rep(1, 16), rep(NA, 16)))
fscores(mod, response.pattern = new)
```

             F1 SE_F1
    [1,] -0.583 0.367
    [2,]  2.210 0.664

[`personfit()`](https://philchalmers.github.io/mirt/reference/personfit.md)
computes, among others, the standardized log-likelihood \\Z_h\\
(Drasgow, Levine & Williams, 1985): \\Z_h = \\\ell_0 - E(\ell_0)\\ /
\sqrt{\operatorname{Var}(\ell_0)}\\, where \\\ell_0\\ is the
log-likelihood of the response pattern at \\\hat\theta\\. Large negative
values flag patterns that are unlikely under the model, such as able
students who miss easy items.

``` r

pf <- personfit(mod)
summary(pf$Zh)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
     -3.778  -0.376   0.416   0.222   0.945   2.211 

``` r

mean(pf$Zh < -2)
```

    [1] 0.03333

About 3.3% of the students fall below \\-2\\, somewhat above the 2.3%
expected from a standard normal reference. These patterns are worth
looking at before the scores are reported, but \\Z_h\\ is approximate
with estimated \\\theta\\, so it is a screening tool rather than a test.

## 7. How the estimators behave across the scale

Section 2 compared the estimators on real data, where the true
\\\theta\\ is unknown. A simulation shows their bias and accuracy at
known values. Using the item parameters of the complete-data fit as the
truth, we generate 1000 response patterns at each of \\\theta = -3, -2,
\dots, 3\\ and score every pattern with all four methods:

``` r

grid <- -3:3
theta_true <- rep(grid, each = 1000)
pars <- coef(mod_full, simplify = TRUE)$items
sim <- simdata(pars[, "a1", drop = FALSE], pars[, "d"], length(theta_true),
               itemtype = "2PL", Theta = matrix(theta_true))
sim_est <- sapply(methods, function(m)
  fscores(mod_full, method = m, response.pattern = sim)[, "F1"])
```

    Warning: The following factor score estimates failed to converge successfully:
        1351

``` r

finite <- is.finite(sim_est[, "ML"])
by_theta <- function(f) t(sapply(grid, function(g) {
  w <- theta_true == g & finite
  f(sim_est[w, , drop = FALSE] - g)
}))
bias <- by_theta(colMeans)
rmse <- by_theta(function(e) sqrt(colMeans(e^2)))
dimnames(bias) <- dimnames(rmse) <- list(theta = grid, methods)
round(bias, 3)
```

         
    theta    EAP    MAP     ML    WLE
       -3  0.535  0.572 -0.101  0.028
       -2  0.246  0.264 -0.036  0.000
       -1  0.130  0.124 -0.002 -0.007
       0   0.015 -0.002  0.005 -0.019
       1  -0.125 -0.157  0.077  0.014
       2  -0.437 -0.486  0.198  0.031
       3  -0.984 -1.044  0.483 -0.009

``` r

round(rmse, 3)
```

         
    theta   EAP   MAP    ML   WLE
       -3 0.626 0.653 0.674 0.527
       -2 0.409 0.413 0.423 0.403
       -1 0.377 0.368 0.396 0.383
       0  0.361 0.357 0.424 0.417
       1  0.402 0.405 0.545 0.504
       2  0.571 0.605 0.884 0.676
       3  1.036 1.091 1.697 0.897

``` r

c(infinite_ML = sum(!finite))
```

    infinite_ML 
             13 

``` r

matplot(grid, bias, type = "b", pch = 1:4, lty = 1, col = 1:4,
        xlab = expression(theta), ylab = "Bias")
abline(h = 0, lty = 3)
legend("topright", legend = methods, pch = 1:4, col = 1:4, lty = 1, bty = "n")
```

![](figures/tutorial-03-scoring-unnamed-chunk-13-1.png)

The pattern is the classic one. EAP and MAP are pulled toward the prior
mean, so they overestimate low abilities and underestimate high ones, by
about a standard deviation at \\\theta = 3\\, where this easy test has
little information. ML is biased outward, and diverges for perfect and
zero scores (excluded above). Warm’s WLE removes almost all of the bias.
In mean squared error the order reverses near the centre, where EAP and
MAP are the most accurate, because the small bias buys a large reduction
in variance.

The choice therefore depends on the use. For estimating a population’s
distribution, or for reporting individual scores where most people are
near the centre, EAP is a good default; for comparing individuals at the
extremes, or for growth measures where shrinkage toward a common mean
would hide change, WLE is preferable; and for secondary analyses,
plausible values (section 5) are better than any point estimate.

## References

- Drasgow, F., Levine, M. V., & Williams, E. A. (1985). Appropriateness
  measurement with polychotomous item response models and standardized
  indices. *British Journal of Mathematical and Statistical Psychology,
  38*(1), 67–86.
- Mislevy, R. J. (1991). Randomization-based inference about latent
  variables from complex samples. *Psychometrika, 56*(2), 177–196.
- Thissen, D., Pommerich, M., Billeaud, K., & Williams, V. S. L. (1995).
  Item response theory for scores on tests including polytomous items
  with ordered responses. *Applied Psychological Measurement, 19*(1),
  39–49.
- Warm, T. A. (1989). Weighted likelihood estimation of ability in item
  response theory. *Psychometrika, 54*(3), 427–450.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
