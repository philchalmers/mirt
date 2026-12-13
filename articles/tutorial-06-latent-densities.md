# Tutorial 6: Latent distributions that are not normal

Every model so far assumed \\\theta \sim N(0, 1)\\. When the population
is skewed, as with symptom scales in a general population or a test far
too easy for its examinees, that assumption biases the item parameters
and the scores at the ends of the scale.
[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md) can
estimate the shape of the latent distribution along with the items
through the `dentype` argument. This tutorial

1.  simulates data from a strongly skewed latent distribution
2.  fits the normal model, empirical histograms and Davidian curves
3.  chooses among them with information criteria
4.  compares the recovery of the item parameters and of the scores
5.  repeats the comparison over 50 simulated data sets

``` r

library(mirt)
```

    Loading required package: stats4

    Loading required package: lattice

## 1. Simulated data

The true \\\theta\\ is a standardized \\\chi^2_3\\ variable (skewness
about 1.6, with a long right tail). Twenty 2PL items are answered by
3000 people.

``` r

N <- 3000; J <- 20
a <- matrix(rlnorm(J, 0.2, 0.25))
d <- matrix(rnorm(J, 0, 1.2))
theta <- matrix(scale(rchisq(N, df = 3)))
dat <- simdata(a, d, N, itemtype = "2PL", Theta = theta)
hist(theta, breaks = 50, main = "True latent distribution", xlab = expression(theta))
```

![](figures/tutorial-06-latent-densities-unnamed-chunk-2-1.png)

## 2. Three ways to model the latent density

All of them keep the EM algorithm of Bock and Aitkin. After each E-step,
the expected number of people at each quadrature node \\\\\tilde n_q\\\\
is available, and the latent density is updated from it:

- **Normal** (`"Gaussian"`, the default): the density stays \\N(0, 1)\\.
- **Empirical histogram** (`"EH"`; Mislevy, 1984): the weights at the
  nodes are set to \\\tilde n_q / N\\, then rescaled to mean 0 and
  variance 1. This is fully nonparametric, with one free weight per
  node. `"EHW"` adds Woods’ (2007) extrapolation, which smooths the
  sparse tails.
- **Davidian curves** (`"Davidian-k"`; Woods & Lin, 2009): the density
  is \\f(\theta) = \\P_k(\theta)\\^2 \phi(\theta)\\, where \\P_k\\ is a
  polynomial of degree \\k\\ whose coefficients are estimated with the
  constraint \\\int f = 1\\. \\k\\ controls the flexibility; \\k = 0\\
  is the normal density.

``` r

fits <- list(
  normal    = mirt(dat, 1, verbose = FALSE),
  EH        = mirt(dat, 1, dentype = "EH", verbose = FALSE),
  EHW       = mirt(dat, 1, dentype = "EHW", verbose = FALSE),
  Davidian2 = mirt(dat, 1, dentype = "Davidian-2", verbose = FALSE),
  Davidian4 = mirt(dat, 1, dentype = "Davidian-4", verbose = FALSE),
  Davidian6 = mirt(dat, 1, dentype = "Davidian-6", verbose = FALSE))
```

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -32222.309, -32222.304, -32222.299

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -32223.809, -32223.779, -32223.751

The empirical histograms can take hundreds of EM cycles, and may warn
that the log-likelihood is still increasing slightly when the cycle
limit is reached.

## 3. Choosing a density

``` r

crit <- sapply(fits, function(m) c(
  logLik = extract.mirt(m, "logLik"), parameters = extract.mirt(m, "nest"),
  AIC = extract.mirt(m, "AIC"), BIC = extract.mirt(m, "BIC")))
round(crit, 1)
```

               normal     EH    EHW Davidian2 Davidian4 Davidian6
    logLik     -32362 -32222 -32224    -32246    -32240    -32229
    parameters     40    160    158        42        44        46
    AIC         64805  64765  64763     64576     64568     64550
    BIC         65045  65726  65712     64828     64833     64827

Every non-normal density raises the log-likelihood. The empirical
histograms have the highest log-likelihood, but they spend about 120
parameters on it, so BIC ranks them below the normal model. The Davidian
curves capture most of the improvement with 2 to 6 extra parameters, and
both AIC and BIC prefer them. The estimated shapes:

``` r

plot(fits$EHW, type = "empiricalhist", main = "Empirical histogram (EHW)")
plot(fits$Davidian4, type = "Davidian", main = "Davidian curve, k = 4")
```

![](figures/tutorial-06-latent-densities-unnamed-chunk-5-1.png)![](figures/tutorial-06-latent-densities-unnamed-chunk-5-2.png)

Both recover the steep left edge and the long right tail of the true
distribution. The histogram also shows a second bump near \\\theta =
0.3\\ that the true density does not have: with one free weight per
node, it follows sampling noise as well as the shape. The Davidian curve
is smooth by construction.

## 4. Effects on the item parameters

Because the data are simulated, the estimates can be compared with the
true values:

``` r

rmse <- sapply(fits, function(m) {
  cf <- coef(m, simplify = TRUE)$items
  c(slope = sqrt(mean((cf[, "a1"] - a)^2)), intercept = sqrt(mean((cf[, "d"] - d)^2)))
})
round(rmse, 3)
```

              normal    EH   EHW Davidian2 Davidian4 Davidian6
    slope      0.101 0.299 0.064     0.064     0.063     0.066
    intercept  0.099 0.070 0.043     0.045     0.044     0.042

The normal model is biased: forcing a symmetric density onto skewed data
distorts the slopes and intercepts that link \\\theta\\ to the
responses. The Davidian curves and the extrapolated histogram roughly
halve the error. The plain empirical histogram recovers the intercepts
reasonably but its slopes are worse than under the normal model. Its
tail bins are estimated from very few people, so the density in the
tails is noisy, and the slopes, which determine how far apart the
response curves place people, are sensitive to it. This is why the
smoothed variants are usually preferred.

## 5. Effects on the scores

EAP scores use the latent density as a prior. With
`use_dentype_estimate = TRUE`,
[`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
uses the estimated density instead of \\N(0, 1)\\:

``` r

eap <- sapply(fits, function(m) fscores(m, use_dentype_estimate = TRUE)[, 1])
round(sqrt(colMeans((eap - as.vector(theta))^2)), 3)
```

       normal        EH       EHW Davidian2 Davidian4 Davidian6 
        0.458     0.503     0.409     0.421     0.417     0.417 

The Davidian curves and the extrapolated histogram reduce the overall
error a little. The differences are at the ends of the scale, where the
prior matters most:

``` r

top <- theta > 2
c(people = sum(top))
```

    people 
       144 

``` r

round(colMeans(eap[top, ] - as.vector(theta[top])), 3)
```

       normal        EH       EHW Davidian2 Davidian4 Davidian6 
       -0.746     0.486    -0.337    -0.456    -0.425    -0.389 

For the 144 people more than two standard deviations above the mean, the
normal model’s scores are much too low: its prior puts little mass where
these people are, so their scores are shrunk heavily toward the mean.
The Davidian and extrapolated-histogram priors keep a long right tail
and shrink less. Because the plain histogram’s slopes are inflated, its
scores overshoot in the same region.

## 6. Is this one data set typical?

A single simulated data set can mislead. Repeating the simulation 50
times, with the same item parameters and new people each time, shows
whether the differences are systematic:

``` r

reps <- 50
one_rep <- function(r) {
  th <- matrix(scale(rchisq(N, df = 3)))
  y <- simdata(a, d, N, itemtype = "2PL", Theta = th)
  fit_n <- mirt(y, 1, verbose = FALSE)
  fit_d <- mirt(y, 1, dentype = "Davidian-4", verbose = FALSE)
  sapply(list(normal = fit_n, Davidian4 = fit_d), function(m) {
    cf <- coef(m, simplify = TRUE)$items
    eap <- fscores(m, use_dentype_estimate = TRUE)[, 1]
    c(slope_rmse = sqrt(mean((cf[, "a1"] - a)^2)),
      intercept_rmse = sqrt(mean((cf[, "d"] - d)^2)),
      top_score_bias = mean(eap[th > 2] - th[th > 2]))
  })
}
sims <- simplify2array(lapply(seq_len(reps), one_rep))
```

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -32101.363, -32101.361, -32101.358

``` r

round(apply(sims, 1:2, mean), 3)
```

                   normal Davidian4
    slope_rmse      0.111     0.071
    intercept_rmse  0.117     0.056
    top_score_bias -0.784    -0.452

``` r

round(apply(sims, 1:2, sd) / sqrt(reps), 3)  # Monte Carlo standard errors
```

                   normal Davidian4
    slope_rmse      0.002     0.002
    intercept_rmse  0.002     0.002
    top_score_bias  0.006     0.009

The first table averages over the replications, the second gives the
Monte Carlo standard errors of those averages. The root mean squared
error of the item parameters is much smaller under the Davidian model:
the intercepts’ error falls from 0.117 to 0.056, and the slopes’ from
0.111 to 0.071. The scores of people more than two standard deviations
above the mean are too low under both models, but the bias is -0.78 with
the normal prior and -0.45 with the Davidian one. These are the same
conclusions as from the single data set, now with a measure of their
precision.

## 7. Summary

When the latent distribution is suspected to be skewed, comparing a
Davidian model with the normal model costs little and protects both the
item parameters and the scores at the ends of the scale. [Tutorial
9](https://philchalmers.github.io/mirt/articles/tutorial-09-latent-class-mixtures.md)
takes the next step, mixtures of latent classes, with
`multipleGroup(..., dentype = "mixture-k")`.

## References

- Mislevy, R. J. (1984). Estimating latent distributions.
  *Psychometrika, 49*(3), 359–381.
- Woods, C. M. (2007). Empirical histograms in item response theory with
  ordinal data. *Educational and Psychological Measurement, 67*(1),
  73–87.
- Woods, C. M., & Lin, N. (2009). Item response theory with estimation
  of the latent density using Davidian curves. *Applied Psychological
  Measurement, 33*(2), 102–117.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
