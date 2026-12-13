# Tutorial 8: Inference and simulation

A parameter estimate needs a statement of its uncertainty, and a
hypothesis needs a test. This tutorial

1.  compares the ways `mirt` computes the information matrix and the
    standard errors
2.  tests linear hypotheses with Wald tests and compares them with
    likelihood-ratio tests
3.  computes profile-likelihood and bootstrap confidence intervals
4.  runs a Monte Carlo study of bias and coverage across sample sizes
5.  compares model-based and sandwich standard errors when the model is
    misspecified

``` r

library(mirt)
```

    Loading required package: stats4

    Loading required package: lattice

``` r

dat <- expand.table(LSAT7)
```

## 1. Standard errors

The asymptotic covariance matrix of the estimates is the inverse of the
information matrix. With the EM algorithm, the observed information of
the *marginal* likelihood is not a by-product of estimation, so it must
be computed afterwards. `SE.type` selects the method:

- `"Oakes"` (default): Oakes’ (1999) identity, which obtains the
  observed information from the complete-data quantities of the last EM
  cycle by differentiating them numerically.
- `"Louis"`: Louis’ (1982) formula, complete-data information minus the
  information lost to the missing \\\theta\\.
- `"Richardson"`: numerical second derivatives of the marginal
  log-likelihood with Richardson extrapolation.
- `"SEM"`: the supplemented EM algorithm of Meng and Rubin (1991), which
  estimates the rate of convergence of EM.
- `"crossprod"`: the sum of the outer products of the person-level score
  vectors \\\sum_i \mathbf s_i \mathbf s_i^\top\\, an estimate of the
  expected information.
- `"sandwich"`: \\\mathbf H^{-1} \left(\sum_i \mathbf s_i \mathbf
  s_i^\top\right) \mathbf H^{-1}\\, which stays consistent when the
  model is misspecified.

``` r

types <- c("Oakes", "Louis", "Richardson", "SEM", "crossprod", "sandwich")
se <- sapply(types, function(t) {
  m <- mirt(dat, 1, SE = TRUE, SE.type = t, verbose = FALSE)
  sqrt(diag(vcov(m)))
})
round(se, 4)
```

           Oakes  Louis Richardson    SEM crossprod sandwich
    a1.1  0.1772 0.1772     0.1772 0.1779    0.1764   0.1901
    d.2   0.1315 0.1315     0.1315 0.1309    0.1305   0.1346
    a1.5  0.1688 0.1688     0.1688 0.1663    0.1694   0.1774
    d.6   0.0913 0.0913     0.0913 0.0912    0.0914   0.0917
    a1.9  0.3204 0.3204     0.3204 0.3172    0.3210   0.3288
    d.10  0.2044 0.2044     0.2044 0.2090    0.2042   0.2088
    a1.13 0.1341 0.1341     0.1341 0.1351    0.1353   0.1385
    d.14  0.0749 0.0749     0.0749 0.0748    0.0748   0.0752
    a1.17 0.1512 0.1512     0.1512 0.1522    0.1534   0.1566
    d.18  0.1144 0.1144     0.1144 0.1145    0.1146   0.1149

The three observed-information methods (Oakes, Louis, Richardson) agree
to four decimals, and SEM and the cross-product are within a few
percent. The sandwich estimates are slightly larger, which hints at a
little misfit; the model’s \\M_2\\ ([Tutorial
0](https://philchalmers.github.io/mirt/articles/tutorial-00-quickstart.md))
agrees that the fit is close but not exact.

## 2. Wald and likelihood-ratio tests

A linear hypothesis \\\mathbf L\boldsymbol\beta = \mathbf c\\ is tested
with the Wald statistic

\\ W = (\mathbf L\hat{\boldsymbol\beta} - \mathbf c)^\top \left(\mathbf
L\\ \widehat{\operatorname{Var}}(\hat{\boldsymbol\beta})\\ \mathbf
L^\top\right)^{-1} (\mathbf L\hat{\boldsymbol\beta} - \mathbf c) \sim
\chi^2\_{\operatorname{rank}(\mathbf L)} . \\

`wald(mod)` lists the estimated parameters in the order used by
\\\mathbf L\\:

``` r

mod <- mirt(dat, 1, SE = TRUE, verbose = FALSE)
wald(mod)
```

     a1.1   d.2  a1.5   d.6  a1.9  d.10 a1.13  d.14 a1.17  d.18 
    0.988 1.856 1.081 0.808 1.706 1.804 0.765 0.486 0.736 1.855 

Do items 1 and 3 have the same slope? Their slopes are the first and
fifth estimated parameters (`a1.1` and `a1.9`; the number after the dot
is the internal parameter number, which also counts the fixed `g` and
`u` of each item):

``` r

L <- matrix(0, 1, 10)
L[1, c(1, 5)] <- c(1, -1)
wald(mod, L)
```

         W df    p
    1 3.07  1 0.08

The same hypothesis as a likelihood-ratio test, by fitting the
constrained model:

``` r

spec <- mirt.model("
  F = 1-5
  CONSTRAIN = (1, 3, a1)")
mod_eq <- mirt(dat, spec, verbose = FALSE)
anova(mod_eq, mod)
```

            AIC SABIC   HQ  BIC logLik    X2 df     p
    mod_eq 5339  5355 5356 5383  -2661               
    mod    5338  5355 5356 5387  -2659 3.662  1 0.056

The two tests are asymptotically equivalent, and here they lead to the
same conclusion. The likelihood-ratio test is invariant to how the
parameters are written (for example \\a\\ or \\\log a\\) and is usually
more accurate in small samples; the Wald test needs only one fit, which
matters when many hypotheses are tested.

## 3. Confidence intervals

The Wald interval \\\hat\beta \pm 1.96\\\mathrm{SE}\\ is symmetric by
construction. Slopes have skewed sampling distributions, especially when
they are large or the sample is small. The profile-likelihood interval
instead contains all values \\\beta_0\\ for which the likelihood-ratio
test of \\\beta = \beta_0\\, with all other parameters re-estimated, is
not rejected:

``` r

PLCI.mirt(mod, parnum = c(1, 9))
```

        Item class parnam parnum  value lower_2.5 upper_97.5 lower_conv upper_conv
    1 Item.1  dich     a1      1 0.9879    0.6705      1.382       TRUE       TRUE
    2 Item.3  dich     a1      9 1.7058    1.1966      2.606       TRUE       TRUE

``` r

cf <- coef(mod, printSE = TRUE, as.data.frame = TRUE)
wald_ci <- cbind(lower = cf[, 1] - 1.96 * cf[, 2], upper = cf[, 1] + 1.96 * cf[, 2])
round(wald_ci[c("Item.1.a1", "Item.3.a1"), ], 3)
```

              lower upper
    Item.1.a1 0.641 1.335
    Item.3.a1 1.078 2.334

The profile intervals are shifted to the right relative to the Wald
intervals, reflecting the right skew of the slope estimates. The
nonparametric bootstrap resamples people with replacement, refits the
model, and uses the spread of the refitted estimates:

``` r

boots <- boot.mirt(mod, R = 1000)
boots
```


    ORDINARY NONPARAMETRIC BOOTSTRAP


    Call:
    boot.mirt(x = mod, R = 1000)


    Bootstrap Statistics :
         original     bias    std. error
    t1*    0.9879  0.0138938     0.21051
    t2*    1.8561  0.0133155     0.14320
    t3*    1.0809  0.0134848     0.18277
    t4*    0.8080  0.0094854     0.09395
    t5*    1.7058  0.0498865     0.38354
    t6*    1.8042  0.0439507     0.24256
    t7*    0.7652 -0.0002237     0.14187
    t8*    0.4860 -0.0011494     0.07472
    t9*    0.7358  0.0013130     0.15768
    t10*   1.8545  0.0108575     0.11667

``` r

boot::boot.ci(boots, index = 5, type = c("norm", "perc"))
```

    BOOTSTRAP CONFIDENCE INTERVAL CALCULATIONS
    Based on 1000 bootstrap replicates

    CALL : 
    boot::boot.ci(boot.out = boots, type = c("norm", "perc"), index = 5)

    Intervals : 
    Level      Normal             Percentile     
    95%   ( 0.904,  2.408 )   ( 1.178,  2.663 )  
    Calculations and Intervals on Original Scale

The bootstrap standard errors (column `std. error`, in the order of
`wald(mod)`) are close to the analytic ones for most parameters. For the
slope of item 3 (`t5`), the largest, the bootstrap standard error is
larger and the bootstrap bias is positive, the same right skew the
profile interval showed.
[`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html) turns the
1000 replicates into intervals; the percentile interval for item 3’s
slope is asymmetric, like the profile interval, while the
normal-approximation interval is symmetric by construction.

## 4. A Monte Carlo check

Asymptotic standard errors are only approximations at a finite sample
size. Whether they are accurate enough for a planned study can be
checked by simulation: generate many data sets from known parameters
with
[`simdata()`](https://philchalmers.github.io/mirt/reference/simdata.md),
fit the model to each, and see how often the 95% interval contains the
true value. The SimDesign package (which `mirt` uses internally)
organizes such studies into a design, a generator, an analysis, and a
summary:

``` r

library(SimDesign)
a <- matrix(c(0.8, 1.0, 1.2, 1.5, 2.0, 0.8, 1.0, 1.2, 1.5, 2.0))
d <- matrix(c(-1.5, -0.5, 0, 0.5, 1.5, 1.5, 0.5, 0, -0.5, -1.5))
Design <- createDesign(N = c(250, 500, 1000, 2000))

Generate <- function(condition, fixed_objects) {
  simdata(a, d, condition$N, itemtype = "2PL")
}

Analyse <- function(condition, dat, fixed_objects) {
  mod <- mirt(dat, 1, SE = TRUE, verbose = FALSE)
  if (!extract.mirt(mod, "converged") || !extract.mirt(mod, "secondordertest"))
    stop("model did not converge")
  cf <- coef(mod, printSE = TRUE, as.data.frame = TRUE)
  slopes <- grepl("a1$", rownames(cf))
  c(est = cf[slopes, 1], se = cf[slopes, 2])
}

Summarise <- function(condition, results, fixed_objects) {
  results <- as.matrix(results)
  est <- results[, 1:10]
  se  <- results[, 11:20]
  truth <- matrix(a, nrow(est), 10, byrow = TRUE)
  covered <- abs(est - truth) <= 1.96 * se
  c(bias = mean(colMeans(est) - a),
    se_ratio = mean(colMeans(se) / apply(est, 2, sd)),
    coverage = mean(covered))
}

res <- runSimulation(Design, replications = 500, generate = Generate,
                     analyse = Analyse, summarise = Summarise, verbose = FALSE)
res[, intersect(c("N", "bias", "se_ratio", "coverage", "ERRORS"), names(res))]
```

    # A tibble: 4 x 4
          N      bias se_ratio coverage
      <dbl>     <dbl>    <dbl>    <dbl>
    1   250 0.043401   0.95856   0.954 
    2   500 0.015371   0.99116   0.954 
    3  1000 0.0087434  0.99150   0.9526
    4  2000 0.0062673  0.99526   0.953 

`bias` is the mean bias of the 10 slopes, `se_ratio` the ratio of the
average estimated standard error to the empirical standard deviation of
the estimates (1 is ideal), and `coverage` the proportion of 95% Wald
intervals that contain the true slope. Replications that fail to
converge are discarded and redrawn; when there are any, an `ERRORS`
column counts them. With 250 people the slopes are biased upward by
about 0.04 and the standard errors are about 4% too small, but the Wald
intervals still cover at close to the nominal 95%. Both the bias and the
standard-error ratio improve steadily with \\N\\. For this ten-item
test, then, 250 people already give trustworthy intervals for the
slopes; a test with more extreme items or a 3PL would need its own
check. The same template, with a different generator or analysis,
answers questions about other models, sample sizes and estimators before
data are collected.

## 5. Standard errors when the model is wrong

The observed-information standard errors assume the model is correct.
When it is not, the estimates converge to the parameters of the closest
model in the Kullback–Leibler sense, and only the sandwich estimator
remains consistent for their sampling variability. A second simulation
shows the difference: data are generated from a 3PL with lower
asymptotes of 0.2, and a 2PL is fitted with Oakes and sandwich standard
errors. Since the 2PL’s “true” slopes are unknown under
misspecification, the criterion is the ratio of the average standard
error to the empirical standard deviation of the estimates across
replications:

``` r

Design2 <- createDesign(generating = c("2PL", "3PL"), SE.type = c("Oakes", "sandwich"))

Generate2 <- function(condition, fixed_objects) {
  g <- if (condition$generating == "3PL") 0.2 else 0
  simdata(a, d, 1000, itemtype = "3PL", guess = g)
}

Analyse2 <- function(condition, dat, fixed_objects) {
  mod <- mirt(dat, 1, SE = TRUE, SE.type = condition$SE.type, verbose = FALSE)
  if (!extract.mirt(mod, "converged")) stop("model did not converge")
  cf <- coef(mod, printSE = TRUE, as.data.frame = TRUE)
  slopes <- grepl("a1$", rownames(cf))
  c(est = cf[slopes, 1], se = cf[slopes, 2])
}

Summarise2 <- function(condition, results, fixed_objects) {
  results <- as.matrix(results)
  c(se_ratio = mean(colMeans(results[, 11:20]) / apply(results[, 1:10], 2, sd)))
}

res2 <- runSimulation(Design2, replications = 300, generate = Generate2,
                      analyse = Analyse2, summarise = Summarise2, verbose = FALSE)
res2[, c("generating", "SE.type", "se_ratio")]
```

    # A tibble: 4 x 3
      generating SE.type  se_ratio
      <chr>      <chr>       <dbl>
    1 2PL        Oakes     0.99868
    2 3PL        Oakes     0.98572
    3 2PL        sandwich  1.0119 
    4 3PL        sandwich  0.99790

All four ratios are within Monte Carlo error of 1: with 300 replications
a ratio is only estimated to within about \\\pm 0.04\\. For this mild
misspecification, a lower asymptote of 0.2 that the 2PL ignores, the
model-based standard errors are as good as the sandwich ones. The
sandwich estimator earns its keep when the misfit is severe, or when the
data are clustered or weighted, where the model’s information matrix no
longer describes the sampling variability. That the difference is small
here is itself a useful result, and the same template can test any other
misspecification of interest.

## References

- Chalmers, R. P. (2018). Numerical approximation of the observed
  information matrix with Oakes’ identity. *British Journal of
  Mathematical and Statistical Psychology, 71*(3), 415–436.
- Chalmers, R. P., & Adkins, M. C. (2020). Writing effective and
  reliable Monte Carlo simulations with the SimDesign package. *The
  Quantitative Methods for Psychology, 16*(4), 248–280.
- Louis, T. A. (1982). Finding the observed information matrix when
  using the EM algorithm. *Journal of the Royal Statistical Society:
  Series B, 44*(2), 226–233.
- Meng, X.-L., & Rubin, D. B. (1991). Using EM to obtain asymptotic
  variance-covariance matrices: The SEM algorithm. *Journal of the
  American Statistical Association, 86*(416), 899–909.
- White, H. (1982). Maximum likelihood estimation of misspecified
  models. *Econometrica, 50*(1), 1–25.
- Oakes, D. (1999). Direct calculation of the information matrix via the
  EM algorithm. *Journal of the Royal Statistical Society: Series B,
  61*(2), 479–482.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
