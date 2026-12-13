# Tutorial 9: Latent class and mixture models

The models so far place people on a continuum. Sometimes the population
is better described as a set of discrete groups: mastery and
non-mastery, or subpopulations who solve the items with different
strategies. This tutorial

1.  fits latent class models with
    [`mdirt()`](https://philchalmers.github.io/mirt/reference/mdirt.md)
    and chooses the number of classes
2.  classifies people by their posterior class probabilities
3.  combines classes with a continuous trait in a mixture IRT model with
    [`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
4.  shows why several random starts are needed

``` r

library(mirt)
```

## 1. Latent class analysis

In a latent class model each person belongs to one of \\C\\ classes with
probabilities \\\pi_1, \dots, \pi_C\\, and within a class the item
responses are independent:

\\ P(\mathbf y_i) = \sum\_{c=1}^{C} \pi_c \prod\_{j} p\_{jc}^{\\y\_{ij}}
(1 - p\_{jc})^{1 - y\_{ij}} . \\

It is an IRT model whose latent variable takes \\C\\ values instead of a
continuum, and
[`mdirt()`](https://philchalmers.github.io/mirt/reference/mdirt.md) fits
it with the same EM machinery: the quadrature nodes are replaced by the
classes.

We simulate six right/wrong items for 1000 people in two classes,
“masters” (40%) who answer most items correctly and “non-masters” (60%)
who do not; item 4 is relatively easy for both.

``` r

N <- 1000
true_class <- sample(c("master", "non-master"), N, replace = TRUE, prob = c(0.4, 0.6))
p <- rbind(master       = c(0.90, 0.85, 0.80, 0.90, 0.75, 0.80),
           `non-master` = c(0.20, 0.30, 0.25, 0.60, 0.50, 0.15))
dat <- t(sapply(true_class, function(k) as.integer(runif(6) < p[k, ])))
colnames(dat) <- paste0("Item_", 1:6)
rownames(dat) <- NULL
```

Latent class models have local maxima, so `nruns` restarts the
estimation from several random starting values and keeps the best
solution:

``` r

lca <- lapply(1:3, function(C) mdirt(dat, C, nruns = 5, verbose = FALSE))
sapply(lca, function(m) c(classes = extract.mirt(m, "nfact"),
                          logLik = extract.mirt(m, "logLik"),
                          AIC = extract.mirt(m, "AIC"), BIC = extract.mirt(m, "BIC")))
```

             [,1]  [,2]  [,3]
    classes     1     2     3
    logLik  -3995 -3603 -3596
    AIC      8003  7232  7233
    BIC      8032  7296  7331

The likelihood-ratio test between \\C\\ and \\C + 1\\ classes does not
have its usual \\\chi^2\\ distribution, because the smaller model lies
on the boundary of the larger one (a class probability of 0).
Information criteria are used instead. BIC picks two classes clearly;
AIC also picks two, but only by a hair over three. When the two
disagree, BIC is usually the safer guide for latent class models (Nylund
et al., 2007).

[`summary()`](https://rdrr.io/r/base/summary.html) gives each class’s
probability and the response probabilities within each class:

``` r

summary(lca[[2]])
```

    $Item_1
           category_1 category_2
    P[1 0]      0.755      0.245
    P[0 1]      0.110      0.890

    $Item_2
           category_1 category_2
    P[1 0]      0.685      0.315
    P[0 1]      0.129      0.871

    $Item_3
           category_1 category_2
    P[1 0]      0.770      0.230
    P[0 1]      0.171      0.829

    $Item_4
           category_1 category_2
    P[1 0]      0.362      0.638
    P[0 1]      0.089      0.911

    $Item_5
           category_1 category_2
    P[1 0]      0.527      0.473
    P[0 1]      0.219      0.781

    $Item_6
           category_1 category_2
    P[1 0]      0.847      0.153
    P[0 1]      0.182      0.818

    $Class.Probability
              F1 F2  prob
    Profile_1  1  0 0.604
    Profile_2  0  1 0.396

The class labels are arbitrary. One class has high success probabilities
on every item and the other low ones, except item 4, as in the
simulation, and the class proportions are close to 40% and 60%.

## 2. Classification

[`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
returns each person’s posterior class probabilities, \\P(c \mid \mathbf
y_i) \propto \pi_c \prod_j p\_{jc}^{y\_{ij}}(1 - p\_{jc})^{1-y\_{ij}}\\.
Assigning each person to the most probable class:

``` r

post <- fscores(lca[[2]])
head(round(post, 3))
```

      Class_1 Class_2
    1   0.992   0.008
    2   0.887   0.113
    3   0.003   0.997
    4   0.549   0.451
    5   0.051   0.949
    6   0.019   0.981

``` r

assigned <- apply(post, 1, which.max)
table(true_class, assigned)
```

                assigned
    true_class     1   2
      master      52 354
      non-master 571  23

The proportion of people assigned correctly can be estimated without
knowing the truth: the average of the largest posterior probability is
the model’s own estimate of classification accuracy.

``` r

mean(apply(post, 1, max))
```

    [1] 0.9336

Here the estimate (0.934) is close to the actual proportion classified
correctly in the table above.

## 3. Mixture IRT models

A mixture IRT model has both: a discrete class, and within each class a
continuous trait with its own item parameters. A classic example is a
test that can be solved with two strategies, each of which makes a
different subset of items easy. In `mirt` it is a multiple-group model
in which the group memberships are unknown:
[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
with `dentype = "mixture-C"` and no `group` argument.

We simulate 12 Rasch items and 3000 people. In the first class (65%) the
items get steadily harder; in the second class items 1–6 are 1.2 logits
harder and items 7–12 are 1.2 logits easier than in the first.

``` r

N <- 3000; J <- 12
d1 <- seq(-1.5, 1.5, length.out = J)
d2 <- d1 + rep(c(-1.2, 1.2), each = 6)
mix_class <- sample(1:2, N, replace = TRUE, prob = c(0.65, 0.35))
theta <- matrix(rnorm(N))
dat2 <- matrix(0L, N, J, dimnames = list(NULL, paste0("Item_", 1:J)))
for (k in 1:2) {
  who <- mix_class == k
  dat2[who, ] <- simdata(matrix(1, J), matrix(list(d1, d2)[[k]]), sum(who),
                         itemtype = "2PL", Theta = theta[who, , drop = FALSE])
}
```

The one-class Rasch model and the two- and three-class mixtures:

``` r

rasch <- mirt(dat2, 1, itemtype = "Rasch", verbose = FALSE)
mix2  <- multipleGroup(dat2, 1, itemtype = "Rasch", dentype = "mixture-2",
                       nruns = 3, verbose = FALSE)
mix3  <- multipleGroup(dat2, 1, itemtype = "Rasch", dentype = "mixture-3",
                       nruns = 3, verbose = FALSE)
```

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -19750.309, -19750.307, -19750.303

``` r

anova(rasch, mix2)
```

            AIC SABIC    HQ   BIC logLik      X2 df p
    rasch 39848 39885 39876 39926 -19911             
    mix2  39576 39652 39634 39738 -19761 299.986 14 0

``` r

anova(mix2, mix3)
```

           AIC SABIC    HQ   BIC logLik    X2 df     p
    mix2 39576 39652 39634 39738 -19761               
    mix3 39583 39699 39671 39829 -19750 21.37 14 0.093

BIC clearly prefers two classes to one, and two to three. The intercepts
of each class and the class proportions:

``` r

cf <- coef(mix2, simplify = TRUE)
sapply(cf, function(x) round(x$items[, "d"], 2))
```

            MIXTURE_1 MIXTURE_2
    Item_1      -2.45     -1.44
    Item_2      -2.30     -1.23
    Item_3      -1.96     -0.76
    Item_4      -1.73     -0.55
    Item_5      -1.71     -0.20
    Item_6      -1.13     -0.05
    Item_7       1.29      0.10
    Item_8       1.49      0.30
    Item_9       1.82      0.64
    Item_10      2.11      0.81
    Item_11      2.12      1.18
    Item_12      2.13      1.61

``` r

sapply(cf, function(x) unlist(x$class_proportion))
```

    MIXTURE_1.pi MIXTURE_2.pi 
          0.4311       0.5689 

One class shows the evenly spaced intercepts and the other the split
pattern, with items 1–6 harder and items 7–12 easier. The class sizes
are estimated less precisely: the split class gets about 43% against a
true 35%. Each class’s mean is fixed at 0 for identification, so the
intercepts are compared within a class, not across classes. Posterior
class probabilities come from
[`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
with `method = "classify"`:

``` r

post2 <- fscores(mix2, method = "classify")
table(mix_class, assigned = apply(post2, 1, which.max))
```

             assigned
    mix_class    1    2
            1  420 1517
            2  800  263

``` r

mean(apply(post2, 1, max))
```

    [1] 0.773

About three quarters of the people are classified correctly, and again
the mean of the largest posterior probability estimates this well.
Classification is less accurate than in the latent class example: with a
continuous trait in each class, a response pattern can often be
explained either by a different class or by a different \\\theta\\
within the same class. Mixture IRT models need large samples and several
random starts, and their classes should be interpreted through the item
parameters, as here, rather than taken as given.

## 4. Local maxima and random starts

The likelihood of a mixture model usually has several local maxima,
which is why `nruns` restarts the estimation from random starting
values. With `return_max = FALSE`,
[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
returns every run instead of only the best one, which shows how much the
starting values matter:

``` r

runs <- multipleGroup(dat2, 1, itemtype = "Rasch", dentype = "mixture-2",
                      nruns = 10, return_max = FALSE, verbose = FALSE)
ll <- sapply(runs, logLik)
props <- sapply(runs, function(m)
  min(sapply(coef(m, simplify = TRUE), function(x) unlist(x$class_proportion))))
data.frame(run = seq_along(ll), logLik = round(ll, 2), smaller_class = round(props, 3))[
  order(-ll), ]
```

       run logLik smaller_class
    3    3 -19761         0.431
    10  10 -19761         0.431
    7    7 -19761         0.431
    5    5 -19761         0.430
    9    9 -19761         0.433
    8    8 -19761         0.433
    6    6 -19761         0.433
    1    1 -19761         0.433
    4    4 -19761         0.433
    2    2 -19761         0.433

Here every run reaches the same maximum and the same class sizes, which
is reassuring: with two well-separated classes and 3000 people the
likelihood is well behaved. The three-class model, which section 3
showed is more than the data support, is a different matter:

``` r

runs3 <- multipleGroup(dat2, 1, itemtype = "Rasch", dentype = "mixture-3",
                       nruns = 10, return_max = FALSE, verbose = FALSE)
```

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -19752.277, -19752.277, -19752.275

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -19751.08, -19751.08, -19751.078

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -19750.178, -19750.176, -19750.175

    Warning: Observed log-likelihood/log-posterior may still be increasing.
      Final values were: 
      -19751.103, -19751.101, -19751.099

``` r

ll3 <- sapply(runs3, logLik)
props3 <- t(sapply(runs3, function(m)
  sort(sapply(coef(m, simplify = TRUE), function(x) unlist(x$class_proportion)))))
colnames(props3) <- c("smallest", "middle", "largest")
cbind(logLik = round(ll3, 2), round(props3, 3))[order(-ll3), ]
```

          logLik smallest middle largest
     [1,] -19750    0.220  0.331   0.449
     [2,] -19750    0.199  0.332   0.469
     [3,] -19750    0.214  0.340   0.445
     [4,] -19751    0.105  0.438   0.458
     [5,] -19751    0.121  0.438   0.441
     [6,] -19751    0.139  0.419   0.442
     [7,] -19751    0.060  0.406   0.534
     [8,] -19751    0.169  0.393   0.438
     [9,] -19751    0.168  0.390   0.441
    [10,] -19752    0.244  0.318   0.438

The log-likelihoods of the ten runs are within about two points of each
other, but the class sizes are not: the smallest class ranges from about
6% to 24% of the sample. The likelihood is nearly flat along these
different solutions, which is what happens when a model has more classes
than the data can identify, and a single run could have stopped at any
of them. In practice: use at least 10 random starts, check that the best
log-likelihood is reached by more than one run, and be wary of a
solution found only once.

## References

- Lazarsfeld, P. F., & Henry, N. W. (1968). *Latent structure analysis*.
  Houghton Mifflin.
- Mislevy, R. J., & Verhelst, N. (1990). Modeling item responses when
  different subjects employ different solution strategies.
  *Psychometrika, 55*(2), 195–215.
- Rost, J. (1990). Rasch models in latent classes: An integration of two
  approaches to item analysis. *Applied Psychological Measurement,
  14*(3), 271–282.
- Nylund, K. L., Asparouhov, T., & Muthén, B. O. (2007). Deciding on the
  number of classes in latent class analysis and growth mixture
  modeling: A Monte Carlo simulation study. *Structural Equation
  Modeling, 14*(4), 535–569.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
