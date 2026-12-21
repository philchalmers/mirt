# Tutorial 7: Constraints, the LLTM and user-defined items

Many questions about a test are hypotheses about its item parameters:
are the slopes equal, do item features explain the difficulties, is a
response curve symmetric? `mirt` answers them by fitting a constrained
model and comparing it with a freer one. This tutorial

1.  reads and edits the parameter table that every `mirt` model is built
    from
2.  constrains parameters to be equal with
    [`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
3.  explains item difficulties by item features (the linear logistic
    test model)
4.  defines a new item type with
    [`createItem()`](https://philchalmers.github.io/mirt/reference/createItem.md)

``` r

library(mirt)
```

    Loading required package: stats4

    Loading required package: lattice

## 1. Simulated data with item features

Twenty-four arithmetic items cross two features: the operation
(addition, multiplication or division) and the number of steps (one or
two), with four items in each of the six cells. The true intercepts
follow the features, \\d_j = \beta\_{\text{op}(j)} + \gamma\\\[\text{two
steps}\]\_j + \varepsilon_j\\, with a small item-specific residual
\\\varepsilon_j \sim N(0, 0.15^2)\\, and all slopes are 1.

``` r

N <- 1500
design <- expand.grid(rep = 1:4, steps = c("one", "two"),
                      operation = c("add", "multiply", "divide"))
beta  <- c(add = 1.2, multiply = 0.2, divide = -0.6)
gamma <- -0.8
d <- beta[design$operation] + gamma * (design$steps == "two") + rnorm(24, 0, 0.15)
dat <- simdata(matrix(1, 24), matrix(d), N, itemtype = "2PL")
colnames(dat) <- rownames(design) <-
  sprintf("%s_%s_%d", design$operation, design$steps, design$rep)
```

## 2. The parameter table

Every model
[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md) fits
is defined by a table with one row per parameter: its starting `value`,
bounds, whether it is estimated (`est`), and any prior.
`pars = "values"` returns the table without fitting:

``` r

sv <- mirt(dat, 1, pars = "values")
head(sv, 4)
```

      group      item class name parnum value lbound ubound   est const nconst
    1   all add_one_1  dich   a1      1 0.851   -Inf    Inf  TRUE  none   none
    2   all add_one_1  dich    d      2 1.057   -Inf    Inf  TRUE  none   none
    3   all add_one_1  dich    g      3 0.000      0      1 FALSE  none   none
    4   all add_one_1  dich    u      4 1.000      0      1 FALSE  none   none
      prior.type prior_1 prior_2
    1       none     NaN     NaN
    2       none     NaN     NaN
    3       none     NaN     NaN
    4       none     NaN     NaN

Editing the table and passing it back through `pars` gives full control.
For example, fixing the intercept of the first item at 1:

``` r

sv2 <- sv
row <- sv2$item == "add_one_1" & sv2$parname == "d"
sv2$value[row] <- 1
sv2$est[row]   <- FALSE
mod_fixed <- mirt(dat, 1, pars = sv2, verbose = FALSE)
coef(mod_fixed, simplify = TRUE)$items[1:2, ]
```

                 a1     d g u
    add_one_1 1.064 1.000 0 1
    add_one_2 1.007 1.268 0 1

Most constraints are easier to state in
[`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
syntax, which builds the same table.

## 3. Equality constraints

`CONSTRAIN = (items, parameter)` makes the listed parameters share one
value. Constraining all slopes to be equal gives a one-parameter
logistic model with a common, estimated slope:

``` r

spec_1pl <- mirt.model("
  F = 1-24
  CONSTRAIN = (1-24, a1)")
mod_1pl <- mirt(dat, spec_1pl, verbose = FALSE)
mod_2pl <- mirt(dat, 1, verbose = FALSE)
coef(mod_1pl, simplify = TRUE)$items[1:2, ]
```

                  a1     d g u
    add_one_1 0.9918 1.039 0 1
    add_one_2 0.9918 1.271 0 1

``` r

anova(mod_1pl, mod_2pl)
```

              AIC SABIC    HQ   BIC logLik     X2 df     p
    mod_1pl 42410 42464 42460 42543 -21180                
    mod_2pl 42431 42534 42526 42686 -21168 25.088 23 0.346

The equal-slopes hypothesis is not rejected, as it should not be, since
the data were generated with equal slopes. The common-slope model is
equivalent to the Rasch model: fixing \\a = 1\\ and estimating
\\\sigma\_\theta\\ is a reparameterization of fixing \\\sigma\_\theta =
1\\ and estimating a common \\a\\, and the two have the same
log-likelihood:

``` r

mod_rasch <- mirt(dat, 1, itemtype = "Rasch", verbose = FALSE)
c(common_slope = extract.mirt(mod_1pl, "logLik"), Rasch = extract.mirt(mod_rasch, "logLik"))
```

    common_slope        Rasch 
          -21180       -21180 

Other keywords work the same way: `FIXED = (items, parameter)` fixes
parameters at their starting values, `START = (items, parameter, value)`
sets those values, and `CONSTRAINB` constrains parameters across groups
in
[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md).

## 4. The linear logistic test model

The LLTM (Fischer, 1973) replaces the free Rasch intercepts with a
linear model of the item features, \\d_j = \mathbf q_j^\top
\boldsymbol\eta\\, where \\\mathbf q_j\\ is item \\j\\’s row of a design
matrix. Twenty-four intercepts become four parameters: one per operation
and one for the second step. In
[`mirt()`](https://philchalmers.github.io/mirt/reference/mirt.md) the
design is given by `itemdesign` (one row per item, row names matching
the item names) and `item.formula`:

``` r

lltm <- mirt(dat, 1, itemtype = "Rasch", itemdesign = design,
             item.formula = ~ 0 + operation + steps, SE = TRUE, verbose = FALSE)
coef(lltm, printSE = TRUE)$add_two_1
```

        operationadd operationmultiply operationdivide stepstwo a1  d logit(g)
    par      1.13359           0.12881        -0.66580 -0.73151  1  0     -999
    SE       0.03606           0.03478         0.03545  0.02462 NA NA       NA
        logit(u)
    par      999
    SE        NA

The estimates are close to the generating values (\\1.2\\, \\0.2\\,
\\-0.6\\ for the operations, \\-0.8\\ for the second step). The Rasch
model is the LLTM with one feature per item, so the two are nested:

``` r

anova(lltm, mod_rasch)
```

                AIC SABIC    HQ   BIC logLik      X2 df p
    lltm      42496 42507 42506 42523 -21243             
    mod_rasch 42410 42464 42460 42543 -21180 126.134 20 0

The likelihood-ratio test rejects the LLTM, as it usually does in
practice: the features explain most of the variation in difficulty but
not all of it, and with 1500 people the residual \\\varepsilon_j\\ is
detectable. BIC, which weighs the 20 saved parameters more heavily,
still prefers the LLTM. The correlation between the LLTM and the Rasch
intercepts shows how much of the difficulty the features explain:

``` r

d_rasch <- coef(mod_rasch, simplify = TRUE)$items[, "d"]
d_lltm  <- predict(lm(d_rasch ~ 0 + operation + steps, data = design))
cor(d_rasch, d_lltm)^2
```

    [1] 0.973

Plotting the free Rasch intercepts against the LLTM predictions shows
which items the features describe poorly; each cell of the design shares
one prediction, so the vertical spread within a column is the
item-specific residual \\\varepsilon_j\\:

``` r

plot(d_lltm, d_rasch, xlab = "LLTM prediction", ylab = "Rasch intercept",
     pch = as.integer(design$operation), col = as.integer(design$steps))
abline(0, 1, lty = 3)
legend("topleft", bty = "n", pch = c(1:3, NA, NA), col = c(1, 1, 1, 1, 2),
       lty = c(NA, NA, NA, 1, 1),
       legend = c(levels(design$operation), "one step", "two steps"))
```

![](figures/tutorial-07-constraints-lltm-custom-unnamed-chunk-10-1.png)

Interactions between features are tested by changing the formula:

``` r

lltm_int <- mirt(dat, 1, itemtype = "Rasch", itemdesign = design,
                 item.formula = ~ 0 + operation * steps, verbose = FALSE)
anova(lltm, lltm_int)
```

               AIC SABIC    HQ   BIC logLik    X2 df     p
    lltm     42496 42507 42506 42523 -21243               
    lltm_int 42494 42508 42507 42531 -21240 6.813  2 0.033

The evidence for an interaction is weak (the data were generated without
one), and the information criteria other than AIC prefer the
main-effects model.

## 5. A user-defined item type

[`createItem()`](https://philchalmers.github.io/mirt/reference/createItem.md)
defines a new item type from its probability function. As an example,
the logistic positive exponent (LPE) model of Samejima (2000) makes the
2PL curve asymmetric:

\\ P(y = 1 \mid \theta) = \sigma(a\theta + d)^{\xi}, \qquad \xi \> 0 .
\\

With \\\xi = 1\\ it is the 2PL. With \\\xi \> 1\\ the curve rises slowly
at first and steeply near the top, as for an item that requires several
component skills all to be present; with \\\xi \< 1\\ it rises steeply
at first and approaches 1 slowly. The exponent is estimated on the log
scale so that it stays positive.
[`createItem()`](https://philchalmers.github.io/mirt/reference/createItem.md)
needs the parameter names, starting values, which parameters are
estimated, and a function that returns the probability of each category
at a matrix of \\\theta\\ values. Derivatives are computed numerically
unless they are supplied; `derivType = "forward"` uses forward
differences, which are less accurate than the default Richardson
extrapolation but several times faster, and accurate enough here.

``` r

P_lpe <- function(par, Theta, ncat) {
  p <- plogis(par[1] * Theta + par[2])^exp(par[3])
  cbind(1 - p, p)
}
lpe <- createItem("LPE", par = c(a = 1, d = 0, logxi = 0), est = c(TRUE, TRUE, TRUE),
                  P = P_lpe, lbound = c(-Inf, -Inf, -3), ubound = c(Inf, Inf, 3),
                  derivType = "forward")
```

We simulate 16 ordinary 2PL items and 4 LPE items, two with \\\xi = 4\\
and two with \\\xi = 0.25\\, for 3000 people:

``` r

N <- 3000
theta <- matrix(rnorm(N))
dat2 <- simdata(matrix(rlnorm(16, 0.2, 0.2)), matrix(rnorm(16)), N,
                itemtype = "2PL", Theta = theta)
true <- data.frame(a = 1.5, d = c(2, 1, 3, 2), xi = c(4, 4, 0.25, 0.25))
lpe_items <- sapply(1:4, function(k)
  as.integer(runif(N) < plogis(true$a[k] * theta + true$d[k])^true$xi[k]))
colnames(lpe_items) <- paste0("LPE_", 1:4)
dat2 <- cbind(dat2, lpe_items)

itemtype <- c(rep("2PL", 16), rep("LPE", 4))
mod_lpe <- mirt(dat2, 1, itemtype = itemtype, customItems = list(LPE = lpe), verbose = FALSE)
mod_2pl_only <- mirt(dat2, 1, verbose = FALSE)
anova(mod_2pl_only, mod_lpe)
```

                   AIC SABIC    HQ   BIC logLik     X2 df p
    mod_2pl_only 63169 63282 63255 63409 -31544            
    mod_lpe      63151 63275 63246 63415 -31531 26.287  4 0

The likelihood-ratio test on 4 degrees of freedom detects the asymmetry.
The parameters of the individual items are another matter:

``` r

cf <- coef(mod_lpe, simplify = TRUE)$items[17:20, c("a", "d", "logxi")]
cbind(round(cf, 2), xi = round(exp(cf[, "logxi"]), 2), true_xi = true$xi)
```

             a     d logxi    xi true_xi
    LPE_1 2.48 -1.04 -0.78  0.46    4.00
    LPE_2 1.18  2.78  3.00 20.09    4.00
    LPE_3 1.18  7.17  3.00 20.09    0.25
    LPE_4 2.31 -0.24 -3.00  0.05    0.25

Several exponents are far from their true values, and some sit on their
bounds. In the LPE model \\d\\ and \\\xi\\ trade off strongly: a curve
can be moved along \\\theta\\ by changing either, so the likelihood is
flat along a ridge. A weak prior on the log exponent, \\\log\xi \sim
N(0, 1)\\, which centres on the 2PL and keeps \\\xi\\ mostly between
0.14 and 7, stabilizes the estimates. Priors on custom parameters are
added with `PRIOR` in
[`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md),
as in [Tutorial
1](https://philchalmers.github.io/mirt/articles/tutorial-01-dichotomous.md):

``` r

spec_lpe <- mirt.model("
  F = 1-20
  PRIOR = (17-20, logxi, norm, 0, 1)")
mod_lpe_map <- mirt(dat2, spec_lpe, itemtype = itemtype, customItems = list(LPE = lpe),
                    verbose = FALSE)
cf_map <- coef(mod_lpe_map, simplify = TRUE)$items[17:20, c("a", "d", "logxi")]
cbind(round(cf_map, 2), xi = round(exp(cf_map[, "logxi"]), 2), true_xi = true$xi)
```

             a     d logxi   xi true_xi
    LPE_1 2.37 -0.87 -0.69 0.50    4.00
    LPE_2 1.29  1.18  1.53 4.62    4.00
    LPE_3 1.22  4.30  0.13 1.14    0.25
    LPE_4 1.19  2.49 -0.75 0.47    0.25

Because different parameter values can give almost the same curve, the
curves are a better yardstick than the parameters. The largest vertical
distance between the true and the estimated curve over \\-3 \le \theta
\le 3\\:

``` r

grid <- seq(-3, 3, by = 0.05)
curve_error <- function(cf) sapply(1:4, function(k) {
  true_p <- plogis(true$a[k] * grid + true$d[k])^true$xi[k]
  est_p  <- plogis(cf[k, "a"] * grid + cf[k, "d"])^exp(cf[k, "logxi"])
  max(abs(true_p - est_p))
})
round(rbind(ML = curve_error(cf), MAP = curve_error(cf_map)), 3)
```

         [,1]  [,2]  [,3]  [,4]
    ML  0.075 0.049 0.064 0.175
    MAP 0.072 0.042 0.036 0.020

The maximum likelihood curves can be off by 0.17 in probability; with
the prior every curve is within 0.07. This is a general lesson for
user-defined items: a model test can be informative even when individual
parameters are poorly identified, and a mild prior is often what makes
the parameters usable.

## References

- Fischer, G. H. (1973). The linear logistic test model as an instrument
  in educational research. *Acta Psychologica, 37*(6), 359–374.
- Samejima, F. (2000). Logistic positive exponent family of models:
  Virtue of asymmetric item characteristic curves. *Psychometrika,
  65*(3), 319–335.

------------------------------------------------------------------------

*Precompiled with mirt 1.49 on December 12, 2026.*
