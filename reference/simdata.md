# Simulate item response data

Generates artificial responses to a test, given a set of item parameters
that you choose or a model that has already been fitted (see the `model`
input). The latent trait values are drawn from a multivariate normal
distribution, or can be supplied directly through `Theta`. Every
`itemtype` available in
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) is
supported.

## Usage

``` r
simdata(
  a,
  d,
  N,
  itemtype,
  sigma = NULL,
  mu = NULL,
  guess = 0,
  upper = 1,
  rho = NULL,
  nominal = NULL,
  t = NULL,
  Theta = NULL,
  gpcm_mats = list(),
  returnList = FALSE,
  model = NULL,
  equal.K = TRUE,
  which.items = NULL,
  mins = 0,
  lca_cats = NULL,
  prob.list = NULL,
  par.list = NULL,
  spline_args = list(),
  monopoly.k = 1L,
  customItems = list(),
  item_args = list()
)
```

## Arguments

- a:

  a matrix/vector of slope parameters. If slopes are to be constrained
  to zero then use `NA` or simply set them equal to 0

- d:

  a matrix/vector of intercepts. The matrix should have as many columns
  as the item with the largest number of categories, and filled empty
  locations with `NA`. When a vector is used the test is assumed to
  consist only of dichotomous items (because only one intercept per item
  is provided). When `itemtype = 'lca'` intercepts will not be used

- N:

  sample size

- itemtype:

  a character vector of length `nrow(a)` (or 1, if all the item types
  are the same) specifying the type of items to simulate. Every
  `itemtype` accepted by
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) is
  supported (as are the internal class names, such as `'dich'`,
  `'partcomp'`, `'nestlogit'`, `'rating'`, `'fivePL'`, `'cll'`, `'ull'`,
  and `'Luo2001'`), as well as the names of user-defined items passed
  through `customItems`. The parameters for each item are taken from the
  inputs listed below, or alternatively from the respective element in
  `par.list`.

  `'Rasch', '1PL', '2PL', '3PL', '3PLu', '4PL'`

  :   `a`, a single intercept in `d`, `guess`, and `upper`. `'Rasch'`
      items with more than one value in `d` are simulated as `'gpcm'`
      items

  `'5PL'`

  :   requires `par.list`, with elements `c(a1, d, g, u, logS)`

  `'CLL'`

  :   a single intercept in `d`, where \\b = -d\\; `a` is not used

  `'ULL'`

  :   `a` is used for the `eta` parameter and `d` for the `log_lambda`
      values. When `Theta` is not supplied the latent traits are drawn
      from a log-normal distribution with parameters `mu` and `sigma`

  `'graded', 'sequential', 'Tutz'`

  :   `a` and the \\K-1\\ intercepts in `d`. For `'Tutz'` the slopes
      should be set to 1. For sequential items the link and direction
      are set with `item_args`

  `'ibm'`

  :   `a` and a single intercept in `d` for the logit of the success
      probability, with the number of required successes given by the
      `size` element of `item_args`. Responses are the (unbounded)
      number of failures

  `'crm'`

  :   requires `par.list`, with elements `c(a, b, alpha)` in the
      parameterization of
      [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md).
      Responses are continuous values between the `bounds` given in
      `item_args` (default `c(0, 1)`), and `mins` is not applied to them

  `'gsequential'`

  :   requires `par.list`, with the step-specific slopes followed by the
      \\K-1\\ intercepts (`c(a1_1, ..., a1_K-1, d1, ..., dK-1)` for
      unidimensional items); see also `item_args`

  `'grsm', 'grsmIRT'`

  :   `a` and the \\K-1\\ decreasing `b` values in `d`; the `c`
      parameter is set to 0 (shift these `b` values instead)

  `'gpcm'`

  :   `a` and \\K\\ intercepts in `d`, where the first is typically 0.
      Optionally uses `gpcm_mats` for the scoring functions

  `'gpcmIRT', 'rsm'`

  :   `a` and the \\K-1\\ `b` values in `d`; `c` is set to 0

  `'nominal'`

  :   `a`, \\K\\ intercepts in `d`, and \\K\\ slopes in `nominal`

  `'2PLNRM', '3PLNRM', '3PLuNRM', '4PLNRM'`

  :   the first column of `d` is the intercept of the correct response
      (with `guess` and `upper`), while the remaining columns of `d` and
      `nominal` contain the intercepts and slopes of the nominal model
      for the distractors. The 'correct' category is always the lowest
      category (i.e., == 1)

  `'mcm'`

  :   `a`, the \\K+1\\ intercepts `d0, ..., dK` in `d`, the \\K+1\\
      slopes `ak0, ..., akK` in `nominal`, and the \\K\\ values
      `t1, ..., tK` in `t` (default is 0 for all, i.e., equal guessing).
      The first element of each is for the latent 'don't know' category

  `'PC1PL', 'PC2PL', 'PC3PL'`

  :   `a`, one intercept in `d` per factor, and `guess`

  `'PCgraded'`

  :   `a`, and in `d` the \\K-1\\ decreasing intercepts for each factor
      with a non-zero slope, stacked factor by factor

  `'ideal'`

  :   `a` and a single negative intercept in `d`

  `'lca'`

  :   `a` only (`d` is not used); see `lca_cats`. Items with more than
      two categories require `par.list`

  `'spline', 'monospline'`

  :   requires `par.list` containing the spline coefficients, and
      optionally `spline_args`

  `'monopoly'`

  :   requires `par.list`, with elements
      `c(omega, xi1, ..., alpha1, tau1, ...)`; see also `monopoly.k`

  `'ggum'`

  :   `a`, the `b` values in `d` (one per factor), and the `t` values in
      `t`, which also determine the number of categories

  `'alm', 'galm', 'hcm', 'ghcm', 'paralla', 'gparalla', 'sslm', 'gsslm'`

  :   `a`, a single intercept in `d`, and the positive values in `rho`

  `'poisson', 'rpcm'`

  :   `a` and a single intercept in `d`, where \\log(\mu) = a'\theta +
      d\\ (set the slopes to 1 for `'rpcm'`). Counts are drawn directly
      from the model, so they have no upper limit

  `'negbin', 'cmp'`

  :   require `par.list`, with elements `c(a1, d, alpha)` and
      `c(a1, d, log_nu)`, respectively

  It may be helpful to use [`coef`](https://rdrr.io/r/stats/coef.html)
  or
  [`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md)
  on models that have already been estimated to understand the itemtypes
  more intimately

- sigma:

  the covariance matrix of the latent traits. Default is the identity
  matrix. Used when `Theta` is not supplied

- mu:

  the means of the latent traits. Default is a vector of zeros. Used
  when `Theta` is not supplied

- guess:

  a vector of guessing parameters for each item; only applicable for
  dichotomous items. Must be either a single value that will be used for
  all of the dichotomous items, or a vector with one value per item

- upper:

  same as `guess`, but for upper bound parameters

- rho:

  a matrix of `rho` values to be used for the Luo (2001) family of
  ordered unfolding models (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)) to
  control the latitude of acceptance. All values must be positive

- nominal:

  a matrix of category slopes for nominal models. Should have one row
  per item and one column per category, with `NA` in locations where not
  applicable. Note that during estimation the first slope will be
  constrained to 0 and the last will be constrained to the number of
  categories minus 1, so it is best to set these as the values for the
  first and last categories as well. Also used for the `ak` slopes of
  `'mcm'` items

- t:

  matrix of t-values for the 'ggum' and 'mcm' itemtypes, where each row
  corresponds to a given item. For 'ggum' this also determines the
  number of categories, where `NA` can be used for non-applicable
  categories

- Theta:

  a user specified matrix of latent trait values, where
  `nrow(Theta) == N` and `ncol(Theta) == ncol(a)`. When this is supplied
  the `N` input is not required. For a `model` with product terms, such
  as `(F1*F2)`, only the values of the latent traits are needed, because
  the products are computed from them

- gpcm_mats:

  a list of matrices specifying the scoring scheme for generalized
  partial credit models (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details)

- returnList:

  logical; return a list containing the data, the item objects
  containing the population parameters, and the latent trait matrix
  `Theta`? Default is FALSE

- model:

  a fitted single-group model, typically returned by functions such as
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) or
  [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md),
  or a mixture model from
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
  (e.g., `dentype = 'mixture-2'`). The data are then simulated using the
  parameters from this model, and the other inputs are not needed
  (except for `Theta`, `N`, `mu`, and `sigma`, which may still be
  supplied). This is useful for creating parametric bootstrap data,
  i.e., data that would be plausible if the fitted model were correct.

  For mixture models each person is first assigned to a latent class at
  random, using the estimated class proportions, and then the latent
  traits and responses are drawn from the parameters for this class. If
  `Theta` is supplied then the class probabilities also depend on how
  likely these values are in each class, while `mu` and `sigma` replace
  the estimates in every class.

  In models with a latent regression (see `covdata` in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)) row
  \\i\\ of the simulated data uses the covariates of person \\i\\; if
  `N` is not the original sample size then people are sampled with
  replacement from the original data. When the latent density was
  estimated (e.g., `dentype = 'EH'` or `'Davidian-4'`) or supplied by
  the user, the latent traits are drawn from the quadrature nodes of the
  fitted model, using the probabilities of this density. Supplying `mu`
  or `sigma` replaces both types of models with a normal density

  For single-group models from
  [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md) each
  person is assigned to one of the latent classes (or attribute
  profiles) at random, using the estimated class probabilities. In
  models with covariates these probabilities differ between people, so
  by default row \\i\\ of the simulated data uses the covariates of
  person \\i\\; if `N` is not the original sample size then people are
  sampled with replacement from the original data. A `Theta` input
  should contain one column per class or attribute, as in the
  `customTheta` input, while `mu` and `sigma` do not apply

- equal.K:

  logical; when a `model` input is supplied, should the generated data
  contain the same number of categories as the original data indicated
  by `extract.mirt(model, 'K')`? Default is TRUE, which will redraw data
  until this condition is satisfied (not applied to `'btm'`,
  `'btmspline'`, and `'ibm'` items, where unobserved counts are
  expected, or to count items such as `'poisson'`, which are drawn
  directly from the model)

- which.items:

  an integer vector used to indicate which items to simulate when a
  `model` input is included. Default simulates all items

- mins:

  an integer vector (or single value to be used for each item)
  indicating what the lowest category should be. If `model` is supplied
  then this will be extracted from `slot(mod, 'Data')$mins`, otherwise
  the default is 0

- lca_cats:

  a vector indicating how many categories each lca item should have. If
  not supplied then it is assumed that 2 categories should be generated
  for each item

- prob.list:

  an optional list containing a matrix/data.frame of response
  probabilities for each item to be simulated, with one row per person
  and one column per category. This is useful when creating customized
  probability functions

- par.list:

  an optional list with one element per item containing the full vector
  of item parameters, in the same order and on the same scale as
  reported by `coef(mod)` (e.g., `g` and `u` on the probability scale).
  When an element is supplied the respective rows of `a`, `d`, `guess`,
  etc are ignored for that item; elements set to `NULL` use these inputs
  instead. This is the most general way to define items, and is required
  for itemtypes with parameters that have no counterpart in the other
  inputs (`'5PL'`, `'spline'`, `'monospline'`, `'monopoly'`, and `'lca'`
  items with more than two categories). If `a` is omitted the number of
  factors is taken from `Theta`, `sigma`, or `mu`

- spline_args:

  a named list (names matching the simulated item names, `'Item_1'`,
  `'Item_2'`, etc) or an unnamed list with one element per item,
  specifying the spline basis for `'spline'` items. Uses the same
  elements as `spline_args` in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  (`fun`, `df`, `knots`, `degree`, `intercept`), plus `Boundary.knots`
  (default `c(-6, 6)`, matching the default quadrature range used during
  estimation)

- monopoly.k:

  an integer vector (or single value) indicating the degree of the
  monotone polynomial for `'monopoly'` items. Default is 1

- customItems:

  a named list of user-defined item objects created with
  [`createItem`](https://philchalmers.github.io/mirt/reference/createItem.md),
  where the names correspond to the `itemtype` inputs. The parameters
  stored in the objects are used unless an element in `par.list` is
  supplied

- item_args:

  a named list (names matching the simulated item names) or an unnamed
  list with one element per item, containing the `item_args` options
  used by
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) (e.g.,
  `list(link = 'cloglog', direction = 'backward')` for `'sequential'`,
  `'Tutz'`, and `'gsequential'` items, or `list(size = 5)` for `'ibm'`
  items, or `list(bounds = c(0, 100))` for `'crm'` items)

## Details

For most applications only the slopes (`a`), intercepts (`d`), sample
size (`N`), and `itemtype` are needed. Returns a matrix of responses or,
if `returnList = TRUE`, a list which also contains the item objects and
the latent trait values.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Reckase, M. D. (2009). *Multidimensional Item Response Theory*. New
York: Springer.

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

### Parameters from Reckase (2009), p. 153

set.seed(1234)

a <- matrix(c(
 .7471, .0250, .1428,
 .4595, .0097, .0692,
 .8613, .0067, .4040,
1.0141, .0080, .0470,
 .5521, .0204, .1482,
1.3547, .0064, .5362,
1.3761, .0861, .4676,
 .8525, .0383, .2574,
1.0113, .0055, .2024,
 .9212, .0119, .3044,
 .0026, .0119, .8036,
 .0008, .1905,1.1945,
 .0575, .0853, .7077,
 .0182, .3307,2.1414,
 .0256, .0478, .8551,
 .0246, .1496, .9348,
 .0262, .2872,1.3561,
 .0038, .2229, .8993,
 .0039, .4720, .7318,
 .0068, .0949, .6416,
 .3073, .9704, .0031,
 .1819, .4980, .0020,
 .4115,1.1136, .2008,
 .1536,1.7251, .0345,
 .1530, .6688, .0020,
 .2890,1.2419, .0220,
 .1341,1.4882, .0050,
 .0524, .4754, .0012,
 .2139, .4612, .0063,
 .1761,1.1200, .0870),30,3,byrow=TRUE)*1.702

d <- matrix(c(.1826,-.1924,-.4656,-.4336,-.4428,-.5845,-1.0403,
  .6431,.0122,.0912,.8082,-.1867,.4533,-1.8398,.4139,
  -.3004,-.1824,.5125,1.1342,.0230,.6172,-.1955,-.3668,
  -1.7590,-.2434,.4925,-.3410,.2896,.006,.0329),ncol=1)*1.702

mu <- c(-.4, -.7, .1)
sigma <- matrix(c(1.21,.297,1.232,.297,.81,.252,1.232,.252,1.96),3,3)

dataset1 <- simdata(a, d, 2000, itemtype = '2PL')
dataset2 <- simdata(a, d, 2000, itemtype = '2PL', mu = mu, sigma = sigma)

#mod <- mirt(dataset1, 3, method = 'MHRM')
#coef(mod)

# \donttest{

### Unidimensional graded response model with 5 categories each

a <- matrix(rlnorm(20,.2,.3))

# for the graded model, ensure that there is enough space between the intercepts,
# otherwise closer categories will not be selected often (minimum distance of 0.3 here)
diffs <- t(apply(matrix(runif(20*4, .3, 1), 20), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d <- diffs + rnorm(20)

dat <- simdata(a, d, 500, itemtype = 'graded')
# mod <- mirt(dat, 1)

### An example of a mixed item, bifactor loadings pattern with correlated specific factors

a <- matrix(c(
.8,.4,NA,
.4,.4,NA,
.7,.4,NA,
.8,NA,.4,
.4,NA,.4,
.7,NA,.4),ncol=3,byrow=TRUE)

d <- matrix(c(
-1.0,NA,NA,
 1.5,NA,NA,
 0.0,NA,NA,
0.0,-1.0,1.5,  #the first 0 here is the recommended constraint for nominal
0.0,1.0,-1, #the first 0 here is the recommended constraint for gpcm
2.0,0.0,NA),ncol=3,byrow=TRUE)

nominal <- matrix(NA, nrow(d), ncol(d))
# the first 0 and last (ncat - 1) = 2 values are the recommended constraints
nominal[4, ] <- c(0,1.2,2)

sigma <- diag(3)
sigma[2,3] <- sigma[3,2] <- .25
items <- c('2PL','2PL','2PL','nominal','gpcm','graded')

dataset <- simdata(a,d,2000,items,sigma=sigma,nominal=nominal)

#mod <- bfactor(dataset, c(1,1,1,2,2,2), itemtype=c(rep('2PL', 3), 'nominal', 'gpcm','graded'))
#coef(mod)

#### Convert standardized factor loadings to slopes

F2a <- function(F, D=1.702){
    h2 <- rowSums(F^2)
    a <- (F / sqrt(1 - h2)) * D
    a
}

(F <- matrix(c(rep(.7, 5), rep(.5,5))))
#>       [,1]
#>  [1,]  0.7
#>  [2,]  0.7
#>  [3,]  0.7
#>  [4,]  0.7
#>  [5,]  0.7
#>  [6,]  0.5
#>  [7,]  0.5
#>  [8,]  0.5
#>  [9,]  0.5
#> [10,]  0.5
(a <- F2a(F))
#>            [,1]
#>  [1,] 1.6682937
#>  [2,] 1.6682937
#>  [3,] 1.6682937
#>  [4,] 1.6682937
#>  [5,] 1.6682937
#>  [6,] 0.9826502
#>  [7,] 0.9826502
#>  [8,] 0.9826502
#>  [9,] 0.9826502
#> [10,] 0.9826502
d <- rnorm(10)

dat <- simdata(a, d, 5000, itemtype = '2PL')
mod <- mirt(dat, 1)
coef(mod, simplify=TRUE)$items
#>                a1           d g u
#> Item_1  1.7086510 -1.75924054 0 1
#> Item_2  1.7768303 -2.23556619 0 1
#> Item_3  1.7109893  1.56215051 0 1
#> Item_4  1.6694121  1.30042734 0 1
#> Item_5  1.6343618  0.44196240 0 1
#> Item_6  1.0137887  0.15671558 0 1
#> Item_7  0.9765600 -0.04994704 0 1
#> Item_8  0.9676386  0.05084503 0 1
#> Item_9  0.9933953 -2.29363111 0 1
#> Item_10 1.0057304 -0.15917430 0 1
summary(mod)
#>            F1    h2
#> Item_1  0.708 0.502
#> Item_2  0.722 0.522
#> Item_3  0.709 0.503
#> Item_4  0.700 0.490
#> Item_5  0.693 0.480
#> Item_6  0.512 0.262
#> Item_7  0.498 0.248
#> Item_8  0.494 0.244
#> Item_9  0.504 0.254
#> Item_10 0.509 0.259
#> 
#> SS loadings:  3.763 
#> Proportion Var:  0.376 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1

mod2 <- mirt(dat, 'F1 = 1-10
                   CONSTRAIN = (1-5, a1), (6-10, a1)')
summary(mod2)
#>            F1    h2
#> Item_1  0.705 0.498
#> Item_2  0.705 0.498
#> Item_3  0.705 0.498
#> Item_4  0.705 0.498
#> Item_5  0.705 0.498
#> Item_6  0.503 0.253
#> Item_7  0.503 0.253
#> Item_8  0.503 0.253
#> Item_9  0.503 0.253
#> Item_10 0.503 0.253
#> 
#> SS loadings:  3.755 
#> Proportion Var:  0.376 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1
anova(mod2, mod)
#>           AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> mod2 54857.31 54897.39 54884.72 54935.52 -27416.66               
#> mod  54870.85 54937.64 54916.53 55001.19 -27415.42 2.465  8 0.963

#### Convert classical 3PL paramerization into slope-intercept form
nitems <- 50
as <- rlnorm(nitems, .2, .2)
bs <- rnorm(nitems, 0, 1)
gs <- rbeta(nitems, 5, 17)

# convert first item (only intercepts differ in resulting transformation)
traditional2mirt(c('a'=as[1], 'b'=bs[1], 'g'=gs[1], 'u'=1), cls='3PL')
#>        a1         d         g         u 
#> 1.2397964 1.4764225 0.2649534 1.0000000 

# convert all difficulties to intercepts
ds <- numeric(nitems)
for(i in 1:nitems)
   ds[i] <- traditional2mirt(c('a'=as[i], 'b'=bs[i], 'g'=gs[i], 'u'=1),
                             cls='3PL')[2]

dat <- simdata(as, ds, N=5000, guess=gs, itemtype = '3PL')

# estimate with beta prior for guessing parameters
# mod <- mirt(dat, model="Theta = 1-50
#                         PRIOR = (1-50, g, expbeta, 5, 17)", itemtype = '3PL')
# coef(mod, simplify=TRUE, IRTpars=TRUE)$items
# data.frame(as, bs, gs, us=1)


#### Unidimensional nonlinear factor pattern

theta <- rnorm(2000)
Theta <- cbind(theta,theta^2)

a <- matrix(c(
.8,.4,
.4,.4,
.7,.4,
.8,NA,
.4,NA,
.7,NA),ncol=2,byrow=TRUE)
d <- matrix(rnorm(6))
itemtype <- rep('2PL',6)

nonlindata <- simdata(a=a, d=d, itemtype=itemtype, Theta=Theta)

#model <- '
#F1 = 1-6
#(F1 * F1) = 1-3'
#mod <- mirt(nonlindata, model)
#coef(mod)

#### 2PLNRM model for item 4 (with 4 categories), 2PL otherwise

a <- matrix(rlnorm(4,0,.2))

# first column of item 4 is the intercept for the correct category of 2PL model,
#    otherwise nominal model configuration
d <- matrix(c(
-1.0,NA,NA,NA,
 1.5,NA,NA,NA,
 0.0,NA,NA,NA,
 1, 0.0,-0.5,0.5),ncol=4,byrow=TRUE)

nominal <- matrix(NA, nrow(d), ncol(d))
nominal[4, ] <- c(NA,0,.5,.6)

items <- c(rep('2PL',3),'nestlogit')

dataset <- simdata(a,d,2000,items,nominal=nominal)

#mod <- mirt(dataset, 1, itemtype = c('2PL', '2PL', '2PL', '2PLNRM'), key=c(NA,NA,NA,0))
#coef(mod)
#itemplot(mod,4)

# return list of simulation parameters
listobj <- simdata(a,d,2000,items,nominal=nominal, returnList=TRUE)
str(listobj)
#> List of 3
#>  $ itemobjects:List of 4
#>   ..$ :Formal class 'dich' [package "mirt"] with 23 slots
#>   .. .. ..@ par          : num [1:4] 0.86 -1 -999 999
#>   .. .. ..@ SEpar        : num(0) 
#>   .. .. ..@ parnames     : chr(0) 
#>   .. .. ..@ est          : logi(0) 
#>   .. .. ..@ dps          :function ()  
#>   .. .. ..@ dps2         :function ()  
#>   .. .. ..@ constr       : logi(0) 
#>   .. .. ..@ itemclass    : int(0) 
#>   .. .. ..@ parnum       : num(0) 
#>   .. .. ..@ nfact        : int 1
#>   .. .. ..@ nfixedeffects: num(0) 
#>   .. .. ..@ fixed.design : num[0 , 0 ] 
#>   .. .. ..@ dat          : num[0 , 0 ] 
#>   .. .. ..@ ncat         : int 2
#>   .. .. ..@ gradient     : num(0) 
#>   .. .. ..@ hessian      : num[0 , 0 ] 
#>   .. .. ..@ itemtrace    : num[0 , 0 ] 
#>   .. .. ..@ lbound       : num(0) 
#>   .. .. ..@ ubound       : num(0) 
#>   .. .. ..@ any.prior    : logi(0) 
#>   .. .. ..@ prior.type   : int(0) 
#>   .. .. ..@ prior_1      : num(0) 
#>   .. .. ..@ prior_2      : num(0) 
#>   ..$ :Formal class 'dich' [package "mirt"] with 23 slots
#>   .. .. ..@ par          : num [1:4] 0.683 1.5 -999 999
#>   .. .. ..@ SEpar        : num(0) 
#>   .. .. ..@ parnames     : chr(0) 
#>   .. .. ..@ est          : logi(0) 
#>   .. .. ..@ dps          :function ()  
#>   .. .. ..@ dps2         :function ()  
#>   .. .. ..@ constr       : logi(0) 
#>   .. .. ..@ itemclass    : int(0) 
#>   .. .. ..@ parnum       : num(0) 
#>   .. .. ..@ nfact        : int 1
#>   .. .. ..@ nfixedeffects: num(0) 
#>   .. .. ..@ fixed.design : num[0 , 0 ] 
#>   .. .. ..@ dat          : num[0 , 0 ] 
#>   .. .. ..@ ncat         : int 2
#>   .. .. ..@ gradient     : num(0) 
#>   .. .. ..@ hessian      : num[0 , 0 ] 
#>   .. .. ..@ itemtrace    : num[0 , 0 ] 
#>   .. .. ..@ lbound       : num(0) 
#>   .. .. ..@ ubound       : num(0) 
#>   .. .. ..@ any.prior    : logi(0) 
#>   .. .. ..@ prior.type   : int(0) 
#>   .. .. ..@ prior_1      : num(0) 
#>   .. .. ..@ prior_2      : num(0) 
#>   ..$ :Formal class 'dich' [package "mirt"] with 23 slots
#>   .. .. ..@ par          : num [1:4] 0.887 0 -999 999
#>   .. .. ..@ SEpar        : num(0) 
#>   .. .. ..@ parnames     : chr(0) 
#>   .. .. ..@ est          : logi(0) 
#>   .. .. ..@ dps          :function ()  
#>   .. .. ..@ dps2         :function ()  
#>   .. .. ..@ constr       : logi(0) 
#>   .. .. ..@ itemclass    : int(0) 
#>   .. .. ..@ parnum       : num(0) 
#>   .. .. ..@ nfact        : int 1
#>   .. .. ..@ nfixedeffects: num(0) 
#>   .. .. ..@ fixed.design : num[0 , 0 ] 
#>   .. .. ..@ dat          : num[0 , 0 ] 
#>   .. .. ..@ ncat         : int 2
#>   .. .. ..@ gradient     : num(0) 
#>   .. .. ..@ hessian      : num[0 , 0 ] 
#>   .. .. ..@ itemtrace    : num[0 , 0 ] 
#>   .. .. ..@ lbound       : num(0) 
#>   .. .. ..@ ubound       : num(0) 
#>   .. .. ..@ any.prior    : logi(0) 
#>   .. .. ..@ prior.type   : int(0) 
#>   .. .. ..@ prior_1      : num(0) 
#>   .. .. ..@ prior_2      : num(0) 
#>   ..$ :Formal class 'nestlogit' [package "mirt"] with 24 slots
#>   .. .. ..@ correctcat   : int 1
#>   .. .. ..@ par          : num [1:10] 0.825 1 -999 999 0 ...
#>   .. .. ..@ SEpar        : num(0) 
#>   .. .. ..@ parnames     : chr(0) 
#>   .. .. ..@ est          : logi(0) 
#>   .. .. ..@ dps          :function ()  
#>   .. .. ..@ dps2         :function ()  
#>   .. .. ..@ constr       : logi(0) 
#>   .. .. ..@ itemclass    : int(0) 
#>   .. .. ..@ parnum       : num(0) 
#>   .. .. ..@ nfact        : int 1
#>   .. .. ..@ nfixedeffects: num(0) 
#>   .. .. ..@ fixed.design : num[0 , 0 ] 
#>   .. .. ..@ dat          : num[0 , 0 ] 
#>   .. .. ..@ ncat         : int 4
#>   .. .. ..@ gradient     : num(0) 
#>   .. .. ..@ hessian      : num[0 , 0 ] 
#>   .. .. ..@ itemtrace    : num[0 , 0 ] 
#>   .. .. ..@ lbound       : num(0) 
#>   .. .. ..@ ubound       : num(0) 
#>   .. .. ..@ any.prior    : logi(0) 
#>   .. .. ..@ prior.type   : int(0) 
#>   .. .. ..@ prior_1      : num(0) 
#>   .. .. ..@ prior_2      : num(0) 
#>  $ data       : num [1:2000, 1:4] 1 1 1 0 0 1 0 0 0 0 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : NULL
#>   .. ..$ : chr [1:4] "Item_1" "Item_2" "Item_3" "Item_4"
#>  $ Theta      : num [1:2000, 1] 2.522 0.674 -1.092 1.079 1.046 ...

# generate dataset from converged model
mod <- mirt(Science, 1, itemtype = c(rep('gpcm', 3), 'nominal'))
sim <- simdata(model=mod, N=1000)
head(sim)
#>      Comfort Work Future Benefit
#> [1,]       3    3      3       1
#> [2,]       3    3      3       4
#> [3,]       3    3      2       3
#> [4,]       3    3      3       2
#> [5,]       2    2      2       1
#> [6,]       3    2      4       3

Theta <- matrix(rnorm(100))
sim <- simdata(model=mod, Theta=Theta)
head(sim)
#>      Comfort Work Future Benefit
#> [1,]       3    3      2       2
#> [2,]       3    1      3       4
#> [3,]       4    3      4       2
#> [4,]       4    4      4       4
#> [5,]       4    3      4       4
#> [6,]       2    3      2       1

# alternatively, define a suitable object with functions from the mirtCAT package
# help(generate.mirt_object)
library(mirtCAT)
#> Loading required package: shiny

nitems <- 50
a1 <- rlnorm(nitems, .2,.2)
d <- rnorm(nitems)
g <- rbeta(nitems, 20, 80)
pars <- data.frame(a1=a1, d=d, g=g)
head(pars)
#>         a1          d         g
#> 1 1.123066 -0.3940475 0.2317602
#> 2 1.186386 -0.8565929 0.1500817
#> 3 1.330494 -1.0147977 0.2510944
#> 4 1.871803  0.3171636 0.2254068
#> 5 1.478524  0.9888122 0.2000665
#> 6 1.005544  0.1159062 0.2037687

obj <- generate.mirt_object(pars, '3PL')
#> Warning: The 'name' column of mod2values() and pars = 'values' objects has been renamed to 'parname'. Please use 'parname' instead; the 'name' alias will be removed in a future version of mirt. This warning is shown once per session.
dat <- simdata(N=200, model=obj)

#### 10 item GGUMs test with 4 categories each
a <- rlnorm(10, .2, .2)
b <- rnorm(10) #passed to d= input, but used as the b parameters
diffs <- t(apply(matrix(runif(10*3, .3, 1), 10), 1, cumsum))
t <- -(diffs - rowMeans(diffs))

dat <- simdata(a, b, 1000, 'ggum', t=t)
apply(dat, 2, table)
#>   Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> 0    613    641    509    471    450    552    372    721    595     401
#> 1    237    257    280    305    318    280    361    191    264     334
#> 2    115     80    165    180    182    127    214     70    105     204
#> 3     35     22     46     44     50     41     53     18     36      61
# mod <- mirt(dat, 1, 'ggum')
# coef(mod)

### 10 items with the hyperbolic cosine model with differing category lengths
a <- matrix(1, 10)
d <- rnorm(10)
rho <- matrix(1:2, nrow=10, ncol=2, byrow=TRUE)
rho[1:2,2] <- NA   # first two items have K=2 categories

dat <- simdata(a, d, 1000, 'hcm', rho=rho)
itemstats(dat)
#> $overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000     10.163    2.695     0.141 0.126      2.52  0.016 0.119
#> 
#> $itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 2 0.438 0.496     0.032 0.025       0.120
#> Item_2  1000 2 0.483 0.500     0.081 0.044       0.101
#> Item_3  1000 3 0.846 0.877    -0.143 0.150       0.235
#> Item_4  1000 3 1.349 0.814     0.133 0.038       0.053
#> Item_5  1000 3 1.023 0.887     0.030 0.136       0.122
#> Item_6  1000 3 1.209 0.870    -0.048 0.089       0.174
#> Item_7  1000 3 1.313 0.835     0.104 0.034       0.071
#> Item_8  1000 3 1.047 0.900     0.047 0.155       0.110
#> Item_9  1000 3 1.148 0.876     0.109 0.106       0.066
#> Item_10 1000 3 1.307 0.835     0.112 0.023       0.066
#> 
# mod <- mirt(dat, 1, 'hcm')
# list(est=coef(mod, simplify=TRUE)$items, pop=cbind(a, d, log(rho)))


### Itemtypes with additional parameters can be supplied via par.list, using the
# same parameter order and scale as coef(mod)
nitems <- 10
par.list <- lapply(1:nitems, function(i)
   c(a1 = rlnorm(1, .2, .2), d = rnorm(1), g = .1, u = .95, logS = log(1.5)))
dat <- simdata(par.list=par.list, N=1000, itemtype='5PL')

# par.list also mixes with the standard inputs (NULL elements use a, d, etc)
a <- matrix(rlnorm(5, .2, .2))
d <- matrix(rnorm(5))
pl <- list(NULL, NULL, NULL, NULL, c(a1 = 1, d = -.5, g = .2, u = 1, logS = log(2)))
dat <- simdata(a, d, N=1000, itemtype = c(rep('2PL', 4), '5PL'), par.list=pl)

# simulate from the coefficients of a fitted model (here, a monotonic polynomial model)
mod <- mirt(Science, 1, itemtype = 'monopoly')
cfs <- coef(mod)
pl <- lapply(1:4, function(i) cfs[[i]]['par', ])
dat <- simdata(par.list=pl, N=1000, itemtype='monopoly')

### Thissen-Steinberg (1984) multiple-choice model with 4 options, option 3 keyed
nominal <- matrix(c(-1, -.5, -.25, 4, -.5), 5, 5, byrow=TRUE)
d <- matrix(c(0, .5, -.5, 1, 0), 5, 5, byrow=TRUE)
dat <- simdata(matrix(1, 5), d, 1000, 'mcm', nominal=nominal)
# mod <- mirt(dat, 1, 'mcm', key=rep(3, 5))

######
# prob.list example

# custom probability function that returns a matrix
fun <- function(a, b, theta){
    P <- 1 / (1 + exp(-a * (theta-b)))
    cbind(1-P, P)
}

set.seed(1)
theta <- matrix(rnorm(100))
prob.list <- list()
nitems <- 5
a <- rlnorm(nitems, .2, .2); b <- rnorm(nitems, 0, 1/2)
for(i in 1:nitems) prob.list[[i]] <- fun(a[i], b[i], theta)
str(prob.list)
#> List of 5
#>  $ : num [1:100, 1:2] 0.836 0.68 0.865 0.317 0.645 ...
#>  $ : num [1:100, 1:2] 0.771 0.554 0.813 0.179 0.509 ...
#>  $ : num [1:100, 1:2] 0.75 0.569 0.788 0.239 0.532 ...
#>  $ : num [1:100, 1:2] 0.737 0.503 0.785 0.146 0.457 ...
#>  $ : num [1:100, 1:2] 0.828 0.669 0.858 0.308 0.634 ...

dat <- simdata(prob.list=prob.list)
head(dat)
#>      Item_1 Item_2 Item_3 Item_4 Item_5
#> [1,]      0      0      0      1      1
#> [2,]      0      0      0      1      0
#> [3,]      0      0      0      0      0
#> [4,]      1      1      0      0      0
#> [5,]      1      1      0      0      0
#> [6,]      0      1      0      1      0

# prob.list input is useful when defining custom items as well
name <- 'old2PL'
par <- c(a = .5, b = -2)
est <- c(TRUE, TRUE)
P.old2PL <- function(par,Theta, ncat){
     a <- par[1]
     b <- par[2]
     P1 <- 1 / (1 + exp(-1*a*(Theta - b)))
     cbind(1-P1, P1)
}

x <- createItem(name, par=par, est=est, P=P.old2PL)

prob.list[[1]] <- x@P(x@par, theta)


# }
```
