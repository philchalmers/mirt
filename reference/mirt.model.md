# Specify the structure of a model

Defines which items measure which latent traits, along with other
features such as correlated factors, equality constraints, prior
distributions, and starting values. The model is written as text using a
simple syntax. This text can be passed directly to the `model` argument
in functions such as
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md), in
which case `mirt.model` does not need to be called.

## Usage

``` r
mirt.model(
  input = NULL,
  itemnames = NULL,
  file = "",
  COV = NULL,
  quiet = TRUE,
  ...
)
```

## Arguments

- input:

  the model definition. Can either be a string containing the model
  syntax, or a Q-matrix, i.e., a `matrix` with one row per item and one
  column per factor, containing integer or logical values that indicate
  which factors each item measures. When using a Q-matrix the covariance
  terms can be specified with the `COV` input

- itemnames:

  a character vector or factor indicating the item names. If a
  data.frame or matrix object is supplied the names will be extracted
  using `colnames(itemnames)`. Supplying this input allows the syntax to
  be specified with the raw item names rather than item locations

- file:

  name of an external file that contains the model syntax

- COV:

  a symmetric, logical matrix used to declare which covariance terms are
  estimated

- quiet:

  logical argument passed to
  [`scan()`](https://rdrr.io/r/base/scan.html) to suppress console read
  message

- ...:

  additional arguments for [`scan()`](https://rdrr.io/r/base/scan.html)

## Value

Returns a model specification object to be used in
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
[`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md),
[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
or
[`mixedmirt`](https://philchalmers.github.io/mirt/reference/mixedmirt.md).
The `x` element contains the syntax, one row per declaration, and the
`entries` element contains, for each bracketed keyword row, a list with
the matched arguments of every entry (`NULL` for the other rows)

## Details

Each line in the syntax has a name on the left and a definition on the
right. A latent trait (factor) is defined by listing the items that
measure it, separated by commas, or by - to indicate a range of items.
For example, the following defines a model with three factors:


    G = 1-10
    F = 1-5
    A = 6-10

Slopes are named according to the order in which the factors are
defined. Here, the slopes for `G` are called `a1`, those for `F` are
`a2`, and those for `A` are `a3`. The same principle applies to the
[`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md)
function, where the slopes for the specific factors come after those for
the general factors. Items are referred to by their location in the
data, or by their names if the `itemnames` argument is supplied.

Products between factors are specified by enclosing the left hand term
within brackets (e.g., `(F1*F1) = 1-5` creates a quadratic effect for
`F1`). All other features of the model are defined with the keywords
below. Of these, `COV`, `MEAN`, `CONSTRAIN`, and `PRIOR` are the most
commonly used.

If `input` is omitted then the syntax is read from the console, where a
blank line completes the definition.

## Keywords

- COV:

  Specify the relationship between the latent factors. Estimating a
  correlation between factors is declared by joining the two factors
  with an asterisk (e.g., F1\*F2), or with an asterisk between three or
  more factors to estimate all the possible correlations (e.g.,
  F1\*F2\*F3). Specifications with the same factor (e.g., F1\*F1) will
  free the variance of said factor instead

- MEAN:

  A comma separated list specifying which latent factor means to freely
  estimate. E.g., `MEAN = F1, F2` will free the latent means for factors
  F1 and F2

- CONSTRAIN:

  A bracketed, comma separated list specifying equality constraints
  between items. The input format is
  `CONSTRAIN = (items, ..., parameterName(s)), (items, ..., parameterName)`.

  For example, in a single group 10-item dichotomous tests, using the
  default 2PL model, the first and last 5 item slopes (a1) can be
  constrained to be equal by using `CONSTRAIN = (1-5, a1), (6-10, a1)`,
  or some combination such as `CONSTRAIN = (1-3,4,5,a1), (6,7,8-10,a1)`.

  When constraining parameters to be equal across items with different
  parameter names, a balanced bracketed vector must be supplied. E.g.,
  setting the first slope for item 1 equal to the second slope in item 3
  would be `CONSTRAIN = (1, 3, a1, a2)`

- CONSTRAINB:

  A bracketed, comma separated list specifying equality constraints
  between groups. The input format is
  `CONSTRAINB = (items, ..., parameterName), (items, ..., parameterName)`.

  For example, in a two group 10-item dichotomous tests, using the
  default 2PL model, the first 5 item slopes (a1) can be constrained to
  be equal across both groups by using `CONSTRAINB = (1-5, a1)`, or some
  combination such as `CONSTRAINB = (1-3,4,5,a1)`

- PRIOR:

  A bracketed, comma separated list specifying prior parameter
  distributions. The input format is
  `PRIOR = (items, ..., parameterName, priorType, val1, val2), (items, ..., parameterName, priorType, val1, val2)`,
  or with named arguments
  `PRIOR = (items=..., parname=..., prior=norm, mean=..., sd=...)`. For
  example, in a single group 10-item dichotomous tests, using the
  default 2PL model, defining a normal prior of N(0,2) for the first 5
  item intercepts (d) can be defined by `PRIOR = (1-5, d, norm, 0, 2)`

  Priors only apply to parameters that are freely estimated. If some of
  the listed items have the parameter fixed then these are skipped, and
  keep their fixed values

  Currently supported priors are of the form: `(items, norm, mean, sd)`
  for the normal/Gaussian, `(items, lnorm, log_mean, log_sd)` for
  log-normal, `(items, beta, alpha, beta)` for beta, and
  `(items, expbeta, alpha, beta)` for the beta distribution after
  applying the function
  [`plogis`](https://rdrr.io/r/stats/Logistic.html) to the input value
  (note, this is specifically for applying a beta prior to the
  lower-bound parameters in 3/4PL models). Note that the beta prior
  specification focuses on the mode of the beta distribution centered
  around the value \\\frac{\alpha}{(\alpha + \beta)}\\ rather than the
  mean; for the mean of the beta distribution specify `alpha + 1` and
  `beta + 1` instead

  For the `norm` and `lnorm` priors the mean and SD values may also be
  names (beginning with a letter), such as
  `PRIOR = (1-20, a1, lnorm, mu_a, sd_a)`. Each name is a hyperparameter
  that is estimated with the model, and must be declared in `HYPER` (see
  below). The same name used in several entries, items, or groups refers
  to one shared hyperparameter

- HYPER:

  A bracketed, comma separated list declaring the hyperparameters used
  by hierarchical priors in `PRIOR`, along with their hyperpriors. The
  input format is `HYPER = (name, priorType, val1, val2)` or, with named
  arguments, `HYPER = (name=..., prior=..., ...)`. Supported hyperpriors
  are `none` (flat; no values), `norm` with arguments `mean, sd` (for
  hyperparameters used as prior means), and `invgamma` with arguments
  `shape, scale`, an inverse-gamma distribution on the squared SD (for
  hyperparameters used as prior SDs). For example,

  `PRIOR = (items=1-20, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a)`

  `HYPER = (name=mu_a, prior=norm, mean=0, sd=1), (name=sd_a, prior=none)`

  shrinks the log-slopes toward a common estimated mean, with an
  estimated spread. `HYPER` applies to all groups, and cannot be given
  group brackets; group-specific hyperparameters are obtained by using
  different names in group-specific `PRIOR [group] = ...` entries. See
  the section on hierarchical priors below for further details.

  Hierarchical priors can be combined with equality constraints (e.g.,
  `CONSTRAIN`, `CONSTRAINB`, or `invariance` in
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)).
  Parameters that are constrained to be equal count as one parameter,
  and so have one prior

- LBOUND:

  A bracketed, comma separated list specifying lower bounds for
  estimated parameters (used in optimizers such as `L-BFGS-B` and
  `nlminb`). The input format is
  `LBOUND = (items, ..., parameterName, value), (items, ..., parameterName, value)`.

  For example, in a single group 10-item dichotomous tests, using the
  3PL model and setting lower bounds for the 'g' parameters for the
  first 5 items to 0.2 is accomplished with `LBOUND = (1-5, g, 0.2)`

- UBOUND:

  same as LBOUND, but specifying upper bounds in estimated parameters

- START:

  A bracketed, comma separated list specifying the starting values for
  individual parameters. The input is of the form
  `(items, ..., parameterName, value)`. For instance, setting the 10th
  and 12th to 15th item slope parameters (a1) to 1.0 is specified with
  `START = (10, 12-15, a1, 1.0)`

  For more control of the starting values pass the argument
  `pars = 'values'` through whatever estimation function is being used

- FIXED:

  A bracketed, comma separated list specifying which parameters should
  be fixed at their starting values (i.e., not freely estimated). The
  input is of the form `(items, ..., parameterName)`. For instance,
  fixing the 10th and 12th to 15th item slope parameters (a1) is
  accomplished with `FIXED = (10, 12-15, a1)`

  For more control of the estimated values pass the argument
  `pars = 'values'` through whatever estimation function is being used

- FREE:

  Equivalent to the `FIXED` input, except that parameters are freely
  estimated instead of fixed at their starting value

- NEXPLORE:

  Number of exploratory factors to extract. Usually this is not required
  because passing a numeric value to the `model` argument in the
  estimation function will generate an exploratory factor analysis
  model, however if different start values, priors, lower and upper
  bounds, etc, are desired then this input can be used

## Keywords for specific groups

In multiple-group models the keywords
`CONSTRAIN, CONSTRAINB, PRIOR, FIXED, FREE, START, UBOUND, LBOUND` apply
to all groups by default. To apply them to specific groups only, include
the group names in square brackets before the = sign, separated by
commas. For example, the following constrains the slopes of five items
to be equal in the group called "male", and then in both the "male" and
"female" groups:

`CONSTRAIN [male] = (1-5, a1)`

`CONSTRAIN [male, female] = (1-5, a1)`

Groups can also be excluded using the `-` operator. For example, this
applies between-group constraints to all groups except "Group2" and
"Group3":

`CONSTRAINB [-Group2, -Group3] = (1-5, a1)`

Finally, use `GROUP` in place of the items to refer to the parameters of
the latent trait distribution, such as its means and variances. For
example, to set the starting value of the variance parameter (`COV_11`)
to 1.5:

`START = (GROUP, COV_11, 1.5)`

## Named arguments

Each entry of the bracketed keywords
(`CONSTRAIN, CONSTRAINB, START, LBOUND, UBOUND, FIXED, FREE, PRIOR, HYPER`)
may also be written with named arguments, which are matched the same way
R matches the arguments of a function call. For example, the following
are equivalent:

`PRIOR = (1-10, a1, norm, 0, 1)`

`PRIOR = (items=1-10, parname=a1, prior=norm, mean=0, sd=1)`

`PRIOR = (prior=norm, sd=1, mean=0, items=1-10, parname=a1)`

`PRIOR = (1-10, a1, norm, sd=1, mean=0)`

The arguments of each keyword, in positional order, are

- `CONSTRAIN`, `CONSTRAINB`, `FIXED`, `FREE`:

  `items, parname`

- `START`, `LBOUND`, `UBOUND`:

  `items, parname, value`

- `PRIOR`:

  `items, parname, prior`, followed by the arguments of the chosen
  prior: `mean, sd` for `prior=norm`, `meanlog, sdlog` for
  `prior=lnorm`, and `alpha, beta` for `prior=beta` and `prior=expbeta`
  (`alpha` and `beta` are the `shape1` and `shape2` arguments of
  [`dbeta`](https://rdrr.io/r/stats/Beta.html))

- `HYPER`:

  `name, prior`, followed by the arguments of the chosen hyperprior:
  none for `prior=none`, `mean, sd` for `prior=norm`, and `shape, scale`
  for `prior=invgamma`

Arguments are matched by exact name first, then by unique partial name
(e.g., `par=a1` or `s=1` for `sd`), and any remaining unnamed values
fill the unmatched arguments from left to right. An exact name is never
treated as a partial match of a different argument (`sd` never matches
`sdlog`), and a partial name that could refer to more than one argument
(e.g., `p`, which could be `parname` or `prior`) is an error. Unknown,
repeated, missing, or surplus arguments are also errors, which are
reported when `mirt.model()` is called. A missing or extra bracket at
the start or end of a definition, such as `CONSTRAIN = (1-5, a1`, is
corrected with a warning when the meaning is clear.

When an entry contains no named arguments the original positional form
is used, in which the leading values form a list of any length of items
(e.g., `(1-3, 5, 6, a1)`). When names are used, `items` is a single
value, so several item specifications must be combined with
[`c()`](https://rdrr.io/r/base/c.html), as in
`CONSTRAIN = (items=c(1-3, 5, 6), parname=a1)`. Likewise,
`CONSTRAIN = (items=c(1, 3), parname=c(a1, a2))` constrains the first
slope of item 1 to equal the second slope of item 3. Item names, ranges,
and the `GROUP` keyword can be used as item specifications in either
form.

## Hierarchical priors

Hierarchical priors, declared with `HYPER`, are available with the
EM-based estimation methods (`method = 'EM', 'QMCEM', 'MCEM', 'AQEM'`).
Instead of choosing the mean and SD of a prior yourself, these are
estimated from the data, so that the parameters of similar items are
pulled toward a common value.

The estimated hyperparameters are returned in `coef(mod)$HYPER` and
`extract.mirt(mod, 'HYPER')`. They also appear in `pars = 'values'` and
[`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md)
as rows with `item = 'HYPER'` and `class = 'HyperPars'`, where the
starting values, `est`, and hyperpriors may be edited; the item rows
gain the columns `prior_1_hyper` and `prior_2_hyper` naming the linked
hyperparameters (the links themselves are always taken from the model
syntax).

Standard errors of the item parameters treat the final hyperparameter
values as fixed (empirical Bayes plug-in), and are therefore slightly
optimistic; standard errors of the hyperparameters are not computed.
Estimated hyperparameters count as estimated parameters in the degrees
of freedom and information criteria, and the log-density of the
hyperpriors is included in the reported log-posterior.

Regarding the computations, within each EM cycle the items use the
current hyperparameter values as fixed priors. After each M-step the
prior means are updated to their conditional posterior mode (the
precision-weighted average of the linked parameters, on the log scale
for `lnorm`), and the prior SDs with the marginal (empirical Bayes) EM
update \$\$\hat\sigma^2 = \frac{\sum_k \[(z_k - \mu_k)^2 + V_k\] +
2\beta}{K + 2\alpha + 2},\$\$ where \\z_k\\ are the \\K\\ linked
parameters, \\V_k\\ their posterior variances obtained from the item
Hessians, and \\\alpha, \beta\\ the shape and scale of an inverse-gamma
hyperprior (\\\alpha = -1, \beta = 0\\ for `none`). The joint posterior
mode is not used for the SDs because it is at 0. When the linked
parameters vary no more than their sampling error suggests, the marginal
estimate of an SD is itself 0; a warning is then given, and fixing the
SD or using an `invgamma` hyperprior is recommended.

Parameters that are constrained to be equal enter these updates once, as
a single \\z_k\\, where \\V_k\\ uses the information from all of the
items involved. If their priors in `PRIOR` differ, such as when groups
have their own hyperparameters, then the prior of the first parameter in
the constraint that has one is used.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com> and Alexander Robitzsch

## Examples

``` r

# \donttest{

# interactively through the console (not run)
#model <- mirt.model()
#  F1 = 1,2,3,4-10
#  F2 = 10-20
#  (F1*F2) = 1,2,3,4-10
#  COV = F1*F2


# Or alternatively with a string input
s <- 'F1 = 1,2,3,4-10
      F2 = 10-20
      (F1*F2) = 1,2,3,4-10
      COV = F1*F2'
model <- mirt.model(s)

# strings can also be passed to the estimation functions directly,
#   which silently calls mirt.model(). E.g., using the string above:
# mod <- mirt(data, s)


# Q-matrix specification
Q <- matrix(c(1,1,1,0,0,0,0,0,0,1,1,1), ncol=2, dimnames = list(NULL, c('Factor1', 'Factor2')))
COV <- matrix(c(FALSE, TRUE, TRUE, FALSE), 2)
model <- mirt.model(Q, COV=COV)

## constrain various items slopes and all intercepts in single group model to be equal,
#   and use a log-normal prior for all the slopes
s <- 'F = 1-10
      CONSTRAIN = (1-3, 5, 6, a1), (1-10, d)
      PRIOR = (1-10, a1, lnorm, .2, .2)'
model <- mirt.model(s)

# equivalent specification using named arguments
s <- 'F = 1-10
      CONSTRAIN = (items=c(1-3, 5, 6), parname=a1), (items=1-10, parname=d)
      PRIOR = (items=1-10, parname=a1, prior=lnorm, meanlog=.2, sdlog=.2)'
model <- mirt.model(s)
model           # syntax and the matched arguments of each entry
#>      Type        Parameters                                               
#> [1,] "F"         "1-10"                                                   
#> [2,] "CONSTRAIN" "(items=c(1-3,5,6),parname=a1),(items=1-10,parname=d)"   
#> [3,] "PRIOR"     "(items=1-10,parname=a1,prior=lnorm,meanlog=.2,sdlog=.2)"
#> 
#> Parsed keyword entries:
#>   CONSTRAIN: (items=c(1-3, 5, 6), parname=a1)
#>   CONSTRAIN: (items=1-10, parname=d)
#>   PRIOR: (items=1-10, parname=a1, prior=lnorm, meanlog=.2, sdlog=.2)
model$entries   # matched arguments as a list
#> $F
#> NULL
#> 
#> $CONSTRAIN
#> $CONSTRAIN[[1]]
#> $CONSTRAIN[[1]]$items
#> [1] "1-3" "5"   "6"  
#> 
#> $CONSTRAIN[[1]]$parname
#> [1] "a1"
#> 
#> 
#> $CONSTRAIN[[2]]
#> $CONSTRAIN[[2]]$items
#> [1] "1-10"
#> 
#> $CONSTRAIN[[2]]$parname
#> [1] "d"
#> 
#> 
#> 
#> $PRIOR
#> $PRIOR[[1]]
#> $PRIOR[[1]]$items
#> [1] "1-10"
#> 
#> $PRIOR[[1]]$parname
#> [1] "a1"
#> 
#> $PRIOR[[1]]$prior
#> [1] "lnorm"
#> 
#> $PRIOR[[1]]$meanlog
#> [1] ".2"
#> 
#> $PRIOR[[1]]$sdlog
#> [1] ".2"
#> 
#> 
#> 

## hierarchical priors: slopes shrink toward an estimated mean with an estimated SD,
#  and the intercepts likewise
s <- 'F = 1-10
      PRIOR = (items=1-10, parname=a1, prior=lnorm, meanlog=mu_a, sdlog=sd_a),
              (items=1-10, parname=d,  prior=norm,  mean=mu_d,    sd=sd_d)
      HYPER = (name=mu_a, prior=norm, mean=0, sd=1),
              (name=sd_a, prior=none), (name=mu_d, prior=none), (name=sd_d, prior=none)'
model <- mirt.model(s)
# mod <- mirt(dat, model)
# coef(mod)$HYPER


## constrain various items slopes and intercepts across groups for use in multipleGroup(),
#  and constrain first two slopes within 'group1' to be equal
s <- 'F = 1-10
      CONSTRAIN = (1-2, a1)
      CONSTRAINB = (1-3, 5, 6, a1), (1-10, d)'
model <- mirt.model(s)


## specify model using raw item names
data(data.read, package = 'sirt')
dat <- data.read

# syntax with variable names
mirtsyn2 <- "
       F1 = A1,B2,B3,C4
       F2 = A1-A4,C2,C4
       MEAN = F1
       COV = F1*F1, F1*F2
       CONSTRAIN=(A2-A4,a2),(A3,C2,d)
       PRIOR = (C3,A2-A4,a2,lnorm, .2, .2),(B3,d,norm,0,.0001)"
# create a mirt model
mirtmodel <- mirt.model(mirtsyn2, itemnames=dat)
# or equivalently:
# mirtmodel <- mirt.model(mirtsyn2, itemnames=colnames(dat))

# mod <- mirt(dat , mirtmodel)

# using sprintf() to functionally fill in information (useful for long tests
# or more complex specifications)
nitems <- 100
s <- sprintf('F = 1-%i
      CONSTRAIN = (%s, a1)
      CONSTRAINB = (%s, a1), (1-%i, d)',
      nitems, "1,2,4,50,100",
      paste0(1:45, collapse=','),
      nitems)
cat(s)
#> F = 1-100
#>       CONSTRAIN = (1,2,4,50,100, a1)
#>       CONSTRAINB = (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45, a1), (1-100, d)
model <- mirt.model(s)

    # }
```
