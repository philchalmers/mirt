# Extract information from estimated models

Extracts a specific piece of information from a fitted model, such as
its log-likelihood, fit statistics, estimates, or the data that were
used. Give the name of the element of interest in the `what` argument.

## Usage

``` r
extract.mirt(x, what, item = 1, ...)
```

## Arguments

- x:

  mirt model of class 'SingleGroupClass', 'MultipleGroupClass',
  'MixedClass', 'DiscreteClass', or 'MixtureClass'

- what:

  a character string indicating what to extract (see above)

- item:

  if necessary, which item to extract information from. Defaults to 1 if
  not specified

- ...:

  additional arguments to pass to
  [`summary()`](https://rdrr.io/r/base/summary.html) (e.g., for
  different factor rotations)

## Details

The elements which can be extracted include:

- logLik:

  observed log-likelihood

- logPrior:

  log term contributed by prior parameter distributions

- logPost:

  log-posterior of the estimates (the sum of `logLik` and `logPrior`)

- SElogLik:

  Monte Carlo standard error of `logLik`. This is 0 when the
  log-likelihood was not approximated by simulation

- G2:

  goodness of fit statistic

- df:

  degrees of freedom

- p:

  p-value for G2 statistic

- RMSEA:

  root mean-square error of approximation based on G2

- CFI:

  comparative fit index

- TLI:

  Tucker-Lewis index

- AIC:

  Akaike information criterion

- BIC:

  Bayesian information criterion

- SABIC:

  sample size adjusted BIC

- HQ:

  Hannan-Quinn information criterion

- LLhistory:

  log-likelihood at each EM iteration

- tabdata:

  a tabular version of the raw response data input. Frequencies are
  stored in `freq`

- freq:

  frequencies associated with `tabdata`

- N:

  number of rows of the response data used in the estimation (see
  `rowID`)

- K:

  an integer vector indicating the number of response categories for
  each item

- mins:

  an integer vector indicating the lowest category of each item in the
  input `data`

- model:

  input model syntax

- Call:

  the function call used to fit the model

- method:

  estimation method used

- optimizer:

  name of the optimizer used in the M-step

- accelerate:

  type of acceleration used with the EM algorithm

- TOL:

  convergence tolerance used

- NCYCLES:

  maximum number of iterations allowed (see `iterations` for the number
  used)

- SE.type:

  method used to compute the parameter covariance matrix, or `NULL` when
  standard errors were not requested

- technical:

  list of the `technical` settings used

- itemtype:

  a vector of item types for each respective item (e.g., 'graded',
  '2PL', etc)

- itemnames:

  a vector of item names from the input data

- factorNames:

  a vector of factor names from the model definition

- rowID:

  an integer vector indicating all valid row numbers used in the model
  estimation (when all cases are used this will be `1:nrow(data)`)

- data:

  raw input data of item responses

- covdata:

  the input data used as covariates

- tabdatalong:

  similar to `tabdata`, however the responses have been transformed into
  dummy coded variables

- fulldatalong:

  analogous to `tabdatalong`, but for the raw input data instead of the
  tabulated frequencies

- EMhistory:

  if saved, extract the EM iteration history

- F:

  unrotated factor loadings matrix

- Frot:

  rotated factor loadings matrix

- exp_resp:

  expected probability of the unique response patterns

- survey.weights:

  if supplied, the vector of survey weights used during estimation (NULL
  if missing). Sampling weights are returned after rescaling them to sum
  to the number of cases

- survey.weights.type:

  how the survey weights were used, either 'frequency' or 'sampling'

- survey.strata:

  if supplied, the strata of the survey design

- survey.clusters:

  if supplied, the clusters of the survey design

- converged:

  a logical value indicating whether the estimation converged

- iterations:

  number of iterations used in the estimation

- nestpars:

  number of freely estimated parameters

- HYPER:

  named vector of the hyperparameter values of hierarchical priors
  (`HYPER` in
  [`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)),
  or `NULL` when none were used

- parvec:

  vector containing the freely estimated parameters

- vcov:

  covariance matrix of the parameter estimates (associated with
  `parvec`)

- condnum:

  the condition number of the Hessian (if computed), where very large
  values can indicate an unstable solution. Otherwise NA

- means:

  latent trait means. For models with latent regression effects these do
  not include the regression effects (see `lr.betas`). As with `cov`,
  models with several groups return a list with one element per group,
  exploratory models return the unrotated solution, and `NULL` is
  returned when the latent density has no such parameters (e.g., latent
  class models and densities from
  [`createGroup`](https://philchalmers.github.io/mirt/reference/createGroup.md))

- cov:

  latent trait covariance matrix (see `means`)

- lr.betas:

  matrix of latent regression coefficients, or `NULL` if there are none

- constrain:

  a list of item parameter constraints to indicate which item parameters
  were equal during estimation

- Prior:

  prior density distribution for the latent traits

- thetaPosterior:

  posterior distribution for latent traits when using EM algorithm

- Theta:

  matrix of quadrature nodes, where each row matches the respective
  element of `Prior`. `NULL` for methods without fixed nodes (e.g.,
  `'MHRM'` and `'MCEM'`). For `method = 'AQEM'` the nodes differ between
  response patterns

- quadpts:

  number of quadrature nodes per dimension (`NaN` if not applicable)

- theta_lim:

  range of the quadrature nodes

- key:

  if supplied, the data scoring key

- nfact:

  number of latent traits/factors

- nitems:

  number of items

- ngroups:

  number of groups

- groupNames:

  character vector of unique group names

- group:

  a character vector indicating the group membership

- invariance:

  a character vector indicating `invariance` input from
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)

- secondordertest:

  a logical indicating whether the model passed the second-order test,
  which checks that the estimates are at a (possibly local) maximum of
  the likelihood (see
  [`secondOrderTest`](https://philchalmers.github.io/mirt/reference/secondOrderTest.md))

- SEMconv:

  logical; did the supplemented EM information matrix converge? Will be
  `NA` if not applicable

- time:

  estimation time, broken into different sections

- DIF_coefficients:

  model coefficients stored by
  [`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md), if
  available

The following elements are mainly useful when writing functions or
packages that build on `mirt`. They reflect how the models are stored,
and so are more likely to change between versions. Elements that do not
apply to a model are generally `NULL` or empty.

- pars:

  list of the S4 item objects, followed by the object of the latent
  trait distribution. With several groups this is a list of single-group
  models, one per group (see also
  [`extract.item`](https://philchalmers.github.io/mirt/reference/extract.item.md)
  and
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md))

- itemloc:

  integer vector locating the first column of each item in `tabdatalong`
  and `fulldatalong`, followed by the total number of columns plus 1

- Etable:

  list with the results of the final E-step for each group. The element
  `r1` has the expected number of responses at each quadrature node
  (rows) in each category of the items (columns, in the order of
  `tabdatalong`)

- dentype:

  type of density used for the latent traits

- exploratory:

  logical; is the model exploratory?

- pis:

  estimated class proportions of mixture models

- prodlist:

  list of the factors that form each product term (e.g., `(F1*F2)`)

- bfactor:

  list with the quantities used by the dimension reduction algorithm of
  [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md)

- nconstrain:

  list of the negative equality constraints

- parprior:

  list of the prior distributions of the parameters

- item_args:

  the `item_args` input

- customItems, customGroup:

  user-defined item types and latent density

- CUSTOM.IND:

  integer vector indicating the items whose response functions are
  evaluated in R

- completely_missing:

  row numbers of the input data that were removed because all responses
  were missing

- itemdesign:

  the `itemdesign` input

- formulas:

  list of the formulas for the fixed, random, and item effects

- nfixedeffects, fixed.design:

  number of fixed effects, and their design matrix, for the item
  selected with `item`

- random, lr.random:

  lists of the S4 random effect objects for the items and for the latent
  traits, respectively (see
  [`mixedmirt`](https://philchalmers.github.io/mirt/reference/mixedmirt.md))

- lrPars, lrformulas:

  S4 object of the latent regression model, and its formulas

- MHcand:

  tuning variance of the Metropolis-Hastings candidate distribution for
  the latent traits (see `MHcand` in the `technical` argument of
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md))

- MHaccept:

  average Metropolis-Hastings acceptance ratio(s)

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md),
[`extract.item`](https://philchalmers.github.io/mirt/reference/extract.item.md),
[`mod2values`](https://philchalmers.github.io/mirt/reference/mod2values.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{
mod <- mirt(Science, 1)

extract.mirt(mod, 'logLik')
#> [1] -1608.869
extract.mirt(mod, 'K')  # unique categories for each item
#> [1] 4 4 4 4

# quadrature nodes and their weights
head(data.frame(extract.mirt(mod, 'Theta'), prior=extract.mirt(mod, 'Prior')[[1]]))
#>   extract.mirt.mod...Theta..        prior
#> 1                       -6.0 1.215177e-09
#> 2                       -5.8 3.954639e-09
#> 3                       -5.6 1.236524e-08
#> 4                       -5.4 3.714724e-08
#> 5                       -5.2 1.072207e-07
#> 6                       -5.0 2.973439e-07

# multiple group model
grp <- rep(c('G1', 'G2'), each = nrow(Science)/2)
mod2 <- multipleGroup(Science, 1, grp)

grp1 <- extract.group(mod2, 1) #extract single group model
extract.mirt(mod2, 'parvec')
#>  [1]  0.8268052  4.8876093  2.5569162 -1.3573639  0.8281166  2.4766670
#>  [7]  0.7021147 -2.1131716  2.9365840  5.5583080  2.2448463 -2.5809965
#> [13]  0.6874844  3.0108876  0.8601516 -1.5498889  1.1955161  4.8900152
#> [19]  2.6929286 -1.5545256  1.7621713  3.6416308  1.1724290 -2.5499919
#> [25]  2.4324587  6.4188351  2.6336467 -1.8297283  1.4875546  3.8081350
#> [31]  1.1473714 -1.8343958
extract.mirt(grp1, 'parvec')
#>  [1]  0.8268052  4.8876093  2.5569162 -1.3573639  0.8281166  2.4766670
#>  [7]  0.7021147 -2.1131716  2.9365840  5.5583080  2.2448463 -2.5809965
#> [13]  0.6874844  3.0108876  0.8601516 -1.5498889
extract.mirt(mod2, 'means')  # one element per group
#> $G1
#> F1 
#>  0 
#> 
#> $G2
#> F1 
#>  0 
#> 

# }
```
