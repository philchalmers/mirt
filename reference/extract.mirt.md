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

- K:

  an integer vector indicating the number of response categories for
  each item

- mins:

  an integer vector indicating the lowest category of each item in the
  input `data`

- model:

  input model syntax

- method:

  estimation method used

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

  analogous to `tabdatafull`, but for the raw input data instead of the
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

- constrain:

  a list of item parameter constraints to indicate which item parameters
  were equal during estimation

- Prior:

  prior density distribution for the latent traits

- thetaPosterior:

  posterior distribution for latent traits when using EM algorithm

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

# }
```
