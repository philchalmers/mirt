# Estimate latent trait scores (factor scores, ability estimates)

Estimates each person's position on the latent trait(s), based on their
responses and a fitted model. By default, one row of estimates per
person is returned; standard errors can be added with
`full.scores.SE = TRUE`, and `full.scores = FALSE` returns a summary
table with one row per unique response pattern instead. New response
patterns that were not part of the original data can be scored with
`response.pattern`.

## Usage

``` r
fscores(
  object,
  method = "EAP",
  full.scores = TRUE,
  rotate = "oblimin",
  Target = NULL,
  response.pattern = NULL,
  append_response.pattern = FALSE,
  na.rm = FALSE,
  plausible.draws = 0,
  plausible.type = "normal",
  quadpts = NULL,
  item_weights = rep(1, extract.mirt(object, "nitems")),
  returnER = FALSE,
  T_as_X = FALSE,
  EAPsum.scores = FALSE,
  return.acov = FALSE,
  mean = NULL,
  cov = NULL,
  covdata = NULL,
  verbose = interactive(),
  full.scores.SE = FALSE,
  theta_lim = c(-6, 6),
  MI = 0,
  use_dentype_estimate = FALSE,
  QMC = FALSE,
  QMC.type = "Halton",
  custom_den = NULL,
  custom_theta = NULL,
  expected.info = FALSE,
  min_expected = 1,
  max_theta = 20,
  start = NULL,
  AQ = FALSE,
  ...
)
```

## Arguments

- object:

  a computed model object of class `SingleGroupClass`,
  `MultipleGroupClass`, or `DiscreteClass`

- method:

  how the scores are estimated. Can be:

  - `"EAP"` for the expected a-posteriori (default), which is the
    average of the trait values that are plausible given the responses.
    For models fit using
    [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md)
    this will return the posterior classification probabilities

  - `"MAP"` for the maximum a-posteriori (i.e, Bayes modal), which is
    the single most plausible trait value given the responses

  - `"ML"` for maximum likelihood, which only uses the responses and no
    information about the population. Response patterns with no finite
    ML estimate (e.g., all lowest or all highest categories, after
    accounting for negative slopes) return `-Inf` or `Inf` with `NA`
    standard errors

  - `"WLE"` or `"WML"` for weighted maximum-likelihood estimation (Warm,
    1989), which is similar to ML but less biased. See the section below
    for details

  - `"EAPsum"` for EAP estimates based only on the total (sum) score
    (Thissen et al., 1995), so that everyone with the same total score
    receives the same estimate. `"EAPsum_2.0"` is the equivalent for
    bifactor models In latent regression models these scores do not
    depend on a person's covariates, and are based on the trait
    distribution of the whole sample

  - `"EAP_general"` for EAP estimates of the general factor(s) only, for
    models that were fitted using
    [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md)
    (Gibbons, et al., 2007). This is generally more accurate than
    `'EAP'` for these models because fewer dimensions are required in
    the computations (e.g., only 2 for a bifactor model), and therefore
    more quadrature nodes can be used (see `quadpts` for the defaults)

  - `"plausible"` for a single plausible value for each case. This is
    equivalent to setting `plausible.draws = 1`

  - `"classify"` for the probability of belonging to each latent class
    (only applicable when the input model was of class `MixtureClass`)

- full.scores:

  if `TRUE` (default) return a matrix with one row for each row in the
  original data. If `FALSE`, a summary table with the scores for each
  unique response pattern is returned instead

- rotate:

  rotation to apply before computing the scores. See
  [`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)
  for details. If the object is not an exploratory model then this
  argument is ignored.

  For exploratory mixture models (`dentype = 'mixture-k'`) the factors
  are rotated separately within each latent class. The rotated factors
  in the second, third, ... classes are then reordered and reflected to
  best match the loadings in the first class, and the scores are
  averaged over the classes using each person's class membership
  probabilities. These scores are only meaningful when the classes
  measure similar factors, so compare the loadings with
  [`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)
  first

- Target:

  target rotation; see
  [`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)
  for details

- response.pattern:

  an optional vector, or matrix/data.frame, of new responses to be
  scored using the fitted model. Not supported for `MultipleGroupClass`
  objects; extract the desired group first with
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md)
  and pass that object instead. If all of the column names (or the names
  of the vector) are item names then the columns are matched by name,
  and omitted items are treated as missing; otherwise, the columns must
  be in the same order as the items. Responses that are not categories
  of the fitted model are treated as missing, with a warning. If the
  model was estimated from factors then factors with the same labels can
  be used here

- append_response.pattern:

  logical; should the inputs from `response.pattern` also be appended to
  the factor score output?

- na.rm:

  logical; remove rows with any missing values? This is generally not
  required, as scores can be computed from the observed responses,
  however for the "EAPsum" method this may be necessary to ensure that
  the sum-scores are comparable

- plausible.draws:

  number of plausible values to draw for each person, for use in
  secondary analyses of the latent trait scores. Often used when the
  model contains latent regression predictors (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details), though this is not required. If greater than 1 a list of
  plausible values will be returned

- plausible.type:

  type of plausible values to obtain. Can be either `'normal'` (default)
  to use a normal approximation, or `'MH'` to obtain Metropolis-Hastings
  samples from the posterior (silently passes object to
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
  therefore arguments like `technical` can be supplied to increase the
  number of burn-in draws and discarded samples). For mixture models
  (`dentype = 'mixture-k'`) each draw first samples the latent class,
  and then samples the latent traits within this class, using either the
  normal approximation or Metropolis-Hastings samples. In the latter
  case `technical` may contain `BURNIN`, `MHDRAWS`, and `MHcand`. For
  models with continuous `'crm'` items, `'MH'` instead draws exactly
  from the (unidimensional) posterior using the quadrature grid

- quadpts:

  number of quadrature points to use per dimension. If not specified, a
  suitable value is chosen which decreases as the number of dimensions
  increases (and therefore estimates such as EAP will be less accurate).
  This is determined from the switch statement
  `quadpts <- switch(as.character(nfact), '1'=121, '2'=61, '3'=31, '4'=19, '5'=11, '6'=7, 5)`

- item_weights:

  a vector of weights that make some items count more, or less, towards
  the scores. Default is a vector of 1's, indicating that all the items
  receive the same weight

- returnER:

  logical; return the empirical reliability (also known as marginal
  reliability) of the scores instead? See
  [`empirical_rxx`](https://philchalmers.github.io/mirt/reference/empirical_rxx.md)

- T_as_X:

  logical; how the total variance is defined when `returnER = TRUE`. See
  [`empirical_rxx`](https://philchalmers.github.io/mirt/reference/empirical_rxx.md)

- EAPsum.scores:

  logical; include the model-implied expected values and variance for
  the item and total scores when using `method = 'EAPsum'` or
  `method = 'EAPsum_2.0'` with `full.scores=FALSE`? This information is
  included in the hidden `'fit'` attribute which can be extracted via
  `attr(., 'fit')` for later use

- return.acov:

  logical; return a list containing the covariance matrix of each
  person's estimates instead of the scores? `impute = TRUE` not
  supported with this option

- mean:

  a vector for custom latent variable means. If NULL, the values
  estimated in the model will be used

- cov:

  a custom covariance matrix of the latent variables. If NULL, the
  values estimated in the model will be used

- covdata:

  a `data.frame` with the latent regression covariates for each row in
  `response.pattern`. Only used when a latent regression model was
  fitted

- verbose:

  logical; print verbose output messages?

- full.scores.SE:

  logical; when `full.scores == TRUE`, also return the standard errors
  associated with each respondent? Default is `FALSE`

- theta_lim:

  lower and upper limits of the latent trait range used for each
  dimension. If omitted, a range will be generated automatically based
  on the number of dimensions

- MI:

  number of multiple imputation draws used to include the uncertainty in
  the item parameters. Default is 0, which does not include this
  uncertainty

- use_dentype_estimate:

  logical; if the shape of the latent trait distribution was estimated
  in the model (e.g., via Davidian curves or empirical histograms),
  should this be used to compute the latent trait estimates? Only
  applicable for EAP-based estimates (EAP, EAPsum, and plausible), and
  for MAP with empirical histogram models (`dentype = 'EH'` or `'EHW'`)

- QMC:

  logical; use quasi-Monte Carlo integration? If `quadpts` is omitted
  the default number of nodes is 5000

- QMC.type:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- custom_den:

  an optional function defining the density of the latent traits. The
  NULL default uses the multivariate normal distribution with the means
  and covariances from the model. At the minimum must be of the form:

  `function(Theta, ...)`

  where Theta is a matrix of latent trait values (will be a grid of
  values if `method == 'EAPsum'` or `method == 'EAP'`, otherwise Theta
  will have only 1 row). Additional arguments may be included and are
  caught through the `fscores(...)` input. The function *must* return a
  numeric vector of density weights (one for each row in Theta)

- custom_theta:

  a matrix of custom integration nodes to use instead of the default,
  where each column corresponds to the respective dimension in the model

- expected.info:

  logical; compute the standard errors for `method = 'ML'` or
  `method = 'WLE'` from the expected information (see
  [`testinfo`](https://philchalmers.github.io/mirt/reference/testinfo.md))
  instead of the observed information? Only currently supported for
  unidimensional models

- min_expected:

  smallest expected frequency allowed in the goodness of fit tests for
  `method = 'EAPsum'`. Neighbouring total scores are combined until this
  is satisfied. This only affects the goodness of fit tests, not the
  table of scores

- max_theta:

  the largest (absolute) value that a score estimate can take when using
  MAP, WLE, or ML. ML estimates that reach this bound are treated as
  diverging and returned as `-Inf` or `Inf`

- start:

  a matrix of starting values to use for iterative estimation methods.
  Default will start at a vector of 0's for each response pattern, or
  will start at the EAP estimates (unidimensional models only). Must be
  in the form that matches `full.scores = FALSE` (mostly used in the
  `mirtCAT` package)

- AQ:

  logical; compute `method = 'EAP'` estimates with adaptive quadrature?
  The integration points are then placed around the most plausible trait
  values for each response pattern (Naylor and Smith, 1982; Schilling
  and Bock, 2005), which gives accurate estimates and standard errors
  with few points. This is well suited to multidimensional models.
  `quadpts` is then the number of nodes per dimension, with default
  `switch(as.character(nfact), '1'=21, '2'=11, '3'=7, '4'=5, '5'=4, 3)`.
  Only available for Gaussian latent traits without latent regression
  effects

- ...:

  additional arguments to be passed to `nlm`. For `method = 'WLE'` only
  `iterlim` is used

## Details

Several scoring methods are available through the `method` input. The
default (EAP) works well for most models with up to three factors. For
models with more factors, EAP becomes slow and less accurate because of
the number of integration points required, so consider using
`method = 'MAP'`, `QMC = TRUE`, or `AQ = TRUE` instead.

EAP and MAP scores combine the responses with information about the
population, which by default is the latent trait distribution estimated
in the model (including the effects of any latent regression
predictors). Other values may be supplied using `mean` and `cov`.

If the scores will be used in later analyses, consider drawing plausible
values (`plausible.draws`), which reflect the uncertainty in each
person's score. The uncertainty in the item parameters can also be
included, using multiple imputation (`MI`), if the model was fitted with
standard errors; this is mainly useful when the sample size or number of
items is small.

For models fitted with
[`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md) the
results are the probabilities that each person belongs to each latent
class. For these models `method` can only be `'EAP'`, to use the full
response pattern, or `'EAPsum'` and `'EAPsum_2.0'`, to use the total
score (`'EAPsum_2.0'` returns estimates for the primary dimensions only,
using the algorithm described by Cai, 2015).

Estimation can be performed in parallel, for methods other than EAP, if
a
[`mirtCluster`](https://philchalmers.github.io/mirt/reference/mirtCluster.md)
has been defined. For more information on the scoring algorithms refer
to the `mirtCAT` package and the associated JSS paper (Chalmers, 2016).

## Weighted likelihood estimates

The WLE scores remove most of the bias in the ML scores, and are finite
for people who selected only the lowest or only the highest categories.
For one trait they are the solution of \$\$\frac{\partial l}{\partial
\theta} + \frac{J(\theta)}{2 I(\theta)} = 0, \quad J(\theta) = \sum_i
\sum_k \frac{P\_{ik}' P\_{ik}''}{P\_{ik}}\$\$ where \\l\\ is the
log-likelihood, \\I\\ is the expected test information, and \\P\_{ik}\\
is the probability of category \\k\\ of item \\i\\. This is the
estimator from Warm (1989) for dichotomous items. For several traits the
same type of correction is used (Firth, 1993; Wang, 2015).

For many models, such as the 2PL, graded response, partial credit, and
nominal response models, these scores also maximize the likelihood
multiplied by the square root of the (determinant of the) information
(Magis & Raiche, 2012; Magis, 2015). This is not the case for others,
such as the 3PL model.

## References

Cai, L. (2015). Lord–Wingersky algorithm version 2.0 for hierarchical
item factor models with applications in test scoring, scale alignment,
and model fit testing. *Psychometrika, 80*(2), 535–559.

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P. (2016). Generating Adaptive and Non-Adaptive Test
Interfaces for Multidimensional Item Response Theory Applications.
*Journal of Statistical Software, 71*(5), 1-39.
[doi:10.18637/jss.v071.i05](https://doi.org/10.18637/jss.v071.i05)

Embretson, S. E. & Reise, S. P. (2000). Item Response Theory for
Psychologists. Erlbaum.

Firth, D. (1993). Bias reduction of maximum likelihood estimates.
*Biometrika, 80*(1), 27-38.

Gibbons. R. D., Bock, R. D., Hedeker, D., et al. (2007).
Full-Information item bifactor analysis of graded response data.
*Applied Psychological Measurement, 31*(1), 4-19.

Magis, D. (2015). A note on weighted likelihood and Jeffreys modal
estimation of proficiency levels in polytomous item response models.
*Psychometrika, 80*(1), 200-204.

Magis, D. & Raiche, G. (2012). On the relationships between Jeffreys
modal and weighted likelihood estimation of ability under logistic IRT
models. *Psychometrika, 77*(1), 163-169.

Naylor, J. C. & Smith, A. F. M. (1982). Applications of a method for the
efficient computation of posterior distributions. *Applied Statistics,
31*(3), 214-225.

Schilling, S. & Bock, R. D. (2005). High-dimensional maximum marginal
likelihood item factor analysis by adaptive quadrature. *Psychometrika,
70*(3), 533-555.

Thissen, D., Pommerich, M., Billeaud, K., & Williams, V. S. L. (1995).
Item Response Theory for Scores on Tests Including Polytomous Items with
Ordered Responses. *Applied Psychological Measurement, 19*, 39-49.

Wang, C. (2015). On latent trait estimation in multidimensional
compensatory item response models. *Psychometrika, 80*(2), 428-449.

Warm, T. A. (1989). Weighted likelihood estimation of ability in item
response theory. *Psychometrika, 54*, 427-450.

## See also

[`averageMI`](https://philchalmers.github.io/mirt/reference/averageMI.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

mod <- mirt(Science)
tabscores <- fscores(mod, full.scores = FALSE)
head(tabscores)
#>      Comfort Work Future Benefit         F1     SE_F1
#> [1,]       1    1      1       1 -2.7488811 0.6291506
#> [2,]       1    3      2       1 -1.4190817 0.5766695
#> [3,]       1    4      2       3 -0.7154042 0.6194118
#> [4,]       1    4      3       1 -0.4454626 0.6503253
#> [5,]       2    1      1       1 -2.5438738 0.5906917
#> [6,]       2    1      2       4 -1.2481142 0.5834127

# convert scores into expected total score information with 95% CIs
E.total <- expected.test(mod, Theta=tabscores[,'F1'])
E.total_2.5 <- expected.test(mod, Theta=tabscores[,'F1'] +
                                       tabscores[,'SE_F1'] * qnorm(.05/2))
E.total_97.5 <- expected.test(mod, Theta=tabscores[,'F1'] +
                                       tabscores[,'SE_F1'] * qnorm(1-.05/2))

data.frame(Total_score=rowSums(tabscores[,1:4]),
           E.total, E.total_2.5, E.total_97.5) |> head()
#>   Total_score   E.total E.total_2.5 E.total_97.5
#> 1           4  6.792081    5.323954     9.083885
#> 2           7  9.267265    7.131012    11.295901
#> 3          10 10.582766    8.296186    12.501287
#> 4           9 11.044365    8.696056    13.034933
#> 5           5  7.140664    5.577836     9.329779
#> 6           9  9.591902    7.416635    11.580077

# \donttest{
fullscores <- fscores(mod)
fullscores_with_SE <- fscores(mod, full.scores.SE=TRUE)
head(fullscores)
#>               F1
#> [1,]  0.40079840
#> [2,]  0.05185008
#> [3,] -0.89165362
#> [4,] -0.89165362
#> [5,]  0.76701121
#> [6,]  0.66825649
head(fullscores_with_SE)
#>               F1     SE_F1
#> [1,]  0.40079840 0.5974505
#> [2,]  0.05185008 0.5546618
#> [3,] -0.89165362 0.5417468
#> [4,] -0.89165362 0.5417468
#> [5,]  0.76701121 0.6380461
#> [6,]  0.66825649 0.5758389

# convert scores into expected total score information with 95% CIs
E.total <- expected.test(mod, Theta=fullscores[,'F1'])
E.total_2.5 <- expected.test(mod, Theta=fullscores_with_SE[,'F1'] +
                                 fullscores_with_SE[,'SE_F1'] * qnorm(.05/2))
E.total_97.5 <- expected.test(mod, Theta=fullscores_with_SE[,'F1'] +
                               fullscores_with_SE[,'SE_F1'] * qnorm(1-.05/2))

data.frame(Total_score=rowSums(Science),
           E.total, E.total_2.5, E.total_97.5) |> head()
#>   Total_score  E.total E.total_2.5 E.total_97.5
#> 1          13 12.34768   10.484745     14.15443
#> 2          12 11.81626    9.994970     13.53162
#> 3          10 10.26301    8.250098     11.99444
#> 4          10 10.26301    8.250098     11.99444
#> 5          12 12.93364   10.981493     14.67601
#> 6          14 12.77314   11.019838     14.43299

# change method argument to use MAP estimates
fullscores <- fscores(mod, method='MAP')
head(fullscores)
#>               F1
#> [1,]  0.42079686
#> [2,]  0.05852798
#> [3,] -0.92031287
#> [4,] -0.92031287
#> [5,]  0.79143260
#> [6,]  0.68182701

# calculate MAP for a given response vector
fscores(mod, method='MAP', response.pattern = c(1,2,3,4))
#>         F1 SE_F1
#> [1,] -0.37 0.605
# or matrix
fscores(mod, method='MAP', response.pattern = rbind(c(1,2,3,4), c(2,2,1,3)))
#>          F1 SE_F1
#> [1,] -0.370 0.605
#> [2,] -1.696 0.577

# return only the scores and their SEs
fscores(mod, method='MAP', response.pattern = c(1,2,3,4))
#>         F1 SE_F1
#> [1,] -0.37 0.605

# use custom latent variable properties (diffuse prior for MAP is very close to ML)
fscores(mod, method='MAP', cov = matrix(1000), full.scores = FALSE)
#>       Comfort Work Future Benefit     F1  SE_F1
#>  [1,]       1    1      1       1 -9.345  9.637
#>  [2,]       1    3      2       1 -2.101  0.688
#>  [3,]       1    4      2       3 -1.151  0.704
#>  [4,]       1    4      3       1 -0.778  0.806
#>  [5,]       2    1      1       1 -4.396  1.181
#>  [6,]       2    1      2       4 -1.862  0.667
#>  [7,]       2    2      1       1 -3.247  0.813
#>  [8,]       2    2      2       2 -1.910  0.587
#>  [9,]       2    2      2       3 -1.605  0.608
#> [10,]       2    2      3       1 -1.464  0.713
#> [11,]       2    2      3       2 -1.166  0.634
#> [12,]       2    2      3       3 -0.795  0.638
#> [13,]       2    2      4       3  0.244  0.787
#> [14,]       2    3      1       3 -2.144  0.700
#> [15,]       2    3      2       2 -1.608  0.625
#> [16,]       2    3      2       3 -1.254  0.629
#> [17,]       2    3      3       2 -0.754  0.655
#> [18,]       2    3      3       3 -0.331  0.698
#> [19,]       2    3      3       4  0.083  0.761
#> [20,]       2    3      4       1  0.195  0.875
#> [21,]       2    3      4       3  0.765  0.680
#> [22,]       2    4      2       1 -1.820  0.693
#> [23,]       2    4      4       3  1.308  0.753
#> [24,]       2    4      4       4  2.095  1.040
#> [25,]       3    1      1       1 -3.539  1.003
#> [26,]       3    1      1       3 -2.510  0.697
#> [27,]       3    1      2       2 -1.924  0.614
#> [28,]       3    1      2       3 -1.587  0.643
#> [29,]       3    1      3       2 -1.085  0.673
#> [30,]       3    1      3       3 -0.657  0.695
#> [31,]       3    1      3       4 -0.281  0.807
#> [32,]       3    1      4       3  0.545  0.732
#> [33,]       3    1      4       4  1.038  0.735
#> [34,]       3    2      1       2 -2.349  0.624
#> [35,]       3    2      1       4 -1.916  0.708
#> [36,]       3    2      2       1 -1.860  0.615
#> [37,]       3    2      2       2 -1.576  0.593
#> [38,]       3    2      2       3 -1.255  0.602
#> [39,]       3    2      3       1 -1.023  0.662
#> [40,]       3    2      3       2 -0.796  0.628
#> [41,]       3    2      3       3 -0.409  0.667
#> [42,]       3    2      3       4 -0.038  0.743
#> [43,]       3    2      4       1  0.021  0.898
#> [44,]       3    2      4       2  0.210  0.787
#> [45,]       3    2      4       3  0.645  0.683
#> [46,]       3    2      4       4  1.102  0.718
#> [47,]       3    3      1       3 -1.633  0.778
#> [48,]       3    3      2       1 -1.517  0.658
#> [49,]       3    3      2       2 -1.239  0.616
#> [50,]       3    3      2       3 -0.884  0.629
#> [51,]       3    3      2       4 -0.624  0.706
#> [52,]       3    3      3       1 -0.548  0.710
#> [53,]       3    3      3       2 -0.347  0.687
#> [54,]       3    3      3       3  0.086  0.687
#> [55,]       3    3      3       4  0.489  0.676
#> [56,]       3    3      4       2  0.734  0.680
#> [57,]       3    3      4       3  1.048  0.649
#> [58,]       3    3      4       4  1.524  0.746
#> [59,]       3    4      1       3 -1.388  0.940
#> [60,]       3    4      2       3 -0.611  0.724
#> [61,]       3    4      3       2  0.099  0.767
#> [62,]       3    4      3       3  0.537  0.677
#> [63,]       3    4      3       4  0.959  0.674
#> [64,]       3    4      4       1  1.219  0.758
#> [65,]       3    4      4       2  1.273  0.749
#> [66,]       3    4      4       3  1.600  0.766
#> [67,]       3    4      4       4  2.423  1.041
#> [68,]       4    1      1       4 -2.108  0.770
#> [69,]       4    1      2       2 -1.638  0.653
#> [70,]       4    1      2       4 -1.016  0.722
#> [71,]       4    1      3       4  0.359  0.777
#> [72,]       4    2      2       1 -1.567  0.650
#> [73,]       4    2      2       3 -0.937  0.627
#> [74,]       4    2      3       3  0.053  0.710
#> [75,]       4    2      3       4  0.490  0.709
#> [76,]       4    2      4       2  0.764  0.722
#> [77,]       4    2      4       4  1.759  0.931
#> [78,]       4    3      2       3 -0.488  0.702
#> [79,]       4    3      3       2  0.139  0.718
#> [80,]       4    3      3       3  0.531  0.652
#> [81,]       4    3      3       4  0.926  0.655
#> [82,]       4    3      4       2  1.216  0.719
#> [83,]       4    3      4       3  1.526  0.734
#> [84,]       4    3      4       4  2.258  0.968
#> [85,]       4    4      3       2  0.638  0.706
#> [86,]       4    4      3       3  0.979  0.660
#> [87,]       4    4      3       4  1.460  0.748
#> [88,]       4    4      4       2  2.028  1.011
#> [89,]       4    4      4       3  2.391  1.016
#> [90,]       4    4      4       4  7.115 10.618
fscores(mod, method='ML', full.scores = FALSE)
#>       Comfort Work Future Benefit     F1 SE_F1
#>  [1,]       1    1      1       1   -Inf    NA
#>  [2,]       1    3      2       1 -2.102 0.688
#>  [3,]       1    4      2       3 -1.152 0.704
#>  [4,]       1    4      3       1 -0.778 0.806
#>  [5,]       2    1      1       1 -4.402 1.184
#>  [6,]       2    1      2       4 -1.862 0.667
#>  [7,]       2    2      1       1 -3.250 0.814
#>  [8,]       2    2      2       2 -1.911 0.587
#>  [9,]       2    2      2       3 -1.606 0.608
#> [10,]       2    2      3       1 -1.465 0.713
#> [11,]       2    2      3       2 -1.166 0.634
#> [12,]       2    2      3       3 -0.796 0.638
#> [13,]       2    2      4       3  0.245 0.787
#> [14,]       2    3      1       3 -2.145 0.701
#> [15,]       2    3      2       2 -1.608 0.625
#> [16,]       2    3      2       3 -1.255 0.630
#> [17,]       2    3      3       2 -0.754 0.655
#> [18,]       2    3      3       3 -0.331 0.698
#> [19,]       2    3      3       4  0.083 0.761
#> [20,]       2    3      4       1  0.195 0.875
#> [21,]       2    3      4       3  0.765 0.680
#> [22,]       2    4      2       1 -1.821 0.694
#> [23,]       2    4      4       3  1.309 0.753
#> [24,]       2    4      4       4  2.097 1.042
#> [25,]       3    1      1       1 -3.542 1.005
#> [26,]       3    1      1       3 -2.512 0.697
#> [27,]       3    1      2       2 -1.925 0.614
#> [28,]       3    1      2       3 -1.587 0.643
#> [29,]       3    1      3       2 -1.086 0.673
#> [30,]       3    1      3       3 -0.657 0.695
#> [31,]       3    1      3       4 -0.281 0.807
#> [32,]       3    1      4       3  0.545 0.732
#> [33,]       3    1      4       4  1.039 0.735
#> [34,]       3    2      1       2 -2.350 0.624
#> [35,]       3    2      1       4 -1.917 0.708
#> [36,]       3    2      2       1 -1.861 0.615
#> [37,]       3    2      2       2 -1.577 0.594
#> [38,]       3    2      2       3 -1.256 0.602
#> [39,]       3    2      3       1 -1.023 0.662
#> [40,]       3    2      3       2 -0.797 0.629
#> [41,]       3    2      3       3 -0.409 0.667
#> [42,]       3    2      3       4 -0.038 0.744
#> [43,]       3    2      4       1  0.021 0.899
#> [44,]       3    2      4       2  0.210 0.787
#> [45,]       3    2      4       3  0.645 0.683
#> [46,]       3    2      4       4  1.103 0.718
#> [47,]       3    3      1       3 -1.634 0.779
#> [48,]       3    3      2       1 -1.518 0.659
#> [49,]       3    3      2       2 -1.240 0.616
#> [50,]       3    3      2       3 -0.884 0.629
#> [51,]       3    3      2       4 -0.624 0.707
#> [52,]       3    3      3       1 -0.548 0.710
#> [53,]       3    3      3       2 -0.347 0.687
#> [54,]       3    3      3       3  0.086 0.687
#> [55,]       3    3      3       4  0.489 0.676
#> [56,]       3    3      4       2  0.735 0.680
#> [57,]       3    3      4       3  1.049 0.649
#> [58,]       3    3      4       4  1.525 0.746
#> [59,]       3    4      1       3 -1.389 0.940
#> [60,]       3    4      2       3 -0.612 0.724
#> [61,]       3    4      3       2  0.099 0.767
#> [62,]       3    4      3       3  0.537 0.677
#> [63,]       3    4      3       4  0.959 0.674
#> [64,]       3    4      4       1  1.220 0.758
#> [65,]       3    4      4       2  1.273 0.749
#> [66,]       3    4      4       3  1.601 0.767
#> [67,]       3    4      4       4  2.426 1.043
#> [68,]       4    1      1       4 -2.109 0.770
#> [69,]       4    1      2       2 -1.638 0.654
#> [70,]       4    1      2       4 -1.017 0.722
#> [71,]       4    1      3       4  0.360 0.777
#> [72,]       4    2      2       1 -1.568 0.651
#> [73,]       4    2      2       3 -0.937 0.627
#> [74,]       4    2      3       3  0.053 0.711
#> [75,]       4    2      3       4  0.490 0.709
#> [76,]       4    2      4       2  0.764 0.722
#> [77,]       4    2      4       4  1.760 0.932
#> [78,]       4    3      2       3 -0.489 0.702
#> [79,]       4    3      3       2  0.139 0.718
#> [80,]       4    3      3       3  0.532 0.652
#> [81,]       4    3      3       4  0.927 0.655
#> [82,]       4    3      4       2  1.217 0.719
#> [83,]       4    3      4       3  1.527 0.735
#> [84,]       4    3      4       4  2.260 0.970
#> [85,]       4    4      3       2  0.639 0.706
#> [86,]       4    4      3       3  0.979 0.661
#> [87,]       4    4      3       4  1.461 0.748
#> [88,]       4    4      4       2  2.030 1.012
#> [89,]       4    4      4       3  2.393 1.017
#> [90,]       4    4      4       4    Inf    NA

# EAPsum table of values based on total scores
(fs <- fscores(mod, method = 'EAPsum', full.scores = FALSE))
#>    Sum.Scores     F1 SE_F1 observed expected std.res
#> 4           4 -2.749 0.629        2    0.124   5.326
#> 5           5 -2.431 0.617        1    0.790   0.236
#> 6           6 -2.081 0.610        2    2.760   0.457
#> 7           7 -1.718 0.602        1    7.251   2.321
#> 8           8 -1.364 0.598       11   15.891   1.227
#> 9           9 -1.012 0.604       32   29.671   0.428
#> 10         10 -0.649 0.610       58   48.359   1.386
#> 11         11 -0.287 0.605       70   68.482   0.183
#> 12         12  0.082 0.600       91   80.555   1.164
#> 13         13  0.487 0.613       56   65.668   1.193
#> 14         14  0.934 0.617       36   42.643   1.017
#> 15         15  1.384 0.622       20   22.337   0.494
#> 16         16  1.853 0.654       12    7.469   1.658

# convert expected counts back into marginal probability distribution
within(fs,
   `P(y)` <- expected / sum(observed))
#>    Sum.Scores     F1 SE_F1 observed expected std.res  P(y)
#> 4           4 -2.749 0.629        2    0.124   5.326 0.000
#> 5           5 -2.431 0.617        1    0.790   0.236 0.002
#> 6           6 -2.081 0.610        2    2.760   0.457 0.007
#> 7           7 -1.718 0.602        1    7.251   2.321 0.018
#> 8           8 -1.364 0.598       11   15.891   1.227 0.041
#> 9           9 -1.012 0.604       32   29.671   0.428 0.076
#> 10         10 -0.649 0.610       58   48.359   1.386 0.123
#> 11         11 -0.287 0.605       70   68.482   0.183 0.175
#> 12         12  0.082 0.600       91   80.555   1.164 0.205
#> 13         13  0.487 0.613       56   65.668   1.193 0.168
#> 14         14  0.934 0.617       36   42.643   1.017 0.109
#> 15         15  1.384 0.622       20   22.337   0.494 0.057
#> 16         16  1.853 0.654       12    7.469   1.658 0.019

# list of error VCOV matrices for EAPsum (works for other estimators as well)
acovs <- fscores(mod, method = 'EAPsum', full.scores = FALSE, return.acov = TRUE)
acovs
#> $`0`
#>           [,1]
#> [1,] 0.3958305
#> 
#> $`1`
#>           [,1]
#> [1,] 0.3802206
#> 
#> $`2`
#>           [,1]
#> [1,] 0.3722118
#> 
#> $`3`
#>           [,1]
#> [1,] 0.3622342
#> 
#> $`4`
#>           [,1]
#> [1,] 0.3574616
#> 
#> $`5`
#>           [,1]
#> [1,] 0.3645569
#> 
#> $`6`
#>           [,1]
#> [1,] 0.3722062
#> 
#> $`7`
#>           [,1]
#> [1,] 0.3657405
#> 
#> $`8`
#>           [,1]
#> [1,] 0.3594761
#> 
#> $`9`
#>           [,1]
#> [1,] 0.3761925
#> 
#> $`10`
#>           [,1]
#> [1,] 0.3806999
#> 
#> $`11`
#>           [,1]
#> [1,] 0.3865818
#> 
#> $`12`
#>           [,1]
#> [1,] 0.4282228
#> 

# WLE estimation
head(fscores(mod, method='WLE', full.scores = FALSE))
#>      Comfort Work Future Benefit         F1     SE_F1
#> [1,]       1    1      1       1 -5.7021695 1.5796812
#> [2,]       1    3      2       1 -2.1164605 0.6321773
#> [3,]       1    4      2       3 -1.1387275 0.6544805
#> [4,]       1    4      3       1 -0.8464711 0.6981522
#> [5,]       2    1      1       1 -4.0133927 1.1446045
#> [6,]       2    1      2       4 -1.8947011 0.6689897

# MAP estimation, run in parallel using available cores
if(interactive()) mirtCluster()
head(fscores(mod, method='MAP', full.scores = FALSE))
#>      Comfort Work Future Benefit         F1     SE_F1
#> [1,]       1    1      1       1 -2.7021443 0.5961832
#> [2,]       1    3      2       1 -1.4226628 0.5675614
#> [3,]       1    4      2       3 -0.7640435 0.5912581
#> [4,]       1    4      3       1 -0.4608292 0.6524146
#> [5,]       2    1      1       1 -2.5235664 0.5558081
#> [6,]       2    1      2       4 -1.2730233 0.5674598

# multiple imputation using 30 draws for EAP scores. Requires information matrix
mod <- mirt(Science, 1, SE=TRUE)
fs <- fscores(mod, MI = 30)
head(fs)
#>              F1
#> [1,]  0.3926114
#> [2,]  0.0633200
#> [3,] -0.8848864
#> [4,] -0.8848864
#> [5,]  0.7853273
#> [6,]  0.6558251

# plausible values for future work
pv <- fscores(mod, plausible.draws = 5)
lapply(pv, function(x) c(mean=mean(x), var=var(x), min=min(x), max=max(x)))
#> [[1]]
#>        mean         var         min         max 
#>  0.01586673  1.02349179 -2.79733217  3.61264725 
#> 
#> [[2]]
#>        mean         var         min         max 
#>  0.02842444  1.06697799 -3.88192480  2.98959286 
#> 
#> [[3]]
#>        mean         var         min         max 
#>  0.02024333  0.91102839 -2.66926773  2.55584233 
#> 
#> [[4]]
#>        mean         var         min         max 
#> -0.01279348  0.99250850 -3.00119039  3.19720707 
#> 
#> [[5]]
#>        mean         var         min         max 
#> -0.07330272  0.99713672 -3.18121655  3.09548683 
#> 

## define a custom_den function (*must* return a numeric vector).
#  EAP with a uniform prior between -3 and 3
fun <- function(Theta, ...) as.numeric(dunif(Theta, min = -3, max = 3))
head(fscores(mod, custom_den = fun))
#>               F1
#> [1,]  0.62573489
#> [2,]  0.07332396
#> [3,] -1.23478940
#> [4,] -1.23478940
#> [5,]  1.25377844
#> [6,]  1.00450035

# compare EAP estimators with same modified prior
fun <- function(Theta, ...) as.numeric(dnorm(Theta, mean=.5))
head(fscores(mod, custom_den = fun))
#>              F1
#> [1,]  0.5790977
#> [2,]  0.2054232
#> [3,] -0.7423589
#> [4,] -0.7423589
#> [5,]  0.9690243
#> [6,]  0.8340552
head(fscores(mod, method = 'EAP', mean=.5))
#>              F1
#> [1,]  0.5790977
#> [2,]  0.2054232
#> [3,] -0.7423589
#> [4,] -0.7423589
#> [5,]  0.9690243
#> [6,]  0.8340552

if (FALSE) { # \dontrun{
# custom MAP prior: standard truncated normal between 5 and -2
library(msm)
# need the :: scope for parallel to see the function (not require if no mirtCluster() defined)
fun <- function(Theta, ...) msm::dtnorm(Theta, mean = 0, sd = 1, lower = -2, upper = 5)
head(fscores(mod, custom_den = fun, method = 'MAP', full.scores = FALSE))
} # }


####################
# scoring via response.pattern input (with latent regression structure)
# simulate data
set.seed(1234)
N <- 1000

# covariates
X1 <- rnorm(N); X2 <- rnorm(N)
covdata <- data.frame(X1, X2)
Theta <- matrix(0.5 * X1 + -1 * X2 + rnorm(N, sd = 0.5))

# items and response data
a <- matrix(1, 20); d <- matrix(rnorm(20))
dat <- simdata(a, d, 1000, itemtype = '2PL', Theta=Theta)

# conditional model using X1 and X2 as predictors of Theta
mod <- mirt(dat, 1, 'Rasch', covdata=covdata, formula = ~ X1 + X2)
coef(mod, simplify=TRUE)
#> $items
#>         a1      d g u
#> Item_1   1 -0.409 0 1
#> Item_2   1  0.491 0 1
#> Item_3   1  0.313 0 1
#> Item_4   1  1.965 0 1
#> Item_5   1  1.753 0 1
#> Item_6   1 -0.246 0 1
#> Item_7   1 -1.077 0 1
#> Item_8   1  0.533 0 1
#> Item_9   1 -1.232 0 1
#> Item_10  1  0.603 0 1
#> Item_11  1 -0.404 0 1
#> Item_12  1  1.238 0 1
#> Item_13  1  1.033 0 1
#> Item_14  1  1.524 0 1
#> Item_15  1 -0.548 0 1
#> Item_16  1  2.075 0 1
#> Item_17  1 -0.695 0 1
#> Item_18  1 -1.200 0 1
#> Item_19  1  0.121 0 1
#> Item_20  1  0.523 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>       F1
#> F1 0.215
#> 
#> $lr.betas
#>                 F1
#> (Intercept)  0.000
#> X1           0.527
#> X2          -1.036
#> 

# all EAP estimates that include latent regression information
fs <- fscores(mod, full.scores.SE=TRUE)
head(fs)
#>              F1     SE_F1
#> [1,]  0.3085485 0.3442153
#> [2,] -0.3474177 0.3408491
#> [3,]  2.0484373 0.3903305
#> [4,] -1.9418482 0.3670496
#> [5,] -0.7631514 0.3432689
#> [6,]  2.1019448 0.3922104

# score only two response patterns
rp <- dat[1:2, ]
cd <- covdata[1:2, ]

fscores(mod, response.pattern=rp, covdata=cd)
#>          F1 SE_F1
#> [1,]  0.309 0.344
#> [2,] -0.347 0.341
fscores(mod, response.pattern=rp[2,], covdata=cd[2,]) # just one pattern
#>          F1 SE_F1
#> [1,] -0.347 0.341

# }
```
