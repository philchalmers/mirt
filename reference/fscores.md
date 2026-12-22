# Compute factor score estimates (a.k.a, ability estimates, latent trait estimates, etc)

Computes MAP, EAP, ML (Embretson & Reise, 2000), EAP for sum-scores
(Thissen et al., 1995), or WLE (Warm, 1989) factor scores with a
multivariate normal prior distribution using equally spaced quadrature.
EAP scores for models with more than three factors are generally not
recommended since the integration grid becomes very large, resulting in
slower estimation and less precision if the `quadpts` are too low.
Therefore, MAP scores should be used instead of EAP scores for higher
dimensional models. Multiple imputation variants are possible for each
estimator if a parameter information matrix was computed, which are
useful if the sample size/number of items were small. As well, if the
model contained latent regression predictors this information will be
used in computing MAP and EAP estimates (for these models,
`full.scores=TRUE` will always be used). Finally, plausible value
imputation is also available, and will also account for latent
regression predictor effects.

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

  type of factor score estimation method. Can be:

  - `"EAP"` for the expected a-posteriori (default). For models fit
    using
    [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md)
    this will return the posterior classification probabilities

  - `"EAP_general"` for the expected a-posteriori estimates using
    dimension reduction to obtain estimates of the general factor(s)
    only (Gibbons, et al., 2007). This is generally more accurate than
    the `'EAP'` approach as the dimensions to integrate are reduced to
    the number of general factors plus one, and therefore higher number
    of quadrature nodes can be used (see `quadpts` for the defaults. For
    a bifactor model, for example, this method requires exactly 2
    dimensions). Model must have been fit using
    [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md)

  - `"MAP"` for the maximum a-posteriori (i.e, Bayes modal)

  - `"ML"` for maximum likelihood. Response patterns with no finite ML
    estimate (e.g., all lowest or all highest categories, after
    accounting for negative slopes) return `-Inf` or `Inf` with `NA`
    standard errors

  - `"WLE"` or `"WML"` for weighted maximum-likelihood estimation

  - `"EAPsum"` and `"EAPsum_2.0"` for the expected a-posteriori for each
    sum score (the latter is relevant for bifactor models)

  - `"plausible"` for a single plausible value imputation for each case.
    This is equivalent to setting `plausible.draws = 1`

  - `"classify"` for the posteriori classification probabilities (only
    applicable when the input model was of class `MixtureClass`)

- full.scores:

  if `FALSE` then a summary table with factor scores for each unique
  pattern is displayed as a formatted `matrix` object. Otherwise, a
  matrix of factor scores for each response pattern in the data is
  returned (default)

- rotate:

  prior rotation to be used when estimating the factor scores. See
  [`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)
  for details. If the object is not an exploratory model then this
  argument is ignored

- Target:

  target rotation; see
  [`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)
  for details

- response.pattern:

  an optional argument used to calculate the factor scores and standard
  errors for a given response vector or matrix/data.frame. Not supported
  for `MultipleGroupClass` objects; extract the desired group first with
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md)
  and pass that object instead

- append_response.pattern:

  logical; should the inputs from `response.pattern` also be appended to
  the factor score output?

- na.rm:

  logical; remove rows with any missing values? This is generally not
  required due to the nature of computing factors scores, however for
  the "EAPsum" method this may be necessary to ensure that the
  sum-scores correspond to the same composite score

- plausible.draws:

  number of plausible values to draw for future researchers to perform
  secondary analyses of the latent trait scores. Typically used in
  conjunction with latent regression predictors (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details), but can also be generated when no predictor variables were
  modelled. If `plausible.draws` is greater than 0 a list of plausible
  values will be returned

- plausible.type:

  type of plausible values to obtain. Can be either `'normal'` (default)
  to use a normal approximation based on the ACOV matrix, or `'MH'` to
  obtain Metropolis-Hastings samples from the posterior (silently passes
  object to
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
  therefore arguments like `technical` can be supplied to increase the
  number of burn-in draws and discarded samples). For mixture models
  (`dentype = 'mixture-k'`) only `'normal'` is available: each draw
  first samples the latent class from its posterior class probabilities,
  and then samples from a normal approximation to the class-conditional
  posterior. For models with continuous `'crm'` items, `'MH'` instead
  draws exactly from the (unidimensional) posterior by inverse-CDF
  sampling on the quadrature grid

- quadpts:

  number of quadrature to use per dimension. If not specified, a
  suitable one will be created which decreases as the number of
  dimensions increases (and therefore for estimates such as EAP, will be
  less accurate). This is determined from the switch statement
  `quadpts <- switch(as.character(nfact), '1'=121, '2'=61, '3'=31, '4'=19, '5'=11, '6'=7, 5)`

- item_weights:

  a user-defined weight vector used in the likelihood expressions to add
  more/less weight for a given observed response. Default is a vector of
  1's, indicating that all the items receive the same weight

- returnER:

  logical; return empirical reliability (also known as marginal
  reliability) estimates as a numeric values?

- T_as_X:

  logical; should the observed variance be equal to
  `var(X) = var(T) + E(E^2)` or `var(X) = var(T)` when computing
  empirical reliability estimates? Default (`FALSE`) uses the former

- EAPsum.scores:

  logical; include the model-implied expected values and variance for
  the item and total scores when using `method = 'EAPsum'` or
  `method = 'EAPsum_2.0'` with `full.scores=FALSE`? This information is
  included in the hidden `'fit'` attribute which can be extracted via
  `attr(., 'fit')` for later use

- return.acov:

  logical; return a list containing covariance matrices instead of
  factors scores? `impute = TRUE` not supported with this option

- mean:

  a vector for custom latent variable means. If NULL, the default for
  'group' values from the computed mirt object will be used

- cov:

  a custom matrix of the latent variable covariance matrix. If NULL, the
  default for 'group' values from the computed mirt object will be used

- covdata:

  when latent regression model has been fitted, and the
  `response.pattern` input is used to score individuals, then this
  argument is used to include the latent regression covariate terms for
  each row vector supplied to `response.pattern`

- verbose:

  logical; print verbose output messages?

- full.scores.SE:

  logical; when `full.scores == TRUE`, also return the standard errors
  associated with each respondent? Default is `FALSE`

- theta_lim:

  lower and upper range to evaluate latent trait integral for each
  dimension. If omitted, a range will be generated automatically based
  on the number of dimensions

- MI:

  a number indicating how many multiple imputation draws to perform.
  Default is 0, indicating that no MI draws will be performed

- use_dentype_estimate:

  logical; if the density of the latent trait was estimated in the model
  (e.g., via Davidian curves or empirical histograms), should this
  information be used to compute the latent trait estimates? Only
  applicable for EAP-based estimates (EAP, EAPsum, and plausible), and
  for MAP with empirical histogram models (`dentype = 'EH'` or `'EHW'`)

- QMC:

  logical; use quasi-Monte Carlo integration? If `quadpts` is omitted
  the default number of nodes is 5000

- QMC.type:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- custom_den:

  a function used to define the integration density (if required). The
  NULL default assumes that the multivariate normal distribution with
  the 'GroupPars' hyper-parameters are used. At the minimum must be of
  the form:

  `function(Theta, ...)`

  where Theta is a matrix of latent trait values (will be a grid of
  values if `method == 'EAPsum'` or `method == 'EAP'`, otherwise Theta
  will have only 1 row). Additional arguments may included and are
  caught through the `fscores(...)` input. The function *must* return a
  numeric vector of density weights (one for each row in Theta)

- custom_theta:

  a matrix of custom integration nodes to use instead of the default,
  where each column corresponds to the respective dimension in the model

- expected.info:

  logical; instead of using the observed information when
  `method = 'ML'` or `method = 'WLE'` use the expected information
  computed via
  [`testinfo`](https://philchalmers.github.io/mirt/reference/testinfo.md)?
  Only currently supported for unidimensional models

- min_expected:

  when computing goodness of fit tests when `method = 'EAPsum'`, this
  value is used to collapse across the conditioned total scores until
  the expected values are greater than this value. Note that this only
  affect the goodness of fit tests and not the returned EAP for sum
  scores table

- max_theta:

  the maximum/minimum value any given factor score estimate will achieve
  using any modal estimator method (e.g., MAP, WLE, ML). ML estimates
  that reach this bound are treated as diverging and returned as `-Inf`
  or `Inf`

- start:

  a matrix of starting values to use for iterative estimation methods.
  Default will start at a vector of 0's for each response pattern, or
  will start at the EAP estimates (unidimensional models only). Must be
  in the form that matches `full.scores = FALSE` (mostly used in the
  `mirtCAT` package)

- AQ:

  logical; compute `method = 'EAP'` estimates with adaptive
  Gauss-Hermite quadrature? Each response pattern then gets its own
  grid, first centred at the posterior mode and scaled by the curvature
  there, and then moved to the posterior mean and scaled by the
  posterior covariance until both settle (Naylor and Smith, 1982;
  Schilling and Bock, 2005). This gives accurate EAP estimates and
  standard errors with few nodes, so it is well suited to
  multidimensional models. `quadpts` is then the number of nodes per
  dimension, with default
  `switch(as.character(nfact), '1'=21, '2'=11, '3'=7, '4'=5, '5'=4, 3)`.
  Only available for Gaussian latent traits without latent regression
  effects

- ...:

  additional arguments to be passed to `nlm`

## Details

The function will return either a table with the computed scores and
standard errors, the original data matrix with scores appended to the
rightmost column, or the scores only. By default the latent means and
covariances are determined from the estimated object, though these can
be overwritten. Iterative estimation methods can be estimated in
parallel to decrease estimation times if a
[`mirtCluster`](https://philchalmers.github.io/mirt/reference/mirtCluster.md)
object is available.

If the input object is a discrete latent class object estimated from
[`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md) then
the returned results will be with respect to the posterior
classification for each individual. The method inputs for
`'DiscreteClass'` objects may only be `'EAP'`, for posterior
classification of each response pattern, `'EAPsum'` and `'EAPsum_2.0'`
for posterior classification based on the raw sum-score (`'EAPsum_2.0'`
results in marginal estimates of the primary dimensions only using the
2.0 algorithm described by Cai, 2015). For more information on these
algorithms refer to the `mirtCAT` package and the associated JSS paper
(Chalmers, 2016).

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

Gibbons. R. D., Bock, R. D., Hedeker, D., et al. (2007).
Full-Information item bifactor analysis of graded response data.
*Applied Psychological Measurement, 31*(1), 4-19.

Naylor, J. C. & Smith, A. F. M. (1982). Applications of a method for the
efficient computation of posterior distributions. *Applied Statistics,
31*(3), 214-225.

Schilling, S. & Bock, R. D. (2005). High-dimensional maximum marginal
likelihood item factor analysis by adaptive quadrature. *Psychometrika,
70*(3), 533-555.

Thissen, D., Pommerich, M., Billeaud, K., & Williams, V. S. L. (1995).
Item Response Theory for Scores on Tests Including Polytomous Items with
Ordered Responses. *Applied Psychological Measurement, 19*, 39-49.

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

# WLE estimation, run in parallel using available cores
if(interactive()) mirtCluster()
head(fscores(mod, method='WLE', full.scores = FALSE))
#>      Comfort Work Future Benefit         F1     SE_F1
#> [1,]       1    1      1       1 -5.7021724 1.5796449
#> [2,]       1    3      2       1 -2.1164612 0.6321960
#> [3,]       1    4      2       3 -1.1387281 0.6544591
#> [4,]       1    4      3       1 -0.8464696 0.6981627
#> [5,]       2    1      1       1 -4.0133947 1.1445787
#> [6,]       2    1      2       4 -1.8947017 0.6690236

# multiple imputation using 30 draws for EAP scores. Requires information matrix
mod <- mirt(Science, 1, SE=TRUE)
fs <- fscores(mod, MI = 30)
head(fs)
#>               F1
#> [1,]  0.38628575
#> [2,]  0.04606288
#> [3,] -0.87990438
#> [4,] -0.87990438
#> [5,]  0.73807067
#> [6,]  0.65460961

# plausible values for future work
pv <- fscores(mod, plausible.draws = 5)
lapply(pv, function(x) c(mean=mean(x), var=var(x), min=min(x), max=max(x)))
#> [[1]]
#>        mean         var         min         max 
#> -0.03867765  1.04354134 -3.33534748  3.18195840 
#> 
#> [[2]]
#>         mean          var          min          max 
#>  0.003552951  0.943044933 -3.777016830  2.966276817 
#> 
#> [[3]]
#>        mean         var         min         max 
#>  0.02010593  0.96906081 -3.32220940  2.86334475 
#> 
#> [[4]]
#>        mean         var         min         max 
#> -0.03832188  0.94552964 -3.29829981  2.89626527 
#> 
#> [[5]]
#>        mean         var         min         max 
#> -0.01166597  1.06314411 -3.71546403  2.68115959 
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
