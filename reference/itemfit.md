# Item fit statistics

Tests how well a fitted model describes the responses to each individual
item. Where applicable, the root mean-square error of approximation
(RMSEA) is also reported to help judge how large the misfit is, which is
particularly useful in large samples, where trivial misfit can be
statistically significant.

## Usage

``` r
itemfit(
  x,
  fit_stats = "S_X2",
  which.items = 1:extract.mirt(x, "nitems"),
  na.rm = FALSE,
  p.adjust = "none",
  group.bins = 10,
  group.size = NA,
  group.fun = mean,
  mincell = 1,
  mincell.X2 = 2,
  return.tables = FALSE,
  pv_draws = 30,
  boot = 1000,
  boot_dfapprox = 200,
  S_X2.plot = NULL,
  S_X2.plot_raw.score = TRUE,
  ETrange = c(-2, 2),
  ETpoints = 11,
  empirical.plot = NULL,
  empirical.CI = 0.95,
  empirical.poly.collapse = FALSE,
  method = "EAP",
  Theta = NULL,
  par.strip.text = list(cex = 0.7),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)
```

## Arguments

- x:

  a computed model object of class `SingleGroupClass`,
  `MultipleGroupClass`, or `DiscreteClass`

- fit_stats:

  a character vector indicating which fit statistics should be computed.
  The default, `'S_X2'`, is a good general choice. Supported inputs are:

  - `'S_X2'` : signed chi-squared test, which compares the observed and
    expected responses for people with the same total score (default;
    Orlando and Thissen, 2000, 2003; Kang and Chen, 2007)

  - `'Zh'` : standardized likelihood-based statistic (Drasgow, Levine, &
    Williams, 1985)

  - `'X2'` : chi-squared test that groups people with similar trait
    estimates (Bock, 1972). The default inputs compute Yen's (1981) Q1
    variant of the X2 statistic (i.e., uses a fixed `group.bins = 10`).
    However, Bock's original median-based method can be computed by
    passing `group.fun = median` and modifying the `group.size` input to
    the desired number of bins

  - `'G2'` : similar to Q1, but using a likelihood-ratio test (McKinley
    & Mills, 1985)

  - `'PV_Q1'` : version of the Q1 statistic that uses plausible values
    to account for the uncertainty in the trait estimates (Chalmers and
    Ng, 2017)

  - `'PV_Q1*'` : same as `'PV_Q1'`, but obtains the p-values using a
    parametric bootstrap (Chalmers and Ng, 2017)

  - `'X2*'` : Stone's (2000) statistic, which obtains the p-values using
    a parametric bootstrap

  - `'X2*_df'` : Stone's (2000) statistic, which uses a parametric
    bootstrap to obtain a scaled version of X2\* and its degrees of
    freedom

  - `'infit'` : infit and outfit statistics, commonly used with Rasch
    models. Values close to 1 indicate good fit

  Note that 'S_X2' and 'Zh' cannot be computed when there are missing
  response data. Either remove the rows with missing data
  (`na.rm = TRUE`) or impute the missing values (see
  [`imputeMissing`](https://philchalmers.github.io/mirt/reference/imputeMissing.md)).

- which.items:

  an integer vector indicating which items to test for fit. Default
  tests all possible items

- na.rm:

  logical; remove rows with any missing values? This is required for
  methods such as S-X2 because they require the "EAPsum" method from
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md)

- p.adjust:

  method to use for adjusting all p-values for each respective item fit
  statistic (see [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) for
  available options). Default is `'none'`

- group.bins:

  the number of bins to use for X2 and G2. For example, setting
  `group.bins = 10` will compute Yen's (1981) Q1 statistic when `'X2'`
  is requested

- group.size:

  approximate size of each group to be used in calculating the
  \\\chi^2\\ statistic. The default `NA` disables this command and
  instead uses the `group.bins` input to try and construct equally sized
  bins

- group.fun:

  function used to summarize the trait estimates within each group when
  `'X2'` or `'G2'` are computed. E.g., `group.fun = median` will use the
  median trait estimate in each group (this is what was used by Bock,
  1972)

- mincell:

  the minimum expected cell size to be used in the S-X2 computations.
  Categories, and then neighbouring scores, are combined until this is
  satisfied

- mincell.X2:

  the minimum expected cell size to be used in the X2 computations.
  Categories are combined until this is satisfied; if this is not
  possible the group is omitted from the computations

- return.tables:

  logical; return the tables of observed and expected values when
  investigating `'X2'`, `'S_X2'`, and `'X2*'`?

- pv_draws:

  number of plausible-value draws to obtain for PV_Q1 and PV_Q1\*

- boot:

  number of parametric bootstrap samples to create for PV_Q1\* and X2\*

- boot_dfapprox:

  number of parametric bootstrap samples to create for the X2\*\_df
  statistic to approximate the scaling factor for X2\* as well as the
  scaled degrees of freedom estimates

- S_X2.plot:

  same as `empirical.plot`, however the observed proportions are
  computed for each total score, as in the S-X2 statistic

- S_X2.plot_raw.score:

  logical; use the total scores on the x-axis of the S-X2 plot instead
  of the latent trait? Default is `FALSE`

- ETrange:

  range of integration nodes for Stone's X2\* statistic

- ETpoints:

  number of integration nodes to use for Stone's X2\* statistic

- empirical.plot:

  a single numeric value or character of the item name indicating which
  item to plot, where the observed proportions are drawn over the curves
  implied by the model. Uses the same groups as the `'X2'` and `'G2'`
  methods

- empirical.CI:

  a numeric value indicating the width of the confidence intervals in
  the empirical plot, ranging between 0 and 1. The default of 0 does not
  plot intervals, while `empirical.CI = .95` plots 95 percent confidence
  intervals. Only applicable to dichotomous items

- empirical.poly.collapse:

  logical; plot the expected item scores for polytomous items rather
  than each response category separately? Default is `FALSE`

- method:

  type of factor score estimation method. See
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md)
  for more detail

- Theta:

  a matrix of factor scores for each person used for statistics that
  require trait estimates. If supplied, arguments typically passed to
  [`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
  will be ignored and these values will be used instead. Also required
  when estimating statistics with missing data via imputation

- par.strip.text:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- par.settings:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- auto.key:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- ...:

  additional arguments to be passed to
  [`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
  and [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

## Details

When an item fits poorly, plots can help to show why (see
`empirical.plot` and `S_X2.plot` for unidimensional models, and
[`itemGAM`](https://philchalmers.github.io/mirt/reference/itemGAM.md)).
The item may then be refitted using a more flexible type of model (e.g.,
`itemtype = 'spline'`).

If the shape of the latent trait distribution was estimated (e.g., using
Davidian curves or empirical histograms), pass
`use_dentype_estimate = TRUE` to use this estimate in the computations
(where applicable). Only the S-X2 statistic is currently supported for
mixture IRT models.

## References

Bock, R. D. (1972). Estimating item parameters and latent ability when
responses are scored in two or more nominal categories. *Psychometrika,
37*, 29-51.

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P. & Ng, V. (2017). Plausible-Value Imputation Statistics
for Detecting Item Misfit. *Applied Psychological Measurement, 41*,
372-387.
[doi:10.1177/0146621617692079](https://doi.org/10.1177/0146621617692079)

Drasgow, F., Levine, M. V., & Williams, E. A. (1985). Appropriateness
measurement with polychotomous item response models and standardized
indices. *British Journal of Mathematical and Statistical Psychology,
38*, 67-86.

Kang, T. & Chen, Troy, T. (2007). An investigation of the performance of
the generalized S-X2 item-fit index for polytomous IRT models. ACT

McKinley, R., & Mills, C. (1985). A comparison of several
goodness-of-fit statistics. Applied Psychological Measurement, 9, 49-57.

Orlando, M. & Thissen, D. (2000). Likelihood-based item fit indices for
dichotomous item response theory models. *Applied Psychological
Measurement, 24*, 50-64.

Reise, S. P. (1990). A comparison of item- and person-fit methods of
assessing model-data fit in IRT. *Applied Psychological Measurement,
14*, 127-137.

Stone, C. A. (2000). Monte Carlo Based Null Distribution for an
Alternative Goodness-of-Fit Test Statistics in IRT Models. *Journal of
Educational Measurement, 37*, 58-75.

Wright B. D. & Masters, G. N. (1982). *Rating scale analysis*. MESA
Press.

Yen, W. M. (1981). Using simulation results to choose a latent trait
model. *Applied Psychological Measurement, 5*, 245-262.

## See also

[`personfit`](https://philchalmers.github.io/mirt/reference/personfit.md),
[`itemGAM`](https://philchalmers.github.io/mirt/reference/itemGAM.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

P <- function(Theta){exp(Theta^2 * 1.2 - 1) / (1 + exp(Theta^2 * 1.2 - 1))}

#make some data
set.seed(1234)
a <- matrix(rlnorm(20, meanlog=0, sdlog = .1),ncol=1)
d <- matrix(rnorm(20),ncol=1)
Theta <- matrix(rnorm(2000))
items <- rep('2PL', 20)
ps <- P(Theta)
baditem <- numeric(2000)
for(i in 1:2000)
   baditem[i] <- sample(c(0,1), 1, prob = c(1-ps[i], ps[i]))
data <- cbind(simdata(a,d, 2000, items, Theta=Theta), baditem=baditem)

x <- mirt(data, 1)
raschfit <- mirt(data, 1, itemtype='Rasch')
fit <- itemfit(x)
fit
#>       item    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1  16.521      15      0.007  0.348
#> 2   Item_2  11.718      15      0.000  0.700
#> 3   Item_3  22.835      15      0.016  0.088
#> 4   Item_4  11.703      16      0.000  0.764
#> 5   Item_5  15.241      15      0.003  0.434
#> 6   Item_6  11.981      16      0.000  0.745
#> 7   Item_7  23.913      16      0.016  0.091
#> 8   Item_8  12.743      15      0.000  0.622
#> 9   Item_9  16.933      15      0.008  0.323
#> 10 Item_10   9.199      16      0.000  0.905
#> 11 Item_11  17.628      15      0.009  0.283
#> 12 Item_12  12.199      15      0.000  0.664
#> 13 Item_13  17.486      15      0.009  0.291
#> 14 Item_14  19.118      15      0.012  0.208
#> 15 Item_15  11.542      16      0.000  0.775
#> 16 Item_16  12.533      16      0.000  0.707
#> 17 Item_17  29.450      15      0.022  0.014
#> 18 Item_18  15.062      16      0.000  0.520
#> 19 Item_19  17.126      15      0.008  0.311
#> 20 Item_20  10.065      15      0.000  0.816
#> 21 baditem 233.217      18      0.077  0.000

# p-value adjustment
itemfit(x, p.adjust='fdr')
#>       item    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1  16.521      15      0.007  0.731
#> 2   Item_2  11.718      15      0.000  0.856
#> 3   Item_3  22.835      15      0.016  0.480
#> 4   Item_4  11.703      16      0.000  0.856
#> 5   Item_5  15.241      15      0.003  0.829
#> 6   Item_6  11.981      16      0.000  0.856
#> 7   Item_7  23.913      16      0.016  0.480
#> 8   Item_8  12.743      15      0.000  0.856
#> 9   Item_9  16.933      15      0.008  0.731
#> 10 Item_10   9.199      16      0.000  0.905
#> 11 Item_11  17.628      15      0.009  0.731
#> 12 Item_12  12.199      15      0.000  0.856
#> 13 Item_13  17.486      15      0.009  0.731
#> 14 Item_14  19.118      15      0.012  0.731
#> 15 Item_15  11.542      16      0.000  0.856
#> 16 Item_16  12.533      16      0.000  0.856
#> 17 Item_17  29.450      15      0.022  0.148
#> 18 Item_18  15.062      16      0.000  0.856
#> 19 Item_19  17.126      15      0.008  0.731
#> 20 Item_20  10.065      15      0.000  0.856
#> 21 baditem 233.217      18      0.077  0.000

# two different fit stats (with/without p-value adjustment)
itemfit(x, c('S_X2' ,'X2'), p.adjust='fdr')
#>       item      X2 df.X2 RMSEA.X2  p.X2    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1  30.835     8    0.038 0.000  16.521      15      0.007  0.731
#> 2   Item_2  27.973     8    0.035 0.001  11.718      15      0.000  0.856
#> 3   Item_3  43.995     8    0.047 0.000  22.835      15      0.016  0.480
#> 4   Item_4  33.267     8    0.040 0.000  11.703      16      0.000  0.856
#> 5   Item_5  29.474     8    0.037 0.001  15.241      15      0.003  0.829
#> 6   Item_6  21.336     8    0.029 0.007  11.981      16      0.000  0.856
#> 7   Item_7  23.122     8    0.031 0.004  23.913      16      0.016  0.480
#> 8   Item_8  25.340     8    0.033 0.002  12.743      15      0.000  0.856
#> 9   Item_9  33.775     8    0.040 0.000  16.933      15      0.008  0.731
#> 10 Item_10  22.977     8    0.031 0.004   9.199      16      0.000  0.905
#> 11 Item_11  27.282     8    0.035 0.001  17.628      15      0.009  0.731
#> 12 Item_12  23.259     8    0.031 0.004  12.199      15      0.000  0.856
#> 13 Item_13  31.527     8    0.038 0.000  17.486      15      0.009  0.731
#> 14 Item_14  27.929     8    0.035 0.001  19.118      15      0.012  0.731
#> 15 Item_15  18.469     8    0.026 0.020  11.542      16      0.000  0.856
#> 16 Item_16  25.064     8    0.033 0.002  12.533      16      0.000  0.856
#> 17 Item_17  14.833     8    0.021 0.062  29.450      15      0.022  0.148
#> 18 Item_18  17.684     8    0.025 0.025  15.062      16      0.000  0.856
#> 19 Item_19  32.585     8    0.039 0.000  17.126      15      0.008  0.731
#> 20 Item_20  37.208     8    0.043 0.000  10.065      15      0.000  0.856
#> 21 baditem 228.367     8    0.117 0.000 233.217      18      0.077  0.000
itemfit(x, c('S_X2' ,'X2'))
#>       item      X2 df.X2 RMSEA.X2  p.X2    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1  30.835     8    0.038 0.000  16.521      15      0.007  0.348
#> 2   Item_2  27.973     8    0.035 0.000  11.718      15      0.000  0.700
#> 3   Item_3  43.995     8    0.047 0.000  22.835      15      0.016  0.088
#> 4   Item_4  33.267     8    0.040 0.000  11.703      16      0.000  0.764
#> 5   Item_5  29.474     8    0.037 0.000  15.241      15      0.003  0.434
#> 6   Item_6  21.336     8    0.029 0.006  11.981      16      0.000  0.745
#> 7   Item_7  23.122     8    0.031 0.003  23.913      16      0.016  0.091
#> 8   Item_8  25.340     8    0.033 0.001  12.743      15      0.000  0.622
#> 9   Item_9  33.775     8    0.040 0.000  16.933      15      0.008  0.323
#> 10 Item_10  22.977     8    0.031 0.003   9.199      16      0.000  0.905
#> 11 Item_11  27.282     8    0.035 0.001  17.628      15      0.009  0.283
#> 12 Item_12  23.259     8    0.031 0.003  12.199      15      0.000  0.664
#> 13 Item_13  31.527     8    0.038 0.000  17.486      15      0.009  0.291
#> 14 Item_14  27.929     8    0.035 0.000  19.118      15      0.012  0.208
#> 15 Item_15  18.469     8    0.026 0.018  11.542      16      0.000  0.775
#> 16 Item_16  25.064     8    0.033 0.002  12.533      16      0.000  0.707
#> 17 Item_17  14.833     8    0.021 0.062  29.450      15      0.022  0.014
#> 18 Item_18  17.684     8    0.025 0.024  15.062      16      0.000  0.520
#> 19 Item_19  32.585     8    0.039 0.000  17.126      15      0.008  0.311
#> 20 Item_20  37.208     8    0.043 0.000  10.065      15      0.000  0.816
#> 21 baditem 228.367     8    0.117 0.000 233.217      18      0.077  0.000

# Conditional sum-score plot from S-X2 information
itemfit(x, S_X2.plot = 1) # good fit

itemfit(x, S_X2.plot = 2) # good fit

itemfit(x, S_X2.plot = 21) # bad fit


itemfit(x, 'X2') # just X2
#>       item      X2 df.X2 RMSEA.X2  p.X2
#> 1   Item_1  30.835     8    0.038 0.000
#> 2   Item_2  27.973     8    0.035 0.000
#> 3   Item_3  43.995     8    0.047 0.000
#> 4   Item_4  33.267     8    0.040 0.000
#> 5   Item_5  29.474     8    0.037 0.000
#> 6   Item_6  21.336     8    0.029 0.006
#> 7   Item_7  23.122     8    0.031 0.003
#> 8   Item_8  25.340     8    0.033 0.001
#> 9   Item_9  33.775     8    0.040 0.000
#> 10 Item_10  22.977     8    0.031 0.003
#> 11 Item_11  27.282     8    0.035 0.001
#> 12 Item_12  23.259     8    0.031 0.003
#> 13 Item_13  31.527     8    0.038 0.000
#> 14 Item_14  27.929     8    0.035 0.000
#> 15 Item_15  18.469     8    0.026 0.018
#> 16 Item_16  25.064     8    0.033 0.002
#> 17 Item_17  14.833     8    0.021 0.062
#> 18 Item_18  17.684     8    0.025 0.024
#> 19 Item_19  32.585     8    0.039 0.000
#> 20 Item_20  37.208     8    0.043 0.000
#> 21 baditem 228.367     8    0.117 0.000
itemfit(x, 'X2', method = 'ML') # X2 with maximum-likelihood estimates for traits
#>       item      X2 df.X2 RMSEA.X2  p.X2
#> 1   Item_1   9.654     8    0.010 0.290
#> 2   Item_2  16.742     8    0.023 0.033
#> 3   Item_3  17.933     8    0.025 0.022
#> 4   Item_4  31.763     8    0.039 0.000
#> 5   Item_5  31.829     8    0.039 0.000
#> 6   Item_6   4.695     8    0.000 0.790
#> 7   Item_7  14.721     8    0.021 0.065
#> 8   Item_8  14.292     8    0.020 0.074
#> 9   Item_9  18.566     8    0.026 0.017
#> 10 Item_10  13.964     8    0.019 0.083
#> 11 Item_11  29.473     8    0.037 0.000
#> 12 Item_12  16.334     8    0.023 0.038
#> 13 Item_13  24.495     8    0.032 0.002
#> 14 Item_14   6.963     8    0.000 0.541
#> 15 Item_15   7.278     8    0.000 0.507
#> 16 Item_16  14.906     8    0.021 0.061
#> 17 Item_17   5.024     8    0.000 0.755
#> 18 Item_18   5.978     8    0.000 0.650
#> 19 Item_19   5.254     8    0.000 0.730
#> 20 Item_20   8.200     8    0.004 0.414
#> 21 baditem 227.776     8    0.117 0.000
itemfit(x, group.bins=15, empirical.plot = 1, method = 'ML') #empirical item plot with 15 points

itemfit(x, group.bins=15, empirical.plot = 21, method = 'ML')


# PV and X2* statistics (parametric bootstrap stats not run to save time)
itemfit(x, 'PV_Q1')
#>       item   PV_Q1 df.PV_Q1 RMSEA.PV_Q1 p.PV_Q1
#> 1   Item_1   9.012        8       0.008   0.341
#> 2   Item_2   8.682        8       0.007   0.370
#> 3   Item_3   8.153        8       0.003   0.419
#> 4   Item_4   8.568        8       0.006   0.380
#> 5   Item_5   7.857        8       0.000   0.448
#> 6   Item_6   8.151        8       0.003   0.419
#> 7   Item_7  10.440        8       0.012   0.236
#> 8   Item_8   9.552        8       0.010   0.298
#> 9   Item_9   9.133        8       0.008   0.331
#> 10 Item_10   8.335        8       0.005   0.401
#> 11 Item_11   8.089        8       0.002   0.425
#> 12 Item_12   8.931        8       0.008   0.348
#> 13 Item_13   7.703        8       0.000   0.463
#> 14 Item_14   8.802        8       0.007   0.359
#> 15 Item_15   8.398        8       0.005   0.396
#> 16 Item_16   8.720        8       0.007   0.366
#> 17 Item_17   8.733        8       0.007   0.365
#> 18 Item_18   8.133        8       0.003   0.421
#> 19 Item_19   9.095        8       0.008   0.334
#> 20 Item_20   8.681        8       0.007   0.370
#> 21 baditem 121.260        8       0.084   0.000

if(interactive()) mirtCluster() # improve speed of bootstrap samples by running in parallel
# itemfit(x, 'PV_Q1*')
# itemfit(x, 'X2*') # Stone's 1993 statistic
# itemfit(x, 'X2*_df') # Stone's 2000 scaled statistic with df estimate

# empirical tables for X2 statistic
tabs <- itemfit(x, 'X2', return.tables=TRUE, which.items = 1)
tabs
#> $`theta = -1.4531`
#>       Observed  Expected z.Residual
#> cat_1      183 158.64077   1.933999
#> cat_2       17  41.35923  -3.787715
#> 
#> $`theta = -0.9416`
#>       Observed Expected z.Residual
#> cat_1      149 138.4335   0.898071
#> cat_2       51  61.5665  -1.346663
#> 
#> $`theta = -0.6475`
#>       Observed  Expected z.Residual
#> cat_1      132 124.64286  0.6589849
#> cat_2       68  75.35714 -0.8475141
#> 
#> $`theta = -0.3922`
#>       Observed  Expected  z.Residual
#> cat_1      112 111.77532  0.02125130
#> cat_2       88  88.22468 -0.02392012
#> 
#> $`theta = -0.1394`
#>       Observed  Expected z.Residual
#> cat_1       88  98.63138  -1.070488
#> cat_2      112 101.36862   1.055936
#> 
#> $`theta = 0.0936`
#>       Observed  Expected  z.Residual
#> cat_1       86  86.55295 -0.05943558
#> cat_2      114 113.44705  0.05191476
#> 
#> $`theta = 0.3459`
#>       Observed  Expected z.Residual
#> cat_1       61  73.91355  -1.502047
#> cat_2      139 126.08645   1.150036
#> 
#> $`theta = 0.6087`
#>       Observed  Expected z.Residual
#> cat_1       54  61.64639 -0.9738741
#> cat_2      146 138.35361  0.6500719
#> 
#> $`theta = 0.9646`
#>       Observed  Expected z.Residual
#> cat_1       41  47.01002 -0.8765583
#> cat_2      159 152.98998  0.4858974
#> 
#> $`theta = 1.5621`
#>       Observed  Expected z.Residual
#> cat_1       24  28.27477 -0.8039206
#> cat_2      176 171.72523  0.3262088
#> 

#infit/outfit statistics. method='ML' agrees better with eRm package
itemfit(raschfit, 'infit', method = 'ML') #infit and outfit stats
#>       item outfit z.outfit infit z.infit
#> 1   Item_1  0.919   -2.945 0.951  -2.699
#> 2   Item_2  0.962   -1.281 0.960  -2.010
#> 3   Item_3  0.876   -4.455 0.918  -4.332
#> 4   Item_4  0.998   -0.049 1.009   0.495
#> 5   Item_5  0.982   -0.523 0.974  -1.227
#> 6   Item_6  0.890   -2.233 0.950  -1.692
#> 7   Item_7  1.008    0.259 1.003   0.171
#> 8   Item_8  0.933   -1.743 0.961  -1.631
#> 9   Item_9  0.958   -1.519 0.964  -1.999
#> 10 Item_10  1.011    0.303 1.013   0.534
#> 11 Item_11  0.898   -2.300 0.939  -2.531
#> 12 Item_12  0.988   -0.383 1.012   0.607
#> 13 Item_13  0.991   -0.263 1.002   0.093
#> 14 Item_14  0.973   -0.841 0.974  -1.256
#> 15 Item_15  0.947   -0.943 0.993  -0.210
#> 16 Item_16  0.988   -0.271 0.985  -0.546
#> 17 Item_17  0.878   -1.532 0.960  -0.872
#> 18 Item_18  0.961   -0.759 0.978  -0.742
#> 19 Item_19  0.943   -2.060 0.974  -1.352
#> 20 Item_20  0.868   -4.736 0.911  -4.687
#> 21 baditem  1.513   16.123 1.338  16.509

#same as above, but inputting ML estimates instead (saves time for re-use)
Theta <- fscores(raschfit, method = 'ML')
itemfit(raschfit, 'infit', Theta=Theta)
#>       item outfit z.outfit infit z.infit
#> 1   Item_1  0.919   -2.945 0.951  -2.699
#> 2   Item_2  0.962   -1.281 0.960  -2.010
#> 3   Item_3  0.876   -4.455 0.918  -4.332
#> 4   Item_4  0.998   -0.049 1.009   0.495
#> 5   Item_5  0.982   -0.523 0.974  -1.227
#> 6   Item_6  0.890   -2.233 0.950  -1.692
#> 7   Item_7  1.008    0.259 1.003   0.171
#> 8   Item_8  0.933   -1.743 0.961  -1.631
#> 9   Item_9  0.958   -1.519 0.964  -1.999
#> 10 Item_10  1.011    0.303 1.013   0.534
#> 11 Item_11  0.898   -2.300 0.939  -2.531
#> 12 Item_12  0.988   -0.383 1.012   0.607
#> 13 Item_13  0.991   -0.263 1.002   0.093
#> 14 Item_14  0.973   -0.841 0.974  -1.256
#> 15 Item_15  0.947   -0.943 0.993  -0.210
#> 16 Item_16  0.988   -0.271 0.985  -0.546
#> 17 Item_17  0.878   -1.532 0.960  -0.872
#> 18 Item_18  0.961   -0.759 0.978  -0.742
#> 19 Item_19  0.943   -2.060 0.974  -1.352
#> 20 Item_20  0.868   -4.736 0.911  -4.687
#> 21 baditem  1.513   16.123 1.338  16.509
itemfit(raschfit, empirical.plot=1, Theta=Theta)

itemfit(raschfit, 'X2', return.tables=TRUE, Theta=Theta, which.items=1)
#> $`theta = -1.7718`
#>       Observed  Expected z.Residual
#> cat_1      176 166.44926  0.7402803
#> cat_2       24  33.55074 -1.6488687
#> 
#> $`theta = -1.0782`
#>       Observed  Expected z.Residual
#> cat_1      153 142.51602  0.8782018
#> cat_2       47  57.48398 -1.3827790
#> 
#> $`theta = -0.7497`
#>       Observed  Expected z.Residual
#> cat_1      138 128.19072  0.8663808
#> cat_2       62  71.80928 -1.1575689
#> 
#> $`theta = -0.4577`
#>       Observed Expected z.Residual
#> cat_1      107 114.2782 -0.6808359
#> cat_2       93  85.7218  0.7861013
#> 
#> $`theta = -0.193`
#>       Observed  Expected z.Residual
#> cat_1       88 101.13957  -1.306534
#> cat_2      112  98.86043   1.321508
#> 
#> $`theta = 0.0765`
#>       Observed Expected z.Residual
#> cat_1       72  87.7275  -1.679159
#> cat_2      128 112.2725   1.484305
#> 
#> $`theta = 0.3374`
#>       Observed  Expected z.Residual
#> cat_1       74  75.15333 -0.1330391
#> cat_2      126 124.84667  0.1032202
#> 
#> $`theta = 0.6728`
#>       Observed  Expected z.Residual
#> cat_1       53  60.18187 -0.9257732
#> cat_2      147 139.81813  0.6073733
#> 
#> $`theta = 1.0787`
#>       Observed  Expected z.Residual
#> cat_1       48  44.57924  0.5123384
#> cat_2      152 155.42076 -0.2743903
#> 
#> $`theta = 1.9249`
#>       Observed  Expected  z.Residual
#> cat_1       21  21.91506 -0.19546933
#> cat_2      179 178.08494  0.06857035
#> 

# fit a new more flexible model for the mis-fitting item
itemtype <- c(rep('2PL', 20), 'spline')
x2 <- mirt(data, 1, itemtype=itemtype)
itemfit(x2)
#>       item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1 12.815      15      0.000  0.617
#> 2   Item_2 13.818      15      0.000  0.539
#> 3   Item_3 21.773      15      0.015  0.114
#> 4   Item_4  9.812      15      0.000  0.831
#> 5   Item_5 16.714      15      0.008  0.336
#> 6   Item_6 10.301      16      0.000  0.850
#> 7   Item_7 17.704      15      0.009  0.279
#> 8   Item_8 13.631      16      0.000  0.626
#> 9   Item_9 13.613      15      0.000  0.555
#> 10 Item_10 10.990      16      0.000  0.810
#> 11 Item_11 16.276      15      0.007  0.364
#> 12 Item_12  9.509      15      0.000  0.849
#> 13 Item_13 19.283      16      0.010  0.254
#> 14 Item_14 16.699      15      0.008  0.337
#> 15 Item_15  9.408      16      0.000  0.896
#> 16 Item_16 13.767      16      0.000  0.616
#> 17 Item_17 29.885      16      0.021  0.019
#> 18 Item_18 15.189      16      0.000  0.511
#> 19 Item_19 15.454      15      0.004  0.419
#> 20 Item_20  9.263      15      0.000  0.863
#> 21 baditem 10.730      14      0.000  0.707
itemplot(x2, 21)

anova(x, x2)
#>         AIC    SABIC       HQ      BIC    logLik      X2 df p
#> x  49477.85 49579.65 49564.23 49713.09 -24696.93             
#> x2 49212.33 49318.98 49302.82 49458.77 -24562.17 269.521  2 0

#------------------------------------------------------------

#similar example to Kang and Chen 2007
a <- matrix(c(.8,.4,.7, .8, .4, .7, 1, 1, 1, 1))
d <- matrix(rep(c(2.0,0.0,-1,-1.5),10), ncol=4, byrow=TRUE)
dat <- simdata(a,d,2000, itemtype = rep('graded', 10))
head(dat)
#>      Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> [1,]      1      1      0      2      1      0      0      4      1       1
#> [2,]      1      1      0      1      2      1      2      2      2       1
#> [3,]      2      4      3      0      0      1      4      1      2       4
#> [4,]      4      2      1      1      1      2      2      4      1       4
#> [5,]      1      4      3      4      1      2      2      0      1       1
#> [6,]      2      3      2      0      1      1      4      3      4       0

mod <- mirt(dat, 1)
itemfit(mod)
#>       item    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1 107.907      97      0.008  0.211
#> 2   Item_2  92.379     108      0.000  0.858
#> 3   Item_3 104.293      99      0.005  0.338
#> 4   Item_4  99.692      98      0.003  0.433
#> 5   Item_5 123.495     108      0.008  0.146
#> 6   Item_6  99.579     102      0.000  0.549
#> 7   Item_7 100.348      96      0.005  0.361
#> 8   Item_8 125.851      95      0.013  0.019
#> 9   Item_9 104.353      96      0.007  0.263
#> 10 Item_10 102.479      95      0.006  0.282
itemfit(mod, 'X2') # less useful given inflated Type I error rates
#>       item      X2 df.X2 RMSEA.X2  p.X2
#> 1   Item_1  96.906    35    0.030 0.000
#> 2   Item_2  30.322    35    0.000 0.693
#> 3   Item_3  88.314    35    0.028 0.000
#> 4   Item_4 104.170    35    0.031 0.000
#> 5   Item_5  61.749    35    0.020 0.003
#> 6   Item_6  73.563    35    0.023 0.000
#> 7   Item_7 129.976    35    0.037 0.000
#> 8   Item_8 161.219    35    0.042 0.000
#> 9   Item_9 150.059    35    0.041 0.000
#> 10 Item_10 132.549    35    0.037 0.000
itemfit(mod, empirical.plot = 1)

itemfit(mod, empirical.plot = 1, empirical.poly.collapse=TRUE)


# collapsed tables (see mincell.X2) for X2 and G2
itemfit(mod, 'X2', return.tables = TRUE, which.items = 1)
#> $`theta = -1.4155`
#>       Observed  Expected z.Residual
#> cat_1       83 59.936242  2.9791016
#> cat_2       87 87.940142 -0.1002536
#> cat_3       15 29.043462 -2.6058534
#> cat_4        3  7.899678 -1.7432626
#> cat_5       12 15.180477 -0.8162994
#> 
#> $`theta = -0.84`
#>       Observed Expected  z.Residual
#> cat_1       52 43.49405  1.28975655
#> cat_2       89 86.14452  0.30765616
#> cat_3       37 36.90659  0.01537516
#> cat_4        8 10.99994 -0.90451902
#> cat_5       14 22.45489 -1.78423719
#> 
#> $`theta = -0.5293`
#>       Observed Expected  z.Residual
#> cat_1       47 36.08454  1.81711186
#> cat_2       83 82.59786  0.04424777
#> cat_3       40 40.85995 -0.13453173
#> cat_4       11 12.92178 -0.53461604
#> cat_5       19 27.53587 -1.62666677
#> 
#> $`theta = -0.2938`
#>       Observed Expected z.Residual
#> cat_1       32 31.15187  0.1519563
#> cat_2       84 78.88668  0.5757061
#> cat_3       42 43.50306 -0.2278856
#> cat_4        8 14.45388 -1.6975745
#> cat_5       34 32.00450  0.3527333
#> 
#> $`theta = -0.0929`
#>       Observed Expected  z.Residual
#> cat_1       27 27.39198 -0.07489488
#> cat_2       79 75.14757  0.44440319
#> cat_3       50 45.41420  0.68048584
#> cat_4       15 15.78175 -0.19678356
#> cat_5       29 36.26450 -1.20632653
#> 
#> $`theta = 0.1009`
#>       Observed Expected  z.Residual
#> cat_1       24 24.13241 -0.02695301
#> cat_2       85 71.14107  1.64312042
#> cat_3       44 46.89029 -0.42208456
#> cat_4       14 17.05348 -0.73941468
#> cat_5       33 40.78276 -1.21869558
#> 
#> $`theta = 0.2982`
#>       Observed Expected  z.Residual
#> cat_1       14 21.16423 -1.55728647
#> cat_2       67 66.76588  0.02865206
#> cat_3       55 47.96596  1.01563669
#> cat_4       16 18.30620 -0.53901140
#> cat_5       48 45.79772  0.32542419
#> 
#> $`theta = 0.5218`
#>       Observed Expected z.Residual
#> cat_1        6 18.19393 -2.8587779
#> cat_2       50 61.57518 -1.4751116
#> cat_3       54 48.61398  0.7724802
#> cat_4       31 19.63095  2.5659816
#> cat_5       59 51.98596  0.9728035
#> 
#> $`theta = 0.8378`
#>       Observed Expected z.Residual
#> cat_1       14 14.63623 -0.1663026
#> cat_2       41 54.08588 -1.7793484
#> cat_3       43 48.44227 -0.7819298
#> cat_4       26 21.23049  1.0351284
#> cat_5       76 61.60514  1.8339990
#> 
#> $`theta = 1.413`
#>       Observed  Expected z.Residual
#> cat_1        2  9.758081 -2.4835453
#> cat_2       24 40.995148 -2.6543533
#> cat_3       38 45.016259 -1.0457333
#> cat_4       27 22.907925  0.8549696
#> cat_5      109 81.322587  3.0691626
#> 

mod2 <- mirt(dat, 1, 'Rasch')
itemfit(mod2, 'infit', method = 'ML')
#>       item outfit z.outfit infit z.infit
#> 1   Item_1  0.942   -2.052 0.937  -2.555
#> 2   Item_2  1.121    3.973 1.076   2.851
#> 3   Item_3  0.956   -1.531 0.953  -1.861
#> 4   Item_4  0.956   -1.542 0.955  -1.803
#> 5   Item_5  1.046    1.602 1.042   1.613
#> 6   Item_6  0.985   -0.512 0.982  -0.706
#> 7   Item_7  0.872   -4.701 0.893  -4.497
#> 8   Item_8  0.879   -4.351 0.874  -5.228
#> 9   Item_9  0.869   -4.831 0.885  -4.838
#> 10 Item_10  0.871   -4.716 0.880  -5.006

# massive list of tables for S-X2
tables <- itemfit(mod, return.tables = TRUE)

#observed and expected total score patterns for item 1 (post collapsing)
tables$O[[1]]
#>     0  1  2  3  4
#> 4   9  3  0  0  0
#> 5   9  2  0  0  0
#> 6   6  3  0  0  0
#> 7  19 14  3  0  0
#> 8   7 15  2  0  0
#> 9  11 25  5  3  0
#> 10 23 37 15  0  8
#> 11 14 28  7  4  2
#> 12 22 34 15  5  7
#> 13 26 37 18  6  2
#> 14 25 33 22  1  9
#> 15 17 57 18  5 17
#> 16 25 53 39  6 13
#> 17 14 48 28 10 24
#> 18 12 46 31  5 25
#> 19 13 48 31 14 17
#> 20 14 42 30  8 29
#> 21  7 46 28 16 25
#> 22  6 31 23  7 26
#> 23  6 21 17  7 30
#> 24  4 16 12 12 20
#> 25  7 11 14  8 31
#> 26  1 10 17 11 27
#> 27  0  8 15  7 20
#> 28  2  7 10  5 21
#> 29  7  7  9 10  0
#> 30  3  4  5 14  0
#> 31  2  5  2 15  0
#> 32  1  2  1 16  0
#> 33  1  1  7  0  0
#> 34  4  5  0  0  0
#> 35  1 10  0  0  0
tables$E[[1]]
#>            [,1]      [,2]      [,3]      [,4]      [,5]
#>  [1,]  8.371876  3.628124        NA        NA        NA
#>  [2,]  6.449015  4.550985        NA        NA        NA
#>  [3,]  4.668553  4.331447        NA        NA        NA
#>  [4,] 16.537852 15.778090  3.684058        NA        NA
#>  [5,]  9.779774 10.996109  3.224117        NA        NA
#>  [6,] 15.929455 20.654401  5.433298  1.982846        NA
#>  [7,] 26.722903 39.327209 11.805280  2.325737  2.818871
#>  [8,] 15.753759 25.999629  8.785013  1.902386  2.559213
#>  [9,] 21.154440 38.762495 14.599044  3.435028  5.048993
#> [10,] 20.188893 40.717091 16.959939  4.301767  6.832311
#> [11,] 18.168198 40.046087 18.322356  4.979879  8.483480
#> [12,] 20.464989 49.026262 24.504249  7.100258 12.904242
#> [13,] 21.690574 56.195917 30.560139  9.402698 18.150672
#> [14,] 17.553087 48.953482 28.865580  9.405903 19.221947
#> [15,] 14.928592 44.652727 28.455203  9.800241 21.163237
#> [16,] 13.643669 43.646203 29.983954 10.894262 24.831912
#> [17,] 12.034088 41.055718 30.355083 11.621103 27.934008
#> [18,] 10.498388 38.100142 30.265686 12.204382 30.931403
#> [19,]  7.010017 27.028668 23.031766  9.778429 26.151120
#> [20,]  5.321756 21.776217 19.896934  8.891337 25.113756
#> [21,]  3.646290 15.810044 15.485847  7.289498 21.768321
#> [22,]  3.482645 16.007509 16.795027  8.336147 26.378671
#> [23,]  2.761141 13.471482 15.154926  7.935126 26.677325
#> [24,]  1.767793  9.148628 11.056404  6.120002 21.907174
#> [25,]  1.327109  7.308847  9.487043  5.568693 21.308309
#> [26,]  5.494398  6.573482  4.095496 16.836624        NA
#> [27,]  3.692949  4.841253  3.216615 14.249183        NA
#> [28,]  2.862159  4.106003  2.933149 14.098689        NA
#> [29,]  1.950344  3.107534  2.383096 12.559026        NA
#> [30,]  1.938071  1.041448  6.020481        NA        NA
#> [31,]  2.591464  6.408536        NA        NA        NA
#> [32,]  2.388106  8.611894        NA        NA        NA

# can also select specific items
# itemfit(mod, return.tables = TRUE, which.items=1)

# fit stats with missing data (run in parallel using all cores)
dat[sample(1:prod(dim(dat)), 100)] <- NA
raschfit <- mirt(dat, 1, itemtype='Rasch')
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -29553.769, -29553.767, -29553.766

# use only valid data by removing rows with missing terms
itemfit(raschfit, c('S_X2', 'infit'), na.rm = TRUE)
#> Sample size after row-wise response data removal: 1904
#>       item outfit z.outfit infit z.infit    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1  0.904   -3.858 0.910  -3.834 114.996      97      0.010  0.103
#> 2   Item_2  1.002    0.089 1.000   0.011 149.768      98      0.017  0.001
#> 3   Item_3  0.916   -3.219 0.926  -2.995 115.615      98      0.010  0.108
#> 4   Item_4  0.918   -3.217 0.926  -3.063 106.840      98      0.007  0.254
#> 5   Item_5  0.964   -1.335 0.975  -1.000 121.797      98      0.011  0.052
#> 6   Item_6  0.928   -2.832 0.938  -2.549  99.605      98      0.003  0.436
#> 7   Item_7  0.860   -5.900 0.872  -5.684 112.401      97      0.009  0.136
#> 8   Item_8  0.856   -5.786 0.868  -5.680 120.106      96      0.011  0.049
#> 9   Item_9  0.861   -5.805 0.871  -5.668 120.279      98      0.011  0.063
#> 10 Item_10  0.862   -5.664 0.872  -5.570 123.828      97      0.012  0.034

# note that X2, G2, PV-Q1, and X2* do not require complete datasets
thetas <- fscores(raschfit, method = 'ML') # save for faster computations
itemfit(raschfit, c('X2', 'G2'), Theta=thetas)
#>       item      X2 df.X2 RMSEA.X2  p.X2     G2 df.G2 RMSEA.G2  p.G2
#> 1   Item_1  44.431    36    0.011 0.158 45.684    36    0.012 0.129
#> 2   Item_2 117.945    36    0.034 0.000 93.181    36    0.028 0.000
#> 3   Item_3  39.058    36    0.007 0.334 39.057    36    0.007 0.334
#> 4   Item_4  39.690    36    0.007 0.309 40.844    36    0.008 0.266
#> 5   Item_5  67.909    36    0.021 0.001 66.774    36    0.021 0.001
#> 6   Item_6  59.650    36    0.018 0.008 57.086    36    0.017 0.014
#> 7   Item_7  58.249    36    0.018 0.011 62.237    36    0.019 0.004
#> 8   Item_8  72.498    36    0.023 0.000 81.635    35    0.026 0.000
#> 9   Item_9  53.188    36    0.015 0.032 55.767    36    0.017 0.019
#> 10 Item_10  45.192    36    0.011 0.140 46.176    36    0.012 0.119
itemfit(raschfit, empirical.plot=1, Theta=thetas)

itemfit(raschfit, 'X2', return.tables=TRUE, which.items=1, Theta=thetas)
#> $`theta = -0.8993`
#>       Observed  Expected z.Residual
#> cat_1       81 84.940198 -0.4275249
#> cat_2       93 88.292667  0.5009710
#> cat_3       19 22.320943 -0.7029188
#> cat_4        2  3.263241 -0.6992969
#> cat_5        7  3.182951  2.1395024
#> 
#> $`theta = -0.4529`
#>       Observed  Expected   z.Residual
#> cat_1       56 54.454572  0.209426476
#> cat_2       82 88.452154 -0.686041721
#> cat_3       35 34.942905  0.009658682
#> cat_4       12  7.982856  1.421799080
#> cat_5       13 12.167513  0.238658446
#> 
#> $`theta = -0.2632`
#>       Observed Expected   z.Residual
#> cat_1       44 42.69361  0.199936839
#> cat_2       88 83.83572  0.454805610
#> cat_3       40 40.03795 -0.005997802
#> cat_4        8 11.05766 -0.919512955
#> cat_5       18 20.37506 -0.526169818
#> 
#> $`theta = -0.1421`
#>       Observed Expected z.Residual
#> cat_1       37 35.62333  0.2306553
#> cat_2       82 78.95564  0.3426138
#> cat_3       49 42.56066  0.9870459
#> cat_4        7 13.26729 -1.7206347
#> cat_5       23 27.59309 -0.8743889
#> 
#> $`theta = -0.0391`
#>       Observed Expected  z.Residual
#> cat_1       15 29.99216 -2.73753909
#> cat_2       75 73.68700  0.15295710
#> cat_3       48 44.03019  0.59826666
#> cat_4       15 15.21454 -0.05500261
#> cat_5       45 35.07611  1.67562224
#> 
#> $`theta = 0.0602`
#>       Observed Expected  z.Residual
#> cat_1       23 24.97644 -0.39547463
#> cat_2       73 67.77191  0.63506492
#> cat_3       49 44.72449  0.63931491
#> cat_4       17 17.06828 -0.01652792
#> cat_5       36 43.45887 -1.13144615
#> 
#> $`theta = 0.1426`
#>       Observed Expected z.Residual
#> cat_1       17 21.17127 -0.9065572
#> cat_2       76 62.38095  1.7243311
#> cat_3       48 44.70268  0.4931671
#> cat_4       21 18.52524  0.5749780
#> cat_5       36 51.21985 -2.1266265
#> 
#> $`theta = 0.2521`
#>       Observed Expected  z.Residual
#> cat_1       14 16.66587 -0.65301681
#> cat_2       57 54.78916  0.29868205
#> cat_3       43 43.80644 -0.12184428
#> cat_4       20 20.25490 -0.05663677
#> cat_5       64 62.48363  0.19183249
#> 
#> $`theta = 0.4033`
#>       Observed Expected z.Residual
#> cat_1       10 11.54139 -0.4537163
#> cat_2       34 44.13332 -1.5253468
#> cat_3       51 41.04418  1.5540013
#> cat_4       26 22.07421  0.8355731
#> cat_5       77 79.20690 -0.2479707
#> 
#> $`theta = 0.6948`
#>       Observed   Expected z.Residual
#> cat_1        4   5.190594 -0.5225830
#> cat_2       26  26.568167 -0.1102289
#> cat_3       32  33.073689 -0.1866968
#> cat_4       29  23.809615  1.0637104
#> cat_5      112 114.357935 -0.2204950
#> 

# }
```
