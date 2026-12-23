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
#> 1   Item_1   9.009        8       0.008   0.342
#> 2   Item_2   9.446        8       0.010   0.306
#> 3   Item_3   7.175        8       0.000   0.518
#> 4   Item_4   8.464        8       0.005   0.390
#> 5   Item_5   8.762        8       0.007   0.363
#> 6   Item_6   9.414        8       0.009   0.309
#> 7   Item_7   8.660        8       0.006   0.372
#> 8   Item_8   8.268        8       0.004   0.408
#> 9   Item_9   9.010        8       0.008   0.341
#> 10 Item_10   6.873        8       0.000   0.550
#> 11 Item_11   9.872        8       0.011   0.274
#> 12 Item_12   9.214        8       0.009   0.325
#> 13 Item_13   8.865        8       0.007   0.354
#> 14 Item_14   9.088        8       0.008   0.335
#> 15 Item_15   8.585        8       0.006   0.378
#> 16 Item_16   8.833        8       0.007   0.357
#> 17 Item_17   8.419        8       0.005   0.394
#> 18 Item_18   7.999        8       0.000   0.434
#> 19 Item_19   8.742        8       0.007   0.365
#> 20 Item_20   7.823        8       0.000   0.451
#> 21 baditem 118.594        8       0.083   0.000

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
#> cat_1      177 166.44926  0.8177906
#> cat_2       23  33.55074 -1.8215117
#> 
#> $`theta = -1.0782`
#>       Observed  Expected z.Residual
#> cat_1      145 142.51602  0.2080732
#> cat_2       55  57.48398 -0.3276232
#> 
#> $`theta = -0.7497`
#>       Observed  Expected z.Residual
#> cat_1      135 128.19072  0.6014131
#> cat_2       65  71.80928 -0.8035463
#> 
#> $`theta = -0.4577`
#>       Observed Expected z.Residual
#> cat_1      118 114.2782  0.3481537
#> cat_2       82  85.7218 -0.4019824
#> 
#> $`theta = -0.193`
#>       Observed  Expected z.Residual
#> cat_1       85 101.13957  -1.604839
#> cat_2      115  98.86043   1.623232
#> 
#> $`theta = 0.0765`
#>       Observed Expected z.Residual
#> cat_1       80  87.7275 -0.8250327
#> cat_2      120 112.2725  0.7292935
#> 
#> $`theta = 0.3374`
#>       Observed  Expected  z.Residual
#> cat_1       75  75.15333 -0.01768688
#> cat_2      125 124.84667  0.01372261
#> 
#> $`theta = 0.6728`
#>       Observed  Expected z.Residual
#> cat_1       49  60.18187 -1.4413901
#> cat_2      151 139.81813  0.9456548
#> 
#> $`theta = 1.0787`
#>       Observed  Expected z.Residual
#> cat_1       46  44.57924  0.2127923
#> cat_2      154 155.42076 -0.1139640
#> 
#> $`theta = 1.9249`
#>       Observed  Expected z.Residual
#> cat_1       20  21.91506 -0.4090828
#> cat_2      180 178.08494  0.1435056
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
#> [1,]      4      0      1      4      1      4      3      2      1       4
#> [2,]      2      1      1      3      2      4      2      1      4       2
#> [3,]      2      2      3      0      0      0      4      4      4       4
#> [4,]      1      2      4      1      2      2      2      2      0       4
#> [5,]      1      3      0      2      1      4      4      4      3       1
#> [6,]      1      3      3      2      3      1      1      2      0       1

mod <- mirt(dat, 1)
itemfit(mod)
#>       item    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1 143.012     103      0.014  0.006
#> 2   Item_2  85.588     109      0.000  0.953
#> 3   Item_3 110.829     105      0.005  0.330
#> 4   Item_4 121.138     103      0.009  0.107
#> 5   Item_5 107.873     111      0.000  0.566
#> 6   Item_6  93.903     102      0.000  0.704
#> 7   Item_7 113.556      99      0.009  0.150
#> 8   Item_8 100.873      99      0.003  0.429
#> 9   Item_9  83.225      98      0.000  0.857
#> 10 Item_10 104.411      99      0.005  0.335
itemfit(mod, 'X2') # less useful given inflated Type I error rates
#>       item      X2 df.X2 RMSEA.X2  p.X2
#> 1   Item_1  93.610    35    0.029 0.000
#> 2   Item_2  44.063    35    0.011 0.140
#> 3   Item_3  80.871    35    0.026 0.000
#> 4   Item_4  90.507    35    0.028 0.000
#> 5   Item_5  35.645    35    0.003 0.438
#> 6   Item_6  97.576    35    0.030 0.000
#> 7   Item_7 129.631    35    0.037 0.000
#> 8   Item_8 131.227    35    0.037 0.000
#> 9   Item_9 139.997    35    0.039 0.000
#> 10 Item_10 117.609    35    0.034 0.000
itemfit(mod, empirical.plot = 1)

itemfit(mod, empirical.plot = 1, empirical.poly.collapse=TRUE)


# collapsed tables (see mincell.X2) for X2 and G2
itemfit(mod, 'X2', return.tables = TRUE, which.items = 1)
#> $`theta = -1.4694`
#>       Observed  Expected z.Residual
#> cat_1       98 65.014343  4.0909159
#> cat_2       76 88.464140 -1.3251917
#> cat_3       12 26.778019 -2.8557948
#> cat_4        7  6.657876  0.1325913
#> cat_5        7 13.085621 -1.6823167
#> 
#> $`theta = -0.8521`
#>       Observed Expected z.Residual
#> cat_1       65 45.50647  2.8897079
#> cat_2       87 88.21568 -0.1294333
#> cat_3       29 35.89897 -1.1514452
#> cat_4        6  9.83559 -1.2230155
#> cat_5       13 20.54329 -1.6642781
#> 
#> $`theta = -0.5478`
#>       Observed Expected z.Residual
#> cat_1       35 37.54939 -0.4160390
#> cat_2       97 85.02921  1.2981920
#> cat_3       34 40.25733 -0.9862029
#> cat_4        5 11.70264 -1.9593131
#> cat_5       29 25.46145  0.7012682
#> 
#> $`theta = -0.3147`
#>       Observed Expected z.Residual
#> cat_1       27 32.21088 -0.9181424
#> cat_2       91 81.39435  1.0647055
#> cat_3       40 43.28219 -0.4988945
#> cat_4       15 13.23204  0.4860244
#> cat_5       27 29.88053 -0.5269614
#> 
#> $`theta = -0.0995`
#>       Observed Expected z.Residual
#> cat_1       23 27.84304 -0.9178246
#> cat_2       73 77.27162 -0.4859396
#> cat_3       60 45.69398  2.1163589
#> cat_4       12 14.68742 -0.7012330
#> cat_5       32 34.50395 -0.4262757
#> 
#> $`theta = 0.1115`
#>       Observed Expected  z.Residual
#> cat_1       23 24.05482 -0.21506848
#> cat_2       73 72.66481  0.03932196
#> cat_3       50 47.59508  0.34859436
#> cat_4       16 16.11764 -0.02930205
#> cat_5       38 39.56766 -0.24921960
#> 
#> $`theta = 0.3292`
#>       Observed Expected   z.Residual
#> cat_1       18 20.61974 -0.576921342
#> cat_2       69 67.48421  0.184517799
#> cat_3       49 48.98285  0.002450732
#> cat_4       24 17.55212  1.539048688
#> cat_5       40 45.36109 -0.795996264
#> 
#> $`theta = 0.5566`
#>       Observed Expected  z.Residual
#> cat_1        6 17.50168 -2.74929551
#> cat_2       59 61.79028 -0.35496676
#> cat_3       56 49.73280  0.88869399
#> cat_4       19 18.94771  0.01201273
#> cat_5       60 52.02753  1.10528986
#> 
#> $`theta = 0.851`
#>       Observed Expected z.Residual
#> cat_1        7 14.10139 -1.8910908
#> cat_2       46 54.28386 -1.1243390
#> cat_3       48 49.57720 -0.2239987
#> cat_4       26 20.49223  1.2166930
#> cat_5       73 61.54532  1.4601092
#> 
#> $`theta = 1.4356`
#>       Observed  Expected z.Residual
#> cat_1        6  9.090008 -1.0248905
#> cat_2       25 40.096661 -2.3841128
#> cat_3       44 45.692363 -0.2503639
#> cat_4       21 22.205326 -0.2557856
#> cat_5      104 82.915642  2.3154860
#> 

mod2 <- mirt(dat, 1, 'Rasch')
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -29585.649, -29585.646, -29585.645
itemfit(mod2, 'infit', method = 'ML')
#>       item outfit z.outfit infit z.infit
#> 1   Item_1  0.959   -1.404 0.946  -2.138
#> 2   Item_2  1.098    3.229 1.074   2.794
#> 3   Item_3  0.962   -1.324 0.961  -1.572
#> 4   Item_4  0.946   -1.864 0.932  -2.701
#> 5   Item_5  1.121    3.946 1.094   3.498
#> 6   Item_6  0.917   -2.899 0.917  -3.294
#> 7   Item_7  0.864   -4.826 0.881  -4.896
#> 8   Item_8  0.873   -4.654 0.880  -5.023
#> 9   Item_9  0.876   -4.465 0.887  -4.694
#> 10 Item_10  0.883   -4.253 0.892  -4.516

# massive list of tables for S-X2
tables <- itemfit(mod, return.tables = TRUE)

#observed and expected total score patterns for item 1 (post collapsing)
tables$O[[1]]
#>     0  1  2  3  4
#> 4  12  3  0  0  0
#> 5   6  1  0  0  0
#> 6   8 17  1  0  0
#> 7  12 16  5  0  0
#> 8  22  8  0  0  0
#> 9  30 20  3  3  1
#> 10 19 27  9  1  7
#> 11 16 32  9  4  0
#> 12 17 40 17  1  5
#> 13 25 51 15  4  8
#> 14 22 44 14  3  8
#> 15 22 46 22  5 14
#> 16 14 41 32  8 24
#> 17 11 42 31  8 10
#> 18 11 57 25  7 25
#> 19 17 41 37 11 15
#> 20 11 35 28 12 26
#> 21 10 32 32  8 22
#> 22  5 32 18 15 29
#> 23  2 23 17  7 33
#> 24  2 30 22  9 23
#> 25  3 15 19  7 28
#> 26  3 12 16 11 23
#> 27  4 13 12  4 19
#> 28  3  6  9  5 18
#> 29  3  6  2 17  0
#> 30  3 10  2 21  0
#> 31  1  2  1 13  0
#> 32  1  4  5  6  0
#> 33  3  4  4  5  0
#> 34  1  3  1 11  0
#> 35  2  6  0  0  0
#> 36  2  6  0  0  0
tables$E[[1]]
#>            [,1]      [,2]      [,3]      [,4]      [,5]
#>  [1,] 11.022709  3.977291        NA        NA        NA
#>  [2,]  4.102085  2.897915        NA        NA        NA
#>  [3,] 13.497342 10.611308  1.891350        NA        NA
#>  [4,] 15.183327 14.492957  3.323716        NA        NA
#>  [5,] 12.248693 13.799845  3.951463        NA        NA
#>  [6,] 20.680867 26.919833  6.924169  1.157915  1.317217
#>  [7,] 20.331401 30.096253  8.831827  1.641633  2.098886
#>  [8,] 17.516682 29.134534  9.626649  1.959184  2.762951
#>  [9,] 20.446220 37.827616 13.941394  3.073136  4.711634
#> [10,] 23.437247 47.808683 19.505333  4.622831  7.625907
#> [11,] 18.436415 41.164932 18.468406  4.680172  8.250075
#> [12,] 19.651305 47.753727 23.431641  6.318893 11.844435
#> [13,] 19.076804 50.195921 26.830004  7.670574 15.226697
#> [14,] 14.528638 41.193227 23.903618  7.227340 15.147176
#> [15,] 15.800030 48.084111 30.191653  9.636619 21.287587
#> [16,] 13.545189 44.114431 29.894513 10.055126 23.390741
#> [17,] 11.079537 38.498859 28.109293  9.951807 24.360504
#> [18,]  9.069265 33.528771 26.329386  9.808934 25.263644
#> [19,]  7.582329 29.779771 25.108527  9.839898 26.689475
#> [20,]  5.490935 22.880944 20.702014  8.531544 24.394563
#> [21,]  5.011645 22.117239 21.466671  9.310067 28.094378
#> [22,]  3.627405 16.955724 17.637111  8.058074 25.721686
#> [23,]  2.806246 13.908859 15.517274  7.471309 25.296312
#> [24,]  1.907648 10.014859 12.004690  6.103595 21.969208
#> [25,]  1.262350  7.040863  9.063573  4.880961 18.752253
#> [26,]  4.945574  5.875563  3.353836 13.825026        NA
#> [27,]  5.455826  7.095527  4.313423 19.135224        NA
#> [28,]  2.177328  3.093570  2.018934  9.710169        NA
#> [29,]  1.685936  2.659635  1.858787  9.795642        NA
#> [30,]  1.334950  2.384945  1.813030 10.467076        NA
#> [31,]  1.040436  2.042346  1.733876 11.183343        NA
#> [32,]  2.050813  5.949187        NA        NA        NA
#> [33,]  1.369233  6.630767        NA        NA        NA

# can also select specific items
# itemfit(mod, return.tables = TRUE, which.items=1)

# fit stats with missing data (run in parallel using all cores)
dat[sample(1:prod(dim(dat)), 100)] <- NA
raschfit <- mirt(dat, 1, itemtype='Rasch')
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -29434.31, -29434.307, -29434.306

# use only valid data by removing rows with missing terms
itemfit(raschfit, c('S_X2', 'infit'), na.rm = TRUE)
#> Sample size after row-wise response data removal: 1901
#>       item outfit z.outfit infit z.infit    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1  0.906   -3.622 0.911  -3.656 155.063     102      0.017  0.001
#> 2   Item_2  0.997   -0.102 1.004   0.150 146.687     103      0.015  0.003
#> 3   Item_3  0.917   -3.278 0.919  -3.382 114.790     103      0.008  0.201
#> 4   Item_4  0.884   -4.444 0.896  -4.288 121.468     102      0.010  0.092
#> 5   Item_5  1.006    0.239 1.009   0.353 204.493     103      0.023  0.000
#> 6   Item_6  0.880   -4.512 0.895  -4.213  93.807     103      0.000  0.730
#> 7   Item_7  0.852   -5.849 0.866  -5.663 129.864     102      0.012  0.033
#> 8   Item_8  0.862   -5.633 0.870  -5.604 120.872     102      0.010  0.098
#> 9   Item_9  0.855   -5.838 0.867  -5.719  96.802     102      0.000  0.627
#> 10 Item_10  0.852   -6.124 0.863  -6.016 111.847     101      0.008  0.217

# note that X2, G2, PV-Q1, and X2* do not require complete datasets
thetas <- fscores(raschfit, method = 'ML') # save for faster computations
itemfit(raschfit, c('X2', 'G2'), Theta=thetas)
#>       item     X2 df.X2 RMSEA.X2  p.X2     G2 df.G2 RMSEA.G2  p.G2
#> 1   Item_1 48.317    36    0.013 0.082 52.518    36    0.015 0.037
#> 2   Item_2 78.596    36    0.024 0.000 71.576    36    0.022 0.000
#> 3   Item_3 61.741    36    0.019 0.005 61.396    36    0.019 0.005
#> 4   Item_4 36.902    36    0.004 0.427 36.651    36    0.003 0.438
#> 5   Item_5 90.596    36    0.028 0.000 79.057    36    0.024 0.000
#> 6   Item_6 40.927    36    0.008 0.263 41.376    36    0.009 0.248
#> 7   Item_7 71.264    36    0.022 0.000 77.307    35    0.025 0.000
#> 8   Item_8 51.410    36    0.015 0.046 53.175    36    0.015 0.032
#> 9   Item_9 58.773    36    0.018 0.010 60.547    36    0.018 0.006
#> 10 Item_10 45.632    36    0.012 0.130 48.750    36    0.013 0.076
itemfit(raschfit, empirical.plot=1, Theta=thetas)

itemfit(raschfit, 'X2', return.tables=TRUE, which.items=1, Theta=thetas)
#> $`theta = -0.9752`
#>       Observed  Expected z.Residual
#> cat_1       98 89.199982  0.9317538
#> cat_2       84 87.323389 -0.3556444
#> cat_3       13 20.552486 -1.6659338
#> cat_4        4  2.584686  0.8803366
#> cat_5        3  2.339457  0.4318607
#> 
#> $`theta = -0.4747`
#>       Observed  Expected z.Residual
#> cat_1       51 55.806146 -0.6433628
#> cat_2       96 90.115691  0.6198624
#> cat_3       34 34.985393 -0.1665966
#> cat_4        6  7.257429 -0.4667585
#> cat_5       12 10.835341  0.3538161
#> 
#> $`theta = -0.2825`
#>       Observed Expected z.Residual
#> cat_1       48 43.94951  0.6109851
#> cat_2       96 86.00685  1.0775466
#> cat_3       31 40.46504 -1.4879297
#> cat_4        8 10.17271 -0.6812136
#> cat_5       16 18.40590 -0.5607877
#> 
#> $`theta = -0.151`
#>       Observed Expected z.Residual
#> cat_1       29 36.29961 -1.2115704
#> cat_2       73 81.02364 -0.8913859
#> cat_3       49 43.48000  0.8371327
#> cat_4       12 12.46743 -0.1323825
#> cat_5       36 25.72931  2.0248149
#> 
#> $`theta = -0.0334`
#>       Observed Expected  z.Residual
#> cat_1       20 29.92815 -1.81479776
#> cat_2       84 75.13795  1.02236174
#> cat_3       53 45.35308  1.13548914
#> cat_4       15 14.62729  0.09745036
#> cat_5       27 33.95353 -1.19333604
#> 
#> $`theta = 0.0651`
#>       Observed Expected z.Residual
#> cat_1       21 25.01634 -0.8030049
#> cat_2       71 69.30678  0.2033881
#> cat_3       56 46.16318  1.4477949
#> cat_4       15 16.42954 -0.3526820
#> cat_5       36 42.08417 -0.9378683
#> 
#> $`theta = 0.1643`
#>       Observed Expected z.Residual
#> cat_1       21 20.52599  0.1046252
#> cat_2       67 62.79483  0.5306667
#> cat_3       43 46.18613 -0.4688221
#> cat_4       22 18.15136  0.9033443
#> cat_5       46 51.34169 -0.7454937
#> 
#> $`theta = 0.2768`
#>       Observed Expected  z.Residual
#> cat_1        4 16.04263 -3.00665445
#> cat_2       59 54.92458  0.54990676
#> cat_3       49 45.20911  0.56380477
#> cat_4       20 19.88359  0.02610601
#> cat_5       67 62.94010  0.51174315
#> 
#> $`theta = 0.4165`
#>       Observed Expected    z.Residual
#> cat_1        8 11.43072 -1.0147252660
#> cat_2       45 45.00341 -0.0005088043
#> cat_3       50 42.59761  1.1341724195
#> cat_4       25 21.54442  0.7444807087
#> cat_5       71 78.42383 -0.8383089445
#> 
#> $`theta = 0.7406`
#>       Observed  Expected  z.Residual
#> cat_1        6   4.63017  0.63660227
#> cat_2       21  25.20527 -0.83762254
#> cat_3       43  32.98783  1.74321619
#> cat_4       23  23.06885 -0.01433414
#> cat_5      109 116.10788 -0.65964339
#> 

# }
```
