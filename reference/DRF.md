# Measure the size and impact of differential functioning

Describes how much the expected scores of an item (DIF), a bundle of
items (DBF), or a whole test (DTF) differ between two groups of people
with the same latent trait values. Whereas
[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md) tests
whether differences between groups exist, this function focuses on how
large and practically important they are. The input is a model fitted
with
[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md).

## Usage

``` r
DRF(
  mod,
  draws = NULL,
  focal_items = 1L:extract.mirt(mod, "nitems"),
  param_set = NULL,
  den.type = "marginal",
  best_fitting = FALSE,
  CI = 0.95,
  npts = 1000,
  quadpts = NULL,
  theta_lim = c(-6, 6),
  Theta_nodes = NULL,
  plot = FALSE,
  DIF = FALSE,
  DIF.cats = FALSE,
  groups2test = "all",
  pairwise = FALSE,
  simplify = TRUE,
  p.adjust = "none",
  par.strip.text = list(cex = 0.7),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  verbose = interactive(),
  ...
)
```

## Arguments

- mod:

  a multipleGroup object which estimated only 2 groups

- draws:

  number of plausible parameter sets to draw when computing hypothesis
  tests and confidence intervals (100 or more). Requires that the model
  was fitted with standard errors, unless `param_set` is supplied

- focal_items:

  a character/numeric vector indicating which items to include in the
  DRF tests. The default uses all of the items (note that including
  anchors in the focal items has no effect because they are exactly
  equal across groups). Selecting fewer items will result in tests of
  'differential bundle functioning'

- param_set:

  an N x p matrix of plausible parameter values (e.g., obtained from
  [`draw_parameters`](https://philchalmers.github.io/mirt/reference/draw_parameters.md),
  the bootstrap, or MCMC). If supplied, these are used instead of
  drawing new values. Computing these once in advance saves time when
  DIF, DBF, and DTF are all evaluated for the same model (especially
  when using the bootstrap)

- den.type:

  character specifying how the density of the latent traits is computed.
  Default is `'marginal'` to combine the information from both groups,
  `'focal'` for just the focal group, and `'reference'` for the
  reference group

- best_fitting:

  logical; use the latent trait distribution that was assumed when
  fitting the model (Gaussian by default)? This is much faster, however
  the results depend more on this assumption being correct. Default is
  FALSE, which uses the empirical histogram approach

- CI:

  range of confidence interval when using draws input

- npts:

  number of points to use for plotting. Default is 1000

- quadpts:

  number of quadrature nodes to use when constructing DRF statistics.
  Default is extracted from the input model object

- theta_lim:

  lower and upper limits of the latent trait (theta) to be evaluated,
  and is used in conjunction with `quadpts` and `npts`

- Theta_nodes:

  an optional matrix of Theta values at which to evaluate the difference
  between the groups, instead of averaging across the latent trait.
  Useful when following up a large sDRF or uDRF statistic to determine
  where the groups differ the most. Confidence intervals are included
  when `draws` are used

- plot:

  logical; plot the difference between the groups across the latent
  trait or, if `DIF = TRUE`, the selected items as a faceted plot of
  individual items? If plausible parameter sets were obtained/supplied
  then confidence intervals will be included

- DIF:

  logical; compute the statistics separately for each item? This can be
  used as a DIF detection method, and the associated plots help to
  understand the DIF within each item

- DIF.cats:

  logical; same as `DIF = TRUE`, however the computations are performed
  on the probability of each response category rather than the item
  scores. Only useful for understanding DIF in polytomous items

- groups2test:

  when more than 2 groups are being investigated which two groups should
  be compared?

- pairwise:

  logical; perform all pairwise comparisons when there are more than two
  groups?

- simplify:

  logical; attempt to simplify the output rather than returning larger
  lists?

- p.adjust:

  how to adjust the p-values for multiple testing, passed to the
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) function. Adjusted
  values are located in the `adj_pvals` element of the output. Only
  applicable when `DIF = TRUE`

- par.strip.text:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- par.settings:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- auto.key:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- verbose:

  logical; include additional information in the console?

- ...:

  additional arguments to be passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

## Details

Three effect sizes are returned (Chalmers, 2018). The signed statistic
(sDRF) is the average difference between the groups, where differences
in opposite directions can cancel out; it reflects the overall bias in
favor of one group. The unsigned statistic (uDRF) is the average
absolute difference, so nothing cancels out. The dDRF statistic is
similar to uDRF, but gives more weight to larger differences. These can
be viewed as IRT versions of the SIBTEST and CSIBTEST statistics (see
[`SIBTEST`](https://philchalmers.github.io/mirt/reference/SIBTEST.md)).

Hypothesis tests and confidence intervals are available with the `draws`
input. These require that the multiple-group model was fitted with
`SE = TRUE`, or that a set of plausible parameter values is supplied
(see `param_set`).

## Technical details

The effect sizes are defined as \$\$sDRF = \int
\[S(C\|\bm{\Psi}^{(F)},\theta) - S(C\|\bm{\Psi}^{(R)},\theta)\]
f(\theta)d\theta,\$\$ \$\$uDRF = \int \|S(C\|\bm{\Psi}^{(F)},\theta) -
S(C\|\bm{\Psi}^{(R)},\theta)\| f(\theta)d\theta,\$\$ and \$\$dDRF =
\sqrt{\int \[S(C\|\bm{\Psi}^{(F)},\theta) -
S(C\|\bm{\Psi}^{(R)},\theta)\]^2 f(\theta)d\theta}\$\$ where \\S(.)\\
are the expected scores implied by the model for the focal (\\F\\) and
reference (\\R\\) groups. The latent trait density, \\f(\theta)\\, is
either estimated from the data using an empirical histogram (default),
or is the distribution assumed when the model was fitted (typically
Gaussian; see `best_fitting`). Note that, unlike in Chalmers (2018), the
reference group is subtracted from the focal group. This is consistent
with similar effect size statistics, such as SIBTEST, DFIT, Wainer's
measures of impact, etc, which in general can be seen as special-case
estimators of this family.

For unidimensional models, standardized versions of the effect sizes are
also reported as `DRF*` values, which are in a Cohen's d type metric.
These are obtained by dividing by the (pooled) standard deviation of the
expected scores, assuming a normally distributed trait with each group's
estimated mean and variance (see
[`marginal_moments`](https://philchalmers.github.io/mirt/reference/marginal_moments.md)).
They are model-based versions of the `ESSD` and `ETSSD` statistics in
[`empirical_ES`](https://philchalmers.github.io/mirt/reference/empirical_ES.md)
(see Meade, 2010).

## References

Chalmers, R. P. (2018). Model-Based Measures for Detecting and
Quantifying Response Bias. *Psychometrika, 83*(3), 696-732.
[doi:10.1007/s11336-018-9626-9](https://doi.org/10.1007/s11336-018-9626-9)

## See also

[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

set.seed(1234)
n <- 30
N <- 500

# only first 5 items as anchors
model <- 'F = 1-30
          CONSTRAINB = (1-5, a1), (1-5, d)'

a <- matrix(1, n)
d <- matrix(rnorm(n), n)
group <- c(rep('Group_1', N), rep('Group_2', N))

## -------------
# groups completely equal
dat1 <- simdata(a, d, N, itemtype = 'dich')
dat2 <- simdata(a, d, N, itemtype = 'dich')
dat <- rbind(dat1, dat2)
mod <- multipleGroup(dat, model, group=group, SE=TRUE,
                     invariance=c('free_means', 'free_var'))
plot(mod)

plot(mod, which.items = 6:10) #DBF

plot(mod, type = 'itemscore')

plot(mod, type = 'itemscore', which.items = 10:15)


# empirical histogram approach
DRF(mod)
#>            groups n_focal_items  sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 0.025 0.028 0.039 0.004 0.005 0.007
DRF(mod, focal_items = 6:10) #DBF
#>            groups n_focal_items sDRF uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2             5 0.04 0.04 0.044 0.038 0.038 0.042
DRF(mod, DIF=TRUE)
#>             groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1  Group_1,Group_2  Item_1  0.000 0.000 0.000  0.000 0.000 0.000
#> 2  Group_1,Group_2  Item_2  0.000 0.000 0.000  0.000 0.000 0.000
#> 3  Group_1,Group_2  Item_3  0.000 0.000 0.000  0.000 0.000 0.000
#> 4  Group_1,Group_2  Item_4  0.000 0.000 0.000  0.000 0.000 0.000
#> 5  Group_1,Group_2  Item_5  0.000 0.000 0.000  0.000 0.000 0.000
#> 6  Group_1,Group_2  Item_6 -0.015 0.015 0.015 -0.063 0.063 0.066
#> 7  Group_1,Group_2  Item_7 -0.007 0.011 0.012 -0.035 0.052 0.058
#> 8  Group_1,Group_2  Item_8  0.005 0.007 0.008  0.024 0.036 0.040
#> 9  Group_1,Group_2  Item_9 -0.001 0.019 0.021 -0.005 0.093 0.106
#> 10 Group_1,Group_2 Item_10  0.058 0.058 0.061  0.281 0.282 0.299
#> 11 Group_1,Group_2 Item_11 -0.001 0.009 0.010 -0.005 0.046 0.053
#> 12 Group_1,Group_2 Item_12  0.016 0.024 0.032  0.082 0.123 0.161
#> 13 Group_1,Group_2 Item_13  0.034 0.045 0.057  0.177 0.233 0.299
#> 14 Group_1,Group_2 Item_14 -0.010 0.010 0.011 -0.052 0.052 0.054
#> 15 Group_1,Group_2 Item_15 -0.008 0.020 0.026 -0.042 0.098 0.126
#> 16 Group_1,Group_2 Item_16 -0.026 0.041 0.047 -0.128 0.198 0.230
#> 17 Group_1,Group_2 Item_17  0.037 0.042 0.052  0.194 0.218 0.269
#> 18 Group_1,Group_2 Item_18  0.002 0.039 0.045  0.009 0.187 0.214
#> 19 Group_1,Group_2 Item_19 -0.045 0.054 0.070 -0.203 0.248 0.320
#> 20 Group_1,Group_2 Item_20  0.011 0.014 0.028  0.113 0.142 0.277
#> 21 Group_1,Group_2 Item_21 -0.018 0.018 0.019 -0.096 0.096 0.099
#> 22 Group_1,Group_2 Item_22 -0.001 0.025 0.029 -0.004 0.135 0.155
#> 23 Group_1,Group_2 Item_23  0.031 0.036 0.044  0.166 0.189 0.234
#> 24 Group_1,Group_2 Item_24  0.054 0.054 0.058  0.241 0.242 0.259
#> 25 Group_1,Group_2 Item_25 -0.072 0.072 0.074 -0.364 0.364 0.376
#> 26 Group_1,Group_2 Item_26  0.020 0.042 0.047  0.110 0.236 0.262
#> 27 Group_1,Group_2 Item_27 -0.079 0.086 0.095 -0.410 0.448 0.493
#> 28 Group_1,Group_2 Item_28  0.003 0.020 0.024  0.013 0.095 0.116
#> 29 Group_1,Group_2 Item_29  0.033 0.033 0.034  0.159 0.159 0.164
#> 30 Group_1,Group_2 Item_30  0.004 0.038 0.046  0.024 0.207 0.249
DRF(mod, DIF=TRUE, focal_items = 10:15)
#>            groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1 Group_1,Group_2 Item_10  0.058 0.058 0.061  0.281 0.282 0.299
#> 2 Group_1,Group_2 Item_11 -0.001 0.009 0.010 -0.005 0.046 0.053
#> 3 Group_1,Group_2 Item_12  0.016 0.024 0.032  0.082 0.123 0.161
#> 4 Group_1,Group_2 Item_13  0.034 0.045 0.057  0.177 0.233 0.299
#> 5 Group_1,Group_2 Item_14 -0.010 0.010 0.011 -0.052 0.052 0.054
#> 6 Group_1,Group_2 Item_15 -0.008 0.020 0.026 -0.042 0.098 0.126

# Best-fitting Gaussian distributions
DRF(mod, best_fitting=TRUE)
#>            groups n_focal_items  sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 0.025 0.028 0.039 0.004 0.005 0.007
DRF(mod, focal_items = 6:10, best_fitting=TRUE) #DBF
#>            groups n_focal_items sDRF uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2             5 0.04 0.04 0.043 0.038 0.038 0.042
DRF(mod, DIF=TRUE, best_fitting=TRUE)
#>             groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1  Group_1,Group_2  Item_1  0.000 0.000 0.000  0.000 0.000 0.000
#> 2  Group_1,Group_2  Item_2  0.000 0.000 0.000  0.000 0.000 0.000
#> 3  Group_1,Group_2  Item_3  0.000 0.000 0.000  0.000 0.000 0.000
#> 4  Group_1,Group_2  Item_4  0.000 0.000 0.000  0.000 0.000 0.000
#> 5  Group_1,Group_2  Item_5  0.000 0.000 0.000  0.000 0.000 0.000
#> 6  Group_1,Group_2  Item_6 -0.014 0.014 0.015 -0.063 0.063 0.066
#> 7  Group_1,Group_2  Item_7 -0.007 0.011 0.012 -0.035 0.052 0.058
#> 8  Group_1,Group_2  Item_8  0.005 0.007 0.008  0.024 0.036 0.040
#> 9  Group_1,Group_2  Item_9 -0.001 0.019 0.021 -0.005 0.093 0.106
#> 10 Group_1,Group_2 Item_10  0.058 0.058 0.061  0.280 0.282 0.298
#> 11 Group_1,Group_2 Item_11 -0.001 0.009 0.010 -0.005 0.047 0.054
#> 12 Group_1,Group_2 Item_12  0.016 0.024 0.032  0.082 0.124 0.161
#> 13 Group_1,Group_2 Item_13  0.034 0.045 0.057  0.177 0.234 0.300
#> 14 Group_1,Group_2 Item_14 -0.010 0.010 0.011 -0.052 0.052 0.054
#> 15 Group_1,Group_2 Item_15 -0.009 0.020 0.026 -0.042 0.098 0.127
#> 16 Group_1,Group_2 Item_16 -0.026 0.041 0.047 -0.128 0.198 0.230
#> 17 Group_1,Group_2 Item_17  0.037 0.042 0.052  0.194 0.218 0.269
#> 18 Group_1,Group_2 Item_18  0.002 0.039 0.045  0.009 0.188 0.216
#> 19 Group_1,Group_2 Item_19 -0.045 0.055 0.071 -0.203 0.248 0.321
#> 20 Group_1,Group_2 Item_20  0.011 0.014 0.028  0.113 0.142 0.276
#> 21 Group_1,Group_2 Item_21 -0.018 0.018 0.019 -0.096 0.096 0.099
#> 22 Group_1,Group_2 Item_22 -0.001 0.025 0.029 -0.004 0.136 0.156
#> 23 Group_1,Group_2 Item_23  0.031 0.036 0.045  0.166 0.190 0.235
#> 24 Group_1,Group_2 Item_24  0.054 0.054 0.057  0.241 0.242 0.258
#> 25 Group_1,Group_2 Item_25 -0.072 0.072 0.074 -0.363 0.363 0.375
#> 26 Group_1,Group_2 Item_26  0.019 0.042 0.047  0.109 0.238 0.263
#> 27 Group_1,Group_2 Item_27 -0.079 0.086 0.095 -0.409 0.447 0.492
#> 28 Group_1,Group_2 Item_28  0.003 0.020 0.024  0.013 0.096 0.117
#> 29 Group_1,Group_2 Item_29  0.033 0.033 0.034  0.159 0.159 0.164
#> 30 Group_1,Group_2 Item_30  0.005 0.038 0.046  0.025 0.208 0.251
DRF(mod, DIF=TRUE, focal_items = 10:15, best_fitting=TRUE)
#>            groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1 Group_1,Group_2 Item_10  0.058 0.058 0.061  0.280 0.282 0.298
#> 2 Group_1,Group_2 Item_11 -0.001 0.009 0.010 -0.005 0.047 0.054
#> 3 Group_1,Group_2 Item_12  0.016 0.024 0.032  0.082 0.124 0.161
#> 4 Group_1,Group_2 Item_13  0.034 0.045 0.057  0.177 0.234 0.300
#> 5 Group_1,Group_2 Item_14 -0.010 0.010 0.011 -0.052 0.052 0.054
#> 6 Group_1,Group_2 Item_15 -0.009 0.020 0.026 -0.042 0.098 0.127

DRF(mod, plot = TRUE)

DRF(mod, focal_items = 6:10, plot = TRUE) #DBF

DRF(mod, DIF=TRUE, plot = TRUE)

DRF(mod, DIF=TRUE, focal_items = 10:15, plot = TRUE)


DRF(mod, draws = 500, best_fitting=TRUE)
#>               groups n_focal_items  stat CI_2.5 CI_97.5    X2 df     p
#> sDRF Group_1,Group_2            30 0.025 -0.597   0.668 0.006  1  0.94
#> uDRF Group_1,Group_2            30 0.028  0.066   0.825 0.031  2 0.985
#> dDRF Group_1,Group_2            30 0.039  0.078   0.936               
DRF(mod, draws = 500, plot=TRUE)

# }

if (FALSE) { # \dontrun{
if(interactive()) mirtCluster()
DRF(mod, draws = 500)

# pre-draw parameter set to save computations
#  (more useful when using non-parametric bootstrap)
param_set <- draw_parameters(mod, draws = 500)
DRF(mod, focal_items = 6, param_set=param_set) #DIF test
DRF(mod, DIF=TRUE, param_set=param_set) #DIF test
DRF(mod, focal_items = 6:10, param_set=param_set) #DBF test
DRF(mod, param_set=param_set) #DTF test

DRF(mod, focal_items = 6:10, draws=500) #DBF test
DRF(mod, focal_items = 10:15, draws=500) #DBF test

DIFs <- DRF(mod, draws = 500, DIF=TRUE)
print(DIFs)
DRF(mod, draws = 500, DIF=TRUE, plot=TRUE)

DIFs <- DRF(mod, draws = 500, DIF=TRUE, focal_items = 6:10)
print(DIFs)
DRF(mod, draws = 500, DIF=TRUE, focal_items = 6:10, plot = TRUE)

DRF(mod, DIF=TRUE, focal_items = 6)
DRF(mod, draws=500, DIF=TRUE, focal_items = 6)
} # }

# \donttest{
# evaluate specific values for sDRF
Theta_nodes <- matrix(seq(-6,6,length.out = 100))

sDTF <- DRF(mod, Theta_nodes=Theta_nodes)
head(sDTF)
#>         Theta  sDRF
#> sDRF.1 -6.000 0.025
#> sDRF.2 -5.879 0.027
#> sDRF.3 -5.758 0.030
#> sDRF.4 -5.636 0.034
#> sDRF.5 -5.515 0.037
#> sDRF.6 -5.394 0.041
sDTF <- DRF(mod, Theta_nodes=Theta_nodes, draws=200)
head(sDTF)
#>         Theta  sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000 0.025 -0.057   0.274
#> sDRF.2 -5.879 0.027 -0.063   0.293
#> sDRF.3 -5.758 0.030 -0.070   0.313
#> sDRF.4 -5.636 0.034 -0.077   0.335
#> sDRF.5 -5.515 0.037 -0.086   0.358
#> sDRF.6 -5.394 0.041 -0.095   0.381

# sDIF (isolate single item)
sDIF <- DRF(mod, Theta_nodes=Theta_nodes, focal_items=6)
head(sDIF)
#>         Theta sDRF
#> sDRF.1 -6.000    0
#> sDRF.2 -5.879    0
#> sDRF.3 -5.758    0
#> sDRF.4 -5.636    0
#> sDRF.5 -5.515    0
#> sDRF.6 -5.394    0
sDIF <- DRF(mod, Theta_nodes=Theta_nodes, focal_items = 6, draws=200)
head(sDIF)
#>         Theta sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000    0 -0.006   0.005
#> sDRF.2 -5.879    0 -0.007   0.005
#> sDRF.3 -5.758    0 -0.007   0.006
#> sDRF.4 -5.636    0 -0.008   0.007
#> sDRF.5 -5.515    0 -0.009   0.007
#> sDRF.6 -5.394    0 -0.010   0.008

## -------------
## random slopes and intercepts for 15 items, and latent mean difference
##    (no systematic DTF should exist, but DIF will be present)
set.seed(1234)
dat1 <- simdata(a, d, N, itemtype = 'dich', mu=.50, sigma=matrix(1.5))
dat2 <- simdata(a + c(numeric(15), rnorm(n-15, 0, .25)),
                d + c(numeric(15), rnorm(n-15, 0, .5)), N, itemtype = 'dich')
dat <- rbind(dat1, dat2)
mod1 <- multipleGroup(dat, 1, group=group)
plot(mod1)

DRF(mod1) #does not account for group differences! Need anchors
#> No hyper-parameters were estimated in the DIF model. For effective
#>                  DRF testing freeing the focal group hyper-parameters is recommended.
#>            groups n_focal_items   sDRF  uDRF  dDRF  sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 -2.258 2.309 2.635 -0.365 0.373 0.425

mod2 <- multipleGroup(dat, model, group=group, SE=TRUE,
                      invariance=c('free_means', 'free_var'))
plot(mod2)


# significant DIF in multiple items....
# DIF(mod2, which.par=c('a1', 'd'), items2test=16:30)
DRF(mod2)
#>            groups n_focal_items  sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 0.306 0.489 0.538 0.049 0.079 0.087
# }

if (FALSE) { # \dontrun{
DRF(mod2, draws=500) #non-sig DTF due to item cancellation
} # }

# \donttest{

## -------------
## systematic differing slopes and intercepts (clear DTF)
set.seed(1234)
dat1 <- simdata(a, d, N, itemtype = 'dich', mu=.50, sigma=matrix(1.5))
dat2 <- simdata(a + c(numeric(15), rnorm(n-15, 1, .25)),
                d + c(numeric(15), rnorm(n-15, 1, .5)),
                N, itemtype = 'dich')
dat <- rbind(dat1, dat2)
mod3 <- multipleGroup(dat, model, group=group, SE=TRUE,
                      invariance=c('free_means', 'free_var'))
plot(mod3) #visable DTF happening


# DIF(mod3, c('a1', 'd'), items2test=16:30)
DRF(mod3) #unsigned bias. Signed bias (group 2 scores higher on average)
#>            groups n_focal_items sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 2.83 2.909 3.217 0.409  0.42 0.465
# }

if (FALSE) { # \dontrun{
DRF(mod3, draws=500)
} # }

# \donttest{
DRF(mod3, draws=500, plot=TRUE) #multiple DRF areas along Theta


# plot the DIF
DRF(mod3, draws=500, DIF=TRUE, plot=TRUE)


# evaluate specific values for sDRF
Theta_nodes <- matrix(seq(-6,6,length.out = 100))
sDTF <- DRF(mod3, Theta_nodes=Theta_nodes, draws=200)
head(sDTF)
#>         Theta   sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000 -0.010 -0.061   0.019
#> sDRF.2 -5.879 -0.011 -0.068   0.020
#> sDRF.3 -5.758 -0.013 -0.077   0.021
#> sDRF.4 -5.636 -0.016 -0.087   0.023
#> sDRF.5 -5.515 -0.019 -0.099   0.024
#> sDRF.6 -5.394 -0.022 -0.112   0.025

# DIF
sDIF <- DRF(mod3, Theta_nodes=Theta_nodes, focal_items = 30, draws=200)
head(sDIF)
#>         Theta   sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000  0.000 -0.001       0
#> sDRF.2 -5.879  0.000 -0.002       0
#> sDRF.3 -5.758  0.000 -0.002       0
#> sDRF.4 -5.636  0.000 -0.002       0
#> sDRF.5 -5.515  0.000 -0.002       0
#> sDRF.6 -5.394 -0.001 -0.003       0

## ----------------------------------------------------------------
# polytomous example
# simulate data where group 2 has a different slopes/intercepts
set.seed(4321)
a1 <- a2 <- matrix(rlnorm(20,.2,.3))
a2[c(16:17, 19:20),] <- a1[c(16:17, 19:20),] + c(-.5, -.25, .25, .5)

# for the graded model, ensure that there is enough space between the intercepts,
# otherwise closer categories will not be selected often
diffs <- t(apply(matrix(runif(20*4, .3, 1), 20), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d1 <- d2 <- diffs + rnorm(20)
rownames(d1) <- rownames(d2) <- paste0('Item.', 1:20)
d2[16:20,] <- d1[16:20,] + matrix(c(-.5, -.5, -.5, -.5,
                                    1, 0, 0, -1,
                                    .5, .5, -.5, -.5,
                                    1, .5, 0, -1,
                                    .5, .5, .5, .5), byrow=TRUE, nrow=5)

tail(data.frame(a.group1 = a1, a.group2 = a2), 6)
#>     a.group1  a.group2
#> 15 0.8465935 0.8465935
#> 16 1.9581395 1.4581395
#> 17 1.2486255 0.9986255
#> 18 0.8585293 0.8585293
#> 19 0.7584499 1.0084499
#> 20 0.9760766 1.4760766
list(d.group1 = d1[15:20,], d.group2 = d2[15:20,])
#> $d.group1
#>              [,1]       [,2]        [,3]          [,4]
#> Item.15 2.0841033  1.2423287  0.38217647 -0.0009005437
#> Item.16 0.2454193 -0.2924192 -0.63521843 -1.5254133343
#> Item.17 1.3003614  0.5847340 -0.09046573 -0.9841542611
#> Item.18 1.5079114  0.6489106 -0.03799347 -0.3892116221
#> Item.19 1.3766077  0.4483499 -0.20715833 -0.8701328534
#> Item.20 0.1461006 -0.8364834 -1.32963653 -1.6894534436
#> 
#> $d.group2
#>               [,1]       [,2]        [,3]          [,4]
#> Item.15  2.0841033  1.2423287  0.38217647 -0.0009005437
#> Item.16 -0.2545807 -0.7924192 -1.13521843 -2.0254133343
#> Item.17  2.3003614  0.5847340 -0.09046573 -1.9841542611
#> Item.18  2.0079114  1.1489106 -0.53799347 -0.8892116221
#> Item.19  2.3766077  0.9483499 -0.20715833 -1.8701328534
#> Item.20  0.6461006 -0.3364834 -0.82963653 -1.1894534436
#> 

itemtype <- rep('graded', nrow(a1))
N <- 600
dataset1 <- simdata(a1, d1, N, itemtype)
dataset2 <- simdata(a2, d2, N, itemtype, mu = -.25, sigma = matrix(1.25))
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

# item 1-10 as anchors
mod <- multipleGroup(dat, group=group, SE=TRUE,
                     invariance=c(colnames(dat)[1:10], 'free_means', 'free_var'))
coef(mod, simplify=TRUE)
#> $D1
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  1.104  0.911  0.093 -0.463 -1.077
#> Item_2  1.209  0.893  0.392 -0.212 -0.979
#> Item_3  1.588  0.775  0.037 -0.933 -1.748
#> Item_4  1.590  2.031  1.202  0.215 -0.356
#> Item_5  1.277  1.274  0.300 -0.428 -1.344
#> Item_6  2.178  0.635  0.161 -0.529 -1.515
#> Item_7  1.209  0.243 -0.284 -0.744 -1.794
#> Item_8  1.366  1.108  0.531 -0.501 -0.889
#> Item_9  1.872  1.527  0.596 -0.227 -0.939
#> Item_10 1.061  1.536  0.564 -0.115 -0.767
#> Item_11 1.322  2.036  1.527  0.755 -0.282
#> Item_12 1.476 -0.267 -1.019 -1.531 -2.224
#> Item_13 0.813  0.641  0.086 -0.832 -1.977
#> Item_14 1.708  1.847  1.190  0.511 -0.261
#> Item_15 0.913  2.168  1.401  0.468  0.058
#> Item_16 2.248  0.286 -0.345 -0.728 -1.688
#> Item_17 1.231  1.356  0.673  0.058 -0.915
#> Item_18 0.983  1.514  0.625 -0.171 -0.564
#> Item_19 0.945  1.414  0.520 -0.227 -0.966
#> Item_20 0.847  0.181 -0.828 -1.246 -1.624
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
#> 
#> $D2
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  1.104  0.911  0.093 -0.463 -1.077
#> Item_2  1.209  0.893  0.392 -0.212 -0.979
#> Item_3  1.588  0.775  0.037 -0.933 -1.748
#> Item_4  1.590  2.031  1.202  0.215 -0.356
#> Item_5  1.277  1.274  0.300 -0.428 -1.344
#> Item_6  2.178  0.635  0.161 -0.529 -1.515
#> Item_7  1.209  0.243 -0.284 -0.744 -1.794
#> Item_8  1.366  1.108  0.531 -0.501 -0.889
#> Item_9  1.872  1.527  0.596 -0.227 -0.939
#> Item_10 1.061  1.536  0.564 -0.115 -0.767
#> Item_11 1.203  1.560  1.149  0.581 -0.260
#> Item_12 1.516 -0.250 -0.985 -1.754 -2.146
#> Item_13 0.979  0.469 -0.047 -1.011 -1.924
#> Item_14 1.724  1.768  1.156  0.523 -0.181
#> Item_15 0.854  1.960  1.239  0.372 -0.051
#> Item_16 1.528 -0.354 -0.813 -1.121 -1.985
#> Item_17 1.080  2.387  0.629  0.040 -1.854
#> Item_18 0.920  1.904  1.138 -0.526 -0.948
#> Item_19 1.082  2.522  1.052  0.024 -1.645
#> Item_20 1.467  0.746 -0.157 -0.684 -1.082
#> 
#> $means
#>    F1 
#> -0.24 
#> 
#> $cov
#>       F1
#> F1 1.077
#> 
#> 
plot(mod)

plot(mod, type='itemscore')


# DIF tests vis Wald method
DIF(mod, items2test=11:20,
   which.par=c('a1', paste0('d', 1:4)),
   Wald=TRUE, p.adjust='holm')
#>         groups       W df     p adj_p
#> Item_11  D1,D2   9.360  5 0.096 0.382
#> Item_12  D1,D2  10.335  5 0.066 0.331
#> Item_13  D1,D2   6.829  5 0.234 0.701
#> Item_14  D1,D2   0.929  5 0.968 1.000
#> Item_15  D1,D2   1.607  5   0.9 1.000
#> Item_16  D1,D2  30.337  5     0 0.000
#> Item_17  D1,D2 113.095  5     0 0.000
#> Item_18  D1,D2  51.260  5     0 0.000
#> Item_19  D1,D2  78.475  5     0 0.000
#> Item_20  D1,D2  39.556  5     0 0.000

DRF(mod)
#>   groups n_focal_items sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1  D1,D2            20    0 0.212 0.239     0 0.012 0.014
DRF(mod, DIF=TRUE, focal_items=11:20)
#>    groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1   D1,D2 Item_11 -0.127 0.127 0.131 -0.147 0.147 0.152
#> 2   D1,D2 Item_12 -0.006 0.011 0.013 -0.006 0.013 0.014
#> 3   D1,D2 Item_13 -0.088 0.120 0.135 -0.136 0.186 0.209
#> 4   D1,D2 Item_14 -0.003 0.015 0.017 -0.003 0.014 0.016
#> 5   D1,D2 Item_15 -0.082 0.082 0.085 -0.128 0.128 0.132
#> 6   D1,D2 Item_16 -0.330 0.358 0.468 -0.300 0.326 0.426
#> 7   D1,D2 Item_17  0.005 0.191 0.217  0.007 0.243 0.277
#> 8   D1,D2 Item_18  0.018 0.104 0.120  0.026 0.149 0.171
#> 9   D1,D2 Item_19  0.174 0.174 0.185  0.251 0.251 0.267
#> 10  D1,D2 Item_20  0.438 0.480 0.600  0.528 0.578 0.722
DRF(mod, DIF.cats=TRUE, focal_items=11:20)
#>    groups    item cat   sDIF  uDIF  dDIF
#> 1   D1,D2 Item_11   1  0.054 0.054 0.059
#> 2   D1,D2 Item_11   2 -0.004 0.010 0.013
#> 3   D1,D2 Item_11   3 -0.025 0.026 0.032
#> 4   D1,D2 Item_11   4 -0.029 0.030 0.033
#> 5   D1,D2 Item_11   5  0.004 0.014 0.015
#> 6   D1,D2 Item_12   1 -0.003 0.005 0.006
#> 7   D1,D2 Item_12   2 -0.004 0.004 0.004
#> 8   D1,D2 Item_12   3  0.032 0.032 0.038
#> 9   D1,D2 Item_12   4 -0.036 0.036 0.043
#> 10  D1,D2 Item_12   5  0.010 0.010 0.015
#> 11  D1,D2 Item_13   1  0.044 0.046 0.055
#> 12  D1,D2 Item_13   2 -0.012 0.012 0.014
#> 13  D1,D2 Item_13   3 -0.005 0.012 0.014
#> 14  D1,D2 Item_13   4 -0.041 0.041 0.042
#> 15  D1,D2 Item_13   5  0.014 0.018 0.030
#> 16  D1,D2 Item_14   1  0.012 0.012 0.014
#> 17  D1,D2 Item_14   2 -0.005 0.005 0.007
#> 18  D1,D2 Item_14   3 -0.008 0.008 0.008
#> 19  D1,D2 Item_14   4 -0.011 0.011 0.012
#> 20  D1,D2 Item_14   5  0.013 0.013 0.014
#> 21  D1,D2 Item_15   1  0.020 0.020 0.021
#> 22  D1,D2 Item_15   2  0.003 0.006 0.006
#> 23  D1,D2 Item_15   3 -0.005 0.008 0.010
#> 24  D1,D2 Item_15   4  0.005 0.005 0.005
#> 25  D1,D2 Item_15   5 -0.022 0.022 0.025
#> 26  D1,D2 Item_16   1  0.095 0.103 0.126
#> 27  D1,D2 Item_16   2 -0.012 0.027 0.032
#> 28  D1,D2 Item_16   3 -0.005 0.014 0.018
#> 29  D1,D2 Item_16   4 -0.006 0.031 0.041
#> 30  D1,D2 Item_16   5 -0.073 0.078 0.121
#> 31  D1,D2 Item_17   1 -0.148 0.148 0.176
#> 32  D1,D2 Item_17   2  0.149 0.149 0.166
#> 33  D1,D2 Item_17   3  0.001 0.005 0.006
#> 34  D1,D2 Item_17   4  0.141 0.141 0.155
#> 35  D1,D2 Item_17   5 -0.142 0.142 0.165
#> 36  D1,D2 Item_18   1 -0.061 0.061 0.070
#> 37  D1,D2 Item_18   2 -0.041 0.042 0.045
#> 38  D1,D2 Item_18   3  0.173 0.173 0.176
#> 39  D1,D2 Item_18   4  0.001 0.008 0.010
#> 40  D1,D2 Item_18   5 -0.073 0.073 0.079
#> 41  D1,D2 Item_19   1 -0.129 0.129 0.140
#> 42  D1,D2 Item_19   2  0.036 0.049 0.068
#> 43  D1,D2 Item_19   3  0.043 0.046 0.052
#> 44  D1,D2 Item_19   4  0.147 0.147 0.158
#> 45  D1,D2 Item_19   5 -0.097 0.097 0.102
#> 46  D1,D2 Item_20   1 -0.083 0.105 0.118
#> 47  D1,D2 Item_20   2 -0.049 0.049 0.065
#> 48  D1,D2 Item_20   3  0.017 0.027 0.031
#> 49  D1,D2 Item_20   4  0.007 0.016 0.019
#> 50  D1,D2 Item_20   5  0.108 0.114 0.159

# }

if (FALSE) { # \dontrun{
## ----------------------------------------------------------------
### multidimensional DTF

set.seed(1234)
n <- 50
N <- 1000

# only first 5 items as anchors within each dimension
model <- 'F1 = 1-25
          F2 = 26-50
          COV = F1*F2
          CONSTRAINB = (1-5, a1), (1-5, 26-30, d), (26-30, a2)'

a <- matrix(c(rep(1, 25), numeric(50), rep(1, 25)), n)
d <- matrix(rnorm(n), n)
group <- c(rep('Group_1', N), rep('Group_2', N))
Cov <- matrix(c(1, .5, .5, 1.5), 2)
Mean <- c(0, 0.5)

# groups completely equal
dat1 <- simdata(a, d, N, itemtype = 'dich', sigma = cov2cor(Cov))
dat2 <- simdata(a, d, N, itemtype = 'dich', sigma = Cov, mu = Mean)
dat <- rbind(dat1, dat2)
mod <- multipleGroup(dat, model, group=group, SE=TRUE,
                     invariance=c('free_means', 'free_var'))
coef(mod, simplify=TRUE)
plot(mod, degrees = c(45,45))
DRF(mod)

# some intercepts slightly higher in Group 2
d2 <- d
d2[c(10:15, 31:35)] <- d2[c(10:15, 31:35)] + 1
dat1 <- simdata(a, d, N, itemtype = 'dich', sigma = cov2cor(Cov))
dat2 <- simdata(a, d2, N, itemtype = 'dich', sigma = Cov, mu = Mean)
dat <- rbind(dat1, dat2)
mod <- multipleGroup(dat, model, group=group, SE=TRUE,
                     invariance=c('free_means', 'free_var'))
coef(mod, simplify=TRUE)
plot(mod, degrees = c(45,45))

DRF(mod)
DRF(mod, draws = 500)

} # }
```
