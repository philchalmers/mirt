# Differential Response Functioning statistics

Function performs various omnibus differential item (DIF), bundle (DBF),
and test (DTF) functioning procedures on an object estimated with
[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md).
The compensatory and non-compensatory statistics provided are described
in Chalmers (2018), which generally can be interpreted as IRT
generalizations of the SIBTEST and CSIBTEST statistics. For hypothesis
tests, these measures require the ACOV matrix to be computed in the
fitted multiple-group model (otherwise, sets of plausible draws from the
posterior are explicitly required).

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

  a number indicating how many draws to take to form a suitable multiple
  imputation or bootstrap estimate of the expected test scores (100 or
  more). If `boot = FALSE`, requires an estimated parameter information
  matrix. Returns a list containing the bootstrap/imputation
  distribution and null hypothesis test for the sDRF statistics

- focal_items:

  a character/numeric vector indicating which items to include in the
  DRF tests. The default uses all of the items (note that including
  anchors in the focal items has no effect because they are exactly
  equal across groups). Selecting fewer items will result in tests of
  'differential bundle functioning'

- param_set:

  an N x p matrix of parameter values drawn from the posterior (e.g.,
  using the parametric sampling approach, bootstrap, of MCMC). If
  supplied, then these will be used to compute the DRF measures. Can be
  much more efficient to pre-compute these values if DIF, DBF, or DTF
  are being evaluated within the same model (especially when using the
  bootstrap method). See
  [`draw_parameters`](https://philchalmers.github.io/mirt/reference/draw_parameters.md)

- den.type:

  character specifying how the density of the latent traits is computed.
  Default is `'marginal'` to include the proportional information from
  both groups, `'focal'` for just the focal group, and `'reference'` for
  the reference group

- best_fitting:

  logical; use the best fitting parametric distribution (Gaussian by
  default) that was used at the time of model estimation? This will
  result in much fast computations, however the results are more
  dependent upon the underlying modelling assumptions. Default is FALSE,
  which uses the empirical histogram approach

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

  an optional matrix of Theta values to be evaluated in the draws for
  the sDRF statistics. However, these values are not averaged across,
  and instead give the bootstrap confidence intervals at the respective
  Theta nodes. Useful when following up a large sDRF or uDRF statistic,
  for example, to determine where the difference between the test curves
  are large (while still accounting for sampling variability). Returns a
  matrix with observed variability

- plot:

  logical; plot the 'sDRF' functions for the evaluated sDBF or sDTF
  values across the integration grid or, if `DIF = TRUE`, the selected
  items as a faceted plot of individual items? If plausible parameter
  sets were obtained/supplied then imputed confidence intervals will be
  included

- DIF:

  logical; return a list of item-level imputation properties using the
  DRF statistics? These can generally be used as a DIF detection method
  and as a graphical display for understanding DIF within each item

- DIF.cats:

  logical; same as `DIF = TRUE`, however computations will be performed
  on each item category probability functions rather than the score
  functions. Only useful for understanding DIF in polytomous items

- groups2test:

  when more than 2 groups are being investigated which two groups should
  be used in the effect size comparisons?

- pairwise:

  logical; perform pairwise computations when the applying to
  multi-group settings

- simplify:

  logical; attempt to simplify the output rather than returning larger
  lists?

- p.adjust:

  string to be passed to the
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) function to adjust
  p-values. Adjustments are located in the `adj_pvals` element in the
  returned list. Only applicable when `DIF = TRUE`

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

The effect sizes estimates by the DRF function are \$\$sDRF = \int
\[S(C\|\bm{\Psi}^{(R)},\theta) S(C\|\bm{\Psi}^{(F)},\theta)\]
f(\theta)d\theta,\$\$ \$\$uDRF = \int \|S(C\|\bm{\Psi}^{(R)},\theta)
S(C\|\bm{\Psi}^{(F)},\theta)\| f(\theta)d\theta,\$\$ and \$\$dDRF =
\sqrt{\int \[S(C\|\bm{\Psi}^{(R)},\theta)
S(C\|\bm{\Psi}^{(F)},\theta)\]^2 f(\theta)d\theta}\$\$ where \\S(.)\\
are the scoring equations used to evaluate the model-implied difference
between the focal and reference group. The \\f(\theta)\\ terms can
either be estimated from the posterior via an empirical histogram
approach (default), or can use the best fitting prior distribution that
is obtain post-convergence (default is a Gaussian distribution). Note
that, in comparison to Chalmers (2018), the focal group is the leftmost
scoring function while the reference group is the rightmost scoring
function. This is largely to keep consistent with similar effect size
statistics, such as SIBTEST, DFIT, Wainer's measures of impact, etc,
which in general can be seen as special-case estimators of this family.

Finally, for unidimensional models the standardized versions of the
above effect sizes are also reported, which are obtained by dividing by
the associated (pooled) standard deviation of the item/bundle/test
scoring functions given a Gaussian density function with the associated
group mean-variance estimates (see
[`marginal_moments`](https://philchalmers.github.io/mirt/reference/marginal_moments.md)).
These are reported as `DRF*` values in the output to reflect the
standardization (in a Cohen's d type metric). Note that this
standardization approach reflects a model-based analogues of the `ESSD`
and `ETSSD` statistics found in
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
#>            groups n_focal_items   sDRF  uDRF  dDRF  sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 -0.326 0.326 0.328 -0.058 0.058 0.058
DRF(mod, focal_items = 6:10) #DBF
#>            groups n_focal_items   sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2             5 -0.069 0.071 0.084 -0.07 0.072 0.085
DRF(mod, DIF=TRUE)
#>             groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1  Group_1,Group_2  Item_1  0.000 0.000 0.000  0.000 0.000 0.000
#> 2  Group_1,Group_2  Item_2  0.000 0.000 0.000  0.000 0.000 0.000
#> 3  Group_1,Group_2  Item_3  0.000 0.000 0.000  0.000 0.000 0.000
#> 4  Group_1,Group_2  Item_4  0.000 0.000 0.000  0.000 0.000 0.000
#> 5  Group_1,Group_2  Item_5  0.000 0.000 0.000  0.000 0.000 0.000
#> 6  Group_1,Group_2  Item_6  0.000 0.016 0.018  0.000 0.072 0.081
#> 7  Group_1,Group_2  Item_7 -0.026 0.026 0.028 -0.131 0.131 0.138
#> 8  Group_1,Group_2  Item_8 -0.008 0.008 0.008 -0.038 0.038 0.040
#> 9  Group_1,Group_2  Item_9 -0.026 0.026 0.028 -0.135 0.137 0.147
#> 10 Group_1,Group_2 Item_10 -0.010 0.036 0.044 -0.052 0.191 0.238
#> 11 Group_1,Group_2 Item_11 -0.056 0.059 0.065 -0.269 0.285 0.313
#> 12 Group_1,Group_2 Item_12 -0.016 0.016 0.017 -0.089 0.089 0.092
#> 13 Group_1,Group_2 Item_13 -0.015 0.022 0.025 -0.086 0.130 0.143
#> 14 Group_1,Group_2 Item_14 -0.033 0.046 0.054 -0.154 0.214 0.251
#> 15 Group_1,Group_2 Item_15 -0.045 0.045 0.047 -0.244 0.244 0.251
#> 16 Group_1,Group_2 Item_16 -0.030 0.030 0.032 -0.138 0.138 0.144
#> 17 Group_1,Group_2 Item_17  0.018 0.019 0.023  0.100 0.108 0.132
#> 18 Group_1,Group_2 Item_18  0.011 0.013 0.014  0.050 0.059 0.064
#> 19 Group_1,Group_2 Item_19 -0.045 0.094 0.117 -0.231 0.479 0.599
#> 20 Group_1,Group_2 Item_20 -0.008 0.010 0.010 -0.074 0.090 0.099
#> 21 Group_1,Group_2 Item_21 -0.070 0.070 0.073 -0.392 0.392 0.411
#> 22 Group_1,Group_2 Item_22  0.017 0.020 0.024  0.086 0.098 0.119
#> 23 Group_1,Group_2 Item_23  0.036 0.064 0.078  0.177 0.312 0.381
#> 24 Group_1,Group_2 Item_24  0.040 0.040 0.042  0.185 0.186 0.196
#> 25 Group_1,Group_2 Item_25  0.002 0.018 0.021  0.011 0.100 0.114
#> 26 Group_1,Group_2 Item_26 -0.019 0.047 0.065 -0.113 0.285 0.391
#> 27 Group_1,Group_2 Item_27 -0.049 0.049 0.052 -0.225 0.225 0.241
#> 28 Group_1,Group_2 Item_28  0.027 0.029 0.031  0.144 0.156 0.167
#> 29 Group_1,Group_2 Item_29  0.007 0.025 0.028  0.033 0.115 0.129
#> 30 Group_1,Group_2 Item_30 -0.029 0.031 0.033 -0.176 0.189 0.202
DRF(mod, DIF=TRUE, focal_items = 10:15)
#>            groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1 Group_1,Group_2 Item_10 -0.010 0.036 0.044 -0.052 0.191 0.238
#> 2 Group_1,Group_2 Item_11 -0.056 0.059 0.065 -0.269 0.285 0.313
#> 3 Group_1,Group_2 Item_12 -0.016 0.016 0.017 -0.089 0.089 0.092
#> 4 Group_1,Group_2 Item_13 -0.015 0.022 0.025 -0.086 0.130 0.143
#> 5 Group_1,Group_2 Item_14 -0.033 0.046 0.054 -0.154 0.214 0.251
#> 6 Group_1,Group_2 Item_15 -0.045 0.045 0.047 -0.244 0.244 0.251

# Best-fitting Gaussian distributions
DRF(mod, best_fitting=TRUE)
#>            groups n_focal_items   sDRF  uDRF  dDRF  sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 -0.326 0.326 0.328 -0.058 0.058 0.058
DRF(mod, focal_items = 6:10, best_fitting=TRUE) #DBF
#>            groups n_focal_items   sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2             5 -0.069 0.071 0.084 -0.07 0.072 0.085
DRF(mod, DIF=TRUE, best_fitting=TRUE)
#>             groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1  Group_1,Group_2  Item_1  0.000 0.000 0.000  0.000 0.000 0.000
#> 2  Group_1,Group_2  Item_2  0.000 0.000 0.000  0.000 0.000 0.000
#> 3  Group_1,Group_2  Item_3  0.000 0.000 0.000  0.000 0.000 0.000
#> 4  Group_1,Group_2  Item_4  0.000 0.000 0.000  0.000 0.000 0.000
#> 5  Group_1,Group_2  Item_5  0.000 0.000 0.000  0.000 0.000 0.000
#> 6  Group_1,Group_2  Item_6  0.000 0.016 0.018  0.000 0.072 0.081
#> 7  Group_1,Group_2  Item_7 -0.026 0.026 0.028 -0.131 0.131 0.138
#> 8  Group_1,Group_2  Item_8 -0.008 0.008 0.008 -0.038 0.038 0.040
#> 9  Group_1,Group_2  Item_9 -0.026 0.026 0.028 -0.135 0.137 0.147
#> 10 Group_1,Group_2 Item_10 -0.010 0.036 0.045 -0.053 0.192 0.239
#> 11 Group_1,Group_2 Item_11 -0.056 0.059 0.065 -0.269 0.285 0.314
#> 12 Group_1,Group_2 Item_12 -0.016 0.016 0.017 -0.089 0.089 0.092
#> 13 Group_1,Group_2 Item_13 -0.015 0.023 0.025 -0.086 0.131 0.144
#> 14 Group_1,Group_2 Item_14 -0.033 0.046 0.054 -0.155 0.215 0.251
#> 15 Group_1,Group_2 Item_15 -0.045 0.045 0.047 -0.244 0.244 0.251
#> 16 Group_1,Group_2 Item_16 -0.030 0.030 0.032 -0.138 0.138 0.144
#> 17 Group_1,Group_2 Item_17  0.018 0.019 0.023  0.100 0.108 0.132
#> 18 Group_1,Group_2 Item_18  0.011 0.013 0.014  0.050 0.059 0.065
#> 19 Group_1,Group_2 Item_19 -0.045 0.094 0.118 -0.231 0.479 0.601
#> 20 Group_1,Group_2 Item_20 -0.008 0.010 0.010 -0.074 0.090 0.099
#> 21 Group_1,Group_2 Item_21 -0.070 0.070 0.073 -0.392 0.392 0.411
#> 22 Group_1,Group_2 Item_22  0.017 0.020 0.024  0.086 0.098 0.119
#> 23 Group_1,Group_2 Item_23  0.036 0.064 0.078  0.176 0.312 0.381
#> 24 Group_1,Group_2 Item_24  0.040 0.040 0.042  0.185 0.186 0.196
#> 25 Group_1,Group_2 Item_25  0.002 0.019 0.021  0.011 0.100 0.115
#> 26 Group_1,Group_2 Item_26 -0.019 0.047 0.065 -0.114 0.287 0.395
#> 27 Group_1,Group_2 Item_27 -0.049 0.049 0.052 -0.225 0.225 0.241
#> 28 Group_1,Group_2 Item_28  0.027 0.029 0.031  0.144 0.156 0.167
#> 29 Group_1,Group_2 Item_29  0.007 0.025 0.028  0.033 0.114 0.129
#> 30 Group_1,Group_2 Item_30 -0.029 0.031 0.033 -0.176 0.189 0.202
DRF(mod, DIF=TRUE, focal_items = 10:15, best_fitting=TRUE)
#>            groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1 Group_1,Group_2 Item_10 -0.010 0.036 0.045 -0.053 0.192 0.239
#> 2 Group_1,Group_2 Item_11 -0.056 0.059 0.065 -0.269 0.285 0.314
#> 3 Group_1,Group_2 Item_12 -0.016 0.016 0.017 -0.089 0.089 0.092
#> 4 Group_1,Group_2 Item_13 -0.015 0.023 0.025 -0.086 0.131 0.144
#> 5 Group_1,Group_2 Item_14 -0.033 0.046 0.054 -0.155 0.215 0.251
#> 6 Group_1,Group_2 Item_15 -0.045 0.045 0.047 -0.244 0.244 0.251

DRF(mod, plot = TRUE)

DRF(mod, focal_items = 6:10, plot = TRUE) #DBF

DRF(mod, DIF=TRUE, plot = TRUE)

DRF(mod, DIF=TRUE, focal_items = 10:15, plot = TRUE)


DRF(mod, draws = 500, best_fitting=TRUE)
#>               groups n_focal_items   stat CI_2.5 CI_97.5    X2 df     p
#> sDRF Group_1,Group_2            30 -0.326 -0.958   0.353  0.99  1  0.32
#> uDRF Group_1,Group_2            30  0.326  0.103   0.960 2.661  2 0.264
#> dDRF Group_1,Group_2            30  0.328  0.126   1.050               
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
#> sDRF.1 -6.000 0.006
#> sDRF.2 -5.879 0.006
#> sDRF.3 -5.758 0.007
#> sDRF.4 -5.636 0.007
#> sDRF.5 -5.515 0.007
#> sDRF.6 -5.394 0.008
sDTF <- DRF(mod, Theta_nodes=Theta_nodes, draws=200)
head(sDTF)
#>         Theta  sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000 0.006 -0.076   0.213
#> sDRF.2 -5.879 0.006 -0.082   0.224
#> sDRF.3 -5.758 0.007 -0.088   0.236
#> sDRF.4 -5.636 0.007 -0.095   0.248
#> sDRF.5 -5.515 0.007 -0.103   0.260
#> sDRF.6 -5.394 0.008 -0.112   0.273

# sDIF (isolate single item)
sDIF <- DRF(mod, Theta_nodes=Theta_nodes, focal_items=6)
head(sDIF)
#>         Theta  sDRF
#> sDRF.1 -6.000 0.001
#> sDRF.2 -5.879 0.001
#> sDRF.3 -5.758 0.001
#> sDRF.4 -5.636 0.002
#> sDRF.5 -5.515 0.002
#> sDRF.6 -5.394 0.002
sDIF <- DRF(mod, Theta_nodes=Theta_nodes, focal_items = 6, draws=200)
head(sDIF)
#>         Theta  sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000 0.001 -0.003   0.012
#> sDRF.2 -5.879 0.001 -0.003   0.014
#> sDRF.3 -5.758 0.001 -0.004   0.015
#> sDRF.4 -5.636 0.002 -0.004   0.016
#> sDRF.5 -5.515 0.002 -0.005   0.018
#> sDRF.6 -5.394 0.002 -0.005   0.020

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
#> 1 Group_1,Group_2            30 -3.254 3.271 3.645 -0.534 0.537 0.599

mod2 <- multipleGroup(dat, model, group=group, SE=TRUE,
                      invariance=c('free_means', 'free_var'))
plot(mod2)


# significant DIF in multiple items....
# DIF(mod2, which.par=c('a1', 'd'), items2test=16:30)
DRF(mod2)
#>            groups n_focal_items   sDRF  uDRF dDRF  sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 -0.421 0.421 0.51 -0.069 0.069 0.084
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
#>            groups n_focal_items  sDRF  uDRF  dDRF sDRF* uDRF* dDRF*
#> 1 Group_1,Group_2            30 1.982 2.192 2.471 0.292 0.322 0.363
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
#> sDRF.1 -6.000 -0.012 -0.102   0.007
#> sDRF.2 -5.879 -0.014 -0.112   0.007
#> sDRF.3 -5.758 -0.016 -0.123   0.008
#> sDRF.4 -5.636 -0.019 -0.134   0.008
#> sDRF.5 -5.515 -0.022 -0.147   0.008
#> sDRF.6 -5.394 -0.026 -0.161   0.008

# DIF
sDIF <- DRF(mod3, Theta_nodes=Theta_nodes, focal_items = 30, draws=200)
head(sDIF)
#>         Theta   sDRF CI_2.5 CI_97.5
#> sDRF.1 -6.000  0.000 -0.002       0
#> sDRF.2 -5.879  0.000 -0.002       0
#> sDRF.3 -5.758  0.000 -0.002       0
#> sDRF.4 -5.636  0.000 -0.003       0
#> sDRF.5 -5.515  0.000 -0.003       0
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
#> Item_1  1.194  0.911  0.177 -0.462 -1.105
#> Item_2  1.320  0.787  0.362 -0.152 -0.951
#> Item_3  1.561  0.794  0.013 -0.973 -1.774
#> Item_4  1.491  1.977  1.304  0.284 -0.236
#> Item_5  1.249  1.435  0.351 -0.329 -1.273
#> Item_6  2.071  0.517  0.072 -0.564 -1.551
#> Item_7  1.333  0.157 -0.374 -0.848 -1.911
#> Item_8  1.304  1.117  0.512 -0.467 -0.868
#> Item_9  1.830  1.501  0.639 -0.176 -0.906
#> Item_10 1.073  1.485  0.567 -0.190 -0.812
#> Item_11 1.327  2.039  1.529  0.756 -0.283
#> Item_12 1.481 -0.268 -1.021 -1.534 -2.229
#> Item_13 0.812  0.641  0.086 -0.832 -1.977
#> Item_14 1.713  1.850  1.191  0.511 -0.262
#> Item_15 0.913  2.168  1.401  0.468  0.058
#> Item_16 2.245  0.286 -0.345 -0.728 -1.687
#> Item_17 1.233  1.357  0.673  0.057 -0.916
#> Item_18 0.983  1.515  0.625 -0.171 -0.564
#> Item_19 0.946  1.415  0.521 -0.227 -0.966
#> Item_20 0.847  0.181 -0.828 -1.245 -1.624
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
#> Item_1  1.194  0.911  0.177 -0.462 -1.105
#> Item_2  1.320  0.787  0.362 -0.152 -0.951
#> Item_3  1.561  0.794  0.013 -0.973 -1.774
#> Item_4  1.491  1.977  1.304  0.284 -0.236
#> Item_5  1.249  1.435  0.351 -0.329 -1.273
#> Item_6  2.071  0.517  0.072 -0.564 -1.551
#> Item_7  1.333  0.157 -0.374 -0.848 -1.911
#> Item_8  1.304  1.117  0.512 -0.467 -0.868
#> Item_9  1.830  1.501  0.639 -0.176 -0.906
#> Item_10 1.073  1.485  0.567 -0.190 -0.812
#> Item_11 1.106  1.818  1.282  0.635 -0.498
#> Item_12 1.562 -0.249 -0.917 -1.667 -2.266
#> Item_13 0.853  0.595 -0.044 -1.057 -1.890
#> Item_14 2.147  2.155  1.311  0.566 -0.248
#> Item_15 0.889  2.101  1.164  0.343 -0.010
#> Item_16 1.622 -0.395 -0.979 -1.278 -2.255
#> Item_17 1.060  2.345  0.587 -0.113 -2.040
#> Item_18 0.923  1.860  1.099 -0.508 -0.793
#> Item_19 1.051  2.528  0.960 -0.227 -1.976
#> Item_20 1.456  0.690 -0.277 -0.806 -1.164
#> 
#> $means
#>     F1 
#> -0.303 
#> 
#> $cov
#>       F1
#> F1 1.147
#> 
#> 
plot(mod)

plot(mod, type='itemscore')


# DIF tests vis Wald method
DIF(mod, items2test=11:20,
   which.par=c('a1', paste0('d', 1:4)),
   Wald=TRUE, p.adjust='holm')
#>         groups       W df     p adj_p
#> Item_11  D1,D2   5.854  5 0.321     1
#> Item_12  D1,D2   4.808  5  0.44     1
#> Item_13  D1,D2   6.854  5 0.232     1
#> Item_14  D1,D2   4.854  5 0.434     1
#> Item_15  D1,D2   3.861  5  0.57     1
#> Item_16  D1,D2  35.919  5     0     0
#> Item_17  D1,D2 121.671  5     0     0
#> Item_18  D1,D2  45.135  5     0     0
#> Item_19  D1,D2  96.182  5     0     0
#> Item_20  D1,D2  32.769  5     0     0

DRF(mod)
#>   groups n_focal_items   sDRF  uDRF  dDRF  sDRF* uDRF* dDRF*
#> 1  D1,D2            20 -0.195 0.329 0.382 -0.011 0.019 0.022
DRF(mod, DIF=TRUE, focal_items=11:20)
#>    groups    item   sDIF  uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1   D1,D2 Item_11 -0.080 0.119 0.131 -0.096 0.143 0.157
#> 2   D1,D2 Item_12  0.011 0.024 0.031  0.013 0.027 0.035
#> 3   D1,D2 Item_13 -0.068 0.069 0.072 -0.111 0.112 0.118
#> 4   D1,D2 Item_14 -0.010 0.121 0.134 -0.009 0.105 0.117
#> 5   D1,D2 Item_15 -0.083 0.083 0.085 -0.125 0.125 0.128
#> 6   D1,D2 Item_16 -0.393 0.402 0.522 -0.358 0.366 0.475
#> 7   D1,D2 Item_17 -0.053 0.219 0.248 -0.067 0.279 0.317
#> 8   D1,D2 Item_18  0.038 0.093 0.110  0.053 0.131 0.154
#> 9   D1,D2 Item_19  0.073 0.104 0.122  0.107 0.152 0.179
#> 10  D1,D2 Item_20  0.370 0.425 0.542  0.448 0.515 0.657
DRF(mod, DIF.cats=TRUE, focal_items=11:20)
#>    groups    item cat   sDIF  uDIF  dDIF
#> 1   D1,D2 Item_11   1  0.009 0.021 0.024
#> 2   D1,D2 Item_11   2  0.012 0.012 0.012
#> 3   D1,D2 Item_11   3 -0.010 0.015 0.018
#> 4   D1,D2 Item_11   4  0.032 0.032 0.034
#> 5   D1,D2 Item_11   5 -0.041 0.045 0.056
#> 6   D1,D2 Item_12   1 -0.004 0.008 0.010
#> 7   D1,D2 Item_12   2 -0.015 0.015 0.017
#> 8   D1,D2 Item_12   3  0.031 0.031 0.036
#> 9   D1,D2 Item_12   4 -0.013 0.013 0.015
#> 10  D1,D2 Item_12   5  0.001 0.005 0.008
#> 11  D1,D2 Item_13   1  0.012 0.012 0.015
#> 12  D1,D2 Item_13   2  0.017 0.017 0.018
#> 13  D1,D2 Item_13   3  0.010 0.013 0.016
#> 14  D1,D2 Item_13   4 -0.050 0.050 0.053
#> 15  D1,D2 Item_13   5  0.011 0.011 0.016
#> 16  D1,D2 Item_14   1 -0.002 0.028 0.034
#> 17  D1,D2 Item_14   2  0.011 0.018 0.023
#> 18  D1,D2 Item_14   3 -0.004 0.012 0.013
#> 19  D1,D2 Item_14   4 -0.010 0.013 0.015
#> 20  D1,D2 Item_14   5  0.004 0.034 0.037
#> 21  D1,D2 Item_15   1  0.006 0.006 0.006
#> 22  D1,D2 Item_15   2  0.033 0.033 0.034
#> 23  D1,D2 Item_15   3 -0.014 0.014 0.018
#> 24  D1,D2 Item_15   4 -0.011 0.011 0.012
#> 25  D1,D2 Item_15   5 -0.014 0.014 0.015
#> 26  D1,D2 Item_16   1  0.099 0.103 0.126
#> 27  D1,D2 Item_16   2  0.004 0.025 0.031
#> 28  D1,D2 Item_16   3 -0.008 0.017 0.021
#> 29  D1,D2 Item_16   4 -0.001 0.033 0.047
#> 30  D1,D2 Item_16   5 -0.095 0.095 0.144
#> 31  D1,D2 Item_17   1 -0.147 0.147 0.175
#> 32  D1,D2 Item_17   2  0.154 0.154 0.170
#> 33  D1,D2 Item_17   3  0.024 0.024 0.024
#> 34  D1,D2 Item_17   4  0.132 0.132 0.152
#> 35  D1,D2 Item_17   5 -0.162 0.162 0.191
#> 36  D1,D2 Item_18   1 -0.055 0.055 0.064
#> 37  D1,D2 Item_18   2 -0.039 0.040 0.043
#> 38  D1,D2 Item_18   3  0.162 0.162 0.164
#> 39  D1,D2 Item_18   4 -0.023 0.023 0.024
#> 40  D1,D2 Item_18   5 -0.044 0.044 0.049
#> 41  D1,D2 Item_19   1 -0.133 0.133 0.145
#> 42  D1,D2 Item_19   2  0.054 0.059 0.083
#> 43  D1,D2 Item_19   3  0.078 0.078 0.083
#> 44  D1,D2 Item_19   4  0.137 0.137 0.155
#> 45  D1,D2 Item_19   5 -0.138 0.138 0.149
#> 46  D1,D2 Item_20   1 -0.072 0.098 0.110
#> 47  D1,D2 Item_20   2 -0.038 0.040 0.056
#> 48  D1,D2 Item_20   3  0.016 0.024 0.028
#> 49  D1,D2 Item_20   4  0.000 0.011 0.015
#> 50  D1,D2 Item_20   5  0.095 0.102 0.146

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
