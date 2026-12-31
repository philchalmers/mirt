# Test for differential item functioning (DIF)

Tests whether items behave differently across two or more groups, after
accounting for differences between the groups on the latent trait(s).
Starting from a fitted
[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
(or
[`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md))
model, this function repeatedly frees or constrains the item parameters
across groups and compares the resulting models using likelihood-ratio
or Wald tests, so that the models do not need to be specified by hand.

## Usage

``` r
DIF(
  MGmodel,
  which.par,
  scheme = "add",
  items2test = 1:extract.mirt(MGmodel, "nitems"),
  groups2test = "all",
  seq_stat = "SABIC",
  Wald = FALSE,
  p.adjust = "holm",
  pairwise = FALSE,
  return_models = FALSE,
  return_seq_model = FALSE,
  max_run = Inf,
  plotdif = FALSE,
  type = "trace",
  simplify = TRUE,
  verbose = interactive(),
  ...
)
```

## Arguments

- MGmodel:

  an object returned from
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
  to be used as the starting (baseline) model

- which.par:

  a character vector containing the names of the parameters to test for
  DIF (e.g., `c('a1', 'd')`)

- scheme:

  type of DIF analysis to perform, either by adding or dropping equality
  constraints across groups. These can be:

  'add'

  :   constrain the parameters in `which.par` to be equal across groups,
      one item at a time. Use this when the item parameters are freely
      estimated across groups in the starting model, and when using Wald
      tests

  'drop'

  :   freely estimate the parameters in `which.par` across groups, one
      item at a time. Use this when the item parameters are constrained
      to be equal across groups in the starting model

  'add_sequential'

  :   repeat the `'add'` scheme several times. After each pass, items
      that do not show DIF according to the `seq_stat` criteria are
      constrained to be equal, and the tests are repeated. The search
      stops when no more items without DIF are found, and the items that
      displayed DIF are returned. Note that the DIF statistics are
      relative to the final model, which includes the DIF effects

  'drop_sequential'

  :   repeat the `'drop'` scheme several times. After each pass, items
      that show DIF according to the `seq_stat` criteria are freely
      estimated across groups, and the remaining items are tested again.
      The search stops when no more items showing DIF are found, and the
      items that displayed DIF are returned. Note that the DIF
      statistics are relative to the final model, which includes the DIF
      effects

- items2test:

  a numeric vector, or character vector containing the item names,
  indicating which items will be tested for DIF. In models where anchor
  items are known, omit them from this vector. For example, if items 1
  and 2 are anchors in a 10 item test, then `items2test = 3:10` would
  work for testing the remaining items (important to remember when using
  sequential schemes)

- groups2test:

  a character vector indicating which groups to compare. Default is
  `'all'`, which tests all of the groups jointly. For example, if the
  group names were 'g1', 'g2' and 'g3', and DIF was only to be
  investigated between group 'g1' and 'g3' then pass
  `groups2test = c('g1', 'g3')`. The parameters of the tested item are
  then freely estimated in the remaining groups (for the dropping
  schemes, in both of the models that are compared), so that DIF in
  these groups does not affect the test

- seq_stat:

  the statistic used to decide whether an item shows DIF in the
  sequential schemes. Potential values are (in descending order of
  power) `'AIC'`, `'SABIC'`, `'HQ'`, and `'BIC'`. If a numeric value is
  input that ranges between 0 and 1, the 'p' value will be tested (e.g.,
  `seq_stat = .05` will test for the difference of p \< .05 in the add
  scheme, or p \> .05 in the drop scheme), along with the specified
  `p.adjust` input

- Wald:

  logical; perform Wald tests for DIF instead of likelihood ratio tests?
  For projective IRT models from
  [`pirt`](https://philchalmers.github.io/mirt/reference/pirt.md) Wald
  tests are always used (with `scheme = 'add'`), as these models are
  fitted to projected expected counts rather than by maximizing the
  likelihood of the observed data, and therefore likelihood-based
  comparisons are not meaningful

- p.adjust:

  how to adjust the p-values for multiple testing, passed to the
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) function. Default
  uses the Holm-sequential Bonferroni adjustment. Adjusted values are
  located in the `adj_p` element of the output

- pairwise:

  logical; perform pairwise tests between groups when the number of
  groups is greater than 2? Useful as quickly specified post-hoc tests

- return_models:

  logical; return estimated model objects for further analysis? Default
  is FALSE

- return_seq_model:

  logical; for the sequential schemes, return the final multiple-group
  model, in which the parameters of the items displaying DIF are freely
  estimated? This is generally only useful when
  `scheme = 'add_sequential'`. Default is FALSE

- max_run:

  a number indicating the maximum number of passes to perform in
  sequential searches. The default is to perform search until no further
  DIF is found

- plotdif:

  logical; create item plots for items that are displaying DIF according
  to the `seq_stat` criteria? Only available for 'add' type schemes. For
  Wald tests items are flagged by their adjusted p-values, using a
  cut-off of .05 unless `seq_stat` is numeric

- type:

  the `type` of plot argument passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). Default is
  'trace', though another good option is 'infotrace'. For ease of
  viewing, the `facet_item` argument to mirt's
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) function is
  set to `TRUE`

- simplify:

  logical; simplify the output by returning a data.frame object with the
  differences between AIC, BIC, etc, as well as the chi-squared test
  (X2) and associated df and p-values

- verbose:

  logical; print extra information to the console?

- ...:

  additional arguments to be passed to
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
  and `plot`

## Value

a `mirt_df` object with the DIF statistics for each item, or a list when
`return_models` or `simplify` are modified. The object also contains a
`'DIF_coefficients'` attribute with the item parameter estimates in each
group, which can be viewed with `extract.mirt(x, 'DIF_coefficients')`

## Details

For the groups to be comparable they must be on the same scale. The
starting model should therefore usually have 1) a set of 'anchor' items,
whose parameters are constrained to be equal across the groups, and 2)
freely estimated latent means and variances in all groups except the
first (the 'reference' group). Otherwise, genuine group differences on
the latent trait may be mistaken for DIF.

As many models may need to be fitted, consider defining a
[`mirtCluster`](https://philchalmers.github.io/mirt/reference/mirtCluster.md)
beforehand to fit them in parallel.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P., Counsell, A., and Flora, D. B. (2016). It might not
make a big DIF: Improved Differential Test Functioning statistics that
account for sampling variability. *Educational and Psychological
Measurement, 76*, 114-140.
[doi:10.1177/0013164415584576](https://doi.org/10.1177/0013164415584576)

## See also

[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`DRF`](https://philchalmers.github.io/mirt/reference/DRF.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

# simulate data where group 2 has a smaller slopes and more extreme intercepts
set.seed(12345)
a1 <- a2 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d1 <- d2 <- matrix(rnorm(15,0,.7),ncol=1)
a2[1:2, ] <- a1[1:2, ]/3
d1[c(1,3), ] <- d2[c(1,3), ]/4
head(data.frame(a.group1 = a1, a.group2 = a2, d.group1 = d1, d.group2 = d2))
#>    a.group1  a.group2    d.group1   d.group2
#> 1 1.1756586 0.3918862  0.14295747  0.5718299
#> 2 1.2128398 0.4042799 -0.62045026 -0.6204503
#> 3 0.9672090 0.9672090 -0.05802608 -0.2321043
#> 4 0.8639508 0.8639508  0.78449886  0.7844989
#> 5 1.1817662 1.1817662  0.20910659  0.2091066
#> 6 0.4546132 0.4546132  0.54573535  0.5457353
itemtype <- rep('2PL', nrow(a1))
N <- 1000
dataset1 <- simdata(a1, d1, N, itemtype)
dataset2 <- simdata(a2, d2, N, itemtype, mu = .1, sigma = matrix(1.5))
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

#### no anchors, all items tested for DIF by adding item constrains one item at a time.
# define a parallel cluster (optional) to help speed up internal functions
if(interactive()) mirtCluster()

# Information matrix with Oakes' identity (not controlling for latent group differences)
# NOTE: Without properly equating the groups the following example code is not testing for DIF,
     # but instead reflects a combination of DIF + latent-trait distribution effects
model <- multipleGroup(dat, 1, group, SE = TRUE)

# Likelihood-ratio test for DIF (as well as model information)
dif <- DIF(model, c('a1', 'd'))
#> NOTE: No hyper-parameters were estimated in the DIF model. 
#>       For effective DIF testing, freeing the focal group hyper-parameters is recommended.
dif
#>         groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
#> Item_1   D1,D2      TRUE -47.392 -42.544 -43.279 -36.190 51.392  2     0 0.000
#> Item_2   D1,D2      TRUE -30.694 -25.847 -26.581 -19.493 34.694  2     0 0.000
#> Item_3   D1,D2      TRUE  -3.505   1.343   0.608   7.697  7.505  2 0.023 0.258
#> Item_4   D1,D2      TRUE  -3.924   0.923   0.189   7.277  7.924  2 0.019 0.228
#> Item_5   D1,D2      TRUE  -3.430   1.418   0.683   7.772   7.43  2 0.024 0.258
#> Item_6   D1,D2      TRUE   1.984   6.831   6.097  13.186  2.016  2 0.365 1.000
#> Item_7   D1,D2      TRUE   3.560   8.408   7.673  14.762   0.44  2 0.803 1.000
#> Item_8   D1,D2      TRUE   0.758   5.606   4.871  11.960  3.242  2 0.198 1.000
#> Item_9   D1,D2      TRUE  -6.627  -1.779  -2.514   4.575 10.627  2 0.005 0.064
#> Item_10  D1,D2      TRUE   2.608   7.455   6.721  13.810  1.392  2 0.499 1.000
#> Item_11  D1,D2      TRUE  -2.691   2.156   1.422   8.511  6.691  2 0.035 0.317
#> Item_12  D1,D2      TRUE  -1.752   3.096   2.361   9.450  5.752  2 0.056 0.451
#> Item_13  D1,D2      TRUE   3.549   8.397   7.662  14.751  0.451  2 0.798 1.000
#> Item_14  D1,D2      TRUE  -0.230   4.617   3.883  10.971   4.23  2 0.121 0.844
#> Item_15  D1,D2      TRUE   0.604   5.452   4.717  11.806  3.396  2 0.183 1.000

# function silently includes "DIF_coefficients" attribute to view
# the IRT parameters post-completion
extract.mirt(dif, "DIF_coefficients")
#> $Item_1
#>           a1         d g u
#> D1 0.7266725 0.3927999 0 1
#> D2 0.7266725 0.3927999 0 1
#> 
#> $Item_2
#>           a1          d g u
#> D1 0.7539373 -0.6375251 0 1
#> D2 0.7539373 -0.6375251 0 1
#> 
#> $Item_3
#>          a1           d g u
#> D1 1.168491 -0.07999209 0 1
#> D2 1.168491 -0.07999209 0 1
#> 
#> $Item_4
#>          a1        d g u
#> D1 1.096698 0.869132 0 1
#> D2 1.096698 0.869132 0 1
#> 
#> $Item_5
#>          a1         d g u
#> D1 1.252908 0.2536015 0 1
#> D2 1.252908 0.2536015 0 1
#> 
#> $Item_6
#>           a1         d g u
#> D1 0.5037439 0.7301472 0 1
#> D2 0.5037439 0.7301472 0 1
#> 
#> $Item_7
#>          a1        d g u
#> D1 1.328443 1.036031 0 1
#> D2 1.328443 1.036031 0 1
#> 
#> $Item_8
#>          a1          d g u
#> D1 1.034051 -0.3276297 0 1
#> D2 1.034051 -0.3276297 0 1
#> 
#> $Item_9
#>          a1          d g u
#> D1 1.098988 -0.9946257 0 1
#> D2 1.098988 -0.9946257 0 1
#> 
#> $Item_10
#>           a1         d g u
#> D1 0.8113969 -1.094155 0 1
#> D2 0.8113969 -1.094155 0 1
#> 
#> $Item_11
#>           a1        d g u
#> D1 0.9764917 1.330844 0 1
#> D2 0.9764917 1.330844 0 1
#> 
#> $Item_12
#>          a1          d g u
#> D1 1.721915 -0.2086444 0 1
#> D2 1.721915 -0.2086444 0 1
#> 
#> $Item_13
#>          a1         d g u
#> D1 1.285654 0.4088612 0 1
#> D2 1.285654 0.4088612 0 1
#> 
#> $Item_14
#>          a1         d g u
#> D1 1.221979 0.4995707 0 1
#> D2 1.221979 0.4995707 0 1
#> 
#> $Item_15
#>           a1           d g u
#> D1 0.9938255 -0.06589273 0 1
#> D2 0.9938255 -0.06589273 0 1
#> 

# same as above, but using Wald tests with Benjamini & Hochberg adjustment
DIF(model, c('a1', 'd'), Wald = TRUE, p.adjust = 'fdr')
#> NOTE: No hyper-parameters were estimated in the DIF model. 
#>       For effective DIF testing, freeing the focal group hyper-parameters is recommended.
#>         groups      W df     p adj_p
#> Item_1   D1,D2 48.113  2     0 0.000
#> Item_2   D1,D2 30.542  2     0 0.000
#> Item_3   D1,D2  7.336  2 0.026 0.065
#> Item_4   D1,D2  7.721  2 0.021 0.065
#> Item_5   D1,D2  7.290  2 0.026 0.065
#> Item_6   D1,D2  2.010  2 0.366 0.458
#> Item_7   D1,D2  0.439  2 0.803 0.803
#> Item_8   D1,D2  3.220  2   0.2 0.273
#> Item_9   D1,D2 10.414  2 0.005 0.027
#> Item_10  D1,D2  1.391  2 0.499 0.576
#> Item_11  D1,D2  6.508  2 0.039 0.083
#> Item_12  D1,D2  5.579  2 0.061 0.115
#> Item_13  D1,D2  0.453  2 0.797 0.803
#> Item_14  D1,D2  4.171  2 0.124 0.207
#> Item_15  D1,D2  3.373  2 0.185 0.273

# equate the groups by assuming the last 5 items have no DIF
itemnames <- colnames(dat)
model <- multipleGroup(dat, 1, group, SE = TRUE,
   invariance = c(itemnames[11:ncol(dat)], 'free_means', 'free_var'))

# test whether adding slopes and intercepts constraints results in DIF. Plot items showing DIF
resulta1d <- DIF(model, c('a1', 'd'), plotdif = TRUE, items2test=1:10)

resulta1d
#>         groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
#> Item_1   D1,D2      TRUE -54.287 -49.439 -50.173 -43.085 58.287  2     0     0
#> Item_2   D1,D2      TRUE -42.948 -38.100 -38.835 -31.746 46.948  2     0     0
#> Item_3   D1,D2      TRUE   0.480   5.328   4.593  11.682   3.52  2 0.172     1
#> Item_4   D1,D2      TRUE   2.394   7.242   6.507  13.596  1.606  2 0.448     1
#> Item_5   D1,D2      TRUE   1.068   5.916   5.181  12.270  2.932  2 0.231     1
#> Item_6   D1,D2      TRUE   0.088   4.935   4.201  11.289  3.912  2 0.141     1
#> Item_7   D1,D2      TRUE   3.053   7.901   7.166  14.255  0.947  2 0.623     1
#> Item_8   D1,D2      TRUE   3.653   8.500   7.766  14.854  0.347  2 0.841     1
#> Item_9   D1,D2      TRUE   2.171   7.019   6.284  13.373  1.829  2 0.401     1
#> Item_10  D1,D2      TRUE   3.608   8.456   7.721  14.810  0.392  2 0.822     1

# test whether adding only slope constraints results in DIF for all items
DIF(model, 'a1', items2test=1:10)
#>         groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
#> Item_1   D1,D2      TRUE -22.268 -19.845 -20.212 -16.668 24.268  1     0 0.000
#> Item_2   D1,D2      TRUE -43.939 -41.515 -41.882 -38.338 45.939  1     0 0.000
#> Item_3   D1,D2      TRUE   1.136   3.560   3.192   6.737  0.864  1 0.353 1.000
#> Item_4   D1,D2      TRUE   0.524   2.948   2.581   6.125  1.476  1 0.224 1.000
#> Item_5   D1,D2      TRUE   1.966   4.390   4.023   7.567  0.034  1 0.854 1.000
#> Item_6   D1,D2      TRUE  -0.888   1.535   1.168   4.712  2.888  1 0.089 0.714
#> Item_7   D1,D2      TRUE   1.182   3.605   3.238   6.782  0.818  1 0.366 1.000
#> Item_8   D1,D2      TRUE   1.920   4.344   3.977   7.521   0.08  1 0.778 1.000
#> Item_9   D1,D2      TRUE   1.132   3.556   3.189   6.733  0.868  1 0.352 1.000
#> Item_10  D1,D2      TRUE   1.999   4.422   4.055   7.600  0.001  1  0.97 1.000

# Determine whether it's a1 or d parameter causing DIF (could be joint, however)
(a1s <- DIF(model, 'a1', items2test = 1:3))
#>        groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
#> Item_1  D1,D2      TRUE -22.268 -19.845 -20.212 -16.668 24.268  1     0 0.000
#> Item_2  D1,D2      TRUE -43.939 -41.515 -41.882 -38.338 45.939  1     0 0.000
#> Item_3  D1,D2      TRUE   1.136   3.560   3.192   6.737  0.864  1 0.353 0.353
(ds <- DIF(model, 'd', items2test = 1:3))
#>        groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
#> Item_1  D1,D2      TRUE -26.765 -24.341 -24.709 -21.164 28.765  1     0 0.000
#> Item_2  D1,D2      TRUE   1.649   4.073   3.706   7.250  0.351  1 0.554 0.554
#> Item_3  D1,D2      TRUE  -0.764   1.660   1.292   4.837  2.764  1 0.096 0.193

### drop down approach (freely estimating parameters across groups) when
### specifying a highly constrained model with estimated latent parameters
model_constrained <- multipleGroup(dat, 1, group,
  invariance = c(colnames(dat), 'free_means', 'free_var'))
dropdown <- DIF(model_constrained, c('a1', 'd'), scheme = 'drop')
dropdown
#>         groups converged     AIC   SABIC      HQ     BIC     X2 df     p adj_p
#> Item_1   D1,D2      TRUE -54.831 -49.983 -50.718 -43.629 58.831  2     0 0.000
#> Item_2   D1,D2      TRUE -44.543 -39.696 -40.430 -33.341 48.543  2     0 0.000
#> Item_3   D1,D2      TRUE  -2.907   1.940   1.206   8.294  6.907  2 0.032 0.411
#> Item_4   D1,D2      TRUE  -0.880   3.968   3.233  10.322   4.88  2 0.087 1.000
#> Item_5   D1,D2      TRUE   0.819   5.667   4.932  12.021  3.181  2 0.204 1.000
#> Item_6   D1,D2      TRUE   1.110   5.958   5.223  12.312   2.89  2 0.236 1.000
#> Item_7   D1,D2      TRUE   3.740   8.588   7.854  14.942   0.26  2 0.878 1.000
#> Item_8   D1,D2      TRUE   2.534   7.382   6.647  13.736  1.466  2 0.481 1.000
#> Item_9   D1,D2      TRUE  -0.376   4.472   3.737  10.826  4.376  2 0.112 1.000
#> Item_10  D1,D2      TRUE   3.392   8.240   7.505  14.594  0.608  2 0.738 1.000
#> Item_11  D1,D2      TRUE   0.567   5.415   4.680  11.769  3.433  2  0.18 1.000
#> Item_12  D1,D2      TRUE   1.929   6.777   6.042  13.131  2.071  2 0.355 1.000
#> Item_13  D1,D2      TRUE   1.420   6.268   5.533  12.622   2.58  2 0.275 1.000
#> Item_14  D1,D2      TRUE   2.568   7.416   6.681  13.770  1.432  2 0.489 1.000
#> Item_15  D1,D2      TRUE   2.250   7.098   6.363  13.452   1.75  2 0.417 1.000

# View silent "DIF_coefficients" attribute
extract.mirt(dropdown, "DIF_coefficients")
#> $Item_1
#>          a1         d g u
#> D1 1.014559 0.1003010 0 1
#> D2 0.417691 0.6428157 0 1
#> 
#> $Item_2
#>           a1          d g u
#> D1 1.2408171 -0.7062705 0 1
#> D2 0.3510958 -0.6535578 0 1
#> 
#> $Item_3
#>           a1           d g u
#> D1 0.9796165 -0.02589114 0 1
#> D2 1.2250289 -0.26602625 0 1
#> 
#> $Item_4
#>           a1         d g u
#> D1 0.8832135 0.8387615 0 1
#> D2 1.1907108 0.8016839 0 1
#> 
#> $Item_5
#>          a1         d g u
#> D1 1.114113 0.1276270 0 1
#> D2 1.250470 0.3048931 0 1
#> 
#> $Item_6
#>           a1         d g u
#> D1 0.5615217 0.6819196 0 1
#> D2 0.3955665 0.7465692 0 1
#> 
#> $Item_7
#>          a1         d g u
#> D1 1.282717 1.0041826 0 1
#> D2 1.196375 0.9647772 0 1
#> 
#> $Item_8
#>           a1          d g u
#> D1 0.8956977 -0.3268613 0 1
#> D2 1.0327004 -0.4226672 0 1
#> 
#> $Item_9
#>           a1         d g u
#> D1 0.8807396 -1.056107 0 1
#> D2 1.1475164 -1.007901 0 1
#> 
#> $Item_10
#>           a1         d g u
#> D1 0.7282172 -1.084100 0 1
#> D2 0.7786560 -1.175779 0 1
#> 
#> $Item_11
#>           a1        d g u
#> D1 0.8392915 1.190704 0 1
#> D2 1.0073593 1.423454 0 1
#> 
#> $Item_12
#>          a1          d g u
#> D1 1.474785 -0.2521237 0 1
#> D2 1.785308 -0.3127304 0 1
#> 
#> $Item_13
#>          a1         d g u
#> D1 1.229336 0.4370257 0 1
#> D2 1.150371 0.2632756 0 1
#> 
#> $Item_14
#>          a1         d g u
#> D1 1.040126 0.4530239 0 1
#> D2 1.223977 0.4401349 0 1
#> 
#> $Item_15
#>           a1           d g u
#> D1 0.8560356 -0.06159496 0 1
#> D2 0.9899952 -0.16143213 0 1
#> 

# }

if (FALSE) { # \dontrun{
### sequential schemes (add constraints)

### sequential searches using SABIC as the selection criteria
# starting from completely different models
stepup <- DIF(model, c('a1', 'd'), scheme = 'add_sequential',
              items2test=1:10)
stepup

# step down procedure for highly constrained model
stepdown <- DIF(model_constrained, c('a1', 'd'), scheme = 'drop_sequential')
stepdown

# view final MG model (only useful when scheme is 'add_sequential')
updated_mod <- DIF(model, c('a1', 'd'), scheme = 'add_sequential',
               return_seq_model=TRUE)
plot(updated_mod, type='trace')
} # }

# \donttest{


# }

if (FALSE) { # \dontrun{
###################################
# Multi-group example

a1 <- a2 <- a3 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d1 <- d2 <- d3 <- matrix(rnorm(15,0,.7),ncol=1)
a2[1:2, ] <- a1[1:2, ]/3
d3[c(1,3), ] <- d2[c(1,3), ]/4
head(data.frame(a.group1 = a1, a.group2 = a2, a.group3 = a3,
                d.group1 = d1, d.group2 = d2, d.group3 = d3))
itemtype <- rep('2PL', nrow(a1))
N <- 1000
dataset1 <- simdata(a1, d1, N, itemtype)
dataset2 <- simdata(a2, d2, N, itemtype, mu = .1, sigma = matrix(1.5))
dataset3 <- simdata(a3, d3, N, itemtype, mu = .2)
dat <- rbind(dataset1, dataset2, dataset3)
group <- gl(3, N, labels = c('g1', 'g2', 'g3'))

# equate the groups by assuming the last 5 items have no DIF
itemnames <- colnames(dat)
model <- multipleGroup(dat, group=group, SE=TRUE,
   invariance = c(itemnames[11:ncol(dat)], 'free_means', 'free_var'))
coef(model, simplify=TRUE)

# omnibus tests
dif <- DIF(model, which.par = c('a1', 'd'), items2test=1:9)
dif

# pairwise post-hoc tests for items flagged via omnibus tests
dif.posthoc <- DIF(model, which.par = c('a1', 'd'), items2test=1:2,
                   pairwise = TRUE)
dif.posthoc

# further probing for df = 1 tests, this time with Wald tests
DIF(model, which.par = c('a1'), items2test=1:2, pairwise = TRUE,
    Wald=TRUE)
DIF(model, which.par = c('d'), items2test=1:2, pairwise = TRUE,
    Wald=TRUE)
} # }

# \donttest{

#################
# Restricted DIF tests when categories missing across groups

set.seed(1234)
a1 <- a2 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
diffs <- t(apply(matrix(runif(15*4, .3, 1), 15), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d1 <- d2 <- diffs + rnorm(15)
d1[1,] <- d2[1,] <- d2[1,] + 3
d1[1,1] <- d2[1,1] <- 6.5
head(data.frame(a.group1 = a1, a.group2 = a2, d.group1 = d1, d.group2 = d2))
#>    a.group1  a.group2 d.group1.1 d.group1.2 d.group1.3 d.group1.4 d.group2.1
#> 1 0.6378803 0.6378803  6.5000000  2.4871862  1.5818025  0.9183695  6.5000000
#> 2 1.0832288 1.0832288 -0.2199468 -0.9939130 -1.3232131 -1.8921998 -0.2199468
#> 3 1.3253324 1.3253324 -0.4240925 -1.0635864 -1.5856139 -1.9346507 -0.4240925
#> 4 0.2962907 0.2962907  0.1151598 -0.3555904 -0.6652154 -1.1896665  0.1151598
#> 5 1.1287374 1.1287374  0.5556621 -0.2801597 -0.7474777 -1.5154245  0.5556621
#> 6 1.1518168 1.1518168 -0.9079036 -1.2595495 -2.0540958 -3.0025761 -0.9079036
#>   d.group2.2 d.group2.3 d.group2.4
#> 1  2.4871862  1.5818025  0.9183695
#> 2 -0.9939130 -1.3232131 -1.8921998
#> 3 -1.0635864 -1.5856139 -1.9346507
#> 4 -0.3555904 -0.6652154 -1.1896665
#> 5 -0.2801597 -0.7474777 -1.5154245
#> 6 -1.2595495 -2.0540958 -3.0025761
itemtype <- rep('graded', nrow(a1))
N <- 1000
dataset1 <- simdata(a1, d1, N, itemtype=itemtype, mu = -1)
dataset2 <- simdata(a2, d2, N, itemtype=itemtype, mu = 1)
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))
itemstats(dat, group = group)
#> $D1
#> $D1$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000     18.724    8.602     0.685 0.675     4.905  0.127 0.045
#> 
#> $D1$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 5 3.170 1.130     0.247 0.068       0.664
#> Item_2  1000 5 0.587 1.190     0.339 0.129       0.653
#> Item_3  1000 5 0.506 1.166     0.353 0.134       0.652
#> Item_4  1000 5 1.288 1.621     0.147 0.037       0.682
#> Item_5  1000 5 0.888 1.347     0.381 0.158       0.646
#> Item_6  1000 5 0.351 0.921     0.280 0.094       0.662
#> Item_7  1000 5 0.929 1.410     0.263 0.086       0.662
#> Item_8  1000 5 0.610 1.131     0.267 0.096       0.662
#> Item_9  1000 5 0.705 1.284     0.233 0.078       0.666
#> Item_10 1000 5 1.269 1.583     0.242 0.067       0.667
#> Item_11 1000 5 1.765 1.646     0.300 0.104       0.658
#> Item_12 1000 5 2.801 1.419     0.240 0.068       0.666
#> Item_13 1000 5 0.877 1.384     0.351 0.134       0.650
#> Item_14 1000 5 2.420 1.640     0.358 0.149       0.648
#> Item_15 1000 5 0.558 1.140     0.346 0.127       0.653
#> 
#> 
#> $D2
#> $D2$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000     36.358   10.563     0.727  0.73     5.488  0.151 0.058
#> 
#> $D2$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 4 3.630 0.850     0.222 0.063       0.726
#> Item_2  1000 5 2.019 1.716     0.409 0.179       0.707
#> Item_3  1000 5 2.160 1.755     0.425 0.195       0.705
#> Item_4  1000 5 1.855 1.735     0.195 0.045       0.732
#> Item_5  1000 5 2.496 1.600     0.403 0.177       0.708
#> Item_6  1000 5 1.556 1.604     0.445 0.216       0.703
#> Item_7  1000 5 2.223 1.673     0.320 0.115       0.718
#> Item_8  1000 5 1.799 1.660     0.345 0.133       0.715
#> Item_9  1000 5 1.897 1.689     0.343 0.128       0.715
#> Item_10 1000 5 2.538 1.618     0.281 0.087       0.722
#> Item_11 1000 5 3.049 1.346     0.304 0.115       0.719
#> Item_12 1000 5 3.472 1.090     0.220 0.059       0.726
#> Item_13 1000 5 1.984 1.711     0.325 0.130       0.717
#> Item_14 1000 5 3.576 1.022     0.273 0.086       0.722
#> Item_15 1000 5 2.104 1.635     0.450 0.218       0.703
#> 
#> 

# notice table of counts for item 1, lowest category missing in D2
table(dat[,1], group)
#>    group
#>      D1  D2
#>   0   3   0
#>   1 136  65
#>   2 141  49
#>   3 128  77
#>   4 592 809

# ensure that missing intercept information borrowed from non-missing group
mod <- multipleGroup(dat, group=group,
                     invariance = c('free_means', 'free_vars', colnames(dat)))
coef(mod, simplify=TRUE)
#> $D1
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  0.592  6.236  1.833  0.993  0.364
#> Item_2  1.071 -1.334 -2.093 -2.410 -3.048
#> Item_3  1.290 -1.748 -2.347 -2.828 -3.162
#> Item_4  0.343 -0.201 -0.678 -0.982 -1.501
#> Item_5  1.101 -0.572 -1.441 -1.881 -2.687
#> Item_6  1.165 -2.158 -2.558 -3.307 -4.290
#> Item_7  0.777 -0.600 -1.063 -1.617 -2.267
#> Item_8  0.839 -0.995 -1.801 -2.443 -2.843
#> Item_9  0.801 -0.995 -1.636 -1.976 -2.693
#> Item_10 0.686 -0.124 -0.511 -1.150 -1.637
#> Item_11 0.793  0.639 -0.008 -0.426 -1.353
#> Item_12 0.604  2.064  1.450  0.560 -0.029
#> Item_13 0.759 -0.668 -1.466 -1.783 -2.316
#> Item_14 1.023  1.416  0.984  0.067 -0.278
#> Item_15 1.191 -1.295 -2.216 -2.599 -3.478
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
#> Item_1  0.592  6.236  1.833  0.993  0.364
#> Item_2  1.071 -1.334 -2.093 -2.410 -3.048
#> Item_3  1.290 -1.748 -2.347 -2.828 -3.162
#> Item_4  0.343 -0.201 -0.678 -0.982 -1.501
#> Item_5  1.101 -0.572 -1.441 -1.881 -2.687
#> Item_6  1.165 -2.158 -2.558 -3.307 -4.290
#> Item_7  0.777 -0.600 -1.063 -1.617 -2.267
#> Item_8  0.839 -0.995 -1.801 -2.443 -2.843
#> Item_9  0.801 -0.995 -1.636 -1.976 -2.693
#> Item_10 0.686 -0.124 -0.511 -1.150 -1.637
#> Item_11 0.793  0.639 -0.008 -0.426 -1.353
#> Item_12 0.604  2.064  1.450  0.560 -0.029
#> Item_13 0.759 -0.668 -1.466 -1.783 -2.316
#> Item_14 1.023  1.416  0.984  0.067 -0.278
#> Item_15 1.191 -1.295 -2.216 -2.599 -3.478
#> 
#> $means
#>    F1 
#> 2.109 
#> 
#> $cov
#>       F1
#> F1 1.039
#> 
#> 

if(FALSE)
    DIF(mod, which.par = c('a1', 'd1', 'd2', 'd3', 'd4'),
        items2test=1, scheme = 'drop') # Not good ... d1 not identified

# test item for DIF, however omit d1 as this is not identified
DIF(mod, which.par = c('a1', 'd2', 'd3', 'd4'),
    items2test=1, scheme = 'drop')
#>        groups converged    AIC SABIC   HQ    BIC     X2 df     p adj_p
#> Item_1  D1,D2      TRUE -2.346  7.35 5.88 20.058 10.346  4 0.035 0.035

# plot resulting DIF test
difmod <- DIF(mod, which.par = c('a1', 'd2', 'd3', 'd4'),
              items2test=1, scheme = 'drop', return_models = TRUE)
itemplot(difmod[[1]], 1)

subset(DRF(difmod[[1]], DIF=TRUE, DIF.cats=TRUE), item == 'Item_1')
#>   groups   item cat   sDIF  uDIF  dDIF
#> 1  D1,D2 Item_1   1  0.000 0.000 0.000
#> 2  D1,D2 Item_1   2  0.058 0.058 0.073
#> 3  D1,D2 Item_1   3 -0.013 0.013 0.022
#> 4  D1,D2 Item_1   4  0.013 0.014 0.015
#> 5  D1,D2 Item_1   5 -0.057 0.057 0.064

itemplot(difmod[[1]], 1, type = 'score')

subset(DRF(difmod[[1]], DIF=TRUE), item == 'Item_1')
#>   groups   item  sDIF uDIF  dDIF  sDIF* uDIF* dDIF*
#> 1  D1,D2 Item_1 -0.16 0.16 0.188 -0.532 0.532 0.626

# }
```
