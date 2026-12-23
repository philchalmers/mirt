# Fit multiple-group and mixture models

Fits an IRT model to two or more groups of people at the same time. This
makes it possible to compare the groups on the latent trait(s), and to
study whether the items function in the same way in each group
(differential item functioning, DIF; see
[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md) and
[`DRF`](https://philchalmers.github.io/mirt/reference/DRF.md) for
convenient follow-up functions).

## Usage

``` r
multipleGroup(
  data,
  model = 1,
  group,
  itemtype = NULL,
  invariance = "",
  method = "EM",
  dentype = "Gaussian",
  itemdesign = NULL,
  item.formula = NULL,
  nruns = 1,
  return_max = TRUE,
  GenRandomPars = FALSE,
  verbose = interactive(),
  ...
)
```

## Arguments

- data:

  a `matrix` or `data.frame` that consists of numerically ordered data,
  organized in the form of integers, with missing data coded as `NA`

- model:

  string to be passed to, or a model object returned from,
  [`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
  declaring how the model is to be estimated in all groups (useful to
  apply constraints here)

- group:

  a `character` or `factor` vector indicating group membership. If a
  `character` vector is supplied this will be automatically transformed
  into a [`factor`](https://rdrr.io/r/base/factor.html) variable. The
  first level of the (factorized) grouping variable will be treated as
  the "reference" group

- itemtype:

  same as in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
  however may also be a matrix with one row per group and one column per
  item to use different types of items in each group. Rows of this input
  correspond to the levels of the `group` input or, for mixture models,
  to the latent classes

- invariance:

  a character vector indicating what should be equal, or free to vary,
  across the groups. Possible options are:

  `'free_mean'` or `'free_means'`

  :   freely estimate the latent means in all focal groups (reference
      group means are fixed to 0). To estimate all means use
      `'free_all_means'`

  `'free_var'` or `'free_vars'`

  :   freely estimate the latent variances in all focal groups
      (reference group variances are fixed to 1). To estimate all
      variances use `'free_all_vars'`

  `'slopes'`

  :   constrain all the slopes to be equal across all groups

  `'intercepts'`

  :   constrain all the intercepts to be equal across all groups. For
      nominal models this also includes the category specific slope
      parameters

  Item names (from `colnames(data)`) may also be included, which
  constrains all the estimated parameters in these items to be equal
  across groups. This is useful for selecting 'anchor' items, such as
  when linking different test forms or detecting differential item
  functioning (DIF)

- method:

  a character object that is either `'EM'`, `'AQEM'`, `'QMCEM'`, or
  `'MHRM'` (default is `'EM'`). See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details

- dentype:

  type of density form to use for the latent trait parameters. Current
  options include all of the methods described in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md), as
  well as

  - `'mixture-#'` estimates a mixture model, where the `#` is replaced
    by the number of latent classes (e.g., `'mixture-3'` will estimate 3
    classes). Each class has a normal latent trait distribution and is
    assigned the group name `MIXTURE_#`, where `#` is the class number.

    The class proportions are stored internally as log values, where the
    first is fixed at 0. As mixture models often converge to solutions
    that are not the best available, it is recommended to use the
    `nruns` argument

- itemdesign:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- item.formula:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- nruns:

  number of times the model should be fit to the data using different
  random starting values, which is particularly useful for mixture
  models. If greater than 1, `GenRandomPars` is set to `TRUE` by
  default. The runs will be performed in parallel if a
  [`mirtCluster`](https://philchalmers.github.io/mirt/reference/mirtCluster.md)
  was defined

- return_max:

  logical; when `nruns > 1`, return only the model with the highest
  log-likelihood? If FALSE, returns a list of all the estimated objects

- GenRandomPars:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- verbose:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- ...:

  additional arguments to be passed to the estimation engine. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details and examples

## Value

an object of class `MultipleGroupClass`
([MultipleGroupClass-class](https://philchalmers.github.io/mirt/reference/MultipleGroupClass-class.md)),
or `MixtureClass`
([MixtureClass-class](https://philchalmers.github.io/mirt/reference/MixtureClass-class.md))
for mixture models

## Details

By default the groups have nothing in common, so the results are the
same as fitting a separate model to each group with
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md). To link
the groups, constrain some or all of the item parameters to be equal
across groups. The easiest way is with the `invariance` input, though
the
[`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
syntax (`CONSTRAINB`) and the `constrain` input may also be used. Once
the groups share common items, the latent means and variances can be
estimated in all but the first (reference) group. For instance,
`invariance = c('slopes', 'intercepts', 'free_means', 'free_var')`
assumes that all items function the same way, while allowing the groups
to differ on the latent trait.

If the groups are not known in advance they can be estimated from the
data instead, which is called a mixture model. To do so, omit `group`
and use `dentype = 'mixture-#'`.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Magnus, B. E. and Garnier-Villarreal (2022). A multidimensional
zero-inflated graded response model for ordinal symptom data.
*Psychological Methods*, 27, 261-279.

Wall, M., M., Park, J., Y., and Moustaki I. (2015). IRT modeling in the
presence of zero-inflation with application to psychiatric disorder
severity. *Applied Psychological Measurement* 39: 583-597.

## See also

[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md),
[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md),
[`DRF`](https://philchalmers.github.io/mirt/reference/DRF.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

# single factor
set.seed(12345)
a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- matrix(rnorm(15,0,.7),ncol=1)
itemtype <- rep('2PL', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

# marginal information
itemstats(dat)
#> $overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  2000      7.936    3.558     0.777 0.779     1.674  0.189 0.051
#> 
#> $itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  2000 2 0.615 0.487     0.417 0.183       0.763
#> Item_2  2000 2 0.387 0.487     0.435 0.196       0.762
#> Item_3  2000 2 0.468 0.499     0.407 0.170       0.764
#> Item_4  2000 2 0.668 0.471     0.373 0.147       0.767
#> Item_5  2000 2 0.548 0.498     0.424 0.189       0.763
#> Item_6  2000 2 0.666 0.472     0.206 0.045       0.781
#> Item_7  2000 2 0.685 0.464     0.410 0.178       0.764
#> Item_8  2000 2 0.434 0.496     0.378 0.147       0.767
#> Item_9  2000 2 0.310 0.462     0.359 0.138       0.768
#> Item_10 2000 2 0.276 0.447     0.281 0.089       0.774
#> Item_11 2000 2 0.754 0.431     0.323 0.109       0.771
#> Item_12 2000 2 0.466 0.499     0.500 0.257       0.756
#> Item_13 2000 2 0.577 0.494     0.432 0.192       0.762
#> Item_14 2000 2 0.596 0.491     0.406 0.172       0.764
#> Item_15 2000 2 0.486 0.500     0.364 0.143       0.768
#> 

# conditional information
itemstats(dat, group=group)
#> $D1
#> $D1$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000       7.82    3.346     0.739  0.74     1.705  0.159 0.047
#> 
#> $D1$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 2 0.605 0.489     0.361 0.148       0.725
#> Item_2  1000 2 0.368 0.483     0.388 0.164       0.722
#> Item_3  1000 2 0.461 0.499     0.343 0.130       0.727
#> Item_4  1000 2 0.673 0.469     0.315 0.112       0.729
#> Item_5  1000 2 0.526 0.500     0.376 0.164       0.723
#> Item_6  1000 2 0.654 0.476     0.222 0.053       0.739
#> Item_7  1000 2 0.683 0.466     0.394 0.168       0.722
#> Item_8  1000 2 0.431 0.495     0.333 0.117       0.728
#> Item_9  1000 2 0.287 0.453     0.298 0.104       0.731
#> Item_10 1000 2 0.274 0.446     0.249 0.082       0.735
#> Item_11 1000 2 0.739 0.439     0.282 0.090       0.732
#> Item_12 1000 2 0.456 0.498     0.448 0.209       0.715
#> Item_13 1000 2 0.584 0.493     0.416 0.182       0.719
#> Item_14 1000 2 0.592 0.492     0.358 0.139       0.725
#> Item_15 1000 2 0.487 0.500     0.321 0.124       0.729
#> 
#> 
#> $D2
#> $D2$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000      8.052    3.757     0.807 0.809     1.643  0.218 0.064
#> 
#> $D2$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 2 0.624 0.485     0.470 0.236       0.794
#> Item_2  1000 2 0.406 0.491     0.475 0.237       0.794
#> Item_3  1000 2 0.474 0.500     0.465 0.234       0.794
#> Item_4  1000 2 0.664 0.473     0.426 0.196       0.797
#> Item_5  1000 2 0.571 0.495     0.468 0.230       0.794
#> Item_6  1000 2 0.678 0.467     0.192 0.045       0.813
#> Item_7  1000 2 0.688 0.464     0.425 0.198       0.797
#> Item_8  1000 2 0.436 0.496     0.418 0.187       0.798
#> Item_9  1000 2 0.332 0.471     0.411 0.183       0.798
#> Item_10 1000 2 0.279 0.449     0.311 0.107       0.805
#> Item_11 1000 2 0.769 0.422     0.361 0.140       0.802
#> Item_12 1000 2 0.476 0.500     0.548 0.316       0.788
#> Item_13 1000 2 0.570 0.495     0.448 0.209       0.796
#> Item_14 1000 2 0.599 0.490     0.450 0.219       0.795
#> Item_15 1000 2 0.486 0.500     0.405 0.180       0.799
#> 
#> 

mod_configural <- multipleGroup(dat, 1, group = group) #completely separate analyses
# limited information fit statistics
M2(mod_configural)
#>          X2  df     p RMSEA RMSEA_5 RMSEA_95 SRMSR.D1 SRMSR.D2   TLI CFI
#> M2* 175.198 180 0.587     0       0    0.009    0.024    0.023 1.001   1

mod_metric <- multipleGroup(dat, 1, group = group,
                            invariance=c('slopes', 'free_var')) #equal slopes
# equal intercepts, free variance and means
mod_scalar2 <- multipleGroup(dat, 1, group = group,
                             invariance=c('slopes', 'intercepts', 'free_var','free_means'))
mod_scalar1 <- multipleGroup(dat, 1, group = group,  #fixed means
                             invariance=c('slopes', 'intercepts', 'free_var'))
mod_fullconstrain <- multipleGroup(dat, 1, group = group,
                             invariance=c('slopes', 'intercepts'))
extract.mirt(mod_fullconstrain, 'time') #time of estimation components
#> TOTAL:   Data  Estep  Mstep     SE   Post 
#>  0.241  0.035  0.062  0.123  0.000  0.000 

# optionally use Newton-Raphson for (generally) faster convergence in the
#  M-step's, though occasionally less stable
mod_fullconstrain <- multipleGroup(dat, 1, group = group, optimizer = 'NR',
                             invariance=c('slopes', 'intercepts'))
extract.mirt(mod_fullconstrain, 'time') #time of estimation components
#> TOTAL:   Data  Estep  Mstep     SE   Post 
#>  0.158  0.035  0.061  0.044  0.000  0.001 

summary(mod_scalar2)
#> 
#> ----------
#> GROUP: D1 
#>          F1    h2
#>  [1,] 0.551 0.303
#>  [2,] 0.575 0.331
#>  [3,] 0.519 0.270
#>  [4,] 0.494 0.244
#>  [5,] 0.548 0.300
#>  [6,] 0.257 0.066
#>  [7,] 0.561 0.314
#>  [8,] 0.478 0.229
#>  [9,] 0.489 0.239
#> [10,] 0.381 0.145
#> [11,] 0.455 0.207
#> [12,] 0.666 0.444
#> [13,] 0.558 0.311
#> [14,] 0.527 0.278
#> [15,] 0.458 0.210
#> 
#> SS loadings:  3.891 
#> Proportion Var:  0.259 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1
#> 
#> ----------
#> GROUP: D2 
#>          F1    h2
#>  [1,] 0.643 0.413
#>  [2,] 0.666 0.444
#>  [3,] 0.611 0.374
#>  [4,] 0.585 0.343
#>  [5,] 0.640 0.409
#>  [6,] 0.320 0.103
#>  [7,] 0.653 0.426
#>  [8,] 0.570 0.324
#>  [9,] 0.580 0.337
#> [10,] 0.464 0.215
#> [11,] 0.545 0.297
#> [12,] 0.751 0.563
#> [13,] 0.650 0.422
#> [14,] 0.619 0.383
#> [15,] 0.548 0.300
#> 
#> SS loadings:  5.355 
#> Proportion Var:  0.357 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1
coef(mod_scalar2, simplify=TRUE)
#> $D1
#> $items
#>            a1      d g u
#> Item_1  1.123  0.560 0 1
#> Item_2  1.196 -0.676 0 1
#> Item_3  1.034 -0.214 0 1
#> Item_4  0.967  0.824 0 1
#> Item_5  1.114  0.204 0 1
#> Item_6  0.452  0.710 0 1
#> Item_7  1.152  0.976 0 1
#> Item_8  0.927 -0.372 0 1
#> Item_9  0.954 -1.035 0 1
#> Item_10 0.701 -1.124 0 1
#> Item_11 0.871  1.294 0 1
#> Item_12 1.520 -0.275 0 1
#> Item_13 1.144  0.358 0 1
#> Item_14 1.055  0.447 0 1
#> Item_15 0.877 -0.107 0 1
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
#>            a1      d g u
#> Item_1  1.123  0.560 0 1
#> Item_2  1.196 -0.676 0 1
#> Item_3  1.034 -0.214 0 1
#> Item_4  0.967  0.824 0 1
#> Item_5  1.114  0.204 0 1
#> Item_6  0.452  0.710 0 1
#> Item_7  1.152  0.976 0 1
#> Item_8  0.927 -0.372 0 1
#> Item_9  0.954 -1.035 0 1
#> Item_10 0.701 -1.124 0 1
#> Item_11 0.871  1.294 0 1
#> Item_12 1.520 -0.275 0 1
#> Item_13 1.144  0.358 0 1
#> Item_14 1.055  0.447 0 1
#> Item_15 0.877 -0.107 0 1
#> 
#> $means
#>    F1 
#> 0.099 
#> 
#> $cov
#>       F1
#> F1 1.617
#> 
#> 
residuals(mod_scalar2)
#> $D1
#>         Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> Item_1      NA -0.031 -0.048  0.023 -0.031 -0.021  0.020 -0.023 -0.023  -0.071
#> Item_2   0.974     NA -0.027 -0.023 -0.036  0.025 -0.013  0.025  0.026   0.032
#> Item_3   2.302  0.754     NA -0.032  0.056  0.068 -0.018 -0.034 -0.021  -0.040
#> Item_4   0.515  0.523  1.003     NA -0.035  0.028  0.019 -0.033 -0.051  -0.024
#> Item_5   0.941  1.280  3.096  1.256     NA  0.038  0.054 -0.039  0.033  -0.041
#> Item_6   0.455  0.611  4.572  0.798  1.468     NA  0.024  0.039  0.027   0.042
#> Item_7   0.402  0.160  0.329  0.359  2.918  0.599     NA -0.020 -0.050   0.038
#> Item_8   0.519  0.617  1.179  1.084  1.507  1.513  0.392     NA -0.034   0.026
#> Item_9   0.510  0.657  0.426  2.642  1.078  0.739  2.472  1.146     NA   0.047
#> Item_10  5.055  1.048  1.605  0.599  1.688  1.805  1.473  0.663  2.201      NA
#> Item_11  1.400  3.633  1.501  2.131  2.201  3.050  1.835  2.664  3.696   3.079
#> Item_12  0.888  0.311  0.178  0.405  1.328  0.556  0.857  0.377  1.839   0.419
#> Item_13  1.004  5.109  0.793  1.280  2.971  1.709  1.028  1.707  1.294   3.916
#> Item_14  0.195  0.506  1.579  2.441  1.067  0.421  0.833  0.379  0.854   0.393
#> Item_15  0.613  0.563  0.536  3.352  9.313  1.987  0.537  1.348  0.892   3.955
#>         Item_11 Item_12 Item_13 Item_14 Item_15
#> Item_1   -0.037   0.030  -0.032   0.014  -0.025
#> Item_2   -0.060  -0.018   0.071   0.022   0.024
#> Item_3    0.039  -0.013  -0.028  -0.040  -0.023
#> Item_4    0.046  -0.020  -0.036  -0.049   0.058
#> Item_5   -0.047  -0.036   0.055  -0.033  -0.097
#> Item_6    0.055   0.024   0.041   0.021   0.045
#> Item_7    0.043   0.029   0.032   0.029   0.023
#> Item_8   -0.052   0.019   0.041   0.019   0.037
#> Item_9   -0.061  -0.043  -0.036   0.029   0.030
#> Item_10   0.055   0.020   0.063   0.020  -0.063
#> Item_11      NA   0.039  -0.049  -0.051   0.046
#> Item_12   1.527      NA  -0.029  -0.013  -0.029
#> Item_13   2.398   0.829      NA   0.032   0.035
#> Item_14   2.557   0.163   1.047      NA  -0.020
#> Item_15   2.084   0.825   1.216   0.399      NA
#> 
#> $D2
#>         Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> Item_1      NA  0.037  0.061  0.020  0.038 -0.021 -0.026  0.034 -0.052   0.024
#> Item_2   1.344     NA -0.028 -0.038  0.030  0.036 -0.028  0.027 -0.019   0.025
#> Item_3   3.760  0.757     NA  0.023 -0.039 -0.047  0.041  0.038  0.025  -0.035
#> Item_4   0.400  1.452  0.549     NA -0.045 -0.049  0.041 -0.022  0.048   0.069
#> Item_5   1.473  0.924  1.531  1.986     NA -0.040 -0.043  0.047  0.067  -0.038
#> Item_6   0.438  1.272  2.183  2.380  1.577     NA -0.059 -0.029 -0.024   0.029
#> Item_7   0.679  0.758  1.667  1.656  1.831  3.539     NA -0.021 -0.016  -0.023
#> Item_8   1.173  0.711  1.449  0.483  2.237  0.869  0.440     NA -0.032  -0.037
#> Item_9   2.720  0.363  0.617  2.322  4.467  0.570  0.245  1.015     NA   0.034
#> Item_10  0.555  0.601  1.223  4.704  1.435  0.851  0.528  1.344  1.149      NA
#> Item_11  1.604  1.273  2.298  2.781  1.807  1.642  1.392  5.069  2.280   1.867
#> Item_12  0.520  0.496  0.664  0.257  1.246  1.739  0.244  0.453  0.825   0.520
#> Item_13  1.470  1.437  0.864  1.532  2.346  1.562  3.462  1.027  2.114   1.017
#> Item_14  0.395  0.951  1.097  0.933  0.984  2.727  0.187  2.483  0.572   1.523
#> Item_15  0.765  0.844  2.703  0.829  1.712  0.907  1.868  0.669  0.860   1.328
#>         Item_11 Item_12 Item_13 Item_14 Item_15
#> Item_1    0.040  -0.023   0.038  -0.020  -0.028
#> Item_2   -0.036   0.022  -0.038  -0.031   0.029
#> Item_3    0.048  -0.026   0.029   0.033   0.052
#> Item_4    0.053   0.016  -0.039   0.031   0.029
#> Item_5   -0.043   0.035  -0.048  -0.031   0.041
#> Item_6   -0.041  -0.042  -0.040  -0.052  -0.030
#> Item_7   -0.037   0.016  -0.059  -0.014  -0.043
#> Item_8    0.071  -0.021  -0.032  -0.050   0.026
#> Item_9    0.048   0.029  -0.046   0.024  -0.029
#> Item_10   0.043  -0.023  -0.032   0.039  -0.036
#> Item_11      NA  -0.042   0.051   0.039  -0.060
#> Item_12   1.793      NA   0.028   0.046   0.035
#> Item_13   2.617   0.805      NA  -0.033  -0.042
#> Item_14   1.517   2.122   1.101      NA   0.036
#> Item_15   3.568   1.244   1.735   1.317      NA
#> 
plot(mod_configural)

plot(mod_configural, type = 'info')

plot(mod_configural, type = 'trace')

plot(mod_configural, type = 'trace', which.items = 1:4)

itemplot(mod_configural, 2)

itemplot(mod_configural, 2, type = 'RE')


anova(mod_metric, mod_configural) #equal slopes
#>                     AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> mod_metric     35801.89 35913.39 35896.49 36059.53 -17854.95               
#> mod_configural 35819.23 35964.66 35942.62 36155.29 -17849.62 10.66 14 0.713
anova(mod_scalar2, mod_metric) #equal intercepts, free variance and mean
#>                  AIC    SABIC       HQ      BIC    logLik     X2 df     p
#> mod_scalar2 35786.57 35864.13 35852.37 35965.79 -17861.28                
#> mod_metric  35801.89 35913.39 35896.49 36059.53 -17854.95 12.673 14 0.552
anova(mod_scalar1, mod_scalar2) #fix mean
#>                  AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> mod_scalar1 35787.50 35862.64 35851.25 35961.13 -17862.75               
#> mod_scalar2 35786.57 35864.13 35852.37 35965.79 -17861.28 2.937  1 0.087
anova(mod_fullconstrain, mod_scalar1) #fix variance
#>                        AIC    SABIC       HQ      BIC    logLik     X2 df p
#> mod_fullconstrain 35812.46 35885.18 35874.16 35980.49 -17876.23            
#> mod_scalar1       35787.50 35862.64 35851.25 35961.13 -17862.75 26.959  1 0

# compared all at once (in order of most constrained to least)
anova(mod_fullconstrain, mod_scalar2, mod_configural)
#>                        AIC    SABIC       HQ      BIC    logLik     X2 df     p
#> mod_fullconstrain 35812.46 35885.18 35874.16 35980.49 -17876.23                
#> mod_scalar2       35786.57 35864.13 35852.37 35965.79 -17861.28 29.896  2     0
#> mod_configural    35819.23 35964.66 35942.62 36155.29 -17849.62 23.333 28 0.716


# test whether first 6 slopes should be equal across groups
values <- multipleGroup(dat, 1, group = group, pars = 'values')
values
#>     group    item     class parname parnum  value lbound ubound   est const
#> 1      D1  Item_1      dich      a1      1  0.851   -Inf    Inf  TRUE  none
#> 2      D1  Item_1      dich       d      2  0.572   -Inf    Inf  TRUE  none
#> 3      D1  Item_1      dich       g      3  0.000      0      1 FALSE  none
#> 4      D1  Item_1      dich       u      4  1.000      0      1 FALSE  none
#> 5      D1  Item_2      dich      a1      5  0.851   -Inf    Inf  TRUE  none
#> 6      D1  Item_2      dich       d      6 -0.564   -Inf    Inf  TRUE  none
#> 7      D1  Item_2      dich       g      7  0.000      0      1 FALSE  none
#> 8      D1  Item_2      dich       u      8  1.000      0      1 FALSE  none
#> 9      D1  Item_3      dich      a1      9  0.851   -Inf    Inf  TRUE  none
#> 10     D1  Item_3      dich       d     10 -0.160   -Inf    Inf  TRUE  none
#> 11     D1  Item_3      dich       g     11  0.000      0      1 FALSE  none
#> 12     D1  Item_3      dich       u     12  1.000      0      1 FALSE  none
#> 13     D1  Item_4      dich      a1     13  0.851   -Inf    Inf  TRUE  none
#> 14     D1  Item_4      dich       d     14  0.856   -Inf    Inf  TRUE  none
#> 15     D1  Item_4      dich       g     15  0.000      0      1 FALSE  none
#> 16     D1  Item_4      dich       u     16  1.000      0      1 FALSE  none
#> 17     D1  Item_5      dich      a1     17  0.851   -Inf    Inf  TRUE  none
#> 18     D1  Item_5      dich       d     18  0.240   -Inf    Inf  TRUE  none
#> 19     D1  Item_5      dich       g     19  0.000      0      1 FALSE  none
#> 20     D1  Item_5      dich       u     20  1.000      0      1 FALSE  none
#> 21     D1  Item_6      dich      a1     21  0.851   -Inf    Inf  TRUE  none
#> 22     D1  Item_6      dich       d     22  0.843   -Inf    Inf  TRUE  none
#> 23     D1  Item_6      dich       g     23  0.000      0      1 FALSE  none
#> 24     D1  Item_6      dich       u     24  1.000      0      1 FALSE  none
#> 25     D1  Item_7      dich      a1     25  0.851   -Inf    Inf  TRUE  none
#> 26     D1  Item_7      dich       d     26  0.950   -Inf    Inf  TRUE  none
#> 27     D1  Item_7      dich       g     27  0.000      0      1 FALSE  none
#> 28     D1  Item_7      dich       u     28  1.000      0      1 FALSE  none
#> 29     D1  Item_8      dich      a1     29  0.851   -Inf    Inf  TRUE  none
#> 30     D1  Item_8      dich       d     30 -0.329   -Inf    Inf  TRUE  none
#> 31     D1  Item_8      dich       g     31  0.000      0      1 FALSE  none
#> 32     D1  Item_8      dich       u     32  1.000      0      1 FALSE  none
#> 33     D1  Item_9      dich      a1     33  0.851   -Inf    Inf  TRUE  none
#> 34     D1  Item_9      dich       d     34 -0.977   -Inf    Inf  TRUE  none
#> 35     D1  Item_9      dich       g     35  0.000      0      1 FALSE  none
#> 36     D1  Item_9      dich       u     36  1.000      0      1 FALSE  none
#> 37     D1 Item_10      dich      a1     37  0.851   -Inf    Inf  TRUE  none
#> 38     D1 Item_10      dich       d     38 -1.166   -Inf    Inf  TRUE  none
#> 39     D1 Item_10      dich       g     39  0.000      0      1 FALSE  none
#> 40     D1 Item_10      dich       u     40  1.000      0      1 FALSE  none
#> 41     D1 Item_11      dich      a1     41  0.851   -Inf    Inf  TRUE  none
#> 42     D1 Item_11      dich       d     42  1.350   -Inf    Inf  TRUE  none
#> 43     D1 Item_11      dich       g     43  0.000      0      1 FALSE  none
#> 44     D1 Item_11      dich       u     44  1.000      0      1 FALSE  none
#> 45     D1 Item_12      dich      a1     45  0.851   -Inf    Inf  TRUE  none
#> 46     D1 Item_12      dich       d     46 -0.168   -Inf    Inf  TRUE  none
#> 47     D1 Item_12      dich       g     47  0.000      0      1 FALSE  none
#> 48     D1 Item_12      dich       u     48  1.000      0      1 FALSE  none
#> 49     D1 Item_13      dich      a1     49  0.851   -Inf    Inf  TRUE  none
#> 50     D1 Item_13      dich       d     50  0.382   -Inf    Inf  TRUE  none
#> 51     D1 Item_13      dich       g     51  0.000      0      1 FALSE  none
#> 52     D1 Item_13      dich       u     52  1.000      0      1 FALSE  none
#> 53     D1 Item_14      dich      a1     53  0.851   -Inf    Inf  TRUE  none
#> 54     D1 Item_14      dich       d     54  0.475   -Inf    Inf  TRUE  none
#> 55     D1 Item_14      dich       g     55  0.000      0      1 FALSE  none
#> 56     D1 Item_14      dich       u     56  1.000      0      1 FALSE  none
#> 57     D1 Item_15      dich      a1     57  0.851   -Inf    Inf  TRUE  none
#> 58     D1 Item_15      dich       d     58 -0.067   -Inf    Inf  TRUE  none
#> 59     D1 Item_15      dich       g     59  0.000      0      1 FALSE  none
#> 60     D1 Item_15      dich       u     60  1.000      0      1 FALSE  none
#> 61     D1   GROUP GroupPars  MEAN_1     61  0.000   -Inf    Inf FALSE  none
#> 62     D1   GROUP GroupPars  COV_11     62  1.000      0    Inf FALSE  none
#> 63     D2  Item_1      dich      a1     63  0.851   -Inf    Inf  TRUE  none
#> 64     D2  Item_1      dich       d     64  0.572   -Inf    Inf  TRUE  none
#> 65     D2  Item_1      dich       g     65  0.000      0      1 FALSE  none
#> 66     D2  Item_1      dich       u     66  1.000      0      1 FALSE  none
#> 67     D2  Item_2      dich      a1     67  0.851   -Inf    Inf  TRUE  none
#> 68     D2  Item_2      dich       d     68 -0.564   -Inf    Inf  TRUE  none
#> 69     D2  Item_2      dich       g     69  0.000      0      1 FALSE  none
#> 70     D2  Item_2      dich       u     70  1.000      0      1 FALSE  none
#> 71     D2  Item_3      dich      a1     71  0.851   -Inf    Inf  TRUE  none
#> 72     D2  Item_3      dich       d     72 -0.160   -Inf    Inf  TRUE  none
#> 73     D2  Item_3      dich       g     73  0.000      0      1 FALSE  none
#> 74     D2  Item_3      dich       u     74  1.000      0      1 FALSE  none
#> 75     D2  Item_4      dich      a1     75  0.851   -Inf    Inf  TRUE  none
#> 76     D2  Item_4      dich       d     76  0.856   -Inf    Inf  TRUE  none
#> 77     D2  Item_4      dich       g     77  0.000      0      1 FALSE  none
#> 78     D2  Item_4      dich       u     78  1.000      0      1 FALSE  none
#> 79     D2  Item_5      dich      a1     79  0.851   -Inf    Inf  TRUE  none
#> 80     D2  Item_5      dich       d     80  0.240   -Inf    Inf  TRUE  none
#> 81     D2  Item_5      dich       g     81  0.000      0      1 FALSE  none
#> 82     D2  Item_5      dich       u     82  1.000      0      1 FALSE  none
#> 83     D2  Item_6      dich      a1     83  0.851   -Inf    Inf  TRUE  none
#> 84     D2  Item_6      dich       d     84  0.843   -Inf    Inf  TRUE  none
#> 85     D2  Item_6      dich       g     85  0.000      0      1 FALSE  none
#> 86     D2  Item_6      dich       u     86  1.000      0      1 FALSE  none
#> 87     D2  Item_7      dich      a1     87  0.851   -Inf    Inf  TRUE  none
#> 88     D2  Item_7      dich       d     88  0.950   -Inf    Inf  TRUE  none
#> 89     D2  Item_7      dich       g     89  0.000      0      1 FALSE  none
#> 90     D2  Item_7      dich       u     90  1.000      0      1 FALSE  none
#> 91     D2  Item_8      dich      a1     91  0.851   -Inf    Inf  TRUE  none
#> 92     D2  Item_8      dich       d     92 -0.329   -Inf    Inf  TRUE  none
#> 93     D2  Item_8      dich       g     93  0.000      0      1 FALSE  none
#> 94     D2  Item_8      dich       u     94  1.000      0      1 FALSE  none
#> 95     D2  Item_9      dich      a1     95  0.851   -Inf    Inf  TRUE  none
#> 96     D2  Item_9      dich       d     96 -0.977   -Inf    Inf  TRUE  none
#> 97     D2  Item_9      dich       g     97  0.000      0      1 FALSE  none
#> 98     D2  Item_9      dich       u     98  1.000      0      1 FALSE  none
#> 99     D2 Item_10      dich      a1     99  0.851   -Inf    Inf  TRUE  none
#> 100    D2 Item_10      dich       d    100 -1.166   -Inf    Inf  TRUE  none
#> 101    D2 Item_10      dich       g    101  0.000      0      1 FALSE  none
#> 102    D2 Item_10      dich       u    102  1.000      0      1 FALSE  none
#> 103    D2 Item_11      dich      a1    103  0.851   -Inf    Inf  TRUE  none
#> 104    D2 Item_11      dich       d    104  1.350   -Inf    Inf  TRUE  none
#> 105    D2 Item_11      dich       g    105  0.000      0      1 FALSE  none
#> 106    D2 Item_11      dich       u    106  1.000      0      1 FALSE  none
#> 107    D2 Item_12      dich      a1    107  0.851   -Inf    Inf  TRUE  none
#> 108    D2 Item_12      dich       d    108 -0.168   -Inf    Inf  TRUE  none
#> 109    D2 Item_12      dich       g    109  0.000      0      1 FALSE  none
#> 110    D2 Item_12      dich       u    110  1.000      0      1 FALSE  none
#> 111    D2 Item_13      dich      a1    111  0.851   -Inf    Inf  TRUE  none
#> 112    D2 Item_13      dich       d    112  0.382   -Inf    Inf  TRUE  none
#> 113    D2 Item_13      dich       g    113  0.000      0      1 FALSE  none
#> 114    D2 Item_13      dich       u    114  1.000      0      1 FALSE  none
#> 115    D2 Item_14      dich      a1    115  0.851   -Inf    Inf  TRUE  none
#> 116    D2 Item_14      dich       d    116  0.475   -Inf    Inf  TRUE  none
#> 117    D2 Item_14      dich       g    117  0.000      0      1 FALSE  none
#> 118    D2 Item_14      dich       u    118  1.000      0      1 FALSE  none
#> 119    D2 Item_15      dich      a1    119  0.851   -Inf    Inf  TRUE  none
#> 120    D2 Item_15      dich       d    120 -0.067   -Inf    Inf  TRUE  none
#> 121    D2 Item_15      dich       g    121  0.000      0      1 FALSE  none
#> 122    D2 Item_15      dich       u    122  1.000      0      1 FALSE  none
#> 123    D2   GROUP GroupPars  MEAN_1    123  0.000   -Inf    Inf FALSE  none
#> 124    D2   GROUP GroupPars  COV_11    124  1.000      0    Inf FALSE  none
#>     nconst prior.type prior_1 prior_2
#> 1     none       none     NaN     NaN
#> 2     none       none     NaN     NaN
#> 3     none       none     NaN     NaN
#> 4     none       none     NaN     NaN
#> 5     none       none     NaN     NaN
#> 6     none       none     NaN     NaN
#> 7     none       none     NaN     NaN
#> 8     none       none     NaN     NaN
#> 9     none       none     NaN     NaN
#> 10    none       none     NaN     NaN
#> 11    none       none     NaN     NaN
#> 12    none       none     NaN     NaN
#> 13    none       none     NaN     NaN
#> 14    none       none     NaN     NaN
#> 15    none       none     NaN     NaN
#> 16    none       none     NaN     NaN
#> 17    none       none     NaN     NaN
#> 18    none       none     NaN     NaN
#> 19    none       none     NaN     NaN
#> 20    none       none     NaN     NaN
#> 21    none       none     NaN     NaN
#> 22    none       none     NaN     NaN
#> 23    none       none     NaN     NaN
#> 24    none       none     NaN     NaN
#> 25    none       none     NaN     NaN
#> 26    none       none     NaN     NaN
#> 27    none       none     NaN     NaN
#> 28    none       none     NaN     NaN
#> 29    none       none     NaN     NaN
#> 30    none       none     NaN     NaN
#> 31    none       none     NaN     NaN
#> 32    none       none     NaN     NaN
#> 33    none       none     NaN     NaN
#> 34    none       none     NaN     NaN
#> 35    none       none     NaN     NaN
#> 36    none       none     NaN     NaN
#> 37    none       none     NaN     NaN
#> 38    none       none     NaN     NaN
#> 39    none       none     NaN     NaN
#> 40    none       none     NaN     NaN
#> 41    none       none     NaN     NaN
#> 42    none       none     NaN     NaN
#> 43    none       none     NaN     NaN
#> 44    none       none     NaN     NaN
#> 45    none       none     NaN     NaN
#> 46    none       none     NaN     NaN
#> 47    none       none     NaN     NaN
#> 48    none       none     NaN     NaN
#> 49    none       none     NaN     NaN
#> 50    none       none     NaN     NaN
#> 51    none       none     NaN     NaN
#> 52    none       none     NaN     NaN
#> 53    none       none     NaN     NaN
#> 54    none       none     NaN     NaN
#> 55    none       none     NaN     NaN
#> 56    none       none     NaN     NaN
#> 57    none       none     NaN     NaN
#> 58    none       none     NaN     NaN
#> 59    none       none     NaN     NaN
#> 60    none       none     NaN     NaN
#> 61    none       none     NaN     NaN
#> 62    none       none     NaN     NaN
#> 63    none       none     NaN     NaN
#> 64    none       none     NaN     NaN
#> 65    none       none     NaN     NaN
#> 66    none       none     NaN     NaN
#> 67    none       none     NaN     NaN
#> 68    none       none     NaN     NaN
#> 69    none       none     NaN     NaN
#> 70    none       none     NaN     NaN
#> 71    none       none     NaN     NaN
#> 72    none       none     NaN     NaN
#> 73    none       none     NaN     NaN
#> 74    none       none     NaN     NaN
#> 75    none       none     NaN     NaN
#> 76    none       none     NaN     NaN
#> 77    none       none     NaN     NaN
#> 78    none       none     NaN     NaN
#> 79    none       none     NaN     NaN
#> 80    none       none     NaN     NaN
#> 81    none       none     NaN     NaN
#> 82    none       none     NaN     NaN
#> 83    none       none     NaN     NaN
#> 84    none       none     NaN     NaN
#> 85    none       none     NaN     NaN
#> 86    none       none     NaN     NaN
#> 87    none       none     NaN     NaN
#> 88    none       none     NaN     NaN
#> 89    none       none     NaN     NaN
#> 90    none       none     NaN     NaN
#> 91    none       none     NaN     NaN
#> 92    none       none     NaN     NaN
#> 93    none       none     NaN     NaN
#> 94    none       none     NaN     NaN
#> 95    none       none     NaN     NaN
#> 96    none       none     NaN     NaN
#> 97    none       none     NaN     NaN
#> 98    none       none     NaN     NaN
#> 99    none       none     NaN     NaN
#> 100   none       none     NaN     NaN
#> 101   none       none     NaN     NaN
#> 102   none       none     NaN     NaN
#> 103   none       none     NaN     NaN
#> 104   none       none     NaN     NaN
#> 105   none       none     NaN     NaN
#> 106   none       none     NaN     NaN
#> 107   none       none     NaN     NaN
#> 108   none       none     NaN     NaN
#> 109   none       none     NaN     NaN
#> 110   none       none     NaN     NaN
#> 111   none       none     NaN     NaN
#> 112   none       none     NaN     NaN
#> 113   none       none     NaN     NaN
#> 114   none       none     NaN     NaN
#> 115   none       none     NaN     NaN
#> 116   none       none     NaN     NaN
#> 117   none       none     NaN     NaN
#> 118   none       none     NaN     NaN
#> 119   none       none     NaN     NaN
#> 120   none       none     NaN     NaN
#> 121   none       none     NaN     NaN
#> 122   none       none     NaN     NaN
#> 123   none       none     NaN     NaN
#> 124   none       none     NaN     NaN
constrain <- list(c(1, 63), c(5,67), c(9,71), c(13,75), c(17,79), c(21,83))
equalslopes <- multipleGroup(dat, 1, group = group, constrain = constrain)
anova(equalslopes, mod_configural)
#>                     AIC    SABIC       HQ      BIC    logLik     X2 df     p
#> equalslopes    35830.71 35961.59 35941.76 36133.15 -17861.35                
#> mod_configural 35819.23 35964.66 35942.62 36155.29 -17849.62 23.474  6 0.001

# same as above, but using mirt.model syntax
newmodel <- '
    F = 1-15
    CONSTRAINB = (1-6, a1)'
equalslopes <- multipleGroup(dat, newmodel, group = group)
coef(equalslopes, simplify=TRUE)
#> $D1
#> $items
#>            a1      d g u
#> Item_1  1.263  0.548 0 1
#> Item_2  1.357 -0.719 0 1
#> Item_3  1.170 -0.199 0 1
#> Item_4  1.094  0.882 0 1
#> Item_5  1.268  0.132 0 1
#> Item_6  0.522  0.674 0 1
#> Item_7  1.313  0.999 0 1
#> Item_8  0.947 -0.328 0 1
#> Item_9  0.919 -1.057 0 1
#> Item_10 0.734 -1.078 0 1
#> Item_11 0.856  1.186 0 1
#> Item_12 1.521 -0.250 0 1
#> Item_13 1.327  0.444 0 1
#> Item_14 1.060  0.451 0 1
#> Item_15 0.890 -0.061 0 1
#> 
#> $means
#> F 
#> 0 
#> 
#> $cov
#>   F
#> F 1
#> 
#> 
#> $D2
#> $items
#>            a1      d g u
#> Item_1  1.263  0.675 0 1
#> Item_2  1.357 -0.520 0 1
#> Item_3  1.170 -0.133 0 1
#> Item_4  1.094  0.856 0 1
#> Item_5  1.268  0.384 0 1
#> Item_6  0.522  0.794 0 1
#> Item_7  1.316  1.066 0 1
#> Item_8  1.153 -0.329 0 1
#> Item_9  1.221 -0.912 0 1
#> Item_10 0.867 -1.106 0 1
#> Item_11 1.129  1.511 0 1
#> Item_12 1.924 -0.153 0 1
#> Item_13 1.297  0.382 0 1
#> Item_14 1.327  0.547 0 1
#> Item_15 1.097 -0.069 0 1
#> 
#> $means
#> F 
#> 0 
#> 
#> $cov
#>   F
#> F 1
#> 
#> 

############
# vertical scaling (i.e., equating when groups answer items others do not)
dat2 <- dat
dat2[group == 'D1', 1:2] <- dat2[group != 'D1', 14:15] <- NA
head(dat2)
#>      Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> [1,]     NA     NA      1      1      1      0      1      1      0       0
#> [2,]     NA     NA      1      1      1      1      1      0      1       0
#> [3,]     NA     NA      0      1      1      1      1      1      0       0
#> [4,]     NA     NA      1      1      1      1      1      1      0       0
#> [5,]     NA     NA      1      0      1      1      1      1      1       0
#> [6,]     NA     NA      1      1      1      1      1      0      0       0
#>      Item_11 Item_12 Item_13 Item_14 Item_15
#> [1,]       1       1       0       1       1
#> [2,]       0       1       1       1       1
#> [3,]       1       0       1       1       1
#> [4,]       1       1       1       1       1
#> [5,]       1       1       1       1       1
#> [6,]       1       1       1       1       0
tail(dat2)
#>         Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> [1995,]      0      0      0      1      0      1      0      0      0       1
#> [1996,]      1      1      1      1      0      1      1      1      0       1
#> [1997,]      1      0      0      0      0      0      1      0      0       0
#> [1998,]      1      1      0      1      1      0      1      0      0       0
#> [1999,]      1      0      0      0      0      1      0      0      0       1
#> [2000,]      1      1      1      1      1      1      0      1      1       0
#>         Item_11 Item_12 Item_13 Item_14 Item_15
#> [1995,]       1       0       0      NA      NA
#> [1996,]       1       1       1      NA      NA
#> [1997,]       0       0       1      NA      NA
#> [1998,]       1       1       1      NA      NA
#> [1999,]       0       0       1      NA      NA
#> [2000,]       1       1       1      NA      NA

# items with missing responses need to be constrained across groups for identification
nms <- colnames(dat2)
mod <- multipleGroup(dat2, 1, group, invariance = nms[c(1:2, 14:15)])

# this will throw an error without proper constraints (SEs cannot be computed either)
# mod <- multipleGroup(dat2, 1, group)

# model still does not have anchors, therefore need to add a few (here use items 3-5)
mod_anchor <- multipleGroup(dat2, 1, group,
                            invariance = c(nms[c(1:5, 14:15)], 'free_means', 'free_var'))
coef(mod_anchor, simplify=TRUE)
#> $D1
#> $items
#>            a1      d g u
#> Item_1  1.118  0.579 0 1
#> Item_2  1.104 -0.677 0 1
#> Item_3  0.990 -0.225 0 1
#> Item_4  0.918  0.810 0 1
#> Item_5  1.081  0.192 0 1
#> Item_6  0.581  0.685 0 1
#> Item_7  1.296  1.010 0 1
#> Item_8  0.908 -0.328 0 1
#> Item_9  0.854 -1.048 0 1
#> Item_10 0.749 -1.090 0 1
#> Item_11 0.867  1.200 0 1
#> Item_12 1.434 -0.247 0 1
#> Item_13 1.246  0.441 0 1
#> Item_14 1.002  0.449 0 1
#> Item_15 0.855 -0.061 0 1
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
#>            a1      d g u
#> Item_1  1.118  0.579 0 1
#> Item_2  1.104 -0.677 0 1
#> Item_3  0.990 -0.225 0 1
#> Item_4  0.918  0.810 0 1
#> Item_5  1.081  0.192 0 1
#> Item_6  0.361  0.738 0 1
#> Item_7  1.017  0.941 0 1
#> Item_8  0.899 -0.448 0 1
#> Item_9  0.920 -1.028 0 1
#> Item_10 0.652 -1.188 0 1
#> Item_11 0.881  1.410 0 1
#> Item_12 1.381 -0.324 0 1
#> Item_13 0.997  0.255 0 1
#> Item_14 1.002  0.449 0 1
#> Item_15 0.855 -0.061 0 1
#> 
#> $means
#>    F1 
#> 0.132 
#> 
#> $cov
#>       F1
#> F1 1.859
#> 
#> 

# check if identified by computing information matrix
mod_anchor <- multipleGroup(dat2, 1, group, pars = m2v(mod_anchor), TOL=NaN, SE=TRUE,
                            invariance = c(nms[c(1:5, 14:15)], 'free_means', 'free_var'))
mod_anchor
#> 
#> Call:
#> multipleGroup(data = dat2, model = 1, group = group, invariance = c(nms[c(1:5, 
#>     14:15)], "free_means", "free_var"), pars = m2v(mod_anchor), 
#>     TOL = NaN, SE = TRUE)
#> 
#> Full-information item factor analysis with 1 factor(s).
#> Converged within NaN tolerance after 1 EM iterations.
#> mirt version: 1.49.4 
#> M-step optimizer: nlminb 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 61
#> Latent density type: Gaussian 
#> 
#> Information matrix estimated with method: Oakes
#> Second-order test: model is a possible local maximum
#> Condition number of information matrix =  80.49624
#> 
#> Log-likelihood = -15509.23
#> Estimated parameters: 48 
#> AIC = 31114.45
#> BIC = 31383.3; SABIC = 31230.8
#> 
coef(mod_anchor)
#> $D1
#> $Item_1
#>            a1     d  g  u
#> par     1.118 0.579  0  1
#> CI_2.5  0.855 0.363 NA NA
#> CI_97.5 1.382 0.794 NA NA
#> 
#> $Item_2
#>            a1      d  g  u
#> par     1.104 -0.677  0  1
#> CI_2.5  0.843 -0.897 NA NA
#> CI_97.5 1.364 -0.457 NA NA
#> 
#> $Item_3
#>            a1      d  g  u
#> par     0.990 -0.225  0  1
#> CI_2.5  0.822 -0.355 NA NA
#> CI_97.5 1.158 -0.096 NA NA
#> 
#> $Item_4
#>            a1     d  g  u
#> par     0.918 0.810  0  1
#> CI_2.5  0.758 0.677 NA NA
#> CI_97.5 1.078 0.943 NA NA
#> 
#> $Item_5
#>            a1     d  g  u
#> par     1.081 0.192  0  1
#> CI_2.5  0.900 0.057 NA NA
#> CI_97.5 1.261 0.327 NA NA
#> 
#> $Item_6
#>            a1     d  g  u
#> par     0.581 0.685  0  1
#> CI_2.5  0.403 0.543 NA NA
#> CI_97.5 0.758 0.827 NA NA
#> 
#> $Item_7
#>            a1     d  g  u
#> par     1.296 1.010  0  1
#> CI_2.5  1.030 0.820 NA NA
#> CI_97.5 1.562 1.201 NA NA
#> 
#> $Item_8
#>            a1      d  g  u
#> par     0.908 -0.328  0  1
#> CI_2.5  0.703 -0.476 NA NA
#> CI_97.5 1.113 -0.179 NA NA
#> 
#> $Item_9
#>            a1      d  g  u
#> par     0.854 -1.048  0  1
#> CI_2.5  0.641 -1.216 NA NA
#> CI_97.5 1.068 -0.881 NA NA
#> 
#> $Item_10
#>            a1      d  g  u
#> par     0.749 -1.090  0  1
#> CI_2.5  0.544 -1.254 NA NA
#> CI_97.5 0.953 -0.926 NA NA
#> 
#> $Item_11
#>            a1     d  g  u
#> par     0.867 1.200  0  1
#> CI_2.5  0.652 1.026 NA NA
#> CI_97.5 1.083 1.375 NA NA
#> 
#> $Item_12
#>            a1      d  g  u
#> par     1.434 -0.247  0  1
#> CI_2.5  1.153 -0.421 NA NA
#> CI_97.5 1.716 -0.074 NA NA
#> 
#> $Item_13
#>            a1     d  g  u
#> par     1.246 0.441  0  1
#> CI_2.5  0.996 0.274 NA NA
#> CI_97.5 1.496 0.607 NA NA
#> 
#> $Item_14
#>            a1     d  g  u
#> par     1.002 0.449  0  1
#> CI_2.5  0.786 0.295 NA NA
#> CI_97.5 1.217 0.604 NA NA
#> 
#> $Item_15
#>            a1      d  g  u
#> par     0.855 -0.061  0  1
#> CI_2.5  0.657 -0.205 NA NA
#> CI_97.5 1.052  0.083 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0      1
#> CI_2.5      NA     NA
#> CI_97.5     NA     NA
#> 
#> 
#> $D2
#> $Item_1
#>            a1     d  g  u
#> par     1.118 0.579  0  1
#> CI_2.5  0.855 0.363 NA NA
#> CI_97.5 1.382 0.794 NA NA
#> 
#> $Item_2
#>            a1      d  g  u
#> par     1.104 -0.677  0  1
#> CI_2.5  0.843 -0.897 NA NA
#> CI_97.5 1.364 -0.457 NA NA
#> 
#> $Item_3
#>            a1      d  g  u
#> par     0.990 -0.225  0  1
#> CI_2.5  0.822 -0.355 NA NA
#> CI_97.5 1.158 -0.096 NA NA
#> 
#> $Item_4
#>            a1     d  g  u
#> par     0.918 0.810  0  1
#> CI_2.5  0.758 0.677 NA NA
#> CI_97.5 1.078 0.943 NA NA
#> 
#> $Item_5
#>            a1     d  g  u
#> par     1.081 0.192  0  1
#> CI_2.5  0.900 0.057 NA NA
#> CI_97.5 1.261 0.327 NA NA
#> 
#> $Item_6
#>            a1     d  g  u
#> par     0.361 0.738  0  1
#> CI_2.5  0.227 0.594 NA NA
#> CI_97.5 0.494 0.883 NA NA
#> 
#> $Item_7
#>            a1     d  g  u
#> par     1.017 0.941  0  1
#> CI_2.5  0.771 0.727 NA NA
#> CI_97.5 1.262 1.155 NA NA
#> 
#> $Item_8
#>            a1      d  g  u
#> par     0.899 -0.448  0  1
#> CI_2.5  0.684 -0.638 NA NA
#> CI_97.5 1.115 -0.257 NA NA
#> 
#> $Item_9
#>            a1      d  g  u
#> par     0.920 -1.028  0  1
#> CI_2.5  0.697 -1.239 NA NA
#> CI_97.5 1.143 -0.817 NA NA
#> 
#> $Item_10
#>            a1      d  g  u
#> par     0.652 -1.188  0  1
#> CI_2.5  0.473 -1.377 NA NA
#> CI_97.5 0.830 -0.999 NA NA
#> 
#> $Item_11
#>            a1    d  g  u
#> par     0.881 1.41  0  1
#> CI_2.5  0.653 1.19 NA NA
#> CI_97.5 1.109 1.63 NA NA
#> 
#> $Item_12
#>            a1      d  g  u
#> par     1.381 -0.324  0  1
#> CI_2.5  1.058 -0.569 NA NA
#> CI_97.5 1.705 -0.079 NA NA
#> 
#> $Item_13
#>            a1     d  g  u
#> par     0.997 0.255  0  1
#> CI_2.5  0.761 0.058 NA NA
#> CI_97.5 1.233 0.452 NA NA
#> 
#> $Item_14
#>            a1     d  g  u
#> par     1.002 0.449  0  1
#> CI_2.5  0.786 0.295 NA NA
#> CI_97.5 1.217 0.604 NA NA
#> 
#> $Item_15
#>            a1      d  g  u
#> par     0.855 -0.061  0  1
#> CI_2.5  0.657 -0.205 NA NA
#> CI_97.5 1.052  0.083 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par      0.132  1.859
#> CI_2.5  -0.029  1.243
#> CI_97.5  0.292  2.474
#> 
#> 
coef(mod_anchor, printSE=TRUE)
#> $D1
#> $Item_1
#>        a1     d logit(g) logit(u)
#> par 1.118 0.579     -999      999
#> SE  0.134 0.110       NA       NA
#> 
#> $Item_2
#>        a1      d logit(g) logit(u)
#> par 1.104 -0.677     -999      999
#> SE  0.133  0.112       NA       NA
#> 
#> $Item_3
#>        a1      d logit(g) logit(u)
#> par 0.990 -0.225     -999      999
#> SE  0.086  0.066       NA       NA
#> 
#> $Item_4
#>        a1     d logit(g) logit(u)
#> par 0.918 0.810     -999      999
#> SE  0.082 0.068       NA       NA
#> 
#> $Item_5
#>        a1     d logit(g) logit(u)
#> par 1.081 0.192     -999      999
#> SE  0.092 0.069       NA       NA
#> 
#> $Item_6
#>        a1     d logit(g) logit(u)
#> par 0.581 0.685     -999      999
#> SE  0.091 0.073       NA       NA
#> 
#> $Item_7
#>        a1     d logit(g) logit(u)
#> par 1.296 1.010     -999      999
#> SE  0.136 0.097       NA       NA
#> 
#> $Item_8
#>        a1      d logit(g) logit(u)
#> par 0.908 -0.328     -999      999
#> SE  0.105  0.076       NA       NA
#> 
#> $Item_9
#>        a1      d logit(g) logit(u)
#> par 0.854 -1.048     -999      999
#> SE  0.109  0.085       NA       NA
#> 
#> $Item_10
#>        a1      d logit(g) logit(u)
#> par 0.749 -1.090     -999      999
#> SE  0.104  0.084       NA       NA
#> 
#> $Item_11
#>        a1     d logit(g) logit(u)
#> par 0.867 1.200     -999      999
#> SE  0.110 0.089       NA       NA
#> 
#> $Item_12
#>        a1      d logit(g) logit(u)
#> par 1.434 -0.247     -999      999
#> SE  0.144  0.089       NA       NA
#> 
#> $Item_13
#>        a1     d logit(g) logit(u)
#> par 1.246 0.441     -999      999
#> SE  0.128 0.085       NA       NA
#> 
#> $Item_14
#>        a1     d logit(g) logit(u)
#> par 1.002 0.449     -999      999
#> SE  0.110 0.079       NA       NA
#> 
#> $Item_15
#>        a1      d logit(g) logit(u)
#> par 0.855 -0.061     -999      999
#> SE  0.101  0.073       NA       NA
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> SE      NA     NA
#> 
#> 
#> $D2
#> $Item_1
#>        a1     d logit(g) logit(u)
#> par 1.118 0.579     -999      999
#> SE  0.134 0.110       NA       NA
#> 
#> $Item_2
#>        a1      d logit(g) logit(u)
#> par 1.104 -0.677     -999      999
#> SE  0.133  0.112       NA       NA
#> 
#> $Item_3
#>        a1      d logit(g) logit(u)
#> par 0.990 -0.225     -999      999
#> SE  0.086  0.066       NA       NA
#> 
#> $Item_4
#>        a1     d logit(g) logit(u)
#> par 0.918 0.810     -999      999
#> SE  0.082 0.068       NA       NA
#> 
#> $Item_5
#>        a1     d logit(g) logit(u)
#> par 1.081 0.192     -999      999
#> SE  0.092 0.069       NA       NA
#> 
#> $Item_6
#>        a1     d logit(g) logit(u)
#> par 0.361 0.738     -999      999
#> SE  0.068 0.074       NA       NA
#> 
#> $Item_7
#>        a1     d logit(g) logit(u)
#> par 1.017 0.941     -999      999
#> SE  0.125 0.109       NA       NA
#> 
#> $Item_8
#>        a1      d logit(g) logit(u)
#> par 0.899 -0.448     -999      999
#> SE  0.110  0.097       NA       NA
#> 
#> $Item_9
#>        a1      d logit(g) logit(u)
#> par 0.920 -1.028     -999      999
#> SE  0.114  0.108       NA       NA
#> 
#> $Item_10
#>        a1      d logit(g) logit(u)
#> par 0.652 -1.188     -999      999
#> SE  0.091  0.097       NA       NA
#> 
#> $Item_11
#>        a1     d logit(g) logit(u)
#> par 0.881 1.410     -999      999
#> SE  0.116 0.112       NA       NA
#> 
#> $Item_12
#>        a1      d logit(g) logit(u)
#> par 1.381 -0.324     -999      999
#> SE  0.165  0.125       NA       NA
#> 
#> $Item_13
#>        a1     d logit(g) logit(u)
#> par 0.997 0.255     -999      999
#> SE  0.121 0.100       NA       NA
#> 
#> $Item_14
#>        a1     d logit(g) logit(u)
#> par 1.002 0.449     -999      999
#> SE  0.110 0.079       NA       NA
#> 
#> $Item_15
#>        a1      d logit(g) logit(u)
#> par 0.855 -0.061     -999      999
#> SE  0.101  0.073       NA       NA
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par  0.132  1.859
#> SE   0.082  0.314
#> 
#> 


#############
# DIF test for each item (using all other items as anchors)
itemnames <- colnames(dat)
refmodel <- multipleGroup(dat, 1, group = group, SE=TRUE,
                          invariance=c('free_means', 'free_var', itemnames))

# loop over items (in practice, run in parallel to increase speed). May be better to use ?DIF
estmodels <- vector('list', ncol(dat))
for(i in 1:ncol(dat))
    estmodels[[i]] <- multipleGroup(dat, 1, group = group, verbose = FALSE,
                             invariance=c('free_means', 'free_var', itemnames[-i]))
anova(refmodel, estmodels[[1]])
#>                     AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel       35786.57 35864.13 35852.37 35965.79 -17861.28               
#> estmodels[[1]] 35789.82 35872.23 35859.74 35980.25 -17860.91 0.748  2 0.688
(anovas <- lapply(estmodels, function(x, refmodel) anova(refmodel, x),
   refmodel=refmodel))
#> [[1]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35789.82 35872.23 35859.74 35980.25 -17860.91 0.748  2 0.688
#> 
#> [[2]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35790.36 35872.77 35860.29 35980.79 -17861.18 0.202  2 0.904
#> 
#> [[3]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.96 35871.37 35858.89 35979.39 -17860.48 1.602  2 0.449
#> 
#> [[4]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df    p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28              
#> x        35789.26 35871.67 35859.18 35979.69 -17860.63 1.306  2 0.52
#> 
#> [[5]]
#>               AIC    SABIC       HQ      BIC    logLik  X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28             
#> x        35787.86 35870.28 35857.79 35978.30 -17859.93 2.7  2 0.259
#> 
#> [[6]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35786.72 35869.13 35856.64 35977.15 -17859.36 3.844  2 0.146
#> 
#> [[7]]
#>               AIC    SABIC       HQ      BIC    logLik   X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28              
#> x        35788.65 35871.06 35858.57 35979.08 -17860.32 1.92  2 0.383
#> 
#> [[8]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df    p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28              
#> x        35789.73 35872.14 35859.66 35980.16 -17860.87 0.831  2 0.66
#> 
#> [[9]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35789.31 35871.72 35859.24 35979.74 -17860.66 1.253  2 0.535
#> 
#> [[10]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35789.67 35872.08 35859.60 35980.11 -17860.84 0.891  2 0.641
#> 
#> [[11]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35786.97 35869.38 35856.90 35977.40 -17859.49 3.592  2 0.166
#> 
#> [[12]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35790.26 35872.67 35860.18 35980.69 -17861.13 0.307  2 0.858
#> 
#> [[13]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35786.09 35868.50 35856.01 35976.52 -17859.04 4.476  2 0.107
#> 
#> [[14]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35790.45 35872.86 35860.37 35980.88 -17861.22 0.118  2 0.943
#> 
#> [[15]]
#>               AIC    SABIC       HQ      BIC    logLik   X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28              
#> x        35789.60 35872.01 35859.52 35980.03 -17860.80 0.97  2 0.616
#> 

# family-wise error control
p <- do.call(rbind, lapply(anovas, function(x) x[2, 'p']))
p.adjust(p, method = 'BH')
#>  [1] 0.8597867 0.9425330 0.8597867 0.8597867 0.8597867 0.8299930 0.8597867
#>  [8] 0.8597867 0.8597867 0.8597867 0.8299930 0.9425330 0.8299930 0.9425330
#> [15] 0.8597867

# same as above, except only test if slopes vary (1 df)
# constrain all intercepts
estmodels <- vector('list', ncol(dat))
for(i in 1:ncol(dat))
    estmodels[[i]] <- multipleGroup(dat, 1, group = group, verbose = FALSE,
                             invariance=c('free_means', 'free_var', 'intercepts',
                             itemnames[-i]))

(anovas <- lapply(estmodels, function(x, refmodel) anova(refmodel, x),
   refmodel=refmodel))
#> [[1]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.33 35868.32 35856.20 35973.16 -17861.17 0.234  1 0.629
#> 
#> [[2]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.56 35868.55 35856.43 35973.39 -17861.28 0.003  1 0.957
#> 
#> [[3]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35787.31 35867.30 35855.18 35972.14 -17860.66 1.254  1 0.263
#> 
#> [[4]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35787.43 35867.41 35855.29 35972.26 -17860.71 1.138  1 0.286
#> 
#> [[5]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.55 35868.54 35856.42 35973.38 -17861.28 0.014  1 0.906
#> 
#> [[6]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35785.16 35865.14 35853.02 35969.99 -17859.58 3.409  1 0.065
#> 
#> [[7]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35786.75 35866.74 35854.61 35971.58 -17860.38 1.816  1 0.178
#> 
#> [[8]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.56 35868.55 35856.43 35973.39 -17861.28 0.003  1 0.956
#> 
#> [[9]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35787.55 35867.54 35855.42 35972.38 -17860.78 1.016  1 0.314
#> 
#> [[10]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.34 35868.33 35856.21 35973.17 -17861.17 0.224  1 0.636
#> 
#> [[11]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.53 35868.51 35856.39 35973.36 -17861.26 0.037  1 0.848
#> 
#> [[12]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.46 35868.45 35856.32 35973.29 -17861.23 0.105  1 0.745
#> 
#> [[13]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35786.69 35866.68 35854.55 35971.52 -17860.34 1.878  1 0.171
#> 
#> [[14]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.46 35868.45 35856.32 35973.29 -17861.23 0.106  1 0.745
#> 
#> [[15]]
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> refmodel 35786.57 35864.13 35852.37 35965.79 -17861.28               
#> x        35788.55 35868.54 35856.41 35973.38 -17861.27 0.017  1 0.896
#> 

# quickly test with Wald test using DIF()
mod_configural2 <- multipleGroup(dat, 1, group = group, SE=TRUE)
DIF(mod_configural2, which.par = c('a1', 'd'), Wald=TRUE, p.adjust = 'fdr')
#> NOTE: No hyper-parameters were estimated in the DIF model. 
#>       For effective DIF testing, freeing the focal group hyper-parameters is recommended.
#>         groups     W df     p adj_p
#> Item_1   D1,D2 6.418  2  0.04 0.107
#> Item_2   D1,D2 5.501  2 0.064 0.120
#> Item_3   D1,D2 8.384  2 0.015 0.082
#> Item_4   D1,D2 6.311  2 0.043 0.107
#> Item_5   D1,D2 8.213  2 0.016 0.082
#> Item_6   D1,D2 1.725  2 0.422 0.528
#> Item_7   D1,D2 0.321  2 0.852 0.852
#> Item_8   D1,D2 3.226  2 0.199 0.272
#> Item_9   D1,D2 9.793  2 0.007 0.082
#> Item_10  D1,D2 1.486  2 0.476 0.549
#> Item_11  D1,D2 6.839  2 0.033 0.107
#> Item_12  D1,D2 5.880  2 0.053 0.113
#> Item_13  D1,D2 0.407  2 0.816 0.852
#> Item_14  D1,D2 4.255  2 0.119 0.199
#> Item_15  D1,D2 3.487  2 0.175 0.262



#############
# Three group model where the latent variable parameters are constrained to
# be equal in the focal groups

set.seed(12345)
a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- matrix(rnorm(15,0,.7),ncol=1)
itemtype <- rep('2PL', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
dataset3 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
dat <- rbind(dataset1, dataset2, dataset3)
group <- rep(c('D1', 'D2', 'D3'), each=N)

# marginal information
itemstats(dat)
#> $overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  3000      7.941    3.594     0.784 0.785     1.667  0.195 0.053
#> 
#> $itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  3000 2 0.612 0.487     0.438 0.199       0.769
#> Item_2  3000 2 0.392 0.488     0.451 0.210       0.768
#> Item_3  3000 2 0.467 0.499     0.419 0.179       0.771
#> Item_4  3000 2 0.673 0.469     0.376 0.146       0.774
#> Item_5  3000 2 0.554 0.497     0.437 0.199       0.769
#> Item_6  3000 2 0.657 0.475     0.208 0.046       0.787
#> Item_7  3000 2 0.694 0.461     0.407 0.173       0.772
#> Item_8  3000 2 0.428 0.495     0.382 0.153       0.774
#> Item_9  3000 2 0.303 0.460     0.368 0.143       0.775
#> Item_10 3000 2 0.271 0.445     0.287 0.087       0.781
#> Item_11 3000 2 0.749 0.434     0.327 0.111       0.778
#> Item_12 3000 2 0.463 0.499     0.520 0.277       0.762
#> Item_13 3000 2 0.580 0.494     0.432 0.192       0.770
#> Item_14 3000 2 0.606 0.489     0.411 0.176       0.771
#> Item_15 3000 2 0.493 0.500     0.366 0.139       0.775
#> 

# conditional information
itemstats(dat, group=group)
#> $D1
#> $D1$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000       7.82    3.346     0.739  0.74     1.705  0.159 0.047
#> 
#> $D1$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 2 0.605 0.489     0.361 0.148       0.725
#> Item_2  1000 2 0.368 0.483     0.388 0.164       0.722
#> Item_3  1000 2 0.461 0.499     0.343 0.130       0.727
#> Item_4  1000 2 0.673 0.469     0.315 0.112       0.729
#> Item_5  1000 2 0.526 0.500     0.376 0.164       0.723
#> Item_6  1000 2 0.654 0.476     0.222 0.053       0.739
#> Item_7  1000 2 0.683 0.466     0.394 0.168       0.722
#> Item_8  1000 2 0.431 0.495     0.333 0.117       0.728
#> Item_9  1000 2 0.287 0.453     0.298 0.104       0.731
#> Item_10 1000 2 0.274 0.446     0.249 0.082       0.735
#> Item_11 1000 2 0.739 0.439     0.282 0.090       0.732
#> Item_12 1000 2 0.456 0.498     0.448 0.209       0.715
#> Item_13 1000 2 0.584 0.493     0.416 0.182       0.719
#> Item_14 1000 2 0.592 0.492     0.358 0.139       0.725
#> Item_15 1000 2 0.487 0.500     0.321 0.124       0.729
#> 
#> 
#> $D2
#> $D2$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000      8.052    3.757     0.807 0.809     1.643  0.218 0.064
#> 
#> $D2$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 2 0.624 0.485     0.470 0.236       0.794
#> Item_2  1000 2 0.406 0.491     0.475 0.237       0.794
#> Item_3  1000 2 0.474 0.500     0.465 0.234       0.794
#> Item_4  1000 2 0.664 0.473     0.426 0.196       0.797
#> Item_5  1000 2 0.571 0.495     0.468 0.230       0.794
#> Item_6  1000 2 0.678 0.467     0.192 0.045       0.813
#> Item_7  1000 2 0.688 0.464     0.425 0.198       0.797
#> Item_8  1000 2 0.436 0.496     0.418 0.187       0.798
#> Item_9  1000 2 0.332 0.471     0.411 0.183       0.798
#> Item_10 1000 2 0.279 0.449     0.311 0.107       0.805
#> Item_11 1000 2 0.769 0.422     0.361 0.140       0.802
#> Item_12 1000 2 0.476 0.500     0.548 0.316       0.788
#> Item_13 1000 2 0.570 0.495     0.448 0.209       0.796
#> Item_14 1000 2 0.599 0.490     0.450 0.219       0.795
#> Item_15 1000 2 0.486 0.500     0.405 0.180       0.799
#> 
#> 
#> $D3
#> $D3$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  1000       7.95    3.668     0.796 0.797     1.651  0.207 0.063
#> 
#> $D3$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  1000 2 0.608 0.488     0.479 0.246       0.780
#> Item_2  1000 2 0.401 0.490     0.482 0.247       0.780
#> Item_3  1000 2 0.465 0.499     0.443 0.202       0.783
#> Item_4  1000 2 0.682 0.466     0.381 0.162       0.788
#> Item_5  1000 2 0.564 0.496     0.464 0.233       0.781
#> Item_6  1000 2 0.638 0.481     0.213 0.060       0.800
#> Item_7  1000 2 0.711 0.454     0.402 0.179       0.786
#> Item_8  1000 2 0.418 0.493     0.391 0.179       0.787
#> Item_9  1000 2 0.290 0.454     0.387 0.165       0.787
#> Item_10 1000 2 0.261 0.439     0.297 0.101       0.794
#> Item_11 1000 2 0.738 0.440     0.336 0.119       0.791
#> Item_12 1000 2 0.457 0.498     0.558 0.328       0.774
#> Item_13 1000 2 0.586 0.493     0.432 0.202       0.784
#> Item_14 1000 2 0.626 0.484     0.422 0.192       0.785
#> Item_15 1000 2 0.505 0.500     0.370 0.142       0.789
#> 
#> 

model <- 'F1 = 1-15
          FREE[D2, D3] = (GROUP, MEAN_1), (GROUP, COV_11)
          CONSTRAINB[D2,D3] = (GROUP, MEAN_1), (GROUP, COV_11)'

mod <- multipleGroup(dat, model, group = group, invariance = colnames(dat))
coef(mod, simplify=TRUE)
#> $D1
#> $items
#>            a1      d g u
#> Item_1  1.179  0.558 0 1
#> Item_2  1.230 -0.671 0 1
#> Item_3  1.047 -0.227 0 1
#> Item_4  0.956  0.848 0 1
#> Item_5  1.144  0.229 0 1
#> Item_6  0.448  0.665 0 1
#> Item_7  1.113  1.018 0 1
#> Item_8  0.922 -0.405 0 1
#> Item_9  0.967 -1.092 0 1
#> Item_10 0.703 -1.165 0 1
#> Item_11 0.852  1.258 0 1
#> Item_12 1.591 -0.313 0 1
#> Item_13 1.114  0.369 0 1
#> Item_14 1.048  0.499 0 1
#> Item_15 0.850 -0.080 0 1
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
#>            a1      d g u
#> Item_1  1.179  0.558 0 1
#> Item_2  1.230 -0.671 0 1
#> Item_3  1.047 -0.227 0 1
#> Item_4  0.956  0.848 0 1
#> Item_5  1.144  0.229 0 1
#> Item_6  0.448  0.665 0 1
#> Item_7  1.113  1.018 0 1
#> Item_8  0.922 -0.405 0 1
#> Item_9  0.967 -1.092 0 1
#> Item_10 0.703 -1.165 0 1
#> Item_11 0.852  1.258 0 1
#> Item_12 1.591 -0.313 0 1
#> Item_13 1.114  0.369 0 1
#> Item_14 1.048  0.499 0 1
#> Item_15 0.850 -0.080 0 1
#> 
#> $means
#>    F1 
#> 0.084 
#> 
#> $cov
#>       F1
#> F1 1.558
#> 
#> 
#> $D3
#> $items
#>            a1      d g u
#> Item_1  1.179  0.558 0 1
#> Item_2  1.230 -0.671 0 1
#> Item_3  1.047 -0.227 0 1
#> Item_4  0.956  0.848 0 1
#> Item_5  1.144  0.229 0 1
#> Item_6  0.448  0.665 0 1
#> Item_7  1.113  1.018 0 1
#> Item_8  0.922 -0.405 0 1
#> Item_9  0.967 -1.092 0 1
#> Item_10 0.703 -1.165 0 1
#> Item_11 0.852  1.258 0 1
#> Item_12 1.591 -0.313 0 1
#> Item_13 1.114  0.369 0 1
#> Item_14 1.048  0.499 0 1
#> Item_15 0.850 -0.080 0 1
#> 
#> $means
#>    F1 
#> 0.084 
#> 
#> $cov
#>       F1
#> F1 1.558
#> 
#> 

#############
# Testing main effects in multiple independent grouping variables
set.seed(1234)
a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- matrix(rnorm(15,0,.7),ncol=1)
itemtype <- rep('2PL', nrow(a))
N <- 500

# generated data have interaction effect for latent means, as well as a
# main effect across D but no main effect across G
d11 <- simdata(a, d, N, itemtype, mu = 0)
d12 <- simdata(a, d, N, itemtype, mu = 0)
d13 <- simdata(a, d, N, itemtype, mu = 0)
d21 <- simdata(a, d, N, itemtype, mu = 1/2)
d22 <- simdata(a, d, N, itemtype, mu = 1/2)
d23 <- simdata(a, d, N, itemtype, mu = -1)
dat <- do.call(rbind, list(d11, d12, d13, d21, d22, d23))
group <- rep(c('G1.D1', 'G1.D2', 'G1.D3', 'G2.D1', 'G2.D2', 'G2.D3'), each=N)
table(group)
#> group
#> G1.D1 G1.D2 G1.D3 G2.D1 G2.D2 G2.D3 
#>   500   500   500   500   500   500 

if (FALSE) { # \dontrun{
# in practice, group would be organized in a data.frame as follows
df <- data.frame(group)
dfw <- tidyr::separate_wider_delim(df, group, delim='.', names = c('G', 'D'))
head(dfw)

# for use with multipleGroup() combine into a single long group
group <- with(dfw, factor(G):factor(D))

# conditional information
itemstats(dat, group=group)

mod <- multipleGroup(dat, group = group, SE=TRUE,
                     invariance = c(colnames(dat), 'free_mean', 'free_var'))
coef(mod, simplify=TRUE)
sapply(coef(mod, simplify=TRUE), \(x) unname(x$means)) # mean estimates
wald(mod) # view parameter names for later testing

# test for main effect over G group (manually compute marginal mean)
wald(mod, "0 + MEAN_1.123 + MEAN_1.185 = MEAN_1.247 + MEAN_1.309 + MEAN_1.371")

# test for main effect over D group  (manually compute marginal means)
wald(mod, c("0 + MEAN_1.247 = MEAN_1.123 + MEAN_1.309",
            "0 + MEAN_1.247 = MEAN_1.185 + MEAN_1.371"))

# post-hoc tests (better practice would include p.adjust() )
wald(mod, "0 + MEAN_1.247 = MEAN_1.123 + MEAN_1.309") # D1 vs D2
wald(mod, "0 + MEAN_1.247 = MEAN_1.185 + MEAN_1.371") # D1 vs D3
wald(mod, "MEAN_1.123 + MEAN_1.309 = MEAN_1.185 + MEAN_1.371") # D2 vs D3
} # }

# }

if (FALSE) { # \dontrun{
#############
# multiple factors

a <- matrix(c(abs(rnorm(5,1,.3)), rep(0,15),abs(rnorm(5,1,.3)),
     rep(0,15),abs(rnorm(5,1,.3))), 15, 3)
d <- matrix(rnorm(15,0,.7),ncol=1)
mu <- c(-.4, -.7, .1)
sigma <- matrix(c(1.21,.297,1.232,.297,.81,.252,1.232,.252,1.96),3,3)
itemtype <- rep('2PL', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a, d, N, itemtype, mu = mu, sigma = sigma)
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

# group models
model <- '
   F1 = 1-5
   F2 = 6-10
   F3 = 11-15'

# define mirt cluster to use parallel architecture
if(interactive()) mirtCluster()

# EM approach (not as accurate with 3 factors, but generally good for quick model comparisons)
mod_configural <- multipleGroup(dat, model, group = group) #completely separate analyses
mod_metric <- multipleGroup(dat, model, group = group,
                            invariance=c('slopes', 'free_var')) #equal slopes
mod_fullconstrain <- multipleGroup(dat, model, group = group, #equal means, slopes, intercepts
                             invariance=c('slopes', 'intercepts'))

anova(mod_metric, mod_configural)
anova(mod_fullconstrain, mod_metric)

# same as above, but with MHRM (generally  more accurate with 3+ factors, but slower)
mod_configural <- multipleGroup(dat, model, group = group, method = 'MHRM')
mod_metric <- multipleGroup(dat, model, group = group,
                            invariance=c('slopes', 'free_var'), method = 'MHRM')
mod_fullconstrain <- multipleGroup(dat, model, group = group, method = 'MHRM',
                             invariance=c('slopes', 'intercepts'))

anova(mod_metric, mod_configural)
anova(mod_fullconstrain, mod_metric)
} # }

# \donttest{

############
# polytomous item example
set.seed(12345)
a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- matrix(rnorm(15,0,.7),ncol=1)
d <- cbind(d, d-1, d-2)
itemtype <- rep('graded', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))
model <- 'F1 = 1-15'

mod_configural <- multipleGroup(dat, model, group = group)
plot(mod_configural)

plot(mod_configural, type = 'SE')

plot(mod_configural, type = 'gen.difficulty')

itemplot(mod_configural, 1)

itemplot(mod_configural, 1, type = 'info')

plot(mod_configural, type = 'trace') # messy, score function typically better

plot(mod_configural, type = 'itemscore')


fs <- fscores(mod_configural, full.scores = FALSE)
head(fs[["D1"]])
#>      Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> [1,]      0      0      0      0      0      0      0      0      0       0
#> [2,]      0      0      0      0      0      0      0      0      0       0
#> [3,]      0      0      0      0      0      0      0      0      0       0
#> [4,]      0      0      0      0      0      0      0      0      0       0
#> [5,]      0      0      0      0      0      0      0      0      0       0
#> [6,]      0      0      0      0      0      0      0      0      0       0
#>      Item_11 Item_12 Item_13 Item_14 Item_15        F1     SE_F1
#> [1,]       0       0       0       0       0 -2.137019 0.6262662
#> [2,]       0       0       0       1       0 -1.785645 0.5741143
#> [3,]       0       0       0       2       0 -1.726577 0.5800219
#> [4,]       0       0       0       3       0 -1.688673 0.5856172
#> [5,]       0       0       0       3       1 -1.439184 0.5535381
#> [6,]       0       2       0       0       0 -1.582665 0.5660484
fscores(mod_configural, method = 'EAPsum', full.scores = FALSE)
#> $D1
#>    Sum.Scores     F1 SE_F1 observed expected std.res
#> 0           0 -2.137 0.626        6    5.732   0.112
#> 1           1 -1.842 0.589        6   10.084   1.286
#> 2           2 -1.645 0.575       19   15.029   1.024
#> 3           3 -1.491 0.568       22   21.119   0.192
#> 4           4 -1.323 0.548       31   26.170   0.944
#> 5           5 -1.173 0.534       21   30.813   1.768
#> 6           6 -1.033 0.523       30   34.975   0.841
#> 7           7 -0.898 0.510       37   38.288   0.208
#> 8           8 -0.770 0.499       47   40.922   0.950
#> 9           9 -0.648 0.490       40   42.896   0.442
#> 10         10 -0.530 0.481       54   44.208   1.473
#> 11         11 -0.417 0.473       52   44.944   1.052
#> 12         12 -0.307 0.466       50   45.160   0.720
#> 13         13 -0.201 0.460       35   44.908   1.478
#> 14         14 -0.097 0.455       41   44.251   0.489
#> 15         15  0.005 0.450       33   43.243   1.558
#> 16         16  0.104 0.446       50   41.934   1.246
#> 17         17  0.202 0.443       38   40.373   0.374
#> 18         18  0.298 0.440       34   38.604   0.741
#> 19         19  0.394 0.437       40   36.667   0.551
#> 20         20  0.488 0.436       30   34.597   0.782
#> 21         21  0.582 0.435       42   32.430   1.681
#> 22         22  0.675 0.434       32   30.194   0.329
#> 23         23  0.768 0.434       28   27.919   0.015
#> 24         24  0.861 0.434       19   25.630   1.310
#> 25         25  0.954 0.435       34   23.349   2.204
#> 26         26  1.048 0.436       21   21.099   0.022
#> 27         27  1.142 0.438       18   18.898   0.207
#> 28         28  1.237 0.441       21   16.765   1.034
#> 29         29  1.334 0.444       10   14.717   1.230
#> 30         30  1.431 0.447       11   12.767   0.495
#> 31         31  1.530 0.451        8   10.931   0.887
#> 32         32  1.631 0.455        8    9.221   0.402
#> 33         33  1.733 0.461        8    7.649   0.127
#> 34         34  1.838 0.466        6    6.222   0.089
#> 35         35  1.946 0.472        1    4.949   1.775
#> 36         36  2.056 0.479        4    3.835   0.084
#> 37         37  2.169 0.486        6    2.881   1.838
#> 38         38  2.287 0.494        3    2.087   0.632
#> 39         39  2.409 0.503        3    1.445   1.293
#> 40         40  2.535 0.512        1    0.947   0.055
#> 41         41  2.668 0.522        0    0.580   0.761
#> 42         42  2.809 0.534        0    0.324   0.569
#> 43         43  2.955 0.544        0    0.158   0.397
#> 44         44  3.126 0.559        0    0.066   0.256
#> 45         45  3.345 0.584        0    0.019   0.137
#> 
#> $D2
#>    Sum.Scores     F1 SE_F1 observed expected std.res
#> 0           0 -2.075 0.592       10    9.614   0.124
#> 1           1 -1.779 0.550       13   14.802   0.468
#> 2           2 -1.586 0.534       19   19.933   0.209
#> 3           3 -1.440 0.526       33   26.015   1.369
#> 4           4 -1.267 0.495       27   29.624   0.482
#> 5           5 -1.121 0.477       31   32.593   0.279
#> 6           6 -0.988 0.462       37   35.014   0.336
#> 7           7 -0.859 0.445       33   36.555   0.588
#> 8           8 -0.740 0.431       38   37.601   0.065
#> 9           9 -0.628 0.420       44   38.231   0.933
#> 10         10 -0.521 0.410       31   38.471   1.204
#> 11         11 -0.419 0.401       32   38.419   1.036
#> 12         12 -0.322 0.393       49   38.125   1.761
#> 13         13 -0.228 0.386       44   37.625   1.039
#> 14         14 -0.137 0.380       35   36.958   0.322
#> 15         15 -0.048 0.375       25   36.151   1.855
#> 16         16  0.038 0.371       38   35.228   0.467
#> 17         17  0.123 0.368       30   34.207   0.719
#> 18         18  0.206 0.365       37   33.104   0.677
#> 19         19  0.288 0.363       30   31.932   0.342
#> 20         20  0.369 0.361       26   30.702   0.849
#> 21         21  0.449 0.360       40   29.424   1.950
#> 22         22  0.529 0.359       27   28.106   0.209
#> 23         23  0.609 0.359       29   26.753   0.434
#> 24         24  0.689 0.360       28   25.373   0.521
#> 25         25  0.769 0.361       23   23.970   0.198
#> 26         26  0.849 0.362       17   22.549   1.169
#> 27         27  0.931 0.364       19   21.113   0.460
#> 28         28  1.013 0.367       23   19.668   0.751
#> 29         29  1.097 0.370       15   18.217   0.754
#> 30         30  1.182 0.374       18   16.763   0.302
#> 31         31  1.269 0.379       20   15.311   1.198
#> 32         32  1.358 0.384       11   13.866   0.770
#> 33         33  1.450 0.390       11   12.433   0.406
#> 34         34  1.544 0.397       11   11.018   0.005
#> 35         35  1.642 0.404        8    9.629   0.525
#> 36         36  1.743 0.413        9    8.277   0.251
#> 37         37  1.849 0.423        6    6.967   0.366
#> 38         38  1.959 0.433        7    5.721   0.535
#> 39         39  2.076 0.446        7    4.553   1.147
#> 40         40  2.197 0.458        4    3.463   0.289
#> 41         41  2.326 0.472        1    2.507   0.952
#> 42         42  2.468 0.491        3    1.691   1.007
#> 43         43  2.602 0.501        1    0.987   0.013
#> 44         44  2.766 0.516        0    0.524   0.724
#> 45         45  2.993 0.547        0    0.214   0.463
#> 

# constrain slopes within each group to be equal (but not across groups)
model2 <- 'F1 = 1-15
           CONSTRAIN = (1-15, a1)'
mod_configural2 <- multipleGroup(dat, model2, group = group)
plot(mod_configural2, type = 'SE')

plot(mod_configural2, type = 'RE')

itemplot(mod_configural2, 10)


############
## empirical histogram example (normal and bimodal groups)
set.seed(1234)
a <- matrix(rlnorm(50, .2, .2))
d <- matrix(rnorm(50))
ThetaNormal <- matrix(rnorm(2000))
ThetaBimodal <- scale(matrix(c(rnorm(1000, -2), rnorm(1000,2)))) #bimodal
Theta <- rbind(ThetaNormal, ThetaBimodal)
dat <- simdata(a, d, 4000, itemtype = '2PL', Theta=Theta)
group <- rep(c('G1', 'G2'), each=2000)

EH <- multipleGroup(dat, 1, group=group, dentype="empiricalhist", invariance = colnames(dat))
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -107958.899, -107958.879, -107958.859
coef(EH, simplify=TRUE)
#> $G1
#> $items
#>            a1      d g u
#> Item_1  0.758 -1.829 0 1
#> Item_2  1.058 -0.553 0 1
#> Item_3  1.231 -1.115 0 1
#> Item_4  0.609 -0.952 0 1
#> Item_5  1.084 -0.130 0 1
#> Item_6  1.050  0.504 0 1
#> Item_7  0.846  1.583 0 1
#> Item_8  0.867 -0.777 0 1
#> Item_9  0.899  1.660 0 1
#> Item_10 0.810 -1.186 0 1
#> Item_11 0.899  0.663 0 1
#> Item_12 0.837  2.647 0 1
#> Item_13 0.840 -0.062 0 1
#> Item_14 1.006 -0.598 0 1
#> Item_15 1.163  0.016 0 1
#> Item_16 1.005  1.888 0 1
#> Item_17 0.882 -1.122 0 1
#> Item_18 0.787  1.421 0 1
#> Item_19 0.796  1.318 0 1
#> Item_20 1.559  0.297 0 1
#> Item_21 0.998  0.003 0 1
#> Item_22 0.925 -0.495 0 1
#> Item_23 0.900 -0.382 0 1
#> Item_24 1.116  0.704 0 1
#> Item_25 0.847  2.004 0 1
#> Item_26 0.704 -0.206 0 1
#> Item_27 1.045 -1.277 0 1
#> Item_28 0.824 -0.769 0 1
#> Item_29 1.058  0.223 0 1
#> Item_30 0.734 -0.331 0 1
#> Item_31 1.204 -0.176 0 1
#> Item_32 0.914 -0.200 0 1
#> Item_33 0.856 -1.359 0 1
#> Item_34 0.910 -0.250 0 1
#> Item_35 0.764  0.888 0 1
#> Item_36 0.780  0.765 0 1
#> Item_37 0.628  0.551 0 1
#> Item_38 0.734 -0.404 0 1
#> Item_39 0.914 -0.164 0 1
#> Item_40 0.892 -1.250 0 1
#> Item_41 1.247 -0.038 0 1
#> Item_42 0.879  0.203 0 1
#> Item_43 0.794  1.641 0 1
#> Item_44 1.019  1.040 0 1
#> Item_45 0.809 -0.469 0 1
#> Item_46 0.804  0.337 0 1
#> Item_47 0.812 -1.120 0 1
#> Item_48 0.736  0.893 0 1
#> Item_49 0.901  1.037 0 1
#> Item_50 0.891  2.125 0 1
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
#> $G2
#> $items
#>            a1      d g u
#> Item_1  0.758 -1.829 0 1
#> Item_2  1.058 -0.553 0 1
#> Item_3  1.231 -1.115 0 1
#> Item_4  0.609 -0.952 0 1
#> Item_5  1.084 -0.130 0 1
#> Item_6  1.050  0.504 0 1
#> Item_7  0.846  1.583 0 1
#> Item_8  0.867 -0.777 0 1
#> Item_9  0.899  1.660 0 1
#> Item_10 0.810 -1.186 0 1
#> Item_11 0.899  0.663 0 1
#> Item_12 0.837  2.647 0 1
#> Item_13 0.840 -0.062 0 1
#> Item_14 1.006 -0.598 0 1
#> Item_15 1.163  0.016 0 1
#> Item_16 1.005  1.888 0 1
#> Item_17 0.882 -1.122 0 1
#> Item_18 0.787  1.421 0 1
#> Item_19 0.796  1.318 0 1
#> Item_20 1.559  0.297 0 1
#> Item_21 0.998  0.003 0 1
#> Item_22 0.925 -0.495 0 1
#> Item_23 0.900 -0.382 0 1
#> Item_24 1.116  0.704 0 1
#> Item_25 0.847  2.004 0 1
#> Item_26 0.704 -0.206 0 1
#> Item_27 1.045 -1.277 0 1
#> Item_28 0.824 -0.769 0 1
#> Item_29 1.058  0.223 0 1
#> Item_30 0.734 -0.331 0 1
#> Item_31 1.204 -0.176 0 1
#> Item_32 0.914 -0.200 0 1
#> Item_33 0.856 -1.359 0 1
#> Item_34 0.910 -0.250 0 1
#> Item_35 0.764  0.888 0 1
#> Item_36 0.780  0.765 0 1
#> Item_37 0.628  0.551 0 1
#> Item_38 0.734 -0.404 0 1
#> Item_39 0.914 -0.164 0 1
#> Item_40 0.892 -1.250 0 1
#> Item_41 1.247 -0.038 0 1
#> Item_42 0.879  0.203 0 1
#> Item_43 0.794  1.641 0 1
#> Item_44 1.019  1.040 0 1
#> Item_45 0.809 -0.469 0 1
#> Item_46 0.804  0.337 0 1
#> Item_47 0.812 -1.120 0 1
#> Item_48 0.736  0.893 0 1
#> Item_49 0.901  1.037 0 1
#> Item_50 0.891  2.125 0 1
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
plot(EH, type = 'empiricalhist', npts = 60)


# DIF test for item 1
EH1 <- multipleGroup(dat, 1, group=group, dentype="empiricalhist", invariance = colnames(dat)[-1])
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -107958.858, -107958.838, -107958.818
anova(EH, EH1)
#>          AIC    SABIC       HQ      BIC    logLik    X2 df    p
#> EH  216597.7 217657.3 217356.2 218737.7 -107958.8              
#> EH1 216601.6 217667.4 217364.6 218754.2 -107958.8 0.082  2 0.96

#--------------------------------
# Mixture model (no prior group variable specified)

set.seed(12345)
nitems <- 20
a1 <- matrix(.75, ncol=1, nrow=nitems)
a2 <- matrix(1.25, ncol=1, nrow=nitems)
d1 <- matrix(rnorm(nitems,0,1),ncol=1)
d2 <- matrix(rnorm(nitems,0,1),ncol=1)
itemtype <- rep('2PL', nrow(a1))
N1 <- 500
N2 <- N1*2 # second class twice as large

dataset1 <- simdata(a1, d1, N1, itemtype)
dataset2 <- simdata(a2, d2, N2, itemtype)
dat <- rbind(dataset1, dataset2)
# group <- c(rep('D1', N1), rep('D2', N2))

# Mixture Rasch model (Rost, 1990)
models <- 'F1 = 1-20
           CONSTRAIN = (1-20, a1)'
mod_mix <- multipleGroup(dat, models, dentype = 'mixture-2', GenRandomPars = TRUE)
coef(mod_mix, simplify=TRUE)
#> $MIXTURE_1
#> $items
#>            a1      d g u
#> Item_1  1.338  0.862 0 1
#> Item_2  1.338  1.404 0 1
#> Item_3  1.338 -0.615 0 1
#> Item_4  1.338 -1.610 0 1
#> Item_5  1.338 -1.837 0 1
#> Item_6  1.338  1.996 0 1
#> Item_7  1.338 -0.382 0 1
#> Item_8  1.338  0.600 0 1
#> Item_9  1.338  0.633 0 1
#> Item_10 1.338 -0.145 0 1
#> Item_11 1.338  0.865 0 1
#> Item_12 1.338  2.445 0 1
#> Item_13 1.338  1.885 0 1
#> Item_14 1.338  1.662 0 1
#> Item_15 1.338  0.235 0 1
#> Item_16 1.338  0.479 0 1
#> Item_17 1.338 -0.295 0 1
#> Item_18 1.338 -1.766 0 1
#> Item_19 1.338  1.754 0 1
#> Item_20 1.338  0.003 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
#> $class_proportion
#>     pi
#>  0.658
#> 
#> 
#> $MIXTURE_2
#> $items
#>            a1      d g u
#> Item_1  0.652  0.597 0 1
#> Item_2  0.652  0.910 0 1
#> Item_3  0.652 -0.032 0 1
#> Item_4  0.652 -0.449 0 1
#> Item_5  0.652  0.584 0 1
#> Item_6  0.652 -1.847 0 1
#> Item_7  0.652  0.694 0 1
#> Item_8  0.652 -0.280 0 1
#> Item_9  0.652 -0.150 0 1
#> Item_10 0.652 -0.875 0 1
#> Item_11 0.652 -0.260 0 1
#> Item_12 0.652  1.976 0 1
#> Item_13 0.652  0.683 0 1
#> Item_14 0.652  0.613 0 1
#> Item_15 0.652 -0.727 0 1
#> Item_16 0.652  0.762 0 1
#> Item_17 0.652 -0.901 0 1
#> Item_18 0.652 -0.251 0 1
#> Item_19 0.652  1.194 0 1
#> Item_20 0.652  0.287 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
#> $class_proportion
#>     pi
#>  0.342
#> 
#> 
summary(mod_mix)
#> 
#> ----------
#> GROUP: MIXTURE_1 
#>          F1    h2
#>  [1,] 0.618 0.382
#>  [2,] 0.618 0.382
#>  [3,] 0.618 0.382
#>  [4,] 0.618 0.382
#>  [5,] 0.618 0.382
#>  [6,] 0.618 0.382
#>  [7,] 0.618 0.382
#>  [8,] 0.618 0.382
#>  [9,] 0.618 0.382
#> [10,] 0.618 0.382
#> [11,] 0.618 0.382
#> [12,] 0.618 0.382
#> [13,] 0.618 0.382
#> [14,] 0.618 0.382
#> [15,] 0.618 0.382
#> [16,] 0.618 0.382
#> [17,] 0.618 0.382
#> [18,] 0.618 0.382
#> [19,] 0.618 0.382
#> [20,] 0.618 0.382
#> 
#> SS loadings:  7.642 
#> Proportion Var:  0.382 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1
#> 
#> Class proportion:  0.658 
#> 
#> ----------
#> GROUP: MIXTURE_2 
#>          F1    h2
#>  [1,] 0.358 0.128
#>  [2,] 0.358 0.128
#>  [3,] 0.358 0.128
#>  [4,] 0.358 0.128
#>  [5,] 0.358 0.128
#>  [6,] 0.358 0.128
#>  [7,] 0.358 0.128
#>  [8,] 0.358 0.128
#>  [9,] 0.358 0.128
#> [10,] 0.358 0.128
#> [11,] 0.358 0.128
#> [12,] 0.358 0.128
#> [13,] 0.358 0.128
#> [14,] 0.358 0.128
#> [15,] 0.358 0.128
#> [16,] 0.358 0.128
#> [17,] 0.358 0.128
#> [18,] 0.358 0.128
#> [19,] 0.358 0.128
#> [20,] 0.358 0.128
#> 
#> SS loadings:  2.558 
#> Proportion Var:  0.128 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1
#> 
#> Class proportion:  0.342 
plot(mod_mix)

plot(mod_mix, type = 'trace')

plot(mod_mix, type = 'gen.difficulty')
#> Error in `$<-.data.frame`(`*tmp*`, "value", value = c(1.33843390424589, 0.862488434617137, 0, 1, 1.33843390424589, 1.40368795464529, 0, 1, 1.33843390424589, -0.615164423637458, 0, 1, 1.33843390424589, -1.61047988634308, 0, 1, 1.33843390424589, -1.8371984939737, 0, 1, 1.33843390424589, 1.99589039364919, 0, 1, 1.33843390424589, -0.382146267111113, 0, 1, 1.33843390424589, 0.599904127136205, 0, 1, 1.33843390424589, 0.633302521372613, 0, 1, 1.33843390424589, -0.145404211704198, 0, 1, 1.33843390424589, 0.865173663556057, 0, 1, 1.33843390424589, 2.44533995544191, 0, 1, 1.33843390424589, 1.88540452574994, 0, 1, 1.33843390424589, 1.66185390444608, 0, 1, 1.33843390424589, 0.235242599578761, 0, 1, 1.33843390424589, 0.479057746194077, 0, 1, 1.33843390424589, -0.295439613663223, 0, 1, 1.33843390424589, -1.76590665475076, 0, 1, 1.33843390424589, 1.75420400472616, 0, 1, 1.33843390424589, 0.00322802792887725, 0, 1, 0, 1)): replacement has 82 rows, data has 166
itemplot(mod_mix, 1, type = 'info')


head(fscores(mod_mix)) # theta estimates
#>              F1
#> [1,] -0.3717296
#> [2,] -1.6618887
#> [3,] -0.8334757
#> [4,]  0.8142353
#> [5,]  0.7780802
#> [6,]  0.2545685
head(fscores(mod_mix, method = 'classify')) # classification probability
#>         CLASS_1   CLASS_2
#> [1,] 0.08510302 0.9148970
#> [2,] 0.81850397 0.1814960
#> [3,] 0.02457361 0.9754264
#> [4,] 0.01850538 0.9814946
#> [5,] 0.11758247 0.8824175
#> [6,] 0.32139356 0.6786064
itemfit(mod_mix)
#>       item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1 15.731      12      0.014  0.204
#> 2   Item_2 10.799      12      0.000  0.546
#> 3   Item_3 35.268      12      0.036  0.000
#> 4   Item_4  6.341      12      0.000  0.898
#> 5   Item_5 19.920      12      0.021  0.069
#> 6   Item_6 15.707      13      0.012  0.265
#> 7   Item_7 17.938      13      0.016  0.160
#> 8   Item_8 16.036      12      0.015  0.190
#> 9   Item_9 11.098      12      0.000  0.521
#> 10 Item_10 16.711      12      0.016  0.161
#> 11 Item_11  9.373      12      0.000  0.671
#> 12 Item_12  8.306      12      0.000  0.761
#> 13 Item_13 14.696      12      0.012  0.258
#> 14 Item_14 16.812      13      0.014  0.208
#> 15 Item_15 21.326      12      0.023  0.046
#> 16 Item_16 11.556      12      0.000  0.482
#> 17 Item_17 19.967      12      0.021  0.068
#> 18 Item_18  9.430      12      0.000  0.666
#> 19 Item_19 21.106      12      0.022  0.049
#> 20 Item_20 12.625      13      0.000  0.477

# Above works fine, but its generally a good idea to evaluate models
# with multiple random starting values in case local maximums are an issue.
# To do this use the argument "nruns", which returns the best model
if(interactive()) mirtCluster()
mod_mix <- multipleGroup(dat, models, dentype = 'mixture-2', nruns=5)
mod_mix
#> 
#> Call:
#> multipleGroup(data = dat, model = models, dentype = "mixture-2", 
#>     nruns = 5)
#> 
#> Full-information item factor analysis with 1 factor(s).
#> Converged within 1e-04 tolerance after 35 EM iterations.
#> mirt version: 1.49.4 
#> M-step optimizer: BFGS 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 61
#> Latent density type: mixture 
#> 
#> Log-likelihood = -17200.11
#> Estimated parameters: 43 
#> AIC = 34486.22
#> BIC = 34714.69; SABIC = 34578.09
#> G2 (1048532) = 12877.52, p = 1
#> RMSEA = 0, CFI = NaN, TLI = NaN

# For obtaining isolated estimates within each mixture, use extract.group()
#   to construct single-group extractions of the mixtures
mix1 <- extract.group(mod_mix, group = "MIXTURE_1")
mix2 <- extract.group(mod_mix, group = "MIXTURE_2")

# EAP estimates per mixture group, ignoring the original mixture structure.
#   Used to demonstrate the behaviour of how the individuals would have
#   been scored if they (deterministically) belonged to one class
data.frame(EAP_mix1=unname(fscores(mix1)),
           EAP_mix2=unname(fscores(mix2)),
           EAP=unname(fscores(mod_mix))) |> head()
#>     EAP_mix1    EAP_mix2        EAP
#> 1 -0.3635411 -0.46000958 -0.3717595
#> 2 -1.8228834 -1.62616874 -1.6618297
#> 3 -0.8339414 -0.81704507 -0.8335256
#> 4  0.8210261  0.45616240  0.8142618
#> 5  0.8210261  0.45616240  0.7780790
#> 6  0.3398204  0.07467404  0.2544906

############
# Mixture 2PL model
mod_mix2 <- multipleGroup(dat, 1, dentype = 'mixture-2', nruns=5)
anova(mod_mix, mod_mix2)
#>               AIC    SABIC       HQ      BIC    logLik    X2 df     p
#> mod_mix  34486.22 34578.09 34571.33 34714.69 -17200.11               
#> mod_mix2 34518.57 34691.63 34678.90 34948.94 -17178.28 43.65 38 0.244
coef(mod_mix2, simplify=TRUE)
#> $MIXTURE_1
#> $items
#>            a1      d g u
#> Item_1  1.571  0.888 0 1
#> Item_2  1.550  1.473 0 1
#> Item_3  1.182 -0.604 0 1
#> Item_4  1.323 -1.648 0 1
#> Item_5  1.127 -1.755 0 1
#> Item_6  1.322  1.865 0 1
#> Item_7  1.337 -0.420 0 1
#> Item_8  1.452  0.594 0 1
#> Item_9  1.534  0.625 0 1
#> Item_10 1.459 -0.198 0 1
#> Item_11 1.574  0.877 0 1
#> Item_12 1.274  2.382 0 1
#> Item_13 1.178  1.751 0 1
#> Item_14 1.102  1.525 0 1
#> Item_15 1.176  0.192 0 1
#> Item_16 1.307  0.445 0 1
#> Item_17 1.285 -0.319 0 1
#> Item_18 1.266 -1.762 0 1
#> Item_19 1.499  1.790 0 1
#> Item_20 1.210 -0.019 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
#> $class_proportion
#>     pi
#>  0.667
#> 
#> 
#> $MIXTURE_2
#> $items
#>            a1      d g u
#> Item_1  0.622  0.659 0 1
#> Item_2  0.371  0.892 0 1
#> Item_3  0.428  0.017 0 1
#> Item_4  0.540 -0.360 0 1
#> Item_5  0.523  0.658 0 1
#> Item_6  0.950 -1.893 0 1
#> Item_7  0.961  0.874 0 1
#> Item_8  0.587 -0.244 0 1
#> Item_9  0.728 -0.086 0 1
#> Item_10 0.675 -0.802 0 1
#> Item_11 0.491 -0.191 0 1
#> Item_12 1.093  2.234 0 1
#> Item_13 0.823  0.753 0 1
#> Item_14 1.095  0.712 0 1
#> Item_15 0.742 -0.700 0 1
#> Item_16 0.618  0.828 0 1
#> Item_17 0.857 -0.901 0 1
#> Item_18 0.577 -0.179 0 1
#> Item_19 0.621  1.258 0 1
#> Item_20 0.506  0.331 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
#> $class_proportion
#>     pi
#>  0.333
#> 
#> 
itemfit(mod_mix2)
#>       item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1 14.769      12      0.012  0.254
#> 2   Item_2  9.753      12      0.000  0.638
#> 3   Item_3 31.837      13      0.031  0.003
#> 4   Item_4  7.038      12      0.000  0.855
#> 5   Item_5 17.587      12      0.018  0.129
#> 6   Item_6 16.757      13      0.014  0.211
#> 7   Item_7 17.391      12      0.017  0.135
#> 8   Item_8 17.047      12      0.017  0.148
#> 9   Item_9  9.274      12      0.000  0.679
#> 10 Item_10 16.993      12      0.017  0.150
#> 11 Item_11  9.211      12      0.000  0.685
#> 12 Item_12  7.767      12      0.000  0.803
#> 13 Item_13 15.570      13      0.011  0.273
#> 14 Item_14 11.868      13      0.000  0.539
#> 15 Item_15 19.581      13      0.018  0.106
#> 16 Item_16 11.295      12      0.000  0.504
#> 17 Item_17 19.222      12      0.020  0.083
#> 18 Item_18  9.356      12      0.000  0.672
#> 19 Item_19 23.400      12      0.025  0.025
#> 20 Item_20  9.823      13      0.000  0.708

# Compare to single group
mod <- mirt(dat)
anova(mod, mod_mix2)
#>               AIC    SABIC       HQ      BIC    logLik     X2 df p
#> mod      35094.01 35179.47 35173.18 35306.54 -17507.01            
#> mod_mix2 34518.57 34691.63 34678.90 34948.94 -17178.28 657.44 41 0

########################################
# Zero-inflated 2PL IRT model (Wall, Park, and Moustaki, 2015)

n <- 1000
nitems <- 20

a <- rep(2, nitems)
d <- rep(c(-2,-1,0,1,2), each=nitems/5)
zi_p <- 0.2 # Proportion of people in zero class

theta <- rnorm(n, 0, 1)
zeros <- matrix(0, n*zi_p, nitems)
nonzeros <- simdata(a, d, n*(1-zi_p), itemtype = '2PL',
                   Theta = as.matrix(theta[1:(n*(1-zi_p))]))
data <- rbind(nonzeros, zeros)

# define class with extreme theta but fixed item parameters
zi2PL <- "F = 1-20
          START [MIXTURE_1] = (GROUP, MEAN_1, -100), (GROUP, COV_11, .00001),
                              (1-20, a1, 1.0), (1-20, d, 0)
          FIXED [MIXTURE_1] = (GROUP, MEAN_1), (GROUP, COV_11),
                              (1-20, a1), (1-20, d)"

# define custom Theta integration grid that contains extreme theta + normal grid
technical <- list(customTheta = matrix(c(-100, seq(-6,6,length.out=61))))

# fit ZIM-IRT
zi2PL.fit <- multipleGroup(data, zi2PL, dentype = 'mixture-2', technical=technical)
coef(zi2PL.fit, simplify=TRUE)
#> $MIXTURE_1
#> $items
#>         a1 d g u
#> Item_1   1 0 0 1
#> Item_2   1 0 0 1
#> Item_3   1 0 0 1
#> Item_4   1 0 0 1
#> Item_5   1 0 0 1
#> Item_6   1 0 0 1
#> Item_7   1 0 0 1
#> Item_8   1 0 0 1
#> Item_9   1 0 0 1
#> Item_10  1 0 0 1
#> Item_11  1 0 0 1
#> Item_12  1 0 0 1
#> Item_13  1 0 0 1
#> Item_14  1 0 0 1
#> Item_15  1 0 0 1
#> Item_16  1 0 0 1
#> Item_17  1 0 0 1
#> Item_18  1 0 0 1
#> Item_19  1 0 0 1
#> Item_20  1 0 0 1
#> 
#> $means
#>    F 
#> -100 
#> 
#> $cov
#>   F
#> F 0
#> 
#> $class_proportion
#>     pi
#>  0.218
#> 
#> 
#> $MIXTURE_2
#> $items
#>            a1      d g u
#> Item_1  1.901 -2.065 0 1
#> Item_2  1.841 -1.895 0 1
#> Item_3  1.893 -1.731 0 1
#> Item_4  1.966 -2.129 0 1
#> Item_5  1.693 -0.879 0 1
#> Item_6  1.751 -0.836 0 1
#> Item_7  2.016 -1.080 0 1
#> Item_8  1.873 -0.963 0 1
#> Item_9  2.068  0.085 0 1
#> Item_10 1.676 -0.087 0 1
#> Item_11 1.890  0.006 0 1
#> Item_12 1.853  0.217 0 1
#> Item_13 1.659  1.013 0 1
#> Item_14 1.733  1.028 0 1
#> Item_15 1.632  0.996 0 1
#> Item_16 1.733  1.229 0 1
#> Item_17 1.610  2.092 0 1
#> Item_18 1.409  1.810 0 1
#> Item_19 1.869  2.183 0 1
#> Item_20 1.951  2.096 0 1
#> 
#> $means
#> F 
#> 0 
#> 
#> $cov
#>   F
#> F 1
#> 
#> $class_proportion
#>     pi
#>  0.782
#> 
#> 

# classification estimates
pi_hat <- fscores(zi2PL.fit, method = 'classify')
head(pi_hat)
#>            CLASS_1 CLASS_2
#> [1,] 2.377137e-163       1
#> [2,] 6.327883e-178       1
#> [3,] 2.980446e-223       1
#> [4,] 7.576260e-148       1
#> [5,] 5.581755e-255       1
#> [6,] 9.605840e-114       1
tail(pi_hat)
#>          CLASS_1    CLASS_2
#>  [995,] 0.997735 0.00226501
#>  [996,] 0.997735 0.00226501
#>  [997,] 0.997735 0.00226501
#>  [998,] 0.997735 0.00226501
#>  [999,] 0.997735 0.00226501
#> [1000,] 0.997735 0.00226501

# EAP estimates (not useful for zip class)
fs <- fscores(zi2PL.fit)
head(fs)
#>                F
#> [1,]  0.07355681
#> [2,]  0.24740751
#> [3,]  0.79613389
#> [4,] -0.05207511
#> [5,]  1.15629321
#> [6,] -0.29243367
tail(fs)
#>                 F
#>  [995,] -99.77844
#>  [996,] -99.77844
#>  [997,] -99.77844
#>  [998,] -99.77844
#>  [999,] -99.77844
#> [1000,] -99.77844

########################################
# Zero-inflated graded response model (Magnus and Garnier-Villarreal, 2022)

n <- 1000
nitems <- 20

a <- matrix(rlnorm(20,.2,.3))

# for the graded model, ensure that there is enough space between the intercepts,
# otherwise closer categories will not be selected often (minimum distance of 0.3 here)
diffs <- t(apply(matrix(runif(20*4, .3, 1), 20), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d <- diffs + rnorm(20)

zi_p <- 0.2 # Proportion of people in zero/lowest category class

theta <- rnorm(n, 0, 1)
zeros <- matrix(0, n*zi_p, nitems)
nonzeros <- simdata(a, d, n*(1-zi_p), itemtype = 'graded',
                    Theta = as.matrix(theta[1:(n*(1-zi_p))]))
data <- rbind(nonzeros, zeros)

# intercepts will be labelled as d1 through d4
apply(data, 2, table)
#>   Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> 0    585    560    505    557    634    519    364    599    603     443
#> 1     84    137     73     49     54     87     96     68     64     142
#> 2    162     91     64     41     80    105    117    141    111     105
#> 3     96    100     70     78     38     40     80    101    104     154
#> 4     73    112    288    275    194    249    343     91    118     156
#>   Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18 Item_19
#> 0     558     482     322     324     736     359     508     521     558
#> 1     126      39      61      73      93      76      44     104      77
#> 2     108      87     149      74      52     108      78      64      72
#> 3      94     111     159     113      49     121     115      66      64
#> 4     114     281     309     416      70     336     255     245     229
#>   Item_20
#> 0     420
#> 1      39
#> 2      91
#> 3      37
#> 4     413

# ignoring zero inflation (bad idea)
modGRM <- mirt(data)
coef(modGRM, simplify=TRUE)
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  1.556 -0.623 -1.098 -2.182 -3.262
#> Item_2  2.202 -0.666 -1.585 -2.273 -3.256
#> Item_3  3.069 -0.495 -1.077 -1.582 -2.149
#> Item_4  3.090 -0.932 -1.317 -1.641 -2.281
#> Item_5  1.807 -0.977 -1.308 -1.847 -2.137
#> Item_6  2.111 -0.377 -0.941 -1.631 -1.912
#> Item_7  2.936  0.729 -0.152 -1.050 -1.642
#> Item_8  1.725 -0.741 -1.146 -2.100 -3.118
#> Item_9  2.007 -0.855 -1.259 -2.039 -3.007
#> Item_10 2.075  0.115 -0.819 -1.481 -2.649
#> Item_11 1.673 -0.495 -1.230 -1.943 -2.790
#> Item_12 2.222 -0.146 -0.411 -0.978 -1.723
#> Item_13 2.379  1.097  0.540 -0.556 -1.618
#> Item_14 3.816  1.312  0.370 -0.408 -1.431
#> Item_15 2.625 -2.076 -2.898 -3.489 -4.253
#> Item_16 2.654  0.771  0.109 -0.697 -1.562
#> Item_17 2.954 -0.526 -0.870 -1.464 -2.376
#> Item_18 2.944 -0.621 -1.433 -1.930 -2.464
#> Item_19 2.054 -0.606 -1.082 -1.540 -1.995
#> Item_20 3.332  0.181 -0.186 -0.971 -1.273
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

# Define class with extreme theta but fixed item parameters
#   For GRM in zero-inflated class the intercept values are arbitrary
#   as the model forces the responses all into the first category (hence,
#   spacing arbitrarily set to 1)
ziGRM <- "F = 1-20
          START [MIXTURE_1] = (GROUP, MEAN_1, -100), (GROUP, COV_11, .00001),
                              (1-20, a1, 1.0),
                              (1-20, d1, 2), (1-20, d2, 1), (1-20, d3, 0), (1-20, d4, -1)
          FIXED [MIXTURE_1] = (GROUP, MEAN_1), (GROUP, COV_11),
                              (1-20, a1),
                              (1-20, d1), (1-20, d2), (1-20, d3), (1-20, d4)"

# define custom Theta integration grid that contains extreme theta + normal grid
technical <- list(customTheta = matrix(c(-100, seq(-6,6,length.out=61))))

# fit zero-inflated GRM
ziGRM.fit <- multipleGroup(data, ziGRM, dentype = 'mixture-2', technical=technical)
coef(ziGRM.fit, simplify=TRUE)
#> $MIXTURE_1
#> $items
#>         a1 d1 d2 d3 d4
#> Item_1   1  2  1  0 -1
#> Item_2   1  2  1  0 -1
#> Item_3   1  2  1  0 -1
#> Item_4   1  2  1  0 -1
#> Item_5   1  2  1  0 -1
#> Item_6   1  2  1  0 -1
#> Item_7   1  2  1  0 -1
#> Item_8   1  2  1  0 -1
#> Item_9   1  2  1  0 -1
#> Item_10  1  2  1  0 -1
#> Item_11  1  2  1  0 -1
#> Item_12  1  2  1  0 -1
#> Item_13  1  2  1  0 -1
#> Item_14  1  2  1  0 -1
#> Item_15  1  2  1  0 -1
#> Item_16  1  2  1  0 -1
#> Item_17  1  2  1  0 -1
#> Item_18  1  2  1  0 -1
#> Item_19  1  2  1  0 -1
#> Item_20  1  2  1  0 -1
#> 
#> $means
#>    F 
#> -100 
#> 
#> $cov
#>   F
#> F 0
#> 
#> $class_proportion
#>     pi
#>  0.202
#> 
#> 
#> $MIXTURE_2
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  0.740  0.084 -0.387 -1.451 -2.506
#> Item_2  1.224  0.265 -0.647 -1.325 -2.292
#> Item_3  1.772  0.766  0.185 -0.318 -0.881
#> Item_4  1.809  0.339 -0.047 -0.372 -1.012
#> Item_5  0.955 -0.192 -0.520 -1.052 -1.338
#> Item_6  1.118  0.518 -0.041 -0.720 -0.996
#> Item_7  1.576  1.924  1.042  0.160 -0.418
#> Item_8  0.886  0.018 -0.384 -1.322 -2.321
#> Item_9  1.096  0.002 -0.400 -1.169 -2.121
#> Item_10 1.045  1.006  0.076 -0.571 -1.705
#> Item_11 0.815  0.250 -0.478 -1.176 -2.004
#> Item_12 1.166  0.786  0.522 -0.039 -0.768
#> Item_13 1.098  2.116  1.520  0.436 -0.577
#> Item_14 2.136  2.849  1.900  1.130  0.123
#> Item_15 1.557 -0.998 -1.818 -2.407 -3.166
#> Item_16 1.370  1.864  1.192  0.399 -0.440
#> Item_17 1.702  0.691  0.347 -0.245 -1.151
#> Item_18 1.700  0.592 -0.219 -0.713 -1.244
#> Item_19 1.090  0.268 -0.205 -0.657 -1.104
#> Item_20 1.892  1.537  1.170  0.390  0.091
#> 
#> $means
#> F 
#> 0 
#> 
#> $cov
#>   F
#> F 1
#> 
#> $class_proportion
#>     pi
#>  0.798
#> 
#> 

# classification estimates
pi_hat <- fscores(ziGRM.fit, method = 'classify')
head(pi_hat)
#>            CLASS_1 CLASS_2
#> [1,] 5.668694e-209       1
#> [2,] 1.809340e-243       1
#> [3,] 3.567147e-124       1
#> [4,]  5.104492e-16       1
#> [5,] 2.940681e-247       1
#> [6,]  4.786516e-87       1
tail(pi_hat)
#>           CLASS_1      CLASS_2
#>  [995,] 0.9995295 0.0004705166
#>  [996,] 0.9995295 0.0004705166
#>  [997,] 0.9995295 0.0004705166
#>  [998,] 0.9995295 0.0004705166
#>  [999,] 0.9995295 0.0004705166
#> [1000,] 0.9995295 0.0004705166

# EAP estimates (not useful for zip class)
fs <- fscores(ziGRM.fit)
head(fs)
#>               F
#> [1,]  0.3893953
#> [2,]  0.2234401
#> [3,] -0.8048590
#> [4,] -2.2195224
#> [5,]  1.0361290
#> [6,] -1.2933759
tail(fs)
#>                 F
#>  [995,] -99.95414
#>  [996,] -99.95414
#>  [997,] -99.95414
#>  [998,] -99.95414
#>  [999,] -99.95414
#> [1000,] -99.95414

# }
```
