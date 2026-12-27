# Simultaneous item bias test (SIBTEST)

Tests for differential functioning of items (DIF), bundles of items
(DBF), or whole tests (DTF) between two or more groups, without fitting
an IRT model. People from each group are matched on their total score
from a set of items assumed to be free of DIF, and their scores on the
suspected items are then compared. This approach is intended for
unidimensional tests, and supports dichotomous and polytomous items.

## Usage

``` r
SIBTEST(
  dat,
  group,
  suspect_set,
  match_set,
  focal_name = unique(group)[2],
  guess_correction = 0,
  Jmin = 5,
  na.rm = FALSE,
  randomize = FALSE,
  C = cbind(1, -diag(length(unique(group)) - 1L)),
  pairwise = FALSE,
  DIF = FALSE,
  p.adjust.method = "none",
  permute = 1000,
  pk_focal = FALSE,
  correction = TRUE,
  remove_cross = FALSE,
  details = FALSE,
  plot = "none",
  ...
)
```

## Arguments

- dat:

  integer-based dataset to be tested, containing dichotomous or
  polytomous responses

- group:

  a (factor) vector indicating group membership with the same length as
  the number of rows in `dat`

- suspect_set:

  an integer vector (or a character vector of item names) indicating
  which items to inspect with SIBTEST. Including only one value will
  perform a DIF test, while including more than one will perform a
  simultaneous bundle test (DBF); including all non-matched items will
  perform DTF. If missing, a simultaneous test using all the items not
  listed in match_set will be used (i.e., DTF)

- match_set:

  an integer vector (or a character vector of item names) indicating
  which items are used to match the groups. These should be free of DIF,
  and are analogous to 'anchor' items in the likelihood method to locate
  DIF. If missing, all items other than the items found in the
  `suspect_set` will be used

- focal_name:

  name of the focal group; e.g., `'focal'`. If not specified then one
  will be selected automatically using `unique(group)[2]`. For
  `pairwise` comparisons the second group in the name of each comparison
  is used, unless `focal_name` is one of the two groups

- guess_correction:

  a vector of numbers from 0 to 1 indicating how much to correct the
  items for guessing. Its length should be the same as `ncol(dat)`

- Jmin:

  the minimum number of observations required in each group at a given
  matched score. Scores with fewer observations are not used

- na.rm:

  logical; remove rows in `dat` with any missing values? If `TRUE`, rows
  with missing data will be removed, as well as the corresponding
  elements in the `group` input

- randomize:

  logical; perform the crossing test using Li and Stout's (1996)
  permutation approach? Default is `FALSE`, which uses the mixed degrees
  of freedom method suggested by Chalmers (2018)

- C:

  a contrast matrix defining which groups are compared when there are
  more than two groups. Each column corresponds to a group, in the order
  of `unique(group)`, and each row to a comparison. The default compares
  the first group with each of the other groups

- pairwise:

  logical; perform pairwise comparisons in multi-group applications?

- DIF:

  logical; should the elements in `suspect_set` be tested one at a time
  for DIF? If so, all other items are treated as part of the `match_set`
  unless this input is provided explicitly. Default is `FALSE` to allow
  DBF and DTF tests

- p.adjust.method:

  how to adjust the p-values for multiple testing (see the `method`
  input in [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html)) when
  studying more than two groups. Default does not adjust the p-values

- permute:

  number of permutations to perform when `randomize = TRUE`. Default is
  1000

- pk_focal:

  logical; weight the matched scores by the focal group instead of the
  total sample? Default is FALSE as per Shealy and Stout's
  recommendation

- correction:

  logical; correct for differences between the groups on the latent
  trait, using Shealy and Stout's regression technique? Default is
  `TRUE`

- remove_cross:

  logical; remove the scores around the estimated crossing location? If
  TRUE this reflects the CSIBTEST definition of Li and Stout (1996); if
  FALSE, this reflects the version of CSIBTEST used by Chalmers (2018).
  Only applicable in two-group settings (in multi-group this is fixed to
  FALSE)

- details:

  logical; return a data.frame containing the details required to
  compute SIBTEST?

- plot:

  a character input indicating the type of plot to construct. Options
  are `'none'` (default), `'observed'` for the (corrected) suspected
  item scores in each group against the matched scores, `'weights'` for
  the proportion of observations at each matched score, `'difference'`
  for the difference between the groups at each matched score, and
  `'wdifference'` for these differences multiplied by the respective
  weights. The values in the last plot sum to the beta coefficient for
  SIBTEST

- ...:

  additional plotting arguments to be passed

## Value

a `data.frame` containing the SIBTEST results. The `beta` coefficients
estimate the size of the bias. For (G)CSIBTEST these are reported as
absolute values, reflecting the sum of the differences on both sides of
the estimated crossing location

## Details

SIBTEST is similar to the Mantel-Haenszel approach for detecting DIF,
but includes a correction (based on the reliability of the matching
scores) for groups that differ on the latent trait. Two types of bias
are evaluated. The standard SIBTEST detects bias that consistently
favors one group, while the crossing version (CSIBTEST) detects bias
that favors one group at lower scores and the other group at higher
scores. The latter is tested using the approach described by Chalmers
(2018) or the permutation method by Li and Stout (1996).

For more than two groups, the generalized versions (GSIBTEST and
GCSIBTEST) proposed by Chalmers and Zheng (2023) are used, which test
all groups jointly. Specific comparisons between the groups can be
defined with the contrast matrix `C`.

## References

Chalmers, R. P. (2018). Improving the Crossing-SIBTEST statistic for
detecting non-uniform DIF. *Psychometrika, 83*, 2, 376-386.

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P. & Zheng, G. (2023). Multi-group Generalizations of
SIBTEST and Crossing-SIBTEST. *Applied Measurement in Education, 36*(2),
171-191,
[doi:10.1080/08957347.2023.2201703](https://doi.org/10.1080/08957347.2023.2201703)
.

Chang, H. H., Mazzeo, J. & Roussos, L. (1996). DIF for Polytomously
Scored Items: An Adaptation of the SIBTEST Procedure. *Journal of
Educational Measurement, 33*, 333-353.

Li, H.-H. & Stout, W. (1996). A new procedure for detection of crossing
DIF. *Psychometrika, 61*, 647-677.

Shealy, R. & Stout, W. (1993). A model-based standardization approach
that separates true bias/DIF from group ability differences and detect
test bias/DTF as well as item bias/DIF. *Psychometrika, 58*, 159-194.

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

set.seed(1234)
n <- 30
N <- 500
a <- matrix(1, n)
d <- matrix(rnorm(n), n)
group <- c(rep('reference', N), rep('focal', N*2))

## -------------
# groups completely equal
dat1 <- simdata(a, d, N, itemtype = 'dich')
dat2 <- simdata(a, d, N*2, itemtype = 'dich')
dat <- rbind(dat1, dat2)

# DIF (all other items as anchors)
SIBTEST(dat, group, suspect_set = 6)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.029 0.027 1.165  1  0.28
#> CSIBTEST       focal            29             1  0.030    NA 1.319  2 0.517

# Some plots depicting the above tests
SIBTEST(dat, group, suspect_set = 6, plot = 'observed')

SIBTEST(dat, group, suspect_set = 6, plot = 'weights')

SIBTEST(dat, group, suspect_set = 6, plot = 'wdifference')


# Include CSIBTEST with randomization method
SIBTEST(dat, group, suspect_set = 6, randomize = TRUE)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.029 0.027 1.165  1  0.28
#> CSIBTEST       focal            29             1  0.030 0.027          0.275

# remove crossing-location (identical to Li and Stout 1996 definition of CSIBTEST)
SIBTEST(dat, group, suspect_set = 6, randomize = TRUE, remove_cross=TRUE)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.029 0.027 1.165  1  0.28
#> CSIBTEST       focal            29             1  0.031 0.026          0.217

# DIF (specific anchors)
SIBTEST(dat, group, match_set = 1:5, suspect_set = 6)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.010 0.028  0.12  1  0.73
#> CSIBTEST       focal             5             1  0.011    NA 0.225  2 0.894
SIBTEST(dat, group, match_set = 1:5, suspect_set = 6, randomize=TRUE)
#>          focal_group n_matched_set n_suspect_set   beta    SE   X2 df    p
#> SIBTEST        focal             5             1 -0.010 0.028 0.12  1 0.73
#> CSIBTEST       focal             5             1  0.011 0.028            1

# DBF (all and specific anchors, respectively)
SIBTEST(dat, group, suspect_set = 11:30)
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal            10            20 0.329 0.162 4.153  1 0.042
#> CSIBTEST       focal            10            20 0.329    NA 4.153  1 0.042
SIBTEST(dat, group, match_set = 1:5, suspect_set = 11:30)
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal             5            20 0.524 0.194 7.293  1 0.007
#> CSIBTEST       focal             5            20 0.524    NA 7.293  1 0.007

# DTF
SIBTEST(dat, group, suspect_set = 11:30)
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal            10            20 0.329 0.162 4.153  1 0.042
#> CSIBTEST       focal            10            20 0.329    NA 4.153  1 0.042
SIBTEST(dat, group, match_set = 1:10) #equivalent
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal            10            20 0.329 0.162 4.153  1 0.042
#> CSIBTEST       focal            10            20 0.329    NA 4.153  1 0.042

# different hyper pars
dat1 <- simdata(a, d, N, itemtype = 'dich')
dat2 <- simdata(a, d, N*2, itemtype = 'dich', mu = .5, sigma = matrix(1.5))
dat <- rbind(dat1, dat2)
SIBTEST(dat, group, 6:30)
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST        focal             5            25 -0.024 0.26 0.009  1 0.925
#> CSIBTEST       focal             5            25  0.207   NA 0.632  2 0.729
SIBTEST(dat, group, 11:30)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            10            20 -0.108 0.179 0.367  1 0.544
#> CSIBTEST       focal            10            20  0.216    NA 2.932  2 0.231

# DIF testing with anchors 1 through 5
SIBTEST(dat, group, 6, match_set = 1:5)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.025 0.028 0.766  1 0.381
#> CSIBTEST       focal             5             1  0.025    NA 0.766  1 0.381
SIBTEST(dat, group, 7, match_set = 1:5)
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal             5             1 0.023 0.029 0.631  1 0.427
#> CSIBTEST       focal             5             1 0.058    NA 4.029  2 0.133
SIBTEST(dat, group, 8, match_set = 1:5)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.014 0.028 0.239  1 0.625
#> CSIBTEST       focal             5             1  0.018    NA 0.391  2 0.822

# DIF testing with all other items as anchors
SIBTEST(dat, group, 6)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.024 0.028 0.727  1 0.394
#> CSIBTEST       focal            29             1  0.024    NA 0.727  1 0.394
SIBTEST(dat, group, 7)
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal            29             1 0.035 0.028 1.545  1 0.214
#> CSIBTEST       focal            29             1 0.035    NA 1.545  1 0.214
SIBTEST(dat, group, 8)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.005 0.027 0.028  1 0.866
#> CSIBTEST       focal            29             1  0.009    NA 0.226  2 0.893

## -------------
## systematic differing slopes and intercepts (clear DTF)
dat1 <- simdata(a, d, N, itemtype = 'dich')
dat2 <- simdata(a + c(numeric(15), rnorm(n-15, 1, .25)), d + c(numeric(15), rnorm(n-15, 1, 1)),
  N*2, itemtype = 'dich')
dat <- rbind(dat1, dat2)
SIBTEST(dat, group, 6:30)
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5            25 -3.444 0.261 174.381  1 0
#> CSIBTEST       focal             5            25  3.444    NA 174.381  1 0
SIBTEST(dat, group, 11:30)
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal            10            20 -3.105 0.171 330.907  1 0
#> CSIBTEST       focal            10            20  3.105    NA 330.907  1 0

# Some plots depicting the above tests
SIBTEST(dat, group, suspect_set = 11:30, plot = 'observed')

SIBTEST(dat, group, suspect_set = 11:30, plot = 'weights')

SIBTEST(dat, group, suspect_set = 11:30, plot = 'wdifference')


# DIF testing using valid anchors
SIBTEST(dat, group, suspect_set = 6, match_set = 1:5)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.024 0.028 0.763  1 0.382
#> CSIBTEST       focal             5             1  0.024    NA 0.763  1 0.382
SIBTEST(dat, group, suspect_set = 7, match_set = 1:5)
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.003 0.028 0.015  1 0.902
#> CSIBTEST       focal             5             1  0.026    NA 0.875  2 0.646
SIBTEST(dat, group, suspect_set = 30, match_set = 1:5)
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal             5             1 0.093 0.024 14.535  1 0
#> CSIBTEST       focal             5             1 0.093    NA 14.535  1 0

# test DIF using specific match_set
SIBTEST(dat, group, suspect_set = 6:30, match_set = 1:5, DIF=TRUE)
#> $Item_6
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.024 0.028 0.763  1 0.382
#> CSIBTEST       focal             5             1  0.024    NA 0.763  1 0.382
#> 
#> $Item_7
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.003 0.028 0.015  1 0.902
#> CSIBTEST       focal             5             1  0.026    NA 0.875  2 0.646
#> 
#> $Item_8
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.020 0.028 0.519  1 0.471
#> CSIBTEST       focal             5             1  0.031    NA 1.251  2 0.535
#> 
#> $Item_9
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.031 0.027 1.262  1 0.261
#> CSIBTEST       focal             5             1  0.031    NA 1.262  1 0.261
#> 
#> $Item_10
#>          focal_group n_matched_set n_suspect_set   beta    SE   X2 df    p
#> SIBTEST        focal             5             1 -0.023 0.027 0.77  1 0.38
#> CSIBTEST       focal             5             1  0.023    NA 0.77  1 0.38
#> 
#> $Item_11
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.007 0.028 0.056  1 0.813
#> CSIBTEST       focal             5             1  0.002    NA 0.068  2 0.967
#> 
#> $Item_12
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal             5             1 0.056 0.027 4.442  1 0.035
#> CSIBTEST       focal             5             1 0.056    NA 4.442  1 0.035
#> 
#> $Item_13
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.015 0.027 0.327  1 0.567
#> CSIBTEST       focal             5             1  0.022    NA 0.657  2  0.72
#> 
#> $Item_14
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.007 0.028 0.055  1 0.815
#> CSIBTEST       focal             5             1  0.025    NA 0.855  2 0.652
#> 
#> $Item_15
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal             5             1 0.032 0.026 1.567  1 0.211
#> CSIBTEST       focal             5             1 0.062    NA 6.459  2  0.04
#> 
#> $Item_16
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal             5             1 -0.207 0.027 57.391  1 0
#> CSIBTEST       focal             5             1  0.207    NA 57.391  1 0
#> 
#> $Item_17
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5             1 -0.382 0.026 213.148  1 0
#> CSIBTEST       focal             5             1  0.382    NA 213.148  1 0
#> 
#> $Item_18
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5             1 -0.421 0.026 267.264  1 0
#> CSIBTEST       focal             5             1  0.421    NA 267.264  1 0
#> 
#> $Item_19
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5             1 -0.303 0.027 126.866  1 0
#> CSIBTEST       focal             5             1  0.303    NA 126.866  1 0
#> 
#> $Item_20
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal             5             1 -0.048 0.016 8.588  1 0.003
#> CSIBTEST       focal             5             1  0.048    NA 8.588  1 0.003
#> 
#> $Item_21
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df     p
#> SIBTEST        focal             5             1 -0.062 0.028  4.885  1 0.027
#> CSIBTEST       focal             5             1  0.091    NA 10.866  2 0.004
#> 
#> $Item_22
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5             1 -0.357 0.027 177.687  1 0
#> CSIBTEST       focal             5             1  0.357    NA 177.687  1 0
#> 
#> $Item_23
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal             5             1 -0.325 0.027 145.33  1 0
#> CSIBTEST       focal             5             1  0.325    NA 145.33  1 0
#> 
#> $Item_24
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5             1 -0.254 0.025 100.408  1 0
#> CSIBTEST       focal             5             1  0.254    NA 100.408  1 0
#> 
#> $Item_25
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal             5             1 -0.149 0.027 29.682  1 0
#> CSIBTEST       focal             5             1  0.149    NA 29.682  1 0
#> 
#> $Item_26
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal             5             1 -0.365 0.025 215.902  1 0
#> CSIBTEST       focal             5             1  0.365    NA 215.902  1 0
#> 
#> $Item_27
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal             5             1 -0.135 0.026 26.298  1 0
#> CSIBTEST       focal             5             1  0.135    NA 26.298  1 0
#> 
#> $Item_28
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal             5             1 -0.198 0.027 54.085  1 0
#> CSIBTEST       focal             5             1  0.198    NA 54.085  1 0
#> 
#> $Item_29
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df p
#> SIBTEST        focal             5             1 -0.291 0.027 117.7  1 0
#> CSIBTEST       focal             5             1  0.291    NA 117.7  1 0
#> 
#> $Item_30
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal             5             1 0.093 0.024 14.535  1 0
#> CSIBTEST       focal             5             1 0.093    NA 14.535  1 0
#> 

# test DIF using all-other-as-anchors method (not typically recommended)
SIBTEST(dat, group, suspect_set = 1:30, DIF=TRUE)
#> $Item_1
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df     p
#> SIBTEST        focal            29             1 0.094 0.026 13.187  1     0
#> CSIBTEST       focal            29             1 0.093    NA 13.204  2 0.001
#> 
#> $Item_2
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal            29             1 0.086 0.028 9.361  1 0.002
#> CSIBTEST       focal            29             1 0.086    NA 9.361  1 0.002
#> 
#> $Item_3
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.113 0.027 17.461  1 0
#> CSIBTEST       focal            29             1 0.113    NA 17.461  1 0
#> 
#> $Item_4
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df    p
#> SIBTEST        focal            29             1 0.068 0.026 6.648  1 0.01
#> CSIBTEST       focal            29             1 0.068    NA 6.648  1 0.01
#> 
#> $Item_5
#>          focal_group n_matched_set n_suspect_set beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.13 0.028 21.085  1 0
#> CSIBTEST       focal            29             1 0.13    NA 21.085  1 0
#> 
#> $Item_6
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.097 0.026 13.887  1 0
#> CSIBTEST       focal            29             1 0.097    NA 13.887  1 0
#> 
#> $Item_7
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.128 0.027 22.018  1 0
#> CSIBTEST       focal            29             1 0.128    NA 22.018  1 0
#> 
#> $Item_8
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST        focal            29             1 0.085 0.028 9.316  1 0.002
#> CSIBTEST       focal            29             1 0.085    NA 9.316  1 0.002
#> 
#> $Item_9
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.127 0.029 19.629  1 0
#> CSIBTEST       focal            29             1 0.127    NA 19.629  1 0
#> 
#> $Item_10
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.106 0.027 15.782  1 0
#> CSIBTEST       focal            29             1 0.106    NA 15.782  1 0
#> 
#> $Item_11
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.124 0.027 20.884  1 0
#> CSIBTEST       focal            29             1 0.124    NA 20.884  1 0
#> 
#> $Item_12
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.183 0.026 48.118  1 0
#> CSIBTEST       focal            29             1 0.183    NA 48.118  1 0
#> 
#> $Item_13
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df p
#> SIBTEST        focal            29             1 0.123 0.027 20.82  1 0
#> CSIBTEST       focal            29             1 0.123    NA 20.82  1 0
#> 
#> $Item_14
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.108 0.028 14.556  1 0
#> CSIBTEST       focal            29             1 0.108    NA 14.556  1 0
#> 
#> $Item_15
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.101 0.025 16.584  1 0
#> CSIBTEST       focal            29             1 0.101    NA 16.584  1 0
#> 
#> $Item_16
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df     p
#> SIBTEST        focal            29             1 -0.085 0.026 10.547  1 0.001
#> CSIBTEST       focal            29             1  0.085    NA 10.547  1 0.001
#> 
#> $Item_17
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.27 0.027 102.23  1 0
#> CSIBTEST       focal            29             1  0.27    NA 102.23  1 0
#> 
#> $Item_18
#>          focal_group n_matched_set n_suspect_set   beta    SE      X2 df p
#> SIBTEST        focal            29             1 -0.319 0.028 131.585  1 0
#> CSIBTEST       focal            29             1  0.319    NA 131.585  1 0
#> 
#> $Item_19
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.15 0.027 31.286  1 0
#> CSIBTEST       focal            29             1  0.15    NA 31.286  1 0
#> 
#> $Item_20
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.026 0.024 1.234  1 0.267
#> CSIBTEST       focal            29             1  0.026    NA 1.234  1 0.267
#> 
#> $Item_21
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df p
#> SIBTEST        focal            29             1 0.112 0.027 17.489  1 0
#> CSIBTEST       focal            29             1 0.136    NA  27.01  2 0
#> 
#> $Item_22
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.242 0.027 80.928  1 0
#> CSIBTEST       focal            29             1  0.242    NA 80.928  1 0
#> 
#> $Item_23
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.189 0.027 50.655  1 0
#> CSIBTEST       focal            29             1  0.189    NA 50.655  1 0
#> 
#> $Item_24
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.198 0.027 54.345  1 0
#> CSIBTEST       focal            29             1  0.198    NA 54.345  1 0
#> 
#> $Item_25
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.010 0.028 0.131  1 0.717
#> CSIBTEST       focal            29             1  0.014    NA 0.273  2 0.873
#> 
#> $Item_26
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.247 0.028 76.663  1 0
#> CSIBTEST       focal            29             1  0.247    NA 76.663  1 0
#> 
#> $Item_27
#>          focal_group n_matched_set n_suspect_set   beta    SE   X2 df     p
#> SIBTEST        focal            29             1 -0.036 0.026 1.98  1 0.159
#> CSIBTEST       focal            29             1  0.036    NA 1.98  1 0.159
#> 
#> $Item_28
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST        focal            29             1 -0.046 0.029 2.633  1 0.105
#> CSIBTEST       focal            29             1  0.063    NA 4.897  2 0.086
#> 
#> $Item_29
#>          focal_group n_matched_set n_suspect_set   beta    SE     X2 df p
#> SIBTEST        focal            29             1 -0.199 0.026 58.738  1 0
#> CSIBTEST       focal            29             1  0.199    NA 58.738  1 0
#> 
#> $Item_30
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df p
#> SIBTEST        focal            29             1 0.228 0.03 59.32  1 0
#> CSIBTEST       focal            29             1 0.228   NA 59.32  1 0
#> 

# randomization method is fairly poor when smaller matched-set used
SIBTEST(dat, group, suspect_set = 30, match_set = 1:5, randomize=TRUE)
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df     p
#> SIBTEST        focal             5             1 0.093 0.024 14.535  1     0
#> CSIBTEST       focal             5             1 0.093 0.024           0.362
SIBTEST(dat, group, suspect_set = 30, randomize=TRUE)
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df p
#> SIBTEST        focal            29             1 0.228 0.03 59.32  1 0
#> CSIBTEST       focal            29             1 0.228 0.03          0

## ----------------------------------
# three group SIBTEST test
set.seed(1234)
n <- 30
N <- 1000
a <- matrix(1, n)
d <- matrix(rnorm(n), n)
group <- c(rep('group1', N), rep('group2', N), rep('group3', N))

# groups completely equal
dat1 <- simdata(a, d, N, itemtype = 'dich')
dat2 <- simdata(a, d, N, itemtype = 'dich')
dat3 <- simdata(a, d, N, itemtype = 'dich')
dat <- rbind(dat1, dat2, dat3)

# omnibus test using effects-coding contrast matrix (default)
SIBTEST(dat, group, suspect_set = 6)
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.008  0.010 0.264  2 0.876
#> GCSIBTEST            29             1  0.017  0.023 1.364         
SIBTEST(dat, group, suspect_set = 6, randomize=TRUE)
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.008  0.010 0.264  2 0.876
#> GCSIBTEST            29             1  0.017  0.023 1.364    0.676

# explicit contrasts
SIBTEST(dat, group, suspect_set = 6, randomize=TRUE,
        C = matrix(c(1,-1,0), 1))
#>           n_matched_set n_suspect_set  beta    X2 df     p
#> GSIBTEST             29             1 0.010 0.227  1 0.634
#> GCSIBTEST            29             1 0.017 0.694    0.544

# test all items for DIF
SIBTEST(dat, group, suspect_set = 1:ncol(dat), DIF=TRUE)
#> $Item_1
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.010  0.019 0.918  2 0.632
#> GCSIBTEST            29             1  0.008  0.019 0.923         
#> 
#> $Item_2
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.006 -0.025 1.544  2 0.462
#> GCSIBTEST            29             1  0.015  0.047 5.087         
#> 
#> $Item_3
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.002 -0.014 0.673  2 0.714
#> GCSIBTEST            29             1  0.038  0.031 3.856         
#> 
#> $Item_4
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.028 -0.016 3.145  2 0.208
#> GCSIBTEST            29             1  0.033  0.027 5.284         
#> 
#> $Item_5
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df     p
#> GSIBTEST             29             1  0.067  0.009 11.977  2 0.003
#> GCSIBTEST            29             1  0.067  0.042 10.353         
#> 
#> $Item_6
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.008  0.010 0.264  2 0.876
#> GCSIBTEST            29             1  0.017  0.023 1.364         
#> 
#> $Item_7
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1   0.02  0.027 1.805  2 0.405
#> GCSIBTEST            29             1   0.02  0.027 1.805         
#> 
#> $Item_8
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.009 -0.016 1.502  2 0.472
#> GCSIBTEST            29             1  0.020  0.018 1.171         
#> 
#> $Item_9
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.000  0.019  1.22  2 0.543
#> GCSIBTEST            29             1  0.012  0.015 1.706         
#> 
#> $Item_10
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.007 -0.008 0.596  2 0.742
#> GCSIBTEST            29             1  0.006  0.038 4.281         
#> 
#> $Item_11
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.038 -0.002 4.282  2 0.118
#> GCSIBTEST            29             1  0.038  0.001 4.554         
#> 
#> $Item_12
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df   p
#> GSIBTEST             29             1   0.03   0.00 3.218  2 0.2
#> GCSIBTEST            29             1   0.03   0.02  2.44       
#> 
#> $Item_13
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.034  0.017 2.924  2 0.232
#> GCSIBTEST            29             1  0.030  0.017 5.712         
#> 
#> $Item_14
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.012 -0.001 0.478  2 0.787
#> GCSIBTEST            29             1  0.045  0.001 6.047         
#> 
#> $Item_15
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.028  0.027 2.449  2 0.294
#> GCSIBTEST            29             1  0.041  0.035 4.786         
#> 
#> $Item_16
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  -0.02 -0.022  1.28  2 0.527
#> GCSIBTEST            29             1   0.02  0.023 1.365         
#> 
#> $Item_17
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.016 -0.008 0.601  2 0.741
#> GCSIBTEST            29             1  0.015  0.054 12.04         
#> 
#> $Item_18
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.027 -0.030 2.765  2 0.251
#> GCSIBTEST            29             1  0.039  0.039 5.301         
#> 
#> $Item_19
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.019  0.025 4.991  2 0.082
#> GCSIBTEST            29             1  0.019  0.025 1.745         
#> 
#> $Item_20
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.007  0.026 5.116  2 0.077
#> GCSIBTEST            29             1  0.001  0.026 3.862         
#> 
#> $Item_21
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df    p
#> GSIBTEST             29             1   0.02 -0.016 2.855  2 0.24
#> GCSIBTEST            29             1   0.02  0.027 1.741        
#> 
#> $Item_22
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.023 -0.015 3.167  2 0.205
#> GCSIBTEST            29             1  0.041  0.005 4.373         
#> 
#> $Item_23
#>           n_matched_set n_suspect_set beta_1 beta_2   X2 df     p
#> GSIBTEST             29             1 -0.012 -0.031 2.32  2 0.313
#> GCSIBTEST            29             1  0.035  0.031 9.96         
#> 
#> $Item_24
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.029  0.038  3.57  2 0.168
#> GCSIBTEST            29             1  0.029  0.038 9.925         
#> 
#> $Item_25
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.012  0.000 0.479  2 0.787
#> GCSIBTEST            29             1  0.012  0.007 0.354         
#> 
#> $Item_26
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.004  0.006  0.12  2 0.942
#> GCSIBTEST            29             1  0.008  0.026 2.196         
#> 
#> $Item_27
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1  0.003  0.020 1.113  2 0.573
#> GCSIBTEST            29             1  0.054  0.014 7.741         
#> 
#> $Item_28
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df   p
#> GSIBTEST             29             1  -0.04 -0.008  4.599  2 0.1
#> GCSIBTEST            29             1   0.04  0.028 11.829       
#> 
#> $Item_29
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.044 -0.016 4.383  2 0.112
#> GCSIBTEST            29             1  0.044  0.032 4.626         
#> 
#> $Item_30
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             29             1 -0.024 -0.006 1.555  2 0.459
#> GCSIBTEST            29             1  0.024  0.019  1.68         
#> 
SIBTEST(dat, group, suspect_set = 16:ncol(dat), DIF=TRUE,
        match_set = 1:15) # specific anchors
#> $Item_16
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df    p
#> GSIBTEST             15             1 -0.028 -0.022 1.989  2 0.37
#> GCSIBTEST            15             1  0.028  0.020  5.36        
#> 
#> $Item_17
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.022 -0.011 1.093  2 0.579
#> GCSIBTEST            15             1  0.022  0.043 9.799         
#> 
#> $Item_18
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df    p
#> GSIBTEST             15             1 -0.040 -0.033 4.813  2 0.09
#> GCSIBTEST            15             1  0.039  0.033 4.765        
#> 
#> $Item_19
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1  -0.03  0.018 5.712  2 0.057
#> GCSIBTEST            15             1   0.03  0.022  6.66         
#> 
#> $Item_20
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.010  0.026 5.948  2 0.051
#> GCSIBTEST            15             1  0.018  0.026 8.936         
#> 
#> $Item_21
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1  0.005 -0.021 1.666  2 0.435
#> GCSIBTEST            15             1  0.029  0.021 2.011         
#> 
#> $Item_22
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1  0.007 -0.020 1.714  2 0.424
#> GCSIBTEST            15             1  0.043  0.014 4.505         
#> 
#> $Item_23
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.016 -0.027 1.796  2 0.407
#> GCSIBTEST            15             1  0.024  0.036 8.437         
#> 
#> $Item_24
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1  0.021  0.037 3.176  2 0.204
#> GCSIBTEST            15             1  0.029  0.037 9.931         
#> 
#> $Item_25
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.028 -0.012 1.859  2 0.395
#> GCSIBTEST            15             1  0.034  0.012 5.181         
#> 
#> $Item_26
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.006  0.004 0.285  2 0.867
#> GCSIBTEST            15             1  0.025  0.021 2.166         
#> 
#> $Item_27
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.007  0.019 1.655  2 0.437
#> GCSIBTEST            15             1  0.038  0.020 3.341         
#> 
#> $Item_28
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df     p
#> GSIBTEST             15             1 -0.045 -0.013  5.538  2 0.063
#> GCSIBTEST            15             1  0.045  0.045 20.312         
#> 
#> $Item_29
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.052 -0.018 6.201  2 0.045
#> GCSIBTEST            15             1  0.052  0.039 6.517         
#> 
#> $Item_30
#>           n_matched_set n_suspect_set beta_1 beta_2    X2 df     p
#> GSIBTEST             15             1 -0.031 -0.006 2.651  2 0.266
#> GCSIBTEST            15             1  0.037  0.020 3.458         
#> 

# post-hoc between two groups only
pick <- group %in% c('group1', 'group2')
SIBTEST(subset(dat, pick), group[pick], suspect_set = 1:ncol(dat), DIF=TRUE)
#> $Item_1
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.011 0.02 0.308  1 0.579
#> CSIBTEST      group2            29             1 0.009   NA  0.33  2 0.848
#> 
#> $Item_2
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.004 0.021 0.035  1 0.851
#> CSIBTEST      group2            29             1  0.014    NA 0.464  2 0.793
#> 
#> $Item_3
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.007 0.021 0.101  1  0.75
#> CSIBTEST      group2            29             1 0.039    NA 3.451  2 0.178
#> 
#> $Item_4
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.026 0.015 2.916  1 0.088
#> CSIBTEST      group2            29             1  0.032    NA  4.27  2 0.118
#> 
#> $Item_5
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df     p
#> SIBTEST       group2            29             1 0.068 0.021 10.371  1 0.001
#> CSIBTEST      group2            29             1 0.068    NA 10.371  1 0.001
#> 
#> $Item_6
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.012 0.021 0.324  1 0.569
#> CSIBTEST      group2            29             1 0.017    NA   0.8  2  0.67
#> 
#> $Item_7
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.021 0.021 1.001  1 0.317
#> CSIBTEST      group2            29             1 0.021    NA 1.001  1 0.317
#> 
#> $Item_8
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.011 0.02 0.298  1 0.585
#> CSIBTEST      group2            29             1 0.018   NA 0.923  2  0.63
#> 
#> $Item_9
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.001 0.02 0.005  1 0.946
#> CSIBTEST      group2            29             1  0.012   NA 0.358  2 0.836
#> 
#> $Item_10
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.008 0.02 0.148  1   0.7
#> CSIBTEST      group2            29             1 0.005   NA 0.171  2 0.918
#> 
#> $Item_11
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df    p
#> SIBTEST       group2            29             1 -0.039 0.021 3.532  1 0.06
#> CSIBTEST      group2            29             1  0.039    NA 3.532  1 0.06
#> 
#> $Item_12
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.031 0.019 2.565  1 0.109
#> CSIBTEST      group2            29             1 0.031    NA 2.565  1 0.109
#> 
#> $Item_13
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.034 0.02  2.95  1 0.086
#> CSIBTEST      group2            29             1 0.034   NA 2.994  2 0.224
#> 
#> $Item_14
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.008 0.022 0.126  1 0.722
#> CSIBTEST      group2            29             1 0.043    NA 4.027  2 0.134
#> 
#> $Item_15
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.028 0.02 1.887  1 0.169
#> CSIBTEST      group2            29             1 0.042   NA 4.421  2  0.11
#> 
#> $Item_16
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.02 0.021 0.909  1 0.341
#> CSIBTEST      group2            29             1  0.02    NA 0.909  1 0.341
#> 
#> $Item_17
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.017 0.021 0.683  1 0.409
#> CSIBTEST      group2            29             1  0.014    NA 0.691  2 0.708
#> 
#> $Item_18
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.025 0.02 1.635  1 0.201
#> CSIBTEST      group2            29             1  0.038   NA 3.666  2  0.16
#> 
#> $Item_19
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.019 0.02 0.881  1 0.348
#> CSIBTEST      group2            29             1  0.019   NA 0.881  1 0.348
#> 
#> $Item_20
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.002 0.017  0.01  1 0.922
#> CSIBTEST      group2            29             1 0.008    NA 0.547  2 0.761
#> 
#> $Item_21
#>          focal_group n_matched_set n_suspect_set beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.02 0.021 0.892  1 0.345
#> CSIBTEST      group2            29             1 0.02    NA 0.892  1 0.345
#> 
#> $Item_22
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.023 0.021 1.228  1 0.268
#> CSIBTEST      group2            29             1 0.039    NA 3.405  2 0.182
#> 
#> $Item_23
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.012 0.021 0.327  1 0.567
#> CSIBTEST      group2            29             1  0.033    NA 3.177  2 0.204
#> 
#> $Item_24
#>          focal_group n_matched_set n_suspect_set beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.03 0.021 1.929  1 0.165
#> CSIBTEST      group2            29             1 0.03    NA 1.929  1 0.165
#> 
#> $Item_25
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.011 0.021 0.264  1 0.607
#> CSIBTEST      group2            29             1  0.011    NA 0.264  1 0.607
#> 
#> $Item_26
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.002 0.018 0.008  1 0.928
#> CSIBTEST      group2            29             1 0.008    NA 0.174  2 0.917
#> 
#> $Item_27
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.010 0.021 0.198  1 0.656
#> CSIBTEST      group2            29             1 0.054    NA 6.349  2 0.042
#> 
#> $Item_28
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.044 0.02 4.763  1 0.029
#> CSIBTEST      group2            29             1  0.044   NA 4.763  1 0.029
#> 
#> $Item_29
#>          focal_group n_matched_set n_suspect_set   beta    SE   X2 df     p
#> SIBTEST       group2            29             1 -0.045 0.021 4.63  1 0.031
#> CSIBTEST      group2            29             1  0.045    NA 4.63  1 0.031
#> 
#> $Item_30
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.032 0.021 2.494  1 0.114
#> CSIBTEST      group2            29             1  0.037    NA 3.784  2 0.151
#> 

# post-hoc pairwise comparison for all groups
SIBTEST(dat, group, suspect_set = 1:ncol(dat), DIF=TRUE, pairwise = TRUE)
#> $group1_group2
#> $group1_group2$Item_1
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.011 0.02 0.308  1 0.579
#> CSIBTEST      group2            29             1 0.009   NA  0.33  2 0.848
#> 
#> $group1_group2$Item_2
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.004 0.021 0.035  1 0.851
#> CSIBTEST      group2            29             1  0.014    NA 0.464  2 0.793
#> 
#> $group1_group2$Item_3
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.007 0.021 0.101  1  0.75
#> CSIBTEST      group2            29             1 0.039    NA 3.451  2 0.178
#> 
#> $group1_group2$Item_4
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.026 0.015 2.916  1 0.088
#> CSIBTEST      group2            29             1  0.032    NA  4.27  2 0.118
#> 
#> $group1_group2$Item_5
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df     p
#> SIBTEST       group2            29             1 0.068 0.021 10.371  1 0.001
#> CSIBTEST      group2            29             1 0.068    NA 10.371  1 0.001
#> 
#> $group1_group2$Item_6
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.012 0.021 0.324  1 0.569
#> CSIBTEST      group2            29             1 0.017    NA   0.8  2  0.67
#> 
#> $group1_group2$Item_7
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.021 0.021 1.001  1 0.317
#> CSIBTEST      group2            29             1 0.021    NA 1.001  1 0.317
#> 
#> $group1_group2$Item_8
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.011 0.02 0.298  1 0.585
#> CSIBTEST      group2            29             1 0.018   NA 0.923  2  0.63
#> 
#> $group1_group2$Item_9
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.001 0.02 0.005  1 0.946
#> CSIBTEST      group2            29             1  0.012   NA 0.358  2 0.836
#> 
#> $group1_group2$Item_10
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.008 0.02 0.148  1   0.7
#> CSIBTEST      group2            29             1 0.005   NA 0.171  2 0.918
#> 
#> $group1_group2$Item_11
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df    p
#> SIBTEST       group2            29             1 -0.039 0.021 3.532  1 0.06
#> CSIBTEST      group2            29             1  0.039    NA 3.532  1 0.06
#> 
#> $group1_group2$Item_12
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.031 0.019 2.565  1 0.109
#> CSIBTEST      group2            29             1 0.031    NA 2.565  1 0.109
#> 
#> $group1_group2$Item_13
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.034 0.02  2.95  1 0.086
#> CSIBTEST      group2            29             1 0.034   NA 2.994  2 0.224
#> 
#> $group1_group2$Item_14
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.008 0.022 0.126  1 0.722
#> CSIBTEST      group2            29             1 0.043    NA 4.027  2 0.134
#> 
#> $group1_group2$Item_15
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group2            29             1 0.028 0.02 1.887  1 0.169
#> CSIBTEST      group2            29             1 0.042   NA 4.421  2  0.11
#> 
#> $group1_group2$Item_16
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.02 0.021 0.909  1 0.341
#> CSIBTEST      group2            29             1  0.02    NA 0.909  1 0.341
#> 
#> $group1_group2$Item_17
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.017 0.021 0.683  1 0.409
#> CSIBTEST      group2            29             1  0.014    NA 0.691  2 0.708
#> 
#> $group1_group2$Item_18
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.025 0.02 1.635  1 0.201
#> CSIBTEST      group2            29             1  0.038   NA 3.666  2  0.16
#> 
#> $group1_group2$Item_19
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.019 0.02 0.881  1 0.348
#> CSIBTEST      group2            29             1  0.019   NA 0.881  1 0.348
#> 
#> $group1_group2$Item_20
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.002 0.017  0.01  1 0.922
#> CSIBTEST      group2            29             1 0.008    NA 0.547  2 0.761
#> 
#> $group1_group2$Item_21
#>          focal_group n_matched_set n_suspect_set beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.02 0.021 0.892  1 0.345
#> CSIBTEST      group2            29             1 0.02    NA 0.892  1 0.345
#> 
#> $group1_group2$Item_22
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.023 0.021 1.228  1 0.268
#> CSIBTEST      group2            29             1 0.039    NA 3.405  2 0.182
#> 
#> $group1_group2$Item_23
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.012 0.021 0.327  1 0.567
#> CSIBTEST      group2            29             1  0.033    NA 3.177  2 0.204
#> 
#> $group1_group2$Item_24
#>          focal_group n_matched_set n_suspect_set beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.03 0.021 1.929  1 0.165
#> CSIBTEST      group2            29             1 0.03    NA 1.929  1 0.165
#> 
#> $group1_group2$Item_25
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.011 0.021 0.264  1 0.607
#> CSIBTEST      group2            29             1  0.011    NA 0.264  1 0.607
#> 
#> $group1_group2$Item_26
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.002 0.018 0.008  1 0.928
#> CSIBTEST      group2            29             1 0.008    NA 0.174  2 0.917
#> 
#> $group1_group2$Item_27
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group2            29             1 0.010 0.021 0.198  1 0.656
#> CSIBTEST      group2            29             1 0.054    NA 6.349  2 0.042
#> 
#> $group1_group2$Item_28
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group2            29             1 -0.044 0.02 4.763  1 0.029
#> CSIBTEST      group2            29             1  0.044   NA 4.763  1 0.029
#> 
#> $group1_group2$Item_29
#>          focal_group n_matched_set n_suspect_set   beta    SE   X2 df     p
#> SIBTEST       group2            29             1 -0.045 0.021 4.63  1 0.031
#> CSIBTEST      group2            29             1  0.045    NA 4.63  1 0.031
#> 
#> $group1_group2$Item_30
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group2            29             1 -0.032 0.021 2.494  1 0.114
#> CSIBTEST      group2            29             1  0.037    NA 3.784  2 0.151
#> 
#> 
#> $group1_group3
#> $group1_group3$Item_1
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.019 0.02 0.978  1 0.323
#> CSIBTEST      group3            29             1 0.019   NA 0.978  1 0.323
#> 
#> $group1_group3$Item_2
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.025 0.021 1.389  1 0.239
#> CSIBTEST      group3            29             1  0.047    NA 4.892  2 0.087
#> 
#> $group1_group3$Item_3
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.014 0.02 0.449  1 0.503
#> CSIBTEST      group3            29             1  0.031   NA 2.463  2 0.292
#> 
#> $group1_group3$Item_4
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.029 0.018 2.573  1 0.109
#> CSIBTEST      group3            29             1  0.029    NA 2.573  1 0.109
#> 
#> $group1_group3$Item_5
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.009 0.021 0.205  1 0.651
#> CSIBTEST      group3            29             1 0.042    NA  4.81  2  0.09
#> 
#> $group1_group3$Item_6
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.009 0.021 0.189  1 0.664
#> CSIBTEST      group3            29             1 0.022    NA 1.652  2 0.438
#> 
#> $group1_group3$Item_7
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.026 0.021 1.582  1 0.208
#> CSIBTEST      group3            29             1 0.026    NA 1.582  1 0.208
#> 
#> $group1_group3$Item_8
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.017 0.021 0.691  1 0.406
#> CSIBTEST      group3            29             1  0.018    NA 0.839  2 0.657
#> 
#> $group1_group3$Item_9
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.017 0.021 0.664  1 0.415
#> CSIBTEST      group3            29             1 0.039    NA 3.468  2 0.177
#> 
#> $group1_group3$Item_10
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.007 0.02  0.12  1 0.729
#> CSIBTEST      group3            29             1  0.037   NA 4.735  2 0.094
#> 
#> $group1_group3$Item_11
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.001 0.021 0.003  1 0.954
#> CSIBTEST      group3            29             1  0.002    NA  0.02  2  0.99
#> 
#> $group1_group3$Item_12
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.001 0.02 0.003  1 0.957
#> CSIBTEST      group3            29             1  0.020   NA 1.062  2 0.588
#> 
#> $group1_group3$Item_13
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.015 0.021   0.5  1  0.48
#> CSIBTEST      group3            29             1 0.007    NA 1.778  2 0.411
#> 
#> $group1_group3$Item_14
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.001 0.022 0.001  1 0.978
#> CSIBTEST      group3            29             1 0.000    NA 0.001  2     1
#> 
#> $group1_group3$Item_15
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.029 0.02 1.951  1 0.162
#> CSIBTEST      group3            29             1 0.032   NA 2.695  2  0.26
#> 
#> $group1_group3$Item_16
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.022 0.021 1.066  1 0.302
#> CSIBTEST      group3            29             1  0.023    NA  1.23  2 0.541
#> 
#> $group1_group3$Item_17
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.009 0.021 0.167  1 0.683
#> CSIBTEST      group3            29             1  0.046    NA 5.303  2 0.071
#> 
#> $group1_group3$Item_18
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.030 0.02 2.245  1 0.134
#> CSIBTEST      group3            29             1  0.039   NA  3.84  2 0.147
#> 
#> $group1_group3$Item_19
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.024 0.02 1.517  1 0.218
#> CSIBTEST      group3            29             1 0.024   NA 1.517  1 0.218
#> 
#> $group1_group3$Item_20
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.029 0.016 3.309  1 0.069
#> CSIBTEST      group3            29             1 0.029    NA 3.309  1 0.069
#> 
#> $group1_group3$Item_21
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.017 0.021 0.615  1 0.433
#> CSIBTEST      group3            29             1  0.029    NA 1.943  2 0.379
#> 
#> $group1_group3$Item_22
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.012 0.021 0.329  1 0.566
#> CSIBTEST      group3            29             1  0.003    NA 0.354  2 0.838
#> 
#> $group1_group3$Item_23
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.032 0.021 2.318  1 0.128
#> CSIBTEST      group3            29             1  0.032    NA 2.318  1 0.128
#> 
#> $group1_group3$Item_24
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.038 0.021 3.233  1 0.072
#> CSIBTEST      group3            29             1 0.038    NA 3.233  1 0.072
#> 
#> $group1_group3$Item_25
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.001 0.021 0.002  1 0.966
#> CSIBTEST      group3            29             1 0.006    NA 0.115  2 0.944
#> 
#> $group1_group3$Item_26
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.007 0.018 0.142  1 0.707
#> CSIBTEST      group3            29             1 0.026    NA 2.102  2  0.35
#> 
#> $group1_group3$Item_27
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.020 0.021 0.895  1 0.344
#> CSIBTEST      group3            29             1 0.013    NA  0.92  2 0.631
#> 
#> $group1_group3$Item_28
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.011 0.02 0.307  1  0.58
#> CSIBTEST      group3            29             1  0.029   NA 2.878  2 0.237
#> 
#> $group1_group3$Item_29
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.017 0.021 0.666  1 0.414
#> CSIBTEST      group3            29             1  0.028    NA 1.859  2 0.395
#> 
#> $group1_group3$Item_30
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.005 0.02 0.052  1 0.819
#> CSIBTEST      group3            29             1  0.018   NA 0.885  2 0.642
#> 
#> 
#> $group2_group3
#> $group2_group3$Item_1
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.008 0.019 0.199  1 0.656
#> CSIBTEST      group3            29             1 0.010    NA 0.518  2 0.772
#> 
#> $group2_group3$Item_2
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.020 0.021 0.864  1 0.353
#> CSIBTEST      group3            29             1  0.032    NA  2.36  2 0.307
#> 
#> $group2_group3$Item_3
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.015 0.02 0.512  1 0.474
#> CSIBTEST      group3            29             1  0.015   NA 0.512  1 0.474
#> 
#> $group2_group3$Item_4
#>          focal_group n_matched_set n_suspect_set beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.01 0.018 0.287  1 0.592
#> CSIBTEST      group3            29             1 0.01    NA 0.287  1 0.592
#> 
#> $group2_group3$Item_5
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.057 0.021 7.632  1 0.006
#> CSIBTEST      group3            29             1  0.057    NA 7.632  1 0.006
#> 
#> $group2_group3$Item_6
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.003 0.021 0.018  1 0.893
#> CSIBTEST      group3            29             1 0.002    NA 0.022  2 0.989
#> 
#> $group2_group3$Item_7
#>          focal_group n_matched_set n_suspect_set  beta   SE  X2 df     p
#> SIBTEST       group3            29             1 0.006 0.02 0.1  1 0.752
#> CSIBTEST      group3            29             1 0.006   NA 0.1  1 0.752
#> 
#> $group2_group3$Item_8
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.028 0.02 1.918  1 0.166
#> CSIBTEST      group3            29             1  0.028   NA 1.918  1 0.166
#> 
#> $group2_group3$Item_9
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.021 0.021 1.086  1 0.297
#> CSIBTEST      group3            29             1 0.021    NA 1.325  2 0.516
#> 
#> $group2_group3$Item_10
#>          focal_group n_matched_set n_suspect_set   beta   SE    X2 df     p
#> SIBTEST       group3            29             1 -0.014 0.02 0.485  1 0.486
#> CSIBTEST      group3            29             1  0.015   NA 0.763  2 0.683
#> 
#> $group2_group3$Item_11
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.032 0.02 2.452  1 0.117
#> CSIBTEST      group3            29             1 0.032   NA 2.452  1 0.117
#> 
#> $group2_group3$Item_12
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.03 0.019 2.384  1 0.123
#> CSIBTEST      group3            29             1  0.03    NA 2.384  1 0.123
#> 
#> $group2_group3$Item_13
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.021 0.021 1.026  1 0.311
#> CSIBTEST      group3            29             1  0.007    NA 1.035  2 0.596
#> 
#> $group2_group3$Item_14
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.009 0.021 0.187  1 0.665
#> CSIBTEST      group3            29             1  0.027    NA 1.539  2 0.463
#> 
#> $group2_group3$Item_15
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.003 0.02 0.021  1 0.884
#> CSIBTEST      group3            29             1 0.015   NA 0.535  2 0.765
#> 
#> $group2_group3$Item_16
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.000 0.021     0  1 0.997
#> CSIBTEST      group3            29             1 0.001    NA 0.002  2 0.999
#> 
#> $group2_group3$Item_17
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.007 0.021 0.109  1 0.741
#> CSIBTEST      group3            29             1 0.044    NA 4.408  2  0.11
#> 
#> $group2_group3$Item_18
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.001 0.02 0.001  1  0.97
#> CSIBTEST      group3            29             1 0.011   NA 0.828  2 0.661
#> 
#> $group2_group3$Item_19
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.044 0.02 4.833  1 0.028
#> CSIBTEST      group3            29             1 0.044   NA 4.833  1 0.028
#> 
#> $group2_group3$Item_20
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.034 0.018 3.582  1 0.058
#> CSIBTEST      group3            29             1 0.033    NA 3.611  2 0.164
#> 
#> $group2_group3$Item_21
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.038 0.021 3.201  1 0.074
#> CSIBTEST      group3            29             1  0.038    NA 3.201  1 0.074
#> 
#> $group2_group3$Item_22
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.038 0.021 3.343  1 0.067
#> CSIBTEST      group3            29             1  0.038    NA 3.343  1 0.067
#> 
#> $group2_group3$Item_23
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.019 0.021 0.838  1  0.36
#> CSIBTEST      group3            29             1  0.016    NA 0.983  2 0.612
#> 
#> $group2_group3$Item_24
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.016 0.021 0.552  1 0.457
#> CSIBTEST      group3            29             1 0.024    NA  1.35  2 0.509
#> 
#> $group2_group3$Item_25
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.012 0.021 0.322  1  0.57
#> CSIBTEST      group3            29             1 0.015    NA  0.58  2 0.748
#> 
#> $group2_group3$Item_26
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.002 0.018 0.015  1 0.903
#> CSIBTEST      group3            29             1 0.003    NA 0.033  2 0.984
#> 
#> $group2_group3$Item_27
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.013 0.021 0.356  1 0.551
#> CSIBTEST      group3            29             1 0.013    NA 1.893  2 0.388
#> 
#> $group2_group3$Item_28
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.041 0.021 3.883  1 0.049
#> CSIBTEST      group3            29             1 0.036    NA 3.886  2 0.143
#> 
#> $group2_group3$Item_29
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.024 0.021 1.319  1 0.251
#> CSIBTEST      group3            29             1 0.022    NA 1.423  2 0.491
#> 
#> $group2_group3$Item_30
#>          focal_group n_matched_set n_suspect_set  beta    SE    X2 df     p
#> SIBTEST       group3            29             1 0.023 0.021 1.163  1 0.281
#> CSIBTEST      group3            29             1 0.023    NA 1.163  1 0.281
#> 
#> 

## systematic differing slopes and intercepts
dat2 <- simdata(a + c(numeric(15), .5,.5,.5,.5,.5, numeric(10)),
        d + c(numeric(15), 0,.6,.7,.8,.9, numeric(10)),
        N, itemtype = 'dich')
dat <- rbind(dat1, dat2, dat3)

SIBTEST(dat, group, suspect_set = 16)
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df     p
#> GSIBTEST             29             1  0.020 -0.021  3.992  2 0.136
#> GCSIBTEST            29             1  0.069  0.023 11.977         
SIBTEST(dat, group, suspect_set = 16, randomize=TRUE)
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df     p
#> GSIBTEST             29             1  0.020 -0.021  3.992  2 0.136
#> GCSIBTEST            29             1  0.069  0.023 11.977    0.009

SIBTEST(dat, group, suspect_set = 19)
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df p
#> GSIBTEST             29             1 -0.156  0.025 95.455  2 0
#> GCSIBTEST            29             1  0.156  0.025 69.042     
SIBTEST(dat, group, suspect_set = 19, randomize=TRUE)
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df p
#> GSIBTEST             29             1 -0.156  0.025 95.455  2 0
#> GCSIBTEST            29             1  0.156  0.025 69.042    0

SIBTEST(dat, group, suspect_set = c(16, 19), DIF=TRUE)
#> $Item_16
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df     p
#> GSIBTEST             29             1  0.020 -0.021  3.992  2 0.136
#> GCSIBTEST            29             1  0.069  0.023 11.977         
#> 
#> $Item_19
#>           n_matched_set n_suspect_set beta_1 beta_2     X2 df p
#> GSIBTEST             29             1 -0.156  0.025 95.455  2 0
#> GCSIBTEST            29             1  0.156  0.025 69.042     
#> 
SIBTEST(dat, group, suspect_set = c(16, 19), DIF=TRUE, pairwise=TRUE)
#> $group1_group2
#> $group1_group2$Item_16
#>          focal_group n_matched_set n_suspect_set  beta    SE     X2 df     p
#> SIBTEST       group2            29             1 0.021 0.021  1.002  1 0.317
#> CSIBTEST      group2            29             1 0.070    NA 11.392  2 0.003
#> 
#> $group1_group2$Item_19
#>          focal_group n_matched_set n_suspect_set   beta   SE     X2 df p
#> SIBTEST       group2            29             1 -0.156 0.02 58.184  1 0
#> CSIBTEST      group2            29             1  0.156   NA 58.184  1 0
#> 
#> 
#> $group1_group3
#> $group1_group3$Item_16
#>          focal_group n_matched_set n_suspect_set   beta    SE    X2 df     p
#> SIBTEST       group3            29             1 -0.022 0.021 1.066  1 0.302
#> CSIBTEST      group3            29             1  0.023    NA  1.23  2 0.541
#> 
#> $group1_group3$Item_19
#>          focal_group n_matched_set n_suspect_set  beta   SE    X2 df     p
#> SIBTEST       group3            29             1 0.024 0.02 1.517  1 0.218
#> CSIBTEST      group3            29             1 0.024   NA 1.517  1 0.218
#> 
#> 
#> $group2_group3
#> $group2_group3$Item_16
#>          focal_group n_matched_set n_suspect_set   beta   SE     X2 df     p
#> SIBTEST       group3            29             1 -0.043 0.02  4.407  1 0.036
#> CSIBTEST      group3            29             1  0.067   NA 10.718  2 0.005
#> 
#> $group2_group3$Item_19
#>          focal_group n_matched_set n_suspect_set  beta   SE     X2 df p
#> SIBTEST       group3            29             1 0.177 0.02 79.847  1 0
#> CSIBTEST      group3            29             1 0.177   NA 79.847  1 0
#> 
#> 


# }
```
