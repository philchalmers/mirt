# Effect sizes for differential item and test functioning

Describes how large differential item functioning (DIF), or differential
functioning of a whole test or bundle of items, is in practice. For the
people in the focal group, these effect sizes (Meade, 2010) compare the
scores that would be expected using the focal group's item parameters to
those expected using the reference group's item parameters.

## Usage

``` r
empirical_ES(
  mod,
  Theta.focal = NULL,
  focal_items = 1L:extract.mirt(mod, "nitems"),
  DIF = TRUE,
  npts = 61,
  theta_lim = c(-6, 6),
  plot = FALSE,
  type = "b",
  par.strip.text = list(cex = 0.7),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  ...
)
```

## Arguments

- mod:

  a multipleGroup object which estimated only 2 groups. The first group
  in this object is assumed to be the reference group by default (i.e.,
  `ref.group = 1`), which conforms to the `invariance` arguments in
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)

- Theta.focal:

  an optional matrix of Theta values from the focal group to be
  evaluated. If not supplied these are obtained from
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md),
  along with any relevant `...` arguments

- focal_items:

  a character/numeric vector indicating which items to include in the
  tests. The default uses all of the items. Selecting fewer items will
  result in tests of 'differential bundle functioning' when
  `DIF = FALSE`

- DIF:

  logical; return a data.frame of item-level effect sizes? If `FALSE`,
  only the bundle and test-level statistics will be reported

- npts:

  number of points to use in the integration. Default is 61

- theta_lim:

  lower and upper limits of the latent trait (theta) to be evaluated,
  and is used in conjunction with `npts`

- plot:

  logical; plot the expected scores of the items/test, computed for the
  focal group using both the focal and reference group item parameters?

- type:

  type of objects to draw in `lattice`; default plots both points and
  lines

- par.strip.text:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- par.settings:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- ...:

  additional arguments to be passed to
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md)
  and [`xyplot`](https://rdrr.io/pkg/lattice/man/xyplot.html)

## DIF

The default `DIF = TRUE` returns several effect sizes for each item. For
the signed effect sizes, DIF that favors one group at some trait levels
can cancel out DIF that favors the other group at other trait levels.
The unsigned effect sizes use absolute differences, so nothing cancels
out.

- SIDS:

  Signed Item Difference in the Sample. The average difference in
  expected scores across the focal group, computed using the focal and
  reference group item parameters.

- UIDS:

  Unsigned Item Difference in the Sample. Same as SIDS, except that the
  absolute value of the differences is taken before averaging.

- D-Max:

  The largest difference in expected scores in the sample.

- ESSD:

  Expected Score Standardized Difference. Cohen's d for the difference
  in expected scores.

- SIDN:

  Signed Item Difference in a Normal distribution. Same as SIDS, but
  averaged across a normal distribution rather than the sample.

- UIDN:

  Unsigned Item Difference in a Normal distribution. Same as UIDS, but
  averaged across a normal distribution rather than the sample.

## DBF/DTF

`DIF = FALSE` returns effect sizes for the test, or for a bundle of
items, that are based on the item-level effect sizes.

- STDS:

  Signed Test Differences in the Sample. The sum of the SIDS across
  items.

- UTDS:

  Unsigned Test Differences in the Sample. The sum of the UIDS across
  items.

- Stark's DTFR:

  Stark's version of STDS using a normal distribution rather than sample
  estimated thetas.

- UDTFR:

  Unsigned Expected Test Scores Differences in the Sample. The
  difference in observed summed scale scores expected, on average,
  across a hypothetical focal group with a normally distributed theta,
  had DF been uniform in nature for all items

- UETSDS:

  Unsigned Expected Test Score Differences in the Sample. The
  hypothetical difference expected scale scores that would have been
  present if scale-level DF had been uniform across respondents (i.e.,
  always favoring the focal group).

- UETSDN:

  Identical to UETSDS but computed using a normal distribution.

- Test D-Max:

  Maximum expected test score differences in the sample.

- ETSSD:

  Expected Test Score Standardized Difference. Cohen's d for expected
  test scores.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Meade, A. W. (2010). A taxonomy of effect size measures for the
differential functioning of items and scales. *Journal of Applied
Psychology, 95*, 728-743.

## Author

Adam Meade, with contributions by Phil Chalmers
<rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

# no DIF
set.seed(12345)
a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- matrix(rnorm(15,0,.7),ncol=1)
itemtype <- rep('2PL', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
dat <- rbind(dataset1, dataset2)

# ensure 'Ref' is the first group (and therefore reference group during estimation)
group <- factor(c(rep('Ref', N), rep('Focal', N)), levels = c('Ref', 'Focal'))

mod <- multipleGroup(dat, 1, group = group,
   invariance = c(colnames(dat)[1:5], 'free_means', 'free_var'))
coef(mod, simplify=TRUE)
#> $Ref
#> $items
#>            a1      d g u
#> Item_1  1.082  0.543 0 1
#> Item_2  1.149 -0.691 0 1
#> Item_3  0.995 -0.229 0 1
#> Item_4  0.931  0.810 0 1
#> Item_5  1.077  0.187 0 1
#> Item_6  0.566  0.683 0 1
#> Item_7  1.276  1.002 0 1
#> Item_8  0.923 -0.329 0 1
#> Item_9  0.889 -1.058 0 1
#> Item_10 0.721 -1.082 0 1
#> Item_11 0.833  1.189 0 1
#> Item_12 1.478 -0.252 0 1
#> Item_13 1.287  0.445 0 1
#> Item_14 1.033  0.453 0 1
#> Item_15 0.865 -0.062 0 1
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
#> $Focal
#> $items
#>            a1      d g u
#> Item_1  1.082  0.543 0 1
#> Item_2  1.149 -0.691 0 1
#> Item_3  0.995 -0.229 0 1
#> Item_4  0.931  0.810 0 1
#> Item_5  1.077  0.187 0 1
#> Item_6  0.360  0.736 0 1
#> Item_7  1.003  0.928 0 1
#> Item_8  0.880 -0.448 0 1
#> Item_9  0.928 -1.035 0 1
#> Item_10 0.659 -1.194 0 1
#> Item_11 0.859  1.392 0 1
#> Item_12 1.455 -0.348 0 1
#> Item_13 0.988  0.247 0 1
#> Item_14 1.007  0.409 0 1
#> Item_15 0.837 -0.182 0 1
#> 
#> $means
#>    F1 
#> 0.136 
#> 
#> $cov
#>       F1
#> F1 1.836
#> 
#> 

empirical_ES(mod)
#>           SIDS  UIDS   SIDN  UIDN   ESSD theta.of.max.D  max.D mean.ES.foc
#> Item_1   0.000 0.000  0.000 0.000  0.000          1.419  0.000       0.625
#> Item_2   0.000 0.000  0.000 0.000  0.000          1.419  0.000       0.405
#> Item_3   0.000 0.000  0.000 0.000  0.000          1.419  0.000       0.482
#> Item_4   0.000 0.000  0.000 0.000  0.000          1.419  0.000       0.677
#> Item_5   0.000 0.000  0.000 0.000  0.000          1.419  0.000       0.561
#> Item_6   0.014 0.042  0.012 0.034  0.120         -2.678  0.141       0.680
#> Item_7   0.002 0.033 -0.003 0.030  0.009         -1.900  0.079       0.694
#> Item_8  -0.025 0.025 -0.027 0.027 -0.112          1.094 -0.038       0.435
#> Item_9   0.008 0.009  0.007 0.008  0.037          2.115  0.022       0.328
#> Item_10 -0.026 0.026 -0.025 0.025 -0.165          2.670 -0.061       0.275
#> Item_11  0.030 0.030  0.031 0.031  0.179         -1.109  0.042       0.776
#> Item_12 -0.016 0.016 -0.018 0.018 -0.052          0.408 -0.026       0.476
#> Item_13 -0.031 0.047 -0.037 0.048 -0.120          0.868 -0.076       0.573
#> Item_14 -0.007 0.008 -0.008 0.008 -0.031          0.517 -0.011       0.603
#> Item_15 -0.025 0.025 -0.027 0.027 -0.116          0.718 -0.033       0.486
#>         mean.ES.ref
#> Item_1        0.625
#> Item_2        0.405
#> Item_3        0.482
#> Item_4        0.677
#> Item_5        0.561
#> Item_6        0.665
#> Item_7        0.692
#> Item_8        0.460
#> Item_9        0.320
#> Item_10       0.301
#> Item_11       0.746
#> Item_12       0.492
#> Item_13       0.604
#> Item_14       0.610
#> Item_15       0.511
empirical_ES(mod, DIF=FALSE)
#>           Effect Size       Value
#> 1                STDS -0.07661296
#> 2                UTDS  0.26031574
#> 3              UETSDS  0.17263114
#> 4               ETSSD -0.02323095
#> 5         Starks.DTFR -0.09544333
#> 6               UDTFR  0.25601103
#> 7              UETSDN  0.16287857
#> 8 theta.of.max.test.D -2.45810177
#> 9           Test.Dmax  0.26938655
empirical_ES(mod, DIF=FALSE, focal_items = 10:15)
#>           Effect Size       Value
#> 1                STDS -0.07539417
#> 2                UTDS  0.15118996
#> 3              UETSDS  0.09872097
#> 4               ETSSD -0.05674304
#> 5         Starks.DTFR -0.08439349
#> 6               UDTFR  0.15707667
#> 7              UETSDN  0.09979297
#> 8 theta.of.max.test.D  1.07202547
#> 9           Test.Dmax -0.15993232
empirical_ES(mod, focal_items = c('Item_10', 'Item_15')) # item names also accepted
#>           SIDS  UIDS   SIDN  UIDN   ESSD theta.of.max.D  max.D mean.ES.foc
#> Item_10 -0.026 0.026 -0.025 0.025 -0.165          2.670 -0.061       0.275
#> Item_15 -0.025 0.025 -0.027 0.027 -0.116          0.718 -0.033       0.486
#>         mean.ES.ref
#> Item_10       0.301
#> Item_15       0.511

empirical_ES(mod, plot=TRUE)

empirical_ES(mod, plot=TRUE, DIF=FALSE)


###---------------------------------------------
# DIF
set.seed(12345)
a1 <- a2 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d1 <- d2 <- matrix(rnorm(15,0,.7),ncol=1)
a2[10:15,] <- a2[10:15,] + rnorm(6, 0, .3)
d2[10:15,] <- d2[10:15,] + rnorm(6, 0, .3)
itemtype <- rep('dich', nrow(a1))
N <- 1000
dataset1 <- simdata(a1, d1, N, itemtype)
dataset2 <- simdata(a2, d2, N, itemtype, mu = .1, sigma = matrix(1.5))
dat <- rbind(dataset1, dataset2)
group <- factor(c(rep('Ref', N), rep('Focal', N)), levels = c('Ref', 'Focal'))

mod <- multipleGroup(dat, 1, group = group,
   invariance = c(colnames(dat)[1:5], 'free_means', 'free_var'))
coef(mod, simplify=TRUE)
#> $Ref
#> $items
#>            a1      d g u
#> Item_1  1.079  0.621 0 1
#> Item_2  1.098 -0.653 0 1
#> Item_3  1.058 -0.333 0 1
#> Item_4  0.856  0.809 0 1
#> Item_5  1.259  0.191 0 1
#> Item_6  0.533  0.631 0 1
#> Item_7  1.150  1.023 0 1
#> Item_8  1.065 -0.319 0 1
#> Item_9  0.893 -1.004 0 1
#> Item_10 0.759 -1.099 0 1
#> Item_11 1.023  1.394 0 1
#> Item_12 1.479 -0.268 0 1
#> Item_13 1.277  0.402 0 1
#> Item_14 1.002  0.489 0 1
#> Item_15 0.741 -0.135 0 1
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
#> $Focal
#> $items
#>            a1      d g u
#> Item_1  1.079  0.621 0 1
#> Item_2  1.098 -0.653 0 1
#> Item_3  1.058 -0.333 0 1
#> Item_4  0.856  0.809 0 1
#> Item_5  1.259  0.191 0 1
#> Item_6  0.430  0.713 0 1
#> Item_7  1.211  0.912 0 1
#> Item_8  1.081 -0.429 0 1
#> Item_9  0.907 -1.005 0 1
#> Item_10 1.009 -1.249 0 1
#> Item_11 1.505  0.782 0 1
#> Item_12 2.063  0.004 0 1
#> Item_13 1.705  0.369 0 1
#> Item_14 1.142  0.698 0 1
#> Item_15 1.082 -1.015 0 1
#> 
#> $means
#>    F1 
#> 0.107 
#> 
#> $cov
#>       F1
#> F1 1.536
#> 
#> 

empirical_ES(mod)
#>           SIDS  UIDS   SIDN  UIDN   ESSD theta.of.max.D  max.D mean.ES.foc
#> Item_1   0.000 0.000  0.000 0.000  0.000          0.158  0.000       0.637
#> Item_2   0.000 0.000  0.000 0.000  0.000          0.158  0.000       0.401
#> Item_3   0.000 0.000  0.000 0.000  0.000          0.158  0.000       0.459
#> Item_4   0.000 0.000  0.000 0.000  0.000          0.158  0.000       0.679
#> Item_5   0.000 0.000  0.000 0.000  0.000          0.158  0.000       0.559
#> Item_6   0.019 0.025  0.018 0.023  0.161         -2.335  0.076       0.673
#> Item_7  -0.021 0.021 -0.021 0.021 -0.091         -1.291 -0.044       0.682
#> Item_8  -0.020 0.020 -0.021 0.021 -0.083          0.078 -0.027       0.442
#> Item_9   0.001 0.002  0.001 0.002  0.005          2.210  0.006       0.323
#> Item_10 -0.005 0.034 -0.009 0.031 -0.027          2.433  0.091       0.289
#> Item_11 -0.118 0.120 -0.116 0.118 -0.499         -1.375 -0.281       0.649
#> Item_12  0.048 0.066  0.053 0.068  0.150          0.687  0.127       0.532
#> Item_13 -0.011 0.046 -0.010 0.044 -0.039         -1.122 -0.087       0.583
#> Item_14  0.033 0.035  0.036 0.037  0.145          0.435  0.051       0.649
#> Item_15 -0.153 0.153 -0.162 0.162 -0.748         -0.283 -0.204       0.335
#>         mean.ES.ref
#> Item_1        0.637
#> Item_2        0.401
#> Item_3        0.459
#> Item_4        0.679
#> Item_5        0.559
#> Item_6        0.654
#> Item_7        0.703
#> Item_8        0.462
#> Item_9        0.322
#> Item_10       0.294
#> Item_11       0.767
#> Item_12       0.484
#> Item_13       0.595
#> Item_14       0.616
#> Item_15       0.488
empirical_ES(mod, DIF = FALSE)
#>           Effect Size       Value
#> 1                STDS -0.22661555
#> 2                UTDS  0.52104858
#> 3              UETSDS  0.28622806
#> 4               ETSSD -0.06745174
#> 5         Starks.DTFR -0.23110079
#> 6               UDTFR  0.52639657
#> 7              UETSDN  0.27934097
#> 8 theta.of.max.test.D -1.13368648
#> 9           Test.Dmax -0.61818894
empirical_ES(mod, plot=TRUE)

empirical_ES(mod, plot=TRUE, DIF=FALSE)


# }
```
