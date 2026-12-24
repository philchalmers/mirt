# RMSD effect size for item misfit across groups

Measures how well a multiple-group model describes the responses within
each group. For each response category, the root mean squared deviation
(RMSD) summarizes the distance between the response curve implied by the
model and the curve observed in the group. Values close to 0 indicate
good fit, while larger values suggest that the item functions
differently in that group (i.e., DIF).

## Usage

``` r
RMSD_DIF(pooled_mod, flag = 0, probfun = TRUE, dentype = "norm")
```

## Arguments

- pooled_mod:

  a multiple-group model, or a single-group model, whose fit is to be
  evaluated

- flag:

  a numeric value used as a cut-off to help flag larger RMSD values
  (e.g., `flag = .03` will highlight only categories with RMSD values
  greater than .03)

- probfun:

  logical; compute the RMSD for the probability of each category? If
  FALSE, the expected item scores are compared instead, which gives a
  single value per item and may be useful for polytomous items

- dentype:

  density to use for the latent trait. Can be `'norm'` (default) for a
  normal density with the mean and variance from the model object,
  `'snorm'` for a standard normal distribution, or `'empirical'` to use
  the density estimated from the data

## Details

This is typically used with a highly constrained model, in which all
item parameters are equal across the groups. If an item has a large RMSD
in some of the groups then the model should be adjusted to account for
this (e.g., by freeing the item's parameters in these groups). See Lee
and von Davier (2020) and Buchholz and Hartig (2019) for details. A
single-group model may also be supplied, in which case the RMSD values
describe the general fit of each item.

## References

Buchholz, J., and Hartig, J. (2019). Comparing Attitudes Across Groups:
An IRT-Based Item-Fit Statistic for the Analysis of Measurement
Invariance. *Applied Psychological Measurement, 43*(3), 241-250.
[doi:10.1177/0146621617748323](https://doi.org/10.1177/0146621617748323)

Lee, S. S., and von Davier, M. (2020). Improving measurement properties
of the PISA home possessions scale through partial invariance modeling.
*Psychological test and assessment modeling*, 62(1):55-83.

## See also

[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md),
[`DRF`](https://philchalmers.github.io/mirt/reference/DRF.md),
[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`empirical_ES`](https://philchalmers.github.io/mirt/reference/empirical_ES.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

#----- generate some data
set.seed(12345)
a <- a2 <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- d2 <- matrix(rnorm(15,0,.7),ncol=1)

# item 1 has DIF
d2[1] <- d[1] - .5
a2[1] <- a[1] + 1

itemtype <- rep('2PL', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a2, d2, N, itemtype)
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

#-----

# fully pooled model
pooled_mod <- multipleGroup(dat, 1, group=group,
   invariance = c(colnames(dat), 'free_mean', 'free_var'))
coef(pooled_mod, simplify=TRUE)
#> $D1
#> $items
#>            a1      d g u
#> Item_1  1.528  0.390 0 1
#> Item_2  1.164 -0.633 0 1
#> Item_3  1.014 -0.189 0 1
#> Item_4  0.891  0.839 0 1
#> Item_5  1.056  0.218 0 1
#> Item_6  0.457  0.728 0 1
#> Item_7  1.101  0.951 0 1
#> Item_8  0.867 -0.358 0 1
#> Item_9  0.917 -1.024 0 1
#> Item_10 0.669 -1.117 0 1
#> Item_11 0.816  1.295 0 1
#> Item_12 1.457 -0.251 0 1
#> Item_13 1.154  0.407 0 1
#> Item_14 1.004  0.494 0 1
#> Item_15 0.857 -0.053 0 1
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
#> Item_1  1.528  0.390 0 1
#> Item_2  1.164 -0.633 0 1
#> Item_3  1.014 -0.189 0 1
#> Item_4  0.891  0.839 0 1
#> Item_5  1.056  0.218 0 1
#> Item_6  0.457  0.728 0 1
#> Item_7  1.101  0.951 0 1
#> Item_8  0.867 -0.358 0 1
#> Item_9  0.917 -1.024 0 1
#> Item_10 0.669 -1.117 0 1
#> Item_11 0.816  1.295 0 1
#> Item_12 1.457 -0.251 0 1
#> Item_13 1.154  0.407 0 1
#> Item_14 1.004  0.494 0 1
#> Item_15 0.857 -0.053 0 1
#> 
#> $means
#>     F1 
#> -0.057 
#> 
#> $cov
#>      F1
#> F1 1.22
#> 
#> 

RMSD_DIF(pooled_mod)
#> $D1
#>           P.0   P.1
#> Item_1  0.056 0.056
#> Item_2  0.012 0.012
#> Item_3  0.013 0.013
#> Item_4  0.013 0.013
#> Item_5  0.020 0.020
#> Item_6  0.023 0.023
#> Item_7  0.017 0.017
#> Item_8  0.019 0.019
#> Item_9  0.014 0.014
#> Item_10 0.017 0.017
#> Item_11 0.022 0.022
#> Item_12 0.005 0.005
#> Item_13 0.016 0.016
#> Item_14 0.015 0.015
#> Item_15 0.006 0.006
#> 
#> $D2
#>           P.0   P.1
#> Item_1  0.054 0.054
#> Item_2  0.014 0.014
#> Item_3  0.007 0.007
#> Item_4  0.005 0.005
#> Item_5  0.023 0.023
#> Item_6  0.024 0.024
#> Item_7  0.017 0.017
#> Item_8  0.011 0.011
#> Item_9  0.012 0.012
#> Item_10 0.014 0.014
#> Item_11 0.021 0.021
#> Item_12 0.006 0.006
#> Item_13 0.019 0.019
#> Item_14 0.015 0.015
#> Item_15 0.008 0.008
#> 
RMSD_DIF(pooled_mod, dentype = 'empirical')
#> $D1
#>           P.0   P.1
#> Item_1  0.056 0.056
#> Item_2  0.012 0.012
#> Item_3  0.013 0.013
#> Item_4  0.013 0.013
#> Item_5  0.020 0.020
#> Item_6  0.023 0.023
#> Item_7  0.017 0.017
#> Item_8  0.019 0.019
#> Item_9  0.014 0.014
#> Item_10 0.017 0.017
#> Item_11 0.022 0.022
#> Item_12 0.005 0.005
#> Item_13 0.016 0.016
#> Item_14 0.014 0.014
#> Item_15 0.006 0.006
#> 
#> $D2
#>           P.0   P.1
#> Item_1  0.054 0.054
#> Item_2  0.014 0.014
#> Item_3  0.007 0.007
#> Item_4  0.005 0.005
#> Item_5  0.023 0.023
#> Item_6  0.024 0.024
#> Item_7  0.017 0.017
#> Item_8  0.011 0.011
#> Item_9  0.012 0.012
#> Item_10 0.014 0.014
#> Item_11 0.020 0.020
#> Item_12 0.006 0.006
#> Item_13 0.019 0.019
#> Item_14 0.015 0.015
#> Item_15 0.008 0.008
#> 
RMSD_DIF(pooled_mod, flag = .03)
#> $D1
#>           P.0   P.1
#> Item_1  0.056 0.056
#> Item_2     NA    NA
#> Item_3     NA    NA
#> Item_4     NA    NA
#> Item_5     NA    NA
#> Item_6     NA    NA
#> Item_7     NA    NA
#> Item_8     NA    NA
#> Item_9     NA    NA
#> Item_10    NA    NA
#> Item_11    NA    NA
#> Item_12    NA    NA
#> Item_13    NA    NA
#> Item_14    NA    NA
#> Item_15    NA    NA
#> 
#> $D2
#>           P.0   P.1
#> Item_1  0.054 0.054
#> Item_2     NA    NA
#> Item_3     NA    NA
#> Item_4     NA    NA
#> Item_5     NA    NA
#> Item_6     NA    NA
#> Item_7     NA    NA
#> Item_8     NA    NA
#> Item_9     NA    NA
#> Item_10    NA    NA
#> Item_11    NA    NA
#> Item_12    NA    NA
#> Item_13    NA    NA
#> Item_14    NA    NA
#> Item_15    NA    NA
#> 

# more freely estimated model (item 1 has 2 parameters estimated)
MGmod <- multipleGroup(dat, 1, group=group,
                       invariance = c(colnames(dat)[-1], 'free_mean', 'free_var'))
coef(MGmod, simplify=TRUE)
#> $D1
#> $items
#>            a1      d g u
#> Item_1  1.070  0.523 0 1
#> Item_2  1.228 -0.661 0 1
#> Item_3  1.065 -0.211 0 1
#> Item_4  0.921  0.818 0 1
#> Item_5  1.104  0.196 0 1
#> Item_6  0.487  0.720 0 1
#> Item_7  1.146  0.928 0 1
#> Item_8  0.906 -0.377 0 1
#> Item_9  0.947 -1.041 0 1
#> Item_10 0.705 -1.133 0 1
#> Item_11 0.858  1.281 0 1
#> Item_12 1.493 -0.280 0 1
#> Item_13 1.206  0.383 0 1
#> Item_14 1.047  0.472 0 1
#> Item_15 0.890 -0.071 0 1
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
#> Item_1  2.460  0.149 0 1
#> Item_2  1.228 -0.661 0 1
#> Item_3  1.065 -0.211 0 1
#> Item_4  0.921  0.818 0 1
#> Item_5  1.104  0.196 0 1
#> Item_6  0.487  0.720 0 1
#> Item_7  1.146  0.928 0 1
#> Item_8  0.906 -0.377 0 1
#> Item_9  0.947 -1.041 0 1
#> Item_10 0.705 -1.133 0 1
#> Item_11 0.858  1.281 0 1
#> Item_12 1.493 -0.280 0 1
#> Item_13 1.206  0.383 0 1
#> Item_14 1.047  0.472 0 1
#> Item_15 0.890 -0.071 0 1
#> 
#> $means
#>     F1 
#> -0.014 
#> 
#> $cov
#>       F1
#> F1 1.047
#> 
#> 

# RMSD in item.1 now reduced (MG model accounts for DIF)
RMSD_DIF(MGmod)
#> $D1
#>           P.0   P.1
#> Item_1  0.006 0.006
#> Item_2  0.011 0.011
#> Item_3  0.015 0.015
#> Item_4  0.016 0.016
#> Item_5  0.015 0.015
#> Item_6  0.019 0.019
#> Item_7  0.014 0.014
#> Item_8  0.021 0.021
#> Item_9  0.014 0.014
#> Item_10 0.017 0.017
#> Item_11 0.017 0.017
#> Item_12 0.007 0.007
#> Item_13 0.017 0.017
#> Item_14 0.010 0.010
#> Item_15 0.009 0.009
#> 
#> $D2
#>           P.0   P.1
#> Item_1  0.003 0.003
#> Item_2  0.012 0.012
#> Item_3  0.012 0.012
#> Item_4  0.009 0.009
#> Item_5  0.018 0.018
#> Item_6  0.021 0.021
#> Item_7  0.014 0.014
#> Item_8  0.013 0.013
#> Item_9  0.015 0.015
#> Item_10 0.015 0.015
#> Item_11 0.015 0.015
#> Item_12 0.008 0.008
#> Item_13 0.018 0.018
#> Item_14 0.011 0.011
#> Item_15 0.009 0.009
#> 
RMSD_DIF(MGmod, flag = .03)
#> $D1
#>         P.0 P.1
#> Item_1   NA  NA
#> Item_2   NA  NA
#> Item_3   NA  NA
#> Item_4   NA  NA
#> Item_5   NA  NA
#> Item_6   NA  NA
#> Item_7   NA  NA
#> Item_8   NA  NA
#> Item_9   NA  NA
#> Item_10  NA  NA
#> Item_11  NA  NA
#> Item_12  NA  NA
#> Item_13  NA  NA
#> Item_14  NA  NA
#> Item_15  NA  NA
#> 
#> $D2
#>         P.0 P.1
#> Item_1   NA  NA
#> Item_2   NA  NA
#> Item_3   NA  NA
#> Item_4   NA  NA
#> Item_5   NA  NA
#> Item_6   NA  NA
#> Item_7   NA  NA
#> Item_8   NA  NA
#> Item_9   NA  NA
#> Item_10  NA  NA
#> Item_11  NA  NA
#> Item_12  NA  NA
#> Item_13  NA  NA
#> Item_14  NA  NA
#> Item_15  NA  NA
#> 

#################
# NA placeholders included when groups do not respond to specific items

a1 <- a2 <- rlnorm(20)
d <- d2 <- rnorm(20)
# item 5 contains DIF
a2[5] <- a1[5] + 1
d2[5] <- d[5] - 1/2
g <- rbeta(20, 5, 17)

dat1 <- simdata(a1, d, guess = g, N=1000, itemtype = '3PL')
dat1[, 11:13] <- NA  # items 11:13 items NA for g1
dat2 <- simdata(a2, d2, guess = g, N=1000, itemtype = '3PL',
   mu=1/4, sigma=matrix(.75))
dat2[,1:3] <- NA # items 1:3 items NA for g2
dat <- rbind(dat1, dat2)
group <- c(rep('g1', 1000), rep('g2', 1000))

mod <- multipleGroup(dat, "Theta = 1-20
                            PRIOR = (1-20, g, norm, -1, 0.5)",
                     group=group, itemtype='3PL',
                     invariance = c(colnames(dat), 'free_mean', 'free_var'))
coef(mod, simplify = TRUE)
#> $g1
#> $items
#>            a1      d     g u
#> Item_1  0.637  0.222 0.283 1
#> Item_2  0.869  0.234 0.301 1
#> Item_3  4.018 -0.413 0.286 1
#> Item_4  1.138  0.272 0.323 1
#> Item_5  2.430  0.857 0.475 1
#> Item_6  1.472 -1.666 0.112 1
#> Item_7  1.130  0.052 0.202 1
#> Item_8  0.411 -2.178 0.226 1
#> Item_9  1.425 -0.900 0.133 1
#> Item_10 1.235  2.380 0.258 1
#> Item_11 0.868 -0.531 0.272 1
#> Item_12 0.845 -0.290 0.299 1
#> Item_13 0.966 -1.455 0.252 1
#> Item_14 1.297  0.069 0.207 1
#> Item_15 1.614  0.628 0.285 1
#> Item_16 0.141 -0.294 0.271 1
#> Item_17 1.326 -0.013 0.280 1
#> Item_18 1.837  0.703 0.255 1
#> Item_19 2.118  0.893 0.216 1
#> Item_20 1.334  2.134 0.253 1
#> 
#> $means
#> Theta 
#>     0 
#> 
#> $cov
#>       Theta
#> Theta     1
#> 
#> 
#> $g2
#> $items
#>            a1      d     g u
#> Item_1  0.637  0.222 0.283 1
#> Item_2  0.869  0.234 0.301 1
#> Item_3  4.018 -0.413 0.286 1
#> Item_4  1.138  0.272 0.323 1
#> Item_5  2.430  0.857 0.475 1
#> Item_6  1.472 -1.666 0.112 1
#> Item_7  1.130  0.052 0.202 1
#> Item_8  0.411 -2.178 0.226 1
#> Item_9  1.425 -0.900 0.133 1
#> Item_10 1.235  2.380 0.258 1
#> Item_11 0.868 -0.531 0.272 1
#> Item_12 0.845 -0.290 0.299 1
#> Item_13 0.966 -1.455 0.252 1
#> Item_14 1.297  0.069 0.207 1
#> Item_15 1.614  0.628 0.285 1
#> Item_16 0.141 -0.294 0.271 1
#> Item_17 1.326 -0.013 0.280 1
#> Item_18 1.837  0.703 0.255 1
#> Item_19 2.118  0.893 0.216 1
#> Item_20 1.334  2.134 0.253 1
#> 
#> $means
#> Theta 
#> 0.206 
#> 
#> $cov
#>       Theta
#> Theta 0.775
#> 
#> 

RMSD_DIF(mod)
#> $g1
#>           P.0   P.1
#> Item_1  0.013 0.013
#> Item_2  0.009 0.009
#> Item_3  0.004 0.004
#> Item_4  0.013 0.013
#> Item_5  0.054 0.054
#> Item_6  0.014 0.014
#> Item_7  0.020 0.020
#> Item_8  0.018 0.018
#> Item_9  0.008 0.008
#> Item_10 0.009 0.009
#> Item_11    NA    NA
#> Item_12    NA    NA
#> Item_13    NA    NA
#> Item_14 0.012 0.012
#> Item_15 0.014 0.014
#> Item_16 0.018 0.018
#> Item_17 0.010 0.010
#> Item_18 0.017 0.017
#> Item_19 0.016 0.016
#> Item_20 0.014 0.014
#> 
#> $g2
#>           P.0   P.1
#> Item_1     NA    NA
#> Item_2     NA    NA
#> Item_3     NA    NA
#> Item_4  0.011 0.011
#> Item_5  0.055 0.055
#> Item_6  0.011 0.011
#> Item_7  0.023 0.023
#> Item_8  0.018 0.018
#> Item_9  0.019 0.019
#> Item_10 0.004 0.004
#> Item_11 0.004 0.004
#> Item_12 0.008 0.008
#> Item_13 0.014 0.014
#> Item_14 0.010 0.010
#> Item_15 0.014 0.014
#> Item_16 0.010 0.010
#> Item_17 0.008 0.008
#> Item_18 0.017 0.017
#> Item_19 0.018 0.018
#> Item_20 0.015 0.015
#> 
RMSD_DIF(mod, flag = .03)
#> $g1
#>           P.0   P.1
#> Item_1     NA    NA
#> Item_2     NA    NA
#> Item_3     NA    NA
#> Item_4     NA    NA
#> Item_5  0.054 0.054
#> Item_6     NA    NA
#> Item_7     NA    NA
#> Item_8     NA    NA
#> Item_9     NA    NA
#> Item_10    NA    NA
#> Item_11    NA    NA
#> Item_12    NA    NA
#> Item_13    NA    NA
#> Item_14    NA    NA
#> Item_15    NA    NA
#> Item_16    NA    NA
#> Item_17    NA    NA
#> Item_18    NA    NA
#> Item_19    NA    NA
#> Item_20    NA    NA
#> 
#> $g2
#>           P.0   P.1
#> Item_1     NA    NA
#> Item_2     NA    NA
#> Item_3     NA    NA
#> Item_4     NA    NA
#> Item_5  0.055 0.055
#> Item_6     NA    NA
#> Item_7     NA    NA
#> Item_8     NA    NA
#> Item_9     NA    NA
#> Item_10    NA    NA
#> Item_11    NA    NA
#> Item_12    NA    NA
#> Item_13    NA    NA
#> Item_14    NA    NA
#> Item_15    NA    NA
#> Item_16    NA    NA
#> Item_17    NA    NA
#> Item_18    NA    NA
#> Item_19    NA    NA
#> Item_20    NA    NA
#> 

#################
# Single group model (GOF only)
mod <- mirt(dat)
RMSD_DIF(mod)
#>           P.0   P.1
#> Item_1  0.014 0.014
#> Item_2  0.013 0.013
#> Item_3  0.026 0.026
#> Item_4  0.017 0.017
#> Item_5  0.013 0.013
#> Item_6  0.007 0.007
#> Item_7  0.008 0.008
#> Item_8  0.008 0.008
#> Item_9  0.003 0.003
#> Item_10 0.013 0.013
#> Item_11 0.013 0.013
#> Item_12 0.013 0.013
#> Item_13 0.017 0.017
#> Item_14 0.012 0.012
#> Item_15 0.010 0.010
#> Item_16 0.007 0.007
#> Item_17 0.013 0.013
#> Item_18 0.013 0.013
#> Item_19 0.011 0.011
#> Item_20 0.006 0.006
RMSD_DIF(mod, probfun=FALSE)
#>         S(theta)
#> Item_1     0.014
#> Item_2     0.013
#> Item_3     0.026
#> Item_4     0.017
#> Item_5     0.013
#> Item_6     0.007
#> Item_7     0.008
#> Item_8     0.008
#> Item_9     0.003
#> Item_10    0.013
#> Item_11    0.013
#> Item_12    0.013
#> Item_13    0.017
#> Item_14    0.012
#> Item_15    0.010
#> Item_16    0.007
#> Item_17    0.013
#> Item_18    0.013
#> Item_19    0.011
#> Item_20    0.006

# polytomous
mod2 <- mirt(Science)
RMSD_DIF(mod2)
#>           P.1   P.2   P.3   P.4
#> Comfort 0.023 0.019 0.025 0.014
#> Work    0.019 0.014 0.026 0.028
#> Future  0.013 0.012 0.005 0.004
#> Benefit 0.033 0.038 0.026 0.021
RMSD_DIF(mod2, probfun=FALSE)
#>         S(theta)
#> Comfort    0.042
#> Work       0.057
#> Future     0.015
#> Benefit    0.049

#################
# polytomous DIF example
set.seed(12345)
a <- a2 <- matrix(rlnorm(20,.2,.3))

# for the graded model, ensure that there is enough space between the intercepts,
# otherwise closer categories will not be selected often (minimum distance of 0.3 here)
diffs <- t(apply(matrix(runif(20*4, .3, 1), 20), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d <- d2 <- diffs + rnorm(20)

# item 1 has slope + dif for first intercept parameter
d2[1] <- d[1] - .5
a2[1] <- a[1] + 1

itemtype <- rep('graded', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a2, d2, N, itemtype)
dat <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

#-----

# fully pooled model
pooled_mod <- multipleGroup(dat, 1, group=group,
         invariance = c(colnames(dat), 'free_mean', 'free_var'))
coef(pooled_mod, simplify=TRUE)
#> $D1
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  1.651  1.223  0.556 -0.317 -0.813
#> Item_2  1.417 -0.488 -0.965 -1.586 -2.414
#> Item_3  1.165  1.728  0.706  0.429 -0.621
#> Item_4  1.197  2.650  1.775  1.457  0.774
#> Item_5  1.357  0.480 -0.418 -0.816 -1.556
#> Item_6  0.680 -0.982 -1.384 -1.952 -2.874
#> Item_7  1.420  2.164  1.237  0.355 -0.356
#> Item_8  1.110  2.562  2.217  1.445  0.402
#> Item_9  1.043  1.530  0.867 -0.005 -0.441
#> Item_10 1.003 -0.312 -1.309 -1.649 -2.148
#> Item_11 1.115  1.327  0.507 -0.452 -1.163
#> Item_12 2.114  0.231 -0.364 -1.289 -1.819
#> Item_13 1.344 -0.236 -0.878 -1.240 -2.043
#> Item_14 1.154  3.206  2.588  1.789  1.240
#> Item_15 1.011  2.278  1.931  1.158  0.261
#> Item_16 1.506  2.087  1.303  0.709 -0.275
#> Item_17 0.859  2.299  1.236  0.530 -0.538
#> Item_18 1.051  0.405 -0.421 -1.285 -1.995
#> Item_19 1.542  1.235  0.624  0.286 -0.114
#> Item_20 1.317  1.770  1.321  0.765  0.187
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
#> Item_1  1.651  1.223  0.556 -0.317 -0.813
#> Item_2  1.417 -0.488 -0.965 -1.586 -2.414
#> Item_3  1.165  1.728  0.706  0.429 -0.621
#> Item_4  1.197  2.650  1.775  1.457  0.774
#> Item_5  1.357  0.480 -0.418 -0.816 -1.556
#> Item_6  0.680 -0.982 -1.384 -1.952 -2.874
#> Item_7  1.420  2.164  1.237  0.355 -0.356
#> Item_8  1.110  2.562  2.217  1.445  0.402
#> Item_9  1.043  1.530  0.867 -0.005 -0.441
#> Item_10 1.003 -0.312 -1.309 -1.649 -2.148
#> Item_11 1.115  1.327  0.507 -0.452 -1.163
#> Item_12 2.114  0.231 -0.364 -1.289 -1.819
#> Item_13 1.344 -0.236 -0.878 -1.240 -2.043
#> Item_14 1.154  3.206  2.588  1.789  1.240
#> Item_15 1.011  2.278  1.931  1.158  0.261
#> Item_16 1.506  2.087  1.303  0.709 -0.275
#> Item_17 0.859  2.299  1.236  0.530 -0.538
#> Item_18 1.051  0.405 -0.421 -1.285 -1.995
#> Item_19 1.542  1.235  0.624  0.286 -0.114
#> Item_20 1.317  1.770  1.321  0.765  0.187
#> 
#> $means
#>     F1 
#> -0.037 
#> 
#> $cov
#>       F1
#> F1 0.943
#> 
#> 

# Item_1 fits poorly in several categories (RMSD > .05)
RMSD_DIF(pooled_mod)
#> $D1
#>           P.1   P.2   P.3   P.4   P.5
#> Item_1  0.079 0.057 0.033 0.022 0.049
#> Item_2  0.013 0.007 0.011 0.009 0.011
#> Item_3  0.017 0.016 0.010 0.013 0.029
#> Item_4  0.022 0.010 0.011 0.016 0.020
#> Item_5  0.033 0.016 0.006 0.020 0.019
#> Item_6  0.010 0.014 0.016 0.018 0.015
#> Item_7  0.015 0.016 0.023 0.014 0.020
#> Item_8  0.017 0.008 0.020 0.025 0.026
#> Item_9  0.016 0.030 0.018 0.020 0.031
#> Item_10 0.017 0.014 0.015 0.012 0.028
#> Item_11 0.010 0.019 0.015 0.013 0.013
#> Item_12 0.012 0.010 0.015 0.018 0.011
#> Item_13 0.023 0.014 0.015 0.019 0.015
#> Item_14 0.012 0.011 0.014 0.019 0.029
#> Item_15 0.019 0.012 0.015 0.013 0.029
#> Item_16 0.013 0.020 0.014 0.023 0.017
#> Item_17 0.022 0.017 0.019 0.017 0.032
#> Item_18 0.013 0.013 0.016 0.016 0.025
#> Item_19 0.017 0.018 0.017 0.011 0.018
#> Item_20 0.028 0.015 0.012 0.016 0.025
#> 
#> $D2
#>           P.1   P.2   P.3   P.4   P.5
#> Item_1  0.088 0.057 0.035 0.017 0.066
#> Item_2  0.016 0.014 0.007 0.019 0.017
#> Item_3  0.025 0.018 0.010 0.019 0.015
#> Item_4  0.020 0.009 0.013 0.013 0.024
#> Item_5  0.015 0.013 0.014 0.013 0.012
#> Item_6  0.036 0.014 0.012 0.009 0.012
#> Item_7  0.017 0.012 0.020 0.016 0.020
#> Item_8  0.016 0.016 0.018 0.018 0.015
#> Item_9  0.022 0.013 0.019 0.022 0.031
#> Item_10 0.021 0.022 0.018 0.008 0.023
#> Item_11 0.020 0.023 0.019 0.014 0.015
#> Item_12 0.011 0.019 0.014 0.012 0.015
#> Item_13 0.025 0.012 0.009 0.011 0.015
#> Item_14 0.015 0.011 0.013 0.009 0.018
#> Item_15 0.011 0.005 0.013 0.022 0.027
#> Item_16 0.015 0.011 0.013 0.011 0.014
#> Item_17 0.024 0.026 0.019 0.021 0.024
#> Item_18 0.014 0.015 0.013 0.020 0.008
#> Item_19 0.030 0.012 0.011 0.015 0.039
#> Item_20 0.021 0.015 0.006 0.018 0.017
#> 
RMSD_DIF(pooled_mod, flag = .05)
#> $D1
#>           P.1   P.2 P.3 P.4 P.5
#> Item_1  0.079 0.057  NA  NA  NA
#> Item_2     NA    NA  NA  NA  NA
#> Item_3     NA    NA  NA  NA  NA
#> Item_4     NA    NA  NA  NA  NA
#> Item_5     NA    NA  NA  NA  NA
#> Item_6     NA    NA  NA  NA  NA
#> Item_7     NA    NA  NA  NA  NA
#> Item_8     NA    NA  NA  NA  NA
#> Item_9     NA    NA  NA  NA  NA
#> Item_10    NA    NA  NA  NA  NA
#> Item_11    NA    NA  NA  NA  NA
#> Item_12    NA    NA  NA  NA  NA
#> Item_13    NA    NA  NA  NA  NA
#> Item_14    NA    NA  NA  NA  NA
#> Item_15    NA    NA  NA  NA  NA
#> Item_16    NA    NA  NA  NA  NA
#> Item_17    NA    NA  NA  NA  NA
#> Item_18    NA    NA  NA  NA  NA
#> Item_19    NA    NA  NA  NA  NA
#> Item_20    NA    NA  NA  NA  NA
#> 
#> $D2
#>           P.1   P.2 P.3 P.4   P.5
#> Item_1  0.088 0.057  NA  NA 0.066
#> Item_2     NA    NA  NA  NA    NA
#> Item_3     NA    NA  NA  NA    NA
#> Item_4     NA    NA  NA  NA    NA
#> Item_5     NA    NA  NA  NA    NA
#> Item_6     NA    NA  NA  NA    NA
#> Item_7     NA    NA  NA  NA    NA
#> Item_8     NA    NA  NA  NA    NA
#> Item_9     NA    NA  NA  NA    NA
#> Item_10    NA    NA  NA  NA    NA
#> Item_11    NA    NA  NA  NA    NA
#> Item_12    NA    NA  NA  NA    NA
#> Item_13    NA    NA  NA  NA    NA
#> Item_14    NA    NA  NA  NA    NA
#> Item_15    NA    NA  NA  NA    NA
#> Item_16    NA    NA  NA  NA    NA
#> Item_17    NA    NA  NA  NA    NA
#> Item_18    NA    NA  NA  NA    NA
#> Item_19    NA    NA  NA  NA    NA
#> Item_20    NA    NA  NA  NA    NA
#> 
RMSD_DIF(pooled_mod, flag = .1, probfun = FALSE) # use expected score function
#> $D1
#>         S(theta)
#> Item_1     0.168
#> Item_2        NA
#> Item_3        NA
#> Item_4        NA
#> Item_5        NA
#> Item_6        NA
#> Item_7        NA
#> Item_8        NA
#> Item_9        NA
#> Item_10       NA
#> Item_11       NA
#> Item_12       NA
#> Item_13       NA
#> Item_14       NA
#> Item_15       NA
#> Item_16       NA
#> Item_17    0.104
#> Item_18       NA
#> Item_19       NA
#> Item_20       NA
#> 
#> $D2
#>         S(theta)
#> Item_1     0.215
#> Item_2        NA
#> Item_3        NA
#> Item_4        NA
#> Item_5        NA
#> Item_6        NA
#> Item_7        NA
#> Item_8        NA
#> Item_9        NA
#> Item_10       NA
#> Item_11       NA
#> Item_12       NA
#> Item_13       NA
#> Item_14       NA
#> Item_15       NA
#> Item_16       NA
#> Item_17       NA
#> Item_18       NA
#> Item_19    0.121
#> Item_20       NA
#> 

# more freely estimated model (item 1 has more parameters estimated)
MGmod <- multipleGroup(dat, 1, group=group,
                       invariance = c(colnames(dat)[-1], 'free_mean', 'free_var'))
coef(MGmod, simplify=TRUE)
#> $D1
#> $items
#>            a1     d1     d2     d3     d4
#> Item_1  1.293  1.471  0.527 -0.408 -0.924
#> Item_2  1.455 -0.490 -0.967 -1.589 -2.418
#> Item_3  1.200  1.729  0.705  0.428 -0.624
#> Item_4  1.226  2.649  1.773  1.455  0.772
#> Item_5  1.391  0.478 -0.421 -0.819 -1.559
#> Item_6  0.698 -0.983 -1.385 -1.954 -2.876
#> Item_7  1.454  2.161  1.234  0.353 -0.358
#> Item_8  1.137  2.558  2.213  1.442  0.400
#> Item_9  1.071  1.529  0.867 -0.006 -0.442
#> Item_10 1.029 -0.314 -1.311 -1.651 -2.151
#> Item_11 1.141  1.325  0.505 -0.453 -1.163
#> Item_12 2.167  0.229 -0.366 -1.292 -1.821
#> Item_13 1.378 -0.238 -0.880 -1.242 -2.046
#> Item_14 1.181  3.204  2.586  1.787  1.238
#> Item_15 1.033  2.275  1.928  1.156  0.259
#> Item_16 1.543  2.085  1.300  0.706 -0.278
#> Item_17 0.878  2.296  1.233  0.528 -0.539
#> Item_18 1.078  0.403 -0.423 -1.287 -1.996
#> Item_19 1.574  1.230  0.621  0.283 -0.116
#> Item_20 1.355  1.771  1.321  0.765  0.186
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
#> Item_1  2.403  1.026  0.635 -0.210 -0.714
#> Item_2  1.455 -0.490 -0.967 -1.589 -2.418
#> Item_3  1.200  1.729  0.705  0.428 -0.624
#> Item_4  1.226  2.649  1.773  1.455  0.772
#> Item_5  1.391  0.478 -0.421 -0.819 -1.559
#> Item_6  0.698 -0.983 -1.385 -1.954 -2.876
#> Item_7  1.454  2.161  1.234  0.353 -0.358
#> Item_8  1.137  2.558  2.213  1.442  0.400
#> Item_9  1.071  1.529  0.867 -0.006 -0.442
#> Item_10 1.029 -0.314 -1.311 -1.651 -2.151
#> Item_11 1.141  1.325  0.505 -0.453 -1.163
#> Item_12 2.167  0.229 -0.366 -1.292 -1.821
#> Item_13 1.378 -0.238 -0.880 -1.242 -2.046
#> Item_14 1.181  3.204  2.586  1.787  1.238
#> Item_15 1.033  2.275  1.928  1.156  0.259
#> Item_16 1.543  2.085  1.300  0.706 -0.278
#> Item_17 0.878  2.296  1.233  0.528 -0.539
#> Item_18 1.078  0.403 -0.423 -1.287 -1.996
#> Item_19 1.574  1.230  0.621  0.283 -0.116
#> Item_20 1.355  1.771  1.321  0.765  0.186
#> 
#> $means
#>     F1 
#> -0.033 
#> 
#> $cov
#>       F1
#> F1 0.853
#> 
#> 

# RMSDs in Item_1 now reduced (MG model better accounts for DIF)
RMSD_DIF(MGmod)
#> $D1
#>           P.1   P.2   P.3   P.4   P.5
#> Item_1  0.007 0.019 0.016 0.016 0.011
#> Item_2  0.013 0.008 0.010 0.008 0.011
#> Item_3  0.015 0.015 0.009 0.013 0.027
#> Item_4  0.021 0.011 0.011 0.016 0.016
#> Item_5  0.031 0.017 0.007 0.020 0.021
#> Item_6  0.010 0.015 0.016 0.018 0.013
#> Item_7  0.014 0.015 0.023 0.014 0.020
#> Item_8  0.014 0.008 0.020 0.025 0.028
#> Item_9  0.015 0.029 0.019 0.020 0.027
#> Item_10 0.016 0.015 0.015 0.012 0.027
#> Item_11 0.010 0.018 0.014 0.013 0.012
#> Item_12 0.011 0.010 0.015 0.018 0.015
#> Item_13 0.019 0.012 0.015 0.019 0.016
#> Item_14 0.010 0.010 0.015 0.019 0.031
#> Item_15 0.021 0.012 0.015 0.013 0.029
#> Item_16 0.011 0.019 0.014 0.024 0.020
#> Item_17 0.021 0.018 0.018 0.017 0.032
#> Item_18 0.012 0.013 0.016 0.016 0.022
#> Item_19 0.018 0.019 0.016 0.011 0.017
#> Item_20 0.026 0.015 0.012 0.017 0.023
#> 
#> $D2
#>           P.1   P.2   P.3   P.4   P.5
#> Item_1  0.015 0.012 0.016 0.012 0.011
#> Item_2  0.013 0.015 0.007 0.019 0.018
#> Item_3  0.021 0.017 0.009 0.019 0.012
#> Item_4  0.018 0.010 0.013 0.014 0.023
#> Item_5  0.014 0.015 0.014 0.014 0.014
#> Item_6  0.035 0.013 0.013 0.009 0.011
#> Item_7  0.021 0.013 0.021 0.014 0.021
#> Item_8  0.015 0.016 0.019 0.018 0.017
#> Item_9  0.021 0.013 0.020 0.021 0.028
#> Item_10 0.018 0.023 0.018 0.008 0.022
#> Item_11 0.018 0.022 0.019 0.014 0.014
#> Item_12 0.014 0.020 0.014 0.012 0.017
#> Item_13 0.023 0.012 0.009 0.010 0.013
#> Item_14 0.013 0.012 0.013 0.009 0.019
#> Item_15 0.012 0.005 0.013 0.022 0.030
#> Item_16 0.018 0.012 0.013 0.012 0.016
#> Item_17 0.023 0.024 0.019 0.022 0.028
#> Item_18 0.011 0.015 0.014 0.021 0.006
#> Item_19 0.032 0.011 0.012 0.016 0.040
#> Item_20 0.018 0.015 0.006 0.018 0.017
#> 
RMSD_DIF(MGmod, flag = .05)
#> $D1
#>         P.1 P.2 P.3 P.4 P.5
#> Item_1   NA  NA  NA  NA  NA
#> Item_2   NA  NA  NA  NA  NA
#> Item_3   NA  NA  NA  NA  NA
#> Item_4   NA  NA  NA  NA  NA
#> Item_5   NA  NA  NA  NA  NA
#> Item_6   NA  NA  NA  NA  NA
#> Item_7   NA  NA  NA  NA  NA
#> Item_8   NA  NA  NA  NA  NA
#> Item_9   NA  NA  NA  NA  NA
#> Item_10  NA  NA  NA  NA  NA
#> Item_11  NA  NA  NA  NA  NA
#> Item_12  NA  NA  NA  NA  NA
#> Item_13  NA  NA  NA  NA  NA
#> Item_14  NA  NA  NA  NA  NA
#> Item_15  NA  NA  NA  NA  NA
#> Item_16  NA  NA  NA  NA  NA
#> Item_17  NA  NA  NA  NA  NA
#> Item_18  NA  NA  NA  NA  NA
#> Item_19  NA  NA  NA  NA  NA
#> Item_20  NA  NA  NA  NA  NA
#> 
#> $D2
#>         P.1 P.2 P.3 P.4 P.5
#> Item_1   NA  NA  NA  NA  NA
#> Item_2   NA  NA  NA  NA  NA
#> Item_3   NA  NA  NA  NA  NA
#> Item_4   NA  NA  NA  NA  NA
#> Item_5   NA  NA  NA  NA  NA
#> Item_6   NA  NA  NA  NA  NA
#> Item_7   NA  NA  NA  NA  NA
#> Item_8   NA  NA  NA  NA  NA
#> Item_9   NA  NA  NA  NA  NA
#> Item_10  NA  NA  NA  NA  NA
#> Item_11  NA  NA  NA  NA  NA
#> Item_12  NA  NA  NA  NA  NA
#> Item_13  NA  NA  NA  NA  NA
#> Item_14  NA  NA  NA  NA  NA
#> Item_15  NA  NA  NA  NA  NA
#> Item_16  NA  NA  NA  NA  NA
#> Item_17  NA  NA  NA  NA  NA
#> Item_18  NA  NA  NA  NA  NA
#> Item_19  NA  NA  NA  NA  NA
#> Item_20  NA  NA  NA  NA  NA
#> 
RMSD_DIF(MGmod, probfun = FALSE, flag = .1) # use expected score function
#> $D1
#>         S(theta)
#> Item_1        NA
#> Item_2        NA
#> Item_3        NA
#> Item_4        NA
#> Item_5        NA
#> Item_6        NA
#> Item_7        NA
#> Item_8        NA
#> Item_9        NA
#> Item_10       NA
#> Item_11       NA
#> Item_12       NA
#> Item_13       NA
#> Item_14       NA
#> Item_15       NA
#> Item_16       NA
#> Item_17    0.106
#> Item_18       NA
#> Item_19       NA
#> Item_20       NA
#> 
#> $D2
#>         S(theta)
#> Item_1        NA
#> Item_2        NA
#> Item_3        NA
#> Item_4        NA
#> Item_5        NA
#> Item_6        NA
#> Item_7        NA
#> Item_8        NA
#> Item_9        NA
#> Item_10       NA
#> Item_11       NA
#> Item_12       NA
#> Item_13       NA
#> Item_14       NA
#> Item_15       NA
#> Item_16       NA
#> Item_17       NA
#> Item_18       NA
#> Item_19    0.126
#> Item_20       NA
#> 

# }
```
