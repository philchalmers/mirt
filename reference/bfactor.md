# Fit bifactor, testlet, and two-tier models

Fits models in which each item measures a general trait along with, at
most, one specific factor. This structure is common when groups of items
share something in addition to the main trait of interest, such as a set
of questions about the same reading passage (a testlet). In a bifactor
model there is one general factor, while in a two-tier model there may
be several (possibly correlated) general factors.

## Usage

``` r
bfactor(
  data,
  model,
  model2 = paste0("G = 1-", ncol(data)),
  group = NULL,
  quadpts = NULL,
  invariance = "",
  nruns = 1,
  return_max = TRUE,
  GenRandomPars = FALSE,
  verbose = TRUE,
  technical = list(),
  ...
)
```

## Arguments

- data:

  a `matrix` or `data.frame` that consists of numerically ordered data,
  organized in the form of integers, with missing data coded as `NA`.
  Logical and factor responses are also accepted (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md))

- model:

  a numeric vector specifying which specific factor each item belongs
  to. For example, in a 4 item test with two specific factors, if the
  first specific factor affects the first two items and the second
  specific factor the last two, then the vector is `c(1,1,2,2)`. For
  items that are only affected by the general factor(s) use `NA`. The
  specific factors are named with the letter 'S' followed by their
  number (e.g., `S1`)

  Alternatively, input can be specified using the
  [`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
  syntax with the restriction that each item must load on exactly one
  specific factor (or no specific factors, if it is only predicted by
  the general factor specified in `model2`)

  IMPORTANT: Additional model information (e.g., keywords such as
  `CONSTRAIN`, `MEAN`, etc) must be specified in the `model2` input
  instead of this specification

- model2:

  the structure of the general factor(s), given as a string using the
  [`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
  syntax or an object returned by this function. By default a single
  general factor affecting all items is used (i.e., the bifactor model)

- group:

  a factor, character, or numeric variable indicating group membership
  used for multiple group analyses

- quadpts:

  number of quadrature nodes per dimension. The defaults are the same as
  in [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
  but based on the reduced number of dimensions (e.g., a bifactor model
  only has 2 dimensions)

- invariance:

  see
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)
  for details. Note that the specific factor variances and means are
  kept fixed

- nruns:

  number of times the model should be fit to the data using different
  random starting values. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details

- return_max:

  logical; when `nruns > 1`, return only the model with the highest
  log-likelihood (or log-posterior when priors are used)? If FALSE,
  returns a list of all the estimated objects

- GenRandomPars:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- verbose:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- technical:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- ...:

  additional arguments to be passed to the estimation engine. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  more details and examples

## Value

function returns an object of class `SingleGroupClass`
([SingleGroupClass-class](https://philchalmers.github.io/mirt/reference/SingleGroupClass-class.md))
or
`MultipleGroupClass`([MultipleGroupClass-class](https://philchalmers.github.io/mirt/reference/MultipleGroupClass-class.md)).

## Details

These models can also be fitted with
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md), but
`bfactor` is much faster and more accurate when there are several
specific factors. This is because the required computations only depend
on the number of general factors, no matter how many specific factors
are included.

The fitted model can be used with the same functions as those from
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md), such as
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`anova()`](https://rdrr.io/r/stats/anova.html), and
[`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md).
See [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
more details regarding the estimation.

## Technical details

`bfactor` uses the dimension reduction approach by Gibbons and Hedeker
(1992), Gibbons et al. (2007), and Cai (2010). The specific factors are
assumed to be uncorrelated with all other factors and have a fixed
variance of 1, while the variances and covariances of the general
factors can be estimated. Hence, the covariance matrix has the form

\$\$\Sigma\_{two-tier} = \left(\begin{array}{cc} G & 0 \\ 0 & diag(S)
\end{array} \right)\$\$

where \\G\\ contains the general factors and \\S\\ the specific factors.
The bifactor model is the special case where \\G\\ is a 1x1 matrix. The
number of dimensions required in the numerical integration is only
\\ncol(G) + 1\\ (e.g., 2 for the bifactor model).

For multiple-group models only the means and variances of the general
factors should be freed, since the specific factors are not treated
independently in the dimension reduction approach.

## References

Cai, L. (2010). A two-tier full-information item factor analysis model
with applications. *Psychometrika, 75*, 581-612.

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Bradlow, E.T., Wainer, H., & Wang, X. (1999). A Bayesian random effects
model for testlets. *Psychometrika, 64*, 153-168.

Gibbons, R. D., & Hedeker, D. R. (1992). Full-information Item Bi-Factor
Analysis. *Psychometrika, 57*, 423-436.

Gibbons, R. D., Darrell, R. B., Hedeker, D., Weiss, D. J., Segawa, E.,
Bhaumik, D. K., Kupfer, D. J., Frank, E., Grochocinski, V. J., & Stover,
A. (2007). Full-Information item bifactor analysis of graded response
data. *Applied Psychological Measurement, 31*, 4-19.

Wainer, H., Bradlow, E.T., & Wang, X. (2007). Testlet response theory
and its applications. New York, NY: Cambridge University Press.

## See also

[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

### load SAT12 and compute bifactor model with 3 specific factors
data(SAT12)
data <- key2binary(SAT12,
  key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
specific <- c(2,3,2,3,3,2,1,2,1,1,1,3,1,3,1,2,1,1,3,3,1,1,3,1,3,3,1,3,2,3,1,2)
mod1 <- bfactor(data, specific)
#> 
summary(mod1)
#>             G     S1     S2     S3    h2
#> Item.1  0.408         0.226        0.217
#> Item.2  0.619                0.339 0.499
#> Item.3  0.557        -0.075        0.316
#> Item.4  0.281                0.310 0.175
#> Item.5  0.478                0.255 0.293
#> Item.6  0.534         0.271        0.359
#> Item.7  0.474  0.421               0.402
#> Item.8  0.354         0.272        0.199
#> Item.9  0.218  0.533               0.331
#> Item.10 0.485  0.379               0.379
#> Item.11 0.645  0.331               0.525
#> Item.12 0.070                0.159 0.030
#> Item.13 0.522  0.274               0.348
#> Item.14 0.479                0.456 0.438
#> Item.15 0.599  0.240               0.416
#> Item.16 0.389         0.204        0.192
#> Item.17 0.664  0.117               0.454
#> Item.18 0.716  0.078               0.519
#> Item.19 0.452                0.020 0.205
#> Item.20 0.658                0.179 0.465
#> Item.21 0.281  0.345               0.198
#> Item.22 0.703 -0.029               0.494
#> Item.23 0.324                0.266 0.175
#> Item.24 0.585  0.103               0.353
#> Item.25 0.373                0.330 0.248
#> Item.26 0.643                0.212 0.459
#> Item.27 0.737  0.155               0.568
#> Item.28 0.526                0.076 0.282
#> Item.29 0.419         0.712        0.682
#> Item.30 0.245               -0.096 0.069
#> Item.31 0.833 -0.088               0.702
#> Item.32 0.078         0.016        0.006
#> 
#> SS loadings:  8.436 1.028 0.753 0.782 
#> Proportion Var:  0.264 0.032 0.024 0.024 
#> 
#> Factor correlations: 
#> 
#>    G S1 S2 S3
#> G  1         
#> S1 0  1      
#> S2 0  0  1   
#> S3 0  0  0  1
itemplot(mod1, 18, drop.zeros = TRUE) #drop the zero slopes to allow plotting


# complete factor score predictions (general + specific factors)
eaps <- fscores(mod1)
#> Warning: High-dimensional models factor scores should use quasi-Monte Carlo or adaptive integration. Pass QMC=TRUE or AQ=TRUE

# factor score predictions for general factors only (more accurate due
# to lower dimensional integration)
eaps_gen <- fscores(mod1, method = 'EAP_general')
head(cbind(eaps_gen, NA, eaps))
#>                G              G         S1         S2          S3
#> [1,]  2.53034762 NA  2.53035237  0.1929707  0.6958433  0.57293938
#> [2,] -0.06966703 NA -0.06876618  0.7640822 -0.6154803 -0.04727897
#> [3,]  0.07805058 NA  0.07808116 -0.2435043 -0.4764635  0.32034010
#> [4,] -0.62509323 NA -0.62347270  0.3681824 -0.4792555  0.86858994
#> [5,]  0.69860087 NA  0.69884846 -0.8748373  0.4999577  0.45501206
#> [6,]  0.44289664 NA  0.44305501  0.7011873 -0.4956797 -0.04972813

# similar EAP estimates, but with respect to sum-scores
fscores(mod1, method = 'EAPsum_2.0', full.scores=FALSE)
#>    Sum.Scores      G  SE_G observed expected std.res
#> 0           0 -3.154 0.553        0    0.014   0.120
#> 1           1 -2.974 0.548        0    0.085   0.291
#> 2           2 -2.787 0.539        0    0.282   0.531
#> 3           3 -2.594 0.524        0    0.699   0.836
#> 4           4 -2.401 0.507        1    1.424   0.356
#> 5           5 -2.212 0.491        2    2.521   0.328
#> 6           6 -2.029 0.478        2    4.018   1.007
#> 7           7 -1.852 0.467        2    5.919   1.611
#> 8           8 -1.679 0.460        5    8.224   1.124
#> 9           9 -1.509 0.456        7   10.930   1.189
#> 10         10 -1.343 0.454       14   14.041   0.011
#> 11         11 -1.179 0.453       14   17.545   0.846
#> 12         12 -1.017 0.454       17   21.403   0.952
#> 13         13 -0.857 0.456       35   25.520   1.877
#> 14         14 -0.699 0.458       51   29.738   3.899
#> 15         15 -0.542 0.462       45   33.837   1.919
#> 16         16 -0.385 0.466       41   37.557   0.562
#> 17         17 -0.228 0.471       46   40.633   0.842
#> 18         18 -0.070 0.477       50   42.818   1.098
#> 19         19  0.092 0.484       44   43.909   0.014
#> 20         20  0.257 0.492       44   43.759   0.036
#> 21         21  0.427 0.502       20   42.277   3.426
#> 22         22  0.601 0.512       35   39.445   0.708
#> 23         23  0.781 0.524       31   35.337   0.730
#> 24         24  0.966 0.536       18   30.153   2.213
#> 25         25  1.156 0.549       18   24.249   1.269
#> 26         26  1.351 0.564       18   18.124   0.029
#> 27         27  1.551 0.580       19   12.352   1.892
#> 28         28  1.758 0.597        7    7.456   0.167
#> 29         29  1.970 0.615        7    3.799   1.642
#> 30         30  2.180 0.632        3    1.500   1.225
#> 31         31  2.377 0.645        1    0.388   0.983
#> 32         32  2.530 0.650        3    0.044  14.140

# alternative model definition via ?mirt.model syntax
specific2 <- "S1 = 7,9,10,11,13,15,17,18,21,22,24,27,31
              S2 = 1,3,6,8,16,29,32
              S3 = 2,4,5,12,14,19,20,23,25,26,28,30"
mod2 <- bfactor(data, specific2)
#> 
anova(mod1, mod2) # same
#>          AIC    SABIC       HQ      BIC    logLik X2 df   p
#> mod1 19062.1 19179.43 19226.42 19484.21 -9435.051          
#> mod2 19062.1 19179.43 19226.42 19484.21 -9435.051  0  0 NaN

# also equivalent using item names instead (not run)
specific3 <- "S1 = Item.7, Item.9, Item.10, Item.11, Item.13, Item.15,
                Item.17, Item.18, Item.21, Item.22, Item.24, Item.27, Item.31
              S2 = Item.1, Item.3, Item.6, Item.8, Item.16, Item.29, Item.32
              S3 = Item.2, Item.4, Item.5, Item.12, Item.14, Item.19,
                Item.20, Item.23, Item.25, Item.26, Item.28, Item.30"
# mod3 <- bfactor(data, specific3)
# anova(mod1, mod2, mod3)  # all same

### Try with fixed guessing parameters added
guess <- rep(.1,32)
mod2 <- bfactor(data, specific, item_args = list(guess = guess))
#> 
coef(mod2)
#> $Item.1
#>        a1 a2   a3 a4     d   g u
#> par 1.224  0 0.62  0 -1.82 0.1 1
#> 
#> $Item.2
#>        a1 a2 a3    a4     d   g u
#> par 1.721  0  0 0.955 0.171 0.1 1
#> 
#> $Item.3
#>        a1 a2     a3 a4      d   g u
#> par 2.416  0 -0.461  0 -2.603 0.1 1
#> 
#> $Item.4
#>        a1 a2 a3    a4      d   g u
#> par 0.745  0  0 0.695 -0.989 0.1 1
#> 
#> $Item.5
#>        a1 a2 a3    a4     d   g u
#> par 1.048  0  0 0.603 0.418 0.1 1
#> 
#> $Item.6
#>        a1 a2    a3 a4      d   g u
#> par 3.065  0 0.495  0 -5.007 0.1 1
#> 
#> $Item.7
#>        a1    a2 a3 a4     d   g u
#> par 1.121 0.837  0  0 1.373 0.1 1
#> 
#> $Item.8
#>        a1 a2    a3 a4      d   g u
#> par 1.943  0 1.423  0 -3.747 0.1 1
#> 
#> $Item.9
#>        a1    a2 a3 a4     d   g u
#> par 0.512 1.236  0  0 2.484 0.1 1
#> 
#> $Item.10
#>        a1    a2 a3 a4      d   g u
#> par 1.686 1.517  0  0 -1.035 0.1 1
#> 
#> $Item.11
#>        a1    a2 a3 a4     d   g u
#> par 1.657 0.842  0  0 5.443 0.1 1
#> 
#> $Item.12
#>        a1 a2 a3    a4      d   g u
#> par 0.129  0  0 0.364 -0.641 0.1 1
#> 
#> $Item.13
#>        a1    a2 a3 a4     d   g u
#> par 1.183 0.475  0  0 0.678 0.1 1
#> 
#> $Item.14
#>        a1 a2 a3    a4     d   g u
#> par 1.125  0  0 1.058 1.164 0.1 1
#> 
#> $Item.15
#>        a1    a2 a3 a4     d   g u
#> par 1.435 0.314  0  0 1.862 0.1 1
#> 
#> $Item.16
#>       a1 a2    a3 a4      d   g u
#> par 0.95  0 0.568  0 -0.782 0.1 1
#> 
#> $Item.17
#>        a1    a2 a3 a4     d   g u
#> par 1.547 0.057  0  0 4.112 0.1 1
#> 
#> $Item.18
#>        a1    a2 a3 a4      d   g u
#> par 2.731 0.094  0  0 -1.807 0.1 1
#> 
#> $Item.19
#>        a1 a2 a3    a4      d   g u
#> par 0.918  0  0 0.101 -0.001 0.1 1
#> 
#> $Item.20
#>        a1 a2 a3    a4     d   g u
#> par 1.456  0  0 0.593 2.501 0.1 1
#> 
#> $Item.21
#>        a1    a2 a3 a4     d   g u
#> par 0.596 0.491  0  0 2.489 0.1 1
#> 
#> $Item.22
#>        a1     a2 a3 a4     d   g u
#> par 1.554 -0.244  0  0 3.429 0.1 1
#> 
#> $Item.23
#>        a1 a2 a3    a4      d   g u
#> par 0.907  0  0 0.767 -1.488 0.1 1
#> 
#> $Item.24
#>       a1     a2 a3 a4     d   g u
#> par 1.38 -0.001  0  0 1.132 0.1 1
#> 
#> $Item.25
#>       a1 a2 a3    a4      d   g u
#> par 1.03  0  0 1.095 -1.164 0.1 1
#> 
#> $Item.26
#>        a1 a2 a3    a4      d   g u
#> par 1.985  0  0 0.747 -0.663 0.1 1
#> 
#> $Item.27
#>        a1    a2 a3 a4     d   g u
#> par 1.909 0.348  0  0 2.642 0.1 1
#> 
#> $Item.28
#>        a1 a2 a3    a4      d   g u
#> par 1.213  0  0 0.143 -0.097 0.1 1
#> 
#> $Item.29
#>        a1 a2    a3 a4      d   g u
#> par 1.972  0 2.401  0 -2.248 0.1 1
#> 
#> $Item.30
#>        a1 a2 a3     a4      d   g u
#> par 0.479  0  0 -0.128 -0.527 0.1 1
#> 
#> $Item.31
#>        a1     a2 a3 a4     d   g u
#> par 3.174 -0.822  0  0 3.318 0.1 1
#> 
#> $Item.32
#>        a1 a2     a3 a4      d   g u
#> par 0.534  0 -0.055  0 -2.786 0.1 1
#> 
#> $GroupPars
#>     MEAN_1 MEAN_2 MEAN_3 MEAN_4 COV_11 COV_21 COV_31 COV_41 COV_22 COV_32
#> par      0      0      0      0      1      0      0      0      1      0
#>     COV_42 COV_33 COV_43 COV_44
#> par      0      1      0      1
#> 
anova(mod1, mod2)
#>           AIC    SABIC       HQ      BIC    logLik     X2 df   p
#> mod1 19062.10 19179.43 19226.42 19484.21 -9435.051              
#> mod2 19009.55 19126.88 19173.87 19431.65 -9408.774 52.554  0 NaN

## don't estimate specific factor for item 32
specific[32] <- NA
mod3 <- bfactor(data, specific)
#> 
anova(mod3, mod1)
#>           AIC    SABIC       HQ      BIC    logLik   X2 df     p
#> mod3 19060.12 19176.23 19222.73 19477.83 -9435.061              
#> mod1 19062.10 19179.43 19226.42 19484.21 -9435.051 0.02  1 0.886

# same, but with syntax (not run)
specific3 <- "S1 = 7,9,10,11,13,15,17,18,21,22,24,27,31
              S2 = 1,3,6,8,16,29
              S3 = 2,4,5,12,14,19,20,23,25,26,28,30"
# mod3b <- bfactor(data, specific3)
# anova(mod3b)


# }

if (FALSE) { # \dontrun{
#########
# mixed itemtype example

# simulate data
a <- matrix(c(
1,0.5,NA,
1,0.5,NA,
1,0.5,NA,
1,0.5,NA,
1,0.5,NA,
1,0.5,NA,
1,0.5,NA,
1,NA,0.5,
1,NA,0.5,
1,NA,0.5,
1,NA,0.5,
1,NA,0.5,
1,NA,0.5,
1,NA,0.5),ncol=3,byrow=TRUE)

d <- matrix(c(
-1.0,NA,NA,
-1.5,NA,NA,
 1.5,NA,NA,
 0.0,NA,NA,
2.5,1.0,-1,
3.0,2.0,-0.5,
3.0,2.0,-0.5,
3.0,2.0,-0.5,
2.5,1.0,-1,
2.0,0.0,NA,
-1.0,NA,NA,
-1.5,NA,NA,
 1.5,NA,NA,
 0.0,NA,NA),ncol=3,byrow=TRUE)
items <- rep('2PL', 14)
items[5:10] <- 'graded'

sigma <- diag(3)
dataset <- simdata(a,d,5000,itemtype=items,sigma=sigma)
itemstats(dataset)

specific <- "S1 = 1-7
             S2 = 8-14"
simmod <- bfactor(dataset, specific)
coef(simmod, simplify=TRUE)
} # }

# \donttest{


#########
# General testlet response model (Wainer, 2007)

# simulate data
set.seed(1234)
a <- matrix(0, 12, 4)
a[,1] <- rlnorm(12, .2, .3)
ind <- 1
for(i in 1:3){
   a[ind:(ind+3),i+1] <- a[ind:(ind+3),1]
   ind <- ind+4
}
print(a)
#>            [,1]      [,2]     [,3]      [,4]
#>  [1,] 0.8503394 0.8503394 0.000000 0.0000000
#>  [2,] 1.3274088 1.3274088 0.000000 0.0000000
#>  [3,] 1.6910208 1.6910208 0.000000 0.0000000
#>  [4,] 0.6042850 0.6042850 0.000000 0.0000000
#>  [5,] 1.3892130 0.0000000 1.389213 0.0000000
#>  [6,] 1.4216480 0.0000000 1.421648 0.0000000
#>  [7,] 1.0279618 0.0000000 1.027962 0.0000000
#>  [8,] 1.0366667 0.0000000 1.036667 0.0000000
#>  [9,] 1.0311394 0.0000000 0.000000 1.0311394
#> [10,] 0.9351846 0.0000000 0.000000 0.9351846
#> [11,] 1.0584888 0.0000000 0.000000 1.0584888
#> [12,] 0.9052755 0.0000000 0.000000 0.9052755
d <- rnorm(12, 0, .5)
sigma <- diag(c(1, .5, 1, .5))
dataset <- simdata(a,d,2000,itemtype=rep('2PL', 12),sigma=sigma)
itemstats(dataset)
#> $overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  2000          6    2.929     0.717 0.717     1.558  0.175 0.068
#> 
#> $itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  2000 2 0.426 0.495     0.287 0.104       0.708
#> Item_2  2000 2 0.502 0.500     0.425 0.220       0.689
#> Item_3  2000 2 0.571 0.495     0.445 0.235       0.686
#> Item_4  2000 2 0.502 0.500     0.224 0.062       0.716
#> Item_5  2000 2 0.464 0.499     0.413 0.251       0.690
#> Item_6  2000 2 0.436 0.496     0.428 0.259       0.688
#> Item_7  2000 2 0.440 0.497     0.356 0.162       0.698
#> Item_8  2000 2 0.693 0.462     0.339 0.155       0.701
#> Item_9  2000 2 0.511 0.500     0.334 0.127       0.701
#> Item_10 2000 2 0.456 0.498     0.316 0.114       0.704
#> Item_11 2000 2 0.458 0.498     0.309 0.108       0.705
#> Item_12 2000 2 0.540 0.498     0.327 0.122       0.702
#> 

# estimate by applying constraints and freeing the latent variances
specific <- "S1 = 1-4
             S2 = 5-8
             S3 = 9-12"
model <- "G = 1-12
          CONSTRAIN = (1, a1, a2), (2, a1, a2), (3, a1, a2), (4, a1, a2),
            (5, a1, a3), (6, a1, a3), (7, a1, a3), (8, a1, a3),
            (9, a1, a4), (10, a1, a4), (11, a1, a4), (12, a1, a4)
          COV = S1*S1, S2*S2, S3*S3"

simmod <- bfactor(dataset, specific, model)
#> 
coef(simmod, simplify=TRUE)
#> $items
#>            a1    a2    a3    a4      d g u
#> Item_1  0.794 0.794 0.000 0.000 -0.359 0 1
#> Item_2  1.544 1.544 0.000 0.000  0.011 0 1
#> Item_3  1.762 1.762 0.000 0.000  0.479 0 1
#> Item_4  0.544 0.544 0.000 0.000  0.011 0 1
#> Item_5  1.386 0.000 1.386 0.000 -0.244 0 1
#> Item_6  1.497 0.000 1.497 0.000 -0.449 0 1
#> Item_7  0.853 0.000 0.853 0.000 -0.312 0 1
#> Item_8  0.953 0.000 0.953 0.000  1.101 0 1
#> Item_9  0.981 0.000 0.000 0.981  0.058 0 1
#> Item_10 0.913 0.000 0.000 0.913 -0.217 0 1
#> Item_11 0.868 0.000 0.000 0.868 -0.204 0 1
#> Item_12 0.966 0.000 0.000 0.966  0.206 0 1
#> 
#> $means
#>  G S1 S2 S3 
#>  0  0  0  0 
#> 
#> $cov
#>    G    S1    S2    S3
#> G  1 0.000 0.000 0.000
#> S1 0 0.452 0.000 0.000
#> S2 0 0.000 1.135 0.000
#> S3 0 0.000 0.000 0.432
#> 

# Constrained testlet model (Bradlow, 1999)
model2 <- "G = 1-12
          CONSTRAIN = (1, a1, a2), (2, a1, a2), (3, a1, a2), (4, a1, a2),
            (5, a1, a3), (6, a1, a3), (7, a1, a3), (8, a1, a3),
            (9, a1, a4), (10, a1, a4), (11, a1, a4), (12, a1, a4),
            (GROUP, COV_22, COV_33, COV_44)
          COV = S1*S1, S2*S2, S3*S3"

simmod2 <- bfactor(dataset, specific, model2)
#> 
coef(simmod2, simplify=TRUE)
#> $items
#>            a1    a2    a3    a4      d g u
#> Item_1  0.744 0.744 0.000 0.000 -0.360 0 1
#> Item_2  1.453 1.453 0.000 0.000  0.010 0 1
#> Item_3  1.664 1.664 0.000 0.000  0.482 0 1
#> Item_4  0.509 0.509 0.000 0.000  0.011 0 1
#> Item_5  1.541 0.000 1.541 0.000 -0.241 0 1
#> Item_6  1.670 0.000 1.670 0.000 -0.445 0 1
#> Item_7  0.968 0.000 0.968 0.000 -0.313 0 1
#> Item_8  1.075 0.000 1.075 0.000  1.098 0 1
#> Item_9  0.927 0.000 0.000 0.927  0.059 0 1
#> Item_10 0.854 0.000 0.000 0.854 -0.218 0 1
#> Item_11 0.813 0.000 0.000 0.813 -0.205 0 1
#> Item_12 0.908 0.000 0.000 0.908  0.207 0 1
#> 
#> $means
#>  G S1 S2 S3 
#>  0  0  0  0 
#> 
#> $cov
#>    G    S1    S2    S3
#> G  1 0.000 0.000 0.000
#> S1 0 0.667 0.000 0.000
#> S2 0 0.000 0.667 0.000
#> S3 0 0.000 0.000 0.667
#> 
anova(simmod2, simmod)
#>              AIC    SABIC       HQ      BIC   logLik     X2 df     p
#> simmod2 30256.59 30317.19 30308.00 30396.61 -15103.3                
#> simmod  30248.79 30314.24 30304.32 30400.02 -15097.4 11.795  2 0.003


# }

if (FALSE) { # \dontrun{
#########
# Two-tier model

# simulate data
set.seed(1234)
a <- matrix(c(
  1,0,0.5,NA,NA,
  1,0,0.5,NA,NA,
  1,0,0.5,NA,NA,
  1,0,0.5,NA,NA,
  1,0,0.5,NA,NA,
  1,0,NA,0.5,NA,
  1,0,NA,0.5,NA,
  1,0,NA,0.5,NA,
  0,1,NA,0.5,NA,
  0,1,NA,0.5,NA,
  0,1,NA,0.5,NA,
  0,1,NA,NA,0.5,
  0,1,NA,NA,0.5,
  0,1,NA,NA,0.5,
  0,1,NA,NA,0.5,
  0,1,NA,NA,0.5),ncol=5,byrow=TRUE)

d <- matrix(rnorm(16))
items <- rep('2PL', 16)

sigma <- diag(5)
sigma[1,2] <- sigma[2,1] <- .4
dataset <- simdata(a,d,2000,itemtype=items,sigma=sigma)
itemstats(dataset)

specific <- "S1 = 1-5
             S2 = 6-11
             S3 = 12-16"
model <- '
    G1 = 1-8
    G2 = 9-16
    COV = G1*G2'

# quadpts dropped for faster estimation, but not as precise
simmod <- bfactor(dataset, specific, model, quadpts = 15, TOL = 1e-3)
coef(simmod, simplify=TRUE)
summary(simmod)
itemfit(simmod, QMC=TRUE)
M2(simmod, QMC=TRUE)
residuals(simmod, QMC=TRUE)

# EAP predictions for all factors (high dimensional)
eaps_all <- fscores(simmod, QMC=TRUE, quadpts=50000)
head(eaps_all)
maps <- fscores(simmod, method = 'MAP')
head(maps)

######
# Multiple-group bifactor example from Cai, Yang, Hansen (2011)

# Table 1 info from Cai, Yang, and Hansen (2011)
intercept <- c(1, .25, -.25, -1, 1, .25, -.25, -1,1,
               .25, -.25, -1,1, .25, -.25, -1)
theta0 <- c(1, 1.4,1.7,2,
            1.4,1.7,2,1,
            1.7,2,1,1.4,
            2, 1, 1.4, 1.7)
thetan <- c(.8,1.5,1.2,1,
            1,.8,1.5,1.2,
            1.2,1,.8,1.5,
            1.5,1.2,1,.8)
thetaN <- matrix(0, 16, 4)
thetaN[1:4, 1] <- thetan[1:4]
thetaN[1:4+4, 2] <- thetan[1:4+4]
thetaN[1:4+8, 3] <- thetan[1:4+8]
thetaN[1:4+12, 4] <- thetan[1:4+12]

as <- cbind(theta0, thetaN)
as

# data generation for focal group in publication does not have response
# for items 13-16. However, full-data approach presented first
N <- 1000
itemtype <- '2PL'
gmeans <- c(1, -.5, 0, .5, 0)
sigma <- diag(c(.8, 1.2, 1.5, 1, 1))

datG1 <- simdata(as, intercept, N=N, itemtype='2PL')
datG2 <- simdata(as, intercept, N=N, itemtype='2PL',
  mu = gmeans, sigma = sigma)

dat <- rbind(datG1, datG2)
group <- rep(c('G1', 'G2'), each=N)

specific <- "S1 = 1-4
             S2 = 5-8
             S3 = 9-12
             S4 = 13-16"

mod <- bfactor(dat, specific, group=group, SE=TRUE,
  invariance=c('free_means', 'free_vars', colnames(dat)))
coef(mod, simplify=TRUE)

# DIF testing for general dimension only with likelihood ratio tests (not run)
if(FALSE){
  mirtCluster()  # allocate computing cores
  DIF(mod, which.par=c('a1', 'd'), scheme='drop')
}

## same analysis, however items 13:16 do not exist in the focal group
datG2[,13:16] <- NA    # use this to match publication
dat <- rbind(datG1, datG2)
head(dat)
tail(dat)

# specify mean/cov structure explicitly
model2 <- "G = 1-16
           MEAN [G2] = G, S1, S2, S3
           COV [G2] = G*G, S1*S1, S2*S2, S3*S3"

mod2 <- bfactor(dat, specific, model2, group=group, invariance=colnames(dat))
coef(mod2, simplify=TRUE)

} # }
```
