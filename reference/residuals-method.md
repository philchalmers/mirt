# Compute model residuals

Locates where a fitted model does not describe the data well. By
default, this examines whether any pairs of items are more strongly
related to each other than the model predicts (local dependence), which
may indicate, for example, that items have similar content or that
another factor is needed. Residuals for each response pattern are also
available.

## Usage

``` r
# S4 method for class 'MixedClass'
residuals(object, ...)

# S4 method for class 'SingleGroupClass'
residuals(
  object,
  type = "LD",
  p.adjust = "none",
  df.p = FALSE,
  approx.z = FALSE,
  full.scores = FALSE,
  QMC = FALSE,
  QMC.type = "Halton",
  printvalue = NULL,
  tables = FALSE,
  verbose = TRUE,
  Theta = NULL,
  suppress = NA,
  theta_lim = c(-6, 6),
  quadpts = NULL,
  fold = TRUE,
  upper = TRUE,
  technical = list(),
  ...
)
```

## Arguments

- object:

  an object of class `SingleGroupClass`, `MultipleGroupClass`, or
  `DiscreteClass`. Bifactor models are automatically detected and
  utilized for better accuracy. Latent regression models and
  `MixtureClass` objects are not currently supported, and `type = 'Q3'`
  is not available for `DiscreteClass` objects

- ...:

  additional arguments to be passed to
  [`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)

- type:

  type of residuals to be displayed. The following describe the
  dependence between each pair of items: `'LD'` (default) or `'LDG2'`
  for a local dependence matrix based on the X2 or G2 statistics (Chen &
  Thissen, 1997), `'Q3'` for the correlation between the residuals (Yen,
  1984), and `'JSI'` for the jack-knife slope index (Edwards et al.,
  2018). For the 'LD' and 'LDG2' types, the upper diagonal elements
  represent the standardized residuals in the form of signed Cramers V
  coefficients.

  The remaining types compare the observed and expected frequencies of
  the response patterns: `'exp'` for every observed response pattern,
  and `'expfull'` for every response pattern that is theoretically
  possible

- p.adjust:

  method to use for adjusting all p-values (see
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) for available
  options). Default is `'none'`

- df.p:

  logical; print the degrees of freedom and p-values?

- approx.z:

  logical; transform \\\chi^2(df)\\ information from LD tests into
  approximate z-ratios instead using the transformation \\z=\sqrt{2 \*
  \chi^2} - \sqrt{2 \* df - 1}\\?

- full.scores:

  logical; compute relevant statistics for each subject in the original
  data?

- QMC:

  logical; use quasi-Monte Carlo integration? If `quadpts` is omitted
  the default number of nodes is 5000

- QMC.type:

  see [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for details

- printvalue:

  a numeric value to be specified when using the `type = 'exp'` option.
  Only prints patterns that have standardized residuals greater than
  `abs(printvalue)`. The default (NULL) prints all response patterns

- tables:

  logical; for LD type, return the observed, expected, and standardized
  residual tables for each item combination?

- verbose:

  logical; allow information to be printed to the console?

- Theta:

  a matrix of factor scores used for statistics that require trait
  estimates (i.e., Q3). If supplied, arguments typically passed to
  [`fscores()`](https://philchalmers.github.io/mirt/reference/fscores.md)
  will be ignored and these values will be used instead

- suppress:

  a numeric value used to highlight the pairs of items with the largest
  residuals. Values that are smaller than this (in absolute value) will
  be set to missing. The standardized values are used for LD, LDG2, and
  Q3, and the z-ratios for JSI

- theta_lim:

  range for the integration grid

- quadpts:

  number of quadrature nodes to use. The default is extracted from model
  (if available) or generated automatically if not available

- fold:

  logical; apply the 'folding' described by Edwards et al. (2018) for
  the JSI statistic, so that a single value is given for each pair of
  items?

- upper:

  logical; which portion of the matrix (upper versus lower triangle)
  should the `suppress` argument be applied to?

- technical:

  list of technical arguments when models are re-estimated (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details)

## Details

If the shape of the latent trait distribution was estimated (e.g., using
Davidian curves or empirical histograms), pass
`use_dentype_estimate = TRUE` to use this estimate in the computations
(where applicable).

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chen, W. H. & Thissen, D. (1997). Local dependence indices for item
pairs using item response theory. *Journal of Educational and Behavioral
Statistics, 22*, 265-289.

Edwards, M. C., Houts, C. R. & Cai, L. (2018). A Diagnostic Procedure to
Detect Departures From Local Independence in Item Response Theory
Models. *Psychological Methods, 23*, 138-149.

Yen, W. (1984). Effects of local item dependence on the fit and equating
performance of the three parameter logistic model. *Applied
Psychological Measurement, 8*, 125-145.

## Examples

``` r

# \donttest{

x <- mirt(Science, 1)
residuals(x)
#> LD matrix (lower triangle) and standardized residual correlations (upper triangle)
#> 
#> Upper triangle summary:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.147  -0.136  -0.111  -0.045   0.041   0.153 
#> 
#>         Comfort   Work Future Benefit
#> Comfort         -0.147 -0.101   0.153
#> Work     25.487         0.088  -0.140
#> Future   12.007  9.200         -0.122
#> Benefit  27.363 23.213 17.481        
residuals(x, tables = TRUE)
#> $Comfort_Work
#> $Comfort_Work$Obs
#>    y
#> x     1   2   3   4
#>   1   2   0   1   2
#>   2   2  11  15   4
#>   3  24  71 148  23
#>   4   5  16  42  26
#> 
#> $Comfort_Work$Exp
#>           [,1]      [,2]      [,3]       [,4]
#> [1,]  1.045620  1.788162   1.92440  0.2632806
#> [2,]  5.719017 11.384232  13.62844  1.9737381
#> [3,] 23.320958 69.346256 140.02237 31.7237246
#> [4,]  3.489587 14.116503  50.76419 21.4895270
#> 
#> $Comfort_Work$std_res
#>    y
#> x            1          2          3          4
#>   1  0.9333279 -1.3372217 -0.6663651  3.3847003
#>   2 -1.5551327 -0.1138786  0.3715296  1.4422842
#>   3  0.1406123  0.1985897  0.6741792 -1.5488518
#>   4  0.8085537  0.5013041 -1.2300795  0.9729906
#> 
#> 
#> $Comfort_Future
#> $Comfort_Future$Obs
#>    y
#> x     1   2   3   4
#>   1   2   2   1   0
#>   2   3  11  11   7
#>   3   8  51 155  52
#>   4   1   8  43  37
#> 
#> $Comfort_Future$Exp
#>           [,1]      [,2]       [,3]       [,4]
#> [1,] 0.7681521  1.813589   2.092395  0.3473274
#> [2,] 3.6743898 11.242158  15.083953  2.7049214
#> [3,] 9.1889806 52.384527 148.583995 54.2558030
#> [4,] 0.7510436  6.825720  42.539384 39.7436617
#> 
#> $Comfort_Future$std_res
#>    y
#> x            1          2          3          4
#>   1  1.4055084  0.1384214 -0.7551926 -0.5893449
#>   2 -0.3518183 -0.0722227 -1.0515336  2.6115226
#>   3 -0.3922303 -0.1912933  0.5263549 -0.3062514
#>   4  0.2872703  0.4494667  0.0706225 -0.4352077
#> 
#> 
#> $Comfort_Benefit
#> $Comfort_Benefit$Obs
#>    y
#> x     1   2   3   4
#>   1   4   0   1   0
#>   2   5  10  13   4
#>   3  11  81 133  41
#>   4   1   9  46  33
#> 
#> $Comfort_Benefit$Exp
#>            [,1]      [,2]      [,3]       [,4]
#> [1,]  0.6704564  1.951864   1.96150  0.4376422
#> [2,]  3.6209919 12.163294  13.68596  3.2351712
#> [3,] 14.8475801 71.269935 131.33452 46.9612657
#> [4,]  2.3205043 14.565278  44.80605 28.1679723
#> 
#> $Comfort_Benefit$std_res
#>    y
#> x            1          2          3          4
#>   1  4.0663002 -1.3970912 -0.6865232 -0.6615453
#>   2  0.7246913 -0.6202832 -0.1854231  0.4252219
#>   3 -0.9985270  1.1525574  0.1453278 -0.8698985
#>   4 -0.8668594 -1.4582348  0.1783676  0.9104406
#> 
#> 
#> $Work_Future
#> $Work_Future$Obs
#>    y
#> x     1   2   3   4
#>   1   7  10  14   2
#>   2   3  28  57  10
#>   3   3  31 122  50
#>   4   1   3  17  34
#> 
#> $Work_Future$Exp
#>           [,1]      [,2]      [,3]      [,4]
#> [1,] 4.6030817 12.487710  14.33774  2.146653
#> [2,] 5.7992575 27.798975  52.26783 10.769089
#> [3,] 3.6809344 28.922584 118.02991 55.705970
#> [4,] 0.2992926  3.056724  23.66425 28.430001
#> 
#> $Work_Future$std_res
#>    y
#> x            1          2          3          4
#>   1  1.1171948 -0.7039768 -0.0891946 -0.1000946
#>   2 -1.1624028  0.0381273  0.6545502 -0.2343621
#>   3 -0.3549165  0.3862823  0.3654305 -0.7645019
#>   4  1.2808218 -0.0324443 -1.3699510  1.0446400
#> 
#> 
#> $Work_Benefit
#> $Work_Benefit$Obs
#>    y
#> x     1   2   3   4
#>   1   4   8  12   9
#>   2   6  34  47  11
#>   3   8  52 111  35
#>   4   3   6  23  23
#> 
#> $Work_Benefit$Exp
#>          [,1]      [,2]      [,3]      [,4]
#> [1,] 4.230805 13.165931  13.31818  2.860271
#> [2,] 7.659799 32.188763  44.96462 11.821974
#> [3,] 8.420528 46.930320 106.54397 44.444578
#> [4,] 1.148401  7.665357  26.96128 19.675229
#> 
#> $Work_Benefit$std_res
#>    y
#> x            1          2          3          4
#>   1 -0.1122104 -1.4237142 -0.3612025  3.6303257
#>   2 -0.5997177  0.3192443  0.3035363 -0.2390634
#>   3 -0.1449190  0.7400376  0.4317018 -1.4166845
#>   4  1.7278266 -0.6015077 -0.7628965  0.7495522
#> 
#> 
#> $Future_Benefit
#> $Future_Benefit$Obs
#>    y
#> x     1   2   3   4
#>   1   5   1   6   2
#>   2   5  32  30   5
#>   3   8  53 118  31
#>   4   3  14  39  40
#> 
#> $Future_Benefit$Exp
#>          [,1]      [,2]       [,3]      [,4]
#> [1,] 2.960624  6.703267   4.137144  0.581531
#> [2,] 7.761707 29.145763  29.883517  5.475005
#> [3,] 9.227979 52.774823 109.955223 36.341702
#> [4,] 1.509222 11.326518  47.812160 36.403813
#> 
#> $Future_Benefit$std_res
#>    y
#> x             1           2           3           4
#>   1  1.18523824 -2.20282723  0.91585959  1.86008761
#>   2 -0.99128610  0.52869142  0.02130818 -0.20300475
#>   3 -0.40423858  0.03099630  0.76719559 -0.88608833
#>   4  1.21349051  0.79438147 -1.27442187  0.59603094
#> 
#> 
residuals(x, type = 'exp')
#>    Comfort Work Future Benefit freq    exp std.res
#> 1        1    1      1       1    2  0.124   5.326
#> 2        1    3      2       1    1  0.067   3.605
#> 3        1    4      2       3    1  0.019   7.044
#> 4        1    4      3       1    1  0.006  12.634
#> 5        2    1      1       1    1  0.460   0.796
#> 6        2    1      2       4    1  0.095   2.927
#> 7        2    2      1       1    1  0.351   1.095
#> 8        2    2      2       2    4  2.147   1.265
#> 9        2    2      2       3    2  1.617   0.301
#> 10       2    2      3       1    1  0.376   1.017
#> 11       2    2      3       2    1  1.714  -0.545
#> 12       2    2      3       3    1  2.229  -0.823
#> 13       2    2      4       3    1  0.250   1.499
#> 14       2    3      1       3    1  0.212   1.710
#> 15       2    3      2       2    2  1.545   0.366
#> 16       2    3      2       3    1  1.490  -0.401
#> 17       2    3      3       2    3  2.248   0.502
#> 18       2    3      3       3    3  3.912  -0.461
#> 19       2    3      3       4    2  1.037   0.946
#> 20       2    3      4       1    1  0.041   4.767
#> 21       2    3      4       3    2  0.866   1.218
#> 22       2    4      2       1    1  0.029   5.689
#> 23       2    4      4       3    2  0.260   3.414
#> 24       2    4      4       4    1  0.184   1.899
#> 25       3    1      1       1    1  0.645   0.443
#> 26       3    1      1       3    2  0.639   1.704
#> 27       3    1      2       2    2  3.924  -0.971
#> 28       3    1      2       3    4  3.080   0.524
#> 29       3    1      3       2    5  3.563   0.761
#> 30       3    1      3       3    5  5.096  -0.042
#> 31       3    1      3       4    3  1.161   1.707
#> 32       3    1      4       3    1  0.763   0.271
#> 33       3    1      4       4    1  0.320   1.204
#> 34       3    2      1       2    1  1.780  -0.585
#> 35       3    2      1       4    1  0.154   2.159
#> 36       3    2      2       1    1  2.251  -0.834
#> 37       3    2      2       2   10  8.474   0.524
#> 38       3    2      2       3    7  8.071  -0.377
#> 39       3    2      3       1    1  2.220  -0.819
#> 40       3    2      3       2   16 11.738   1.244
#> 41       3    2      3       3   22 19.586   0.545
#> 42       3    2      3       4    5  4.954   0.021
#> 43       3    2      4       1    1  0.193   1.838
#> 44       3    2      4       2    1  1.290  -0.255
#> 45       3    2      4       3    3  3.772  -0.398
#> 46       3    2      4       4    2  1.716   0.217
#> 47       3    3      1       3    2  0.968   1.049
#> 48       3    3      2       1    1  1.765  -0.576
#> 49       3    3      2       2   13  7.850   1.838
#> 50       3    3      2       3   10  9.772   0.073
#> 51       3    3      2       4    2  1.972   0.020
#> 52       3    3      3       1    5  3.365   0.891
#> 53       3    3      3       2   23 20.449   0.564
#> 54       3    3      3       3   52 45.247   1.004
#> 55       3    3      3       4    8 14.761  -1.760
#> 56       3    3      4       2    7  4.386   1.248
#> 57       3    3      4       3   13 16.976  -0.965
#> 58       3    3      4       4   12 10.329   0.520
#> 59       3    4      1       3    1  0.090   3.040
#> 60       3    4      2       3    1  1.095  -0.091
#> 61       3    4      3       2    2  3.044  -0.598
#> 62       3    4      3       3    4  8.561  -1.559
#> 63       3    4      3       4    4  3.634   0.192
#> 64       3    4      4       1    1  0.160   2.098
#> 65       3    4      4       2    1  1.288  -0.254
#> 66       3    4      4       3    6  6.471  -0.185
#> 67       3    4      4       4    3  5.664  -1.119
#> 68       4    1      1       4    1  0.006  12.592
#> 69       4    1      2       2    1  0.326   1.181
#> 70       4    1      2       4    2  0.057   8.154
#> 71       4    1      3       4    1  0.300   1.277
#> 72       4    2      2       1    1  0.193   1.833
#> 73       4    2      2       3    3  1.017   1.966
#> 74       4    2      3       3    8  4.465   1.673
#> 75       4    2      3       4    2  1.448   0.458
#> 76       4    2      4       2    1  0.433   0.863
#> 77       4    2      4       4    1  1.080  -0.077
#> 78       4    3      2       3    1  1.662  -0.514
#> 79       4    3      3       2    2  4.878  -1.303
#> 80       4    3      3       3   21 14.002   1.870
#> 81       4    3      3       4    3  5.961  -1.213
#> 82       4    3      4       2    2  2.098  -0.068
#> 83       4    3      4       3    5 10.422  -1.680
#> 84       4    3      4       4    8  8.831  -0.280
#> 85       4    4      3       2    1  0.967   0.034
#> 86       4    4      3       3    2  3.567  -0.830
#> 87       4    4      3       4    3  2.058   0.657
#> 88       4    4      4       2    2  0.907   1.147
#> 89       4    4      4       3    6  5.784   0.090
#> 90       4    4      4       4   12  7.469   1.658
residuals(x, suppress = .15)
#> LD matrix (lower triangle) and standardized residual correlations (upper triangle)
#> 
#> Upper triangle summary:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.147  -0.136  -0.111  -0.045   0.041   0.153 
#> 
#>         Comfort Work Future Benefit
#> Comfort                       0.153
#> Work                               
#> Future                             
#> Benefit  27.363                    
residuals(x, df.p = TRUE)
#> Degrees of freedom (lower triangle) and p-values:
#> 
#>         Comfort  Work Future Benefit
#> Comfort         0.002  0.213   0.001
#> Work          9        0.419   0.006
#> Future        9 9.000          0.042
#> Benefit       9 9.000  9.000        
#> 
#> LD matrix (lower triangle) and standardized residual correlations (upper triangle)
#> 
#> Upper triangle summary:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.147  -0.136  -0.111  -0.045   0.041   0.153 
#> 
#>         Comfort   Work Future Benefit
#> Comfort         -0.147 -0.101   0.153
#> Work     25.487         0.088  -0.140
#> Future   12.007  9.200         -0.122
#> Benefit  27.363 23.213 17.481        
residuals(x, df.p = TRUE, p.adjust = 'fdr') # apply FWE control
#> Degrees of freedom (lower triangle) and p-values:
#> 
#>         Comfort  Work Future Benefit
#> Comfort         0.007  0.255   0.007
#> Work          9        0.419   0.011
#> Future        9 9.000          0.063
#> Benefit       9 9.000  9.000        
#> 
#> LD matrix (lower triangle) and standardized residual correlations (upper triangle)
#> 
#> Upper triangle summary:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.147  -0.136  -0.111  -0.045   0.041   0.153 
#> 
#>         Comfort   Work Future Benefit
#> Comfort         -0.147 -0.101   0.153
#> Work     25.487         0.088  -0.140
#> Future   12.007  9.200         -0.122
#> Benefit  27.363 23.213 17.481        

# Pearson's X2 estimate for goodness-of-fit
full_table <- residuals(x, type = 'expfull')
head(full_table)
#>   Comfort Work Future Benefit freq   exp    res
#> 1       1    1      1       1    2 0.124  5.326
#> 2       1    1      1       2    0 0.160 -0.400
#> 3       1    1      1       3    0 0.054 -0.233
#> 4       1    1      1       4    0 0.005 -0.073
#> 5       1    1      2       1    0 0.091 -0.302
#> 6       1    1      2       2    0 0.219 -0.468
X2 <- with(full_table, sum((freq - exp)^2 / exp))
df <- nrow(full_table) - extract.mirt(x, 'nestpars') - 1
p <- pchisq(X2, df = df, lower.tail=FALSE)
data.frame(X2, df, p, row.names='Pearson-X2')
#>                  X2  df            p
#> Pearson-X2 689.2307 239 3.045386e-45

# above FOG test as a function
PearsonX2 <- function(x){
   full_table <- residuals(x, type = 'expfull')
   X2 <- with(full_table, sum((freq - exp)^2 / exp))
   df <- nrow(full_table) - extract.mirt(x, 'nestpars') - 1
   p <- pchisq(X2, df = df, lower.tail=FALSE)
   data.frame(X2, df, p, row.names='Pearson-X2')
}
PearsonX2(x)
#>                  X2  df            p
#> Pearson-X2 689.2307 239 3.045386e-45


# extract results manually
out <- residuals(x, df.p = TRUE, verbose=FALSE)
str(out)
#> List of 2
#>  $ df.p: 'mirt_matrix' num [1:4, 1:4] NA 9 9 9 0.00248 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:4] "Comfort" "Work" "Future" "Benefit"
#>   .. ..$ : chr [1:4] "Comfort" "Work" "Future" "Benefit"
#>  $ LD  : 'mirt_matrix' num [1:4, 1:4] NA 25.487 12.007 27.363 -0.147 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:4] "Comfort" "Work" "Future" "Benefit"
#>   .. ..$ : chr [1:4] "Comfort" "Work" "Future" "Benefit"
out$df.p[1,2]
#> [1] 0.002477461

# with and without supplied factor scores
Theta <- fscores(x)
residuals(x, type = 'Q3', Theta=Theta)
#> Q3 summary statistics:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.320  -0.249  -0.225  -0.190  -0.204   0.085 
#> 
#>         Comfort   Work Future Benefit
#> Comfort   1.000 -0.203 -0.252   0.085
#> Work     -0.203  1.000 -0.209  -0.241
#> Future   -0.252 -0.209  1.000  -0.320
#> Benefit   0.085 -0.241 -0.320   1.000
residuals(x, type = 'Q3', method = 'ML')
#> Q3 summary statistics:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.515  -0.427  -0.357  -0.311  -0.269   0.054 
#> 
#>         Comfort   Work Future Benefit
#> Comfort   1.000 -0.261 -0.420   0.054
#> Work     -0.261  1.000 -0.429  -0.294
#> Future   -0.420 -0.429  1.000  -0.515
#> Benefit   0.054 -0.294 -0.515   1.000

# Edwards et al. (2018) JSI statistic
N <- 250
a <- rnorm(10, 1.7, 0.3)
d <- rnorm(10)
dat <- simdata(a, d, N=250, itemtype = '2PL')

mod <- mirt(dat, 1)
residuals(mod, type = 'JSI')
#> JSI summary statistics:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -1.047  -0.175   0.011   0.012   0.218   1.356 
#> 
#>         Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> Item_1         -0.161  0.054  0.230  0.332 -0.330  0.307 -0.619  0.176  -0.028
#> Item_2  -0.161        -0.471 -0.160  0.320  0.317 -0.180 -0.016  0.412   0.018
#> Item_3   0.054 -0.471        -0.256 -0.506  0.056 -0.177  1.356  0.104  -0.079
#> Item_4   0.230 -0.160 -0.256         0.363 -0.175 -0.141  0.512  0.044  -0.377
#> Item_5   0.332  0.320 -0.506  0.363         0.135 -0.066 -1.047 -0.516   0.866
#> Item_6  -0.330  0.317  0.056 -0.175  0.135         0.047  0.218 -0.007   0.011
#> Item_7   0.307 -0.180 -0.177 -0.141 -0.066  0.047         0.021  0.139  -0.081
#> Item_8  -0.619 -0.016  1.356  0.512 -1.047  0.218  0.021         0.333  -0.051
#> Item_9   0.176  0.412  0.104  0.044 -0.516 -0.007  0.139  0.333         -0.393
#> Item_10 -0.028  0.018 -0.079 -0.377  0.866  0.011 -0.081 -0.051 -0.393        
residuals(mod, type = 'JSI', fold=FALSE) # unfolded
#> JSI summary statistics:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.552  -0.089  -0.003   0.006   0.105   0.690 
#> 
#>         Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> Item_1         -0.102  0.109  0.147  0.128 -0.152  0.223 -0.339  0.079  -0.016
#> Item_2  -0.059        -0.184 -0.084  0.151  0.166 -0.091 -0.010  0.200   0.003
#> Item_3  -0.054 -0.287        -0.089 -0.276 -0.002 -0.147  0.690  0.067  -0.013
#> Item_4   0.083 -0.076 -0.167         0.162 -0.102 -0.100  0.273  0.040  -0.187
#> Item_5   0.204  0.169 -0.230  0.201         0.073 -0.017 -0.552 -0.278   0.491
#> Item_6  -0.178  0.151  0.058 -0.073  0.062         0.026  0.108 -0.004   0.010
#> Item_7   0.084 -0.088 -0.030 -0.042 -0.049  0.022         0.004  0.041  -0.041
#> Item_8  -0.279 -0.007  0.666  0.239 -0.495  0.111  0.017         0.183  -0.045
#> Item_9   0.097  0.212  0.037  0.004 -0.238 -0.003  0.098  0.150         -0.213
#> Item_10 -0.012  0.015 -0.066 -0.190  0.374  0.000 -0.040 -0.006 -0.180        

# LD between items 1-2
aLD <- numeric(10)
aLD[1:2] <- rnorm(2, 2.55, 0.15)
a2 <- cbind(a, aLD)
dat <- simdata(a2, d, N=250, itemtype = '2PL')

mod <- mirt(dat, 1)

# JSI executed in parallel over multiple cores
if(interactive()) mirtCluster()
residuals(mod, type = 'JSI')
#> JSI summary statistics:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -0.853  -0.196   0.009   0.037   0.236   2.155 
#> 
#>         Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> Item_1          2.155 -0.757  0.091 -0.853 -0.639 -0.196  0.095 -0.192   0.413
#> Item_2   2.155        -0.697  0.280 -0.556 -0.688 -0.272 -0.430 -0.121  -0.004
#> Item_3  -0.757 -0.697        -0.192 -0.018  0.479  0.127  0.743  0.305   0.209
#> Item_4   0.091  0.280 -0.192         0.849 -0.184  0.219  0.015  0.045  -0.341
#> Item_5  -0.853 -0.556 -0.018  0.849         1.294  0.236 -0.034  0.186  -0.196
#> Item_6  -0.639 -0.688  0.479 -0.184  1.294        -0.648  0.243 -0.176   0.310
#> Item_7  -0.196 -0.272  0.127  0.219  0.236 -0.648        -0.008  0.415   0.208
#> Item_8   0.095 -0.430  0.743  0.015 -0.034  0.243 -0.008         0.029  -0.102
#> Item_9  -0.192 -0.121  0.305  0.045  0.186 -0.176  0.415  0.029          0.009
#> Item_10  0.413 -0.004  0.209 -0.341 -0.196  0.310  0.208 -0.102  0.009        

# }
```
