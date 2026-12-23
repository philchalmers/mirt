# SAT12: grade 12 science assessment test

Responses to a 32-item multiple-choice science test (SAT) for grade 12
students, covering chemistry, biology, and physics. Obtained from the
TESTFACT manual (Wood et al., 2003). The data contain the options that
were selected, and must be scored before fitting models for dichotomous
items (see
[`key2binary`](https://philchalmers.github.io/mirt/reference/key2binary.md)).
The scoring key for these data is \[1, 4, 5, 2, 3, 1, 2, 1, 3, 1, 2, 4,
2, 1, 5, 3, 4, 4, 1, 4, 3, 3, 4, 1, 3, 5, 1, 3, 1, 5, 4, 5\],
respectively. However, careful analysis using the nominal response model
suggests that the scoring key for item 32 may be incorrect, and should
be changed from 5 to 3.

## References

Wood, R., Wilson, D. T., Gibbons, R. D., Schilling, S. G., Muraki, E., &
Bock, R. D. (2003). TESTFACT 4 for Windows: Test Scoring, Item
Statistics, and Full-information Item Factor Analysis \[Computer
software\]. Lincolnwood, IL: Scientific Software International.

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

itemstats(SAT12, use_ts = FALSE)
#> $overall
#>     N
#> 1 600
#> 
#> $itemstats
#>           N K  mean    sd
#> Item.1  600 6 2.497 1.188
#> Item.2  600 6 3.385 1.356
#> Item.3  600 6 3.212 1.534
#> Item.4  600 6 2.762 1.370
#> Item.5  600 6 2.868 0.911
#> Item.6  600 5 2.358 1.135
#> Item.7  600 6 2.422 0.908
#> Item.8  600 6 2.925 1.370
#> Item.9  600 5 2.907 0.567
#> Item.10 600 6 2.320 1.490
#> Item.11 600 5 2.017 0.199
#> Item.12 600 6 3.642 1.184
#> Item.13 600 5 2.317 0.956
#> Item.14 600 6 1.798 1.432
#> Item.15 600 6 4.535 1.087
#> Item.16 600 6 3.368 1.135
#> Item.17 600 5 3.968 0.343
#> Item.18 600 6 3.020 1.514
#> Item.19 600 5 1.900 1.053
#> Item.20 600 6 3.870 0.483
#> Item.21 600 6 2.937 0.554
#> Item.22 600 5 2.985 0.442
#> Item.23 600 6 2.755 1.437
#> Item.24 600 6 1.502 1.037
#> Item.25 600 6 2.740 1.380
#> Item.26 600 6 3.923 1.265
#> Item.27 600 6 1.240 0.766
#> Item.28 600 6 3.262 0.937
#> Item.29 600 6 2.285 1.306
#> Item.30 600 6 3.703 1.553
#> Item.31 600 6 3.788 0.899
#> Item.32 600 6 3.023 1.303
#> 

# score the data (missing scored as 0)
head(SAT12)
#>   Item.1 Item.2 Item.3 Item.4 Item.5 Item.6 Item.7 Item.8 Item.9 Item.10
#> 1      1      4      5      2      3      1      2      1      3       1
#> 2      3      4      2      8      3      3      2      8      3       1
#> 3      1      4      5      4      3      2      2      3      3       2
#> 4      2      4      4      2      3      3      2      4      3       2
#> 5      2      4      5      2      3      2      2      1      1       2
#> 6      1      4      3      1      3      2      2      3      3       1
#>   Item.11 Item.12 Item.13 Item.14 Item.15 Item.16 Item.17 Item.18 Item.19
#> 1       2       4       2       1       5       3       4       4       1
#> 2       2       8       2       1       5       2       4       1       1
#> 3       2       1       3       1       5       5       4       1       3
#> 4       2       4       2       1       5       2       4       1       3
#> 5       2       4       2       1       5       4       4       5       1
#> 6       2       3       2       1       5       5       4       4       1
#>   Item.20 Item.21 Item.22 Item.23 Item.24 Item.25 Item.26 Item.27 Item.28
#> 1       4       3       3       4       1       3       5       1       3
#> 2       4       3       3       8       1       8       4       1       4
#> 3       4       3       3       1       1       3       4       1       3
#> 4       4       3       1       5       2       5       4       1       3
#> 5       4       3       3       3       1       1       5       1       3
#> 6       4       3       3       4       1       1       4       1       4
#>   Item.29 Item.30 Item.31 Item.32
#> 1       1       5       4       5
#> 2       5       8       4       8
#> 3       4       4       4       1
#> 4       4       2       4       2
#> 5       1       2       4       1
#> 6       2       3       4       3
dat <- key2binary(SAT12,
    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
head(dat)
#>      Item.1 Item.2 Item.3 Item.4 Item.5 Item.6 Item.7 Item.8 Item.9 Item.10
#> [1,]      1      1      1      1      1      1      1      1      1       1
#> [2,]      0      1      0      0      1      0      1      0      1       1
#> [3,]      1      1      1      0      1      0      1      0      1       0
#> [4,]      0      1      0      1      1      0      1      0      1       0
#> [5,]      0      1      1      1      1      0      1      1      0       0
#> [6,]      1      1      0      0      1      0      1      0      1       1
#>      Item.11 Item.12 Item.13 Item.14 Item.15 Item.16 Item.17 Item.18 Item.19
#> [1,]       1       1       1       1       1       1       1       1       1
#> [2,]       1       0       1       1       1       0       1       0       1
#> [3,]       1       0       0       1       1       0       1       0       0
#> [4,]       1       1       1       1       1       0       1       0       0
#> [5,]       1       1       1       1       1       0       1       0       1
#> [6,]       1       0       1       1       1       0       1       1       1
#>      Item.20 Item.21 Item.22 Item.23 Item.24 Item.25 Item.26 Item.27 Item.28
#> [1,]       1       1       1       1       1       1       1       1       1
#> [2,]       1       1       1       0       1       0       0       1       0
#> [3,]       1       1       1       0       1       1       0       1       1
#> [4,]       1       1       0       0       0       0       0       1       1
#> [5,]       1       1       1       0       1       0       1       1       1
#> [6,]       1       1       1       1       1       0       0       1       0
#>      Item.29 Item.30 Item.31 Item.32
#> [1,]       1       1       1       1
#> [2,]       0       0       1       0
#> [3,]       0       0       1       0
#> [4,]       0       0       1       0
#> [5,]       1       0       1       0
#> [6,]       0       0       1       0
itemstats(dat)
#> $overall
#>    N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  600     18.202    5.054     0.795 0.798     2.272  0.108 0.075
#> 
#> $itemstats
#>           N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item.1  600 2 0.283 0.451     0.300 0.158       0.793
#> Item.2  600 2 0.568 0.496     0.464 0.270       0.785
#> Item.3  600 2 0.280 0.449     0.371 0.184       0.789
#> Item.4  600 2 0.378 0.485     0.235 0.145       0.796
#> Item.5  600 2 0.620 0.486     0.340 0.197       0.791
#> Item.6  600 2 0.160 0.367     0.351 0.185       0.791
#> Item.7  600 2 0.760 0.427     0.289 0.200       0.793
#> Item.8  600 2 0.202 0.402     0.233 0.116       0.795
#> Item.9  600 2 0.885 0.319     0.127 0.095       0.798
#> Item.10 600 2 0.422 0.494     0.383 0.205       0.789
#> Item.11 600 2 0.983 0.128     0.156 0.085       0.797
#> Item.12 600 2 0.415 0.493     0.076 0.054       0.803
#> Item.13 600 2 0.662 0.474     0.358 0.220       0.790
#> Item.14 600 2 0.723 0.448     0.333 0.211       0.791
#> Item.15 600 2 0.817 0.387     0.325 0.201       0.792
#> Item.16 600 2 0.413 0.493     0.278 0.154       0.794
#> Item.17 600 2 0.963 0.188     0.202 0.133       0.796
#> Item.18 600 2 0.352 0.478     0.508 0.290       0.783
#> Item.19 600 2 0.548 0.498     0.314 0.164       0.792
#> Item.20 600 2 0.873 0.333     0.318 0.187       0.792
#> Item.21 600 2 0.915 0.279     0.136 0.088       0.798
#> Item.22 600 2 0.935 0.247     0.238 0.147       0.795
#> Item.23 600 2 0.313 0.464     0.253 0.145       0.795
#> Item.24 600 2 0.728 0.445     0.346 0.198       0.791
#> Item.25 600 2 0.375 0.485     0.297 0.163       0.793
#> Item.26 600 2 0.460 0.499     0.489 0.288       0.783
#> Item.27 600 2 0.862 0.346     0.367 0.209       0.791
#> Item.28 600 2 0.530 0.500     0.383 0.192       0.789
#> Item.29 600 2 0.340 0.474     0.324 0.202       0.791
#> Item.30 600 2 0.440 0.497     0.159 0.092       0.799
#> Item.31 600 2 0.833 0.373     0.419 0.271       0.788
#> Item.32 600 2 0.162 0.368     0.037 0.053       0.802
#> 

# score the data, missing (value of 8) treated as NA
SAT12missing <- SAT12
SAT12missing[SAT12missing == 8] <- NA
dat <- key2binary(SAT12missing,
    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
head(dat)
#>      Item.1 Item.2 Item.3 Item.4 Item.5 Item.6 Item.7 Item.8 Item.9 Item.10
#> [1,]      1      1      1      1      1      1      1      1      1       1
#> [2,]      0      1      0     NA      1      0      1     NA      1       1
#> [3,]      1      1      1      0      1      0      1      0      1       0
#> [4,]      0      1      0      1      1      0      1      0      1       0
#> [5,]      0      1      1      1      1      0      1      1      0       0
#> [6,]      1      1      0      0      1      0      1      0      1       1
#>      Item.11 Item.12 Item.13 Item.14 Item.15 Item.16 Item.17 Item.18 Item.19
#> [1,]       1       1       1       1       1       1       1       1       1
#> [2,]       1      NA       1       1       1       0       1       0       1
#> [3,]       1       0       0       1       1       0       1       0       0
#> [4,]       1       1       1       1       1       0       1       0       0
#> [5,]       1       1       1       1       1       0       1       0       1
#> [6,]       1       0       1       1       1       0       1       1       1
#>      Item.20 Item.21 Item.22 Item.23 Item.24 Item.25 Item.26 Item.27 Item.28
#> [1,]       1       1       1       1       1       1       1       1       1
#> [2,]       1       1       1      NA       1      NA       0       1       0
#> [3,]       1       1       1       0       1       1       0       1       1
#> [4,]       1       1       0       0       0       0       0       1       1
#> [5,]       1       1       1       0       1       0       1       1       1
#> [6,]       1       1       1       1       1       0       0       1       0
#>      Item.29 Item.30 Item.31 Item.32
#> [1,]       1       1       1       1
#> [2,]       0      NA       1      NA
#> [3,]       0       0       1       0
#> [4,]       0       0       1       0
#> [5,]       1       0       1       0
#> [6,]       0       0       1       0

# potentially better scoring for item 32 (based on nominal model finding)
dat <- key2binary(SAT12,
    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,3))

# fit 2PL model to each item
mod <- mirt(dat)
plot(mod)

itemfit(mod)
#>       item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item.1 22.083      18      0.019  0.228
#> 2   Item.2 19.864      17      0.017  0.281
#> 3   Item.3  9.965      17      0.000  0.905
#> 4   Item.4 31.476      19      0.033  0.036
#> 5   Item.5 27.276      19      0.027  0.098
#> 6   Item.6 31.831      16      0.041  0.011
#> 7   Item.7 18.126      18      0.003  0.447
#> 8   Item.8 19.514      17      0.016  0.300
#> 9   Item.9 12.969      19      0.000  0.840
#> 10 Item.10 18.951      18      0.009  0.395
#> 11 Item.11  1.438       3      0.000  0.697
#> 12 Item.12 13.756      21      0.000  0.880
#> 13 Item.13 20.771      18      0.016  0.291
#> 14 Item.14 20.996      18      0.017  0.280
#> 15 Item.15 21.586      16      0.024  0.157
#> 16 Item.16 14.872      19      0.000  0.731
#> 17 Item.17 13.112      10      0.023  0.217
#> 18 Item.18 18.183      15      0.019  0.253
#> 19 Item.19 19.950      19      0.009  0.398
#> 20 Item.20 14.831      14      0.010  0.390
#> 21 Item.21 21.599      17      0.021  0.201
#> 22 Item.22 12.707      12      0.010  0.391
#> 23 Item.23 26.227      19      0.025  0.124
#> 24 Item.24 14.766      16      0.000  0.542
#> 25 Item.25 19.590      19      0.007  0.420
#> 26 Item.26 11.547      16      0.000  0.775
#> 27 Item.27  9.354      13      0.000  0.746
#> 28 Item.28 20.873      18      0.016  0.286
#> 29 Item.29 22.651      19      0.018  0.253
#> 30 Item.30 24.892      20      0.020  0.206
#> 31 Item.31 13.107      12      0.012  0.361
#> 32 Item.32 23.508      20      0.017  0.265

# fit monotonic spline model to items 4 through 6 to improve fit
itemtype <- rep('2PL', 32)
itemtype[4:6] <- 'monospline'
mod_mspline <- mirt(dat, itemtype = itemtype)
anova(mod, mod_mspline)
#>                  AIC    SABIC       HQ      BIC    logLik     X2 df     p
#> mod         19372.78 19451.00 19482.32 19654.18 -9622.389                
#> mod_mspline 19366.76 19452.32 19486.58 19674.55 -9613.382 18.013  6 0.006

plot(mod, which.items=4:6, type = 'trace')

plot(mod_mspline, which.items=4:6, type = 'trace')


# }
```
