# Reverse score items

Reverses the scoring of selected items, so that the lowest category
becomes the highest and vice versa. This is commonly required for
negatively worded items.

## Usage

``` r
reverse.score(data, which, range = NULL, append = ".RS")
```

## Arguments

- data:

  an object of class `data.frame`, `matrix`, or `table` with the
  response patterns

- which:

  names or column numbers of the items in `data` that should be
  reversed. If missing then all columns in `data` will be reverse scored

- range:

  (optional) a named `list` to specify the lowest and highest possible
  scores of each item. Specified names must match the names found in
  `data`, and each element of this list should contain only two values.
  If items specified in `which` are omitted from this list then the
  lowest and highest observed scores will be used instead

- append:

  character vector indicating what to append to the item names that have
  been rescored

## Value

the original `data` object, where the specified items have been replaced
by their reverse scored versions

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

a <- rlnorm(20)
a[c(1,5,10)] <- -a[c(1,5,10)]
diffs <- t(apply(matrix(runif(20*4, .3, 1), 20), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d <- diffs + rnorm(20)
dat <- simdata(a,d,itemtype='graded', N=300)
head(dat)
#>      Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> [1,]      0      1      4      4      0      3      4      4      4       2
#> [2,]      1      1      4      4      0      3      4      2      3       2
#> [3,]      0      3      4      4      0      1      4      4      4       4
#> [4,]      4      3      4      4      0      0      4      4      3       4
#> [5,]      3      3      2      1      0      0      4      1      4       4
#> [6,]      4      3      0      4      4      0      0      4      3       4
#>      Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18 Item_19
#> [1,]       1       4       4       4       4       3       4       4       4
#> [2,]       0       0       4       2       4       0       0       2       3
#> [3,]       0       4       4       4       4       4       4       2       4
#> [4,]       0       0       2       4       3       4       4       2       2
#> [5,]       1       4       0       2       0       4       3       4       3
#> [6,]       3       1       0       0       3       0       0       0       3
#>      Item_20
#> [1,]       4
#> [2,]       4
#> [3,]       0
#> [4,]       3
#> [5,]       1
#> [6,]       0

# \donttest{
# fitted model has negative slopes due to flipped scoring
mod <- mirt(dat)
coef(mod, simplify=TRUE)$items
#>                  a1           d1         d2          d3         d4
#> Item_1   -1.7893736  2.314356458  1.4446363  1.07212097  0.4463267
#> Item_2    1.0787165  0.364450381 -0.4770599 -0.77683363 -1.9013112
#> Item_3    2.0915036  0.898391701  0.4307358 -0.35350149 -1.0537808
#> Item_4    1.0662091  2.310871038  1.6815059  1.13387685  0.4967130
#> Item_5  -12.0154937  1.785538440  1.0616920 -0.19107338 -1.1558826
#> Item_6    0.2946980  0.943136077  0.3799379 -0.10262102 -0.8219068
#> Item_7    4.1265528  0.882835490  0.1150886 -0.40778604 -1.0505224
#> Item_8    0.1452906  1.970914380  1.2741149  0.63881827  0.4089354
#> Item_9    0.4697434  1.272444385  0.3786137  0.01162798 -0.9466225
#> Item_10  -0.3745690  0.760241558  0.4608160  0.04132984 -0.2773906
#> Item_11   0.2519612  0.020555148 -0.2100244 -0.90247858 -1.5785619
#> Item_12   4.3127897 -0.005815698 -0.5384362 -0.76477535 -1.0593260
#> Item_13   2.5177722 -0.423311145 -1.0919458 -1.52926174 -2.4201519
#> Item_14   4.5831136  1.573115890  0.5061885 -0.18573419 -0.9851884
#> Item_15   0.3910518  1.840144230  1.3015578  0.66318002 -0.2823925
#> Item_16   1.4571197 -0.657368648 -1.3747005 -1.48860889 -2.2208396
#> Item_17   3.5823697  1.314476370  0.7717935  0.17345037 -0.7581201
#> Item_18   2.5466105  0.967368453  0.5713023 -0.42989706 -0.7854091
#> Item_19   1.5618407  1.306519239  0.6420964  0.03611309 -0.7647208
#> Item_20   1.1604568  0.801318884  0.1120520 -0.26426750 -0.7022187
plot(mod, type = 'itemscore')

# }

# reverse the scoring for items 1, 5, and 10 only using empirical min/max
revdat <- reverse.score(dat, c('Item_1', 'Item_5', 'Item_10'))
head(revdat)
#>      Item_1.RS Item_2 Item_3 Item_4 Item_5.RS Item_6 Item_7 Item_8 Item_9
#> [1,]         4      1      4      4         4      3      4      4      4
#> [2,]         3      1      4      4         4      3      4      2      3
#> [3,]         4      3      4      4         4      1      4      4      4
#> [4,]         0      3      4      4         4      0      4      4      3
#> [5,]         1      3      2      1         4      0      4      1      4
#> [6,]         0      3      0      4         0      0      0      4      3
#>      Item_10.RS Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18
#> [1,]          2       1       4       4       4       4       3       4       4
#> [2,]          2       0       0       4       2       4       0       0       2
#> [3,]          0       0       4       4       4       4       4       4       2
#> [4,]          0       0       0       2       4       3       4       4       2
#> [5,]          0       1       4       0       2       0       4       3       4
#> [6,]          0       3       1       0       0       3       0       0       0
#>      Item_19 Item_20
#> [1,]       4       4
#> [2,]       3       4
#> [3,]       4       0
#> [4,]       2       3
#> [5,]       3       1
#> [6,]       3       0

# compare
apply(dat[,c(1,5,10)], 2, table)
#>   Item_1 Item_5 Item_10
#> 0     52    135      97
#> 1     32      8      20
#> 2     16     14      30
#> 3     29     10      23
#> 4    171    133     130
apply(revdat[,c(1,5,10)], 2, table)
#>   Item_1.RS Item_5.RS Item_10.RS
#> 0       171       133        130
#> 1        29        10         23
#> 2        16        14         30
#> 3        32         8         20
#> 4        52       135         97

# \donttest{
# slopes all positive now
mod2 <- mirt(revdat)
coef(mod2, simplify=TRUE)$items
#>                    a1          d1          d2          d3         d4
#> Item_1.RS   1.7894822 -0.44825948 -1.07408054 -1.44660384 -2.3163048
#> Item_2      1.0786775  0.36332915 -0.47819226 -0.77796702 -1.9024128
#> Item_3      2.0913707  0.89616536  0.42849876 -0.35572643 -1.0559827
#> Item_4      1.0661206  2.30977395  1.68039139  1.13276569  0.4956020
#> Item_5.RS  12.0117584  1.14257817  0.17803945 -1.07472394 -1.7983494
#> Item_6      0.2946790  0.94283254  0.37963306 -0.10292533 -0.8222084
#> Item_7      4.1261910  0.87833704  0.11054828 -0.41229793 -1.0549938
#> Item_8      0.1452855  1.97076302  1.27396196  0.63866641  0.4087829
#> Item_9      0.4697271  1.27196624  0.37812940  0.01114382 -0.9471030
#> Item_10.RS  0.3745588  0.27699424 -0.04172792 -0.46121540 -0.7606395
#> Item_11     0.2519540  0.02029185 -0.21028677 -0.90274125 -1.5788223
#> Item_12     4.3130603 -0.01068050 -0.54343943 -0.76976120 -1.0643355
#> Item_13     2.5179751 -0.42606532 -1.09475167 -1.53207266 -2.4229518
#> Item_14     4.5827145  1.56818574  0.50120134 -0.19072804 -0.9901415
#> Item_15     0.3910200  1.83974252  1.30115504  0.66278075 -0.2827875
#> Item_16     1.4572042 -0.65898548 -1.37637945 -1.49028548 -2.2224899
#> Item_17     3.5819921  1.31056638  0.76787359  0.16954804 -0.7619538
#> Item_18     2.5464056  0.96460713  0.56853287 -0.43265761 -0.7881630
#> Item_19     1.5617041  1.30487722  0.64043995  0.03446362 -0.7663447
#> Item_20     1.1604189  0.80010787  0.11081646 -0.26550613 -0.7034543
plot(mod2, type = 'itemscore')

# }

# use different empirical scoring information due to options not used
  # 0 score not observed for item 1, though should have been rescored to a 4
dat[dat[,1] == 0, 1] <- 1
table(dat[,1])
#> 
#>   1   2   3   4 
#>  84  16  29 171 

# 4 score not observed for item 5, though should have been rescored to a 0
dat[dat[,5] == 4, 5] <- 3
table(dat[,5])
#> 
#>   0   1   2   3 
#> 135   8  14 143 

# specify theoretical scoring values in the range list
revdat2 <- reverse.score(dat, c('Item_1', 'Item_5', 'Item_10'),
                              range = list(Item_1 = c(0,4), Item_5 = c(0,4)))
head(revdat2)
#>      Item_1.RS Item_2 Item_3 Item_4 Item_5.RS Item_6 Item_7 Item_8 Item_9
#> [1,]         4      1      4      4         4      3      4      4      4
#> [2,]         4      1      4      4         4      3      4      2      3
#> [3,]         4      3      4      4         4      1      4      4      4
#> [4,]         1      3      4      4         4      0      4      4      3
#> [5,]         2      3      2      1         4      0      4      1      4
#> [6,]         1      3      0      4         1      0      0      4      3
#>      Item_10.RS Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18
#> [1,]          2       1       4       4       4       4       3       4       4
#> [2,]          2       0       0       4       2       4       0       0       2
#> [3,]          0       0       4       4       4       4       4       4       2
#> [4,]          0       0       0       2       4       3       4       4       2
#> [5,]          0       1       4       0       2       0       4       3       4
#> [6,]          0       3       1       0       0       3       0       0       0
#>      Item_19 Item_20
#> [1,]       4       4
#> [2,]       3       4
#> [3,]       4       0
#> [4,]       2       3
#> [5,]       3       1
#> [6,]       3       0
table(dat[,1])
#> 
#>   1   2   3   4 
#>  84  16  29 171 
table(revdat2[,1])
#> 
#>   1   2   3   4 
#> 171  29  16  84 

table(dat[,5])
#> 
#>   0   1   2   3 
#> 135   8  14 143 
table(revdat2[,5])
#> 
#>   1   2   3   4 
#> 143  14   8 135 

```
