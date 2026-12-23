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
#> [1,]      0      1      0      4      1      2      4      4      4       3
#> [2,]      1      0      4      4      2      0      0      1      4       4
#> [3,]      3      4      0      3      0      3      0      0      0       4
#> [4,]      0      0      0      4      2      1      0      2      0       4
#> [5,]      4      1      2      4      0      0      0      4      0       4
#> [6,]      0      2      0      4      0      0      0      0      0       3
#>      Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18 Item_19
#> [1,]       2       4       0       0       0       4       3       4       4
#> [2,]       0       3       0       3       4       2       0       0       4
#> [3,]       4       2       0       4       2       4       0       4       4
#> [4,]       0       1       0       4       3       1       0       4       0
#> [5,]       2       3       0       3       0       3       2       4       4
#> [6,]       0       2       0       3       2       2       0       0       4
#>      Item_20
#> [1,]       0
#> [2,]       0
#> [3,]       3
#> [4,]       0
#> [5,]       4
#> [6,]       0

# \donttest{
# fitted model has negative slopes due to flipped scoring
mod <- mirt(dat)
coef(mod, simplify=TRUE)$items
#>                  a1         d1          d2          d3         d4
#> Item_1  -0.50498856  0.3341771 -0.28306010 -0.84168521 -1.4658906
#> Item_2   1.19404629  0.5436189 -0.29924595 -1.13798108 -1.5526532
#> Item_3   1.59740006  0.6635126  0.27389219 -0.50768171 -1.0766901
#> Item_4   0.08111284  2.5387225  2.05922513  1.28830730  0.2977442
#> Item_5  -0.28453595  0.6843007  0.01683096 -0.48099464 -0.9368463
#> Item_6   2.48822399  1.3279865  0.40085750 -0.47747134 -1.4405270
#> Item_7   1.28069187 -0.2440800 -0.86801390 -1.59423866 -2.2258848
#> Item_8   2.10019773  2.1539565  1.59787143  1.25220005  0.3514922
#> Item_9   0.95392227  0.3189704 -0.05814148 -0.65568097 -1.5291082
#> Item_10 -0.47900812  2.7349858  1.80943059  1.12768566  0.7054669
#> Item_11  2.51013565 -0.1408793 -0.82838592 -1.41156896 -2.1164570
#> Item_12  1.38549186  1.7793032  0.79985174  0.03634357 -0.4315288
#> Item_13  1.67182833 -1.0353431 -1.26574526 -2.29105039 -2.5881861
#> Item_14  0.08532616  2.2355210  1.51594164  1.08049089  0.5032381
#> Item_15 -0.04256879  1.0817806  0.72396396 -0.10672226 -0.3916679
#> Item_16  0.55080684  2.3675435  1.55189150  0.62176890 -0.2101947
#> Item_17  0.76744571  1.4765054  1.14034813  0.59808999 -0.2039928
#> Item_18  2.32035446  3.1817461  2.18844550  1.48079749  0.7833563
#> Item_19  1.01079943  2.8304691  2.26553583  1.77324621  0.9476025
#> Item_20  0.55322889 -0.2545413 -0.70638943 -1.35761069 -2.1342703
plot(mod, type = 'itemscore')

# }

# reverse the scoring for items 1, 5, and 10 only using empirical min/max
revdat <- reverse.score(dat, c('Item_1', 'Item_5', 'Item_10'))
head(revdat)
#>      Item_1.RS Item_2 Item_3 Item_4 Item_5.RS Item_6 Item_7 Item_8 Item_9
#> [1,]         4      1      0      4         3      2      4      4      4
#> [2,]         3      0      4      4         2      0      0      1      4
#> [3,]         1      4      0      3         4      3      0      0      0
#> [4,]         4      0      0      4         2      1      0      2      0
#> [5,]         0      1      2      4         4      0      0      4      0
#> [6,]         4      2      0      4         4      0      0      0      0
#>      Item_10.RS Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18
#> [1,]          1       2       4       0       0       0       4       3       4
#> [2,]          0       0       3       0       3       4       2       0       0
#> [3,]          0       4       2       0       4       2       4       0       4
#> [4,]          0       0       1       0       4       3       1       0       4
#> [5,]          0       2       3       0       3       0       3       2       4
#> [6,]          1       0       2       0       3       2       2       0       0
#>      Item_19 Item_20
#> [1,]       4       0
#> [2,]       4       0
#> [3,]       4       3
#> [4,]       0       0
#> [5,]       4       4
#> [6,]       4       0

# compare
apply(dat[,c(1,5,10)], 2, table)
#>   Item_1 Item_5 Item_10
#> 0    127    101      20
#> 1     44     47      25
#> 2     37     36      31
#> 3     33     30      25
#> 4     59     86     199
apply(revdat[,c(1,5,10)], 2, table)
#>   Item_1.RS Item_5.RS Item_10.RS
#> 0        59        86        199
#> 1        33        30         25
#> 2        37        36         31
#> 3        44        47         25
#> 4       127       101         20

# \donttest{
# slopes all positive now
mod2 <- mirt(revdat)
coef(mod2, simplify=TRUE)$items
#>                     a1         d1          d2          d3         d4
#> Item_1.RS   0.50501202  1.4657837  0.84157842  0.28295300 -0.3342816
#> Item_2      1.19411137  0.5433764 -0.29948954 -1.13823267 -1.5528983
#> Item_3      1.59749063  0.6631672  0.27355221 -0.50802718 -1.0770240
#> Item_4      0.08111743  2.5387053  2.05920806  1.28829082  0.2977282
#> Item_5.RS   0.28455055  0.9367858  0.48093411 -0.01689164 -0.6843602
#> Item_6      2.48833883  1.3274647  0.40035075 -0.47798480 -1.4410101
#> Item_7      1.28076774 -0.2443422 -0.86827554 -1.59450580 -2.2261473
#> Item_8      2.10019894  2.1534211  1.59734746  1.25167632  0.3510211
#> Item_9      0.95397628  0.3187680 -0.05834213 -0.65588432 -1.5293063
#> Item_10.RS  0.47903642 -0.7055647 -1.12778440 -1.80953077 -2.7350858
#> Item_11     2.51030289 -0.1413973 -0.82889834 -1.41209410 -2.1169687
#> Item_12     1.38554929  1.7790121  0.79956027  0.03604752 -0.4318157
#> Item_13     1.67198658 -1.0357368 -1.26614210 -2.29146392 -2.5885990
#> Item_14     0.08533111  2.2355027  1.51592329  1.08047282  0.5032205
#> Item_15    -0.04257186  1.0817899  0.72397327 -0.10671297 -0.3916586
#> Item_16     0.55083007  2.3674300  1.55177913  0.62165694 -0.2103045
#> Item_17     0.76747542  1.4763314  1.14017731  0.59792118 -0.2041529
#> Item_18     2.32029551  3.1811065  2.18783064  1.48020327  0.7828068
#> Item_19     1.01082164  2.8302255  2.26529370  1.77300980  0.9473802
#> Item_20     0.55325366 -0.2546557 -0.70650396 -1.35772615 -2.1343840
plot(mod2, type = 'itemscore')

# }

# use different empirical scoring information due to options not used
  # 0 score not observed for item 1, though should have been rescored to a 4
dat[dat[,1] == 0, 1] <- 1
table(dat[,1])
#> 
#>   1   2   3   4 
#> 171  37  33  59 

# 4 score not observed for item 5, though should have been rescored to a 0
dat[dat[,5] == 4, 5] <- 3
table(dat[,5])
#> 
#>   0   1   2   3 
#> 101  47  36 116 

# specify theoretical scoring values in the range list
revdat2 <- reverse.score(dat, c('Item_1', 'Item_5', 'Item_10'),
                              range = list(Item_1 = c(0,4), Item_5 = c(0,4)))
head(revdat2)
#>      Item_1.RS Item_2 Item_3 Item_4 Item_5.RS Item_6 Item_7 Item_8 Item_9
#> [1,]         4      1      0      4         3      2      4      4      4
#> [2,]         4      0      4      4         2      0      0      1      4
#> [3,]         2      4      0      3         4      3      0      0      0
#> [4,]         4      0      0      4         2      1      0      2      0
#> [5,]         1      1      2      4         4      0      0      4      0
#> [6,]         4      2      0      4         4      0      0      0      0
#>      Item_10.RS Item_11 Item_12 Item_13 Item_14 Item_15 Item_16 Item_17 Item_18
#> [1,]          1       2       4       0       0       0       4       3       4
#> [2,]          0       0       3       0       3       4       2       0       0
#> [3,]          0       4       2       0       4       2       4       0       4
#> [4,]          0       0       1       0       4       3       1       0       4
#> [5,]          0       2       3       0       3       0       3       2       4
#> [6,]          1       0       2       0       3       2       2       0       0
#>      Item_19 Item_20
#> [1,]       4       0
#> [2,]       4       0
#> [3,]       4       3
#> [4,]       0       0
#> [5,]       4       4
#> [6,]       4       0
table(dat[,1])
#> 
#>   1   2   3   4 
#> 171  37  33  59 
table(revdat2[,1])
#> 
#>   1   2   3   4 
#>  59  33  37 171 

table(dat[,5])
#> 
#>   0   1   2   3 
#> 101  47  36 116 
table(revdat2[,5])
#> 
#>   1   2   3   4 
#> 116  36  47 101 

```
