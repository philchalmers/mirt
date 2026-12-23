# Convert Likert-scale labels to integers

Converts responses stored as text or factors (e.g., "Agree", "Disagree")
to the integer values required by the functions in this package.

## Usage

``` r
likert2int(x, levels = NULL)
```

## Arguments

- x:

  a matrix of character values or data.frame of character/factor vectors

- levels:

  a named vector giving the integer value for each response label (e.g.,
  `c('Disagree' = 1, 'Neutral' = 2, 'Agree' = 3)`). If omitted, the
  order of the levels in each factor variable is used

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`key2binary`](https://philchalmers.github.io/mirt/reference/key2binary.md),
[`poly2dich`](https://philchalmers.github.io/mirt/reference/poly2dich.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

# simulate data

dat1 <- matrix(sample(c('Disagree', 'Strongly Disagree', 'Agree',
                        'Neutral', 'Strongly Agree'), 1000*5, replace=TRUE),
               nrow=1000, ncol=5)
dat1[2,2] <- dat1[3,3] <- dat1[1,3] <- NA # NAs added for flavour
dat2 <- matrix(sample(c('D', 'SD', 'A', 'N', 'SA'), 1000*5, replace=TRUE),
               nrow=1000, ncol=5)
dat <- cbind(dat1, dat2)

# separately
intdat1 <- likert2int(dat1)
head(dat1)
#>      [,1]                [,2]             [,3]       [,4]            
#> [1,] "Disagree"          "Disagree"       NA         "Strongly Agree"
#> [2,] "Strongly Agree"    NA               "Neutral"  "Agree"         
#> [3,] "Agree"             "Disagree"       NA         "Agree"         
#> [4,] "Strongly Disagree" "Agree"          "Agree"    "Strongly Agree"
#> [5,] "Neutral"           "Strongly Agree" "Disagree" "Agree"         
#> [6,] "Strongly Agree"    "Agree"          "Agree"    "Strongly Agree"
#>      [,5]               
#> [1,] "Strongly Agree"   
#> [2,] "Disagree"         
#> [3,] "Strongly Agree"   
#> [4,] "Agree"            
#> [5,] "Agree"            
#> [6,] "Strongly Disagree"
head(intdat1)
#>   V1 V2 V3 V4 V5
#> 1 NA NA NA NA NA
#> 2 NA NA NA NA NA
#> 3 NA NA NA NA NA
#> 4 NA NA NA NA NA
#> 5 NA NA NA NA NA
#> 6 NA NA NA NA NA

# more useful with explicit levels
lvl1 <- c('Strongly Disagree'=1, 'Disagree'=2, 'Neutral'=3, 'Agree'=4,
          'Strongly Agree'=5)
intdat1 <- likert2int(dat1, levels = lvl1)
head(dat1)
#>      [,1]                [,2]             [,3]       [,4]            
#> [1,] "Disagree"          "Disagree"       NA         "Strongly Agree"
#> [2,] "Strongly Agree"    NA               "Neutral"  "Agree"         
#> [3,] "Agree"             "Disagree"       NA         "Agree"         
#> [4,] "Strongly Disagree" "Agree"          "Agree"    "Strongly Agree"
#> [5,] "Neutral"           "Strongly Agree" "Disagree" "Agree"         
#> [6,] "Strongly Agree"    "Agree"          "Agree"    "Strongly Agree"
#>      [,5]               
#> [1,] "Strongly Agree"   
#> [2,] "Disagree"         
#> [3,] "Strongly Agree"   
#> [4,] "Agree"            
#> [5,] "Agree"            
#> [6,] "Strongly Disagree"
head(intdat1)
#>   V1 V2 V3 V4 V5
#> 1  2  2 NA  5  5
#> 2  5 NA  3  4  2
#> 3  4  2 NA  4  5
#> 4  1  4  4  5  4
#> 5  3  5  2  4  4
#> 6  5  4  4  5  1

# second data
lvl2 <- c('SD'=1, 'D'=2, 'N'=3, 'A'=4, 'SA'=5)
intdat2 <- likert2int(dat2, levels = lvl2)
head(dat2)
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] "SD" "A"  "N"  "N"  "A" 
#> [2,] "A"  "SA" "N"  "A"  "SA"
#> [3,] "D"  "A"  "SA" "N"  "SD"
#> [4,] "D"  "A"  "N"  "SA" "A" 
#> [5,] "A"  "SA" "A"  "D"  "D" 
#> [6,] "D"  "N"  "A"  "SD" "A" 
head(intdat2)
#>   V1 V2 V3 V4 V5
#> 1  1  4  3  3  4
#> 2  4  5  3  4  5
#> 3  2  4  5  3  1
#> 4  2  4  3  5  4
#> 5  4  5  4  2  2
#> 6  2  3  4  1  4

# full dataset (using both mapping schemes)
intdat <- likert2int(dat, levels = c(lvl1, lvl2))
head(dat)
#>      [,1]                [,2]             [,3]       [,4]            
#> [1,] "Disagree"          "Disagree"       NA         "Strongly Agree"
#> [2,] "Strongly Agree"    NA               "Neutral"  "Agree"         
#> [3,] "Agree"             "Disagree"       NA         "Agree"         
#> [4,] "Strongly Disagree" "Agree"          "Agree"    "Strongly Agree"
#> [5,] "Neutral"           "Strongly Agree" "Disagree" "Agree"         
#> [6,] "Strongly Agree"    "Agree"          "Agree"    "Strongly Agree"
#>      [,5]                [,6] [,7] [,8] [,9] [,10]
#> [1,] "Strongly Agree"    "SD" "A"  "N"  "N"  "A"  
#> [2,] "Disagree"          "A"  "SA" "N"  "A"  "SA" 
#> [3,] "Strongly Agree"    "D"  "A"  "SA" "N"  "SD" 
#> [4,] "Agree"             "D"  "A"  "N"  "SA" "A"  
#> [5,] "Agree"             "A"  "SA" "A"  "D"  "D"  
#> [6,] "Strongly Disagree" "D"  "N"  "A"  "SD" "A"  
head(intdat)
#>   V1 V2 V3 V4 V5 V6 V7 V8 V9 V10
#> 1  2  2 NA  5  5  1  4  3  3   4
#> 2  5 NA  3  4  2  4  5  3  4   5
#> 3  4  2 NA  4  5  2  4  5  3   1
#> 4  1  4  4  5  4  2  4  3  5   4
#> 5  3  5  2  4  4  4  5  4  2   2
#> 6  5  4  4  5  1  2  3  4  1   4


#####
# data.frame as input with ordered factors

dat1 <- data.frame(dat1)
dat2 <- data.frame(dat2)
dat.old <- cbind(dat1, dat2)
colnames(dat.old) <- paste0('Item_', 1:10)
str(dat.old) # factors are leveled alphabetically by default
#> 'data.frame':    1000 obs. of  10 variables:
#>  $ Item_1 : chr  "Disagree" "Strongly Agree" "Agree" "Strongly Disagree" ...
#>  $ Item_2 : chr  "Disagree" NA "Disagree" "Agree" ...
#>  $ Item_3 : chr  NA "Neutral" NA "Agree" ...
#>  $ Item_4 : chr  "Strongly Agree" "Agree" "Agree" "Strongly Agree" ...
#>  $ Item_5 : chr  "Strongly Agree" "Disagree" "Strongly Agree" "Agree" ...
#>  $ Item_6 : chr  "SD" "A" "D" "D" ...
#>  $ Item_7 : chr  "A" "SA" "A" "A" ...
#>  $ Item_8 : chr  "N" "N" "SA" "N" ...
#>  $ Item_9 : chr  "N" "A" "N" "SA" ...
#>  $ Item_10: chr  "A" "SA" "SD" "A" ...

# create explicit ordering in factor variables
for(i in 1:ncol(dat1))
   levels(dat1[[i]]) <- c('Strongly Disagree', 'Disagree', 'Neutral', 'Agree',
                          'Strongly Agree')

for(i in 1:ncol(dat2))
   levels(dat2[[i]]) <- c('SD', 'D', 'N', 'A', 'SA')

dat <- cbind(dat1, dat2)
colnames(dat) <- colnames(dat.old)
str(dat) # note ordering
#> 'data.frame':    1000 obs. of  10 variables:
#>  $ Item_1 : chr  "Disagree" "Strongly Agree" "Agree" "Strongly Disagree" ...
#>   ..- attr(*, "levels")= chr [1:5] "Strongly Disagree" "Disagree" "Neutral" "Agree" ...
#>  $ Item_2 : chr  "Disagree" NA "Disagree" "Agree" ...
#>   ..- attr(*, "levels")= chr [1:5] "Strongly Disagree" "Disagree" "Neutral" "Agree" ...
#>  $ Item_3 : chr  NA "Neutral" NA "Agree" ...
#>   ..- attr(*, "levels")= chr [1:5] "Strongly Disagree" "Disagree" "Neutral" "Agree" ...
#>  $ Item_4 : chr  "Strongly Agree" "Agree" "Agree" "Strongly Agree" ...
#>   ..- attr(*, "levels")= chr [1:5] "Strongly Disagree" "Disagree" "Neutral" "Agree" ...
#>  $ Item_5 : chr  "Strongly Agree" "Disagree" "Strongly Agree" "Agree" ...
#>   ..- attr(*, "levels")= chr [1:5] "Strongly Disagree" "Disagree" "Neutral" "Agree" ...
#>  $ Item_6 : chr  "SD" "A" "D" "D" ...
#>   ..- attr(*, "levels")= chr [1:5] "SD" "D" "N" "A" ...
#>  $ Item_7 : chr  "A" "SA" "A" "A" ...
#>   ..- attr(*, "levels")= chr [1:5] "SD" "D" "N" "A" ...
#>  $ Item_8 : chr  "N" "N" "SA" "N" ...
#>   ..- attr(*, "levels")= chr [1:5] "SD" "D" "N" "A" ...
#>  $ Item_9 : chr  "N" "A" "N" "SA" ...
#>   ..- attr(*, "levels")= chr [1:5] "SD" "D" "N" "A" ...
#>  $ Item_10: chr  "A" "SA" "SD" "A" ...
#>   ..- attr(*, "levels")= chr [1:5] "SD" "D" "N" "A" ...

intdat <- likert2int(dat)
head(dat)
#>              Item_1         Item_2   Item_3         Item_4            Item_5
#> 1          Disagree       Disagree     <NA> Strongly Agree    Strongly Agree
#> 2    Strongly Agree           <NA>  Neutral          Agree          Disagree
#> 3             Agree       Disagree     <NA>          Agree    Strongly Agree
#> 4 Strongly Disagree          Agree    Agree Strongly Agree             Agree
#> 5           Neutral Strongly Agree Disagree          Agree             Agree
#> 6    Strongly Agree          Agree    Agree Strongly Agree Strongly Disagree
#>   Item_6 Item_7 Item_8 Item_9 Item_10
#> 1     SD      A      N      N       A
#> 2      A     SA      N      A      SA
#> 3      D      A     SA      N      SD
#> 4      D      A      N     SA       A
#> 5      A     SA      A      D       D
#> 6      D      N      A     SD       A
head(intdat)
#>   Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> 1      2      2     NA      5      5      1      4      3      3       4
#> 2      5     NA      3      4      2      4      5      3      4       5
#> 3      4      2     NA      4      5      2      4      5      3       1
#> 4      1      4      4      5      4      2      4      3      5       4
#> 5      3      5      2      4      4      4      5      4      2       2
#> 6      5      4      4      5      1      2      3      4      1       4

# }
```
