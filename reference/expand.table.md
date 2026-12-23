# Expand a table of response patterns to a full dataset

Converts a summary table, where each unique response pattern is listed
once with the number of times it was observed, into a full dataset with
one row per person. By default the frequencies are assumed to be in the
rightmost column, though this can be modified.

## Usage

``` r
expand.table(tabdata, freq = colnames(tabdata)[ncol(tabdata)], sample = FALSE)
```

## Arguments

- tabdata:

  An object of class `data.frame` or `matrix` with the unique response
  patterns and their frequencies in the rightmost column (though see
  `freq` for details on how to omit this column)

- freq:

  either a character string giving the name of the column in `tabdata`
  that contains the frequencies (defaults to the rightmost column), or
  an integer vector of length `nrow(tabdata)` containing the frequencies
  themselves. For the latter, `tabdata` should only include the unique
  response patterns

- sample:

  logical; randomly reorder the rows in the expanded table? This only
  changes the order of the rows, not their content

## Value

a numeric matrix with one row per person

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

data(LSAT7)
head(LSAT7) # frequency in right-most column
#>   Item.1 Item.2 Item.3 Item.4 Item.5 freq
#> 1      0      0      0      0      0   12
#> 2      0      0      0      0      1   19
#> 3      0      0      0      1      0    1
#> 4      0      0      0      1      1    7
#> 5      0      0      1      0      0    3
#> 6      0      0      1      0      1   19
LSAT7full <- expand.table(LSAT7)
head(LSAT7full)
#>   Item.1 Item.2 Item.3 Item.4 Item.5
#> 1      0      0      0      0      0
#> 2      0      0      0      0      0
#> 3      0      0      0      0      0
#> 4      0      0      0      0      0
#> 5      0      0      0      0      0
#> 6      0      0      0      0      0
dim(LSAT7full)
#> [1] 1000    5

# randomly switch rows in the expanded response table
LSAT7samp <- expand.table(LSAT7, sample = TRUE)
head(LSAT7samp)
#>   Item.1 Item.2 Item.3 Item.4 Item.5
#> 1      1      1      1      1      1
#> 2      1      1      1      1      1
#> 3      1      0      1      1      1
#> 4      0      0      1      0      1
#> 5      1      1      1      1      1
#> 6      1      0      1      0      1
colMeans(LSAT7full)
#> Item.1 Item.2 Item.3 Item.4 Item.5 
#>  0.828  0.658  0.772  0.606  0.843 
colMeans(LSAT7samp) #equal
#> Item.1 Item.2 Item.3 Item.4 Item.5 
#>  0.828  0.658  0.772  0.606  0.843 

#--------

# \donttest{
# Generate data from separate response pattern matrix and freq vector
# The following uses Table 2.1 from de Ayala (2009)
f <- c(691,2280,242,235,158,184,1685,1053,134,462,92,65,571,79,87,41,1682,702,
       370,63,626,412,166,52,28,15,2095,1219,500,187,40,3385)

pat <- matrix(c(
   0, 0, 0, 0, 0,
   1, 0, 0, 0, 0,
   0, 1, 0, 0, 0,
   0, 0, 1, 0, 0,
   0, 0, 0, 1, 0,
   0, 0, 0, 0, 1,
   1, 1, 0, 0, 0,
   1, 0, 1, 0, 0,
   0, 1, 1, 0, 0,
   1, 0, 0, 1, 0,
   0, 1, 0, 1, 0,
   0, 0, 1, 1, 0,
   1, 0, 0, 0, 1,
   0, 1, 0, 0, 1,
   0, 0, 1, 0, 1,
   0, 0, 0, 1, 1,
   1, 1, 1, 0, 0,
   1, 1, 0, 1, 0,
   1, 0, 1, 1, 0,
   0, 1, 1, 1, 0,
   1, 1, 0, 0, 1,
   1, 0, 1, 0, 1,
   1, 0, 0, 1, 1,
   0, 1, 1, 0, 1,
   0, 1, 0, 1, 1,
   0, 0, 1, 1, 1,
   1, 1, 1, 1, 0,
   1, 1, 1, 0, 1,
   1, 1, 0, 1, 1,
   1, 0, 1, 1, 1,
   0, 1, 1, 1, 1,
   1, 1, 1, 1, 1), ncol=5, byrow=TRUE)

colnames(pat) <- paste0('Item.', 1:5)
head(pat)
#>      Item.1 Item.2 Item.3 Item.4 Item.5
#> [1,]      0      0      0      0      0
#> [2,]      1      0      0      0      0
#> [3,]      0      1      0      0      0
#> [4,]      0      0      1      0      0
#> [5,]      0      0      0      1      0
#> [6,]      0      0      0      0      1

table2.1 <- expand.table(pat, freq = f)
dim(table2.1)
#> [1] 19601     5

# }

```
