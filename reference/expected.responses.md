# Expected item responses given latent trait estimates

Computes the response that each person would be expected to give to each
item, based on their latent trait estimate (e.g., from
[`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md)).
Comparing these to the observed responses helps locate which items were
answered in an unusual way (e.g., a person with a high trait estimate
who selected a very low category on one item). Whereas
[`personfit`](https://philchalmers.github.io/mirt/reference/personfit.md)
summarizes the fit of a person's whole response pattern, this function
describes the individual responses.

## Usage

``` r
expected.responses(
  x,
  Theta,
  response.pattern = NULL,
  aberrant = FALSE,
  cutoff = 0.05,
  rotate = "oblimin",
  Target = NULL
)
```

## Arguments

- x:

  an estimated model of class `SingleGroupClass`, `MultipleGroupClass`,
  or `DiscreteClass`

- Theta:

  a matrix of latent trait estimates with one row per person, typically
  from
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md).
  Columns that are not latent traits (e.g., the standard errors from
  `full.scores.SE = TRUE`) are ignored if the matrix has column names.
  For [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md)
  models these are the posterior classification probabilities, and the
  expected responses are averaged over the classes. Infinite estimates
  (e.g., from `method = 'ML'`) are replaced by -20 or 20

- response.pattern:

  an optional matrix or data.frame of observed responses matching the
  rows of `Theta`, required for `aberrant = TRUE` if `Theta` was
  obtained with the `response.pattern` input in
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md).
  By default the data used to fit the model are used

- aberrant:

  logical; return a `data.frame` containing the unexpected responses
  instead of the matrix of expected responses?

- cutoff:

  responses with a probability less than or equal to this value are
  returned when `aberrant = TRUE`. Use 1 to return all observed
  responses

- rotate, Target:

  rotation used to obtain `Theta`; only relevant for exploratory models.
  These must match the inputs that were passed to
  [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md),
  and have the same defaults

## Value

By default, a matrix of expected responses with one row per person and
one column per item, on the same scale as the data (see `mins` in
[`extract.mirt`](https://philchalmers.github.io/mirt/reference/extract.mirt.md)).
Rows with missing trait estimates are `NA`.

If `aberrant = TRUE`, a `data.frame` with one row per flagged response,
sorted from the least to most probable, containing

- person:

  row number in `Theta`

- item:

  item name

- observed:

  observed response

- expected:

  expected response

- std.resid:

  standardized residual, where negative values indicate a response lower
  than expected

- prob:

  probability of a response at least this extreme (see Details)

## Details

Use `aberrant = TRUE` to list only the unexpected responses. For each
observed response this finds the probability of a response at least as
extreme, in the same direction, for a person with the given trait
estimate. For dichotomous items this is simply the probability of the
observed response. More formally, for an observed response \\x\\ with
expected value \\E(X\|\theta)\\ this is \\P(X \le x \| \theta)\\ when
\\x \< E(X\|\theta)\\, and \\P(X \ge x \| \theta)\\ otherwise. These
probabilities are easier to interpret than standardized residuals, which
can look large for single items even when the response is not unusual;
for instance, a standardized residual beyond 2 in absolute value for a
dichotomous item only requires a response with a probability below .20.

The flagged responses are intended for screening rather than as formal
tests. Many responses are evaluated at once, so some will be flagged
even when the model is correct. Also, because each response contributed
to its person's trait estimate, unusual responses can look less unusual
than they are, particularly in short tests.

Expected values assume that the item categories are ordered, and are
therefore not meaningful for unordered items (e.g.,
`itemtype = 'nominal'` applied to unordered categories). For count
itemtypes with no upper bound (e.g., `'poisson'`) all counts larger than
those observed in the data are treated as one category, as in
[`expected.item`](https://philchalmers.github.io/mirt/reference/expected.item.md).

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md),
[`personfit`](https://philchalmers.github.io/mirt/reference/personfit.md),
[`expected.item`](https://philchalmers.github.io/mirt/reference/expected.item.md),
[`expected.test`](https://philchalmers.github.io/mirt/reference/expected.test.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

mod <- mirt(Science, 1)
Theta <- fscores(mod)
head(expected.responses(mod, Theta)) # expected
#>       Comfort     Work   Future  Benefit
#> [1,] 3.209530 2.914070 3.216539 3.007542
#> [2,] 3.125346 2.775563 3.043391 2.871956
#> [3,] 2.911490 2.347641 2.520050 2.483832
#> [4,] 2.911490 2.347641 2.520050 2.483832
#> [5,] 3.304512 3.052351 3.430185 3.146590
#> [6,] 3.278242 3.015462 3.370072 3.109360
head(Science) # observed
#>   Comfort Work Future Benefit
#> 1       4    4      3       2
#> 2       3    3      3       3
#> 3       3    2      2       3
#> 4       3    2      2       3
#> 5       3    4      4       1
#> 6       4    4      3       3

# least expected responses given the trait estimates
out <- expected.responses(mod, Theta, aberrant = TRUE)
head(out)
#>   person    item observed expected std.resid       prob
#> 1    357 Comfort        1 3.012747 -3.909508 0.01213750
#> 2      5 Benefit        1 3.146590 -3.160314 0.01497759
#> 3     24 Comfort        1 2.952123 -3.720518 0.01601177
#> 4     95 Comfort        2 3.432870 -2.647652 0.01941722
#> 5    127  Future        1 2.690117 -2.982002 0.02223182
#> 6     58    Work        4 2.201552  2.356732 0.02363019

# complete response pattern for the first flagged person
Science[out$person[1], ]
#>     Comfort Work Future Benefit
#> 357       1    4      3       1
Theta[out$person[1], ]
#>         F1 
#> -0.4454626 

# \donttest{

# high ability person who misses the easiest item
set.seed(1)
a <- matrix(rlnorm(20, .2, .2))
d <- matrix(seq(-2, 2, length.out = 20))
dat <- simdata(a, d, 1000, itemtype = '2PL')
dat[1, ] <- c(rep(1, 19), 0)
mod <- mirt(dat, 1)
Theta <- fscores(mod)
Theta[1, ]
#>       F1 
#> 1.872976 
out <- expected.responses(mod, Theta, aberrant = TRUE)
subset(out, person == 1)
#>   person    item observed  expected std.resid        prob
#> 1      1 Item_20        0 0.9913951 -10.73375 0.008604855

# number of unexpected responses for each item
table(out$item)
#> 
#>  Item_1 Item_11 Item_15 Item_17 Item_18 Item_19  Item_2 Item_20  Item_3  Item_5 
#>       7       1       2       1       3       2       2       7       1       2 
#>  Item_7  Item_8 
#>       1       1 

# response patterns that were not used to fit the model
newdat <- rbind(rep(0:1, each = 10), rep(1:0, each = 10))
Theta <- fscores(mod, response.pattern = newdat)
expected.responses(mod, Theta)
#>         Item_1    Item_2    Item_3    Item_4    Item_5    Item_6    Item_7
#> [1,] 0.1184091 0.1534289 0.2016937 0.2047681 0.2632487 0.2597594 0.3238304
#> [2,] 0.1166454 0.1511587 0.1996379 0.2003631 0.2596890 0.2566895 0.3192270
#>         Item_8    Item_9   Item_10   Item_11   Item_12   Item_13   Item_14
#> [1,] 0.3510006 0.4095062 0.4634644 0.5131180 0.5769781 0.6390587 0.6905406
#> [2,] 0.3461457 0.4042366 0.4593652 0.5074229 0.5724199 0.6349866 0.6877049
#>        Item_15   Item_16   Item_17   Item_18   Item_19   Item_20
#> [1,] 0.6970289 0.7568832 0.8010654 0.8339076 0.8358087 0.8757181
#> [2,] 0.6924328 0.7538852 0.7982589 0.8306583 0.8330842 0.8734343
expected.responses(mod, Theta, response.pattern = newdat,
                   aberrant = TRUE, cutoff = .15)
#>   person    item observed  expected std.resid      prob
#> 1      2  Item_1        1 0.1166454  2.751907 0.1166454
#> 2      2 Item_20        0 0.8734343 -2.626982 0.1265657

# }
```
