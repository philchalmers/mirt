# Function to generate empirical unidimensional item and test plots

Given a dataset containing item responses this function will construct
empirical graphics using the observed responses, potentially conditioned
on the (reduced) total/composite score. When individual item plots are
requested then the total score will be formed without the item of
interest (i.e., the total score without that item).

## Usage

``` r
empirical_plot(
  data,
  which.items = NULL,
  type = "prop",
  group = NULL,
  smooth = FALSE,
  sort = FALSE,
  formula = resp ~ s(TS, k = 5),
  org.data = NULL,
  ts_fun = rowSums,
  discrim.cut = 0.2,
  main = NULL,
  par.strip.text = list(cex = 0.7),
  devAskNewPage = interactive(),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)

eplot(
  data,
  which.items = NULL,
  type = "prop",
  group = NULL,
  smooth = FALSE,
  sort = FALSE,
  formula = resp ~ s(TS, k = 5),
  org.data = NULL,
  ts_fun = rowSums,
  discrim.cut = 0.2,
  main = NULL,
  par.strip.text = list(cex = 0.7),
  devAskNewPage = interactive(),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)
```

## Arguments

- data:

  a `data.frame` or `matrix` of item responses (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  typical input)

- which.items:

  a numeric vector indicating which items to plot in a faceted image
  plot. If NULL then empirical test plots will be constructed instead

- type:

  character vector specifying type of plot to draw, some of which change
  as a function of the `which.item` input.

  'prop' (default)

  :   cumulative total-score proportions. If `which.items` specified
      then item-level conditional proportions are instead plotted
      against the reduced total scores

  'hist'

  :   histogram of total scores

  'cor'

  :   heatmap of correlations. `...` arguments are passed to
      [`plot_cors`](https://philchalmers.github.io/mirt/reference/plot_cors.md)

  'cordiff'

  :   heatmap of correlations differences (limited to cases when `group`
      has exactly two levels). `...` arguments are passed to
      [`plot_cors`](https://philchalmers.github.io/mirt/reference/plot_cors.md)

  'bar'

  :   barplot of total scores

  'freq'

  :   item response frequencies (supports `which.item`)

  'discrim'

  :   reduced item-total correlations to visualize discrimination
      effects

  'difficulty'

  :   mean/proportion of each item

  'discrim_diff'

  :   reduced item-total correlation against item difficulty

  'alpha_rm'

  :   effect on coefficient alpha if item were removed

  'boxplot'

  :   conditional boxplots of reduced total scores (supports
      `which.items`)

  'bubble'

  :   bivariate frequency bubble plots (requires that `which.items` is
      exactly of length two)

- group:

  (optional) grouping variable to be paired with `data` input to create
  comparisons across discrete population subsets

- smooth:

  logical; include a GAM smoother instead of the raw proportions?
  Default is FALSE

- sort:

  logical; when applicable, sort the items first (e.g., in
  discrimination plot)?

- formula:

  formula used for the GAM smoother

- org.data:

  identical to `data`, but contains the "unscored" response options
  (e.g., the original coding in a multiple-choice test). Used in various
  item-level plots for diagnostic purposes, such as in distractor
  analyses. This will also automatically add size and linetype changes
  to highlight the detected scored categories

- ts_fun:

  similar to the same argument in
  [`itemstats`](https://philchalmers.github.io/mirt/reference/itemstats.md)

- discrim.cut:

  horizontal cut-off line to use when `type = 'discrim'`. Default is .2
  (to omit, use `NA`)

- main:

  the main title for the plot. If NULL an internal default will be used

- par.strip.text:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- devAskNewPage:

  for plots that return multiple graphics, should there be user prompts?

- par.settings:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- auto.key:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- ...:

  additional arguments to be passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html) and
  [`coef()`](https://rdrr.io/r/stats/coef.html)

## Details

Note that some of these plot types should only be used for
unidimensional tests with monotonically increasing item response
functions. If monotonicity is not true for all items, however, then
these plots may serve as a visual diagnostic tool so long as the
majority of items are indeed monotonic.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`itemstats`](https://philchalmers.github.io/mirt/reference/itemstats.md),
[`itemplot`](https://philchalmers.github.io/mirt/reference/itemplot.md),
[`itemGAM`](https://philchalmers.github.io/mirt/reference/itemGAM.md),
[`plot_cors`](https://philchalmers.github.io/mirt/reference/plot_cors.md)

## Examples

``` r

# \donttest{

SAT12[SAT12 == 8] <- NA
data <- key2binary(SAT12,
   key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))

# test plot
empirical_plot(data)


# alias shorthand
eplot(data, type = 'cor')


eplot(data, type = 'cor')

eplot(data, type = 'hist')

eplot(data, type = 'hist', ts_fun=rowMeans)

eplot(data, type = 'hist', breaks=20)

eplot(data, type = 'bar')

eplot(data, type = 'discrim')

eplot(data, type = 'discrim', sort=TRUE)

eplot(data, type = 'difficulty')

eplot(data, type = 'difficulty', sort=TRUE)

eplot(data, type = 'discrim_diff')

eplot(data, type = 'alpha_rm')

eplot(data, type = 'freq')



# items 1, 2 and 5
eplot(data, c(1, 2, 5), type = 'freq')

eplot(data, c(1, 2, 5))

eplot(data, c(1, 2, 5), smooth = TRUE)

eplot(data, c(1, 2, 5), type = 'boxplot')

eplot(data, c(1, 2), type = 'bubble')

eplot(data, c(1, 5), type = 'bubble')


# replace weird looking items with unscored versions for diagnostics
eplot(data, 32)

data2 <- data
data2[,32] <- SAT12[,32]
eplot(data2, 32)

eplot(data2, 32, smooth = TRUE)


# alternatively, distractor analyses using original dataset
eplot(data, which.items=32, org.data=SAT12)

eplot(data, which.items=32, org.data=SAT12, smooth=TRUE)

eplot(data, which.items=1:12, org.data=SAT12, smooth=TRUE)

eplot(data, which.items=13:32, org.data=SAT12, smooth=TRUE)


# example where item 32 has two correct scoring keys, and item 31
# is incorrectly scored (perhaps miskeyed)
key <- cbind(c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,1,5),
             c(rep(NA, 31), 3))
data2 <- key2binary(SAT12, key=key)

# item 30 is correct, but 31 proportions do not climb. Item 32 has two
# highlighted correct answers
eplot(data2, which.items=30:32, org.data=SAT12)

eplot(data2, which.items=30:32, org.data=SAT12, smooth=TRUE)



#################
# polytomous response data
eplot(Science)

eplot(Science, type = 'cor')

eplot(cbind(Science,
   Science + sample(-1:1, prod(dim(Science)), replace=TRUE)), type = 'cor')

eplot(Science, type = 'hist', breaks=20)

eplot(Science, type = 'freq')

eplot(Science, type = 'difficulty')

eplot(Science, type = 'discrim_diff')

eplot(Science, type = 'boxplot')


# item-level
eplot(Science, c(1, 2), type = 'bubble')

eplot(Science, c(1, 3), type = 'bubble')

eplot(Science, which.items = 1:4, type = 'prop')

eplot(Science, which.items = 1:4, type = 'prop', smooth=TRUE)


# last plot very similar to model-based approach (though conditioned
#   on reduced total scores rather than scaled latent trait)
mod <- mirt(Science)
plot(mod, type='trace')


# when missing values present
Science[1:3, 1] <- NA
Science[6:8, 2] <- NA
eplot(Science, type = 'freq')



#####################
# Using the group input

# single factor
set.seed(12345)
a <- matrix(abs(rnorm(15,1,.3)), ncol=1)
d <- matrix(rnorm(15,0,.7),ncol=1)
itemtype <- rep('2PL', nrow(a))
N <- 1000
dataset1 <- simdata(a, d, N, itemtype)
dataset2 <- simdata(a, d, N, itemtype, mu = .1, sigma = matrix(1.5))
data <- rbind(dataset1, dataset2)
group <- c(rep('D1', N), rep('D2', N))

# test plot
eplot(data, group=group)

eplot(data, type = 'cor', group=group)



# this is likely more useful
eplot(data, type = 'cordiff', group=group)


eplot(data, type = 'hist', group=group)

eplot(data, type = 'hist', ts_fun=rowMeans, group=group)

eplot(data, type = 'hist', breaks=20, group=group)

eplot(data, type = 'bar', group=group)

eplot(data, type = 'discrim', group=group)

eplot(data, type = 'discrim', sort=TRUE, group=group)

eplot(data, type = 'difficulty', group=group)

eplot(data, type = 'difficulty', sort=TRUE, group=group)

eplot(data, type = 'discrim_diff', group=group)

eplot(data, type = 'alpha_rm', group=group)

eplot(data, type = 'freq', group=group)


# }
```
