# Plot item and test scores without fitting a model

Draws a variety of plots for exploring item response data before fitting
an IRT model, such as the distribution of the total scores, item
difficulties, and how the responses to each item relate to the total
score. When individual items are plotted, the total score is computed
without the item of interest.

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

  a numeric vector indicating which items to plot. If NULL then plots
  for the whole test will be constructed instead

- type:

  character vector specifying type of plot to draw, some of which change
  as a function of the `which.items` input.

  'prop' (default)

  :   cumulative total-score proportions. If `which.items` is specified
      then the proportion of people selecting each category is plotted
      against the total scores instead

  'hist'

  :   histogram of total scores

  'cor'

  :   heatmap of correlations. `...` arguments are passed to
      [`plot_cors`](https://philchalmers.github.io/mirt/reference/plot_cors.md)

  'cordiff'

  :   heatmap of the difference between the correlations in two groups
      (requires that `group` has exactly two levels). `...` arguments
      are passed to
      [`plot_cors`](https://philchalmers.github.io/mirt/reference/plot_cors.md)

  'bar'

  :   barplot of total scores

  'freq'

  :   item response frequencies (supports `which.items`)

  'discrim'

  :   correlation between each item and the total score (without the
      item), to show how well the items discriminate

  'difficulty'

  :   mean/proportion of each item

  'discrim_diff'

  :   item-total correlations plotted against item difficulty

  'alpha_rm'

  :   coefficient alpha if each item were removed

  'boxplot'

  :   boxplots of the total scores for each response category (supports
      `which.items`)

  'bubble'

  :   bubble plot of the response frequencies for a pair of items
      (requires that `which.items` has a length of two)

- group:

  (optional) grouping variable, of the same length as the rows in
  `data`, used to compare groups

- smooth:

  logical; include a GAM smoother instead of the raw proportions?
  Default is FALSE

- sort:

  logical; when applicable, sort the items first (e.g., in
  discrimination plot)?

- formula:

  formula used for the GAM smoother

- org.data:

  identical to `data`, but containing the original responses before they
  were scored (e.g., the options chosen in a multiple-choice test). Used
  in various item-level plots to inspect the incorrect options
  (distractors). The scored categories are highlighted using different
  sizes and line types

- ts_fun:

  function used to compute the total scores (see
  [`itemstats`](https://philchalmers.github.io/mirt/reference/itemstats.md))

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

Several of these plots assume that all items measure the same trait, and
that people with higher trait levels obtain higher scores. If this is
true for most of the items, the plots are also useful for spotting the
items for which it is not.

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
