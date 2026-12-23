# Plot test-level functions of a fitted model

Draws plots that show how the whole test behaves across the latent
trait, such as the expected total score, the test information, standard
errors, and reliability, as well as the response curves of all items at
once. To examine a single item in more detail see
[`itemplot`](https://philchalmers.github.io/mirt/reference/itemplot.md).

## Usage

``` r
# S4 method for class 'DiscreteClass,missing'
plot(
  x,
  which.items = 1:extract.mirt(x, "nitems"),
  facet_items = TRUE,
  type = "b",
  profile = FALSE,
  par.strip.text = list(cex = 0.7),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)

# S4 method for class 'MixedClass,missing'
plot(x, y, ...)

# S4 method for class 'MixtureClass,missing'
plot(x, collapse = FALSE, ...)

# S4 method for class 'MultipleGroupClass,missing'
plot(
  x,
  y,
  type = "score",
  npts = 200,
  drop2 = TRUE,
  degrees = 45,
  which.items = 1:extract.mirt(x, "nitems"),
  rot = list(xaxis = -70, yaxis = 30, zaxis = 10),
  facet_items = TRUE,
  theta_lim = c(-6, 6),
  par.strip.text = list(cex = 0.7),
  gen.diff_type = "IRF",
  add.ylab2 = TRUE,
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)

# S4 method for class 'SingleGroupClass,missing'
plot(
  x,
  y,
  type = "score",
  npts = 200,
  drop2 = TRUE,
  degrees = 45,
  theta_lim = c(-6, 6),
  which.items = 1:extract.mirt(x, "nitems"),
  gen.diff_type = "IRF",
  MI = 0,
  CI = 0.95,
  rot = list(xaxis = -70, yaxis = 30, zaxis = 10),
  facet_items = TRUE,
  main = NULL,
  drape = TRUE,
  colorkey = TRUE,
  ehist.cut = 1e-10,
  add.ylab2 = TRUE,
  par.strip.text = list(cex = 0.7),
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  profile = FALSE,
  ...
)
```

## Arguments

- x:

  an object of class `SingleGroupClass`, `MultipleGroupClass`,
  `MixtureClass`, or `DiscreteClass`. Note that not every `type` is
  available for every class (see the `type` argument and the Details
  section)

- which.items:

  numeric vector indicating which items to be used when plotting.
  Default is to use all available items

- facet_items:

  logical; apply grid of plots across items? If `FALSE`, items will be
  placed in one plot for each group

- type:

  type of plot to view. Not all types are supported for every object
  class or number of latent dimensions; see the Details section for
  which types are available for each class. Can be

  `'score'`

  :   expected total score

  `'info'`

  :   test information function

  `'SE'`

  :   test standard error function

  `'infoSE'`

  :   a combined test information and standard error plot

  `'rxx'`

  :   reliability function

  `'trace'`

  :   probability of each response category, for each item

  `'itemscore'`

  :   expected score for each item

  `'infotrace'`

  :   information function for each item

  `'infocontour'`

  :   test information contour plot

  `'scorecontour'`

  :   expected total score contour plot

  `'SEcontour'`

  :   test standard error contour plot

  `'posteriorTheta'`

  :   posterior for the latent trait distribution

  `'gen.difficulty'`

  :   plots items by generalized difficulty estimates (see
      [`gen.difficulty`](https://philchalmers.github.io/mirt/reference/gen.difficulty.md))

  `'EAPsum'`

  :   compares the observed total scores to their expected values, based
      on the EAP for sum-scores method (see
      [`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md))

  `'RE'`

  :   relative efficiency of each group's test information function
      compared to the first group (`MultipleGroupClass` objects only)

  Note that if `dentype = 'empiricalhist'` was used in estimation then
  the type `'empiricalhist'` also will be available to generate the
  empirical histogram plot, and if `dentype = 'Davidian-#'` was used
  then the type `'Davidian'` will also be available to generate the
  curve estimates at the quadrature nodes used during estimation.

  For `DiscreteClass` objects (from
  [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md))
  this argument is instead passed to
  [`xyplot`](https://rdrr.io/pkg/lattice/man/xyplot.html) as the lattice
  plotting type (default is `'b'`, for both points and lines)

- profile:

  logical; provide a profile plot of response probabilities (objects
  returned from
  [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md)
  only)

- par.strip.text:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- par.settings:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- auto.key:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- ...:

  additional arguments to be passed to lattice

- y:

  an arbitrary missing argument required for `R CMD check`

- collapse:

  logical; for `MixtureClass` objects only. If `FALSE` (default) the
  latent classes are plotted as separate groups using the
  `MultipleGroupClass` method, and therefore only the `type`s supported
  for multiple-group objects are available. If `TRUE`, the functions are
  combined into a single curve weighted by the estimated mixing
  proportions

- npts:

  number of points used to draw the plot. Larger values make plots look
  smoother

- drop2:

  logical; for dichotomous items, only plot the curve for the second
  (e.g., correct) response category? The curve for the first category is
  redundant as the two sum to 1

- degrees:

  numeric value ranging from 0 to 90 indicating the direction, relative
  to the first dimension, in which the information is computed for
  multidimensional models. If a vector is used then a bubble plot is
  created with the summed information across the angles specified (e.g.,
  `degrees = seq(0, 90, by=10)`)

- rot:

  allows rotation of the 3D graphics

- theta_lim:

  lower and upper limits of the latent trait (theta) to be evaluated,
  and is used in conjunction with `npts`

- gen.diff_type:

  argument passed to `type` in
  [`gen.difficulty`](https://philchalmers.github.io/mirt/reference/gen.difficulty.md)

- add.ylab2:

  logical argument passed to lattice. Default generated automatically

- MI:

  number of plausible parameter sets to draw when adding confidence
  intervals to the plot. If greater than 0 the interval is drawn as a
  shaded region. Requires that the model was fitted with `SE = TRUE`

- CI:

  a number from 0 to 1 indicating the confidence interval to select when
  MI input is used. Default uses the 95% confidence (CI = .95)

- main:

  argument passed to lattice. Default generated automatically

- drape:

  logical argument passed to lattice. Default generated automatically

- colorkey:

  logical argument passed to lattice. Default generated automatically

- ehist.cut:

  a probability value indicating a threshold for excluding cases in
  empirical histogram plots. Values larger than the default will include
  more points in the tails of the plot, potentially squishing the 'meat'
  of the plot to take up less area than visually desired

## Details

The plot `type`s that are available depend on the class of the object
supplied and on the number of latent dimensions in the model. Supplying
a `type` that is not supported for a given object will result in an
error.

- `SingleGroupClass`:

  Models with up to three latent dimensions can be plotted. For
  unidimensional models all types listed above are supported, except
  `'infocontour'`, `'SEcontour'`, `'scorecontour'`, and `'RE'`. For
  two-dimensional models the supported types are `'info'`,
  `'infocontour'`, `'SE'`, `'SEcontour'`, `'score'`, `'scorecontour'`,
  `'trace'`, `'itemscore'`, `'infotrace'`, and `'EAPsum'`. For
  three-dimensional models the supported types are `'info'`,
  `'infocontour'`, `'SE'`, `'SEcontour'`, `'score'`, `'scorecontour'`,
  and `'EAPsum'`. The `MI` confidence interval option is only available
  for unidimensional models

- `MultipleGroupClass`:

  Models with up to two latent dimensions can be plotted, where each
  group's function is drawn as a separate curve (or panel). For
  unidimensional models the supported types are `'info'`, `'SE'`,
  `'infoSE'`, `'RE'`, `'score'`, `'trace'`, `'itemscore'`,
  `'infotrace'`, `'gen.difficulty'`, `'EAPsum'`, `'empiricalhist'`, and
  `'Davidian'`. For `'infoSE'` the information functions are drawn with
  solid lines and the standard error functions with dashed lines. For
  two-dimensional models the supported types are `'info'`,
  `'infocontour'`, `'SE'`, `'RE'`, `'score'`, and `'EAPsum'`. The types
  `'rxx'`, `'SEcontour'`, `'scorecontour'`, and `'posteriorTheta'` are
  not currently supported, nor is the `MI` argument. To obtain these
  plots for a specific group, extract the group first with
  [`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md)
  and use the `SingleGroupClass` method (e.g.,
  `plot(extract.group(x, 1), type = 'rxx')`)

- `MixtureClass`:

  When `collapse = FALSE` the latent classes are treated as groups and
  the `MultipleGroupClass` types apply. When `collapse = TRUE` the
  supported types are `'info'`, `'SE'`, `'infoSE'`, `'trace'`,
  `'score'`, `'itemscore'`, `'infocontour'`, `'SEcontour'`,
  `'infotrace'`, and `'scorecontour'`

- `DiscreteClass`:

  Only plots of the class-conditional response probabilities are
  available (optionally as profile plots via `profile = TRUE`), and
  `type` is passed to lattice instead. Multiple-group latent class
  models are not currently supported

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Examples

``` r

# \donttest{
x <- mirt(Science, SE=TRUE)
plot(x)

plot(x, type = 'info')

plot(x, type = 'infotrace')

plot(x, type = 'infotrace', facet_items = FALSE)

plot(x, type = 'infoSE')

plot(x, type = 'rxx')

plot(x, type = 'posteriorTheta')

plot(x, type = 'gen.difficulty')


# confidence interval plots when information matrix computed
plot(x)

plot(x, MI=100)

plot(x, type='info', MI=100)

plot(x, type='SE', MI=100)

plot(x, type='rxx', MI=100)


# use the directlabels package to put labels on tracelines
library(directlabels)
plt <- plot(x, type = 'trace')
direct.label(plt, 'top.points')


# additional modifications can be made via update().
# See ?update.trellis for further documentation
plt

update(plt, ylab = expression(Prob(theta)),
            main = "Item Traceline Functions") # ylab/main changed


set.seed(1234)
group <- sample(c('g1','g2'), nrow(Science), TRUE)
x2 <- multipleGroup(Science, 1, group)
plot(x2)

plot(x2, type = 'trace')

plot(x2, type = 'trace', which.items = 1:2)

plot(x2, type = 'itemscore', which.items = 1:2)

plot(x2, type = 'trace', which.items = 1, facet_items = FALSE) #facet by group

plot(x2, type = 'info')

plot(x2, type = 'infoSE')

plot(x2, type = 'gen.difficulty')


x3 <- mirt(Science, 2)
plot(x3, type = 'info')

plot(x3, type = 'SE', theta_lim = c(-3,3))


# }
```
