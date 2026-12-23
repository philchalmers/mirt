# Plot individual items

Draws plots that show how an item behaves across the latent trait, such
as the probability of each response category, the expected score, and
the amount of information the item provides. Items from models with up
to three dimensions can be plotted.

## Usage

``` r
itemplot(
  object,
  item,
  type = "trace",
  degrees = 45,
  CE = FALSE,
  CEalpha = 0.05,
  CEdraws = 1000,
  drop.zeros = FALSE,
  theta_lim = c(-6, 6),
  empirical_proportions = FALSE,
  shiny = FALSE,
  rot = list(xaxis = -70, yaxis = 30, zaxis = 10),
  par.strip.text = list(cex = 0.7),
  npts = 200,
  par.settings = list(strip.background = list(col = "#9ECAE1"), strip.border = list(col =
    "black")),
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)
```

## Arguments

- object:

  a computed model object of class `SingleGroupClass`,
  `MultipleGroupClass`, or `MixtureClass` (where the latent classes are
  treated as groups). Input may also be a `list` for comparing similar
  item types (e.g., 1PL vs 2PL). `DiscreteClass` objects are not
  supported

- item:

  a single numeric value, or the item name, indicating which item to
  plot

- type:

  type of plot to draw. Can be item trace lines, i.e., the probability
  of each category (`'trace'`), cumulative probability plots to indicate
  thresholds (`'threshold'`), expected score (`'score'`), information
  (`'info'`), standard errors (`'SE'`), information and standard errors
  (`'infoSE'`), information and trace lines (`'infotrace'`), category
  and total information (`'infocat'`), relative efficiency lines
  (`'RE'`), or information and trace line contours (`'infocontour'` and
  `'tracecontour'`; not supported for `MultipleGroupClass` objects)

- degrees:

  the angles at which to evaluate the information if there are two or
  three factors. See
  [`iteminfo`](https://philchalmers.github.io/mirt/reference/iteminfo.md)
  for more detail. A new vector will be required for three dimensional
  models to override the default

- CE:

  logical; plot confidence envelope?

- CEalpha:

  area remaining in the tail for confidence envelope. Default gives 95%
  confidence region

- CEdraws:

  number of draws to use for the confidence envelope

- drop.zeros:

  logical; drop the dimensions on which the item has a slope of (near)
  zero? Useful for objects returned from
  [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md)
  or other confirmatory models, where each item only loads on some of
  the factors

- theta_lim:

  lower and upper limits of the latent trait (theta) to be evaluated,
  and is used in conjunction with `npts`. Default uses `c(-6,6)`

- empirical_proportions:

  logical; for unidimensional models, include the observed (empirical)
  proportions when `type = 'trace'`?

- shiny:

  logical; run interactive display for item plots using the `shiny`
  interface. This is primarily a teaching tool for demonstrating how
  item response curves change when adjusting their parameters

- rot:

  a list of rotation coordinates to be used for 3 dimensional plots

- par.strip.text:

  plotting argument passed to
  [`lattice`](https://rdrr.io/pkg/lattice/man/Lattice.html)

- npts:

  number of points used to draw the plot. Larger values make plots look
  smoother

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

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{

data(LSAT7)
fulldata <- expand.table(LSAT7)
mod1 <- mirt(fulldata,SE=TRUE)
mod2 <- mirt(fulldata, itemtype = 'Rasch')
mod3 <- mirt(fulldata, 2)

itemplot(mod1, 2)

itemplot(mod1, 2, CE = TRUE)

itemplot(mod1, 2, type = 'info')

itemplot(mod1, 2, type = 'info', CE = TRUE)

itemplot(mod1, 2, empirical_proportions=TRUE)

itemplot(mod2, 2, empirical_proportions=TRUE)


mods <- list(twoPL = mod1, onePL = mod2)
itemplot(mods, 1, type = 'RE')


# multidimensional
itemplot(mod3, 4, type = 'info')

itemplot(mod3, 4, type = 'info',
  col.regions = colorRampPalette(c("white", "red"))(100))

itemplot(mod3, 4, type = 'infocontour')

itemplot(mod3, 4, type = 'tracecontour')


# polytomous items
pmod <- mirt(Science, 1, SE=TRUE)
itemplot(pmod, 3)

itemplot(pmod, 3, type = 'threshold')

itemplot(pmod, 3, CE = TRUE)

itemplot(pmod, 3, type = 'score')

itemplot(pmod, 3, type = 'score', CE = TRUE)

itemplot(pmod, 3, type = 'infotrace')

itemplot(pmod, 3, type = 'infocat')



# use the directlabels package to put labels on tracelines
library(directlabels)
plt <- itemplot(pmod, 3)
direct.label(plt, 'top.points')


# change colour theme of plots
bwtheme <- standard.theme("pdf", color=FALSE)
plot(pmod, type='trace', par.settings=bwtheme)

itemplot(pmod, 1, type = 'trace', par.settings=bwtheme)


# additional modifications can be made via update().
# See ?update.trellis for further documentation
(plt <- itemplot(pmod, 1))

update(plt, ylab = expression(Prob(theta))) # ylab changed


# infoSE plot
itemplot(pmod, 1, type = 'infoSE')


# uncomment to run interactive shiny applet
# itemplot(shiny = TRUE)
    # }
```
