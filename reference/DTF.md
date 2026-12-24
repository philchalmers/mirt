# Differential test functioning (DTF) statistics

Measures whether differential item functioning adds up to a difference
in the total test scores of two groups. The statistics compare the test
scores that are expected in each group for people with the same latent
trait values. The signed statistic is the average difference between the
groups, where differences in opposite directions can cancel out, while
the unsigned statistic is the average absolute difference. Each is also
reported as a percentage of the total score. See
[`DRF`](https://philchalmers.github.io/mirt/reference/DRF.md) for a more
general version of this function.

## Usage

``` r
DTF(
  mod,
  draws = NULL,
  CI = 0.95,
  npts = 1000,
  theta_lim = c(-6, 6),
  Theta_nodes = NULL,
  plot = "none",
  auto.key = list(space = "right", points = FALSE, lines = TRUE),
  ...
)
```

## Arguments

- mod:

  a multipleGroup object which estimated only 2 groups

- draws:

  number of plausible parameter sets to draw when computing hypothesis
  tests and confidence intervals (usually 100 or more). Requires that
  the model was fitted with standard errors

- CI:

  range of confidence interval when using draws input

- npts:

  number of points to use in the integration. Default is 1000

- theta_lim:

  lower and upper limits of the latent trait (theta) to be evaluated,
  and is used in conjunction with `npts`

- Theta_nodes:

  an optional matrix of Theta values at which to evaluate the difference
  between the groups, instead of averaging across the latent trait.
  Useful when following up a large uDTF/sDTF statistic to determine
  where the groups differ the most. Confidence intervals are included
  when `draws` are used

- plot:

  a character vector indicating which plot to draw. Possible values are
  'none', 'func' for the expected test scores of each group, and 'sDTF'
  for the difference between the groups across the latent trait. Each
  plot is drawn with confidence envelopes

- auto.key:

  logical; automatically generate key in lattice plot?

- ...:

  additional arguments to be passed to `lattice` and `boot`

## Details

The input is a model fitted with
[`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md).
If the groups may differ on the latent trait then this model should
contain a set of 'anchor' items and freely estimated latent means and
variances in the focal group, so that these differences are not mistaken
for DTF. See
[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md) for
details.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P., Counsell, A., and Flora, D. B. (2016). It might not
make a big DIF: Improved Differential Test Functioning statistics that
account for sampling variability. *Educational and Psychological
Measurement, 76*, 114-140.
[doi:10.1177/0013164415584576](https://doi.org/10.1177/0013164415584576)

## See also

[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r
# \donttest{
set.seed(1234)
n <- 30
N <- 500

# only first 5 items as anchors
model <- 'F = 1-30
          CONSTRAINB = (1-5, a1), (1-5, d)'

a <- matrix(1, n)
d <- matrix(rnorm(n), n)
group <- c(rep('Group_1', N), rep('Group_2', N))

## -------------
# groups completely equal
dat1 <- simdata(a, d, N, itemtype = '2PL')
dat2 <- simdata(a, d, N, itemtype = '2PL')
dat <- rbind(dat1, dat2)
mod <- multipleGroup(dat, model, group=group, SE=TRUE,
                     invariance=c('free_means', 'free_var'))
plot(mod)


DTF(mod)
#>    sDTF.score sDTF(%).score    uDTF.score uDTF(%).score 
#>   -0.04451866   -0.14839553    0.04657438    0.15524792 
if(interactive()) mirtCluster()
DTF(mod, draws = 1000) #95% C.I. for sDTF containing 0. uDTF is very small
#> $observed
#>    sDTF.score sDTF(%).score    uDTF.score uDTF(%).score 
#>   -0.04451866   -0.14839553    0.04657438    0.15524792 
#> 
#> $CIs
#>         sDTF.score sDTF(%).score uDTF.score uDTF(%).score
#> CI_97.5  0.2629772     0.8765906 0.69780159     2.3260053
#> CI_2.5  -0.3606315    -1.2021050 0.06419372     0.2139791
#> 
#> $tests
#> P(sDTF.score = 0) 
#>          0.772597 
#> 
DTF(mod, draws = 1000, plot='sDTF') #sDTF 95% C.I.'s across Theta always include 0


## -------------
## random slopes and intercepts for 15 items, and latent mean difference
##    (no systematic DTF should exist, but DIF will be present)
set.seed(1234)
dat1 <- simdata(a, d, N, itemtype = '2PL', mu=.50, sigma=matrix(1.5))
dat2 <- simdata(a + c(numeric(15), runif(n-15, -.2, .2)),
                d + c(numeric(15), runif(n-15, -.5, .5)), N, itemtype = '2PL')
dat <- rbind(dat1, dat2)
mod1 <- multipleGroup(dat, 1, group=group)
plot(mod1) #does not account for group differences! Need anchors


mod2 <- multipleGroup(dat, model, group=group, SE=TRUE,
                      invariance=c('free_means', 'free_var'))
plot(mod2)


# significant DIF in multiple items....
# DIF(mod2, which.par=c('a1', 'd'), items2test=16:30)
DTF(mod2)
#>    sDTF.score sDTF(%).score    uDTF.score uDTF(%).score 
#>   -0.01031972   -0.03439907    0.11486667    0.38288891 
DTF(mod2, draws=1000) #non-sig DTF due to item cancellation
#> $observed
#>    sDTF.score sDTF(%).score    uDTF.score uDTF(%).score 
#>   -0.01031972   -0.03439907    0.11486667    0.38288891 
#> 
#> $CIs
#>         sDTF.score sDTF(%).score uDTF.score uDTF(%).score
#> CI_97.5  0.2742569     0.9141897 0.53430004     1.7810001
#> CI_2.5  -0.2592327    -0.8641091 0.07863745     0.2621248
#> 
#> $tests
#> P(sDTF.score = 0) 
#>          0.938376 
#> 

## -------------
## systematic differing slopes and intercepts (clear DTF)
dat1 <- simdata(a, d, N, itemtype = '2PL', mu=.50, sigma=matrix(1.5))
dat2 <- simdata(a + c(numeric(15), rnorm(n-15, 1, .25)), d + c(numeric(15), rnorm(n-15, 1, .5)),
                N, itemtype = '2PL')
dat <- rbind(dat1, dat2)
mod3 <- multipleGroup(dat, model, group=group, SE=TRUE,
                      invariance=c('free_means', 'free_var'))
plot(mod3) #visable DTF happening


# DIF(mod3, c('a1', 'd'), items2test=16:30)
DTF(mod3) #unsigned bias. Signed bias indicates group 2 scores generally higher on average
#>    sDTF.score sDTF(%).score    uDTF.score uDTF(%).score 
#>    -0.6927263    -2.3090878     0.9262066     3.0873554 
DTF(mod3, draws=1000)
#> $observed
#>    sDTF.score sDTF(%).score    uDTF.score uDTF(%).score 
#>    -0.6927263    -2.3090878     0.9262066     3.0873554 
#> 
#> $CIs
#>         sDTF.score sDTF(%).score uDTF.score uDTF(%).score
#> CI_97.5 -0.4284886     -1.428295  1.1617750      3.872583
#> CI_2.5  -0.9632824     -3.210941  0.7126926      2.375642
#> 
#> $tests
#> P(sDTF.score = 0) 
#>      7.527393e-07 
#> 
DTF(mod3, draws=1000, plot='func')

DTF(mod3, draws=1000, plot='sDTF') #multiple DTF areas along Theta


# evaluate specific values for sDTF
Theta_nodes <- matrix(seq(-6,6,length.out = 100))
sDTF <- DTF(mod3, Theta_nodes=Theta_nodes)
head(sDTF)
#>             Theta       sDTF
#> score.1 -6.000000 0.01324432
#> score.2 -5.878788 0.01548953
#> score.3 -5.757576 0.01811201
#> score.4 -5.636364 0.02117407
#> score.5 -5.515152 0.02474791
#> score.6 -5.393939 0.02891704
sDTF <- DTF(mod3, Theta_nodes=Theta_nodes, draws=100)
head(sDTF)
#>             Theta       sDTF    CI_97.5      CI_2.5
#> score.1 -6.000000 0.01324432 0.05749848 -0.04038801
#> score.2 -5.878788 0.01548953 0.06442042 -0.04286052
#> score.3 -5.757576 0.01811201 0.07222318 -0.04535204
#> score.4 -5.636364 0.02117407 0.08102202 -0.04783119
#> score.5 -5.515152 0.02474791 0.09094682 -0.05025918
#> score.6 -5.393939 0.02891704 0.10340425 -0.05258875

# }
```
