# Projective IRT (PIRT) models

Computes the projective IRT model parameters either using the logistic
kernel approximation approaches (Stucky et al. 2013; Ip 2010/Doebler and
Doebler, 2022) or the MML-PIRT approach by Chalmers et al. (2026). These
return information pertaining to a lower-dimensional (often
unidimensional) IRT model that has marginalized one or more latent
traits. When the method is the MML-PIRT a working `mirt` object will be
returned, otherwise if the target is the logistic kernel approximations
then a list of the PIRT estimates (and potentially their delta-method
SEs) are returned.

## Usage

``` r
pirt(
  mod,
  model = 1,
  project = 1,
  itemtype = extract.mirt(mod, "itemtype"),
  estimator = "MML",
  invariance = "",
  SE = TRUE,
  IRTpars = FALSE,
  shortform = NULL,
  ...
)

pirt_customTheta(
  mod,
  project = 1,
  quadpts = NULL,
  quadpts2 = NULL,
  theta_lim = c(-6, 6),
  theta_lim2 = c(-3, 3),
  grid = c("scramble", "rectangular", "Halton", "shift")
)
```

## Arguments

- mod:

  fitted model from `mirt`

- model:

  type of PIRT model to fit to marginalized table (only applicable when
  `estimator == 'MML'`)

- project:

  which dimension to project to in the stored E-table. Default projects
  all dimensions to the first dimension (`project = 1`), as this is the
  assumed primary dimension in, for instance,
  [`bfactor()`](https://philchalmers.github.io/mirt/reference/bfactor.md)

- itemtype:

  type of model to fit to the projected marginalized factor. Defaults to
  the same type as the parent object `mod`. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  details

- estimator:

  type of PIRT estimator to use. Default is `'MML'` to fit and return
  the MML-PIRT variable described by Chalmers et al. (in review). `'FA'`
  will use Stucky et al.'s (2012) factor analysis logistic approximation
  to project to the first dimension, and `'LKA'` will use the use
  logistic kernel approximation formula presented in Ip (2010)/Doebler
  and Doebler(2020), however these only project to the first dimension?
  The latter two estimators are also only applicable when input model is
  from the M\*PL and MGRM family (see for polytomous MGRM derivation),
  and only return lists of the resulting parameters and SE estimates

  Note that for methods other than `'MML'` the SEs will be returned only
  if the parent model as a suitably estimated ACOV matrix to perform the
  delta method (e.g., `bfactor(..., SE=TRUE`)

- invariance:

  type of group invariance to specify (see
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md)).
  Included here as the multiple-group PIRT approach needs to also
  calibrate the scale and location of the reference group, which is done
  silently internally whenever `'free_means'` or `'free_vars'` are
  specified

- SE:

  logical; compute the ACOV matrix to obtain standard errors (SE)?

- IRTpars:

  logical; report classical IRT parameterization and SEs? Only used when
  `FAapprox = TRUE`

- shortform:

  character vector of item names, or numeric vector of item locations,
  used create a short-form by specifying which items to extract from the
  PIRT model. For instance, selecting one item from each specific factor
  has the property of identical marginal and conditional bifactors (see
  Stucky, Thissen, and Elden, 2013). Only supported when using the
  MML-PIRT approach as this returns the associated model object

- ...:

  extra information passed to the estimation engine

- quadpts:

  number of quadrature points for the projected dimension(s). Follows
  the same quadrature logic found in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)

- quadpts2:

  number of quadrature points for the nuisance dimension(s). If omitted
  defaults to either quadrature logic found in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  the nuisance dimensions, or to 500 for the quasi-Monte Carlo grids

- theta_lim:

  range for projected dimensions integration grid

- theta_lim2:

  range for nuisance dimensions integration grid

- grid:

  type of integration grid to use

## Details

Logistic kernel approximation approaches are limited only to the M2PL
(and related models, like the M4PL) and MGRM family of ordinal models,
while MML-PIRT can be applied to any MIRT model supported by the
package.

Standard error are computed when `FAapprox = TRUE` via the delta method
only when the parent model estimated the ACOV matrix, while the MML-PIRT
approach does not require this prerequisite as the ACOV can be computed
directly. By default, MML-PIRT computes the associated ACOV matrix using
the Oakes' identity given then marginalized E-table.

## References

Chalmers, R. P., Falk, C. F., and Reise, S. P. (2026). A General
Approach for Estimating Projective IRT Models. Applied Psychological
Measurement. DOI: `10.1177/01466216261474955`

Doebler, A., and Doebler, P. (2022). Rotate and Project: Measurement of
the Intended Concept with Unidimensional Item Response Theory. from
Multidimensional Ordinal Items. Multivariate Behavioral Research, 57
(1), 40-56.

Ip, H. (2010). Empirically indistinguishable multidimensional IRT and
locally dependent unidimensional item response models. British Journal
of Mathematical and Statistical Psychology, 63(2),395-416.

Stucky, B. D., Thissen, D., & Orlando E., M. (2012). Using Logistic
Approximations of Marginal Trace Lines to Develop Short Assessments.
Applied Psychological Measurement, 37(1), 41-57.

## Examples

``` r

# \donttest{

# Table 3 in Ip (2010)
as <- cbind(rep(c(2.63, 1.63, 1.38), each=5),
            c(rep(3.07, 5), numeric(10)),
            c(numeric(5), rep(1.36, 5), numeric(5)),
            c(numeric(10), rep(.69,5)))
as
#>       [,1] [,2] [,3] [,4]
#>  [1,] 2.63 3.07 0.00 0.00
#>  [2,] 2.63 3.07 0.00 0.00
#>  [3,] 2.63 3.07 0.00 0.00
#>  [4,] 2.63 3.07 0.00 0.00
#>  [5,] 2.63 3.07 0.00 0.00
#>  [6,] 1.63 0.00 1.36 0.00
#>  [7,] 1.63 0.00 1.36 0.00
#>  [8,] 1.63 0.00 1.36 0.00
#>  [9,] 1.63 0.00 1.36 0.00
#> [10,] 1.63 0.00 1.36 0.00
#> [11,] 1.38 0.00 0.00 0.69
#> [12,] 1.38 0.00 0.00 0.69
#> [13,] 1.38 0.00 0.00 0.69
#> [14,] 1.38 0.00 0.00 0.69
#> [15,] 1.38 0.00 0.00 0.69

set.seed(8675309)
d <- round(rnorm(15, 0, sd=1.5), 2)
nitems <- length(d)
nfact <- ncol(as)
dat <- simdata(as, d, 10000, itemtype='2PL')
itemstats(dat)
#> $overall
#>      N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  10000      7.959    3.909     0.842 0.844     1.546  0.262 0.112
#> 
#> $itemstats
#>             N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  10000 2 0.359 0.480     0.554 0.459       0.829
#> Item_2  10000 2 0.585 0.493     0.588 0.532       0.827
#> Item_3  10000 2 0.412 0.492     0.556 0.491       0.829
#> Item_4  10000 2 0.754 0.431     0.512 0.415       0.832
#> Item_5  10000 2 0.636 0.481     0.571 0.514       0.828
#> Item_6  10000 2 0.716 0.451     0.463 0.303       0.835
#> Item_7  10000 2 0.512 0.500     0.479 0.311       0.834
#> Item_8  10000 2 0.639 0.480     0.475 0.311       0.834
#> Item_9  10000 2 0.625 0.484     0.484 0.323       0.833
#> Item_10 10000 2 0.694 0.461     0.466 0.296       0.834
#> Item_11 10000 2 0.156 0.362     0.321 0.133       0.842
#> Item_12 10000 2 0.744 0.437     0.373 0.156       0.840
#> Item_13 10000 2 0.537 0.499     0.414 0.198       0.838
#> Item_14 10000 2 0.325 0.468     0.395 0.187       0.839
#> Item_15 10000 2 0.268 0.443     0.378 0.179       0.839
#> 


# bifactor model, storing E-table
mod <- bfactor(dat,
               "S1 = 1-5
                S2 = 6-10
                S3 = 11-15")
#> 
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -74371.574, -74371.574, -74371.572
summary(mod)
#>             G    S1    S2    S3    h2
#> Item_1  0.635 0.663             0.843
#> Item_2  0.619 0.683             0.849
#> Item_3  0.601 0.691             0.838
#> Item_4  0.590 0.706             0.847
#> Item_5  0.609 0.684             0.838
#> Item_6  0.591       0.528       0.629
#> Item_7  0.582       0.542       0.633
#> Item_8  0.580       0.521       0.608
#> Item_9  0.602       0.511       0.623
#> Item_10 0.594       0.495       0.598
#> Item_11 0.592             0.320 0.453
#> Item_12 0.594             0.308 0.447
#> Item_13 0.597             0.304 0.449
#> Item_14 0.600             0.284 0.441
#> Item_15 0.597             0.336 0.470
#> 
#> SS loadings:  5.381 2.349 1.35 0.483 
#> Proportion Var:  0.359 0.157 0.09 0.032 
#> 
#> Factor correlations: 
#> 
#>    G S1 S2 S3
#> G  1         
#> S1 0  1      
#> S2 0  0  1   
#> S3 0  0  0  1
coef(mod, simplify=TRUE)$items
#>               a1       a2       a3        a4           d g u
#> Item_1  2.727388 2.847685 0.000000 0.0000000 -1.56870216 0 1
#> Item_2  2.707727 2.986837 0.000000 0.0000000  0.93424645 0 1
#> Item_3  2.536634 2.916449 0.000000 0.0000000 -0.95144479 0 1
#> Item_4  2.565898 3.070560 0.000000 0.0000000  3.00735260 0 1
#> Item_5  2.577889 2.897304 0.000000 0.0000000  1.47538192 0 1
#> Item_6  1.650957 0.000000 1.475047 0.0000000  1.60133207 0 1
#> Item_7  1.635187 0.000000 1.522148 0.0000000  0.07873358 0 1
#> Item_8  1.576055 0.000000 1.415779 0.0000000  0.97155012 0 1
#> Item_9  1.667591 0.000000 1.414875 0.0000000  0.88636385 0 1
#> Item_10 1.594021 0.000000 1.329593 0.0000000  1.36575581 0 1
#> Item_11 1.363111 0.000000 0.000000 0.7353374 -2.35075506 0 1
#> Item_12 1.358892 0.000000 0.000000 0.7060814  1.50002590 0 1
#> Item_13 1.368086 0.000000 0.000000 0.6960109  0.21357372 0 1
#> Item_14 1.365229 0.000000 0.000000 0.6475029 -1.02983718 0 1
#> Item_15 1.396433 0.000000 0.000000 0.7858038 -1.44971682 0 1

# PIRT model via MML-PIRT
pmod <- pirt(mod)
coef(pmod)
#> $Item_1
#>            a1      d  g  u
#> par     1.373 -0.786  0  1
#> CI_2.5  1.295 -0.843 NA NA
#> CI_97.5 1.451 -0.730 NA NA
#> 
#> $Item_2
#>            a1     d  g  u
#> par     1.312 0.454  0  1
#> CI_2.5  1.238 0.401 NA NA
#> CI_97.5 1.385 0.507 NA NA
#> 
#> $Item_3
#>            a1      d  g  u
#> par     1.243 -0.464  0  1
#> CI_2.5  1.172 -0.516 NA NA
#> CI_97.5 1.315 -0.412 NA NA
#> 
#> $Item_4
#>            a1     d  g  u
#> par     1.254 1.445  0  1
#> CI_2.5  1.175 1.380 NA NA
#> CI_97.5 1.332 1.511 NA NA
#> 
#> $Item_5
#>            a1     d  g  u
#> par     1.283 0.733  0  1
#> CI_2.5  1.209 0.678 NA NA
#> CI_97.5 1.357 0.787 NA NA
#> 
#> $Item_6
#>            a1     d  g  u
#> par     1.240 1.192  0  1
#> CI_2.5  1.161 1.132 NA NA
#> CI_97.5 1.319 1.252 NA NA
#> 
#> $Item_7
#>            a1     d  g  u
#> par     1.183 0.059  0  1
#> CI_2.5  1.111 0.010 NA NA
#> CI_97.5 1.255 0.109 NA NA
#> 
#> $Item_8
#>            a1     d  g  u
#> par     1.189 0.731  0  1
#> CI_2.5  1.116 0.678 NA NA
#> CI_97.5 1.263 0.784 NA NA
#> 
#> $Item_9
#>            a1     d  g  u
#> par     1.259 0.669  0  1
#> CI_2.5  1.182 0.615 NA NA
#> CI_97.5 1.336 0.722 NA NA
#> 
#> $Item_10
#>            a1     d  g  u
#> par     1.244 1.059  0  1
#> CI_2.5  1.166 1.001 NA NA
#> CI_97.5 1.322 1.117 NA NA
#> 
#> $Item_11
#>            a1      d  g  u
#> par     1.265 -2.158  0  1
#> CI_2.5  1.170 -2.243 NA NA
#> CI_97.5 1.360 -2.073 NA NA
#> 
#> $Item_12
#>            a1     d  g  u
#> par     1.249 1.374  0  1
#> CI_2.5  1.165 1.310 NA NA
#> CI_97.5 1.332 1.438 NA NA
#> 
#> $Item_13
#>            a1     d  g  u
#> par     1.251 0.194  0  1
#> CI_2.5  1.174 0.144 NA NA
#> CI_97.5 1.327 0.245 NA NA
#> 
#> $Item_14
#>            a1      d  g  u
#> par     1.268 -0.955  0  1
#> CI_2.5  1.188 -1.012 NA NA
#> CI_97.5 1.349 -0.898 NA NA
#> 
#> $Item_15
#>            a1      d  g  u
#> par     1.263 -1.306  0  1
#> CI_2.5  1.181 -1.368 NA NA
#> CI_97.5 1.346 -1.243 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0      1
#> CI_2.5      NA     NA
#> CI_97.5     NA     NA
#> 
coef(pmod, printSE=TRUE)
#> $Item_1
#>        a1      d logit(g) logit(u)
#> par 1.373 -0.786     -999      999
#> SE  0.040  0.029       NA       NA
#> 
#> $Item_2
#>        a1     d logit(g) logit(u)
#> par 1.312 0.454     -999      999
#> SE  0.038 0.027       NA       NA
#> 
#> $Item_3
#>        a1      d logit(g) logit(u)
#> par 1.243 -0.464     -999      999
#> SE  0.036  0.026       NA       NA
#> 
#> $Item_4
#>        a1     d logit(g) logit(u)
#> par 1.254 1.445     -999      999
#> SE  0.040 0.033       NA       NA
#> 
#> $Item_5
#>        a1     d logit(g) logit(u)
#> par 1.283 0.733     -999      999
#> SE  0.038 0.028       NA       NA
#> 
#> $Item_6
#>       a1     d logit(g) logit(u)
#> par 1.24 1.192     -999      999
#> SE  0.04 0.031       NA       NA
#> 
#> $Item_7
#>        a1     d logit(g) logit(u)
#> par 1.183 0.059     -999      999
#> SE  0.037 0.025       NA       NA
#> 
#> $Item_8
#>        a1     d logit(g) logit(u)
#> par 1.189 0.731     -999      999
#> SE  0.037 0.027       NA       NA
#> 
#> $Item_9
#>        a1     d logit(g) logit(u)
#> par 1.259 0.669     -999      999
#> SE  0.039 0.027       NA       NA
#> 
#> $Item_10
#>        a1     d logit(g) logit(u)
#> par 1.244 1.059     -999      999
#> SE  0.040 0.030       NA       NA
#> 
#> $Item_11
#>        a1      d logit(g) logit(u)
#> par 1.265 -2.158     -999      999
#> SE  0.048  0.043       NA       NA
#> 
#> $Item_12
#>        a1     d logit(g) logit(u)
#> par 1.249 1.374     -999      999
#> SE  0.042 0.033       NA       NA
#> 
#> $Item_13
#>        a1     d logit(g) logit(u)
#> par 1.251 0.194     -999      999
#> SE  0.039 0.026       NA       NA
#> 
#> $Item_14
#>        a1      d logit(g) logit(u)
#> par 1.268 -0.955     -999      999
#> SE  0.041  0.029       NA       NA
#> 
#> $Item_15
#>        a1      d logit(g) logit(u)
#> par 1.263 -1.306     -999      999
#> SE  0.042  0.032       NA       NA
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> SE      NA     NA
#> 
coef(pmod, simplify=TRUE)$items
#>               a1           d g u
#> Item_1  1.372552 -0.78636482 0 1
#> Item_2  1.311681  0.45412834 0 1
#> Item_3  1.243053 -0.46397444 0 1
#> Item_4  1.253534  1.44514767 0 1
#> Item_5  1.283308  0.73272748 0 1
#> Item_6  1.240057  1.19177783 0 1
#> Item_7  1.183226  0.05929369 0 1
#> Item_8  1.189208  0.73132253 0 1
#> Item_9  1.258744  0.66861429 0 1
#> Item_10 1.244153  1.05926185 0 1
#> Item_11 1.264726 -2.15833541 0 1
#> Item_12 1.248615  1.37407594 0 1
#> Item_13 1.250866  0.19423139 0 1
#> Item_14 1.268382 -0.95524834 0 1
#> Item_15 1.263444 -1.30570016 0 1

# Logistic approximations (parameters only)
pirt(mod, estimator = 'FA')
#>                a           d
#> Item_1  1.399231 -0.80479092
#> Item_2  1.340579  0.46253968
#> Item_3  1.278550 -0.47956060
#> Item_4  1.243950  1.45796767
#> Item_5  1.305733  0.74729915
#> Item_6  1.247617  1.21011591
#> Item_7  1.218856  0.05868741
#> Item_8  1.211653  0.74691657
#> Item_9  1.282360  0.68160427
#> Item_10 1.256161  1.07627774
#> Item_11 1.251319 -2.15796299
#> Item_12 1.255168  1.38552933
#> Item_13 1.266296  0.19768316
#> Item_14 1.276009 -0.96253531
#> Item_15 1.267829 -1.31620590
pirt(mod, estimator = 'LKA')  # effectively the same
#>                a           d
#> Item_1  1.398284 -0.80424615
#> Item_2  1.339649  0.46221891
#> Item_3  1.277674 -0.47923195
#> Item_4  1.243076  1.45694307
#> Item_5  1.304841  0.74678874
#> Item_6  1.247125  1.20963885
#> Item_7  1.218358  0.05866344
#> Item_8  1.211198  0.74663581
#> Item_9  1.281878  0.68134825
#> Item_10 1.255723  1.07590281
#> Item_11 1.251138 -2.15765088
#> Item_12 1.254998  1.38534227
#> Item_13 1.266129  0.19765712
#> Item_14 1.275861 -0.96242341
#> Item_15 1.267624 -1.31599326

# plots
plot(pmod)

plot(pmod, type = 'info')

plot(pmod, type = 'itemscore')

plot(pmod, type = 'infotrace')

itemplot(pmod, 1, type = 'info', CE=TRUE)


# standardized loadings
summary(pmod)
#>            F1    h2
#> Item_1  0.628 0.394
#> Item_2  0.610 0.373
#> Item_3  0.590 0.348
#> Item_4  0.593 0.352
#> Item_5  0.602 0.362
#> Item_6  0.589 0.347
#> Item_7  0.571 0.326
#> Item_8  0.573 0.328
#> Item_9  0.595 0.354
#> Item_10 0.590 0.348
#> Item_11 0.596 0.356
#> Item_12 0.592 0.350
#> Item_13 0.592 0.351
#> Item_14 0.598 0.357
#> Item_15 0.596 0.355
#> 
#>         SE.F1
#> Item_1  0.011
#> Item_2  0.011
#> Item_3  0.011
#> Item_4  0.012
#> Item_5  0.011
#> Item_6  0.013
#> Item_7  0.012
#> Item_8  0.012
#> Item_9  0.012
#> Item_10 0.012
#> Item_11 0.015
#> Item_12 0.013
#> Item_13 0.012
#> Item_14 0.012
#> Item_15 0.013
#> 
#> SS loadings:  5.3 
#> Proportion Var:  0.353 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1

# factor scores (EAP). Not optimal as the estimates/SEs ignore
#   the marginal components
fscores(pmod, method = 'EAPsum', full.scores=FALSE) # EAPs for sum-scores
#>    Sum.Scores     F1 SE_F1 observed expected std.res
#> 0           0 -2.155 0.579      224  110.708  10.767
#> 1           1 -1.777 0.524      371  250.473   7.616
#> 2           2 -1.460 0.486      464  390.659   3.711
#> 3           3 -1.181 0.460      513  522.919   0.434
#> 4           4 -0.928 0.442      631  644.126   0.517
#> 5           5 -0.691 0.430      673  751.819   2.875
#> 6           6 -0.463 0.424      763  842.805   2.749
#> 7           7 -0.239 0.422      802  912.738   3.665
#> 8           8 -0.015 0.423      839  956.112   3.787
#> 9           9  0.213 0.429      848  966.623   3.815
#> 10         10  0.450 0.439      839  937.928   3.230
#> 11         11  0.701 0.453      817  864.723   1.623
#> 12         12  0.972 0.474      844  743.983   3.667
#> 13         13  1.273 0.503      631  576.600   2.265
#> 14         14  1.618 0.543      493  371.438   6.307
#> 15         15  2.029 0.599      248  156.345   7.330

# EAPs using Lord-Wingersky 2.0 approach (recommended if using sum-scores)
fscores(mod, method = 'EAPsum_2.0', full.scores=FALSE)
#>    Sum.Scores      G  SE_G observed expected std.res
#> 0           0 -1.836 0.660      224  223.992   0.001
#> 1           1 -1.448 0.612      371  364.009   0.366
#> 2           2 -1.168 0.590      464  454.289   0.456
#> 3           3 -0.947 0.579      513  531.712   0.811
#> 4           4 -0.755 0.572      631  611.075   0.806
#> 5           5 -0.572 0.567      673  697.241   0.918
#> 6           6 -0.384 0.562      763  770.163   0.258
#> 7           7 -0.198 0.561      802  812.585   0.371
#> 8           8 -0.020 0.563      839  830.072   0.310
#> 9           9  0.153 0.565      848  837.403   0.366
#> 10         10  0.333 0.564      839  841.080   0.072
#> 11         11  0.536 0.564      817  835.025   0.624
#> 12         12  0.777 0.568      844  788.811   1.965
#> 13         13  1.061 0.581      631  668.079   1.435
#> 14         14  1.395 0.608      493  484.622   0.381
#> 15         15  1.808 0.657      248  249.842   0.117

# EAP scores from full response data (not generally recommended)
fscores(pmod, full.scores=FALSE) |> head()
#>      Item_1 Item_2 Item_3 Item_4 Item_5 Item_6 Item_7 Item_8 Item_9 Item_10
#> [1,]      0      0      0      0      0      0      0      0      0       0
#> [2,]      0      0      0      0      0      0      0      0      0       0
#> [3,]      0      0      0      0      0      0      0      0      0       0
#> [4,]      0      0      0      0      0      0      0      0      0       0
#> [5,]      0      0      0      0      0      0      0      0      0       0
#> [6,]      0      0      0      0      0      0      0      0      0       0
#>      Item_11 Item_12 Item_13 Item_14 Item_15        F1     SE_F1
#> [1,]       0       0       0       0       0 -2.155470 0.5791470
#> [2,]       0       0       0       0       1 -1.773251 0.5237226
#> [3,]       0       0       0       1       0 -1.771897 0.5235428
#> [4,]       0       0       0       1       1 -1.451917 0.4850718
#> [5,]       0       0       1       0       0 -1.776704 0.5241818
#> [6,]       0       0       1       1       0 -1.454879 0.4853888
fs <- fscores(pmod)

# compare to bifactor scores (marginal vs conditional)
bfs <- fscores(mod, method = 'MAP')
cor(bfs[,1], fs)
#>            F1
#> [1,] 0.980896

# item fit (silly, but possible)
itemfit(pmod)
#>       item    S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1   Item_1 136.024      12      0.032  0.000
#> 2   Item_2 199.522      12      0.040  0.000
#> 3   Item_3 159.651      12      0.035  0.000
#> 4   Item_4 142.930      12      0.033  0.000
#> 5   Item_5 195.041      12      0.039  0.000
#> 6   Item_6  28.979      12      0.012  0.004
#> 7   Item_7  61.764      12      0.020  0.000
#> 8   Item_8  13.683      12      0.004  0.321
#> 9   Item_9  13.893      12      0.004  0.308
#> 10 Item_10  22.372      12      0.009  0.034
#> 11 Item_11  83.238      12      0.024  0.000
#> 12 Item_12 203.177      12      0.040  0.000
#> 13 Item_13 163.740      12      0.036  0.000
#> 14 Item_14 139.626      12      0.033  0.000
#> 15 Item_15 109.320      12      0.028  0.000

# three item shortform by taking the highest PIRT discrimination/slope terms
# per specific factor to ensure that the marginal and joint likelihood
# functions are comparable (see Stucky et al. 2013 for details)
slopes <- coef(pmod, simplify=TRUE)$items[,'a1']
slopes
#>   Item_1   Item_2   Item_3   Item_4   Item_5   Item_6   Item_7   Item_8 
#> 1.372552 1.311681 1.243053 1.253534 1.283308 1.240057 1.183226 1.189208 
#>   Item_9  Item_10  Item_11  Item_12  Item_13  Item_14  Item_15 
#> 1.258744 1.244153 1.264726 1.248615 1.250866 1.268382 1.263444 
namemax <- \(slp) names(slp)[which.max(slp)]
shortform <- c(namemax(slopes[1:5]),
               namemax(slopes[6:10]), namemax(slopes[11:15]))
pirt_short <- pirt(mod, shortform=shortform)
coef(pirt_short, simplify=TRUE)$items
#>               a1          d g u
#> Item_1  1.372551 -0.7863650 0 1
#> Item_9  1.258744  0.6686142 0 1
#> Item_14 1.268381 -0.9552479 0 1

# EAP-sum for short form
fscores(pirt_short, method='EAPsum', full.scores=FALSE)
#>   Sum.Scores     F1 SE_F1 observed expected std.res
#> 0          0 -0.903 0.769     2440 2460.193   0.407
#> 1          1 -0.198 0.722     3491 3431.005   1.024
#> 2          2  0.468 0.710     2609 2669.047   1.162
#> 3          3  1.148 0.738     1460 1439.755   0.534

###########################
# same example, but with polytomous data

# Table 3 in Ip (2010)
as <- cbind(rep(c(2.63, 1.63, 1.38), each=5),
            c(rep(3.07, 5), numeric(10)),
            c(numeric(5), rep(1.36, 5), numeric(5)),
            c(numeric(10), rep(.69,5)))
as
#>       [,1] [,2] [,3] [,4]
#>  [1,] 2.63 3.07 0.00 0.00
#>  [2,] 2.63 3.07 0.00 0.00
#>  [3,] 2.63 3.07 0.00 0.00
#>  [4,] 2.63 3.07 0.00 0.00
#>  [5,] 2.63 3.07 0.00 0.00
#>  [6,] 1.63 0.00 1.36 0.00
#>  [7,] 1.63 0.00 1.36 0.00
#>  [8,] 1.63 0.00 1.36 0.00
#>  [9,] 1.63 0.00 1.36 0.00
#> [10,] 1.63 0.00 1.36 0.00
#> [11,] 1.38 0.00 0.00 0.69
#> [12,] 1.38 0.00 0.00 0.69
#> [13,] 1.38 0.00 0.00 0.69
#> [14,] 1.38 0.00 0.00 0.69
#> [15,] 1.38 0.00 0.00 0.69

set.seed(8675309)
diffs <- t(apply(matrix(runif(20*4, .5, 1), 20), 1, cumsum))
diffs <- -(diffs - rowMeans(diffs))
d <- diffs + rnorm(20)
nitems <- nrow(d)
nfact <- ncol(as)
dat <- simdata(as, d, 10000, itemtype='graded')
#> Error: a and d inputs must have the same number of rows
itemstats(dat)
#> $overall
#>      N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  10000      7.959    3.909     0.842 0.844     1.546  0.262 0.112
#> 
#> $itemstats
#>             N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  10000 2 0.359 0.480     0.554 0.459       0.829
#> Item_2  10000 2 0.585 0.493     0.588 0.532       0.827
#> Item_3  10000 2 0.412 0.492     0.556 0.491       0.829
#> Item_4  10000 2 0.754 0.431     0.512 0.415       0.832
#> Item_5  10000 2 0.636 0.481     0.571 0.514       0.828
#> Item_6  10000 2 0.716 0.451     0.463 0.303       0.835
#> Item_7  10000 2 0.512 0.500     0.479 0.311       0.834
#> Item_8  10000 2 0.639 0.480     0.475 0.311       0.834
#> Item_9  10000 2 0.625 0.484     0.484 0.323       0.833
#> Item_10 10000 2 0.694 0.461     0.466 0.296       0.834
#> Item_11 10000 2 0.156 0.362     0.321 0.133       0.842
#> Item_12 10000 2 0.744 0.437     0.373 0.156       0.840
#> Item_13 10000 2 0.537 0.499     0.414 0.198       0.838
#> Item_14 10000 2 0.325 0.468     0.395 0.187       0.839
#> Item_15 10000 2 0.268 0.443     0.378 0.179       0.839
#> 

# bifactor model, storing E-table
mod <- bfactor(dat,
               "S1 = 1-5
                S2 = 6-10
                S3 = 11-15")
#> 
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -74371.574, -74371.574, -74371.572
summary(mod)
#>             G    S1    S2    S3    h2
#> Item_1  0.635 0.663             0.843
#> Item_2  0.619 0.683             0.849
#> Item_3  0.601 0.691             0.838
#> Item_4  0.590 0.706             0.847
#> Item_5  0.609 0.684             0.838
#> Item_6  0.591       0.528       0.629
#> Item_7  0.582       0.542       0.633
#> Item_8  0.580       0.521       0.608
#> Item_9  0.602       0.511       0.623
#> Item_10 0.594       0.495       0.598
#> Item_11 0.592             0.320 0.453
#> Item_12 0.594             0.308 0.447
#> Item_13 0.597             0.304 0.449
#> Item_14 0.600             0.284 0.441
#> Item_15 0.597             0.336 0.470
#> 
#> SS loadings:  5.381 2.349 1.35 0.483 
#> Proportion Var:  0.359 0.157 0.09 0.032 
#> 
#> Factor correlations: 
#> 
#>    G S1 S2 S3
#> G  1         
#> S1 0  1      
#> S2 0  0  1   
#> S3 0  0  0  1
coef(mod, simplify=TRUE)$items
#>               a1       a2       a3        a4           d g u
#> Item_1  2.727388 2.847685 0.000000 0.0000000 -1.56870216 0 1
#> Item_2  2.707727 2.986837 0.000000 0.0000000  0.93424645 0 1
#> Item_3  2.536634 2.916449 0.000000 0.0000000 -0.95144479 0 1
#> Item_4  2.565898 3.070560 0.000000 0.0000000  3.00735260 0 1
#> Item_5  2.577889 2.897304 0.000000 0.0000000  1.47538192 0 1
#> Item_6  1.650957 0.000000 1.475047 0.0000000  1.60133207 0 1
#> Item_7  1.635187 0.000000 1.522148 0.0000000  0.07873358 0 1
#> Item_8  1.576055 0.000000 1.415779 0.0000000  0.97155012 0 1
#> Item_9  1.667591 0.000000 1.414875 0.0000000  0.88636385 0 1
#> Item_10 1.594021 0.000000 1.329593 0.0000000  1.36575581 0 1
#> Item_11 1.363111 0.000000 0.000000 0.7353374 -2.35075506 0 1
#> Item_12 1.358892 0.000000 0.000000 0.7060814  1.50002590 0 1
#> Item_13 1.368086 0.000000 0.000000 0.6960109  0.21357372 0 1
#> Item_14 1.365229 0.000000 0.000000 0.6475029 -1.02983718 0 1
#> Item_15 1.396433 0.000000 0.000000 0.7858038 -1.44971682 0 1

# PIRT model via MML-PIRT
pmod <- pirt(mod)
coef(pmod)
#> $Item_1
#>            a1      d  g  u
#> par     1.373 -0.786  0  1
#> CI_2.5  1.295 -0.843 NA NA
#> CI_97.5 1.451 -0.730 NA NA
#> 
#> $Item_2
#>            a1     d  g  u
#> par     1.312 0.454  0  1
#> CI_2.5  1.238 0.401 NA NA
#> CI_97.5 1.385 0.507 NA NA
#> 
#> $Item_3
#>            a1      d  g  u
#> par     1.243 -0.464  0  1
#> CI_2.5  1.172 -0.516 NA NA
#> CI_97.5 1.315 -0.412 NA NA
#> 
#> $Item_4
#>            a1     d  g  u
#> par     1.254 1.445  0  1
#> CI_2.5  1.175 1.380 NA NA
#> CI_97.5 1.332 1.511 NA NA
#> 
#> $Item_5
#>            a1     d  g  u
#> par     1.283 0.733  0  1
#> CI_2.5  1.209 0.678 NA NA
#> CI_97.5 1.357 0.787 NA NA
#> 
#> $Item_6
#>            a1     d  g  u
#> par     1.240 1.192  0  1
#> CI_2.5  1.161 1.132 NA NA
#> CI_97.5 1.319 1.252 NA NA
#> 
#> $Item_7
#>            a1     d  g  u
#> par     1.183 0.059  0  1
#> CI_2.5  1.111 0.010 NA NA
#> CI_97.5 1.255 0.109 NA NA
#> 
#> $Item_8
#>            a1     d  g  u
#> par     1.189 0.731  0  1
#> CI_2.5  1.116 0.678 NA NA
#> CI_97.5 1.263 0.784 NA NA
#> 
#> $Item_9
#>            a1     d  g  u
#> par     1.259 0.669  0  1
#> CI_2.5  1.182 0.615 NA NA
#> CI_97.5 1.336 0.722 NA NA
#> 
#> $Item_10
#>            a1     d  g  u
#> par     1.244 1.059  0  1
#> CI_2.5  1.166 1.001 NA NA
#> CI_97.5 1.322 1.117 NA NA
#> 
#> $Item_11
#>            a1      d  g  u
#> par     1.265 -2.158  0  1
#> CI_2.5  1.170 -2.243 NA NA
#> CI_97.5 1.360 -2.073 NA NA
#> 
#> $Item_12
#>            a1     d  g  u
#> par     1.249 1.374  0  1
#> CI_2.5  1.165 1.310 NA NA
#> CI_97.5 1.332 1.438 NA NA
#> 
#> $Item_13
#>            a1     d  g  u
#> par     1.251 0.194  0  1
#> CI_2.5  1.174 0.144 NA NA
#> CI_97.5 1.327 0.245 NA NA
#> 
#> $Item_14
#>            a1      d  g  u
#> par     1.268 -0.955  0  1
#> CI_2.5  1.188 -1.012 NA NA
#> CI_97.5 1.349 -0.898 NA NA
#> 
#> $Item_15
#>            a1      d  g  u
#> par     1.263 -1.306  0  1
#> CI_2.5  1.181 -1.368 NA NA
#> CI_97.5 1.346 -1.243 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0      1
#> CI_2.5      NA     NA
#> CI_97.5     NA     NA
#> 
coef(pmod, printSE=TRUE)
#> $Item_1
#>        a1      d logit(g) logit(u)
#> par 1.373 -0.786     -999      999
#> SE  0.040  0.029       NA       NA
#> 
#> $Item_2
#>        a1     d logit(g) logit(u)
#> par 1.312 0.454     -999      999
#> SE  0.038 0.027       NA       NA
#> 
#> $Item_3
#>        a1      d logit(g) logit(u)
#> par 1.243 -0.464     -999      999
#> SE  0.036  0.026       NA       NA
#> 
#> $Item_4
#>        a1     d logit(g) logit(u)
#> par 1.254 1.445     -999      999
#> SE  0.040 0.033       NA       NA
#> 
#> $Item_5
#>        a1     d logit(g) logit(u)
#> par 1.283 0.733     -999      999
#> SE  0.038 0.028       NA       NA
#> 
#> $Item_6
#>       a1     d logit(g) logit(u)
#> par 1.24 1.192     -999      999
#> SE  0.04 0.031       NA       NA
#> 
#> $Item_7
#>        a1     d logit(g) logit(u)
#> par 1.183 0.059     -999      999
#> SE  0.037 0.025       NA       NA
#> 
#> $Item_8
#>        a1     d logit(g) logit(u)
#> par 1.189 0.731     -999      999
#> SE  0.037 0.027       NA       NA
#> 
#> $Item_9
#>        a1     d logit(g) logit(u)
#> par 1.259 0.669     -999      999
#> SE  0.039 0.027       NA       NA
#> 
#> $Item_10
#>        a1     d logit(g) logit(u)
#> par 1.244 1.059     -999      999
#> SE  0.040 0.030       NA       NA
#> 
#> $Item_11
#>        a1      d logit(g) logit(u)
#> par 1.265 -2.158     -999      999
#> SE  0.048  0.043       NA       NA
#> 
#> $Item_12
#>        a1     d logit(g) logit(u)
#> par 1.249 1.374     -999      999
#> SE  0.042 0.033       NA       NA
#> 
#> $Item_13
#>        a1     d logit(g) logit(u)
#> par 1.251 0.194     -999      999
#> SE  0.039 0.026       NA       NA
#> 
#> $Item_14
#>        a1      d logit(g) logit(u)
#> par 1.268 -0.955     -999      999
#> SE  0.041  0.029       NA       NA
#> 
#> $Item_15
#>        a1      d logit(g) logit(u)
#> par 1.263 -1.306     -999      999
#> SE  0.042  0.032       NA       NA
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> SE      NA     NA
#> 
coef(pmod, simplify=TRUE)$items
#>               a1           d g u
#> Item_1  1.372552 -0.78636482 0 1
#> Item_2  1.311681  0.45412834 0 1
#> Item_3  1.243053 -0.46397444 0 1
#> Item_4  1.253534  1.44514767 0 1
#> Item_5  1.283308  0.73272748 0 1
#> Item_6  1.240057  1.19177783 0 1
#> Item_7  1.183226  0.05929369 0 1
#> Item_8  1.189208  0.73132253 0 1
#> Item_9  1.258744  0.66861429 0 1
#> Item_10 1.244153  1.05926185 0 1
#> Item_11 1.264726 -2.15833541 0 1
#> Item_12 1.248615  1.37407594 0 1
#> Item_13 1.250866  0.19423139 0 1
#> Item_14 1.268382 -0.95524834 0 1
#> Item_15 1.263444 -1.30570016 0 1

# Logistic approximations (parameters only)
pirt(mod, estimator = 'FA')
#>                a           d
#> Item_1  1.399231 -0.80479092
#> Item_2  1.340579  0.46253968
#> Item_3  1.278550 -0.47956060
#> Item_4  1.243950  1.45796767
#> Item_5  1.305733  0.74729915
#> Item_6  1.247617  1.21011591
#> Item_7  1.218856  0.05868741
#> Item_8  1.211653  0.74691657
#> Item_9  1.282360  0.68160427
#> Item_10 1.256161  1.07627774
#> Item_11 1.251319 -2.15796299
#> Item_12 1.255168  1.38552933
#> Item_13 1.266296  0.19768316
#> Item_14 1.276009 -0.96253531
#> Item_15 1.267829 -1.31620590
pirt(mod, estimator = 'LKA')  # see Doebler and Doebler (2020)
#>                a           d
#> Item_1  1.398284 -0.80424615
#> Item_2  1.339649  0.46221891
#> Item_3  1.277674 -0.47923195
#> Item_4  1.243076  1.45694307
#> Item_5  1.304841  0.74678874
#> Item_6  1.247125  1.20963885
#> Item_7  1.218358  0.05866344
#> Item_8  1.211198  0.74663581
#> Item_9  1.281878  0.68134825
#> Item_10 1.255723  1.07590281
#> Item_11 1.251138 -2.15765088
#> Item_12 1.254998  1.38534227
#> Item_13 1.266129  0.19765712
#> Item_14 1.275861 -0.96242341
#> Item_15 1.267624 -1.31599326

# plots
plot(pmod)

plot(pmod, type = 'info')

plot(pmod, type = 'trace')

plot(pmod, type = 'infotrace')

itemplot(pmod, 1, type = 'info', CE=TRUE)


# standardized loadings
summary(pmod)
#>            F1    h2
#> Item_1  0.628 0.394
#> Item_2  0.610 0.373
#> Item_3  0.590 0.348
#> Item_4  0.593 0.352
#> Item_5  0.602 0.362
#> Item_6  0.589 0.347
#> Item_7  0.571 0.326
#> Item_8  0.573 0.328
#> Item_9  0.595 0.354
#> Item_10 0.590 0.348
#> Item_11 0.596 0.356
#> Item_12 0.592 0.350
#> Item_13 0.592 0.351
#> Item_14 0.598 0.357
#> Item_15 0.596 0.355
#> 
#>         SE.F1
#> Item_1  0.011
#> Item_2  0.011
#> Item_3  0.011
#> Item_4  0.012
#> Item_5  0.011
#> Item_6  0.013
#> Item_7  0.012
#> Item_8  0.012
#> Item_9  0.012
#> Item_10 0.012
#> Item_11 0.015
#> Item_12 0.013
#> Item_13 0.012
#> Item_14 0.012
#> Item_15 0.013
#> 
#> SS loadings:  5.3 
#> Proportion Var:  0.353 
#> 
#> Factor correlations: 
#> 
#>    F1
#> F1  1

# factor scores (EAP)
fscores(pmod, method = 'EAPsum', full.scores=FALSE) # EAPs for sum-scores
#>    Sum.Scores     F1 SE_F1 observed expected std.res
#> 0           0 -2.155 0.579      224  110.708  10.767
#> 1           1 -1.777 0.524      371  250.473   7.616
#> 2           2 -1.460 0.486      464  390.659   3.711
#> 3           3 -1.181 0.460      513  522.919   0.434
#> 4           4 -0.928 0.442      631  644.126   0.517
#> 5           5 -0.691 0.430      673  751.819   2.875
#> 6           6 -0.463 0.424      763  842.805   2.749
#> 7           7 -0.239 0.422      802  912.738   3.665
#> 8           8 -0.015 0.423      839  956.112   3.787
#> 9           9  0.213 0.429      848  966.623   3.815
#> 10         10  0.450 0.439      839  937.928   3.230
#> 11         11  0.701 0.453      817  864.723   1.623
#> 12         12  0.972 0.474      844  743.983   3.667
#> 13         13  1.273 0.503      631  576.600   2.265
#> 14         14  1.618 0.543      493  371.438   6.307
#> 15         15  2.029 0.599      248  156.345   7.330

# EAP scores from full response data
fs <- fscores(pmod)

# compare to bifactor scores (marginal vs conditional)
bfs <- fscores(mod, method = 'MAP')
cor(bfs[,1], fs)
#>            F1
#> [1,] 0.980896


###########################
# Two tier example projected to simple structure

# simulate data
set.seed(1234)
a <- matrix(c(
    0,1,0.5,NA,NA,
    0,1,0.5,NA,NA,
    0,1,0.5,NA,NA,
    0,1,0.5,NA,NA,
    0,1,0.5,NA,NA,
    0,1,NA,0.5,NA,
    0,1,NA,0.5,NA,
    0,1,NA,0.5,NA,
    1,0,NA,0.5,NA,
    1,0,NA,0.5,NA,
    1,0,NA,0.5,NA,
    1,0,NA,NA,0.5,
    1,0,NA,NA,0.5,
    1,0,NA,NA,0.5,
    1,0,NA,NA,0.5,
    1,0,NA,NA,0.5),ncol=5,byrow=TRUE)

d <- matrix(rnorm(16))
items <- rep('2PL', 16)

sigma <- diag(5)
sigma[1,2] <- sigma[2,1] <- .4
dataset <- simdata(a,d,2000,itemtype=items,sigma=sigma)
itemstats(dataset)
#> $overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  2000      7.086    3.077      0.66 0.662      1.79  0.108 0.058
#> 
#> $itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  2000 2 0.288 0.453     0.241 0.093       0.650
#> Item_2  2000 2 0.571 0.495     0.276 0.124       0.646
#> Item_3  2000 2 0.705 0.456     0.245 0.097       0.650
#> Item_4  2000 2 0.133 0.340     0.183 0.061       0.656
#> Item_5  2000 2 0.601 0.490     0.246 0.106       0.650
#> Item_6  2000 2 0.587 0.492     0.274 0.103       0.646
#> Item_7  2000 2 0.379 0.485     0.304 0.119       0.642
#> Item_8  2000 2 0.378 0.485     0.256 0.099       0.649
#> Item_9  2000 2 0.386 0.487     0.246 0.090       0.650
#> Item_10 2000 2 0.322 0.467     0.261 0.097       0.648
#> Item_11 2000 2 0.402 0.490     0.315 0.125       0.640
#> Item_12 2000 2 0.318 0.466     0.278 0.112       0.646
#> Item_13 2000 2 0.368 0.482     0.281 0.127       0.645
#> Item_14 2000 2 0.498 0.500     0.277 0.117       0.646
#> Item_15 2000 2 0.669 0.471     0.254 0.106       0.649
#> Item_16 2000 2 0.482 0.500     0.300 0.127       0.642
#> 

specific <- "
S1 = 1-5
S2 = 6-11
S3 = 12-16"

model <- '
    G1 = 1-8
    G2 = 9-16
    COV = G1*G2'

# quadpts dropped for faster estimation, but not as precise
simmod <- bfactor(dataset, specific, model, quadpts = 15, TOL = 1e-3)
#> 
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -19406.703, -19406.701, -19406.694
coef(simmod, simplify=TRUE)
#> $items
#>            a1    a2    a3    a4    a5      d g u
#> Item_1  0.986 0.000 0.337 0.000 0.000 -1.104 0 1
#> Item_2  1.084 0.000 0.500 0.000 0.000  0.363 0 1
#> Item_3  0.927 0.000 0.536 0.000 0.000  1.068 0 1
#> Item_4  0.928 0.000 0.652 0.000 0.000 -2.289 0 1
#> Item_5  0.920 0.000 0.830 0.000 0.000  0.528 0 1
#> Item_6  0.965 0.000 0.000 0.462 0.000  0.433 0 1
#> Item_7  1.114 0.000 0.000 0.490 0.000 -0.639 0 1
#> Item_8  0.917 0.000 0.000 0.592 0.000 -0.619 0 1
#> Item_9  0.000 0.775 0.000 0.463 0.000 -0.542 0 1
#> Item_10 0.000 0.870 0.000 0.673 0.000 -0.924 0 1
#> Item_11 0.000 1.049 0.000 0.597 0.000 -0.512 0 1
#> Item_12 0.000 1.081 0.000 0.000 0.348 -0.954 0 1
#> Item_13 0.000 1.190 0.000 0.000 0.164 -0.698 0 1
#> Item_14 0.000 1.108 0.000 0.000 0.006 -0.011 0 1
#> Item_15 0.000 1.026 0.000 0.000 0.739  0.921 0 1
#> Item_16 0.000 1.098 0.000 0.000 0.560 -0.095 0 1
#> 
#> $means
#> G1 G2 S1 S2 S3 
#>  0  0  0  0  0 
#> 
#> $cov
#>       G1    G2 S1 S2 S3
#> G1 1.000 0.391  0  0  0
#> G2 0.391 1.000  0  0  0
#> S1 0.000 0.000  1  0  0
#> S2 0.000 0.000  0  1  0
#> S3 0.000 0.000  0  0  1
#> 

# simple structure projection
pirt2 <- pirt(simmod, model=model, project=1:2)
coef(pirt2, simplify=TRUE)
#> $items
#>            a1    a2      d g u
#> Item_1  0.964 0.000 -1.079 0 1
#> Item_2  1.032 0.000  0.345 0 1
#> Item_3  0.879 0.000  1.010 0 1
#> Item_4  0.875 0.000 -2.133 0 1
#> Item_5  0.810 0.000  0.465 0 1
#> Item_6  0.926 0.000  0.415 0 1
#> Item_7  1.063 0.000 -0.609 0 1
#> Item_8  0.857 0.000 -0.577 0 1
#> Item_9  0.000 0.742 -0.519 0 1
#> Item_10 0.000 0.801 -0.847 0 1
#> Item_11 0.000 0.980 -0.478 0 1
#> Item_12 0.000 1.055 -0.931 0 1
#> Item_13 0.000 1.183 -0.694 0 1
#> Item_14 0.000 1.109 -0.011 0 1
#> Item_15 0.000 0.931  0.833 0 1
#> Item_16 0.000 1.031 -0.089 0 1
#> 
#> $means
#> G1 G2 
#>  0  0 
#> 
#> $cov
#>      G1   G2
#> G1 1.00 0.39
#> G2 0.39 1.00
#> 

##################################
# simple structure estimates using mirt()

set.seed(1234)
a <- matrix(c(
    1.5,NA,NA,
    1.5,NA,NA,
    1.5,NA,NA,
    1.5,NA,NA,
    1.5,NA,NA,
    NA,1,NA,
    NA,1,NA,
    NA,1,NA,
    NA,1,NA,
    NA,1,NA,
    NA,1,NA,
    NA,NA,1.75,
    NA,NA,1.75,
    NA,NA,1.75,
    NA,NA,1.75,
    NA,NA,1.75),ncol=3,byrow=TRUE)

d <- matrix(rnorm(16))
items <- rep('2PL', 16)

sigma <- diag(3)
sigma[1,2] <- sigma[2,1] <- .8
dataset <- simdata(a,d,2000,itemtype=items,sigma=sigma)
itemstats(dataset)
#> $overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  2000      7.096    3.055     0.653 0.653       1.8  0.105 0.112
#> 
#> $itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  2000 2 0.297 0.457     0.299 0.160       0.633
#> Item_2  2000 2 0.544 0.498     0.315 0.173       0.630
#> Item_3  2000 2 0.685 0.464     0.307 0.148       0.632
#> Item_4  2000 2 0.144 0.352     0.223 0.113       0.643
#> Item_5  2000 2 0.589 0.492     0.317 0.180       0.630
#> Item_6  2000 2 0.615 0.487     0.265 0.106       0.637
#> Item_7  2000 2 0.380 0.486     0.282 0.122       0.635
#> Item_8  2000 2 0.404 0.491     0.262 0.120       0.638
#> Item_9  2000 2 0.392 0.488     0.257 0.095       0.638
#> Item_10 2000 2 0.304 0.460     0.273 0.099       0.636
#> Item_11 2000 2 0.386 0.487     0.268 0.107       0.637
#> Item_12 2000 2 0.338 0.473     0.204 0.222       0.645
#> Item_13 2000 2 0.363 0.481     0.210 0.208       0.645
#> Item_14 2000 2 0.508 0.500     0.230 0.229       0.642
#> Item_15 2000 2 0.650 0.477     0.211 0.204       0.644
#> Item_16 2000 2 0.496 0.500     0.228 0.255       0.642
#> 

model <- "
S1 = 1-5
S2 = 6-11
S3 = 12-16
COV = S1*S2"

# quadrature increased to help with estimation stability (less stable due to
# higher trait correlations)
simmod <- mirt(dataset, model, quadpts=26)
#> Warning: Observed log-likelihood/log-posterior may still be increasing.
#>   Final values were: 
#>   -18921.847, -18921.845, -18921.843
coef(simmod, simplify=TRUE)
#> $items
#>            a1    a2    a3      d g u
#> Item_1  1.421 0.000 0.000 -1.181 0 1
#> Item_2  1.385 0.000 0.000  0.235 0 1
#> Item_3  1.363 0.000 0.000  1.044 0 1
#> Item_4  1.458 0.000 0.000 -2.394 0 1
#> Item_5  1.483 0.000 0.000  0.497 0 1
#> Item_6  0.000 0.980 0.000  0.558 0 1
#> Item_7  0.000 1.119 0.000 -0.616 0 1
#> Item_8  0.000 1.036 0.000 -0.480 0 1
#> Item_9  0.000 0.917 0.000 -0.522 0 1
#> Item_10 0.000 0.955 0.000 -0.982 0 1
#> Item_11 0.000 0.991 0.000 -0.559 0 1
#> Item_12 0.000 0.000 1.830 -1.054 0 1
#> Item_13 0.000 0.000 1.615 -0.824 0 1
#> Item_14 0.000 0.000 1.695  0.047 0 1
#> Item_15 0.000 0.000 1.719  0.934 0 1
#> Item_16 0.000 0.000 1.925 -0.031 0 1
#> 
#> $means
#> S1 S2 S3 
#>  0  0  0 
#> 
#> $cov
#>       S1    S2 S3
#> S1 1.000 0.819  0
#> S2 0.819 1.000  0
#> S3 0.000 0.000  1
#> 
summary(simmod)
#>            S1    S2    S3    h2
#> Item_1  0.641             0.411
#> Item_2  0.631             0.398
#> Item_3  0.625             0.391
#> Item_4  0.651             0.423
#> Item_5  0.657             0.431
#> Item_6        0.499       0.249
#> Item_7        0.549       0.302
#> Item_8        0.520       0.271
#> Item_9        0.474       0.225
#> Item_10       0.489       0.240
#> Item_11       0.503       0.253
#> Item_12             0.732 0.536
#> Item_13             0.688 0.474
#> Item_14             0.706 0.498
#> Item_15             0.711 0.505
#> Item_16             0.749 0.561
#> 
#> SS loadings:  2.054 1.539 2.574 
#> Proportion Var:  0.128 0.096 0.161 
#> 
#> Factor correlations: 
#> 
#>       S1 S2 S3
#> S1 1.000      
#> S2 0.819  1   
#> S3 0.000  0  1

# project to first dimension
#  correlation structure makes it seem as though 2nd dimension
#  could be measured by first dimension (but this is only partially true)
pirt <- pirt(simmod, project=1)
coef(pirt, simplify=TRUE)
#> $items
#>             a1      d g u
#> Item_1   1.421 -1.181 0 1
#> Item_2   1.385  0.235 0 1
#> Item_3   1.363  1.044 0 1
#> Item_4   1.458 -2.394 0 1
#> Item_5   1.483  0.497 0 1
#> Item_6   0.763  0.525 0 1
#> Item_7   0.837 -0.565 0 1
#> Item_8   0.789 -0.446 0 1
#> Item_9   0.716 -0.492 0 1
#> Item_10  0.731 -0.922 0 1
#> Item_11  0.764 -0.523 0 1
#> Item_12 -0.048 -0.675 0 1
#> Item_13 -0.025 -0.562 0 1
#> Item_14  0.010  0.034 0 1
#> Item_15 -0.014  0.621 0 1
#> Item_16 -0.024 -0.016 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 

fscores(simmod, method = 'EAPsum', full.scores=FALSE)
#>    Sum.Scores     S1     S2     S3 SE_S1 SE_S2 SE_S3 observed expected std.res
#> 0           0 -1.609 -1.598 -1.232 0.671 0.692 0.648       12   12.336   0.096
#> 1           1 -1.338 -1.325 -1.022 0.678 0.693 0.681       46   39.595   1.018
#> 2           2 -1.092 -1.084 -0.826 0.694 0.702 0.721       76   78.417   0.273
#> 3           3 -0.870 -0.867 -0.636 0.718 0.719 0.772      111  123.935   1.162
#> 4           4 -0.667 -0.670 -0.443 0.746 0.742 0.835      177  170.930   0.464
#> 5           5 -0.477 -0.483 -0.242 0.774 0.767 0.915      217  213.386   0.247
#> 6           6 -0.256 -0.264 -0.092 0.771 0.763 0.950      226  238.461   0.807
#> 7           7 -0.024 -0.031  0.027 0.759 0.753 0.962      243  243.336   0.022
#> 8           8  0.209  0.203  0.136 0.750 0.747 0.961      244  229.764   0.939
#> 9           9  0.436  0.435  0.247 0.745 0.743 0.949      189  201.345   0.870
#> 10         10  0.655  0.659  0.373 0.742 0.739 0.923      179  162.975   1.255
#> 11         11  0.861  0.872  0.523 0.734 0.729 0.876      123  120.567   0.222
#> 12         12  1.052  1.071  0.697 0.711 0.703 0.803       79   80.432   0.160
#> 13         13  1.255  1.280  0.864 0.691 0.680 0.745       40   47.991   1.154
#> 14         14  1.478  1.506  1.025 0.674 0.665 0.699       26   24.502   0.303
#> 15         15  1.725  1.753  1.187 0.661 0.657 0.661       10    9.719   0.090
#> 16         16  2.003  2.027  1.355 0.651 0.658 0.631        2    2.308   0.203
fscores(pirt, method = 'EAPsum', full.scores=FALSE)
#>    Sum.Scores     F1 SE_F1 observed expected std.res
#> 0           0 -1.648 0.658       12    2.142   6.736
#> 1           1 -1.525 0.675       46   15.927   7.536
#> 2           2 -1.358 0.689       76   53.846   3.019
#> 3           3 -1.141 0.696      111  114.517   0.329
#> 4           4 -0.882 0.692      177  180.027   0.226
#> 5           5 -0.598 0.678      217  232.351   1.007
#> 6           6 -0.306 0.662      226  262.909   2.276
#> 7           7 -0.017 0.651      243  269.586   1.619
#> 8           8  0.265 0.645      244  253.216   0.579
#> 9           9  0.541 0.647      189  217.345   1.923
#> 10         10  0.814 0.654      179  168.596   0.801
#> 11         11  1.084 0.665      123  115.781   0.671
#> 12         12  1.344 0.674       79   67.927   1.344
#> 13         13  1.583 0.676       40   32.078   1.399
#> 14         14  1.788 0.668       26   11.096   4.474
#> 15         15  1.950 0.652       10    2.416   4.879
#> 16         16  2.072 0.634        2    0.241   3.581

#####################
## Using non-quadrature estimators

simmod.MHRM <- mirt(dataset, model, method='MHRM')
simmod.MHRM
#> 
#> Call:
#> mirt(data = dataset, model = model, method = "MHRM")
#> 
#> Full-information item factor analysis with 3 factor(s).
#> Converged within 0.001 tolerance after 55 MHRM iterations.
#> mirt version: 1.49.1 
#> M-step optimizer: NR1 
#> Latent density type: Gaussian 
#> Average MH acceptance ratio(s): 0.324 
#> 
#> Log-likelihood = -18922.72, SE = 0.024
#> Estimated parameters: 33 
#> AIC = 37911.43
#> BIC = 38096.26; SABIC = 37991.42
#> G2 (65502) = 8570.33, p = 1
#> RMSEA = 0, CFI = NaN, TLI = NaN
summary(simmod.MHRM)
#>            S1    S2    S3    h2
#> Item_1  0.635             0.403
#> Item_2  0.627             0.393
#> Item_3  0.626             0.392
#> Item_4  0.650             0.423
#> Item_5  0.664             0.440
#> Item_6        0.501       0.251
#> Item_7        0.550       0.302
#> Item_8        0.521       0.272
#> Item_9        0.481       0.231
#> Item_10       0.480       0.231
#> Item_11       0.506       0.256
#> Item_12             0.732 0.536
#> Item_13             0.694 0.481
#> Item_14             0.707 0.500
#> Item_15             0.713 0.508
#> Item_16             0.749 0.561
#> 
#> SS loadings:  2.052 1.542 2.586 
#> Proportion Var:  0.128 0.096 0.162 
#> 
#> Factor correlations: 
#> 
#>       S1 S2 S3
#> S1 1.000      
#> S2 0.802  1   
#> S3 0.000  0  1
anova(simmod, simmod.MHRM) # similar
#>                  AIC    SABIC       HQ      BIC    logLik     X2 df   p
#> simmod      37909.69 37989.67 37977.55 38094.51 -18921.84              
#> simmod.MHRM 37911.43 37991.42 37979.30 38096.26 -18922.72 -1.745  0 NaN

# 1) Must build a suitable grid to integrate over, with focus on the
# projected dimensions
customTheta <- pirt_customTheta(simmod.MHRM, project=1)
head(customTheta)
#>      [,1]       [,2]       [,3]
#> [1,]   -6 -1.9198144 -0.7136974
#> [2,]   -6  2.8028419  2.5620228
#> [3,]   -6 -0.6834862 -2.5189100
#> [4,]   -6  0.6846778  0.8473452
#> [5,]   -6 -2.8016503  2.1203218
#> [6,]   -6  1.9210060 -1.6245341
pairs(customTheta)


# 2) compute model with filled-in E-table, using previous parameter estimates
simmod.fill <- mirt(dataset, model, TOL=NaN, pars=m2v(simmod.MHRM),
  technical=list(customTheta=customTheta))
simmod.fill
#> 
#> Call:
#> mirt(data = dataset, model = model, pars = m2v(simmod.MHRM), 
#>     TOL = NaN, technical = list(customTheta = customTheta))
#> 
#> Full-information item factor analysis with 3 factor(s).
#> Converged within NaN tolerance after 1 EM iterations.
#> mirt version: 1.49.1 
#> M-step optimizer: BFGS 
#> EM acceleration: Ramsay 
#> Number of rectangular quadrature: 30500
#> Latent density type: Gaussian 
#> 
#> Log-likelihood = -18927.86
#> Estimated parameters: 33 
#> AIC = 37921.71
#> BIC = 38106.54; SABIC = 38001.7
#> G2 (65502) = 8581.22, p = 1
#> RMSEA = 0, CFI = NaN, TLI = NaN

# 3) Use model with filled-in E-table
pirt2 <- pirt(simmod.fill, project=1)
coef(pirt2, simplify=TRUE)$items
#>                  a1           d g u
#> Item_1   1.41324675 -1.17022432 0 1
#> Item_2   1.38063564  0.24320323 0 1
#> Item_3   1.36924614  1.05388488 0 1
#> Item_4   1.46441036 -2.39059722 0 1
#> Item_5   1.50175946  0.50847148 0 1
#> Item_6   0.75060643  0.52703329 0 1
#> Item_7   0.82064750 -0.55763688 0 1
#> Item_8   0.77567867 -0.43953756 0 1
#> Item_9   0.70742192 -0.48723088 0 1
#> Item_10  0.71362512 -0.91346041 0 1
#> Item_11  0.75179937 -0.51649687 0 1
#> Item_12 -0.04726063 -0.67505309 0 1
#> Item_13 -0.02517624 -0.56257980 0 1
#> Item_14  0.01133621  0.03406220 0 1
#> Item_15 -0.01385127  0.62119669 0 1
#> Item_16 -0.02406279 -0.01612285 0 1
coef(pirt, simplify=TRUE)$items
#>                  a1           d g u
#> Item_1   1.42067252 -1.18099846 0 1
#> Item_2   1.38458733  0.23526930 0 1
#> Item_3   1.36294673  1.04413201 0 1
#> Item_4   1.45804513 -2.39435934 0 1
#> Item_5   1.48262381  0.49656447 0 1
#> Item_6   0.76312140  0.52487176 0 1
#> Item_7   0.83660584 -0.56487240 0 1
#> Item_8   0.78934274 -0.44561735 0 1
#> Item_9   0.71607774 -0.49233697 0 1
#> Item_10  0.73105045 -0.92173336 0 1
#> Item_11  0.76417860 -0.52251629 0 1
#> Item_12 -0.04764054 -0.67482363 0 1
#> Item_13 -0.02452659 -0.56244928 0 1
#> Item_14  0.01046151  0.03400438 0 1
#> Item_15 -0.01377456  0.62126636 0 1
#> Item_16 -0.02381552 -0.01600235 0 1

# }


if (FALSE) { # \dontrun{

# randomized Halton sequence
theta <- pirt_customTheta(mod, quadpts2=50)
head(theta)
pairs(theta)

# Fixed Halton sequence for nuisance dimensions
theta <- pirt_customTheta(mod, grid='Halton')
head(theta)
pairs(theta)

# rectangular
theta <- pirt_customTheta(mod, grid='rectangular', quadpts=61, quadpts2=5)
head(theta)
pairs(theta)


} # }
```
