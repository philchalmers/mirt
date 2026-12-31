# Fit IRT models with covariates and random effects

Fits IRT models in which properties of the people (e.g., age or
treatment group) and of the items (e.g., item type) are used to explain
the responses. When only fixed effects are included this is also known
as 'explanatory IRT', while models with random effects (e.g., for
students within schools) are known as multilevel or mixed-effects IRT
models.

## Usage

``` r
mixedmirt(
  data,
  covdata = NULL,
  model = 1,
  fixed = ~1,
  random = NULL,
  itemtype = "Rasch",
  lr.fixed = ~1,
  lr.random = NULL,
  itemdesign = NULL,
  constrain = NULL,
  pars = NULL,
  return.design = FALSE,
  SE = TRUE,
  internal_constraints = TRUE,
  technical = list(SEtol = 1e-04),
  ...
)
```

## Arguments

- data:

  a `matrix` or `data.frame` that consists of numerically ordered data,
  organized in the form of integers, with missing data coded as `NA`.
  Logical and factor responses are also accepted (see
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md))

- covdata:

  a `data.frame` with one row per person (i.e., `nrow(data)` rows)
  containing the person-level predictors, for both the fixed and random
  effects. People with missing values in this object are removed from
  the analysis

- model:

  an object returned from, or a string to be passed to,
  [`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
  to declare how the IRT model is to be estimated. See
  [`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
  and [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
  for more detail

- fixed:

  a right sided R formula for specifying the fixed effect (aka
  'explanatory') predictors from `covdata` and `itemdesign`. Include the
  reserved keyword `items` to estimate an intercept for each item (e.g.,
  `~ 0 + items + X`). If any polytomous items are modeled then `items`
  cannot be used, since all intercept parameters are already estimated,
  and the intercept of the fixed design matrix is omitted (or a
  reference group, for formulas without an intercept such as
  `~ 0 + group`). Count and binomial itemtypes (e.g., `'poisson'` and
  `'btm'`) have a single intercept, and are therefore specified in the
  same way as dichotomous items

- random:

  a right sided formula or list of formulas containing crossed random
  effects of the form `v1 + ... v_n | G`, where `G` is the grouping
  variable and `v_n` are random numeric predictors within each group.
  For example, `~ 1 | G` includes a random intercept for each group. By
  default the correlations between the random effects are estimated, but
  can be suppressed by including the `~ -1 + ...` or 0 constant. `G` may
  contain interaction terms, such as `group:items` to include cross or
  person-level interactions effects

- itemtype:

  same as itemtype in
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
  except that when the `fixed` or `random` inputs are used the following
  item types are not supported:
  `c('PC2PL', 'PC3PL', '2PLNRM', '3PLNRM', '3PLuNRM', '4PLNRM')`. For
  continuous `'crm'` items the fixed and random effects shift the mean
  of the logit-transformed responses, and, as with polytomous items, the
  item intercepts (`b`) are always estimated, so the `items` variable
  cannot be used in `fixed` and the fixed formula should include an
  intercept (e.g., `fixed = ~ X`)

- lr.fixed:

  an R formula (or list of formulas) indicating how the variables in
  `covdata` predict the latent traits. This is used to construct the
  so-called 'latent regression model' to explain person-level
  ability/trait differences. If a named list of formulas is supplied
  (where the names correspond to the latent trait names in `model`) then
  specific regression effects can be estimated for each factor.
  Supplying a single formula will use the same predictors for all latent
  traits

- lr.random:

  a list of random effect terms for modeling variability in the latent
  trait scores, where the syntax uses the same style as in the `random`
  argument. Useful for building so-called 'multilevel IRT' models which
  are non-Rasch (multilevel Rasch models do not technically require
  these because they can be built using the `fixed` and `random` inputs
  alone)

- itemdesign:

  a `data.frame` with one row per item, containing the item-level
  predictors that are used in the `fixed` formula. By default an `items`
  variable is reserved for modeling the item intercept parameters

- constrain:

  a list indicating parameter equality constraints. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  more detail

- pars:

  used for parameter starting values. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  more detail

- return.design:

  logical; return the design matrices before they have (potentially)
  been reassigned?

- SE:

  logical; compute the standard errors by approximating the information
  matrix using the MHRM algorithm? Default is TRUE

- internal_constraints:

  logical; use the internally defined constraints for constraining
  effects across persons and items? Default is TRUE. Setting this to
  FALSE runs the risk of under-identification

- technical:

  the technical list passed to the MH-RM estimation engine.
  Additionally, the argument `RANDSTART` is available to indicate at
  which iteration (during the burn-in stage) the additional random
  effect variables should begin to be approximated (i.e., elements in
  `lr.random` and `random`). The default for `RANDSTART` is to start at
  iteration 100, and when random effects are included the default number
  of burn-in iterations is increased from 150 to 200. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  further details

- ...:

  additional arguments to be passed to the MH-RM estimation engine. See
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) for
  more details and examples

## Value

function returns an object of class `MixedClass`
([MixedClass-class](https://philchalmers.github.io/mirt/reference/MixedClass-class.md)).

## Details

Two types of effects can be included. The `fixed` and `random` inputs
affect how easy the items are (i.e., the item intercepts), while the
`lr.fixed` and `lr.random` inputs affect the latent traits themselves
(latent regression). Predicted values for the random effects are
available with the
[`randef`](https://philchalmers.github.io/mirt/reference/randef.md)
function.

If only fixed effects on the latent traits are needed, the `formula`
input in [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md)
may be simpler. Models are always estimated using the MH-RM algorithm.
Some of the computations can be sped up by defining a
[`mirtCluster`](https://philchalmers.github.io/mirt/reference/mirtCluster.md).

## Technical details

For dichotomous response models, `mixedmirt` follows the general form

\$\$P(x = 1\|\theta, \psi) = g + \frac{(u - g)}{1 + exp(-1 \* \[\theta
a + X \beta + Z \delta\])}\$\$

where X is a design matrix with associated \\\beta\\ fixed effect
intercept coefficients, and Z is a design matrix with associated
\\\delta\\ random effects for the intercepts. For easier interpretation,
the item intercepts in \\X \beta\\ are reported as the usual intercept
parameters in mirt (e.g., `'d'`). To see the design matrices before this
step use `return.design = TRUE`.

Polytomous IRT models follow a similar format, except that the item
intercepts are always estimated automatically. The `items` term must
therefore be omitted from the `fixed` formula. If there is a mixture of
dichotomous and polytomous items the intercepts for the dichotomous
items are also estimated automatically.

The `lr.fixed` and `lr.random` inputs decompose the latent traits such
that

\$\$\theta = V \Gamma + W \zeta + \epsilon\$\$

where V and W are fixed and random effects design matrices for the
associated coefficients.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Chalmers, R. P. (2015). Extended Mixed-Effects Item Response Models with
the MH-RM Algorithm. *Journal of Educational Measurement, 52*, 200-222.
[doi:10.1111/jedm.12072](https://doi.org/10.1111/jedm.12072)

## See also

[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
[`randef`](https://philchalmers.github.io/mirt/reference/randef.md),
[`fixef`](https://philchalmers.github.io/mirt/reference/fixef.md),
[`boot.mirt`](https://philchalmers.github.io/mirt/reference/boot.mirt.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

# make some data
set.seed(1234)
N <- 750
a <- matrix(rlnorm(10,.3,1),10,1)
d <- matrix(rnorm(10), 10)
Theta <- matrix(sort(rnorm(N)))
pseudoIQ <- Theta * 5 + 100  + rnorm(N, 0 , 5)
pseudoIQ <- (pseudoIQ - mean(pseudoIQ))/10  #rescale variable for numerical stability
group <- factor(rep(c('G1','G2','G3'), each = N/3))
data <- simdata(a,d,N, itemtype = rep('2PL',10), Theta=Theta)
covdata <- data.frame(group, pseudoIQ)

itemstats(data)
#> $overall
#>    N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  750      4.655    2.346     0.666 0.671     1.345  0.166 0.133
#> 
#> $itemstats
#>           N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  750 2 0.363 0.481     0.172 0.041       0.678
#> Item_2  750 2 0.335 0.472     0.485 0.265       0.617
#> Item_3  750 2 0.428 0.495     0.580 0.380       0.594
#> Item_4  750 2 0.512 0.500     0.021 0.019       0.708
#> Item_5  750 2 0.628 0.484     0.490 0.280       0.615
#> Item_6  750 2 0.472 0.500     0.523 0.343       0.607
#> Item_7  750 2 0.385 0.487     0.286 0.101       0.657
#> Item_8  750 2 0.301 0.459     0.312 0.140       0.651
#> Item_9  750 2 0.319 0.466     0.307 0.122       0.652
#> Item_10 750 2 0.912 0.283     0.180 0.038       0.670
#> 

# use parallel computing
if(interactive()) mirtCluster()

# specify IRT model
model <- 'Theta = 1-10'

# model with no person predictors
mod0 <- mirt(data, model, itemtype = 'Rasch')

# group as a fixed effect predictor (aka, uniform dif)
mod1 <- mixedmirt(data, covdata, model, fixed = ~ 0 + group + items)
#> , Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.1804, Max-Change = 0.1582, Max-Change = 0.1359, Max-Change = 0.1172, Max-Change = 0.1000, Max-Change = 0.0848, Max-Change = 0.0698, Max-Change = 0.0570, Max-Change = 0.0459, Max-Change = 0.0370, Max-Change = 0.0293, Max-Change = 0.0246, Max-Change = 0.0201, Max-Change = 0.0183, Max-Change = 0.0156, Max-Change = 0.0103, Max-Change = 0.0106, Max-Change = 0.0098, Max-Change = 0.0093, Max-Change = 0.0055, Max-Change = 0.0062, Max-Change = 0.0108, Max-Change = 0.0065, Max-Change = 0.0076, Max-Change = 0.0137, Max-Change = 0.0067, Max-Change = 0.0036, Max-Change = 0.0023, Max-Change = 0.0095, Max-Change = 0.0108, Max-Change = 0.0141, Max-Change = 0.0083, Max-Change = 0.0064, Max-Change = 0.0056, Max-Change = 0.0151, Max-Change = 0.0066, Max-Change = 0.0049, Max-Change = 0.0097, Max-Change = 0.0052, Max-Change = 0.0064, Max-Change = 0.0080, Max-Change = 0.0028, Max-Change = 0.0076, Max-Change = 0.0055, Max-Change = 0.0063, Max-Change = 0.0047, Max-Change = 0.0077, Max-Change = 0.0048, Max-Change = 0.0053, Max-Change = 0.0095, Max-Change = 0.0085, Max-Change = 0.0055, Max-Change = 0.0095, Max-Change = 0.0115, Max-Change = 0.0062, Max-Change = 0.0076, Max-Change = 0.0043, Max-Change = 0.0053, Max-Change = 0.0035, Max-Change = 0.0064, Max-Change = 0.0078, Max-Change = 0.0051, Max-Change = 0.0046, Max-Change = 0.0057, Max-Change = 0.0020, Max-Change = 0.0050, Max-Change = 0.0058, Max-Change = 0.0027, Max-Change = 0.0093, Max-Change = 0.0032, Max-Change = 0.0042, Max-Change = 0.0052, Max-Change = 0.0036, Max-Change = 0.0018, Max-Change = 0.0045, Max-Change = 0.0024, Max-Change = 0.0042, Max-Change = 0.0082, Max-Change = 0.0086, Max-Change = 0.0041, Max-Change = 0.0053, Max-Change = 0.0045, Max-Change = 0.0170, Max-Change = 0.0099, Max-Change = 0.0101, Max-Change = 0.0036, Max-Change = 0.0036, Max-Change = 0.0038, Max-Change = 0.0076, Max-Change = 0.0062, Max-Change = 0.0065, Max-Change = 0.0065, Max-Change = 0.0056, Max-Change = 0.0076, Max-Change = 0.0084, Max-Change = 0.0055, Max-Change = 0.0083, Max-Change = 0.0023, Max-Change = 0.0065, Max-Change = 0.0067, Max-Change = 0.0066, Max-Change = 0.0082, Max-Change = 0.0057, Max-Change = 0.0032, Max-Change = 0.0022, Max-Change = 0.0035, Max-Change = 0.0064, Max-Change = 0.0047, Max-Change = 0.0093, Max-Change = 0.0073, Max-Change = 0.0025, Max-Change = 0.0040, Max-Change = 0.0090, Max-Change = 0.0089, Max-Change = 0.0055, Max-Change = 0.0073, Max-Change = 0.0068, Max-Change = 0.0070, Max-Change = 0.0012, Max-Change = 0.0116, Max-Change = 0.0067, Max-Change = 0.0072, Max-Change = 0.0057, Max-Change = 0.0018, Max-Change = 0.0095, Max-Change = 0.0058, Max-Change = 0.0035, Max-Change = 0.0024, Max-Change = 0.0059, Max-Change = 0.0059, Max-Change = 0.0058, Max-Change = 0.0080, Max-Change = 0.0033, Max-Change = 0.0074, Max-Change = 0.0073, Max-Change = 0.0078, Max-Change = 0.0066, Max-Change = 0.0064, Max-Change = 0.0035, Max-Change = 0.0048, Max-Change = 0.0064, Max-Change = 0.0050, Max-Change = 0.0039, Max-Change = 0.0038, Max-Change = 0.0065, Max-Change = 0.0068, Max-Change = 0.0092, Max-Change = 0.0043, Max-Change = 0.0068, Max-Change = 0.0037, Max-Change = 0.0050, Max-Change = 0.0054, Max-Change = 0.0032, Max-Change = 0.0052, Max-Change = 0.0028, Max-Change = 0.0067, Max-Change = 0.0052, Max-Change = 0.0035, Max-Change = 0.0057, Max-Change = 0.0049, Max-Change = 0.0056, Max-Change = 0.0030, Max-Change = 0.0007, Max-Change = 0.0016, Max-Change = 0.0075, Max-Change = 0.0040, Max-Change = 0.0058, Max-Change = 0.0023, Max-Change = 0.0035, Max-Change = 0.0011, Max-Change = 0.0046, Max-Change = 0.0061, Max-Change = 0.0018, Max-Change = 0.0095, Max-Change = 0.0076, Max-Change = 0.0073, Max-Change = 0.0022, Max-Change = 0.0035, Max-Change = 0.0048, Max-Change = 0.0053, Max-Change = 0.0102, Max-Change = 0.0054, Max-Change = 0.0048, Max-Change = 0.0028, Max-Change = 0.0055, Max-Change = 0.0081, Max-Change = 0.0010, Max-Change = 0.0050, Max-Change = 0.0072, Max-Change = 0.0047, Max-Change = 0.0100, Max-Change = 0.0074, Max-Change = 0.0054, Max-Change = 0.0040, Max-Change = 0.0051, Max-Change = 0.0031, Max-Change = 0.0062, Max-Change = 0.0077, Max-Change = 0.0071, Max-Change = 0.0033, Max-Change = 0.0062, Max-Change = 0.0026, Max-Change = 0.0040, Max-Change = 0.0086, Max-Change = 0.0046, Max-Change = 0.0067, Max-Change = 0.0048, Max-Change = 0.0070, Max-Change = 0.0062, Max-Change = 0.0078, Max-Change = 0.0077, Max-Change = 0.0041, Max-Change = 0.0018, Max-Change = 0.0074, Max-Change = 0.0023, Max-Change = 0.0036, Max-Change = 0.0037, Max-Change = 0.0045, Max-Change = 0.0059, Max-Change = 0.0057, Max-Change = 0.0042, Max-Change = 0.0059, Max-Change = 0.0054, Max-Change = 0.0096, Max-Change = 0.0061, Max-Change = 0.0041, Max-Change = 0.0048, Max-Change = 0.0029, Max-Change = 0.0087, Max-Change = 0.0017, Max-Change = 0.0022, Max-Change = 0.0036, Max-Change = 0.0031, Max-Change = 0.0031, Max-Change = 0.0025, Max-Change = 0.0085, Max-Change = 0.0045, Max-Change = 0.0064, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0048, gam = 0.1057, Max-Change = 0.0032, gam = 0.0780, Max-Change = 0.0010, gam = 0.0629, Max-Change = 0.0022, gam = 0.0532, Max-Change = 0.0012, gam = 0.0464, Max-Change = 0.0022, gam = 0.0413, Max-Change = 0.0008, gam = 0.0374, Max-Change = 0.0012, gam = 0.0342, Max-Change = 0.0016, gam = 0.0316, Max-Change = 0.0006, gam = 0.0294, Max-Change = 0.0006, gam = 0.0276, Max-Change = 0.0006

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
anova(mod0, mod1)
#>           AIC    SABIC       HQ      BIC    logLik      X2 df p
#> mod0 8799.543 8815.435 8819.126 8850.364 -4388.772             
#> mod1 8110.087 8128.868 8133.229 8170.148 -4042.043 693.457  2 0
summary(mod1)
#> 
#> Call:
#> mixedmirt(data = data, covdata = covdata, model = model, fixed = ~0 + 
#>     group + items)
#> 
#> --------------
#> FIXED EFFECTS:
#>         Estimate Std.Error z.value
#> groupG1   -1.858     0.101 -18.331
#> groupG2   -0.748     0.094  -7.943
#> groupG3    0.515     0.094   5.485
#> 
#> --------------
#> RANDOM EFFECT COVARIANCE(S):
#> Correlations on upper diagonal
#> 
#> $Theta
#>       Theta
#> Theta 0.118
#> 
coef(mod1)
#> $Item_1
#>         groupG1 groupG2 groupG3 a1  d  g  u
#> par      -1.858  -0.748   0.515  1  0  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA NA NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA NA NA NA
#> 
#> $Item_2
#>         groupG1 groupG2 groupG3 a1      d  g  u
#> par      -1.858  -0.748   0.515  1 -0.152  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA -0.388 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA  0.084 NA NA
#> 
#> $Item_3
#>         groupG1 groupG2 groupG3 a1     d  g  u
#> par      -1.858  -0.748   0.515  1 0.340  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA 0.109 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA 0.572 NA NA
#> 
#> $Item_4
#>         groupG1 groupG2 groupG3 a1     d  g  u
#> par      -1.858  -0.748   0.515  1 0.763  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA 0.532 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA 0.994 NA NA
#> 
#> $Item_5
#>         groupG1 groupG2 groupG3 a1     d  g  u
#> par      -1.858  -0.748   0.515  1 1.353  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA 1.118 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA 1.589 NA NA
#> 
#> $Item_6
#>         groupG1 groupG2 groupG3 a1     d  g  u
#> par      -1.858  -0.748   0.515  1 0.563  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA 0.332 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA 0.793 NA NA
#> 
#> $Item_7
#>         groupG1 groupG2 groupG3 a1      d  g  u
#> par      -1.858  -0.748   0.515  1  0.120  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA -0.113 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA  0.353 NA NA
#> 
#> $Item_8
#>         groupG1 groupG2 groupG3 a1      d  g  u
#> par      -1.858  -0.748   0.515  1 -0.339  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA -0.578 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA -0.101 NA NA
#> 
#> $Item_9
#>         groupG1 groupG2 groupG3 a1      d  g  u
#> par      -1.858  -0.748   0.515  1 -0.241  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA -0.478 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA -0.004 NA NA
#> 
#> $Item_10
#>         groupG1 groupG2 groupG3 a1     d  g  u
#> par      -1.858  -0.748   0.515  1 3.432  0  1
#> CI_2.5   -2.057  -0.932   0.331 NA 3.115 NA NA
#> CI_97.5  -1.659  -0.563   0.699 NA 3.749 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0  0.118
#> CI_2.5      NA  0.048
#> CI_97.5     NA  0.188
#> 

if (FALSE) { # \dontrun{
# same model as above in lme4
wide <- data.frame(id=1:nrow(data),data,covdata)
long <- reshape2::melt(wide, id.vars = c('id', 'group', 'pseudoIQ'))
library(lme4)
lmod0 <- glmer(value ~ 0 + variable + (1|id), long, family = binomial)
lmod1 <- glmer(value ~ 0 + group + variable + (1|id), long, family = binomial)
anova(lmod0, lmod1)
} # }

# }

if (FALSE) { # \dontrun{
# model using 2PL items instead of Rasch
mod1b <- mixedmirt(data, covdata, model, fixed = ~ 0 + group + items, itemtype = '2PL')
anova(mod1, mod1b) #better with 2PL models using all criteria (as expected, given simdata pars)

# continuous predictor with group
mod2 <- mixedmirt(data, covdata, model, fixed = ~ 0 + group + items + pseudoIQ)
summary(mod2)
anova(mod1b, mod2)
} # }

# \donttest{

# view fixed design matrix with and without unique item level intercepts
withint <- mixedmirt(data, covdata, model, fixed = ~ 0 + items + group, return.design = TRUE)
withoutint <- mixedmirt(data, covdata, model, fixed = ~ 0 + group, return.design = TRUE)

# notice that in result above, the intercepts 'items1 to items 10' were reassigned to 'd'
head(withint$X)
#>     items1 items2 items3 items4 items5 items6 items7 items8 items9 items10
#> 1.1      1      0      0      0      0      0      0      0      0       0
#> 2.1      1      0      0      0      0      0      0      0      0       0
#> 3.1      1      0      0      0      0      0      0      0      0       0
#> 4.1      1      0      0      0      0      0      0      0      0       0
#> 5.1      1      0      0      0      0      0      0      0      0       0
#> 6.1      1      0      0      0      0      0      0      0      0       0
#>     groupG2 groupG3
#> 1.1       0       0
#> 2.1       0       0
#> 3.1       0       0
#> 4.1       0       0
#> 5.1       0       0
#> 6.1       0       0
tail(withint$X)
#>        items1 items2 items3 items4 items5 items6 items7 items8 items9 items10
#> 745.10      0      0      0      0      0      0      0      0      0       1
#> 746.10      0      0      0      0      0      0      0      0      0       1
#> 747.10      0      0      0      0      0      0      0      0      0       1
#> 748.10      0      0      0      0      0      0      0      0      0       1
#> 749.10      0      0      0      0      0      0      0      0      0       1
#> 750.10      0      0      0      0      0      0      0      0      0       1
#>        groupG2 groupG3
#> 745.10       0       1
#> 746.10       0       1
#> 747.10       0       1
#> 748.10       0       1
#> 749.10       0       1
#> 750.10       0       1
head(withoutint$X) # no intercepts design here to be reassigned into item intercepts
#>     groupG1 groupG2 groupG3
#> 1.1       1       0       0
#> 2.1       1       0       0
#> 3.1       1       0       0
#> 4.1       1       0       0
#> 5.1       1       0       0
#> 6.1       1       0       0
tail(withoutint$X)
#>        groupG1 groupG2 groupG3
#> 745.10       0       0       1
#> 746.10       0       0       1
#> 747.10       0       0       1
#> 748.10       0       0       1
#> 749.10       0       0       1
#> 750.10       0       0       1

###################################################
### random effects
# make the number of groups much larger
covdata$group <- factor(rep(paste0('G',1:50), each = N/50))

# random groups
rmod1 <- mixedmirt(data, covdata, 1, fixed = ~ 0 + items, random = ~ 1|group)
#> , Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.1864, Max-Change = 0.1623, Max-Change = 0.1436, Max-Change = 0.1243, Max-Change = 0.1035, Max-Change = 0.0953, Max-Change = 0.0862, Max-Change = 0.0730, Max-Change = 0.0612, Max-Change = 0.0490, Max-Change = 0.0426, Max-Change = 0.0342, Max-Change = 0.0359, Max-Change = 0.0255, Max-Change = 0.0251, Max-Change = 0.0175, Max-Change = 0.0105, Max-Change = 0.0121, Max-Change = 0.0184, Max-Change = 0.0194, Max-Change = 0.0092, Max-Change = 0.0064, Max-Change = 0.0083, Max-Change = 0.0065, Max-Change = 0.0026, Max-Change = 0.0066, Max-Change = 0.0110, Max-Change = 0.0004, Max-Change = 0.0044, Max-Change = 0.0104, Max-Change = 0.0118, Max-Change = 0.0071, Max-Change = 0.0056, Max-Change = 0.0073, Max-Change = 0.0134, Max-Change = 0.0043, Max-Change = 0.0143, Max-Change = 0.0042, Max-Change = 0.0109, Max-Change = 0.0061, Max-Change = 0.0096, Max-Change = 0.0130, Max-Change = 0.0158, Max-Change = 0.0124, Max-Change = 0.0075, Max-Change = 0.0080, Max-Change = 0.0056, Max-Change = 0.0025, Max-Change = 0.0109, Max-Change = 0.0030, Max-Change = 0.0135, Max-Change = 0.0156, Max-Change = 0.0136, Max-Change = 0.0085, Max-Change = 0.0083, Max-Change = 0.0118, Max-Change = 0.0017, Max-Change = 0.0074, Max-Change = 0.0278, Max-Change = 0.0030, Max-Change = 0.0086, Max-Change = 0.0053, Max-Change = 0.0006, Max-Change = 0.0139, Max-Change = 0.0106, Max-Change = 0.0060, Max-Change = 0.0048, Max-Change = 0.0084, Max-Change = 0.0076, Max-Change = 0.0094, Max-Change = 0.0090, Max-Change = 0.0120, Max-Change = 0.0036, Max-Change = 0.0029, Max-Change = 0.0089, Max-Change = 0.0036, Max-Change = 0.0030, Max-Change = 0.0074, Max-Change = 0.0044, Max-Change = 0.0153, Max-Change = 0.0043, Max-Change = 0.0295, Max-Change = 0.0054, Max-Change = 0.0105, Max-Change = 0.0154, Max-Change = 0.0094, Max-Change = 0.0021, Max-Change = 0.0077, Max-Change = 0.0113, Max-Change = 0.0035, Max-Change = 0.0045, Max-Change = 0.0065, Max-Change = 0.2000, Max-Change = 0.1344, Max-Change = 0.0744, Max-Change = 0.0786, Max-Change = 0.0581, Max-Change = 0.0426, Max-Change = 0.0315, Max-Change = 0.0381, Max-Change = 0.0227, Max-Change = 0.0228, Max-Change = 0.0159, Max-Change = 0.0193, Max-Change = 0.0112, Max-Change = 0.0092, Max-Change = 0.0150, Max-Change = 0.0126, Max-Change = 0.0093, Max-Change = 0.0185, Max-Change = 0.0088, Max-Change = 0.0108, Max-Change = 0.0167, Max-Change = 0.0128, Max-Change = 0.0118, Max-Change = 0.0094, Max-Change = 0.0056, Max-Change = 0.0258, Max-Change = 0.0316, Max-Change = 0.0118, Max-Change = 0.0106, Max-Change = 0.0198, Max-Change = 0.0252, Max-Change = 0.0309, Max-Change = 0.0159, Max-Change = 0.0162, Max-Change = 0.0087, Max-Change = 0.0045, Max-Change = 0.0110, Max-Change = 0.0057, Max-Change = 0.0069, Max-Change = 0.0039, Max-Change = 0.0225, Max-Change = 0.0115, Max-Change = 0.0144, Max-Change = 0.0102, Max-Change = 0.0078, Max-Change = 0.0102, Max-Change = 0.0065, Max-Change = 0.0275, Max-Change = 0.0248, Max-Change = 0.0045, Max-Change = 0.0114, Max-Change = 0.0065, Max-Change = 0.0160, Max-Change = 0.0145, Max-Change = 0.0068, Max-Change = 0.0129, Max-Change = 0.0116, Max-Change = 0.0161, Max-Change = 0.0138, Max-Change = 0.0076, Max-Change = 0.0139, Max-Change = 0.0116, Max-Change = 0.0067, Max-Change = 0.0162, Max-Change = 0.0228, Max-Change = 0.0090, Max-Change = 0.0079, Max-Change = 0.0054, Max-Change = 0.0223, Max-Change = 0.0171, Max-Change = 0.0075, Max-Change = 0.0105, Max-Change = 0.0246, Max-Change = 0.0028, Max-Change = 0.0061, Max-Change = 0.0095, Max-Change = 0.0026, Max-Change = 0.0123, Max-Change = 0.0207, Max-Change = 0.0063, Max-Change = 0.0044, Max-Change = 0.0084, Max-Change = 0.0051, Max-Change = 0.0050, Max-Change = 0.0085, Max-Change = 0.0051, Max-Change = 0.0207, Max-Change = 0.0080, Max-Change = 0.0121, Max-Change = 0.0258, Max-Change = 0.0036, Max-Change = 0.0144, Max-Change = 0.0108, Max-Change = 0.0057, Max-Change = 0.0055, Max-Change = 0.0196, Max-Change = 0.0071, Max-Change = 0.0062, Max-Change = 0.0077, Max-Change = 0.0068, Max-Change = 0.0187, Max-Change = 0.0174, Max-Change = 0.0161, Max-Change = 0.0129, Max-Change = 0.0047, Max-Change = 0.0088, Max-Change = 0.0096, Max-Change = 0.0171, Max-Change = 0.0073, Max-Change = 0.0098, Max-Change = 0.0079, Max-Change = 0.0198, Max-Change = 0.0111, Max-Change = 0.0425, Max-Change = 0.0146, Max-Change = 0.0073, Max-Change = 0.0110, Max-Change = 0.0258, Max-Change = 0.0168, Max-Change = 0.0345, Max-Change = 0.0010, Max-Change = 0.0187, Max-Change = 0.0113, Max-Change = 0.0134, Max-Change = 0.0198, Max-Change = 0.0027, Max-Change = 0.0127, Max-Change = 0.0065, Max-Change = 0.0132, Max-Change = 0.0139, Max-Change = 0.0045, Max-Change = 0.0400, Max-Change = 0.0098, Max-Change = 0.0053, Max-Change = 0.0015, Max-Change = 0.0103, Max-Change = 0.0102, Max-Change = 0.0054, Max-Change = 0.0199, Max-Change = 0.0100, Max-Change = 0.0041, Max-Change = 0.0184, Max-Change = 0.0145, Max-Change = 0.0103, Max-Change = 0.0038, Max-Change = 0.0143, Max-Change = 0.0152, Max-Change = 0.0110, Max-Change = 0.0068, Max-Change = 0.0118, Max-Change = 0.0066, Max-Change = 0.0130, Max-Change = 0.0208, Max-Change = 0.0037, Max-Change = 0.0121, Max-Change = 0.0141, Max-Change = 0.0072, Max-Change = 0.0143, Max-Change = 0.0123, Max-Change = 0.0070, Max-Change = 0.0035, Max-Change = 0.0055, Max-Change = 0.0196, Max-Change = 0.0027, Max-Change = 0.0068, Max-Change = 0.0078, Max-Change = 0.0070, Max-Change = 0.0023, Max-Change = 0.0069, Max-Change = 0.0069, Max-Change = 0.0115, Max-Change = 0.0052, Max-Change = 0.0048, Max-Change = 0.0232, Max-Change = 0.0055, Max-Change = 0.0128, Max-Change = 0.0051, Max-Change = 0.0093, Max-Change = 0.0252, Max-Change = 0.0142, Max-Change = 0.0101, Max-Change = 0.0092, Max-Change = 0.0333, Max-Change = 0.0122, Max-Change = 0.0084, Max-Change = 0.0098, Max-Change = 0.0081, Max-Change = 0.0300, Max-Change = 0.0306, Max-Change = 0.0112, Max-Change = 0.0048, Max-Change = 0.0091, Max-Change = 0.0088, Max-Change = 0.0263, Max-Change = 0.0100, Max-Change = 0.0118, Max-Change = 0.0103, Max-Change = 0.0021, Max-Change = 0.0084, Max-Change = 0.0130, Max-Change = 0.0080, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0151, gam = 0.1057, Max-Change = 0.0072, gam = 0.0780, Max-Change = 0.0048, gam = 0.0629, Max-Change = 0.0014, gam = 0.0532, Max-Change = 0.0047, gam = 0.0464, Max-Change = 0.0016, gam = 0.0413, Max-Change = 0.0021, gam = 0.0374, Max-Change = 0.0007, gam = 0.0342, Max-Change = 0.0026, gam = 0.0316, Max-Change = 0.0035, gam = 0.0294, Max-Change = 0.0018, gam = 0.0276, Max-Change = 0.0009, gam = 0.0260, Max-Change = 0.0013, gam = 0.0246, Max-Change = 0.0007, gam = 0.0233, Max-Change = 0.0016, gam = 0.0222, Max-Change = 0.0012, gam = 0.0212, Max-Change = 0.0011, gam = 0.0203, Max-Change = 0.0024, gam = 0.0195, Max-Change = 0.0020, gam = 0.0188, Max-Change = 0.0010, gam = 0.0181, Max-Change = 0.0013, gam = 0.0175, Max-Change = 0.0003, gam = 0.0169, Max-Change = 0.0011, gam = 0.0164, Max-Change = 0.0008, gam = 0.0159, Max-Change = 0.0007, gam = 0.0154, Max-Change = 0.0008

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
summary(rmod1)
#> 
#> Call:
#> mixedmirt(data = data, covdata = covdata, model = 1, fixed = ~0 + 
#>     items, random = ~1 | group)
#> 
#> 
#> --------------
#> RANDOM EFFECT COVARIANCE(S):
#> Correlations on upper diagonal
#> 
#> $Theta
#>       F1
#> F1 0.062
#> 
#> $group
#>           COV_group
#> COV_group      1.11
#> 
coef(rmod1)
#> $Item_1
#>         a1      d  g  u
#> par      1 -0.713  0  1
#> CI_2.5  NA -0.931 NA NA
#> CI_97.5 NA -0.495 NA NA
#> 
#> $Item_2
#>         a1      d  g  u
#> par      1 -0.867  0  1
#> CI_2.5  NA -1.088 NA NA
#> CI_97.5 NA -0.646 NA NA
#> 
#> $Item_3
#>         a1      d  g  u
#> par      1 -0.370  0  1
#> CI_2.5  NA -0.583 NA NA
#> CI_97.5 NA -0.156 NA NA
#> 
#> $Item_4
#>         a1      d  g  u
#> par      1  0.057  0  1
#> CI_2.5  NA -0.152 NA NA
#> CI_97.5 NA  0.267 NA NA
#> 
#> $Item_5
#>         a1     d  g  u
#> par      1 0.654  0  1
#> CI_2.5  NA 0.444 NA NA
#> CI_97.5 NA 0.864 NA NA
#> 
#> $Item_6
#>         a1      d  g  u
#> par      1 -0.145  0  1
#> CI_2.5  NA -0.356 NA NA
#> CI_97.5 NA  0.066 NA NA
#> 
#> $Item_7
#>         a1      d  g  u
#> par      1 -0.592  0  1
#> CI_2.5  NA -0.808 NA NA
#> CI_97.5 NA -0.376 NA NA
#> 
#> $Item_8
#>         a1      d  g  u
#> par      1 -1.057  0  1
#> CI_2.5  NA -1.282 NA NA
#> CI_97.5 NA -0.832 NA NA
#> 
#> $Item_9
#>         a1      d  g  u
#> par      1 -0.957  0  1
#> CI_2.5  NA -1.180 NA NA
#> CI_97.5 NA -0.735 NA NA
#> 
#> $Item_10
#>         a1     d  g  u
#> par      1 2.769  0  1
#> CI_2.5  NA 2.480 NA NA
#> CI_97.5 NA 3.058 NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0  0.062
#> CI_2.5      NA    NaN
#> CI_97.5     NA    NaN
#> 
#> $group
#>         COV_group_group
#> par               1.112
#> CI_2.5            0.656
#> CI_97.5           1.567
#> 

# }

if (FALSE) { # \dontrun{
# random groups and random items
rmod2 <- mixedmirt(data, covdata, 1, random = list(~ 1|group, ~ 1|items))
summary(rmod2)
eff <- randef(rmod2) #estimate random effects

# random slopes with fixed intercepts (suppressed correlation)
rmod3 <- mixedmirt(data, covdata, 1, fixed = ~ 0 + items, random = ~ -1 + pseudoIQ|group)
summary(rmod3)
eff <- randef(rmod3)
str(eff)
} # }

# \donttest{

###################################################
## LLTM, and 2PL version of LLTM
data(SAT12)
data <- key2binary(SAT12,
                   key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
model <- 'Theta = 1-32'

# for unconditional intercept comparison
mod <- mirt(data, model, itemtype='Rasch')
coef(mod, simplify=TRUE)
#> $items
#>         a1      d g u
#> Item.1   1 -1.077 0 1
#> Item.2   1  0.331 0 1
#> Item.3   1 -1.096 0 1
#> Item.4   1 -0.574 0 1
#> Item.5   1  0.581 0 1
#> Item.6   1 -1.912 0 1
#> Item.7   1  1.342 0 1
#> Item.8   1 -1.593 0 1
#> Item.9   1  2.324 0 1
#> Item.10  1 -0.362 0 1
#> Item.11  1  4.449 0 1
#> Item.12  1 -0.394 0 1
#> Item.13  1  0.791 0 1
#> Item.14  1  1.124 0 1
#> Item.15  1  1.724 0 1
#> Item.16  1 -0.402 0 1
#> Item.17  1  3.620 0 1
#> Item.18  1 -0.709 0 1
#> Item.19  1  0.237 0 1
#> Item.20  1  2.204 0 1
#> Item.21  1  2.684 0 1
#> Item.22  1  2.991 0 1
#> Item.23  1 -0.910 0 1
#> Item.24  1  1.153 0 1
#> Item.25  1 -0.590 0 1
#> Item.26  1 -0.179 0 1
#> Item.27  1  2.094 0 1
#> Item.28  1  0.150 0 1
#> Item.29  1 -0.769 0 1
#> Item.30  1 -0.274 0 1
#> Item.31  1  1.852 0 1
#> Item.32  1 -1.899 0 1
#> 
#> $means
#> Theta 
#>     0 
#> 
#> $cov
#>       Theta
#> Theta  0.82
#> 

# Suppose that the first 16 items were suspected to be easier than the last 16 items,
#   and we wish to test this item structure hypothesis (more intercept designs are possible
#   by including more columns).
itemdesign <- data.frame(itemorder = factor(c(rep('easier', 16), rep('harder', 16))))
rownames(itemdesign) <- colnames(data)
itemdesign
#>         itemorder
#> Item.1     easier
#> Item.2     easier
#> Item.3     easier
#> Item.4     easier
#> Item.5     easier
#> Item.6     easier
#> Item.7     easier
#> Item.8     easier
#> Item.9     easier
#> Item.10    easier
#> Item.11    easier
#> Item.12    easier
#> Item.13    easier
#> Item.14    easier
#> Item.15    easier
#> Item.16    easier
#> Item.17    harder
#> Item.18    harder
#> Item.19    harder
#> Item.20    harder
#> Item.21    harder
#> Item.22    harder
#> Item.23    harder
#> Item.24    harder
#> Item.25    harder
#> Item.26    harder
#> Item.27    harder
#> Item.28    harder
#> Item.29    harder
#> Item.30    harder
#> Item.31    harder
#> Item.32    harder

# notice that the 'fixed = ~ ... + items' argument is omitted
LLTM <- mixedmirt(data, model = model, fixed = ~ 0 + itemorder, itemdesign = itemdesign,
   SE = TRUE) # SE argument ensures that the information matrix is computed accurately
#> , Max-Change = 0.2000, Max-Change = 0.1211, Max-Change = 0.0434, Max-Change = 0.0359, Max-Change = 0.0327, Max-Change = 0.0388, Max-Change = 0.0141, Max-Change = 0.0267, Max-Change = 0.0141, Max-Change = 0.0104, Max-Change = 0.0137, Max-Change = 0.0148, Max-Change = 0.0114, Max-Change = 0.0116, Max-Change = 0.0112, Max-Change = 0.0118, Max-Change = 0.0093, Max-Change = 0.0096, Max-Change = 0.0059, Max-Change = 0.0056, Max-Change = 0.0114, Max-Change = 0.0124, Max-Change = 0.0062, Max-Change = 0.0059, Max-Change = 0.0072, Max-Change = 0.0089, Max-Change = 0.0046, Max-Change = 0.0061, Max-Change = 0.0051, Max-Change = 0.0022, Max-Change = 0.0050, Max-Change = 0.0068, Max-Change = 0.0016, Max-Change = 0.0028, Max-Change = 0.0049, Max-Change = 0.0067, Max-Change = 0.0019, Max-Change = 0.0038, Max-Change = 0.0054, Max-Change = 0.0082, Max-Change = 0.0038, Max-Change = 0.0019, Max-Change = 0.0055, Max-Change = 0.0044, Max-Change = 0.0065, Max-Change = 0.0020, Max-Change = 0.0034, Max-Change = 0.0029, Max-Change = 0.0062, Max-Change = 0.0021, Max-Change = 0.0029, Max-Change = 0.0023, Max-Change = 0.0030, Max-Change = 0.0008, Max-Change = 0.0130, Max-Change = 0.0023, Max-Change = 0.0062, Max-Change = 0.0028, Max-Change = 0.0057, Max-Change = 0.0035, Max-Change = 0.0029, Max-Change = 0.0017, Max-Change = 0.0020, Max-Change = 0.0012, Max-Change = 0.0021, Max-Change = 0.0028, Max-Change = 0.0012, Max-Change = 0.0020, Max-Change = 0.0019, Max-Change = 0.0036, Max-Change = 0.0029, Max-Change = 0.0029, Max-Change = 0.0051, Max-Change = 0.0044, Max-Change = 0.0053, Max-Change = 0.0021, Max-Change = 0.0016, Max-Change = 0.0037, Max-Change = 0.0021, Max-Change = 0.0044, Max-Change = 0.0073, Max-Change = 0.0023, Max-Change = 0.0070, Max-Change = 0.0025, Max-Change = 0.0043, Max-Change = 0.0035, Max-Change = 0.0026, Max-Change = 0.0011, Max-Change = 0.0024, Max-Change = 0.0019, Max-Change = 0.0024, Max-Change = 0.0031, Max-Change = 0.0037, Max-Change = 0.0065, Max-Change = 0.0016, Max-Change = 0.0041, Max-Change = 0.0015, Max-Change = 0.0028, Max-Change = 0.0038, Max-Change = 0.0031, Max-Change = 0.0016, Max-Change = 0.0069, Max-Change = 0.0031, Max-Change = 0.0026, Max-Change = 0.0034, Max-Change = 0.0028, Max-Change = 0.0035, Max-Change = 0.0050, Max-Change = 0.0047, Max-Change = 0.0036, Max-Change = 0.0028, Max-Change = 0.0040, Max-Change = 0.0049, Max-Change = 0.0024, Max-Change = 0.0062, Max-Change = 0.0044, Max-Change = 0.0023, Max-Change = 0.0040, Max-Change = 0.0037, Max-Change = 0.0031, Max-Change = 0.0024, Max-Change = 0.0037, Max-Change = 0.0040, Max-Change = 0.0030, Max-Change = 0.0023, Max-Change = 0.0020, Max-Change = 0.0022, Max-Change = 0.0064, Max-Change = 0.0008, Max-Change = 0.0028, Max-Change = 0.0063, Max-Change = 0.0073, Max-Change = 0.0020, Max-Change = 0.0055, Max-Change = 0.0041, Max-Change = 0.0032, Max-Change = 0.0033, Max-Change = 0.0030, Max-Change = 0.0027, Max-Change = 0.0036, Max-Change = 0.0049, Max-Change = 0.0020, Max-Change = 0.0024, Max-Change = 0.0041, Max-Change = 0.0026, Max-Change = 0.0031, Max-Change = 0.0018, Max-Change = 0.0002, Max-Change = 0.0031, Max-Change = 0.0031, Max-Change = 0.0054, Max-Change = 0.0037, Max-Change = 0.0008, Max-Change = 0.0040, Max-Change = 0.0019, Max-Change = 0.0045, Max-Change = 0.0029, Max-Change = 0.0032, Max-Change = 0.0029, Max-Change = 0.0013, Max-Change = 0.0032, Max-Change = 0.0034, Max-Change = 0.0036, Max-Change = 0.0046, Max-Change = 0.0044, Max-Change = 0.0075, Max-Change = 0.0045, Max-Change = 0.0043, Max-Change = 0.0046, Max-Change = 0.0012, Max-Change = 0.0027, Max-Change = 0.0060, Max-Change = 0.0018, Max-Change = 0.0031, Max-Change = 0.0019, Max-Change = 0.0085, Max-Change = 0.0035, Max-Change = 0.0013, Max-Change = 0.0054, Max-Change = 0.0023, Max-Change = 0.0016, Max-Change = 0.0031, Max-Change = 0.0021, Max-Change = 0.0027, Max-Change = 0.0059, Max-Change = 0.0024, Max-Change = 0.0027, Max-Change = 0.0041, Max-Change = 0.0032, Max-Change = 0.0014, Max-Change = 0.0021, Max-Change = 0.0075, Max-Change = 0.0044, Max-Change = 0.0061, Max-Change = 0.0026, Max-Change = 0.0014, Max-Change = 0.0076, Max-Change = 0.0022, Max-Change = 0.0014, Max-Change = 0.0052, Max-Change = 0.0035, Max-Change = 0.0014, Max-Change = 0.0029, Max-Change = 0.0028, Max-Change = 0.0006, Max-Change = 0.0050, Max-Change = 0.0027, Max-Change = 0.0054, Max-Change = 0.0038, Max-Change = 0.0051, Max-Change = 0.0040, Max-Change = 0.0028, Max-Change = 0.0055, Max-Change = 0.0050, Max-Change = 0.0020, Max-Change = 0.0037, Max-Change = 0.0067, Max-Change = 0.0031, Max-Change = 0.0011, Max-Change = 0.0024, Max-Change = 0.0075, Max-Change = 0.0025, Max-Change = 0.0044, Max-Change = 0.0043, Max-Change = 0.0024, Max-Change = 0.0034, Max-Change = 0.0008, Max-Change = 0.0025, Max-Change = 0.0021, Max-Change = 0.0031, Max-Change = 0.0038, Max-Change = 0.0012, Max-Change = 0.0064, Max-Change = 0.0045, Max-Change = 0.0014, Max-Change = 0.0030, Max-Change = 0.0028, Max-Change = 0.0024, Max-Change = 0.0055, Max-Change = 0.0039, Max-Change = 0.0063, Max-Change = 0.0022, Max-Change = 0.0013, Max-Change = 0.0015, Max-Change = 0.0027, Max-Change = 0.0006, Max-Change = 0.0032, Max-Change = 0.0020, Max-Change = 0.0071, Max-Change = 0.0010, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0050, gam = 0.1057, Max-Change = 0.0015, gam = 0.0780, Max-Change = 0.0014, gam = 0.0629, Max-Change = 0.0005, gam = 0.0532, Max-Change = 0.0005, gam = 0.0464, Max-Change = 0.0008

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
summary(LLTM)
#> 
#> Call:
#> mixedmirt(data = data, model = model, fixed = ~0 + itemorder, 
#>     itemdesign = itemdesign, SE = TRUE)
#> 
#> --------------
#> FIXED EFFECTS:
#>                 Estimate Std.Error z.value
#> itemordereasier    0.165     0.033   5.029
#> itemorderharder    0.456     0.033  13.781
#> 
#> --------------
#> RANDOM EFFECT COVARIANCE(S):
#> Correlations on upper diagonal
#> 
#> $Theta
#>       Theta
#> Theta 0.359
#> 
coef(LLTM)
#> $Item.1
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.2
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.3
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.4
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.5
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.6
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.7
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.8
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.9
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.10
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.11
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.12
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.13
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.14
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.15
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.16
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.17
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.18
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.19
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.20
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.21
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.22
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.23
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.24
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.25
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.26
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.27
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.28
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.29
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.30
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.31
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $Item.32
#>         itemordereasier itemorderharder a1  d  g  u
#> par               0.165           0.456  1  0  0  1
#> CI_2.5            0.101           0.392 NA NA NA NA
#> CI_97.5           0.229           0.521 NA NA NA NA
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0  0.359
#> CI_2.5      NA  0.299
#> CI_97.5     NA  0.418
#> 
wald(LLTM)
#> itemordereasier.1.7.13.19.25.31.37.43.49.55.61.67.73.79.85.91.97.103.109.115.121.127.133.139.145.151.157.163.169.175.181.187 
#>                                                                                                                        0.165 
#> itemorderharder.2.8.14.20.26.32.38.44.50.56.62.68.74.80.86.92.98.104.110.116.122.128.134.140.146.152.158.164.170.176.182.188 
#>                                                                                                                        0.456 
#>                                                                                                                   COV_11.194 
#>                                                                                                                        0.359 
L <- matrix(c(-1, 1, 0), 1)
wald(LLTM, L) #first half different from second
#>        W df p
#> 1 92.107  1 0

# }

if (FALSE) { # \dontrun{
# compare to items with estimated slopes (2PL)
twoPL <- mixedmirt(data, model = model, fixed = ~ 0 + itemorder, itemtype = '2PL',
                   itemdesign = itemdesign)
# twoPL not mixing too well (AR should be between .2 and .5), decrease MHcand
twoPL <- mixedmirt(data, model = model, fixed = ~ 0 + itemorder, itemtype = '2PL',
                  itemdesign = itemdesign, technical = list(MHcand = 0.8))
anova(twoPL, LLTM) #much better fit
summary(twoPL)
coef(twoPL)

wald(twoPL)
L <- matrix(0, 1, 34)
L[1, 1] <- 1
L[1, 2] <- -1
wald(twoPL, L) # n.s., which is the correct conclusion. Rasch approach gave wrong inference

## LLTM with item error term
LLTMwithError <- mixedmirt(data, model = model, fixed = ~ 0 + itemorder, random = ~ 1|items,
    itemdesign = itemdesign)
summary(LLTMwithError)
# large item level variance after itemorder is regressed; not a great predictor of item difficulty
coef(LLTMwithError)
} # }

# \donttest{

###################################################
### Polytomous example

# make an arbitrary group difference
covdat <- data.frame(group = rep(c('m', 'f'), nrow(Science)/2))

# partial credit model
mod <- mixedmirt(Science, covdat, model=1, fixed = ~ 0 + group)
#> , Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.1962, Max-Change = 0.1682, Max-Change = 0.1133, Max-Change = 0.0674, Max-Change = 0.0992, Max-Change = 0.0598, Max-Change = 0.0391, Max-Change = 0.0767, Max-Change = 0.0756, Max-Change = 0.0498, Max-Change = 0.0341, Max-Change = 0.0267, Max-Change = 0.0180, Max-Change = 0.0456, Max-Change = 0.0402, Max-Change = 0.0274, Max-Change = 0.0393, Max-Change = 0.0554, Max-Change = 0.0284, Max-Change = 0.0071, Max-Change = 0.0122, Max-Change = 0.0220, Max-Change = 0.0069, Max-Change = 0.0146, Max-Change = 0.0283, Max-Change = 0.0373, Max-Change = 0.0308, Max-Change = 0.0094, Max-Change = 0.0156, Max-Change = 0.0788, Max-Change = 0.0158, Max-Change = 0.0216, Max-Change = 0.0166, Max-Change = 0.0117, Max-Change = 0.0380, Max-Change = 0.0473, Max-Change = 0.0301, Max-Change = 0.0510, Max-Change = 0.0303, Max-Change = 0.0534, Max-Change = 0.0369, Max-Change = 0.0366, Max-Change = 0.0164, Max-Change = 0.0112, Max-Change = 0.0184, Max-Change = 0.0241, Max-Change = 0.0132, Max-Change = 0.0130, Max-Change = 0.0322, Max-Change = 0.0117, Max-Change = 0.0257, Max-Change = 0.0167, Max-Change = 0.0103, Max-Change = 0.0230, Max-Change = 0.0250, Max-Change = 0.0330, Max-Change = 0.0080, Max-Change = 0.0185, Max-Change = 0.0132, Max-Change = 0.0584, Max-Change = 0.0139, Max-Change = 0.0264, Max-Change = 0.0230, Max-Change = 0.0302, Max-Change = 0.0573, Max-Change = 0.0190, Max-Change = 0.0394, Max-Change = 0.0492, Max-Change = 0.1002, Max-Change = 0.0201, Max-Change = 0.0600, Max-Change = 0.0258, Max-Change = 0.0563, Max-Change = 0.0101, Max-Change = 0.0197, Max-Change = 0.0245, Max-Change = 0.0342, Max-Change = 0.0495, Max-Change = 0.0175, Max-Change = 0.0301, Max-Change = 0.0319, Max-Change = 0.0743, Max-Change = 0.0160, Max-Change = 0.0126, Max-Change = 0.0248, Max-Change = 0.0238, Max-Change = 0.0409, Max-Change = 0.0393, Max-Change = 0.0248, Max-Change = 0.0402, Max-Change = 0.0136, Max-Change = 0.0208, Max-Change = 0.0514, Max-Change = 0.0607, Max-Change = 0.0259, Max-Change = 0.0346, Max-Change = 0.0313, Max-Change = 0.0295, Max-Change = 0.0630, Max-Change = 0.0644, Max-Change = 0.0463, Max-Change = 0.0292, Max-Change = 0.0367, Max-Change = 0.0403, Max-Change = 0.0443, Max-Change = 0.0677, Max-Change = 0.0219, Max-Change = 0.0139, Max-Change = 0.0540, Max-Change = 0.0469, Max-Change = 0.0200, Max-Change = 0.0142, Max-Change = 0.0141, Max-Change = 0.0355, Max-Change = 0.0165, Max-Change = 0.0266, Max-Change = 0.0173, Max-Change = 0.0206, Max-Change = 0.0325, Max-Change = 0.0488, Max-Change = 0.0090, Max-Change = 0.0374, Max-Change = 0.0068, Max-Change = 0.0110, Max-Change = 0.0160, Max-Change = 0.0323, Max-Change = 0.0151, Max-Change = 0.0225, Max-Change = 0.0657, Max-Change = 0.0597, Max-Change = 0.0197, Max-Change = 0.0156, Max-Change = 0.0257, Max-Change = 0.0453, Max-Change = 0.0137, Max-Change = 0.0347, Max-Change = 0.0347, Max-Change = 0.0123, Max-Change = 0.0305, Max-Change = 0.0093, Max-Change = 0.0487, Max-Change = 0.0134, Max-Change = 0.0418, Max-Change = 0.0272, Max-Change = 0.0292, Max-Change = 0.0300, Max-Change = 0.0573, Max-Change = 0.0277, Max-Change = 0.0086, Max-Change = 0.0474, Max-Change = 0.0222, Max-Change = 0.0189, Max-Change = 0.0280, Max-Change = 0.0296, Max-Change = 0.0060, Max-Change = 0.0725, Max-Change = 0.0465, Max-Change = 0.0170, Max-Change = 0.0170, Max-Change = 0.0480, Max-Change = 0.0664, Max-Change = 0.0191, Max-Change = 0.0223, Max-Change = 0.0139, Max-Change = 0.0465, Max-Change = 0.0288, Max-Change = 0.0670, Max-Change = 0.0177, Max-Change = 0.0684, Max-Change = 0.0415, Max-Change = 0.0246, Max-Change = 0.0121, Max-Change = 0.0224, Max-Change = 0.0199, Max-Change = 0.0073, Max-Change = 0.0258, Max-Change = 0.0154, Max-Change = 0.0388, Max-Change = 0.0320, Max-Change = 0.0259, Max-Change = 0.0501, Max-Change = 0.1062, Max-Change = 0.0204, Max-Change = 0.0840, Max-Change = 0.0111, Max-Change = 0.0397, Max-Change = 0.0191, Max-Change = 0.0168, Max-Change = 0.0256, Max-Change = 0.0382, Max-Change = 0.0726, Max-Change = 0.0670, Max-Change = 0.0159, Max-Change = 0.0099, Max-Change = 0.0558, Max-Change = 0.0305, Max-Change = 0.0040, Max-Change = 0.0227, Max-Change = 0.0270, Max-Change = 0.0105, Max-Change = 0.0755, Max-Change = 0.0284, Max-Change = 0.0125, Max-Change = 0.0220, Max-Change = 0.0491, Max-Change = 0.0176, Max-Change = 0.0107, Max-Change = 0.0212, Max-Change = 0.0090, Max-Change = 0.0251, Max-Change = 0.0252, Max-Change = 0.0374, Max-Change = 0.0572, Max-Change = 0.0189, Max-Change = 0.0261, Max-Change = 0.0190, Max-Change = 0.0336, Max-Change = 0.0352, Max-Change = 0.0230, Max-Change = 0.0160, Max-Change = 0.0347, Max-Change = 0.0476, Max-Change = 0.0099, Max-Change = 0.0521, Max-Change = 0.0576, Max-Change = 0.0144, Max-Change = 0.0152, Max-Change = 0.0292, Max-Change = 0.0164, Max-Change = 0.0307, Max-Change = 0.0539, Max-Change = 0.0581, Max-Change = 0.0183, Max-Change = 0.0614, Max-Change = 0.0283, Max-Change = 0.0063, Max-Change = 0.0422, Max-Change = 0.0528, Max-Change = 0.0289, Max-Change = 0.0444, Max-Change = 0.0230, Max-Change = 0.0127, Max-Change = 0.0158, Max-Change = 0.0254, Max-Change = 0.0421, Max-Change = 0.0088, Max-Change = 0.0437, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0321, gam = 0.1057, Max-Change = 0.0075, gam = 0.0780, Max-Change = 0.0111, gam = 0.0629, Max-Change = 0.0052, gam = 0.0532, Max-Change = 0.0125, gam = 0.0464, Max-Change = 0.0073, gam = 0.0413, Max-Change = 0.0042, gam = 0.0374, Max-Change = 0.0100, gam = 0.0342, Max-Change = 0.0023, gam = 0.0316, Max-Change = 0.0089, gam = 0.0294, Max-Change = 0.0029, gam = 0.0276, Max-Change = 0.0057, gam = 0.0260, Max-Change = 0.0063, gam = 0.0246, Max-Change = 0.0033, gam = 0.0233, Max-Change = 0.0053, gam = 0.0222, Max-Change = 0.0039, gam = 0.0212, Max-Change = 0.0055, gam = 0.0203, Max-Change = 0.0013, gam = 0.0195, Max-Change = 0.0041, gam = 0.0188, Max-Change = 0.0022, gam = 0.0181, Max-Change = 0.0027, gam = 0.0175, Max-Change = 0.0050, gam = 0.0169, Max-Change = 0.0055, gam = 0.0164, Max-Change = 0.0043, gam = 0.0159, Max-Change = 0.0011, gam = 0.0154, Max-Change = 0.0016, gam = 0.0150, Max-Change = 0.0014, gam = 0.0146, Max-Change = 0.0014, gam = 0.0142, Max-Change = 0.0016, gam = 0.0139, Max-Change = 0.0026, gam = 0.0135, Max-Change = 0.0041, gam = 0.0132, Max-Change = 0.0024, gam = 0.0129, Max-Change = 0.0024, gam = 0.0126, Max-Change = 0.0012, gam = 0.0124, Max-Change = 0.0010, gam = 0.0121, Max-Change = 0.0047, gam = 0.0119, Max-Change = 0.0034, gam = 0.0116, Max-Change = 0.0035, gam = 0.0114, Max-Change = 0.0021, gam = 0.0112, Max-Change = 0.0016, gam = 0.0110, Max-Change = 0.0016, gam = 0.0108, Max-Change = 0.0022, gam = 0.0106, Max-Change = 0.0027, gam = 0.0104, Max-Change = 0.0019, gam = 0.0102, Max-Change = 0.0012, gam = 0.0101, Max-Change = 0.0024, gam = 0.0099, Max-Change = 0.0007, gam = 0.0098, Max-Change = 0.0020, gam = 0.0096, Max-Change = 0.0020, gam = 0.0095, Max-Change = 0.0023, gam = 0.0093, Max-Change = 0.0021, gam = 0.0092, Max-Change = 0.0010, gam = 0.0091, Max-Change = 0.0006, gam = 0.0089, Max-Change = 0.0012, gam = 0.0088, Max-Change = 0.0012, gam = 0.0087, Max-Change = 0.0010, gam = 0.0086, Max-Change = 0.0014, gam = 0.0085, Max-Change = 0.0008, gam = 0.0084, Max-Change = 0.0007, gam = 0.0082, Max-Change = 0.0017, gam = 0.0081, Max-Change = 0.0018, gam = 0.0080, Max-Change = 0.0010, gam = 0.0080, Max-Change = 0.0007, gam = 0.0079, Max-Change = 0.0024, gam = 0.0078, Max-Change = 0.0003, gam = 0.0077, Max-Change = 0.0009, gam = 0.0076, Max-Change = 0.0014, gam = 0.0075, Max-Change = 0.0013, gam = 0.0074, Max-Change = 0.0022, gam = 0.0073, Max-Change = 0.0009, gam = 0.0073, Max-Change = 0.0011, gam = 0.0072, Max-Change = 0.0027, gam = 0.0071, Max-Change = 0.0010, gam = 0.0070, Max-Change = 0.0007, gam = 0.0070, Max-Change = 0.0008, gam = 0.0069, Max-Change = 0.0006

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
coef(mod)
#> $Comfort
#>         groupm a1 ak0 ak1 ak2 ak3 d0    d1    d2    d3
#> par     -0.084  1   0   1   2   3  0 3.098 5.718 4.364
#> CI_2.5  -0.338 NA  NA  NA  NA  NA NA 2.069 4.648 3.231
#> CI_97.5  0.169 NA  NA  NA  NA  NA NA 4.126 6.788 5.498
#> 
#> $Work
#>         groupm a1 ak0 ak1 ak2 ak3 d0    d1    d2    d3
#> par     -0.084  1   0   1   2   3  0 1.919 2.859 1.038
#> CI_2.5  -0.338 NA  NA  NA  NA  NA NA 1.443 2.292 0.336
#> CI_97.5  0.169 NA  NA  NA  NA  NA NA 2.394 3.426 1.740
#> 
#> $Future
#>         groupm a1 ak0 ak1 ak2 ak3 d0    d1    d2    d3
#> par     -0.084  1   0   1   2   3  0 2.665 4.114 3.013
#> CI_2.5  -0.338 NA  NA  NA  NA  NA NA 2.012 3.381 2.192
#> CI_97.5  0.169 NA  NA  NA  NA  NA NA 3.318 4.846 3.835
#> 
#> $Benefit
#>         groupm a1 ak0 ak1 ak2 ak3 d0    d1    d2    d3
#> par     -0.084  1   0   1   2   3  0 2.469 3.398 2.076
#> CI_2.5  -0.338 NA  NA  NA  NA  NA NA 1.920 2.758 1.330
#> CI_97.5  0.169 NA  NA  NA  NA  NA NA 3.019 4.037 2.821
#> 
#> $GroupPars
#>         MEAN_1 COV_11
#> par          0  0.985
#> CI_2.5      NA  0.666
#> CI_97.5     NA  1.305
#> 

# }

if (FALSE) { # \dontrun{
# gpcm to estimate slopes
mod2 <- mixedmirt(Science, covdat, model=1, fixed = ~ 0 + group,
                 itemtype = 'gpcm')
summary(mod2)
anova(mod, mod2)

# graded model
mod3 <- mixedmirt(Science, covdat, model=1, fixed = ~ 0 + group,
                 itemtype = 'graded')
coef(mod3)
} # }

# \donttest{


###################################################
# latent regression with Rasch and 2PL models

set.seed(1)
n <- 300
a <- matrix(1, 10)
d <- matrix(rnorm(10))
Theta <- matrix(c(rnorm(n, 0), rnorm(n, 1), rnorm(n, 2)))
covdata <- data.frame(group=rep(c('g1','g2','g3'), each=n))
dat <- simdata(a, d, N=n*3, Theta=Theta, itemtype = '2PL')
itemstats(dat)
#> $overall
#>    N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  900      6.932    2.347      0.71 0.709     1.266  0.197 0.035
#> 
#> $itemstats
#>           N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  900 2 0.570 0.495     0.443 0.198       0.673
#> Item_2  900 2 0.689 0.463     0.351 0.133       0.690
#> Item_3  900 2 0.526 0.500     0.352 0.134       0.691
#> Item_4  900 2 0.892 0.310     0.305 0.103       0.698
#> Item_5  900 2 0.748 0.435     0.367 0.140       0.687
#> Item_6  900 2 0.543 0.498     0.398 0.168       0.682
#> Item_7  900 2 0.759 0.428     0.379 0.152       0.685
#> Item_8  900 2 0.803 0.398     0.375 0.146       0.686
#> Item_9  900 2 0.777 0.417     0.337 0.125       0.692
#> Item_10 900 2 0.626 0.484     0.378 0.151       0.685
#> 

# had we known the latent abilities, we could have computed the regression coefs
summary(lm(Theta ~ covdata$group))
#> 
#> Call:
#> lm(formula = Theta ~ covdata$group)
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -2.9871 -0.6851 -0.0427  0.7170  3.8313 
#> 
#> Coefficients:
#>                 Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)      0.04434    0.05970   0.743    0.458    
#> covdata$groupg2  0.93468    0.08443  11.071   <2e-16 ***
#> covdata$groupg3  1.88134    0.08443  22.284   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual standard error: 1.034 on 897 degrees of freedom
#> Multiple R-squared:  0.3563, Adjusted R-squared:  0.3549 
#> F-statistic: 248.3 on 2 and 897 DF,  p-value: < 2.2e-16
#> 

# but all we have is observed test data. Latent regression helps to recover these coefs
# Rasch model approach (and mirt equivalent)
rmod0 <- mirt(dat, 1, 'Rasch') # unconditional

# these two models are equivalent
rmod1a <- mirt(dat, 1, 'Rasch', covdata = covdata, formula = ~ group)
rmod1b <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items + group)
#> , Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.1660, Max-Change = 0.1608, Max-Change = 0.1153, Max-Change = 0.1284, Max-Change = 0.1084, Max-Change = 0.0957, Max-Change = 0.0911, Max-Change = 0.0686, Max-Change = 0.0641, Max-Change = 0.0574, Max-Change = 0.0470, Max-Change = 0.0606, Max-Change = 0.0515, Max-Change = 0.0547, Max-Change = 0.0557, Max-Change = 0.0498, Max-Change = 0.0395, Max-Change = 0.0418, Max-Change = 0.0242, Max-Change = 0.0275, Max-Change = 0.0258, Max-Change = 0.0452, Max-Change = 0.0276, Max-Change = 0.0125, Max-Change = 0.0253, Max-Change = 0.0108, Max-Change = 0.0333, Max-Change = 0.0210, Max-Change = 0.0134, Max-Change = 0.0152, Max-Change = 0.0231, Max-Change = 0.0217, Max-Change = 0.0079, Max-Change = 0.0055, Max-Change = 0.0177, Max-Change = 0.0161, Max-Change = 0.0112, Max-Change = 0.0215, Max-Change = 0.0093, Max-Change = 0.0148, Max-Change = 0.0046, Max-Change = 0.0062, Max-Change = 0.0209, Max-Change = 0.0151, Max-Change = 0.0218, Max-Change = 0.0196, Max-Change = 0.0184, Max-Change = 0.0086, Max-Change = 0.0131, Max-Change = 0.0063, Max-Change = 0.0094, Max-Change = 0.0153, Max-Change = 0.0218, Max-Change = 0.0101, Max-Change = 0.0083, Max-Change = 0.0093, Max-Change = 0.0063, Max-Change = 0.0164, Max-Change = 0.0056, Max-Change = 0.0080, Max-Change = 0.0213, Max-Change = 0.0182, Max-Change = 0.0181, Max-Change = 0.0143, Max-Change = 0.0046, Max-Change = 0.0158, Max-Change = 0.0097, Max-Change = 0.0053, Max-Change = 0.0100, Max-Change = 0.0160, Max-Change = 0.0180, Max-Change = 0.0125, Max-Change = 0.0130, Max-Change = 0.0052, Max-Change = 0.0130, Max-Change = 0.0063, Max-Change = 0.0151, Max-Change = 0.0077, Max-Change = 0.0175, Max-Change = 0.0040, Max-Change = 0.0118, Max-Change = 0.0074, Max-Change = 0.0119, Max-Change = 0.0034, Max-Change = 0.0066, Max-Change = 0.0120, Max-Change = 0.0091, Max-Change = 0.0088, Max-Change = 0.0247, Max-Change = 0.0402, Max-Change = 0.0111, Max-Change = 0.0130, Max-Change = 0.0303, Max-Change = 0.0130, Max-Change = 0.0019, Max-Change = 0.0164, Max-Change = 0.0046, Max-Change = 0.0144, Max-Change = 0.0129, Max-Change = 0.0112, Max-Change = 0.0158, Max-Change = 0.0095, Max-Change = 0.0094, Max-Change = 0.0093, Max-Change = 0.0221, Max-Change = 0.0065, Max-Change = 0.0094, Max-Change = 0.0084, Max-Change = 0.0103, Max-Change = 0.0149, Max-Change = 0.0050, Max-Change = 0.0116, Max-Change = 0.0152, Max-Change = 0.0187, Max-Change = 0.0131, Max-Change = 0.0103, Max-Change = 0.0097, Max-Change = 0.0067, Max-Change = 0.0101, Max-Change = 0.0154, Max-Change = 0.0066, Max-Change = 0.0054, Max-Change = 0.0095, Max-Change = 0.0134, Max-Change = 0.0274, Max-Change = 0.0198, Max-Change = 0.0215, Max-Change = 0.0062, Max-Change = 0.0192, Max-Change = 0.0136, Max-Change = 0.0070, Max-Change = 0.0231, Max-Change = 0.0084, Max-Change = 0.0036, Max-Change = 0.0111, Max-Change = 0.0212, Max-Change = 0.0077, Max-Change = 0.0103, Max-Change = 0.0066, Max-Change = 0.0145, Max-Change = 0.0148, Max-Change = 0.0220, Max-Change = 0.0106, Max-Change = 0.0029, Max-Change = 0.0118, Max-Change = 0.0063, Max-Change = 0.0111, Max-Change = 0.0124, Max-Change = 0.0123, Max-Change = 0.0334, Max-Change = 0.0058, Max-Change = 0.0069, Max-Change = 0.0107, Max-Change = 0.0096, Max-Change = 0.0085, Max-Change = 0.0131, Max-Change = 0.0087, Max-Change = 0.0044, Max-Change = 0.0128, Max-Change = 0.0061, Max-Change = 0.0071, Max-Change = 0.0255, Max-Change = 0.0085, Max-Change = 0.0039, Max-Change = 0.0073, Max-Change = 0.0116, Max-Change = 0.0178, Max-Change = 0.0079, Max-Change = 0.0110, Max-Change = 0.0258, Max-Change = 0.0104, Max-Change = 0.0107, Max-Change = 0.0188, Max-Change = 0.0064, Max-Change = 0.0130, Max-Change = 0.0245, Max-Change = 0.0130, Max-Change = 0.0056, Max-Change = 0.0093, Max-Change = 0.0055, Max-Change = 0.0215, Max-Change = 0.0085, Max-Change = 0.0101, Max-Change = 0.0114, Max-Change = 0.0121, Max-Change = 0.0113, Max-Change = 0.0278, Max-Change = 0.0092, Max-Change = 0.0157, Max-Change = 0.0057, Max-Change = 0.0107, Max-Change = 0.0197, Max-Change = 0.0160, Max-Change = 0.0130, Max-Change = 0.0111, Max-Change = 0.0104, Max-Change = 0.0099, Max-Change = 0.0070, Max-Change = 0.0122, Max-Change = 0.0056, Max-Change = 0.0191, Max-Change = 0.0057, Max-Change = 0.0093, Max-Change = 0.0135, Max-Change = 0.0127, Max-Change = 0.0101, Max-Change = 0.0207, Max-Change = 0.0223, Max-Change = 0.0166, Max-Change = 0.0193, Max-Change = 0.0147, Max-Change = 0.0132, Max-Change = 0.0091, Max-Change = 0.0186, Max-Change = 0.0149, Max-Change = 0.0111, Max-Change = 0.0074, Max-Change = 0.0106, Max-Change = 0.0046, Max-Change = 0.0145, Max-Change = 0.0145, Max-Change = 0.0062, Max-Change = 0.0128, Max-Change = 0.0127, Max-Change = 0.0167, Max-Change = 0.0117, Max-Change = 0.0079, Max-Change = 0.0170, Max-Change = 0.0163, Max-Change = 0.0093, Max-Change = 0.0094, Max-Change = 0.0147, Max-Change = 0.0057, Max-Change = 0.0175, Max-Change = 0.0084, Max-Change = 0.0149, Max-Change = 0.0051, Max-Change = 0.0126, Max-Change = 0.0149, Max-Change = 0.0224, Max-Change = 0.0094, Max-Change = 0.0108, Max-Change = 0.0175, Max-Change = 0.0080, Max-Change = 0.0122, Max-Change = 0.0100, Max-Change = 0.0113, Max-Change = 0.0164, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0118, gam = 0.1057, Max-Change = 0.0087, gam = 0.0780, Max-Change = 0.0021, gam = 0.0629, Max-Change = 0.0056, gam = 0.0532, Max-Change = 0.0039, gam = 0.0464, Max-Change = 0.0022, gam = 0.0413, Max-Change = 0.0034, gam = 0.0374, Max-Change = 0.0035, gam = 0.0342, Max-Change = 0.0008, gam = 0.0316, Max-Change = 0.0007, gam = 0.0294, Max-Change = 0.0039, gam = 0.0276, Max-Change = 0.0024, gam = 0.0260, Max-Change = 0.0019, gam = 0.0246, Max-Change = 0.0009, gam = 0.0233, Max-Change = 0.0017, gam = 0.0222, Max-Change = 0.0011, gam = 0.0212, Max-Change = 0.0014, gam = 0.0203, Max-Change = 0.0008, gam = 0.0195, Max-Change = 0.0002, gam = 0.0188, Max-Change = 0.0021, gam = 0.0181, Max-Change = 0.0009, gam = 0.0175, Max-Change = 0.0015, gam = 0.0169, Max-Change = 0.0011, gam = 0.0164, Max-Change = 0.0010, gam = 0.0159, Max-Change = 0.0004, gam = 0.0154, Max-Change = 0.0009, gam = 0.0150, Max-Change = 0.0003

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
anova(rmod0, rmod1b)
#>             AIC    SABIC       HQ      BIC    logLik      X2 df p
#> rmod0  9698.484 9716.376 9718.664 9751.311 -4838.242             
#> rmod1b 9474.419 9495.565 9498.268 9536.850 -4724.210 228.065  2 0
coef(rmod1a, simplify=TRUE)
#> $items
#>         a1      d g u
#> Item_1   1 -0.466 0 1
#> Item_2   1  0.193 0 1
#> Item_3   1 -0.699 0 1
#> Item_4   1  1.795 0 1
#> Item_5   1  0.561 0 1
#> Item_6   1 -0.607 0 1
#> Item_7   1  0.636 0 1
#> Item_8   1  0.957 0 1
#> Item_9   1  0.759 0 1
#> Item_10  1 -0.167 0 1
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>       F1
#> F1 1.005
#> 
#> $lr.betas
#>                F1
#> (Intercept) 0.000
#> groupg2     0.797
#> groupg3     1.707
#> 
summary(rmod1b)
#> 
#> Call:
#> mixedmirt(data = dat, covdata = covdata, model = 1, fixed = ~0 + 
#>     items + group)
#> 
#> --------------
#> FIXED EFFECTS:
#>         Estimate Std.Error z.value
#> groupg2    0.821     0.104   7.865
#> groupg3    1.683     0.111  15.208
#> 
#> --------------
#> RANDOM EFFECT COVARIANCE(S):
#> Correlations on upper diagonal
#> 
#> $Theta
#>    F1
#> F1  1
#> 

# 2PL, requires different input to allow Theta variance to remain fixed
mod0 <- mirt(dat, 1) # unconditional
mod1a <- mirt(dat, 1, covdata = covdata, formula = ~ group, itemtype = '2PL')
mod1b <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items, lr.fixed = ~group, itemtype = '2PL')
#> , Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.1937, Max-Change = 0.1590, Max-Change = 0.1455, Max-Change = 0.1217, Max-Change = 0.1043, Max-Change = 0.0948, Max-Change = 0.0799, Max-Change = 0.0691, Max-Change = 0.0633, Max-Change = 0.0481, Max-Change = 0.0417, Max-Change = 0.0393, Max-Change = 0.0264, Max-Change = 0.0549, Max-Change = 0.0198, Max-Change = 0.0260, Max-Change = 0.0205, Max-Change = 0.0201, Max-Change = 0.0274, Max-Change = 0.0250, Max-Change = 0.0381, Max-Change = 0.0146, Max-Change = 0.0227, Max-Change = 0.0456, Max-Change = 0.0278, Max-Change = 0.0151, Max-Change = 0.0267, Max-Change = 0.0274, Max-Change = 0.0234, Max-Change = 0.0229, Max-Change = 0.0192, Max-Change = 0.0254, Max-Change = 0.0336, Max-Change = 0.0151, Max-Change = 0.0182, Max-Change = 0.0177, Max-Change = 0.0190, Max-Change = 0.0151, Max-Change = 0.0118, Max-Change = 0.0229, Max-Change = 0.0186, Max-Change = 0.0140, Max-Change = 0.0197, Max-Change = 0.0176, Max-Change = 0.0128, Max-Change = 0.0154, Max-Change = 0.0254, Max-Change = 0.0187, Max-Change = 0.0143, Max-Change = 0.0170, Max-Change = 0.0234, Max-Change = 0.0362, Max-Change = 0.0341, Max-Change = 0.0320, Max-Change = 0.0249, Max-Change = 0.0158, Max-Change = 0.0274, Max-Change = 0.0170, Max-Change = 0.0274, Max-Change = 0.0203, Max-Change = 0.0240, Max-Change = 0.0293, Max-Change = 0.0185, Max-Change = 0.0166, Max-Change = 0.0328, Max-Change = 0.0220, Max-Change = 0.0272, Max-Change = 0.0278, Max-Change = 0.0197, Max-Change = 0.0209, Max-Change = 0.0114, Max-Change = 0.0254, Max-Change = 0.0274, Max-Change = 0.0209, Max-Change = 0.0179, Max-Change = 0.0176, Max-Change = 0.0122, Max-Change = 0.0209, Max-Change = 0.0207, Max-Change = 0.0190, Max-Change = 0.0240, Max-Change = 0.0207, Max-Change = 0.0182, Max-Change = 0.0190, Max-Change = 0.0265, Max-Change = 0.0289, Max-Change = 0.0183, Max-Change = 0.0164, Max-Change = 0.0246, Max-Change = 0.0345, Max-Change = 0.0196, Max-Change = 0.0266, Max-Change = 0.0163, Max-Change = 0.0237, Max-Change = 0.0174, Max-Change = 0.0131, Max-Change = 0.0152, Max-Change = 0.0165, Max-Change = 0.0232, Max-Change = 0.0191, Max-Change = 0.0154, Max-Change = 0.0209, Max-Change = 0.0144, Max-Change = 0.0282, Max-Change = 0.0247, Max-Change = 0.0117, Max-Change = 0.0103, Max-Change = 0.0224, Max-Change = 0.0156, Max-Change = 0.0179, Max-Change = 0.0159, Max-Change = 0.0229, Max-Change = 0.0217, Max-Change = 0.0193, Max-Change = 0.0191, Max-Change = 0.0189, Max-Change = 0.0414, Max-Change = 0.0325, Max-Change = 0.0230, Max-Change = 0.0280, Max-Change = 0.0241, Max-Change = 0.0183, Max-Change = 0.0318, Max-Change = 0.0178, Max-Change = 0.0209, Max-Change = 0.0166, Max-Change = 0.0181, Max-Change = 0.0169, Max-Change = 0.0252, Max-Change = 0.0146, Max-Change = 0.0267, Max-Change = 0.0209, Max-Change = 0.0270, Max-Change = 0.0175, Max-Change = 0.0263, Max-Change = 0.0149, Max-Change = 0.0140, Max-Change = 0.0228, Max-Change = 0.0180, Max-Change = 0.0383, Max-Change = 0.0207, Max-Change = 0.0251, Max-Change = 0.0118, Max-Change = 0.0148, Max-Change = 0.0181, Max-Change = 0.0310, Max-Change = 0.0256, Max-Change = 0.0140, Max-Change = 0.0130, Max-Change = 0.0195, Max-Change = 0.0199, Max-Change = 0.0365, Max-Change = 0.0221, Max-Change = 0.0294, Max-Change = 0.0219, Max-Change = 0.0207, Max-Change = 0.0159, Max-Change = 0.0211, Max-Change = 0.0287, Max-Change = 0.0139, Max-Change = 0.0225, Max-Change = 0.0134, Max-Change = 0.0103, Max-Change = 0.0168, Max-Change = 0.0301, Max-Change = 0.0250, Max-Change = 0.0232, Max-Change = 0.0402, Max-Change = 0.0227, Max-Change = 0.0194, Max-Change = 0.0263, Max-Change = 0.0164, Max-Change = 0.0164, Max-Change = 0.0213, Max-Change = 0.0324, Max-Change = 0.0187, Max-Change = 0.0201, Max-Change = 0.0249, Max-Change = 0.0327, Max-Change = 0.0269, Max-Change = 0.0392, Max-Change = 0.0311, Max-Change = 0.0137, Max-Change = 0.0276, Max-Change = 0.0189, Max-Change = 0.0218, Max-Change = 0.0157, Max-Change = 0.0336, Max-Change = 0.0302, Max-Change = 0.0216, Max-Change = 0.0214, Max-Change = 0.0190, Max-Change = 0.0213, Max-Change = 0.0266, Max-Change = 0.0149, Max-Change = 0.0213, Max-Change = 0.0228, Max-Change = 0.0215, Max-Change = 0.0333, Max-Change = 0.0090, Max-Change = 0.0261, Max-Change = 0.0156, Max-Change = 0.0148, Max-Change = 0.0208, Max-Change = 0.0142, Max-Change = 0.0172, Max-Change = 0.0320, Max-Change = 0.0210, Max-Change = 0.0249, Max-Change = 0.0289, Max-Change = 0.0183, Max-Change = 0.0131, Max-Change = 0.0257, Max-Change = 0.0169, Max-Change = 0.0257, Max-Change = 0.0114, Max-Change = 0.0163, Max-Change = 0.0158, Max-Change = 0.0116, Max-Change = 0.0185, Max-Change = 0.0238, Max-Change = 0.0268, Max-Change = 0.0185, Max-Change = 0.0219, Max-Change = 0.0204, Max-Change = 0.0216, Max-Change = 0.0216, Max-Change = 0.0324, Max-Change = 0.0184, Max-Change = 0.0172, Max-Change = 0.0248, Max-Change = 0.0177, Max-Change = 0.0218, Max-Change = 0.0126, Max-Change = 0.0175, Max-Change = 0.0239, Max-Change = 0.0197, Max-Change = 0.0267, Max-Change = 0.0247, Max-Change = 0.0338, Max-Change = 0.0156, Max-Change = 0.0186, Max-Change = 0.0153, Max-Change = 0.0425, Max-Change = 0.0265, Max-Change = 0.0145, Max-Change = 0.0254, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0225, gam = 0.1057, Max-Change = 0.0134, gam = 0.0780, Max-Change = 0.0108, gam = 0.0629, Max-Change = 0.0051, gam = 0.0532, Max-Change = 0.0074, gam = 0.0464, Max-Change = 0.0045, gam = 0.0413, Max-Change = 0.0046, gam = 0.0374, Max-Change = 0.0044, gam = 0.0342, Max-Change = 0.0056, gam = 0.0316, Max-Change = 0.0034, gam = 0.0294, Max-Change = 0.0035, gam = 0.0276, Max-Change = 0.0032, gam = 0.0260, Max-Change = 0.0024, gam = 0.0246, Max-Change = 0.0036, gam = 0.0233, Max-Change = 0.0029, gam = 0.0222, Max-Change = 0.0030, gam = 0.0212, Max-Change = 0.0034, gam = 0.0203, Max-Change = 0.0021, gam = 0.0195, Max-Change = 0.0019, gam = 0.0188, Max-Change = 0.0016, gam = 0.0181, Max-Change = 0.0019, gam = 0.0175, Max-Change = 0.0018, gam = 0.0169, Max-Change = 0.0011, gam = 0.0164, Max-Change = 0.0027, gam = 0.0159, Max-Change = 0.0013, gam = 0.0154, Max-Change = 0.0008, gam = 0.0150, Max-Change = 0.0019, gam = 0.0146, Max-Change = 0.0022, gam = 0.0142, Max-Change = 0.0011, gam = 0.0139, Max-Change = 0.0012, gam = 0.0135, Max-Change = 0.0015, gam = 0.0132, Max-Change = 0.0016, gam = 0.0129, Max-Change = 0.0012, gam = 0.0126, Max-Change = 0.0018, gam = 0.0124, Max-Change = 0.0013, gam = 0.0121, Max-Change = 0.0013, gam = 0.0119, Max-Change = 0.0008, gam = 0.0116, Max-Change = 0.0008, gam = 0.0114, Max-Change = 0.0011, gam = 0.0112, Max-Change = 0.0009, gam = 0.0110, Max-Change = 0.0022, gam = 0.0108, Max-Change = 0.0014, gam = 0.0106, Max-Change = 0.0014, gam = 0.0104, Max-Change = 0.0016, gam = 0.0102, Max-Change = 0.0011, gam = 0.0101, Max-Change = 0.0005, gam = 0.0099, Max-Change = 0.0009, gam = 0.0098, Max-Change = 0.0010

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
anova(mod0, mod1b)
#>            AIC    SABIC       HQ      BIC    logLik      X2 df p
#> mod0  9706.089 9738.620 9742.780 9802.136 -4833.044             
#> mod1b 9479.376 9515.161 9519.736 9585.029 -4717.688 230.712  2 0
coef(mod1a)$lr.betas
#>                    F1
#> (Intercept) 0.0000000
#> groupg2     0.7910618
#> groupg3     1.7064848
summary(mod1b)
#> 
#> Call:
#> mixedmirt(data = dat, covdata = covdata, model = 1, fixed = ~0 + 
#>     items, itemtype = "2PL", lr.fixed = ~group)
#> 
#> 
#> --------------
#> RANDOM EFFECT COVARIANCE(S):
#> Correlations on upper diagonal
#> 
#> $Theta
#>    F1
#> F1  1
#> 
#> --------------
#> LATENT REGRESSION FIXED EFFECTS:
#> 
#>                F1
#> (Intercept) 0.000
#> groupg2     0.767
#> groupg3     1.711
#> 
#>             Std.Error_F1   z_F1
#> (Intercept)           NA     NA
#> groupg2             0.11  6.984
#> groupg3             0.13 13.175

# specifying specific regression effects is accomplished by passing a list of formula
model <- 'F1 = 1-5
         F2 = 6-10'
covdata$contvar <- rnorm(nrow(covdata))
mod2 <- mirt(dat, model, itemtype = 'Rasch', covdata=covdata,
        formula = list(F1 = ~ group + contvar, F2 = ~ group))
coef(mod2)[11:12]
#> $GroupPars
#>     MEAN_1 MEAN_2   COV_11 COV_21   COV_22
#> par      0      0 1.038583      0 1.103743
#> 
#> $lr.betas
#>                      F1        F2
#> (Intercept)  0.00000000 0.0000000
#> groupg2      0.72461937 0.9031584
#> groupg3      1.74900403 1.6959122
#> contvar     -0.05642138 0.0000000
#> 
mod2b <- mixedmirt(dat, covdata, model, fixed = ~ 0 + items,
        lr.fixed = list(F1 = ~ group + contvar, F2 = ~ group))
#> , Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.2000, Max-Change = 0.1876, Max-Change = 0.1651, Max-Change = 0.1437, Max-Change = 0.1196, Max-Change = 0.0971, Max-Change = 0.0846, Max-Change = 0.0680, Max-Change = 0.0554, Max-Change = 0.0478, Max-Change = 0.0502, Max-Change = 0.0400, Max-Change = 0.0332, Max-Change = 0.0285, Max-Change = 0.0203, Max-Change = 0.0204, Max-Change = 0.0249, Max-Change = 0.0425, Max-Change = 0.0223, Max-Change = 0.0107, Max-Change = 0.0129, Max-Change = 0.0212, Max-Change = 0.0388, Max-Change = 0.0217, Max-Change = 0.0225, Max-Change = 0.0229, Max-Change = 0.0170, Max-Change = 0.0172, Max-Change = 0.0110, Max-Change = 0.0134, Max-Change = 0.0183, Max-Change = 0.0234, Max-Change = 0.0245, Max-Change = 0.0075, Max-Change = 0.0201, Max-Change = 0.0181, Max-Change = 0.0208, Max-Change = 0.0148, Max-Change = 0.0155, Max-Change = 0.0139, Max-Change = 0.0185, Max-Change = 0.0115, Max-Change = 0.0121, Max-Change = 0.0183, Max-Change = 0.0139, Max-Change = 0.0142, Max-Change = 0.0140, Max-Change = 0.0135, Max-Change = 0.0169, Max-Change = 0.0151, Max-Change = 0.0090, Max-Change = 0.0106, Max-Change = 0.0118, Max-Change = 0.0163, Max-Change = 0.0231, Max-Change = 0.0174, Max-Change = 0.0244, Max-Change = 0.0113, Max-Change = 0.0182, Max-Change = 0.0203, Max-Change = 0.0189, Max-Change = 0.0150, Max-Change = 0.0150, Max-Change = 0.0175, Max-Change = 0.0220, Max-Change = 0.0094, Max-Change = 0.0127, Max-Change = 0.0190, Max-Change = 0.0164, Max-Change = 0.0156, Max-Change = 0.0125, Max-Change = 0.0135, Max-Change = 0.0140, Max-Change = 0.0099, Max-Change = 0.0236, Max-Change = 0.0190, Max-Change = 0.0206, Max-Change = 0.0101, Max-Change = 0.0180, Max-Change = 0.0145, Max-Change = 0.0100, Max-Change = 0.0072, Max-Change = 0.0172, Max-Change = 0.0125, Max-Change = 0.0096, Max-Change = 0.0156, Max-Change = 0.0320, Max-Change = 0.0154, Max-Change = 0.0108, Max-Change = 0.0139, Max-Change = 0.0137, Max-Change = 0.0157, Max-Change = 0.0210, Max-Change = 0.0196, Max-Change = 0.0121, Max-Change = 0.0132, Max-Change = 0.0065, Max-Change = 0.0074, Max-Change = 0.0175, Max-Change = 0.0098, Max-Change = 0.0115, Max-Change = 0.0112, Max-Change = 0.0162, Max-Change = 0.0131, Max-Change = 0.0082, Max-Change = 0.0087, Max-Change = 0.0190, Max-Change = 0.0180, Max-Change = 0.0162, Max-Change = 0.0111, Max-Change = 0.0107, Max-Change = 0.0144, Max-Change = 0.0218, Max-Change = 0.0099, Max-Change = 0.0176, Max-Change = 0.0110, Max-Change = 0.0103, Max-Change = 0.0091, Max-Change = 0.0188, Max-Change = 0.0206, Max-Change = 0.0115, Max-Change = 0.0165, Max-Change = 0.0157, Max-Change = 0.0182, Max-Change = 0.0136, Max-Change = 0.0083, Max-Change = 0.0230, Max-Change = 0.0089, Max-Change = 0.0159, Max-Change = 0.0170, Max-Change = 0.0150, Max-Change = 0.0233, Max-Change = 0.0104, Max-Change = 0.0055, Max-Change = 0.0183, Max-Change = 0.0131, Max-Change = 0.0254, Max-Change = 0.0118, Max-Change = 0.0071, Max-Change = 0.0164, Max-Change = 0.0087, Max-Change = 0.0118, Max-Change = 0.0128, Max-Change = 0.0124, Max-Change = 0.0178, Max-Change = 0.0140, Max-Change = 0.0120, Max-Change = 0.0180, Max-Change = 0.0100, Max-Change = 0.0136, Max-Change = 0.0154, Max-Change = 0.0119, Max-Change = 0.0139, Max-Change = 0.0076, Max-Change = 0.0139, Max-Change = 0.0123, Max-Change = 0.0124, Max-Change = 0.0137, Max-Change = 0.0136, Max-Change = 0.0112, Max-Change = 0.0221, Max-Change = 0.0204, Max-Change = 0.0093, Max-Change = 0.0129, Max-Change = 0.0093, Max-Change = 0.0161, Max-Change = 0.0220, Max-Change = 0.0141, Max-Change = 0.0151, Max-Change = 0.0189, Max-Change = 0.0195, Max-Change = 0.0113, Max-Change = 0.0171, Max-Change = 0.0100, Max-Change = 0.0191, Max-Change = 0.0106, Max-Change = 0.0108, Max-Change = 0.0081, Max-Change = 0.0172, Max-Change = 0.0208, Max-Change = 0.0122, Max-Change = 0.0219, Max-Change = 0.0156, Max-Change = 0.0267, Max-Change = 0.0208, Max-Change = 0.0128, Max-Change = 0.0154, Max-Change = 0.0151, Max-Change = 0.0129, Max-Change = 0.0277, Max-Change = 0.0152, Max-Change = 0.0145, Max-Change = 0.0189, Max-Change = 0.0090, Max-Change = 0.0117, Max-Change = 0.0212, Max-Change = 0.0195, Max-Change = 0.0143, Max-Change = 0.0077, Max-Change = 0.0140, Max-Change = 0.0125, Max-Change = 0.0123, Max-Change = 0.0163, Max-Change = 0.0104, Max-Change = 0.0067, Max-Change = 0.0065, Max-Change = 0.0195, Max-Change = 0.0111, Max-Change = 0.0107, Max-Change = 0.0175, Max-Change = 0.0118, Max-Change = 0.0243, Max-Change = 0.0235, Max-Change = 0.0181, Max-Change = 0.0104, Max-Change = 0.0127, Max-Change = 0.0263, Max-Change = 0.0253, Max-Change = 0.0193, Max-Change = 0.0167, Max-Change = 0.0228, Max-Change = 0.0167, Max-Change = 0.0153, Max-Change = 0.0176, Max-Change = 0.0150, Max-Change = 0.0131, Max-Change = 0.0203, Max-Change = 0.0261, Max-Change = 0.0149, Max-Change = 0.0097, Max-Change = 0.0107, Max-Change = 0.0141, Max-Change = 0.0123, Max-Change = 0.0157, Max-Change = 0.0099, Max-Change = 0.0186, Max-Change = 0.0108, Max-Change = 0.0118, Max-Change = 0.0120, Max-Change = 0.0101, Max-Change = 0.0092, Max-Change = 0.0143, Max-Change = 0.0101, Max-Change = 0.0188, Max-Change = 0.0205, Max-Change = 0.0159, Max-Change = 0.0119, gam = 0.0000, Max-Change = 0.0000, gam = 0.1778, Max-Change = 0.0254, gam = 0.1057, Max-Change = 0.0080, gam = 0.0780, Max-Change = 0.0047, gam = 0.0629, Max-Change = 0.0033, gam = 0.0532, Max-Change = 0.0035, gam = 0.0464, Max-Change = 0.0029, gam = 0.0413, Max-Change = 0.0041, gam = 0.0374, Max-Change = 0.0027, gam = 0.0342, Max-Change = 0.0048, gam = 0.0316, Max-Change = 0.0014, gam = 0.0294, Max-Change = 0.0018, gam = 0.0276, Max-Change = 0.0015, gam = 0.0260, Max-Change = 0.0008, gam = 0.0246, Max-Change = 0.0023, gam = 0.0233, Max-Change = 0.0012, gam = 0.0222, Max-Change = 0.0033, gam = 0.0212, Max-Change = 0.0023, gam = 0.0203, Max-Change = 0.0010, gam = 0.0195, Max-Change = 0.0011, gam = 0.0188, Max-Change = 0.0012, gam = 0.0181, Max-Change = 0.0016, gam = 0.0175, Max-Change = 0.0010, gam = 0.0169, Max-Change = 0.0011, gam = 0.0164, Max-Change = 0.0018, gam = 0.0159, Max-Change = 0.0013, gam = 0.0154, Max-Change = 0.0014, gam = 0.0150, Max-Change = 0.0007, gam = 0.0146, Max-Change = 0.0008, gam = 0.0142, Max-Change = 0.0015, gam = 0.0139, Max-Change = 0.0008, gam = 0.0135, Max-Change = 0.0005, gam = 0.0132, Max-Change = 0.0010, gam = 0.0129, Max-Change = 0.0011, gam = 0.0126, Max-Change = 0.0012, gam = 0.0124, Max-Change = 0.0008, gam = 0.0121, Max-Change = 0.0012, gam = 0.0119, Max-Change = 0.0011, gam = 0.0116, Max-Change = 0.0010, gam = 0.0114, Max-Change = 0.0013, gam = 0.0112, Max-Change = 0.0010, gam = 0.0110, Max-Change = 0.0008, gam = 0.0108, Max-Change = 0.0007, gam = 0.0106, Max-Change = 0.0009

#> 
#> Calculating information matrix...
#> 
#> Calculating log-likelihood...
summary(mod2b)
#> 
#> Call:
#> mixedmirt(data = dat, covdata = covdata, model = model, fixed = ~0 + 
#>     items, lr.fixed = list(F1 = ~group + contvar, F2 = ~group))
#> 
#> 
#> --------------
#> RANDOM EFFECT COVARIANCE(S):
#> Correlations on upper diagonal
#> 
#> $Theta
#>      F1   F2
#> F1 1.05 0.00
#> F2 0.00 1.07
#> 
#> --------------
#> LATENT REGRESSION FIXED EFFECTS:
#> 
#>                 F1    F2
#> (Intercept)  0.000 0.000
#> groupg2      0.688 0.783
#> groupg3      1.729 1.616
#> contvar     -0.070 0.000
#> 
#>             Std.Error_F1 Std.Error_F2   z_F1   z_F2
#> (Intercept)           NA           NA     NA     NA
#> groupg2            0.120        0.128  5.735  6.108
#> groupg3            0.128        0.137 13.480 11.837
#> contvar            0.050           NA -1.403     NA

# }

if (FALSE) { # \dontrun{
####################################################
## Simulated Multilevel Rasch Model

set.seed(1)
N <- 2000
a <- matrix(rep(1,10),10,1)
d <- matrix(rnorm(10))
cluster = 100
random_intercept = rnorm(cluster,0,1)
Theta = numeric()
for (i in 1:cluster)
    Theta <- c(Theta, rnorm(N/cluster,0,1) + random_intercept[i])

group = factor(rep(paste0('G',1:cluster), each = N/cluster))
covdata <- data.frame(group)
dat <- simdata(a,d,N, itemtype = rep('2PL',10), Theta=matrix(Theta))
itemstats(dat)

# null model
mod1 <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items, random = ~ 1|group)
summary(mod1)

# include level 2 predictor for 'group' variance
covdata$group_pred <- rep(random_intercept, each = N/cluster)
mod2 <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items + group_pred, random = ~ 1|group)

# including group means predicts nearly all variability in 'group'
summary(mod2)
anova(mod1, mod2)

# can also be fit for Rasch/non-Rasch models with the lr.random input
mod1b <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items, lr.random = ~ 1|group)
summary(mod1b)

mod2b <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items + group_pred, lr.random = ~ 1|group)
summary(mod2b)
anova(mod1b, mod2b)

mod3 <- mixedmirt(dat, covdata, 1, fixed = ~ 0 + items, lr.random = ~ 1|group, itemtype = '2PL')
summary(mod3)
anova(mod1b, mod3)

head(cbind(randef(mod3)$group, random_intercept))

} # }
```
