# Summary of model object

Transforms coefficients into a standardized factor loading's metric. For
`MixedClass` objects, the fixed and random coefficients are printed.
Note that while the output to the console is rounded to three digits,
the returned list of objects is not. For simulations, use
`output <- summary(mod, verbose = FALSE)` to suppress the console
messages.

## Usage

``` r
# S4 method for class 'SingleGroupClass'
summary(
  object,
  SE = TRUE,
  rotate = "oblimin",
  Target = NULL,
  suppress = 0,
  suppress.cor = 0,
  verbose = TRUE,
  ...
)
```

## Arguments

- object:

  an object of class `SingleGroupClass`, `MultipleGroupClass`, or
  `MixedClass`

- SE:

  logical; include the standard errors for the standardized loadings?
  Requires the initial model to have included and estimated of the
  asymptotic covariance matrix (via, for instance,
  `mirt(..., SE = TRUE)`). If `TRUE` SEs are computed using the delta
  method

- rotate:

  a string indicating which rotation to use for exploratory models,
  primarily from the `GPArotation` package (see documentation therein).

  Rotations currently supported are: `'promax'`, `'oblimin'`,
  `'varimax'`, `'quartimin'`, `'targetT'`, `'targetQ'`, `'pstT'`,
  `'pstQ'`, `'oblimax'`, `'entropy'`, `'quartimax'`, `'simplimax'`,
  `'bentlerT'`, `'bentlerQ'`, `'tandemI'`, `'tandemII'`, `'geominT'`,
  `'geominQ'`, `'cfT'`, `'cfQ'`, `'infomaxT'`, `'infomaxQ'`,
  `'mccammon'`, `'bifactorT'`, `'bifactorQ'`.

  For models that are not exploratory this input will automatically be
  set to `'none'`

- Target:

  a dummy variable matrix indicting a target rotation pattern. This is
  required for rotations such as `'targetT'`, `'targetQ'`, `'pstT'`, and
  `'pstQ'`

- suppress:

  a numeric value indicating which (possibly rotated) factor loadings
  should be suppressed. Typical values are around .3 in most statistical
  software. Default is 0 for no suppression

- suppress.cor:

  same as `suppress`, but for the correlation matrix output

- verbose:

  logical; allow information to be printed to the console?

- ...:

  additional arguments to be passed

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`coef-method`](https://philchalmers.github.io/mirt/reference/coef-method.md)

## Examples

``` r

# \donttest{
x <- mirt(Science, 2)
summary(x)
#> 
#> Rotation:  oblimin 
#> 
#> Rotated factor loadings: 
#> 
#>             F1     F2    h2
#> Comfort  0.605  0.027 0.383
#> Work    -0.051  0.806 0.611
#> Future   0.346  0.498 0.541
#> Benefit  0.724 -0.027 0.505
#> 
#> Rotated SS loadings:  1.012 0.9 
#> 
#> Factor correlations: 
#> 
#>       F1 F2
#> F1 1.000   
#> F2 0.501  1
summary(x, rotate = 'varimax')
#> 
#> Rotation:  varimax 
#> 
#> Rotated factor loadings: 
#> 
#>            F1    F2    h2
#> Comfort 0.581 0.212 0.383
#> Work    0.122 0.772 0.611
#> Future  0.435 0.593 0.541
#> Benefit 0.684 0.195 0.505
#> 
#> Rotated SS loadings:  1.009 1.031 
#> 
#> Factor correlations: 
#> 
#>    F1 F2
#> F1  1   
#> F2  0  1

# }
```
