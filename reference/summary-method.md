# Standardized factor loadings

Displays the results in the style of a factor analysis, by converting
the slopes to standardized factor loadings. The communalities (`h2`) and
the correlations between the factors are also included. For exploratory
models a rotation is applied to make the loadings easier to interpret.
For `MixedClass` objects, the fixed and random coefficients are printed
instead.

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

  logical; include the standard errors for the standardized loadings
  (and, for oblique rotations, the factor correlations)? Requires that
  the model was fitted with `SE = TRUE`

- rotate:

  a string indicating which rotation to use for exploratory models,
  primarily from the `GPArotation` package (see documentation therein).
  Oblique rotations, such as `'oblimin'`, allow the factors to
  correlate, while orthogonal rotations, such as `'varimax'`, do not.

  Rotations currently supported are: `'promax'`, `'oblimin'`,
  `'varimax'`, `'quartimin'`, `'targetT'`, `'targetQ'`, `'pstT'`,
  `'pstQ'`, `'oblimax'`, `'entropy'`, `'quartimax'`, `'simplimax'`,
  `'bentlerT'`, `'bentlerQ'`, `'tandemI'`, `'tandemII'`, `'geominT'`,
  `'geominQ'`, `'cfT'`, `'cfQ'`, `'infomaxT'`, `'infomaxQ'`,
  `'mccammon'`, `'bifactorT'`, `'bifactorQ'`.

  For models that are not exploratory this input will automatically be
  set to `'none'`

- Target:

  a matrix indicating a target rotation pattern. This is required for
  rotations such as `'targetT'`, `'targetQ'`, `'pstT'`, and `'pstQ'`

- suppress:

  hide loadings that are smaller than this value (in absolute value),
  which makes the output easier to read. Typical values are around .3.
  Default is 0 for no suppression

- suppress.cor:

  same as `suppress`, but for the correlation matrix output

- verbose:

  logical; allow information to be printed to the console?

- ...:

  additional arguments to be passed

## Details

The values printed to the console are rounded, while those in the
returned list are not. Use `output <- summary(mod, verbose = FALSE)` to
store the results without printing them (e.g., for simulations).

If the model was fitted with `SE = TRUE` then standard errors for the
loadings are included, also after a rotation. Oblique rotations include
standard errors for the factor correlations as well. These use the delta
method, and account for the rotation itself being estimated from the
data (Jennrich, 1973). They are not available when the rotation did not
converge or is not unique.

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Jennrich, R. I. (1973). Standard errors for obliquely rotated factor
loadings. *Psychometrika, 38*, 593-604.
[doi:10.1007/BF02291497](https://doi.org/10.1007/BF02291497)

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

#standard errors for the rotated loadings
x <- mirt(Science, 2, SE = TRUE)
so <- summary(x, rotate = 'oblimin')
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
#>         SE.F1 SE.F2
#> Comfort  0.16  0.17
#> Work     0.14  0.21
#> Future   0.36  0.38
#> Benefit  0.12  0.09
#> 
#> Rotated SS loadings:  1.012 0.9 
#> 
#> Factor correlations: 
#> 
#>       F1 F2
#> F1 1.000   
#> F2 0.501  1
#> 
#> Standard errors of the factor correlations: 
#> 
#>       F1 F2
#> F1         
#> F2 0.229   
so$SE.F
#>         SE.F1 SE.F2
#> Comfort 0.165 0.172
#> Work    0.137 0.206
#> Future  0.361 0.385
#> Benefit 0.123 0.093
so$SE.fcor
#>       F1    F2
#> F1    NA 0.229
#> F2 0.229    NA

# }
```
