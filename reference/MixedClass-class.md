# Class "MixedClass"

Defines the object returned from
[`mixedmirt`](https://philchalmers.github.io/mirt/reference/mixedmirt.md).
Most users will not need to inspect this object directly. Use functions
such as
[`coef-method`](https://philchalmers.github.io/mirt/reference/coef-method.md),
[`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md),
and
[`extract.mirt`](https://philchalmers.github.io/mirt/reference/extract.mirt.md)
to obtain results from a fitted model.

## Slots

- `Call`::

  function call

- `Data`::

  list of data, sometimes in different forms

- `Options`::

  list of estimation options

- `Fit`::

  a list of fit information

- `Model`::

  a list of model-based information

- `ParObjects`::

  a list of the S4 objects used during estimation

- `OptimInfo`::

  a list of information from the optimization process

- `Internals`::

  a list of internal objects used by other functions (inspecting this
  object is generally not required)

- `vcov`::

  the estimated covariance matrix of the parameter estimates

- `time`::

  the computation times, in seconds, for each stage of the estimation

## Methods

- coef:

  `signature(object = "MixedClass")`

- print:

  `signature(x = "MixedClass")`

- residuals:

  `signature(object = "MixedClass")`

- show:

  `signature(object = "MixedClass")`

- summary:

  `signature(object = "MixedClass")`

- logLik:

  `signature(object = "MixedClass")`

- anova:

  `signature(object = "MixedClass")`

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>
