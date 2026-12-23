# Multidimensional item response theory in R

Multidimensional item response theory in R

## Details

Fits, evaluates, and applies item response theory (IRT) models to
dichotomous, polytomous, and other types of item response data, using
one or more latent traits. The main functions are:

- [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md):

  exploratory and confirmatory IRT models for a single group

- [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md):

  bifactor and two-tier models (e.g., for testlets)

- [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md):

  multiple-group and mixture models, including the study of differential
  item functioning (see also
  [`DIF`](https://philchalmers.github.io/mirt/reference/DIF.md) and
  [`DRF`](https://philchalmers.github.io/mirt/reference/DRF.md))

- [`mixedmirt`](https://philchalmers.github.io/mirt/reference/mixedmirt.md):

  models with person and item covariates, and random effects

- [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md):

  latent class, DINA, DINO, and other models with discrete latent
  variables

The item response models that these functions can fit, and advice on
choosing between them, are described in
[`itemtypes`](https://philchalmers.github.io/mirt/reference/itemtypes.md).

After fitting a model, common next steps are to inspect the parameters
([`coef-method`](https://philchalmers.github.io/mirt/reference/coef-method.md)
and
[`summary-method`](https://philchalmers.github.io/mirt/reference/summary-method.md)),
evaluate the fit
([`M2`](https://philchalmers.github.io/mirt/reference/M2.md),
[`itemfit`](https://philchalmers.github.io/mirt/reference/itemfit.md),
and
[`personfit`](https://philchalmers.github.io/mirt/reference/personfit.md)),
plot the results
([`plot-method`](https://philchalmers.github.io/mirt/reference/plot-method.md)
and
[`itemplot`](https://philchalmers.github.io/mirt/reference/itemplot.md)),
and estimate scores for each person
([`fscores`](https://philchalmers.github.io/mirt/reference/fscores.md)).

Users interested in the most recent version of this package can visit
<https://github.com/philchalmers/mirt> and follow the instructions for
installing the package from source. Questions regarding the package can
be sent to the mirt-package Google Group, located at
<https://groups.google.com/forum/#!forum/mirt-package>. User contributed
files, workshop files, and evaluated help files are also available on
the package wiki (<https://github.com/philchalmers/mirt/wiki>).

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>
