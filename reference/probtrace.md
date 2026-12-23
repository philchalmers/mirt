# Response category probabilities (trace lines)

Computes the probability of selecting each response category at
different latent trait values, for a single item or for all items in a
fitted model. These are the values displayed in trace line plots (see
[`itemplot`](https://philchalmers.github.io/mirt/reference/itemplot.md)).

## Usage

``` r
probtrace(x, Theta)
```

## Arguments

- x:

  either an item obtained with
  [`extract.item`](https://philchalmers.github.io/mirt/reference/extract.item.md)
  or an estimated model returned by
  [`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
  [`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md),
  [`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
  or [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md).
  Models from
  [`mixedmirt`](https://philchalmers.github.io/mirt/reference/mixedmirt.md)
  are not supported

- Theta:

  a vector (unidimensional) or matrix (unidimensional/multidimensional)
  of latent trait values. For `mdirt` models this defaults to the latent
  classes stored in the model

## Value

a matrix of category probabilities with one column per item category.
For multiple-group and mixture models a named list of these matrices is
returned, one per group (or latent class)

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[`extract.item`](https://philchalmers.github.io/mirt/reference/extract.item.md),
[`extract.group`](https://philchalmers.github.io/mirt/reference/extract.group.md)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

mod <- mirt(Science, 1)

# single item probabilty tracelines for Item 2
extr.2 <- extract.item(mod, 2)
Theta <- matrix(seq(-4,4, by = .1))
traceline <- probtrace(extr.2, Theta)
head(data.frame(traceline, Theta=Theta))
#>         P.1       P.2        P.3          P.4 Theta
#> 1 0.8786114 0.1034415 0.01717813 0.0007688884  -4.0
#> 2 0.8649191 0.1148407 0.01937111 0.0008690751  -3.9
#> 3 0.8499461 0.1272344 0.02183726 0.0009823034  -3.8
#> 4 0.8336326 0.1406484 0.02460874 0.0011102673  -3.7
#> 5 0.8159297 0.1550944 0.02772106 0.0012548801  -3.6
#> 6 0.7968021 0.1705664 0.03121320 0.0014183020  -3.5

# probability tracelines for all items in test
tracelines <- probtrace(mod, Theta)
head(tracelines)
#>      Comfort.P.1 Comfort.P.2 Comfort.P.3 Comfort.P.4  Work.P.1  Work.P.2
#> [1,]   0.3318793   0.4892342   0.1753062 0.003580369 0.8786114 0.1034415
#> [2,]   0.3092181   0.4960937   0.1907167 0.003971535 0.8649191 0.1148407
#> [3,]   0.2874386   0.5010352   0.2071209 0.004405249 0.8499461 0.1272344
#> [4,]   0.2666011   0.5039934   0.2245194 0.004886094 0.8336326 0.1406484
#> [5,]   0.2467511   0.5049288   0.2429010 0.005419139 0.8159297 0.1550944
#> [6,]   0.2279197   0.5038288   0.2622415 0.006009985 0.7968021 0.1705664
#>        Work.P.3     Work.P.4 Future.P.1 Future.P.2   Future.P.3   Future.P.4
#> [1,] 0.01717813 0.0007688884  0.9811991 0.01787216 0.0009146021 1.414945e-05
#> [2,] 0.01937111 0.0008690751  0.9764523 0.02237905 0.0011508035 1.780791e-05
#> [3,] 0.02183726 0.0009823034  0.9705431 0.02798653 0.0014479141 2.241227e-05
#> [4,] 0.02460874 0.0011102673  0.9632069 0.03494327 0.0018215875 2.820708e-05
#> [5,] 0.02772106 0.0012548801  0.9541300 0.04354303 0.0022914693 3.550011e-05
#> [6,] 0.03121320 0.0014183020  0.9429464 0.05412672 0.0028821970 4.467871e-05
#>      Benefit.P.1 Benefit.P.2 Benefit.P.3 Benefit.P.4
#> [1,]   0.7366875   0.2305254  0.03046617 0.002320927
#> [2,]   0.7149251   0.2486356  0.03385077 0.002588542
#> [3,]   0.6921158   0.2674028  0.03759440 0.002886924
#> [4,]   0.6683282   0.2867210  0.04173119 0.003219591
#> [5,]   0.6436490   0.3064630  0.04629758 0.003590453
#> [6,]   0.6181825   0.3264813  0.05133231 0.004003863
```
