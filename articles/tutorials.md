# Tutorials

These tutorials fit `mirt` models step by step and explain the model,
the estimation and every result, with the basic mathematics behind each
step. Each one uses data that ship with `mirt` or are simulated in the
tutorial, and runs on its own once the package is installed; the code
can be copied from each page into an R session.

| Tutorial | What it covers | Data |
|----|----|----|
| [0. Quickstart](https://philchalmers.github.io/mirt/articles/tutorial-00-quickstart.md) | The 2PL in slope–intercept form and EM estimation; Rasch vs 2PL; \\M_2\\, \\S\text{-}X^2\\ and local dependence; item curves and information; EAP scores and reliability; expected scores and factor loadings; saving a fit | `LSAT7` |
| [1. Models for right/wrong items](https://philchalmers.github.io/mirt/articles/tutorial-01-dichotomous.md) | Scoring with a key; Rasch, 2PL and 3PL with a prior on guessing; likelihood-ratio tests and \\M_2\\; \\S\text{-}X^2\\ with FDR adjustment, infit and outfit; \\Q_3\\; checking a suspect key with the nominal model; the 4PL with priors | `SAT12` |
| [2. Models for polytomous items](https://philchalmers.github.io/mirt/articles/tutorial-02-polytomous.md) | Graded response, rating scale, partial credit, generalized partial credit and nominal models; nested and non-nested comparisons; checking category order with the nominal model; category curves, information and conditional reliability; the graded rating scale model; merging a sparse category | `Science` |
| [3. Scoring and reporting](https://philchalmers.github.io/mirt/articles/tutorial-03-scoring.md) | EAP, MAP, ML and WLE with missing responses; shrinkage and reliability; summed-score conversion tables; plausible values; scoring new patterns; person fit; a simulation of each estimator’s bias and error across the scale | `SAT12` |
| [4. Multiple groups and DIF](https://philchalmers.github.io/mirt/articles/tutorial-04-dif.md) | Identifying the scale across groups; screening and sequential purification; anchored tests of uniform and non-uniform DIF; DRF effect sizes with confidence intervals; how DIF biases the group comparison | simulated |
| [5. Multidimensional and bifactor models](https://philchalmers.github.io/mirt/articles/tutorial-05-multidimensional.md) | The multidimensional 2PL and factor loadings; exploratory models, rotation and the number of factors; EM, QMCEM and MHRM; [`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md) syntax; [`bfactor()`](https://philchalmers.github.io/mirt/reference/bfactor.md) and explained common variance; how a unidimensional model overstates reliability | simulated |
| [6. Latent distributions that are not normal](https://philchalmers.github.io/mirt/articles/tutorial-06-latent-densities.md) | Empirical histograms and Davidian curves; choosing a density; effects on item parameters and on scores at the ends of the scale; a 50-replication check | simulated |
| [7. Constraints, the LLTM and user-defined items](https://philchalmers.github.io/mirt/articles/tutorial-07-constraints-lltm-custom.md) | The parameter table; equality constraints; the linear logistic test model with `item.formula` and its residuals; a new item type with [`createItem()`](https://philchalmers.github.io/mirt/reference/createItem.md) and a prior to stabilize it | simulated |
| [8. Inference and simulation](https://philchalmers.github.io/mirt/articles/tutorial-08-inference-simulation.md) | Information-matrix methods; Wald and likelihood-ratio tests; profile-likelihood and bootstrap intervals; Monte Carlo studies with SimDesign of coverage across sample sizes and of sandwich standard errors under misspecification | `LSAT7`, simulated |
| [9. Latent class and mixture models](https://philchalmers.github.io/mirt/articles/tutorial-09-latent-class-mixtures.md) | Latent class analysis with [`mdirt()`](https://philchalmers.github.io/mirt/reference/mdirt.md); choosing the number of classes; classification accuracy; mixture Rasch models with [`multipleGroup()`](https://philchalmers.github.io/mirt/reference/multipleGroup.md); local maxima and random starts | simulated |

Older examples, workshop materials and contributed analyses are listed
on the [mirt wiki](https://github.com/philchalmers/mirt/wiki).
