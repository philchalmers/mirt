# Guide to the item types in mirt

The `itemtype` argument of
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md) (and
related functions, such as
[`multipleGroup`](https://philchalmers.github.io/mirt/reference/multipleGroup.md),
[`bfactor`](https://philchalmers.github.io/mirt/reference/bfactor.md),
and
[`mixedmirt`](https://philchalmers.github.io/mirt/reference/mixedmirt.md))
decides which model describes the responses to each item. This page
helps you choose one. For each model it explains when it is useful in
practice, what to watch for when fitting it, and which prior
distributions to consider when the data alone are often not enough,
along with the equation of the model.

## Details

The page starts with a list of which itemtype to try for which kind of
response, followed by general advice on prior distributions. The
remaining sections describe the models one family at a time. The
`itemtype` argument itself, and the settings in `item_args`, are
described in
[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md).

## Choosing an itemtype

Start from the kind of response you have, then pick the simplest model
that answers your question.

- Right/wrong or yes/no:

  `'2PL'`, or `'Rasch'` for small samples or when sum scores will be
  reported. Consider `'3PL'` when people can guess, `'3PLu'` or `'4PL'`
  when even very high (or low) scorers sometimes "miss", and `'5PL'` or
  `'CLL'` when the curve is lopsided

- Multiple choice, with the chosen option recorded:

  `'2PLNRM'` or `'3PLNRM'`. Consider `'mcm'` to study how the
  distractors behave at low trait levels, and `'nominal'` when there is
  no correct option

- Ordered categories (e.g., Likert):

  `'graded'` or `'gpcm'`. Consider `'grsm'` or `'rsm'` when all items
  share one rating scale and the sample is small, and `'nominal'` when
  the category order is in doubt

- Steps completed in order:

  `'sequential'`. Consider `'gsequential'` when the steps differ in how
  well they discriminate

- Agreement with statements, where people can disagree from either side:

  `'ggum'`. For dichotomous items also consider `'ideal'`, `'hcm'`, and
  related models

- Items that need several skills at once:

  `'PC2PL'`, or `'PCgraded'` for ordered categories

- Successes out of a known number of tries:

  `'btm'`, or `'ibm'` when tries continue until a set number of
  successes

- Counts with no fixed maximum:

  `'negbin'` or `'poisson'`. Consider `'cmp'` when the counts vary less
  than the Poisson allows

- Bounded continuous ratings (e.g., a 0-100 slider):

  `'crm'`

- Any 0/1 item with an unusual curve shape:

  `'monopoly'` or `'monospline'`, or `'spline'` when the curve may go
  down as well as up

Different itemtypes can be mixed in one model by giving one value per
item, such as `itemtype = c(rep('3PL', 20), rep('graded', 5))`. Extra
settings for particular models (e.g., `grsm.block`, `monopoly.k`) are
given in the `item_args` list.

## Notation and the scale of the trait

**Parameterization.** Most models are built from a linear predictor in
slope-intercept form,

\$\$z = a_1\theta_1 + a_2\theta_2 + \cdots + d = \mathbf{a}'\theta + d
,\$\$

where the slopes \\a\\ describe how strongly the item is related to each
latent trait and the intercept \\d\\ describes how easy the item (or
category) is. This form works for any number of traits. For one trait,
the difficulty is \\b = -d/a\\, and `coef(mod, IRTpars = TRUE)` reports
it for the models where that conversion is available. Below, \\\sigma(z)
= 1/(1 + e^{-z})\\ is the logistic function, and \\K\\ is the number of
response categories. Categories are numbered \\k = 0, \ldots, K - 1\\,
except for the multiple-choice models, where \\k = 1, \ldots, K\\ are
the response options.

**The scale of the trait.** By default each trait has mean 0 and
variance 1, and the slopes are estimated. The Rasch-type models
(`'Rasch'`, `'rsm'`, `'Tutz'`, `'PC1PL'`, `'rpcm'`) instead fix the
slopes to 1 and estimate the variance.

**Mixing Rasch items with others.** The variance is only freed
automatically when *every* item is one of these Rasch-type models. If
some items use another itemtype, the variance stays at 1, which with
slopes of 1 is a strong restriction. Free it with `COV = F*F` in
[`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
if that is not what you intend.

**Sample size.** The more an item's parameters depend on a small part of
the trait range or on rarely used categories, the more people are
needed. The sample sizes below are rough guides from the cited studies,
not cut-offs: test length, how well items match the sample, and category
use all matter.

## Prior distributions

Some parameters are only informed by a few people. The lower asymptote
of an easy item, for example, depends on responses from people who are
nearly absent from the sample. Maximum likelihood can then give extreme
estimates or fail to converge. A mild prior keeps such parameters in a
sensible range while having little effect on the well-informed ones.

Priors are declared in
[`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md).
This one places priors on the slopes and lower asymptotes of 20 items:


    model <- "
      F = 1-20
      PRIOR = (1-20, a1, lnorm, 0.2, 0.5),
              (1-20, g, norm, -1.1, 0.5)"
    mod <- mirt(data, model, itemtype = '3PL')

Priors only apply to parameters that are estimated. A `PRIOR` statement
does not free a fixed parameter, such as `g` in the 2PL, and fixed
parameters are skipped.

### Suggested starting points

- Slopes (`a1`, `a2`, ...):

  `lnorm, 0.2, 0.5`, for dichotomous, `'graded'`, `'sequential'`, and
  partially compensatory items. This has a median of 1.2, with 95%
  between 0.5 and 3.3. Use it only for items keyed in the positive
  direction, since it rules out negative slopes. It is too high for
  `'mcm'` and the count models, where slopes are on another scale

- `g` in `'3PL'`, `'3PLNRM'`, and `'PC3PL'`:

  `norm, logit(1/m), 0.5` for items with `m` options, which is centred
  at the chance rate (write the logit as a number; see the table below)

- `u` in `'3PLu'`, `'4PL'`, and `'4PLNRM'`:

  `norm, 3, 0.5`, which is centred at .95, with 95% between .88 and .98.
  Items that estimate `g` as well also need its prior

- `logS` in `'5PL'`:

  `norm, 0, 0.5`, which is centred at a symmetric curve, with \\S\\
  between 0.4 and 2.7

- `t`, `d`, `ak`, and `a1` in `'mcm'`:

  All four are needed for stable estimates; the values are listed in the
  `'mcm'` section below

- `d1`, `d2`, ... in `'nominal'` and the `'2PLNRM'` family:

  `norm, 0, 2`, which is useful with rarely chosen categories

- `b1` in `'ggum'`:

  `norm, 0, 2`, which keeps the item locations near the range of the
  sample

These are starting points rather than rules. Change them when you know
more about your items, and refit with a wider or narrower prior to see
whether your conclusions depend on it.

### Asymptotes are on the logit scale

`mirt` estimates \\g\\ and \\u\\ as logits, \\\log\[x/(1 - x)\]\\, so a
`norm` prior describes the logit even though
[`coef()`](https://rdrr.io/r/stats/coef.html) prints probabilities. For
items with \\m\\ options, centre it at the logit of \\1/m\\:

|                |                 |                   |                     |
|----------------|-----------------|-------------------|---------------------|
| **Options**    | **Chance rate** | **Prior for g**   | **95% range for g** |
| 2 (true/false) | .50             | `norm, 0, 0.5`    | .27 to .73          |
| 3              | .33             | `norm, -0.7, 0.5` | .16 to .57          |
| 4              | .25             | `norm, -1.1, 0.5` | .11 to .47          |
| 5              | .20             | `norm, -1.4, 0.5` | .08 to .40          |

Good distractors pull low scorers away from the correct answer, so real
lower asymptotes are often somewhat below the chance rate; lower the
centre a little if you expect this. A beta prior can be used on the
probability itself with `expbeta`, for example
`(1-20, g, expbeta, 5, 17)`, which has its mode at .20. In the
simulation below it behaved almost the same as `norm, -1.4, 0.5`.

### How much do the priors matter?

We simulated 20-item tests with \\g\\ between .12 and .28 (and, for the
4PL, \\u\\ between .88 and .99), and fitted each data set with and
without priors. The `g` and `u` priors are `norm, -1.4, 0.5` and
`norm, 3, 0.5`, and the slope prior is `lnorm, 0.2, 0.5`. The table
shows averages over 20 replications.

|           |            |            |               |       |       |       |       |           |
|-----------|------------|------------|---------------|-------|-------|-------|-------|-----------|
| **Model** | **People** | **Priors** | **Converged** | **g** | **u** | **a** | **b** | **Curve** |
| 3PL       | 500        | none       | 90%           | 0.18  | \-    | 0.70  | 0.57  | 0.042     |
| 3PL       | 500        | g          | 100%          | 0.05  | \-    | 0.39  | 0.23  | 0.035     |
| 3PL       | 500        | g, a       | 100%          | 0.05  | \-    | 0.25  | 0.22  | 0.032     |
| 3PL       | 1,000      | none       | 95%           | 0.15  | \-    | 0.42  | 0.43  | 0.034     |
| 3PL       | 1,000      | g          | 100%          | 0.05  | \-    | 0.26  | 0.18  | 0.025     |
| 3PL       | 1,000      | g, a       | 100%          | 0.04  | \-    | 0.20  | 0.18  | 0.023     |
| 3PL       | 2,500      | none       | 100%          | 0.12  | \-    | 0.23  | 0.37  | 0.019     |
| 3PL       | 2,500      | g          | 100%          | 0.05  | \-    | 0.17  | 0.15  | 0.016     |
| 3PL       | 2,500      | g, a       | 100%          | 0.04  | \-    | 0.16  | 0.15  | 0.016     |
| 4PL       | 500        | none       | 15%           | 0.22  | 0.15  | \> 5  | 0.72  | 0.090     |
| 4PL       | 500        | g, u       | 100%          | 0.05  | 0.03  | 0.67  | 2.53  | 0.040     |
| 4PL       | 500        | g, u, a    | 100%          | 0.04  | 0.03  | 0.32  | 0.26  | 0.032     |
| 4PL       | 1,000      | none       | 25%           | 0.19  | 0.12  | \> 5  | 0.60  | 0.060     |
| 4PL       | 1,000      | g, u       | 100%          | 0.05  | 0.04  | 0.36  | 0.37  | 0.027     |
| 4PL       | 1,000      | g, u, a    | 100%          | 0.05  | 0.04  | 0.26  | 0.26  | 0.024     |
| 4PL       | 2,500      | none       | 65%           | 0.15  | 0.10  | 1.48  | 0.49  | 0.034     |
| 4PL       | 2,500      | g, u       | 100%          | 0.04  | 0.03  | 0.26  | 0.17  | 0.018     |
| 4PL       | 2,500      | g, u, a    | 100%          | 0.04  | 0.03  | 0.22  | 0.17  | 0.017     |

*The columns for the four parameters are root mean squared errors; the
slope column is the median over replications because single slopes can
explode. The curve column is the typical distance between the true and
estimated response curves. The code is in
`dev/itemtypes-prior-simulations.R` in the GitHub repository.*

Three things stand out:

- **Without priors, the lower asymptotes are poorly recovered even with
  2,500 people.** Roughly 15% to 30% of the 3PL estimates were stuck at
  zero (\\g \< .02\\) although no true value was below .12.

- **The 4PL is not usable without priors at these sample sizes.** Most
  fits with 1,000 people or fewer had not converged after 2,000
  iterations.

- **The response curves are recovered better than the individual
  parameters**, because different combinations of \\a\\, \\b\\, \\g\\
  and \\u\\ give similar curves. This is why scores are often less
  affected than item parameters.

The priors here were centred close to the true values, so this is the
favourable case. When the true asymptotes were all .05 but the prior
stayed centred at .20 (3PL, 1,000 people), the average estimate of \\g\\
was pulled up to .15 and the slopes were overestimated by 0.24 on
average. Overall recovery of \\g\\ and \\b\\ was still no worse than
without a prior. If you have reason to expect little guessing, centre
the prior lower or widen it.

### After fitting with priors

Estimates with priors are posterior modes (MAP) rather than maximum
likelihood estimates. The likelihood-ratio test from
[`anova()`](https://rdrr.io/r/stats/anova.html) is then only
approximate, so rely more on residuals, item fit, and whether the
results change with the prior. Priors can also be learned from the data
(hierarchical priors) with the `HYPER` keyword; see
[`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md).

## Right/wrong items

![Response curves of the 2PL, 3PL and 4PL (left) and of the 5PL and
complementary log-log models
(right).](figures/itemtypes-dichotomous.png)

### Rasch and 1PL

\$\$P(x = 1 \| \theta) = \sigma(\theta + d)\$\$

All items are equally related to the trait and differ only in how easy
they are. `'Rasch'` estimates the variance of \\\theta\\.

- **Use it when** the sample is small, when you want sum scores to carry
  all of the information about the trait, or when the test is built to
  satisfy the Rasch model.

- **Properties.** The sum score is a sufficient statistic for
  \\\theta\\: with complete data, everyone with the same sum score gets
  the same trait estimate.

- **Watch for** items that differ in discrimination. Compare with the
  2PL using [`anova()`](https://rdrr.io/r/stats/anova.html), and check
  infit and outfit with
  [`itemfit()`](https://philchalmers.github.io/mirt/reference/itemfit.md).

- **`'1PL'` is not the same as `'Rasch'`.** It also fixes the slopes to
  1 but leaves the variance at 1, so the common slope is not estimated.
  Use `'Rasch'`, or a `'2PL'` with the slopes constrained to be equal
  (`CONSTRAIN = (1-20, a1)`), unless a slope of exactly 1 is intended.

With more than two categories `'Rasch'` fits the partial credit model.

### 2PL

\$\$P(x = 1 \| \theta) = \sigma(\mathbf{a}'\theta + d)\$\$

- **Use it when** items may differ in quality. It is the default for
  dichotomous items, and is usually the first model to try for symptom
  checklists, yes/no attitude items, and ability items where guessing is
  unlikely.

- **Properties.** Items with larger slopes count for more in the score.
  The model is closely related to a factor analysis of dichotomous
  items; [`summary()`](https://rdrr.io/r/base/summary.html) reports the
  loadings.

- **Watch for** very steep slopes (\\a \> 4\\), which often mean
  redundant item pairs (see
  [`residuals()`](https://rdrr.io/r/stats/residuals.html)) or a small
  sample, and for negative slopes, which usually mean an item was not
  reverse-scored or was keyed wrongly.

- **Priors** are rarely needed. With small samples or very easy or hard
  items, `lnorm, 0.2, 0.5` on the slopes helps.

### 3PL

\$\$P(x = 1 \| \theta) = g + (1 - g)\\\sigma(\mathbf{a}'\theta + d)\$\$

The lower asymptote \\g\\ is the probability of a correct answer for
people with a very low trait level.

- **Use it when** people with little knowledge can still answer
  correctly, as in multiple-choice ability tests. It is seldom sensible
  for self-report items, though a lower asymptote can also reflect
  ambiguous item content (Reise & Waller, 2003).

- **Properties.** \\g\\ is a floor, not a direct measure of guessing:
  different explanations of guessing can lead to the same model (Maris &
  Bechger, 2009). With a lower asymptote, \\b = -d/a\\ is no longer the
  point where the probability is .5; there it is \\(1 + g)/2\\. The item
  also gives less information at low trait levels.

- **Watch for** easy items. If nearly everyone is above the item's
  difficulty then nothing in the data shows where the floor is.

- **Priors: recommended at any realistic sample size.** Use a normal
  prior on the logit of `g` centred at the chance rate, and add the
  slope prior with fewer than about 1,000 people.

- **Alternatives.** Fix `g` to the chance rate, using a `'2PL'` with
  `item_args = list(guess = .25)`, or set all of the lower asymptotes
  equal (`CONSTRAIN = (1-20, g)`), which needs far less data.

### 3PLu and 4PL

\$\$P(x = 1 \| \theta) = g + (u - g)\\\sigma(\mathbf{a}'\theta + d)\$\$

The upper asymptote \\u\\ allows people with a very high trait level to
give the "wrong" response. `'3PLu'` estimates \\u\\ only, and `'4PL'`
estimates both \\g\\ and \\u\\.

- **Use it when** able people make careless errors (Barton & Lord,
  1981), or for clinical items that some people with severe problems
  will not endorse. For personality and psychopathology scales `'3PLu'`
  is often easier to justify than the 4PL.

- **Properties.** An early mistake by an able person lowers their score
  less than under the 2PL or 3PL, which is useful in adaptive testing
  (Rulison & Loken, 2009).

- **Watch for** tests that are too hard. Few people then reach the upper
  asymptote, and \\u\\ is determined by the prior.

- **Priors: essential.** Use priors on both `g` and `u`, plus the slopes
  unless the sample is very large. Waller and Feuerstahler (2017) used
  Bayesian modal estimation and still found that about 5,000 people were
  needed for accurate item parameters, although about 1,000 were enough
  for good trait scores.

### 5PL

\$\$P(x = 1 \| \theta) = g + (u - g)\\\sigma(a\theta + d)^S, \qquad S \>
0\$\$

With \\S = 1\\ the curve is the 4PL. With \\S \> 1\\ it leaves the lower
asymptote more abruptly than it approaches the upper one, and with \\S
\< 1\\ the reverse. \\\log S\\ is estimated (`logS`). One trait only.

- **Use it when** you expect lopsided curves. Items that need several
  steps to all succeed are expected to have \\S \> 1\\, and items that
  can be solved in alternative ways \\S \< 1\\, so \\S\\ is sometimes
  read as item complexity (Samejima, 2000; Bolt & Liao, 2022).

- **Watch for** overlap between \\S\\, \\g\\ and \\u\\, which all bend
  the ends of the curve. `'5PL'` estimates all three by default. For
  most applications fix the asymptotes, which gives a 2PL with
  asymmetry:


    model <- "
      F = 1-20
      START = (1-20, g, 0), (1-20, u, 1)
      FIXED = (1-20, g), (1-20, u)
      PRIOR = (1-20, logS, norm, 0, 0.5)"
    mod <- mirt(data, model, itemtype = '5PL')

- **Priors: recommended** on `logS`. In simulations of this model (10
  items, 1,000 people, 20 replications) the prior reduced the RMSE of
  the item parameters from 2.3 to 0.4, while the response curves
  improved only slightly. The \\b\\ value is not the point where the
  probability is .5 unless \\S = 1\\.

### CLL

\$\$P(x = 1 \| \theta) = 1 - \exp\[-\exp(\theta - b)\]\$\$

The complementary log-log model is asymmetric but has only one parameter
per item. The curve leaves the floor slowly and reaches the top quickly.
One trait only, with the variance fixed at 1 unless it is freed.

- **Use it when** you expect some guessing but the sample is too small
  for a 3PL. Shim, Bonifay and Wiedermann (2022) reported acceptable
  recovery with samples from 30 to 500, apart from some bias at 30, and
  that BIC preferred it to the 3PL even when the simulated data
  contained guessing.

- **Watch for** items that differ in discrimination, since there is no
  slope. At \\\theta = b\\ the probability is \\1 - e^{-1} = .63\\, not
  .5.

## Multiple-choice items

These models use the option that was chosen rather than only whether it
was correct. The data contain the options as integers, and `key` gives
the correct one for each item.

![Option response curves for one four-option item under a nested logit
model (left) and the multiple-choice model
(right).](figures/itemtypes-multiple-choice.png)

### 2PLNRM, 3PLNRM, 3PLuNRM and 4PLNRM

The nested logit models (Suh & Bolt, 2010) treat answering as two
stages. The probability of the correct option is the usual 2PL to 4PL
curve, and people who are not correct choose among the distractors
according to a nominal model.

For the correct option,

\$\$P(x = \mathrm{key} \| \theta) = P\_{4PL}(\theta)\$\$

and for the other options

\$\$\displaystyle P(x = k \| \theta) = \[1 - P\_{4PL}(\theta)\]\\
\frac{\exp(ak_k \sum_f\theta_f + d_k)}{\sum\_{h \ne key} \exp(ak_h
\sum_f\theta_f + d_h)}\$\$

The first distractor has \\ak = d = 0\\. The name says which asymptotes
are estimated, as in the 2PL to 4PL.

- **Use it when** you want to keep the usual 2PL or 3PL for the correct
  answer and also learn which distractors attract stronger or weaker
  people. The distractors can add information about people at low trait
  levels.

- **Properties.** If the options are scored as right/wrong the model
  becomes exactly the 2PL to 4PL, so the results are easy to compare
  with a standard analysis.

- **Watch for** distractors that are rarely chosen. Combine them if only
  a handful of people chose them.

- **Priors.** Treat `g` and `u` as in the 3PL and 4PL.

### mcm

The multiple-choice model (Thissen & Steinberg, 1984) adds a hidden
"don't know" group, \\h = 0\\, whose members spread their guesses over
the options with probabilities \\\pi_k\\:

\$\$\displaystyle P(x = k \| \theta) =
\frac{\exp(ak_k\\\mathbf{a}'\theta + d_k) + \pi_k
\exp(ak_0\\\mathbf{a}'\theta + d_0)}
{\sum\_{h=0}^{K}\exp(ak_h\\\mathbf{a}'\theta + d_h)}, \qquad \pi_k =
\frac{\exp(t_k)}{\sum\_{j=1}^{K}\exp(t_j)}\$\$

For identification \\ak_0 = d_0 = t_1 = 0\\, and the \\ak\\ of the keyed
option is fixed to \\K\\. Without a `key`, the most frequently chosen
option is used; this changes the labels, not the fit.
`coef(mod, IRTpars = TRUE)` gives the original parameterization for one
trait, where \\a_h\\ and \\c_h\\ each sum to zero and \\d_k = \pi_k\\.

- **Use it when** you study how the options themselves behave, for
  example when reviewing distractors on a large testing program. Unlike
  the 3PL, guessing does not have to be spread evenly, and a distractor
  may be most popular in the middle of the trait range.

- **Use something simpler when** the goal is only to score people.
  Garcia-Perez (2014) found that the extra information these models seem
  to offer over the 3PL is often an artifact, and that the `mcm` mainly
  helps when distractor popularity rises and then falls with ability.

- **Watch for** the "don't know" parameters. They are informed only by
  people whose trait level is so low that this group dominates, so the
  likelihood can be flat or have several peaks. Try several starting
  values (`GenRandomPars = TRUE`) and compare the log-likelihoods.

- **Priors: strongly recommended.** For items with four options, use
  `norm, 0, 1` on each `t`, `norm, 0, 2` on each `d`, `norm, 2, 1.5` on
  each free `ak`, and `lnorm, -1.2, 0.5` on `a1`. With \\m\\ options,
  centre `ak` at \\m/2\\ and `a1` at \\\log(1.2/m)\\. The slope prior is
  lower than for other models because the slope of the correct option is
  \\m \times a\\, not \\a\\.

For a 20-item test with four options these priors are declared as
follows. The `ak` of the keyed option is fixed, and is skipped.


    model <- "
      F = 1-20
      PRIOR = (1-20, a1, lnorm, -1.2, 0.5),
              (1-20, ak1, norm, 2, 1.5), (1-20, ak2, norm, 2, 1.5),
              (1-20, ak3, norm, 2, 1.5), (1-20, ak4, norm, 2, 1.5),
              (1-20, d1, norm, 0, 2), (1-20, d2, norm, 0, 2),
              (1-20, d3, norm, 0, 2), (1-20, d4, norm, 0, 2),
              (1-20, t2, norm, 0, 1), (1-20, t3, norm, 0, 1), (1-20, t4, norm, 0, 1)"
    mod <- mirt(data, model, itemtype = 'mcm', key = key)

In simulations with 8 four-option items and 1,000 people (8
replications), only a quarter of the fits had converged after 500
iterations without priors, and priors on `t` and `d` alone did not
change that. With all four priors every fit converged, in about 4
seconds rather than a minute, and the average error of the response
curves fell from .068 to .024. The generating slopes were close to the
centre of the prior, so expect a smaller gain in practice.

## Ordered and unordered categories

![Category response curves for a graded, a generalized partial credit
and a sequential item with the same slope and
intercepts.](figures/itemtypes-polytomous.png)

### graded

\$\$P(x \ge k \| \theta) = \sigma(\mathbf{a}'\theta + d_k), \qquad P(x =
k) = P(x \ge k) - P(x \ge k + 1),\$\$

with \\P(x \ge 0) = 1\\, \\P(x \ge K) = 0\\, and \\d_1 \> d_2 \> \cdots
\> d\_{K-1}\\ (Samejima, 1969).

- **Use it when** items have ordered categories, such as Likert or
  severity ratings. It is the default for items with more than two
  categories.

- **Properties.** \\b_k = -d_k/a\\ is where a response of \\k\\ or
  higher becomes more likely than not, and these points are always in
  order. Merging neighbouring categories leaves the slope and the other
  intercepts unchanged, which is convenient when categories are sparse.

- **Watch for** rarely used categories, which give extreme \\d_k\\.
  Merge them, or use a prior such as `norm, 0, 3` on the intercepts.
  About 500 people is often enough (Jiang, Wang, & Weiss, 2016).

### grsm

\$\$P(x \ge k \| \theta) = \sigma\[a(\theta + b_k + c)\]\$\$

The graded rating scale model (Muraki, 1990). Items in a block share the
category spacing \\b_k\\, and each item has its own slope \\a\\ and
shift \\c\\ (0 for the first item in the block). One trait only.

- **Use it when** a set of items uses the same response scale and there
  are too few people to estimate separate category parameters for each
  item.

- **Watch for** the signs: larger \\b_k\\ and \\c\\ mean *easier* to
  endorse, the opposite of the usual difficulty
  (`coef(mod, IRTpars = TRUE)` reports the usual form). Compare with
  `'graded'` to test whether the equal spacing is reasonable. Use
  `grsm.block` when different item sets use different response scales.

### ULL

\$\$\displaystyle P(x \ge k \| \theta) =
\frac{\lambda_k\theta^{\eta}}{1 + \lambda_k\theta^{\eta}}, \qquad \theta
\> 0\$\$

The unipolar log-logistic model (Lucke, 2015) is a graded model for a
trait that starts at zero and has no upper limit. The trait follows a
log-normal distribution, and the \\\lambda_k\\ are reported as logs
(`log_lambda1`, ...). One trait only.

- **Use it when** zero means "none", as for addiction, some symptoms, or
  gambling problems, where most people are near zero and there is no
  meaningful "opposite" pole.

- **Properties.** Since \\\log\theta\\ is normal, this is the `'graded'`
  model with \\a = \eta\\, \\d_k = \log\lambda_k\\ and trait
  \\\log\theta\\. The two therefore fit equally well in principle, and
  the choice is about how the scores should be read, not about fit.

- **Watch for** skewed trait estimates. Most people are close to zero
  and a few are far above it, so the scores are easier to compare after
  taking their log. `coef(mod, IRTpars = TRUE)` reports \\b_k =
  \lambda_k^{-1/\eta}\\, the trait level where a response of \\k\\ or
  higher becomes more likely than not.

### Partial credit: Rasch, gpcm and gpcmIRT

\$\$\displaystyle P(x = k \| \theta) = \frac{\exp(k\\\mathbf{a}'\theta +
d_k)}{\sum\_{h=0}^{K-1}\exp(h\\\mathbf{a}'\theta + d_h)}, \qquad d_0 =
0\$\$

Each step up in category raises the log-odds, relative to the category
below, by the same slope (Muraki, 1992). With slopes of 1 and a free
variance this is the partial credit model (Masters, 1982), obtained with
`itemtype = 'Rasch'`. In the output the scores \\0, 1, \ldots, K - 1\\
appear as the fixed parameters `ak0`, `ak1`, and so on. Other scores can
be given with `gpcm_mats`.

`'gpcmIRT'` is the same model for one trait in the classical form, using
step difficulties:

\$\$\displaystyle P(x = k \| \theta) \propto \exp\[\sum\_{j=1}^{k}
a(\theta - b_j) + kc\], \qquad c = 0\$\$

- **Use it when** ordered categories represent partial credit for an
  answer, or as an alternative to the graded model for rating scales.
  The two usually fit about equally well, so the choice is mostly about
  interpretation.

- **Properties.** \\b_k\\ is the point where categories \\k - 1\\ and
  \\k\\ are equally likely. These points *can* be out of order, which
  means a middle category is never the most likely one; it does not by
  itself mean the item is faulty. Under the partial credit model the sum
  score is sufficient. Unlike the graded model, merging categories
  changes the model for the rest.

- **Watch for** unused middle categories, for the same reasons as in the
  graded model.

### rsm

\$\$\displaystyle P(x = k \| \theta) \propto \exp\[\sum\_{j=1}^{k}
(\theta - b_j) + kc\]\$\$

The Rasch rating scale model (Andrich, 1978). Items in a block share the
step difficulties \\b_j\\, and each has its own shift \\c\\ (0 for the
first item). Slopes are 1 and the variance is estimated. One trait only.

- **Use it when** all items share one response format and you want a
  Rasch analysis with very few parameters.

- **Watch for** the sign of \\c\\: larger values mean easier to endorse.
  Compare with `itemtype = 'Rasch'` to check the shared steps, and use
  `rsm.block` for separate sets of items.

- **With `itemdesign`** (also for `'gpcmIRT'`) the properties of the
  items predict their location, as in the linear rating scale model
  (Fischer and Parzer, 1991). The model is \$\$\displaystyle P(x = k \|
  \theta) \propto \exp\[\sum\_{j=1}^{k} a(\theta - (b_j - \bar{b})) +
  k\\\mathbf{x}'\beta\]\$\$ so only the distances between the \\b_j\\
  matter, and \\b_1\\ is fixed to 0. The step difficulties of an item
  are \\b_j - \bar{b} - \mathbf{x}'\beta / a\\. Items that are not in
  the design have their own \\c\\ in place of \\\mathbf{x}'\beta\\.

### nominal

\$\$\displaystyle P(x = k \| \theta) =
\frac{\exp(ak_k\\\mathbf{a}'\theta +
d_k)}{\sum\_{h=0}^{K-1}\exp(ak_h\\\mathbf{a}'\theta + d_h)}\$\$

Here the category scores \\ak_k\\ are estimated rather than fixed (Bock,
1972; Thissen, Cai, & Bock, 2010). For identification \\ak_0 = 0\\,
\\ak\_{K-1} = K - 1\\ and \\d_0 = 0\\.

- **Use it when** the categories have no known order (e.g., reasons,
  strategies), or to *check* an assumed order. If the \\ak_k\\ increase
  with \\k\\ then the order is supported. If they are also close to \\0,
  1, \ldots, K - 1\\ then the simpler `'gpcm'` will do.

- **Watch for** the first and last categories, which set the scale. If
  they are related to the trait in nearly the same way, the other \\ak\\
  values become very large (beyond about 10) and estimation is unstable.
  Recode the item so that the categories you expect to be lowest and
  highest come first and last.

- **Sample size.** Error in the estimates grows with the number of
  categories and is larger for highly discriminating items and skewed
  trait distributions, while adding items helps little (DeMars, 2003).

- **Priors** are not needed when every category is well used. For sparse
  categories use `norm, 0, 2` on the \\d_k\\.

### sequential, Tutz and gsequential

With \\F\\ the logistic function, the probability of passing step \\j\\,
given that it was reached, is \\F(z_j)\\, where \\z_j =
\mathbf{a}'\theta + d_j\\. The response is the number of steps passed:

\$\$\displaystyle P(x = k \| \theta) = \[1 -
F(z\_{k+1})\]\prod\_{j=1}^{k} F(z_j),\$\$

where the first term is dropped for the highest category (Tutz, 1990).
`'Tutz'` is the Rasch version, and `'gsequential'` gives each step its
own slopes, \\z_j = \mathbf{a}\_j'\theta + d_j\\, labelled `a1_1`,
`a1_2`, and so on. These are also known as continuation ratio models.

- **Use it when** a category can only be reached by passing the ones
  below it, such as multi-step problems, repeated attempts at a task, or
  stages of development. For ordinary rating scales, where people pick a
  category directly, prefer the graded or partial credit models.

- **Properties.** \\b_j = -d_j/a_j\\ is the difficulty of step \\j\\
  *for the people who reached it*, so the steps need not be in order.
  Reversing the category order gives a different model.

- **Options** (in `item_args`). `link` can be `'logit'`, `'probit'` or
  `'cloglog'`; the forward `'cloglog'` version equals a graded model
  with that link (Laara & Matthews, 1985). `direction = 'backward'`
  defines the steps from the top instead, \\P(x = k) =
  F(z_k)\prod\_{j\>k}\[1 - F(z_j)\]\\ with \\F(z_0) = 1\\.

- **Watch for** the later steps, which are estimated only from people
  who reached them. This matters most for `'gsequential'`;
  `lnorm, 0.2, 0.5` on the step slopes is a sensible safeguard.

## Items that need several traits at once

In the models above a high level on one trait makes up for a low level
on another. In the models here it does not, or only partly.

### PC1PL, PC2PL and PC3PL

\$\$\displaystyle P(x = 1 \| \theta) = g + (1 - g)\prod\_{f}
\sigma(a_f\theta_f + d_f)\$\$

The product includes only the traits that
[`mirt.model()`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
assigns to the item. `'PC1PL'` fixes the slopes to 1 and estimates the
variances, `'PC2PL'` estimates the slopes, and `'PC3PL'` adds a lower
asymptote. Equal slopes across items give the multicomponent model of
Whitely (1980).

- **Use it when** each item needs several distinct skills that must
  *all* succeed, such as reading a word problem and then solving the
  equation.

- **Properties.** The probability can never exceed that of the weakest
  component. An item that measures one trait only is an ordinary 2PL.

- **Watch for** poor separation of the components. Each trait needs some
  items that measure it alone. Recovery gets worse as the traits become
  more correlated (Bolt & Lall, 2003; Chalmers & Flora, 2014).
  Babcock (2011) suggested at least six single-trait items per dimension
  and as many as 4,000 people.

- **Priors.** `lnorm, 0.2, 0.5` on the slopes also prevents components
  from changing direction. For `'PC3PL'` treat `g` as in the 3PL.

### PCgraded

\$\$\displaystyle P(x \ge k \| \theta) = \prod_f \sigma(a_f\theta_f +
d\_{kf})\$\$

The graded version of the model above (Chalmers, 2020), which equals
`'PC2PL'` for two categories. To keep the intercepts in order they are
estimated as a first value and logged decreases, so `d1_1` is
\\d\_{11}\\ and `log.d2_1` is \\\log(d\_{11} - d\_{21})\\, where the
last number is the trait. The advice for the dichotomous version
applies, with greater need for data because every trait has its own set
of intercepts.

## Unfolding (ideal point) items

In the models so far, more of the trait always means a higher expected
response. In unfolding models people endorse an item when it is *close*
to their own position and reject it when it is too far in either
direction. Consider the statement "Capital punishment is sometimes
justified": both strong supporters and strong opponents may disagree.

![Response curves of the ideal and hyperbolic cosine models (left) and
category curves of a generalized graded unfolding item
(right).](figures/itemtypes-unfolding.png)

**For all unfolding models:**

- **Use them when** items express moderate positions, as in attitude,
  value, preference, vocational interest or some personality scales.
  Middle-of-the-road items often look poor in a graded model (low or
  near-zero slopes) but fit an unfolding model well.

- **Direction is arbitrary.** Flipping the whole trait gives the same
  fit, so check that the estimated locations run in the direction you
  expect, and set starting values for a few locations if they do not.

- **Factor analysis and item-total correlations mislead here**, since a
  middle item is unrelated to the total.

- **Local solutions are common.** Refit from different starting values
  and compare log-likelihoods.

### ideal

\$\$\displaystyle P(x = 1 \| \theta) =
\exp\[-\frac{1}{2}(\mathbf{a}'\theta + d)^2\], \qquad d \le 0\$\$

Dichotomous items only (Maydeu-Olivares, Hernandez, & McDonald, 2006).

- **Properties.** For one trait the curve peaks at \\\theta = -d/a\\ and
  is narrower for larger \\\|a\|\\. Because \\d \le 0\\, the sign of
  \\a\\ tells you on which side of zero the item is located. The peak is
  always 1.

- **Watch for** that last property: the model says everyone located
  exactly at the item endorses it. If that is too strong use `'ggum'` or
  the models below.

### ggum

The generalized graded unfolding model (Roberts, Donoghue, & Laughlin,
2000) for dichotomous or ordered categories, extended to several traits.
With distance \\\rho = \sqrt{\sum_f a_f^2(\theta_f - b_f)^2}\\, \\M =
2K - 1\\, and \\T_k = \sum_f a_f\sum\_{j=1}^{k}t_j\\,

\$\$\displaystyle P(x = k \| \theta) = \frac{\exp(k\rho + T_k) +
\exp\[(M - k)\rho + T_k\]} {\sum\_{h=0}^{K-1}\left\[\exp(h\rho + T_h) +
\exp\[(M - h)\rho + T_h\]\right\]}\$\$

- **Properties.** \\b\\ is the location of the item, where the highest
  category is most likely if the thresholds \\t\\ are positive, and \\a
  \> 0\\. The \\t\\ here have the opposite sign to the \\\tau\\ of
  Roberts et al.

- **Use it as** the default unfolding model for rating scales.

- **Watch for** items at the extremes of the trait. Only one side of
  their curve is visible, so the location and the thresholds can trade
  off against each other, particularly for dichotomous items.

- **Priors: recommended for dichotomous or extreme items** (Roberts &
  Thompson, 2011). Start with `lnorm, 0.2, 0.5` on `a1` and `norm, 0, 2`
  on `b1`. With well-placed four-category items and 750 people,
  estimates with and without priors were nearly identical in a small
  simulation.

### hcm, alm, sslm, paralla and their generalized versions

This family (Luo, 2001) shares one structure and differs in the function
\\\psi\\. For step \\k = 1, \ldots, K-1\\,

\$\$\displaystyle p_k = \frac{\psi(\rho_k)}{\psi(\rho_k) +
\psi(\mathbf{a}'\theta + d)}, \qquad q_k = 1 - p_k, \qquad P(x = k \|
\theta) \propto \prod\_{j \le k} p_j \prod\_{j \> k} q_j ,\$\$

where the products are divided by their sum over the categories. The
\\\rho_k\\ are estimated as logs (`log_rho1`, ...) to keep them
positive.

|  |  |  |
|----|----|----|
| **Itemtype** | **Model** | \\\psi(x)\\ |
| `'hcm'`, `'ghcm'` | Hyperbolic cosine (Andrich & Luo, 1993) | \\\cosh(x)\\ |
| `'alm'`, `'galm'` | Absolute logistic (Luo & Andrich, 2005) | \\\exp(\|x\|)\\ |
| `'sslm'`, `'gsslm'` | Simple squared logistic (Andrich, 1988) | \\\exp(x^2)\\ |
| `'paralla'`, `'gparalla'` | Parallelogram analysis (Hoijtink, 1990) | \\x^2\\ |

The versions starting with `g` estimate the slopes; the others fix them
to 1.

- **Properties.** For a dichotomous item, \\\rho\\ is half the width of
  the region where endorsement is more likely than not: the probability
  is .5 where \\\|\mathbf{a}'\theta + d\| = \rho\\. This makes \\\rho\\
  a useful description of how broadly acceptable a statement is.

- **Choosing among them.** They have the same number of parameters, so
  compare them with AIC or BIC. `'alm'` has a sharp peak and `'paralla'`
  always reaches 1 at the item location. `'hcm'` is smooth and a
  reasonable default.

- **Watch for** the versions without `g`: they fix both the slopes and
  the trait variance to 1. Free the variance if a common but unknown
  slope is intended.

## Flexible curve shapes

Use these to look at the shape of a curve without assuming it is
logistic, for example to check a 2PL item that fits badly. They are for
one trait, need more data than the 2PL (as a rough guide, 1,000 or more
people), and are best applied to selected items while the rest use a
standard model.

### monopoly

\$\$\displaystyle P(x = k \| \theta) \propto
\exp\[\sum\_{j=1}^{k}\xi_j + k\\m(\theta)\], \qquad m(\theta) =
\int_0^\theta e^{\omega}\prod\_{r=1}^{R}\[1 - 2\alpha_r s +
(\alpha_r^2 + e^{\tau_r})s^2\]\\ds\$\$

A partial credit model in which the straight line \\a\theta\\ is
replaced by a polynomial that can only increase (Falk & Cai, 2016).
`monopoly.k` sets \\R\\, giving degree \\2R + 1\\; the default is 1
(cubic).

- **Use it when** the curve should increase but may have a plateau or
  bend, for dichotomous or ordered items.

- **Watch for** unnecessary flexibility. Keep \\R\\ small, and choose it
  by AIC or BIC. The parameters have no simple interpretation, so read
  the plots.

- **Priors.** The \\\alpha\\ and \\\tau\\ parameters are weakly
  determined when the curve is close to logistic (\\\alpha = 0\\ with
  \\\tau \to -\infty\\ gives the straight line), so mild normal priors
  on them are reasonable.

### spline and monospline

\$\$P(x = 1 \| \theta) = \sigma\[\eta_1 X_1(\theta) + \cdots + \eta_n
X_n(\theta)\]\$\$

where the \\X\\ are spline basis functions, set up with `spline_args`.
Dichotomous items only. `'spline'` uses B-splines (or natural splines)
and may go up and down. `'monospline'` uses I-splines with positive
coefficients (Ramsay & Winsberg, 1991), so it can only increase; it
needs `intercept = TRUE`.

- **Use `'spline'` when** you want to see whether a curve is monotone at
  all, for example for a flawed ability item or a possible unfolding
  item. **Use `'monospline'`** when a decreasing curve would not make
  sense.

- **Watch for** the ends of the scale, where few people are and the
  curve is mostly noise. With several `'spline'` items the trait is only
  defined by the remaining items, so keep a good number of standard
  items as anchors.

## Repeated trials and counts

### btm and btmspline

\$\$\displaystyle P(x = k \| \theta) = \binom{n}{k}\\p^k(1 - p)^{n - k},
\qquad p = \sigma(\mathbf{a}'\theta + d)\$\$

The binomial trials model (Spray, 1990) for the number of successes in
\\n\\ attempts. `'btmspline'` replaces the straight line by a spline for
one trait.

- **Use it when** the same task is repeated a fixed number of times,
  such as 10 basketball free throws, or when a set of interchangeable
  0/1 items is only available as a total.

- **Properties.** With \\n = 1\\ this is the 2PL. There are only two
  parameters however large \\n\\ is, far fewer than a graded model for
  the same scores.

- **Watch for** practice, fatigue, or tasks of unequal difficulty, which
  break the assumption that attempts are independent and equally hard.
  \\n\\ is taken as the largest observed count; if nobody reached the
  maximum, declare it with `technical = list(customK = ...)`, using
  \\n + 1\\ for each item.

### ibm

\$\$\displaystyle P(x = k \| \theta) = \binom{k + r - 1}{k}\\p^r(1 -
p)^k, \qquad p = \sigma(\mathbf{a}'\theta + d)\$\$

The inverse binomial model (Spray, 1990) for the number of *failures*
before the \\r\\-th success. \\r\\ is given for each item, such as
`item_args = list(item1 = list(size = 5))`.

- **Use it when** people keep trying until they reach a set number of
  successes.

- **Watch for** the direction, as higher trait levels mean *fewer*
  failures. If you recorded the number of attempts, subtract \\r\\.
  Counts above `cap` (100 by default) are treated as "at least this
  many", which also suits designs that stop after a maximum number of
  failures. Use `cap = Inf` to use every count as is.

### poisson, rpcm, negbin and cmp

For counts without a fixed maximum, the expected count grows
exponentially with the trait,

\$\$\log\mu(\theta) = \mathbf{a}'\theta + d .\$\$

- `'rpcm'`:

  Rasch Poisson counts (Rasch, 1960). The slopes are 1 and the variance
  of the trait is estimated. The variance of the count given \\\theta\\
  equals its mean, \\\mu\\

- `'poisson'`:

  Poisson with free slopes. The variance is also \\\mu\\

- `'negbin'`:

  Negative binomial (Hung, 2012). The variance is \\\mu + \alpha\mu^2\\,
  with \\\alpha \ge 0\\

- `'cmp'`:

  Conway-Maxwell-Poisson (Huang, 2017; Forthmann, Guhne, & Doebler,
  2020; Beisemann, 2022). The variance is larger than \\\mu\\ if \\\nu
  \< 1\\, and smaller if \\\nu \> 1\\

For `'cmp'`, \\P(x = k) = \lambda^k / \[(k!)^{\nu} Z(\lambda, \nu)\]\\,
with \\\lambda\\ chosen to give mean \\\mu\\, and `log_nu` is estimated.

- **Use them when** the response is a number of things produced in a set
  time, such as words read, ideas generated, symbols processed or errors
  made.

- **Choosing among them.** The Poisson assumes that the variance equals
  the mean, which real data often violate. If the counts vary more than
  that, the Poisson makes scores look more precise than they are. Fit
  `'poisson'` and `'negbin'`, and compare them. The `'cmp'` is slower,
  but is the only one that handles counts that vary *less* than the
  Poisson.

- **Properties.** Under `'rpcm'` the total count is sufficient for
  \\\theta\\. A slope of \\a\\ means that one unit of the trait
  multiplies the expected count by \\e^a\\, so slopes are typically
  smaller than in a 2PL.

- **Watch for** many zeros (a sign of a separate process), and for tasks
  with an effective ceiling, where `'btm'` may be more suitable. Item
  plots and information treat counts above the largest one observed as a
  single category; use `technical = list(customK = ...)` to include
  more.

## Continuous responses

### crm

Responses in an open interval \\(L, U)\\ are transformed to \\y =
\log\[(x - L)/(U - x)\]\\, which is normal given the trait (Samejima,
1973; Wang & Zeng, 1998):

\$\$\displaystyle f(y \| \theta) = \frac{a}{\alpha\sqrt{2\pi}}
\exp\left\[-\frac{a^2}{2}\left(\theta - b -
\frac{y}{\alpha}\right)^2\right\], \qquad\mathrm{so}\qquad y \| \theta
\sim N\[\alpha(\theta - b),\\ (\alpha/a)^2\]\$\$

- **Use it when** people respond on a slider or visual analogue scale.
  It avoids having to cut the responses into arbitrary categories.

- **Properties.** \\a\\ is the discrimination, \\b\\ the difficulty, and
  \\\alpha\\ the scale of the item. The information is the constant
  \\a^2\\, so the item is equally precise everywhere on the trait.

- **Watch for** responses at the very ends, which are not allowed
  because their logit is infinite. Setting `squeeze = TRUE` moves them
  slightly inwards (Smithson & Verkuilen, 2006), but if many people
  choose the ends, or the same few round numbers, consider a graded
  model for grouped responses instead.

- **Set the limits** with, for example,
  `item_args = list(item1 = list(bounds = c(0, 100)))`. The default is 0
  to 1.

- **Limits.** One trait, with `method = 'EM'` or `'MHRM'`, or
  [`mixedmirt()`](https://philchalmers.github.io/mirt/reference/mixedmirt.md).
  With `'MHRM'` use `SE.type = 'FMHRM'`, as the default can give
  standard errors that are off after a short run. Item fit,
  [`M2()`](https://philchalmers.github.io/mirt/reference/M2.md),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html), and the DIF
  functions are not available for these items.

## Other models

- **Latent classes.** `'lca'` items, for discrete latent variables, are
  fitted with
  [`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md).

- **Your own model.**
  [`createItem`](https://philchalmers.github.io/mirt/reference/createItem.md)
  defines new itemtypes (see the examples there).

## References

Andrich, D. (1978). A rating scale formulation for ordered response
categories. *Psychometrika, 43*, 561-573.

Andrich, D. (1988). The application of an unfolding model of the PIRT
type to the measurement of attitude. *Applied Psychological Measurement,
12*, 33-51.

Andrich, D., & Luo, G. (1993). A hyperbolic cosine latent trait model
for unfolding dichotomous single-stimulus responses. *Applied
Psychological Measurement, 17*, 253-276.

Babcock, B. (2011). Estimating a noncompensatory IRT model using
Metropolis within Gibbs sampling. *Applied Psychological Measurement,
35*, 317-329.

Barton, M. A., & Lord, F. M. (1981). *An upper asymptote for the
three-parameter logistic item-response model* (Research Report
RR-81-20). Educational Testing Service.

Beisemann, M. (2022). A flexible approach to modelling over-, under- and
equidispersed count data in IRT: The two-parameter
Conway-Maxwell-Poisson model. *British Journal of Mathematical and
Statistical Psychology, 75*, 411-443.

Bock, R. D. (1972). Estimating item parameters and latent ability when
responses are scored in two or more nominal categories. *Psychometrika,
37*, 29-51.

Bolt, D. M., & Lall, V. F. (2003). Estimation of compensatory and
noncompensatory multidimensional item response models using Markov chain
Monte Carlo. *Applied Psychological Measurement, 27*, 395-414.

Bolt, D. M., & Liao, X. (2022). Item complexity: A neglected
psychometric feature of test items? *Psychometrika, 87*, 1195-1213.

Chalmers, R. P. (2020). Partially and fully noncompensatory response
models for dichotomous and polytomous items. *Applied Psychological
Measurement, 44*, 415-430.

Chalmers, R. P., & Flora, D. B. (2014). Maximum-likelihood estimation of
noncompensatory IRT models with the MH-RM algorithm. *Applied
Psychological Measurement, 38*, 339-358.

DeMars, C. E. (2003). Sample size and the recovery of nominal response
model item parameters. *Applied Psychological Measurement, 27*, 275-288.

Falk, C. F., & Cai, L. (2016). Maximum marginal likelihood estimation of
a monotonic polynomial generalized partial credit model with
applications to multiple group analysis. *Psychometrika, 81*, 434-460.

Fischer, G. H., & Parzer, P. (1991). An extension of the rating scale
model with an application to the measurement of change. *Psychometrika,
56*, 637-651.

Forthmann, B., Guhne, D., & Doebler, P. (2020). Revisiting dispersion in
count data item response theory models: The Conway-Maxwell-Poisson
counts model. *British Journal of Mathematical and Statistical
Psychology, 73*(S1), 32-50.

Garcia-Perez, M. A. (2014). Multiple-choice tests: Polytomous IRT models
misestimate item information. *The Spanish Journal of Psychology, 17*,
E88.

Hoijtink, H. (1990). *PARELLA: Measurement of latent traits by proximity
items*. University of Groningen.

Huang, A. (2017). Mean-parametrized Conway-Maxwell-Poisson regression
models for dispersed counts. *Statistical Modelling, 17*, 359-380.

Hung, L.-F. (2012). A negative binomial regression model for accuracy
tests. *Applied Psychological Measurement, 36*, 88-103.

Jiang, S., Wang, C., & Weiss, D. J. (2016). Sample size requirements for
estimation of item parameters in the multidimensional graded response
model. *Frontiers in Psychology, 7*, 109.

Laara, E., & Matthews, J. N. S. (1985). The equivalence of two models
for ordinal data. *Biometrika, 72*, 206-207.

Lucke, J. F. (2015). Unipolar item response models. In S. P. Reise & D.
A. Revicki (Eds.), *Handbook of item response theory modeling* (pp.
272-284). Routledge.

Luo, G. (2001). A class of probabilistic unfolding models for polytomous
responses. *Journal of Mathematical Psychology, 45*, 224-248.

Luo, G., & Andrich, D. (2005). Information functions for the general
dichotomous unfolding model. In S. Alagumalai, D. D. Curtis, & N. Hungi
(Eds.), *Applied Rasch measurement: A book of exemplars*. Springer.

Maris, G., & Bechger, T. (2009). On interpreting the model parameters
for the three parameter logistic model. *Measurement, 7*, 75-88.

Masters, G. N. (1982). A Rasch model for partial credit scoring.
*Psychometrika, 47*, 149-174.

Maydeu-Olivares, A., Hernandez, A., & McDonald, R. P. (2006). A
multidimensional ideal point item response theory model for binary data.
*Multivariate Behavioral Research, 41*, 445-471.

Muraki, E. (1990). Fitting a polytomous item response model to
Likert-type data. *Applied Psychological Measurement, 14*, 59-71.

Muraki, E. (1992). A generalized partial credit model: Application of an
EM algorithm. *Applied Psychological Measurement, 16*, 159-176.

Ramsay, J. O., & Winsberg, S. (1991). Maximum marginal likelihood
estimation for semiparametric item analysis. *Psychometrika, 56*,
365-379.

Rasch, G. (1960). *Probabilistic models for some intelligence and
attainment tests*. Danish Institute for Educational Research.

Reise, S. P., & Waller, N. G. (2003). How many IRT parameters does it
take to model psychopathology items? *Psychological Methods, 8*,
164-184.

Roberts, J. S., Donoghue, J. R., & Laughlin, J. E. (2000). A general
item response theory model for unfolding unidimensional polytomous
responses. *Applied Psychological Measurement, 24*, 3-32.

Roberts, J. S., & Thompson, V. M. (2011). Marginal maximum a posteriori
item parameter estimation for the generalized graded unfolding model.
*Applied Psychological Measurement, 35*, 259-279.

Rulison, K. L., & Loken, E. (2009). I've fallen and I can't get up: Can
high-ability students recover from early mistakes in CAT? *Applied
Psychological Measurement, 33*, 83-101.

Samejima, F. (1969). Estimation of latent ability using a response
pattern of graded scores. *Psychometrika Monograph Supplement, 34*.

Samejima, F. (1973). Homogeneous case of the continuous response model.
*Psychometrika, 38*, 203-219.

Samejima, F. (2000). Logistic positive exponent family of models: Virtue
of asymmetric item characteristic curves. *Psychometrika, 65*, 319-335.

Shim, H., Bonifay, W., & Wiedermann, W. (2022). Parsimonious asymmetric
item response theory modeling with the complementary log-log link.
*Behavior Research Methods, 55*, 200-219.

Smithson, M., & Verkuilen, J. (2006). A better lemon squeezer?
Maximum-likelihood regression with beta-distributed dependent variables.
*Psychological Methods, 11*, 54-71.

Spray, J. A. (1990). One-parameter item response theory models for
psychomotor tests involving repeated, independent attempts. *Research
Quarterly for Exercise and Sport, 61*, 162-168.

Suh, Y., & Bolt, D. M. (2010). Nested logit models for multiple-choice
item response data. *Psychometrika, 75*, 454-473.

Thissen, D., Cai, L., & Bock, R. D. (2010). The nominal categories item
response model. In M. L. Nering & R. Ostini (Eds.), *Handbook of
polytomous item response theory models* (pp. 43-75). Routledge.

Thissen, D., & Steinberg, L. (1984). A response model for multiple
choice items. *Psychometrika, 49*, 501-519.

Tutz, G. (1990). Sequential item response models with an ordered
response. *British Journal of Mathematical and Statistical Psychology,
43*, 39-55.

Waller, N. G., & Feuerstahler, L. (2017). Bayesian modal estimation of
the four-parameter item response model in real, realistic, and idealized
data sets. *Multivariate Behavioral Research, 52*, 350-370.

Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
response model using an EM algorithm. *Applied Psychological
Measurement, 22*, 333-344.

Whitely, S. E. (1980). Multicomponent latent trait models for ability
tests. *Psychometrika, 45*, 479-494.

## See also

[`mirt`](https://philchalmers.github.io/mirt/reference/mirt.md),
[`mirt.model`](https://philchalmers.github.io/mirt/reference/mirt.model.md)
for the prior distribution syntax,
[`itemplot`](https://philchalmers.github.io/mirt/reference/itemplot.md)
to plot the response curves of a fitted model,
[`simdata`](https://philchalmers.github.io/mirt/reference/simdata.md) to
simulate responses from these models,
[`mdirt`](https://philchalmers.github.io/mirt/reference/mdirt.md) for
discrete latent variables, and
[`createItem`](https://philchalmers.github.io/mirt/reference/createItem.md)
for defining new itemtypes

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{

# prior distributions for a 3PL model: five-option items, so g is centred at .20
dat <- expand.table(LSAT7)
model <- "
  F = 1-5
  PRIOR = (1-5, a1, lnorm, 0.2, 0.5),
          (1-5, g, norm, -1.4, 0.5)"
mod3PL <- mirt(dat, model, itemtype = '3PL')
coef(mod3PL, simplify = TRUE)
#> $items
#>           a1     d     g u
#> Item.1 1.098 1.608 0.191 1
#> Item.2 1.367 0.414 0.194 1
#> Item.3 1.813 1.493 0.173 1
#> Item.4 0.912 0.112 0.174 1
#> Item.5 0.838 1.608 0.198 1
#> 
#> $means
#> F 
#> 0 
#> 
#> $cov
#>   F
#> F 1
#> 
plot(mod3PL, type = 'trace')


# mixing itemtypes: guessing for the first item only
model <- "
  F = 1-5
  PRIOR = (1, g, norm, -1.4, 0.5)"
mixed <- mirt(dat, model, itemtype = c('3PL', rep('2PL', 4)))
coef(mixed, simplify = TRUE)
#> $items
#>           a1     d     g u
#> Item.1 1.078 1.590 0.195 1
#> Item.2 1.084 0.809 0.000 1
#> Item.3 1.713 1.808 0.000 1
#> Item.4 0.761 0.486 0.000 1
#> Item.5 0.733 1.853 0.000 1
#> 
#> $means
#> F 
#> 0 
#> 
#> $cov
#>   F
#> F 1
#> 

# two models for ordered categories; these are not nested, so compare the AIC and BIC
graded <- mirt(Science, 1, itemtype = 'graded')
gpcm <- mirt(Science, 1, itemtype = 'gpcm')
anova(graded, gpcm)
#>             AIC    SABIC       HQ      BIC    logLik     X2 df   p
#> graded 3249.739 3262.512 3274.921 3313.279 -1608.869              
#> gpcm   3257.363 3270.136 3282.546 3320.903 -1612.682 -7.624  0 NaN
itemplot(graded, 1)

itemplot(gpcm, 1)


# is the assumed category order supported? The ak values should increase
nominal <- mirt(Science, 1, itemtype = 'nominal')
coef(nominal)[1:4]
#> $Comfort
#>           a1 ak0      ak1      ak2 ak3 d0       d1       d2       d3
#> par 1.004355   0 1.541074 2.000524   3  0 3.628836 5.894922 4.524911
#> 
#> $Work
#>            a1 ak0       ak1      ak2 ak3 d0       d1       d2        d3
#> par 0.8413446   0 0.6965063 1.505595   3  0 1.468808 2.330732 0.3331739
#> 
#> $Future
#>           a1 ak0       ak1      ak2 ak3 d0       d1       d2       d3
#> par 2.086753   0 0.7772205 1.879402   3  0 3.777647 6.012292 4.084855
#> 
#> $Benefit
#>            a1 ak0      ak1      ak2 ak3 d0       d1       d2       d3
#> par 0.7746529   0 1.038304 1.740774   3  0 2.139675 2.904984 1.618509
#> 

# }
```
