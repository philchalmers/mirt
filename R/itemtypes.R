#' The \code{itemtype} argument of \code{\link{mirt}} (and related functions, such as
#' \code{\link{multipleGroup}}, \code{\link{bfactor}}, and \code{\link{mixedmirt}}) decides which model describes
#' the responses to each item. This page helps you choose one. For each model it explains when it is useful in
#' practice, what to watch for when fitting it, and which prior distributions to consider when the data alone are
#' often not enough, along with the equation of the model.
#'
#' The page starts with a list of which itemtype to try for which kind of response, followed by general advice on
#' prior distributions. The remaining sections describe the models one family at a time. The \code{itemtype}
#' argument itself, and the settings in \code{item_args}, are described in \code{\link{mirt}}.
#'
#' @section Choosing an itemtype:
#'
#' Start from the kind of response you have, then pick the simplest model that answers your question.
#'
#' \describe{
#'   \item{Right/wrong or yes/no}{\code{'2PL'}, or \code{'Rasch'} for small samples or when sum scores will be
#'     reported. Consider \code{'3PL'} when people can guess, \code{'3PLu'} or \code{'4PL'} when even very high
#'     (or low) scorers sometimes "miss", and \code{'5PL'} or \code{'CLL'} when the curve is lopsided}
#'   \item{Multiple choice, with the chosen option recorded}{\code{'2PLNRM'} or \code{'3PLNRM'}. Consider
#'     \code{'mcm'} to study how the distractors behave at low trait levels, and \code{'nominal'} when there is
#'     no correct option}
#'   \item{Ordered categories (e.g., Likert)}{\code{'graded'} or \code{'gpcm'}. Consider \code{'grsm'} or
#'     \code{'rsm'} when all items share one rating scale and the sample is small, and \code{'nominal'} when the
#'     category order is in doubt}
#'   \item{Steps completed in order}{\code{'sequential'}. Consider \code{'gsequential'} when the steps differ in
#'     how well they discriminate}
#'   \item{Agreement with statements, where people can disagree from either side}{\code{'ggum'}. For
#'     dichotomous items also consider \code{'ideal'}, \code{'hcm'}, and related models}
#'   \item{Items that need several skills at once}{\code{'PC2PL'}, or \code{'PCgraded'} for ordered categories}
#'   \item{Successes out of a known number of tries}{\code{'btm'}, or \code{'ibm'} when tries continue until a
#'     set number of successes}
#'   \item{Counts with no fixed maximum}{\code{'negbin'} or \code{'poisson'}. Consider \code{'cmp'} when the
#'     counts vary less than the Poisson allows}
#'   \item{Bounded continuous ratings (e.g., a 0-100 slider)}{\code{'crm'}}
#'   \item{Any 0/1 item with an unusual curve shape}{\code{'monopoly'} or \code{'monospline'}, or \code{'spline'}
#'     when the curve may go down as well as up}
#' }
#'
#' Different itemtypes can be mixed in one model by giving one value per item, such as
#' \code{itemtype = c(rep('3PL', 20), rep('graded', 5))}. Extra settings for particular models (e.g.,
#' \code{grsm.block}, \code{monopoly.k}) are given in the \code{item_args} list.
#'
#' @section Notation and the scale of the trait:
#'
#' \strong{Parameterization.} Most models are built from a linear predictor in slope-intercept form,
#'
#' \deqn{z = a_1\theta_1 + a_2\theta_2 + \cdots + d = \mathbf{a}'\theta + d ,}{z = a_1 theta_1 + a_2 theta_2 + ... + d = a'theta + d}
#'
#' where the slopes \eqn{a} describe how strongly the item is related to each latent trait and the
#' intercept \eqn{d} describes how easy the item (or category) is. This form works for any number of
#' traits. For one trait, the difficulty is \eqn{b = -d/a}, and \code{coef(mod, IRTpars = TRUE)} reports it
#' for the models where that conversion is available. Below,
#' \eqn{\sigma(z) = 1/(1 + e^{-z})}{sigma(z) = 1/(1 + exp(-z))} is the logistic function, and \eqn{K} is
#' the number of response categories. Categories are numbered
#' \eqn{k = 0, \ldots, K - 1}{k = 0, ..., K - 1}, except for the multiple-choice models, where
#' \eqn{k = 1, \ldots, K}{k = 1, ..., K} are the response options.
#'
#' \strong{The scale of the trait.} By default each trait has mean 0 and variance 1, and the slopes are
#' estimated. The Rasch-type models (\code{'Rasch'}, \code{'rsm'}, \code{'Tutz'}, \code{'PC1PL'},
#' \code{'rpcm'}) instead fix the slopes to 1 and estimate the variance.
#'
#' \strong{Mixing Rasch items with others.} The variance is only freed automatically when \emph{every} item
#' is one of these Rasch-type models. If some items use another itemtype, the variance stays at 1, which
#' with slopes of 1 is a strong restriction. Free it with \code{COV = F*F} in \code{mirt.model()} if that
#' is not what you intend.
#'
#' \strong{Sample size.} The more an item's parameters depend on a small part of the trait range or on
#' rarely used categories, the more people are needed. The sample sizes below are rough guides from the
#' cited studies, not cut-offs: test length, how well items match the sample, and category use all matter.
#'
#' @section Prior distributions:
#'
#' Some parameters are only informed by a few people. The lower asymptote of an easy item, for example,
#' depends on responses from people who are nearly absent from the sample. Maximum likelihood can then give
#' extreme estimates or fail to converge. A mild prior keeps such parameters in a sensible range while
#' having little effect on the well-informed ones.
#'
#' Priors are declared in \code{\link{mirt.model}}. This one places priors on the slopes and lower
#' asymptotes of 20 items:
#'
#' \preformatted{
#' model <- "
#'   F = 1-20
#'   PRIOR = (1-20, a1, lnorm, 0.2, 0.5),
#'           (1-20, g, norm, -1.1, 0.5)"
#' mod <- mirt(data, model, itemtype = '3PL')
#' }
#'
#' Priors only apply to parameters that are estimated. A \code{PRIOR} statement does not free a fixed
#' parameter, such as \code{g} in the 2PL, and fixed parameters are skipped.
#'
#' \subsection{Suggested starting points}{
#' \describe{
#'   \item{Slopes (\code{a1}, \code{a2}, ...)}{\code{lnorm, 0.2, 0.5}, for dichotomous, \code{'graded'},
#'     \code{'sequential'}, and partially compensatory items. This has a median of 1.2, with 95\% between 0.5
#'     and 3.3. Use it only for items keyed in the positive direction, since it rules out negative slopes. It is
#'     too high for \code{'mcm'} and the count models, where slopes are on another scale}
#'   \item{\code{g} in \code{'3PL'}, \code{'3PLNRM'}, and \code{'PC3PL'}}{\code{norm, logit(1/m), 0.5} for items
#'     with \code{m} options, which is centred at the chance rate (write the logit as a number; see the table
#'     below)}
#'   \item{\code{u} in \code{'3PLu'}, \code{'4PL'}, and \code{'4PLNRM'}}{\code{norm, 3, 0.5}, which is centred at
#'     .95, with 95\% between .88 and .98. Items that estimate \code{g} as well also need its prior}
#'   \item{\code{logS} in \code{'5PL'}}{\code{norm, 0, 0.5}, which is centred at a symmetric curve, with \eqn{S}
#'     between 0.4 and 2.7}
#'   \item{\code{t}, \code{d}, \code{ak}, and \code{a1} in \code{'mcm'}}{All four are needed for stable estimates;
#'     the values are listed in the \code{'mcm'} section below}
#'   \item{\code{d1}, \code{d2}, ... in \code{'nominal'} and the \code{'2PLNRM'} family}{\code{norm, 0, 2}, which
#'     is useful with rarely chosen categories}
#'   \item{\code{b1} in \code{'ggum'}}{\code{norm, 0, 2}, which keeps the item locations near the range of the
#'     sample}
#' }
#'
#' These are starting points rather than rules. Change them when you know more about your items, and refit
#' with a wider or narrower prior to see whether your conclusions depend on it.
#' }
#'
#' \subsection{Asymptotes are on the logit scale}{
#' \code{mirt} estimates \eqn{g} and \eqn{u} as logits, \eqn{\log[x/(1 - x)]}{log(x/(1 - x))}, so a
#' \code{norm} prior describes the logit even though \code{coef()} prints probabilities. For items with
#' \eqn{m} options, centre it at the logit of \eqn{1/m}:
#'
#' \tabular{llll}{
#'   \strong{Options} \tab \strong{Chance rate} \tab \strong{Prior for g} \tab \strong{95\% range for g} \cr
#'   2 (true/false) \tab .50 \tab \code{norm, 0, 0.5} \tab .27 to .73 \cr
#'   3 \tab .33 \tab \code{norm, -0.7, 0.5} \tab .16 to .57 \cr
#'   4 \tab .25 \tab \code{norm, -1.1, 0.5} \tab .11 to .47 \cr
#'   5 \tab .20 \tab \code{norm, -1.4, 0.5} \tab .08 to .40
#' }
#'
#' Good distractors pull low scorers away from the correct answer, so real lower asymptotes are often
#' somewhat below the chance rate; lower the centre a little if you expect this. A beta prior can be used
#' on the probability itself with \code{expbeta}, for example \code{(1-20, g, expbeta, 5, 17)}, which has
#' its mode at .20. In the simulation below it behaved almost the same as \code{norm, -1.4, 0.5}.
#' }
#'
#' \subsection{How much do the priors matter?}{
#' We simulated 20-item tests with \eqn{g} between .12 and .28 (and, for the 4PL, \eqn{u} between .88 and
#' .99), and fitted each data set with and without priors. The \code{g} and \code{u} priors are
#' \code{norm, -1.4, 0.5} and \code{norm, 3, 0.5}, and the slope prior is \code{lnorm, 0.2, 0.5}. The table
#' shows averages over 20 replications.
#'
#' \tabular{lclcccccc}{
#'   \strong{Model} \tab \strong{People} \tab \strong{Priors} \tab \strong{Converged} \tab \strong{g} \tab \strong{u} \tab \strong{a} \tab \strong{b} \tab \strong{Curve} \cr
#'   3PL \tab 500 \tab none \tab 90\% \tab 0.18 \tab - \tab 0.70 \tab 0.57 \tab 0.042 \cr
#'   3PL \tab 500 \tab g \tab 100\% \tab 0.05 \tab - \tab 0.39 \tab 0.23 \tab 0.035 \cr
#'   3PL \tab 500 \tab g, a \tab 100\% \tab 0.05 \tab - \tab 0.25 \tab 0.22 \tab 0.032 \cr
#'   3PL \tab 1,000 \tab none \tab 95\% \tab 0.15 \tab - \tab 0.42 \tab 0.43 \tab 0.034 \cr
#'   3PL \tab 1,000 \tab g \tab 100\% \tab 0.05 \tab - \tab 0.26 \tab 0.18 \tab 0.025 \cr
#'   3PL \tab 1,000 \tab g, a \tab 100\% \tab 0.04 \tab - \tab 0.20 \tab 0.18 \tab 0.023 \cr
#'   3PL \tab 2,500 \tab none \tab 100\% \tab 0.12 \tab - \tab 0.23 \tab 0.37 \tab 0.019 \cr
#'   3PL \tab 2,500 \tab g \tab 100\% \tab 0.05 \tab - \tab 0.17 \tab 0.15 \tab 0.016 \cr
#'   3PL \tab 2,500 \tab g, a \tab 100\% \tab 0.04 \tab - \tab 0.16 \tab 0.15 \tab 0.016 \cr
#'   4PL \tab 500 \tab none \tab 15\% \tab 0.22 \tab 0.15 \tab > 5 \tab 0.72 \tab 0.090 \cr
#'   4PL \tab 500 \tab g, u \tab 100\% \tab 0.05 \tab 0.03 \tab 0.67 \tab 2.53 \tab 0.040 \cr
#'   4PL \tab 500 \tab g, u, a \tab 100\% \tab 0.04 \tab 0.03 \tab 0.32 \tab 0.26 \tab 0.032 \cr
#'   4PL \tab 1,000 \tab none \tab 25\% \tab 0.19 \tab 0.12 \tab > 5 \tab 0.60 \tab 0.060 \cr
#'   4PL \tab 1,000 \tab g, u \tab 100\% \tab 0.05 \tab 0.04 \tab 0.36 \tab 0.37 \tab 0.027 \cr
#'   4PL \tab 1,000 \tab g, u, a \tab 100\% \tab 0.05 \tab 0.04 \tab 0.26 \tab 0.26 \tab 0.024 \cr
#'   4PL \tab 2,500 \tab none \tab 65\% \tab 0.15 \tab 0.10 \tab 1.48 \tab 0.49 \tab 0.034 \cr
#'   4PL \tab 2,500 \tab g, u \tab 100\% \tab 0.04 \tab 0.03 \tab 0.26 \tab 0.17 \tab 0.018 \cr
#'   4PL \tab 2,500 \tab g, u, a \tab 100\% \tab 0.04 \tab 0.03 \tab 0.22 \tab 0.17 \tab 0.017
#' }
#'
#' \emph{The columns for the four parameters are root mean squared errors; the slope column is the median
#' over replications because single slopes can explode. The curve column is the typical distance between
#' the true and estimated response curves. The code is in \code{dev/itemtypes-prior-simulations.R} in the
#' GitHub repository.}
#'
#' Three things stand out:
#'
#' \itemize{
#'   \item \strong{Without priors, the lower asymptotes are poorly recovered even with 2,500 people.}
#'         Roughly 15\% to 30\% of the 3PL estimates were stuck at zero (\eqn{g < .02}) although no true
#'         value was below .12.
#'   \item \strong{The 4PL is not usable without priors at these sample sizes.} Most fits with 1,000
#'         people or fewer had not converged after 2,000 iterations.
#'   \item \strong{The response curves are recovered better than the individual parameters}, because
#'         different combinations of \eqn{a}, \eqn{b}, \eqn{g} and \eqn{u} give similar curves. This is
#'         why scores are often less affected than item parameters.
#' }
#'
#' The priors here were centred close to the true values, so this is the favourable case. When the true
#' asymptotes were all .05 but the prior stayed centred at .20 (3PL, 1,000 people), the average estimate of
#' \eqn{g} was pulled up to .15 and the slopes were overestimated by 0.24 on average. Overall recovery of
#' \eqn{g} and \eqn{b} was still no worse than without a prior. If you have reason to expect little
#' guessing, centre the prior lower or widen it.
#' }
#'
#' \subsection{After fitting with priors}{
#' Estimates with priors are posterior modes (MAP) rather than maximum likelihood estimates. The
#' likelihood-ratio test from \code{anova()} is then only approximate, so rely more on residuals, item fit,
#' and whether the results change with the prior. Priors can also be learned from the data (hierarchical
#' priors) with the \code{HYPER} keyword; see \code{\link{mirt.model}}.
#' }
#'
#' @section Right/wrong items:
#'
#' \if{html}{\figure{itemtypes-dichotomous.png}{options: width="650" style="max-width:100\%" alt="Response curves of the 2PL, 3PL and 4PL (left) and of the 5PL and complementary log-log models (right)."}}
#'
#' \subsection{Rasch and 1PL}{
#' \deqn{P(x = 1 | \theta) = \sigma(\theta + d)}{P(x = 1 | theta) = sigma(theta + d)}
#'
#' All items are equally related to the trait and differ only in how easy they are. \code{'Rasch'}
#' estimates the variance of \eqn{\theta}{theta}.
#'
#' \itemize{
#'   \item \strong{Use it when} the sample is small, when you want sum scores to carry all of the
#'         information about the trait, or when the test is built to satisfy the Rasch model.
#'   \item \strong{Properties.} The sum score is a sufficient statistic for \eqn{\theta}{theta}: with
#'         complete data, everyone with the same sum score gets the same trait estimate.
#'   \item \strong{Watch for} items that differ in discrimination. Compare with the 2PL using
#'         \code{anova()}, and check infit and outfit with \code{itemfit()}.
#'   \item \strong{\code{'1PL'} is not the same as \code{'Rasch'}.} It also fixes the slopes to 1 but
#'         leaves the variance at 1, so the common slope is not estimated. Use \code{'Rasch'}, or a
#'         \code{'2PL'} with the slopes constrained to be equal (\code{CONSTRAIN = (1-20, a1)}), unless a
#'         slope of exactly 1 is intended.
#' }
#'
#' With more than two categories \code{'Rasch'} fits the partial credit model.
#' }
#'
#' \subsection{2PL}{
#' \deqn{P(x = 1 | \theta) = \sigma(\mathbf{a}'\theta + d)}{P(x = 1 | theta) = sigma(a'theta + d)}
#'
#' \itemize{
#'   \item \strong{Use it when} items may differ in quality. It is the default for dichotomous items, and
#'         is usually the first model to try for symptom checklists, yes/no attitude items, and ability
#'         items where guessing is unlikely.
#'   \item \strong{Properties.} Items with larger slopes count for more in the score. The model is
#'         closely related to a factor analysis of dichotomous items; \code{summary()} reports the
#'         loadings.
#'   \item \strong{Watch for} very steep slopes (\eqn{a > 4}), which often mean redundant item pairs (see
#'         \code{residuals()}) or a small sample, and for negative slopes, which usually mean an item was
#'         not reverse-scored or was keyed wrongly.
#'   \item \strong{Priors} are rarely needed. With small samples or very easy or hard items,
#'         \code{lnorm, 0.2, 0.5} on the slopes helps.
#' }
#' }
#'
#' \subsection{3PL}{
#' \deqn{P(x = 1 | \theta) = g + (1 - g)\,\sigma(\mathbf{a}'\theta + d)}{P(x = 1 | theta) = g + (1 - g) sigma(a'theta + d)}
#'
#' The lower asymptote \eqn{g} is the probability of a correct answer for people with a very low trait
#' level.
#'
#' \itemize{
#'   \item \strong{Use it when} people with little knowledge can still answer correctly, as in
#'         multiple-choice ability tests. It is seldom sensible for self-report items, though a lower
#'         asymptote can also reflect ambiguous item content (Reise & Waller, 2003).
#'   \item \strong{Properties.} \eqn{g} is a floor, not a direct measure of guessing: different
#'         explanations of guessing can lead to the same model (Maris & Bechger, 2009). With a lower
#'         asymptote, \eqn{b = -d/a} is no longer the point where the probability is .5; there it is
#'         \eqn{(1 + g)/2}. The item also gives less information at low trait levels.
#'   \item \strong{Watch for} easy items. If nearly everyone is above the item's difficulty then nothing
#'         in the data shows where the floor is.
#'   \item \strong{Priors: recommended at any realistic sample size.} Use a normal prior on the logit of
#'         \code{g} centred at the chance rate, and add the slope prior with fewer than about 1,000
#'         people.
#'   \item \strong{Alternatives.} Fix \code{g} to the chance rate, using a \code{'2PL'} with
#'         \code{item_args = list(guess = .25)}, or set all of the lower asymptotes equal
#'         (\code{CONSTRAIN = (1-20, g)}), which needs far less data.
#' }
#' }
#'
#' \subsection{3PLu and 4PL}{
#' \deqn{P(x = 1 | \theta) = g + (u - g)\,\sigma(\mathbf{a}'\theta + d)}{P(x = 1 | theta) = g + (u - g) sigma(a'theta + d)}
#'
#' The upper asymptote \eqn{u} allows people with a very high trait level to give the "wrong" response.
#' \code{'3PLu'} estimates \eqn{u} only, and \code{'4PL'} estimates both \eqn{g} and \eqn{u}.
#'
#' \itemize{
#'   \item \strong{Use it when} able people make careless errors (Barton & Lord, 1981), or for clinical
#'         items that some people with severe problems will not endorse. For personality and
#'         psychopathology scales \code{'3PLu'} is often easier to justify than the 4PL.
#'   \item \strong{Properties.} An early mistake by an able person lowers their score less than under the
#'         2PL or 3PL, which is useful in adaptive testing (Rulison & Loken, 2009).
#'   \item \strong{Watch for} tests that are too hard. Few people then reach the upper asymptote, and
#'         \eqn{u} is determined by the prior.
#'   \item \strong{Priors: essential.} Use priors on both \code{g} and \code{u}, plus the slopes unless
#'         the sample is very large. Waller and Feuerstahler (2017) used Bayesian modal estimation and
#'         still found that about 5,000 people were needed for accurate item parameters, although about
#'         1,000 were enough for good trait scores.
#' }
#' }
#'
#' \subsection{5PL}{
#' \deqn{P(x = 1 | \theta) = g + (u - g)\,\sigma(a\theta + d)^S, \qquad S > 0}{P(x = 1 | theta) = g + (u - g) sigma(a theta + d)^S,  S > 0}
#'
#' With \eqn{S = 1} the curve is the 4PL. With \eqn{S > 1} it leaves the lower asymptote more abruptly than
#' it approaches the upper one, and with \eqn{S < 1} the reverse. \eqn{\log S}{log S} is estimated
#' (\code{logS}). One trait only.
#'
#' \itemize{
#'   \item \strong{Use it when} you expect lopsided curves. Items that need several steps to all succeed
#'         are expected to have \eqn{S > 1}, and items that can be solved in alternative ways
#'         \eqn{S < 1}, so \eqn{S} is sometimes read as item complexity (Samejima, 2000; Bolt & Liao,
#'         2022).
#'   \item \strong{Watch for} overlap between \eqn{S}, \eqn{g} and \eqn{u}, which all bend the ends of
#'         the curve. \code{'5PL'} estimates all three by default. For most applications fix the
#'         asymptotes, which gives a 2PL with asymmetry:
#' }
#'
#' \preformatted{
#' model <- "
#'   F = 1-20
#'   START = (1-20, g, 0), (1-20, u, 1)
#'   FIXED = (1-20, g), (1-20, u)
#'   PRIOR = (1-20, logS, norm, 0, 0.5)"
#' mod <- mirt(data, model, itemtype = '5PL')
#' }
#'
#' \itemize{
#'   \item \strong{Priors: recommended} on \code{logS}. In simulations of this model (10 items, 1,000
#'         people, 20 replications) the prior reduced the RMSE of the item parameters from 2.3 to 0.4,
#'         while the response curves improved only slightly. The \eqn{b} value is not the point where the
#'         probability is .5 unless \eqn{S = 1}.
#' }
#' }
#'
#' \subsection{CLL}{
#' \deqn{P(x = 1 | \theta) = 1 - \exp[-\exp(\theta - b)]}{P(x = 1 | theta) = 1 - exp[-exp(theta - b)]}
#'
#' The complementary log-log model is asymmetric but has only one parameter per item. The curve leaves the
#' floor slowly and reaches the top quickly. One trait only, with the variance fixed at 1 unless it is
#' freed.
#'
#' \itemize{
#'   \item \strong{Use it when} you expect some guessing but the sample is too small for a 3PL. Shim,
#'         Bonifay and Wiedermann (2022) reported acceptable recovery with samples from 30 to 500, apart
#'         from some bias at 30, and that BIC preferred it to the 3PL even when the simulated data
#'         contained guessing.
#'   \item \strong{Watch for} items that differ in discrimination, since there is no slope. At
#'         \eqn{\theta = b}{theta = b} the probability is \eqn{1 - e^{-1} = .63}{1 - exp(-1) = .63}, not
#'         .5.
#' }
#' }
#'
#' @section Multiple-choice items:
#'
#' These models use the option that was chosen rather than only whether it was correct. The data contain
#' the options as integers, and \code{key} gives the correct one for each item.
#'
#' \if{html}{\figure{itemtypes-multiple-choice.png}{options: width="650" style="max-width:100\%" alt="Option response curves for one four-option item under a nested logit model (left) and the multiple-choice model (right)."}}
#'
#' \subsection{2PLNRM, 3PLNRM, 3PLuNRM and 4PLNRM}{
#' The nested logit models (Suh & Bolt, 2010) treat answering as two stages. The probability of the correct
#' option is the usual 2PL to 4PL curve, and people who are not correct choose among the distractors
#' according to a nominal model.
#'
#' For the correct option,
#'
#' \deqn{P(x = \mathrm{key} | \theta) = P_{4PL}(\theta)}{P(x = key | theta) = P_4PL(theta)}
#'
#' and for the other options
#'
#' \deqn{\displaystyle P(x = k | \theta) = [1 - P_{4PL}(\theta)]\,
#'   \frac{\exp(ak_k \sum_f\theta_f + d_k)}{\sum_{h \ne key} \exp(ak_h \sum_f\theta_f + d_h)}}{P(x = k | theta) = [1 - P_4PL(theta)] exp(ak_k sum_f(theta_f) + d_k) / sum_(h != key) exp(ak_h sum_f(theta_f) + d_h)}
#'
#' The first distractor has \eqn{ak = d = 0}. The name says which asymptotes are estimated, as in the 2PL
#' to 4PL.
#'
#' \itemize{
#'   \item \strong{Use it when} you want to keep the usual 2PL or 3PL for the correct answer and also
#'         learn which distractors attract stronger or weaker people. The distractors can add information
#'         about people at low trait levels.
#'   \item \strong{Properties.} If the options are scored as right/wrong the model becomes exactly the
#'         2PL to 4PL, so the results are easy to compare with a standard analysis.
#'   \item \strong{Watch for} distractors that are rarely chosen. Combine them if only a handful of
#'         people chose them.
#'   \item \strong{Priors.} Treat \code{g} and \code{u} as in the 3PL and 4PL.
#' }
#' }
#'
#' \subsection{mcm}{
#' The multiple-choice model (Thissen & Steinberg, 1984) adds a hidden "don't know" group, \eqn{h = 0},
#' whose members spread their guesses over the options with probabilities \eqn{\pi_k}{pi_k}:
#'
#' \deqn{\displaystyle P(x = k | \theta) =
#'   \frac{\exp(ak_k\,\mathbf{a}'\theta + d_k) + \pi_k \exp(ak_0\,\mathbf{a}'\theta + d_0)}
#'   {\sum_{h=0}^{K}\exp(ak_h\,\mathbf{a}'\theta + d_h)},
#'   \qquad
#'   \pi_k = \frac{\exp(t_k)}{\sum_{j=1}^{K}\exp(t_j)}}{P(x = k | theta) = [exp(ak_k a'theta + d_k) + pi_k exp(ak_0 a'theta + d_0)] / sum_(h=0..K) exp(ak_h a'theta + d_h),  pi_k = exp(t_k) / sum_(j=1..K) exp(t_j)}
#'
#' For identification \eqn{ak_0 = d_0 = t_1 = 0}, and the \eqn{ak} of the keyed option is fixed to \eqn{K}.
#' Without a \code{key}, the most frequently chosen option is used; this changes the labels, not the fit.
#' \code{coef(mod, IRTpars = TRUE)} gives the original parameterization for one trait, where \eqn{a_h} and
#' \eqn{c_h} each sum to zero and \eqn{d_k = \pi_k}{d_k = pi_k}.
#'
#' \itemize{
#'   \item \strong{Use it when} you study how the options themselves behave, for example when reviewing
#'         distractors on a large testing program. Unlike the 3PL, guessing does not have to be spread
#'         evenly, and a distractor may be most popular in the middle of the trait range.
#'   \item \strong{Use something simpler when} the goal is only to score people. Garcia-Perez (2014)
#'         found that the extra information these models seem to offer over the 3PL is often an artifact,
#'         and that the \code{mcm} mainly helps when distractor popularity rises and then falls with
#'         ability.
#'   \item \strong{Watch for} the "don't know" parameters. They are informed only by people whose trait
#'         level is so low that this group dominates, so the likelihood can be flat or have several
#'         peaks. Try several starting values (\code{GenRandomPars = TRUE}) and compare the
#'         log-likelihoods.
#'   \item \strong{Priors: strongly recommended.} For items with four options, use \code{norm, 0, 1} on
#'         each \code{t}, \code{norm, 0, 2} on each \code{d}, \code{norm, 2, 1.5} on each free \code{ak},
#'         and \code{lnorm, -1.2, 0.5} on \code{a1}. With \eqn{m} options, centre \code{ak} at \eqn{m/2}
#'         and \code{a1} at \eqn{\log(1.2/m)}{log(1.2/m)}. The slope prior is lower than for other models
#'         because the slope of the correct option is \eqn{m \times a}{m x a}, not \eqn{a}.
#' }
#'
#' For a 20-item test with four options these priors are declared as follows. The \code{ak} of the keyed
#' option is fixed, and is skipped.
#'
#' \preformatted{
#' model <- "
#'   F = 1-20
#'   PRIOR = (1-20, a1, lnorm, -1.2, 0.5),
#'           (1-20, ak1, norm, 2, 1.5), (1-20, ak2, norm, 2, 1.5),
#'           (1-20, ak3, norm, 2, 1.5), (1-20, ak4, norm, 2, 1.5),
#'           (1-20, d1, norm, 0, 2), (1-20, d2, norm, 0, 2),
#'           (1-20, d3, norm, 0, 2), (1-20, d4, norm, 0, 2),
#'           (1-20, t2, norm, 0, 1), (1-20, t3, norm, 0, 1), (1-20, t4, norm, 0, 1)"
#' mod <- mirt(data, model, itemtype = 'mcm', key = key)
#' }
#'
#' In simulations with 8 four-option items and 1,000 people (8 replications), only a quarter of the fits
#' had converged after 500 iterations without priors, and priors on \code{t} and \code{d} alone did not
#' change that. With all four priors every fit converged, in about 4 seconds rather than a minute, and the
#' average error of the response curves fell from .068 to .024. The generating slopes were close to the
#' centre of the prior, so expect a smaller gain in practice.
#' }
#'
#' @section Ordered and unordered categories:
#'
#' \if{html}{\figure{itemtypes-polytomous.png}{options: width="650" style="max-width:100\%" alt="Category response curves for a graded, a generalized partial credit and a sequential item with the same slope and intercepts."}}
#'
#' \subsection{graded}{
#' \deqn{P(x \ge k | \theta) = \sigma(\mathbf{a}'\theta + d_k), \qquad
#'   P(x = k) = P(x \ge k) - P(x \ge k + 1),}{P(x >= k | theta) = sigma(a'theta + d_k),  P(x = k) = P(x >= k) - P(x >= k + 1),}
#'
#' with \eqn{P(x \ge 0) = 1}{P(x >= 0) = 1}, \eqn{P(x \ge K) = 0}{P(x >= K) = 0}, and
#' \eqn{d_1 > d_2 > \cdots > d_{K-1}}{d_1 > d_2 > ... > d_(K-1)} (Samejima, 1969).
#'
#' \itemize{
#'   \item \strong{Use it when} items have ordered categories, such as Likert or severity ratings. It is
#'         the default for items with more than two categories.
#'   \item \strong{Properties.} \eqn{b_k = -d_k/a} is where a response of \eqn{k} or higher becomes more
#'         likely than not, and these points are always in order. Merging neighbouring categories leaves
#'         the slope and the other intercepts unchanged, which is convenient when categories are sparse.
#'   \item \strong{Watch for} rarely used categories, which give extreme \eqn{d_k}. Merge them, or use a
#'         prior such as \code{norm, 0, 3} on the intercepts. About 500 people is often enough (Jiang,
#'         Wang, & Weiss, 2016).
#' }
#' }
#'
#' \subsection{grsm}{
#' \deqn{P(x \ge k | \theta) = \sigma[a(\theta + b_k + c)]}{P(x >= k | theta) = sigma[a(theta + b_k + c)]}
#'
#' The graded rating scale model (Muraki, 1990). Items in a block share the category spacing \eqn{b_k}, and
#' each item has its own slope \eqn{a} and shift \eqn{c} (0 for the first item in the block). One trait
#' only.
#'
#' \itemize{
#'   \item \strong{Use it when} a set of items uses the same response scale and there are too few people
#'         to estimate separate category parameters for each item.
#'   \item \strong{Watch for} the signs: larger \eqn{b_k} and \eqn{c} mean \emph{easier} to endorse, the
#'         opposite of the usual difficulty (\code{coef(mod, IRTpars = TRUE)} reports the usual form).
#'         Compare with \code{'graded'} to test whether the equal
#'         spacing is reasonable. Use \code{grsm.block} when different item sets use different response
#'         scales.
#' }
#' }
#'
#' \subsection{ULL}{
#'
#' \deqn{\displaystyle P(x \ge k | \theta) = \frac{\lambda_k\theta^{\eta}}{1 + \lambda_k\theta^{\eta}}, \qquad \theta > 0}{P(x >= k | theta) = lambda_k theta^eta / (1 + lambda_k theta^eta),  theta > 0}
#'
#' The unipolar log-logistic model (Lucke, 2015) is a graded model for a trait that starts at zero and has
#' no upper limit. The trait follows a log-normal distribution, and the \eqn{\lambda_k}{lambda_k} are
#' reported as logs (\code{log_lambda1}, ...). One trait only.
#'
#' \itemize{
#'   \item \strong{Use it when} zero means "none", as for addiction, some symptoms, or gambling problems,
#'         where most people are near zero and there is no meaningful "opposite" pole.
#'   \item \strong{Properties.} Since \eqn{\log\theta}{log(theta)} is normal, this is the \code{'graded'}
#'         model with \eqn{a = \eta}{a = eta}, \eqn{d_k = \log\lambda_k}{d_k = log(lambda_k)} and trait
#'         \eqn{\log\theta}{log(theta)}. The two therefore fit equally well in principle, and the choice
#'         is about how the scores should be read, not about fit.
#'   \item \strong{Watch for} skewed trait estimates. Most people are close to zero and a few are far above
#'         it, so the scores are easier to compare after taking their log. \code{coef(mod, IRTpars = TRUE)}
#'         reports \eqn{b_k = \lambda_k^{-1/\eta}}{b_k = lambda_k^(-1/eta)}, the trait level where a response of
#'         \eqn{k} or higher becomes more likely than not.
#' }
#' }
#'
#' \subsection{Partial credit: Rasch, gpcm and gpcmIRT}{
#' \deqn{\displaystyle P(x = k | \theta) =
#'   \frac{\exp(k\,\mathbf{a}'\theta + d_k)}{\sum_{h=0}^{K-1}\exp(h\,\mathbf{a}'\theta + d_h)},
#'   \qquad d_0 = 0}{P(x = k | theta) = exp(k a'theta + d_k) / sum_(h=0..K-1) exp(h a'theta + d_h),  d_0 = 0}
#'
#' Each step up in category raises the log-odds, relative to the category below, by the same slope (Muraki,
#' 1992). With slopes of 1 and a free variance this is the partial credit model (Masters, 1982), obtained
#' with \code{itemtype = 'Rasch'}. In the output the scores \eqn{0, 1, \ldots, K - 1}{0, 1, ..., K - 1}
#' appear as the fixed parameters \code{ak0}, \code{ak1}, and so on. Other scores can be given with
#' \code{gpcm_mats}.
#'
#' \code{'gpcmIRT'} is the same model for one trait in the classical form, using step difficulties:
#'
#' \deqn{\displaystyle P(x = k | \theta) \propto \exp[\sum_{j=1}^{k} a(\theta - b_j) + kc], \qquad c = 0}{P(x = k | theta) proportional to exp[sum_(j=1..k) a(theta - b_j) + kc],  c = 0}
#'
#' \itemize{
#'   \item \strong{Use it when} ordered categories represent partial credit for an answer, or as an
#'         alternative to the graded model for rating scales. The two usually fit about equally well, so
#'         the choice is mostly about interpretation.
#'   \item \strong{Properties.} \eqn{b_k} is the point where categories \eqn{k - 1} and \eqn{k} are
#'         equally likely. These points \emph{can} be out of order, which means a middle category is
#'         never the most likely one; it does not by itself mean the item is faulty. Under the partial
#'         credit model the sum score is sufficient. Unlike the graded model, merging categories changes
#'         the model for the rest.
#'   \item \strong{Watch for} unused middle categories, for the same reasons as in the graded model.
#' }
#' }
#'
#' \subsection{rsm}{
#' \deqn{\displaystyle P(x = k | \theta) \propto \exp[\sum_{j=1}^{k} (\theta - b_j) + kc]}{P(x = k | theta) proportional to exp[sum_(j=1..k) (theta - b_j) + kc]}
#'
#' The Rasch rating scale model (Andrich, 1978). Items in a block share the step difficulties \eqn{b_j},
#' and each has its own shift \eqn{c} (0 for the first item). Slopes are 1 and the variance is estimated.
#' One trait only.
#'
#' \itemize{
#'   \item \strong{Use it when} all items share one response format and you want a Rasch analysis with
#'         very few parameters.
#'   \item \strong{Watch for} the sign of \eqn{c}: larger values mean easier to endorse. Compare with
#'         \code{itemtype = 'Rasch'} to check the shared steps, and use \code{rsm.block} for separate
#'         sets of items.
#'   \item \strong{With \code{itemdesign}} (also for \code{'gpcmIRT'}) the properties of the items predict
#'         their location, as in the linear rating scale model (Fischer and Parzer, 1991). The model is
#'         \deqn{\displaystyle P(x = k | \theta) \propto \exp[\sum_{j=1}^{k} a(\theta - (b_j - \bar{b})) + k\,\mathbf{x}'\beta]}{P(x = k | theta) proportional to exp[sum_(j=1..k) a(theta - (b_j - mean(b))) + k x'beta]}
#'         so only the distances between the \eqn{b_j} matter, and \eqn{b_1} is fixed to 0. The step
#'         difficulties of an item are \eqn{b_j - \bar{b} - \mathbf{x}'\beta / a}{b_j - mean(b) - x'beta / a}.
#'         Items that are not in the design have their own \eqn{c} in place of
#'         \eqn{\mathbf{x}'\beta}{x'beta}.
#' }
#' }
#'
#' \subsection{nominal}{
#' \deqn{\displaystyle P(x = k | \theta) =
#'   \frac{\exp(ak_k\,\mathbf{a}'\theta + d_k)}{\sum_{h=0}^{K-1}\exp(ak_h\,\mathbf{a}'\theta + d_h)}}{P(x = k | theta) = exp(ak_k a'theta + d_k) / sum_(h=0..K-1) exp(ak_h a'theta + d_h)}
#'
#' Here the category scores \eqn{ak_k} are estimated rather than fixed (Bock, 1972; Thissen, Cai, & Bock,
#' 2010). For identification \eqn{ak_0 = 0}, \eqn{ak_{K-1} = K - 1}{ak_(K-1) = K - 1} and \eqn{d_0 = 0}.
#'
#' \itemize{
#'   \item \strong{Use it when} the categories have no known order (e.g., reasons, strategies), or to
#'         \emph{check} an assumed order. If the \eqn{ak_k} increase with \eqn{k} then the order is
#'         supported. If they are also close to \eqn{0, 1, \ldots, K - 1}{0, 1, ..., K - 1} then the
#'         simpler \code{'gpcm'} will do.
#'   \item \strong{Watch for} the first and last categories, which set the scale. If they are related to
#'         the trait in nearly the same way, the other \eqn{ak} values become very large (beyond about
#'         10) and estimation is unstable. Recode the item so that the categories you expect to be lowest
#'         and highest come first and last.
#'   \item \strong{Sample size.} Error in the estimates grows with the number of categories and is larger
#'         for highly discriminating items and skewed trait distributions, while adding items helps
#'         little (DeMars, 2003).
#'   \item \strong{Priors} are not needed when every category is well used. For sparse categories use
#'         \code{norm, 0, 2} on the \eqn{d_k}.
#' }
#' }
#'
#' \subsection{sequential, Tutz and gsequential}{
#' With \eqn{F} the logistic function, the probability of passing step \eqn{j}, given that it was reached,
#' is \eqn{F(z_j)}, where \eqn{z_j = \mathbf{a}'\theta + d_j}{z_j = a'theta + d_j}. The response is the
#' number of steps passed:
#'
#' \deqn{\displaystyle P(x = k | \theta) = [1 - F(z_{k+1})]\prod_{j=1}^{k} F(z_j),}{P(x = k | theta) = [1 - F(z_(k+1))] prod_(j=1..k) F(z_j),}
#'
#' where the first term is dropped for the highest category (Tutz, 1990). \code{'Tutz'} is the Rasch
#' version, and \code{'gsequential'} gives each step its own slopes,
#' \eqn{z_j = \mathbf{a}_j'\theta + d_j}{z_j = a_j'theta + d_j}, labelled \code{a1_1}, \code{a1_2}, and so
#' on. These are also known as continuation ratio models.
#'
#' \itemize{
#'   \item \strong{Use it when} a category can only be reached by passing the ones below it, such as
#'         multi-step problems, repeated attempts at a task, or stages of development. For ordinary
#'         rating scales, where people pick a category directly, prefer the graded or partial credit
#'         models.
#'   \item \strong{Properties.} \eqn{b_j = -d_j/a_j} is the difficulty of step \eqn{j} \emph{for the
#'         people who reached it}, so the steps need not be in order. Reversing the category order gives
#'         a different model.
#'   \item \strong{Options} (in \code{item_args}). \code{link} can be \code{'logit'}, \code{'probit'} or
#'         \code{'cloglog'}; the forward \code{'cloglog'} version equals a graded model with that link
#'         (Laara & Matthews, 1985). \code{direction = 'backward'} defines the steps from the top
#'         instead,
#'         \eqn{P(x = k) = F(z_k)\prod_{j>k}[1 - F(z_j)]}{P(x = k) = F(z_k) prod_(j > k) [1 - F(z_j)]}
#'         with \eqn{F(z_0) = 1}.
#'   \item \strong{Watch for} the later steps, which are estimated only from people who reached them.
#'         This matters most for \code{'gsequential'}; \code{lnorm, 0.2, 0.5} on the step slopes is a
#'         sensible safeguard.
#' }
#' }
#'
#' @section Items that need several traits at once:
#'
#' In the models above a high level on one trait makes up for a low level on another. In the models here it
#' does not, or only partly.
#'
#' \subsection{PC1PL, PC2PL and PC3PL}{
#' \deqn{\displaystyle P(x = 1 | \theta) = g + (1 - g)\prod_{f} \sigma(a_f\theta_f + d_f)}{P(x = 1 | theta) = g + (1 - g) prod_f sigma(a_f theta_f + d_f)}
#'
#' The product includes only the traits that \code{mirt.model()} assigns to the item. \code{'PC1PL'} fixes
#' the slopes to 1 and estimates the variances, \code{'PC2PL'} estimates the slopes, and \code{'PC3PL'}
#' adds a lower asymptote. Equal slopes across items give the multicomponent model of Whitely (1980).
#'
#' \itemize{
#'   \item \strong{Use it when} each item needs several distinct skills that must \emph{all} succeed,
#'         such as reading a word problem and then solving the equation.
#'   \item \strong{Properties.} The probability can never exceed that of the weakest component. An item
#'         that measures one trait only is an ordinary 2PL.
#'   \item \strong{Watch for} poor separation of the components. Each trait needs some items that measure
#'         it alone. Recovery gets worse as the traits become more correlated (Bolt & Lall, 2003;
#'         Chalmers & Flora, 2014). Babcock (2011) suggested at least six single-trait items per
#'         dimension and as many as 4,000 people.
#'   \item \strong{Priors.} \code{lnorm, 0.2, 0.5} on the slopes also prevents components from changing
#'         direction. For \code{'PC3PL'} treat \code{g} as in the 3PL.
#' }
#' }
#'
#' \subsection{PCgraded}{
#' \deqn{\displaystyle P(x \ge k | \theta) = \prod_f \sigma(a_f\theta_f + d_{kf})}{P(x >= k | theta) = prod_f sigma(a_f theta_f + d_kf)}
#'
#' The graded version of the model above (Chalmers, 2020), which equals \code{'PC2PL'} for two categories.
#' To keep the intercepts in order they are estimated as a first value and logged decreases, so \code{d1_1}
#' is \eqn{d_{11}}{d_11} and \code{log.d2_1} is \eqn{\log(d_{11} - d_{21})}{log(d_11 - d_21)}, where the
#' last number is the trait. The advice for the dichotomous version applies, with greater need for data
#' because every trait has its own set of intercepts.
#' }
#'
#' @section Unfolding (ideal point) items:
#'
#' In the models so far, more of the trait always means a higher expected response. In unfolding models
#' people endorse an item when it is \emph{close} to their own position and reject it when it is too far in
#' either direction. Consider the statement "Capital punishment is sometimes justified": both strong
#' supporters and strong opponents may disagree.
#'
#' \if{html}{\figure{itemtypes-unfolding.png}{options: width="650" style="max-width:100\%" alt="Response curves of the ideal and hyperbolic cosine models (left) and category curves of a generalized graded unfolding item (right)."}}
#'
#' \strong{For all unfolding models:}
#'
#' \itemize{
#'   \item \strong{Use them when} items express moderate positions, as in attitude, value, preference,
#'         vocational interest or some personality scales. Middle-of-the-road items often look poor in a
#'         graded model (low or near-zero slopes) but fit an unfolding model well.
#'   \item \strong{Direction is arbitrary.} Flipping the whole trait gives the same fit, so check that
#'         the estimated locations run in the direction you expect, and set starting values for a few
#'         locations if they do not.
#'   \item \strong{Factor analysis and item-total correlations mislead here}, since a middle item is
#'         unrelated to the total.
#'   \item \strong{Local solutions are common.} Refit from different starting values and compare
#'         log-likelihoods.
#' }
#'
#' \subsection{ideal}{
#' \deqn{\displaystyle P(x = 1 | \theta) = \exp[-\frac{1}{2}(\mathbf{a}'\theta + d)^2], \qquad d \le 0}{P(x = 1 | theta) = exp[-(a'theta + d)^2 / 2],  d <= 0}
#'
#' Dichotomous items only (Maydeu-Olivares, Hernandez, & McDonald, 2006).
#'
#' \itemize{
#'   \item \strong{Properties.} For one trait the curve peaks at \eqn{\theta = -d/a}{theta = -d/a} and is
#'         narrower for larger \eqn{|a|}. Because \eqn{d \le 0}{d <= 0}, the sign of \eqn{a} tells you on
#'         which side of zero the item is located. The peak is always 1.
#'   \item \strong{Watch for} that last property: the model says everyone located exactly at the item
#'         endorses it. If that is too strong use \code{'ggum'} or the models below.
#' }
#' }
#'
#' \subsection{ggum}{
#' The generalized graded unfolding model (Roberts, Donoghue, & Laughlin, 2000) for dichotomous or ordered
#' categories, extended to several traits. With distance
#' \eqn{\rho = \sqrt{\sum_f a_f^2(\theta_f - b_f)^2}}{rho = sqrt(sum_f a_f^2 (theta_f - b_f)^2)},
#' \eqn{M = 2K - 1}, and \eqn{T_k = \sum_f a_f\sum_{j=1}^{k}t_j}{T_k = sum_f a_f (t_1 + ... + t_k)},
#'
#' \deqn{\displaystyle P(x = k | \theta) =
#'   \frac{\exp(k\rho + T_k) + \exp[(M - k)\rho + T_k]}
#'   {\sum_{h=0}^{K-1}\left[\exp(h\rho + T_h) + \exp[(M - h)\rho + T_h]\right]}}{P(x = k | theta) = [exp(k rho + T_k) + exp((M - k) rho + T_k)] / sum_(h=0..K-1) [exp(h rho + T_h) + exp((M - h) rho + T_h)]}
#'
#' \itemize{
#'   \item \strong{Properties.} \eqn{b} is the location of the item, where the highest category is most
#'         likely if the thresholds \eqn{t} are positive, and \eqn{a > 0}. The \eqn{t} here have the
#'         opposite sign to the \eqn{\tau}{tau} of Roberts et al.
#'   \item \strong{Use it as} the default unfolding model for rating scales.
#'   \item \strong{Watch for} items at the extremes of the trait. Only one side of their curve is
#'         visible, so the location and the thresholds can trade off against each other, particularly for
#'         dichotomous items.
#'   \item \strong{Priors: recommended for dichotomous or extreme items} (Roberts & Thompson, 2011).
#'         Start with \code{lnorm, 0.2, 0.5} on \code{a1} and \code{norm, 0, 2} on \code{b1}. With
#'         well-placed four-category items and 750 people, estimates with and without priors were nearly
#'         identical in a small simulation.
#' }
#' }
#'
#' \subsection{hcm, alm, sslm, paralla and their generalized versions}{
#' This family (Luo, 2001) shares one structure and differs in the function \eqn{\psi}{psi}. For step
#' \eqn{k = 1, \ldots, K-1}{k = 1, ..., K-1},
#'
#' \deqn{\displaystyle p_k = \frac{\psi(\rho_k)}{\psi(\rho_k) + \psi(\mathbf{a}'\theta + d)}, \qquad q_k = 1 - p_k, \qquad
#'   P(x = k | \theta) \propto \prod_{j \le k} p_j \prod_{j > k} q_j ,}{p_k = psi(rho_k) / [psi(rho_k) + psi(a'theta + d)],  q_k = 1 - p_k,  P(x = k | theta) proportional to prod_(j <= k) p_j prod_(j > k) q_j,}
#'
#' where the products are divided by their sum over the categories. The \eqn{\rho_k}{rho_k} are estimated
#' as logs (\code{log_rho1}, ...) to keep them positive.
#'
#' \tabular{lll}{
#'   \strong{Itemtype} \tab \strong{Model} \tab \eqn{\psi(x)}{psi(x)} \cr
#'   \code{'hcm'}, \code{'ghcm'} \tab Hyperbolic cosine (Andrich & Luo, 1993) \tab \eqn{\cosh(x)}{cosh(x)} \cr
#'   \code{'alm'}, \code{'galm'} \tab Absolute logistic (Luo & Andrich, 2005) \tab \eqn{\exp(|x|)}{exp(|x|)} \cr
#'   \code{'sslm'}, \code{'gsslm'} \tab Simple squared logistic (Andrich, 1988) \tab \eqn{\exp(x^2)}{exp(x^2)} \cr
#'   \code{'paralla'}, \code{'gparalla'} \tab Parallelogram analysis (Hoijtink, 1990) \tab \eqn{x^2}
#' }
#'
#' The versions starting with \code{g} estimate the slopes; the others fix them to 1.
#'
#' \itemize{
#'   \item \strong{Properties.} For a dichotomous item, \eqn{\rho}{rho} is half the width of the region
#'         where endorsement is more likely than not: the probability is .5 where
#'         \eqn{|\mathbf{a}'\theta + d| = \rho}{|a'theta + d| = rho}. This makes \eqn{\rho}{rho} a useful
#'         description of how broadly acceptable a statement is.
#'   \item \strong{Choosing among them.} They have the same number of parameters, so compare them with
#'         AIC or BIC. \code{'alm'} has a sharp peak and \code{'paralla'} always reaches 1 at the item
#'         location. \code{'hcm'} is smooth and a reasonable default.
#'   \item \strong{Watch for} the versions without \code{g}: they fix both the slopes and the trait
#'         variance to 1. Free the variance if a common but unknown slope is intended.
#' }
#' }
#'
#' @section Flexible curve shapes:
#'
#' Use these to look at the shape of a curve without assuming it is logistic, for example to check a 2PL
#' item that fits badly. They are for one trait, need more data than the 2PL (as a rough guide, 1,000 or
#' more people), and are best applied to selected items while the rest use a standard model.
#'
#' \subsection{monopoly}{
#' \deqn{\displaystyle P(x = k | \theta) \propto \exp[\sum_{j=1}^{k}\xi_j + k\,m(\theta)], \qquad
#'   m(\theta) = \int_0^\theta e^{\omega}\prod_{r=1}^{R}[1 - 2\alpha_r s + (\alpha_r^2 + e^{\tau_r})s^2]\,ds}{P(x = k | theta) proportional to exp[sum_(j=1..k) xi_j + k m(theta)],  m(theta) = integral from 0 to theta of exp(omega) prod_(r=1..R) [1 - 2 alpha_r s + (alpha_r^2 + exp(tau_r)) s^2] ds}
#'
#' A partial credit model in which the straight line \eqn{a\theta}{a theta} is replaced by a polynomial
#' that can only increase (Falk & Cai, 2016). \code{monopoly.k} sets \eqn{R}, giving degree \eqn{2R + 1};
#' the default is 1 (cubic).
#'
#' \itemize{
#'   \item \strong{Use it when} the curve should increase but may have a plateau or bend, for dichotomous
#'         or ordered items.
#'   \item \strong{Watch for} unnecessary flexibility. Keep \eqn{R} small, and choose it by AIC or BIC.
#'         The parameters have no simple interpretation, so read the plots.
#'   \item \strong{Priors.} The \eqn{\alpha}{alpha} and \eqn{\tau}{tau} parameters are weakly determined
#'         when the curve is close to logistic (\eqn{\alpha = 0}{alpha = 0} with
#'         \eqn{\tau \to -\infty}{tau -> -Inf} gives the straight line), so mild normal priors on them
#'         are reasonable.
#' }
#' }
#'
#' \subsection{spline and monospline}{
#' \deqn{P(x = 1 | \theta) = \sigma[\eta_1 X_1(\theta) + \cdots + \eta_n X_n(\theta)]}{P(x = 1 | theta) = sigma[eta_1 X_1(theta) + ... + eta_n X_n(theta)]}
#'
#' where the \eqn{X} are spline basis functions, set up with \code{spline_args}. Dichotomous items only.
#' \code{'spline'} uses B-splines (or natural splines) and may go up and down. \code{'monospline'} uses
#' I-splines with positive coefficients (Ramsay & Winsberg, 1991), so it can only increase; it needs
#' \code{intercept = TRUE}.
#'
#' \itemize{
#'   \item \strong{Use \code{'spline'} when} you want to see whether a curve is monotone at all, for
#'         example for a flawed ability item or a possible unfolding item. \strong{Use
#'         \code{'monospline'}} when a decreasing curve would not make sense.
#'   \item \strong{Watch for} the ends of the scale, where few people are and the curve is mostly noise.
#'         With several \code{'spline'} items the trait is only defined by the remaining items, so keep a
#'         good number of standard items as anchors.
#' }
#' }
#'
#' @section Repeated trials and counts:
#'
#' \subsection{btm and btmspline}{
#' \deqn{\displaystyle P(x = k | \theta) = \binom{n}{k}\,p^k(1 - p)^{n - k}, \qquad p = \sigma(\mathbf{a}'\theta + d)}{P(x = k | theta) = choose(n, k) p^k (1 - p)^(n - k),  p = sigma(a'theta + d)}
#'
#' The binomial trials model (Spray, 1990) for the number of successes in \eqn{n} attempts.
#' \code{'btmspline'} replaces the straight line by a spline for one trait.
#'
#' \itemize{
#'   \item \strong{Use it when} the same task is repeated a fixed number of times, such as 10 basketball
#'         free throws, or when a set of interchangeable 0/1 items is only available as a total.
#'   \item \strong{Properties.} With \eqn{n = 1} this is the 2PL. There are only two parameters however
#'         large \eqn{n} is, far fewer than a graded model for the same scores.
#'   \item \strong{Watch for} practice, fatigue, or tasks of unequal difficulty, which break the
#'         assumption that attempts are independent and equally hard. \eqn{n} is taken as the largest
#'         observed count; if nobody reached the maximum, declare it with
#'         \code{technical = list(customK = ...)}, using \eqn{n + 1} for each item.
#' }
#' }
#'
#' \subsection{ibm}{
#' \deqn{\displaystyle P(x = k | \theta) = \binom{k + r - 1}{k}\,p^r(1 - p)^k, \qquad p = \sigma(\mathbf{a}'\theta + d)}{P(x = k | theta) = choose(k + r - 1, k) p^r (1 - p)^k,  p = sigma(a'theta + d)}
#'
#' The inverse binomial model (Spray, 1990) for the number of \emph{failures} before the \eqn{r}-th
#' success. \eqn{r} is given for each item, such as \code{item_args = list(item1 = list(size = 5))}.
#'
#' \itemize{
#'   \item \strong{Use it when} people keep trying until they reach a set number of successes.
#'   \item \strong{Watch for} the direction, as higher trait levels mean \emph{fewer} failures. If you
#'         recorded the number of attempts, subtract \eqn{r}. Counts above \code{cap} (100 by default)
#'         are treated as "at least this many", which also suits designs that stop after a maximum number
#'         of failures. Use \code{cap = Inf} to use every count as is.
#' }
#' }
#'
#' \subsection{poisson, rpcm, negbin and cmp}{
#' For counts without a fixed maximum, the expected count grows exponentially with the trait,
#'
#' \deqn{\log\mu(\theta) = \mathbf{a}'\theta + d .}{log(mu(theta)) = a'theta + d.}
#'
#' \describe{
#'   \item{\code{'rpcm'}}{Rasch Poisson counts (Rasch, 1960). The slopes are 1 and the variance of the trait is
#'     estimated. The variance of the count given \eqn{\theta}{theta} equals its mean, \eqn{\mu}{mu}}
#'   \item{\code{'poisson'}}{Poisson with free slopes. The variance is also \eqn{\mu}{mu}}
#'   \item{\code{'negbin'}}{Negative binomial (Hung, 2012). The variance is
#'     \eqn{\mu + \alpha\mu^2}{mu + alpha mu^2}, with \eqn{\alpha \ge 0}{alpha >= 0}}
#'   \item{\code{'cmp'}}{Conway-Maxwell-Poisson (Huang, 2017; Forthmann, Guhne, & Doebler, 2020; Beisemann, 2022).
#'     The variance is larger than \eqn{\mu}{mu} if \eqn{\nu < 1}{nu < 1}, and smaller if \eqn{\nu > 1}{nu > 1}}
#' }
#'
#' For \code{'cmp'},
#' \eqn{P(x = k) = \lambda^k / [(k!)^{\nu} Z(\lambda, \nu)]}{P(x = k) = lambda^k / [(k!)^nu Z(lambda, nu)]},
#' with \eqn{\lambda}{lambda} chosen to give mean \eqn{\mu}{mu}, and \code{log_nu} is estimated.
#'
#' \itemize{
#'   \item \strong{Use them when} the response is a number of things produced in a set time, such as
#'         words read, ideas generated, symbols processed or errors made.
#'   \item \strong{Choosing among them.} The Poisson assumes that the variance equals the mean, which
#'         real data often violate. If the counts vary more than that, the Poisson makes scores look more
#'         precise than they are. Fit \code{'poisson'} and \code{'negbin'}, and compare them. The
#'         \code{'cmp'} is slower, but is the only one that handles counts that vary \emph{less} than the
#'         Poisson.
#'   \item \strong{Properties.} Under \code{'rpcm'} the total count is sufficient for
#'         \eqn{\theta}{theta}. A slope of \eqn{a} means that one unit of the trait multiplies the
#'         expected count by \eqn{e^a}, so slopes are typically smaller than in a 2PL.
#'   \item \strong{Watch for} many zeros (a sign of a separate process), and for tasks with an effective
#'         ceiling, where \code{'btm'} may be more suitable. Item plots and information treat counts
#'         above the largest one observed as a single category; use
#'         \code{technical = list(customK = ...)} to include more.
#' }
#' }
#'
#' @section Continuous responses:
#'
#' \subsection{crm}{
#' Responses in an open interval \eqn{(L, U)} are transformed to
#' \eqn{y = \log[(x - L)/(U - x)]}{y = log((x - L)/(U - x))}, which is normal given the trait (Samejima,
#' 1973; Wang & Zeng, 1998):
#'
#' \deqn{\displaystyle f(y | \theta) = \frac{a}{\alpha\sqrt{2\pi}}
#'   \exp\left[-\frac{a^2}{2}\left(\theta - b - \frac{y}{\alpha}\right)^2\right],
#'   \qquad\mathrm{so}\qquad y | \theta \sim N[\alpha(\theta - b),\ (\alpha/a)^2]}{f(y | theta) = a / [alpha sqrt(2 pi)] exp[-a^2/2 (theta - b - y/alpha)^2],  so  y | theta ~ N[alpha(theta - b), (alpha/a)^2]}
#'
#' \itemize{
#'   \item \strong{Use it when} people respond on a slider or visual analogue scale. It avoids having to
#'         cut the responses into arbitrary categories.
#'   \item \strong{Properties.} \eqn{a} is the discrimination, \eqn{b} the difficulty, and
#'         \eqn{\alpha}{alpha} the scale of the item. The information is the constant \eqn{a^2}, so the
#'         item is equally precise everywhere on the trait.
#'   \item \strong{Watch for} responses at the very ends, which are not allowed because their logit is
#'         infinite. Setting \code{squeeze = TRUE} moves them slightly inwards (Smithson & Verkuilen,
#'         2006), but if many people choose the ends, or the same few round numbers, consider a graded
#'         model for grouped responses instead.
#'   \item \strong{Set the limits} with, for example,
#'         \code{item_args = list(item1 = list(bounds = c(0, 100)))}. The default is 0 to 1.
#'   \item \strong{Limits.} One trait, with \code{method = 'EM'} or \code{'MHRM'}, or \code{mixedmirt()}.
#'         With \code{'MHRM'} use \code{SE.type = 'FMHRM'}, as the default can give standard errors that
#'         are off after a short run. Item fit, \code{M2()}, \code{residuals()}, and the DIF functions
#'         are not available for these items.
#' }
#' }
#'
#' @section Other models:
#'
#' \itemize{
#'   \item \strong{Latent classes.} \code{'lca'} items, for discrete latent variables, are fitted with
#'         \code{\link{mdirt}}.
#'   \item \strong{Your own model.} \code{\link{createItem}} defines new itemtypes (see the examples
#'         there).
#' }
#'
#' @name itemtypes
#' @title Guide to the item types in mirt
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso \code{\link{mirt}}, \code{\link{mirt.model}} for the prior distribution syntax,
#'   \code{\link{itemplot}} to plot the response curves of a fitted model, \code{\link{simdata}} to simulate
#'   responses from these models, \code{\link{mdirt}} for discrete latent variables, and
#'   \code{\link{createItem}} for defining new itemtypes
#' @references
#'
#' Andrich, D. (1978). A rating scale formulation for ordered response categories. \emph{Psychometrika,
#' 43}, 561-573.
#'
#' Andrich, D. (1988). The application of an unfolding model of the PIRT type to the measurement of
#' attitude. \emph{Applied Psychological Measurement, 12}, 33-51.
#'
#' Andrich, D., & Luo, G. (1993). A hyperbolic cosine latent trait model for unfolding dichotomous
#' single-stimulus responses. \emph{Applied Psychological Measurement, 17}, 253-276.
#'
#' Babcock, B. (2011). Estimating a noncompensatory IRT model using Metropolis within Gibbs sampling.
#' \emph{Applied Psychological Measurement, 35}, 317-329.
#'
#' Barton, M. A., & Lord, F. M. (1981). \emph{An upper asymptote for the three-parameter logistic
#' item-response model} (Research Report RR-81-20). Educational Testing Service.
#'
#' Beisemann, M. (2022). A flexible approach to modelling over-, under- and equidispersed count data in
#' IRT: The two-parameter Conway-Maxwell-Poisson model. \emph{British Journal of Mathematical and
#' Statistical Psychology, 75}, 411-443.
#'
#' Bock, R. D. (1972). Estimating item parameters and latent ability when responses are scored in two or
#' more nominal categories. \emph{Psychometrika, 37}, 29-51.
#'
#' Bolt, D. M., & Lall, V. F. (2003). Estimation of compensatory and noncompensatory multidimensional item
#' response models using Markov chain Monte Carlo. \emph{Applied Psychological Measurement, 27}, 395-414.
#'
#' Bolt, D. M., & Liao, X. (2022). Item complexity: A neglected psychometric feature of test items?
#' \emph{Psychometrika, 87}, 1195-1213.
#'
#' Chalmers, R. P. (2020). Partially and fully noncompensatory response models for dichotomous and
#' polytomous items. \emph{Applied Psychological Measurement, 44}, 415-430.
#'
#' Chalmers, R. P., & Flora, D. B. (2014). Maximum-likelihood estimation of noncompensatory IRT models with
#' the MH-RM algorithm. \emph{Applied Psychological Measurement, 38}, 339-358.
#'
#' DeMars, C. E. (2003). Sample size and the recovery of nominal response model item parameters.
#' \emph{Applied Psychological Measurement, 27}, 275-288.
#'
#' Falk, C. F., & Cai, L. (2016). Maximum marginal likelihood estimation of a monotonic polynomial
#' generalized partial credit model with applications to multiple group analysis. \emph{Psychometrika, 81},
#' 434-460.
#'
#' Fischer, G. H., & Parzer, P. (1991). An extension of the rating scale model with an application to the
#' measurement of change. \emph{Psychometrika, 56}, 637-651.
#'
#' Forthmann, B., Guhne, D., & Doebler, P. (2020). Revisiting dispersion in count data item response theory
#' models: The Conway-Maxwell-Poisson counts model. \emph{British Journal of Mathematical and Statistical
#' Psychology, 73}(S1), 32-50.
#'
#' Garcia-Perez, M. A. (2014). Multiple-choice tests: Polytomous IRT models misestimate item information.
#' \emph{The Spanish Journal of Psychology, 17}, E88.
#'
#' Hoijtink, H. (1990). \emph{PARELLA: Measurement of latent traits by proximity items}. University of
#' Groningen.
#'
#' Huang, A. (2017). Mean-parametrized Conway-Maxwell-Poisson regression models for dispersed counts.
#' \emph{Statistical Modelling, 17}, 359-380.
#'
#' Hung, L.-F. (2012). A negative binomial regression model for accuracy tests. \emph{Applied Psychological
#' Measurement, 36}, 88-103.
#'
#' Jiang, S., Wang, C., & Weiss, D. J. (2016). Sample size requirements for estimation of item parameters
#' in the multidimensional graded response model. \emph{Frontiers in Psychology, 7}, 109.
#'
#' Laara, E., & Matthews, J. N. S. (1985). The equivalence of two models for ordinal data.
#' \emph{Biometrika, 72}, 206-207.
#'
#' Lucke, J. F. (2015). Unipolar item response models. In S. P. Reise & D. A. Revicki (Eds.),
#' \emph{Handbook of item response theory modeling} (pp. 272-284). Routledge.
#'
#' Luo, G. (2001). A class of probabilistic unfolding models for polytomous responses. \emph{Journal of
#' Mathematical Psychology, 45}, 224-248.
#'
#' Luo, G., & Andrich, D. (2005). Information functions for the general dichotomous unfolding model. In S.
#' Alagumalai, D. D. Curtis, & N. Hungi (Eds.), \emph{Applied Rasch measurement: A book of exemplars}.
#' Springer.
#'
#' Maris, G., & Bechger, T. (2009). On interpreting the model parameters for the three parameter logistic
#' model. \emph{Measurement, 7}, 75-88.
#'
#' Masters, G. N. (1982). A Rasch model for partial credit scoring. \emph{Psychometrika, 47}, 149-174.
#'
#' Maydeu-Olivares, A., Hernandez, A., & McDonald, R. P. (2006). A multidimensional ideal point item
#' response theory model for binary data. \emph{Multivariate Behavioral Research, 41}, 445-471.
#'
#' Muraki, E. (1990). Fitting a polytomous item response model to Likert-type data. \emph{Applied
#' Psychological Measurement, 14}, 59-71.
#'
#' Muraki, E. (1992). A generalized partial credit model: Application of an EM algorithm. \emph{Applied
#' Psychological Measurement, 16}, 159-176.
#'
#' Ramsay, J. O., & Winsberg, S. (1991). Maximum marginal likelihood estimation for semiparametric item
#' analysis. \emph{Psychometrika, 56}, 365-379.
#'
#' Rasch, G. (1960). \emph{Probabilistic models for some intelligence and attainment tests}. Danish
#' Institute for Educational Research.
#'
#' Reise, S. P., & Waller, N. G. (2003). How many IRT parameters does it take to model psychopathology
#' items? \emph{Psychological Methods, 8}, 164-184.
#'
#' Roberts, J. S., Donoghue, J. R., & Laughlin, J. E. (2000). A general item response theory model for
#' unfolding unidimensional polytomous responses. \emph{Applied Psychological Measurement, 24}, 3-32.
#'
#' Roberts, J. S., & Thompson, V. M. (2011). Marginal maximum a posteriori item parameter estimation for
#' the generalized graded unfolding model. \emph{Applied Psychological Measurement, 35}, 259-279.
#'
#' Rulison, K. L., & Loken, E. (2009). I've fallen and I can't get up: Can high-ability students recover
#' from early mistakes in CAT? \emph{Applied Psychological Measurement, 33}, 83-101.
#'
#' Samejima, F. (1969). Estimation of latent ability using a response pattern of graded scores.
#' \emph{Psychometrika Monograph Supplement, 34}.
#'
#' Samejima, F. (1973). Homogeneous case of the continuous response model. \emph{Psychometrika, 38},
#' 203-219.
#'
#' Samejima, F. (2000). Logistic positive exponent family of models: Virtue of asymmetric item
#' characteristic curves. \emph{Psychometrika, 65}, 319-335.
#'
#' Shim, H., Bonifay, W., & Wiedermann, W. (2022). Parsimonious asymmetric item response theory modeling
#' with the complementary log-log link. \emph{Behavior Research Methods, 55}, 200-219.
#'
#' Smithson, M., & Verkuilen, J. (2006). A better lemon squeezer? Maximum-likelihood regression with
#' beta-distributed dependent variables. \emph{Psychological Methods, 11}, 54-71.
#'
#' Spray, J. A. (1990). One-parameter item response theory models for psychomotor tests involving repeated,
#' independent attempts. \emph{Research Quarterly for Exercise and Sport, 61}, 162-168.
#'
#' Suh, Y., & Bolt, D. M. (2010). Nested logit models for multiple-choice item response data.
#' \emph{Psychometrika, 75}, 454-473.
#'
#' Thissen, D., Cai, L., & Bock, R. D. (2010). The nominal categories item response model. In M. L. Nering
#' & R. Ostini (Eds.), \emph{Handbook of polytomous item response theory models} (pp. 43-75). Routledge.
#'
#' Thissen, D., & Steinberg, L. (1984). A response model for multiple choice items. \emph{Psychometrika,
#' 49}, 501-519.
#'
#' Tutz, G. (1990). Sequential item response models with an ordered response. \emph{British Journal of
#' Mathematical and Statistical Psychology, 43}, 39-55.
#'
#' Waller, N. G., & Feuerstahler, L. (2017). Bayesian modal estimation of the four-parameter item response
#' model in real, realistic, and idealized data sets. \emph{Multivariate Behavioral Research, 52}, 350-370.
#'
#' Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous response model using an EM
#' algorithm. \emph{Applied Psychological Measurement, 22}, 333-344.
#'
#' Whitely, S. E. (1980). Multicomponent latent trait models for ability tests. \emph{Psychometrika, 45},
#' 479-494.
#'
#' @keywords models
#' @examples
#'
#' \donttest{
#'
#' # prior distributions for a 3PL model: five-option items, so g is centred at .20
#' dat <- expand.table(LSAT7)
#' model <- "
#'   F = 1-5
#'   PRIOR = (1-5, a1, lnorm, 0.2, 0.5),
#'           (1-5, g, norm, -1.4, 0.5)"
#' mod3PL <- mirt(dat, model, itemtype = '3PL')
#' coef(mod3PL, simplify = TRUE)
#' plot(mod3PL, type = 'trace')
#'
#' # mixing itemtypes: guessing for the first item only
#' model <- "
#'   F = 1-5
#'   PRIOR = (1, g, norm, -1.4, 0.5)"
#' mixed <- mirt(dat, model, itemtype = c('3PL', rep('2PL', 4)))
#' coef(mixed, simplify = TRUE)
#'
#' # two models for ordered categories; these are not nested, so compare the AIC and BIC
#' graded <- mirt(Science, 1, itemtype = 'graded')
#' gpcm <- mirt(Science, 1, itemtype = 'gpcm')
#' anova(graded, gpcm)
#' itemplot(graded, 1)
#' itemplot(gpcm, 1)
#'
#' # is the assumed category order supported? The ak values should increase
#' nominal <- mirt(Science, 1, itemtype = 'nominal')
#' coef(nominal)[1:4]
#'
#' }
NULL
