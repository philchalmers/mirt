#' Fit unidimensional and multidimensional item response theory (IRT) models
#'
#' \code{mirt} fits IRT models to dichotomous, polytomous, and other types of item
#' response data, using one or more latent traits. It estimates properties of the items, such as
#' how difficult they are and how strongly they relate to the latent trait(s). The fitted
#' model can then be used to evaluate the items and test, and to score people.
#'
#' For most analyses only the first few inputs are needed: the response \code{data}, the
#' \code{model} (e.g., the number of latent traits), and the \code{itemtype}, which determines
#' the type of IRT model used for each item. For example, \code{mirt(data, 1)} fits a model with one
#' latent trait, using a 2PL model for dichotomous items and a graded response model for
#' polytomous items. Use \code{SE = TRUE} if standard errors, confidence intervals, or Wald
#' tests are required.
#'
#' Related functions are available for more specialized models:
#'
#' \itemize{
#'   \item \code{\link{multipleGroup}} for comparing groups of people, such as when testing for
#'     differential item functioning
#'   \item \code{\link{bfactor}} for bifactor and two-tier models, where groups of items
#'     share something in addition to the main trait(s)
#'   \item \code{\link{mixedmirt}} for models with person and item covariates or random effects.
#'     Covariates that only predict the latent traits (latent regression) can also be included in
#'     \code{mirt} with the \code{covdata} and \code{formula} inputs
#'   \item \code{\link{mdirt}} for latent class and other discrete latent variable models
#' }
#'
#' @section Confirmatory and Exploratory IRT:
#'
#' In a confirmatory model you specify which items measure which latent traits,
#' using the \code{\link{mirt.model}} syntax. By default the latent traits have a mean of 0, a variance
#' of 1, and are uncorrelated, though these can be changed, and any parameter may be fixed to a
#' constant or set equal to other parameters.
#'
#' In an exploratory model the structure is found from the data. This is requested by
#' passing a single number greater than 1 to the \code{model} input, indicating how many
#' latent traits to extract. The results can then be rotated to make them easier to interpret, which
#' is done after the model has been fitted by functions such as \code{\link{summary-method}} and
#' \code{\link{fscores}}.
#'
#' For exploratory models the starting values are obtained from a factor analysis of a
#' matrix of quasi-polychoric correlations. Slopes are computed as
#' \eqn{a_{ij} = f_{ij}/u_j}, where \eqn{f_{ij}} is the factor
#' loading for the \emph{j}th item on the \emph{i}th factor, and \eqn{u_j} is
#' the square root of the factor uniqueness, \eqn{\sqrt{1 - h_j^2}}. The
#' initial intercepts are \eqn{d_j = q_j / u_j}, where \eqn{q_j} is the inverse
#' normal of the item facility (i.e., item easiness). A similar approach is used for
#' polytomous items.
#'
#' @section A note on upper and lower bound parameters:
#'
#' The lower bound (guessing; \eqn{g}) and upper bound (\eqn{u}) parameters are probabilities, but
#' are estimated on the logit scale, \eqn{log(x/(1-x))}. They are converted back to probabilities
#' when viewing the results, including their confidence intervals, with \code{coef(mod)}. Use
#' \code{coef(mod, rawug = TRUE)} to view the logit values instead.
#'
#' This matters when using prior distributions, as these apply to the logit values. It is
#' therefore recommended to use a prior that ranges from negative infinity to positive infinity,
#' such as the normal prior via the \code{'norm'} input (see \code{\link{mirt.model}}).
#' For example, a normal prior with a mean of -1.5 is centred at a guessing probability of about .18.
#'
#' @section Hierarchical priors:
#'
#' Rather than choosing the mean and SD of a prior distribution yourself, these can be estimated from
#' the data when using the EM-based methods. To do so, name them in \code{PRIOR} and declare the names
#' in \code{HYPER} (see \code{\link{mirt.model}}). For example,
#' \code{PRIOR = (1-20, a1, lnorm, mu_a, sd_a)} with \code{HYPER = (mu_a, none), (sd_a, none)}
#' pulls the 20 slopes toward a common value, where both this value and the amount of pull
#' are estimated. Item standard errors treat the final values of the means and SDs as fixed.
#'
#' @section Adaptive quadrature:
#'
#' The standard EM algorithm evaluates the model on one grid of latent trait values that is
#' shared by everyone. With \code{method = 'AQEM'} each unique response pattern instead receives its own
#' grid, placed around the trait values that are most plausible for that pattern
#' (Schilling and Bock, 2005). Far fewer points per dimension are then needed, which is useful for
#' models with 3 or more factors and for long tests. Each EM cycle takes longer than with
#' \code{'EM'}, however, because the number of nodes in the M-step is the number of unique response
#' patterns times \code{quadpts^nfact}.
#'
#' Two adaptation rules are available through \code{technical = list(AQ_type)}. The \code{'mean'} rule
#' (default when \code{quadpts >= 3})
#' centres each grid at the posterior mean and scales it by the posterior covariance,
#' refined by fixed-point iteration (Naylor and Smith, 1982; Rabe-Hesketh, Skrondal, and
#' Pickles, 2005). The \code{'mode'} rule (default when \code{quadpts < 3}) uses the
#' posterior mode and the curvature of the log-posterior at the mode (Liu and Pierce, 1994;
#' Pinheiro and Bates, 1995), and is the only rule that works with 2 nodes per dimension
#' (generally only adequate for long tests).
#'
#' \code{'AQEM'} currently supports Gaussian latent trait distributions in single and multiple-group
#' models (not \code{bfactor()}, latent regression, latent product
#' terms, non-Gaussian \code{dentype}s, or spline items), and the \code{'Oakes'},
#' \code{'complete'}, and numerical \code{SE.type}s.
#'
#' @section Convergence for quadrature methods:
#'
#' If a model does not converge, or gives extreme estimates, consider the following:
#'
#' \itemize{
#'   \item Inspect the items (e.g., using \code{\link{itemstats}}). Dichotomous items that nearly
#'     everyone answers correctly (means above .95), or that are only answered correctly at the
#'     guessing rate (within .05), provide little information to estimate their parameters. The same
#'     is true for polytomous items with rarely selected categories. Such items may need to be
#'     constrained, given prior distributions, or removed
#'   \item Simplify the model. Poor convergence can indicate that the model does not suit the data,
#'     such as when extracting too many dimensions
#'   \item For models with several dimensions, increase the number of quadrature points
#'     (\code{quadpts}), or use a different estimation \code{method} such as \code{'QMCEM'}
#' }
#'
#' @section Convergence for MH-RM method:
#'
#' For the MH-RM algorithm, a very high number of iterations (e.g., greater than 1500), or
#' \code{Max Change = .2500} being printed repeatedly to the console, suggest that the
#' model is poorly defined or that the data contain little information about some of the
#' parameters. The latter message indicates that the parameters are trying to move in steps larger than
#' the maximum allowed (0.25). When \code{SE = TRUE}, the standard errors are computed in an additional
#' stage after the model has converged.
#'
#' @return an object of class \code{SingleGroupClass}
#'   (\link{SingleGroupClass-class}), or \code{MixtureClass} (\link{MixtureClass-class}) for mixture
#'   models
#'
#' @section Additional helper functions:
#'
#' The following functions are useful before and after fitting a model:
#'
#' \describe{
#'   \item{\code{\link{mirt.model}}}{
#'     Define which items measure which latent traits, along with parameter constraints, prior
#'     distributions, and more}
#'   \item{\code{\link{coef-method}}}{
#'     Extract the item parameters, along with their standard errors or confidence intervals}
#'   \item{\code{\link{summary-method}}}{
#'     Extract standardized factor loadings, with an optional rotation for exploratory models}
#'   \item{\code{\link{anova-method}}}{
#'     Compare models using likelihood ratio tests and information criteria
#'     such as the AIC and BIC}
#'   \item{\code{\link{residuals-method}}}{
#'     Find pairs of items that are more strongly related than the model predicts (local
#'     dependence; Chen & Thissen, 1997), as well as response pattern residuals}
#'   \item{\code{\link{plot-method}}}{
#'     Plot the expected test scores, test information, and more}
#'   \item{\code{\link{itemplot}}}{
#'     Plot individual items, including their response curves, information, and more}
#'   \item{\code{\link{createItem}}}{
#'     Create a customized \code{itemtype} that does not currently exist in the package}
#'   \item{\code{\link{imputeMissing}}}{
#'	   Fill in missing responses with plausible values}
#'   \item{\code{\link{fscores}}}{
#'     Estimate each person's score on the latent traits}
#'   \item{\code{\link{wald}}}{
#'     Test hypotheses about the parameters (requires \code{SE = TRUE})}
#'   \item{\code{\link{M2}}}{
#'     Evaluate how well the model fits the data overall}
#'   \item{\code{\link{itemfit}} and \code{\link{personfit}}}{
#'     Evaluate how well the model fits individual items and people}
#'   \item{\code{\link{boot.mirt}}}{
#'     Compute standard errors using the bootstrap}
#   \item{\code{\link{read.mirt}}}{
#     Translates mirt objects into objects suitable for use with the \code{plink} package}
#'   \item{\code{\link{mirtCluster}}}{
#'     Use several processor cores to speed up tasks that can be run in parallel}
#'
#' }
#'
#' @section IRT Models:
#'
#' This section contains the equations for each \code{itemtype}, and is mainly intended as a
#' reference. In general, the slopes (\eqn{a}) describe how strongly an item is related to each latent
#' trait (\eqn{\theta}), and the intercepts (\eqn{d}) describe how easy the item, or a response
#' category, is. Two latent traits are used in most of the equations below, \eqn{\psi} represents
#' all of the item's parameters, and \eqn{K} is the total
#' number of categories (using \eqn{k} for specific category instances).
#'
#' \describe{
#'   \item{Rasch}{
#'     All items are equally related to the latent trait (the slopes are fixed to 1) and only
#'     differ in their difficulty. The variance of \eqn{\theta} is freely estimated. If
#'     the data have more than two categories then a partial credit model is used instead (see
#'     'gpcm' below).
#'      \deqn{P(x = 1|\theta, d) = \frac{1}{1 + exp(-(\theta + d))}}
#'   }
#'   \item{1-4PL}{
#'     Models for dichotomous items. The 1PL model estimates the difficulty of each item, the 2PL adds a
#'     slope, the 3PL adds a lower bound for guessing (\eqn{g}), and the 4PL adds an upper bound
#'     (\eqn{u}). Hence, depending on the model \eqn{u} may be equal to 1 (e.g., 3PL), \eqn{g} may be equal to 0 (e.g., 2PL),
#'     or the \code{a}s may be fixed to 1 (e.g., 1PL).
#'     \deqn{P(x = 1|\theta, \psi) = g + \frac{(u - g)}{
#'       1 + exp(-(a_1 * \theta_1 + a_2 * \theta_2 + d))}}
#'   }
#'   \item{5PL}{
#'     Extends the 4PL model to allow for asymmetric response curves. Currently restricted to
#'     unidimensional models
#'     \deqn{P(x = 1|\theta, \psi) = g + \frac{(u - g)}{
#'       1 + exp(-(a_1 * \theta_1 + d))^S}}
#'     where \eqn{S} allows for asymmetry in the response function and
#'     is transformation constrained to be greater than 0 (i.e., \code{log(S)} is estimated rather than \code{S})
#'   }
#'   \item{CLL}{
#'     Complementary log-log model (see Shim, Bonifay, and Wiedermann, 2022)
#'     \deqn{P(x = 1|\theta, b) = 1 - exp(-exp(\theta - b))}
#'     Currently restricted to unidimensional dichotomous data.
#'   }
#'   \item{graded}{
#'     For ordered response categories, such as rating scales. Models the probability of responding in
#'     each category or higher using 2PL models with a common slope,
#'     \deqn{P(x = k | \theta, \psi) = P(x \ge k | \theta, \phi) - P(x \ge k + 1 | \theta, \phi)}
#'     Note that \eqn{P(x \ge 1 | \theta, \phi) = 1} while \eqn{P(x \ge K + 1 | \theta, \phi) = 0}
#'   }
#'   \item{ULL}{
#'     The unipolar log-logistic model (ULL; Lucke, 2015) is defined the same as
#'     the graded response model, however
#'     \deqn{P(x \le k | \theta, \psi) = \frac{\lambda_k\theta^\eta}{1 + \lambda_k\theta^\eta}}.
#'     Internally the \eqn{\lambda} parameters are exponentiated to keep them positive, and
#'     therefore the reported estimates should be interpreted in log units
#'   }
#'   \item{grsm}{
#'     A more constrained version of the graded model where graded spacing is equal across item
#'     blocks and only adjusted by a single 'difficulty' parameter (c) while the latent variance
#'     of \eqn{\theta} is freely estimated (see Muraki, 1990 for this exact form).
#'     This is restricted to unidimensional models only.
#'   }
#'   \item{gpcm/nominal}{The (generalized) partial credit model is an alternative to the graded
#'     model for ordered categories, while the nominal model is suitable for
#'     categories with no known order. For the gpcm the \eqn{d} values are treated as fixed and ordered values
#'     from \eqn{0:(K-1)} (in the nominal model \eqn{d_0} is also set to 0). Additionally, for
#'     identification in the nominal model \eqn{ak_0 = 0}, \eqn{ak_{(K-1)} = (K - 1)}.
#'     \deqn{P(x = k | \theta, \psi) =
#'     \frac{exp(ak_{k-1} * (a_1 * \theta_1 + a_2 * \theta_2) + d_{k-1})}
#'     {\sum_{k=1}^K exp(ak_{k-1} * (a_1 * \theta_1 + a_2 * \theta_2) + d_{k-1})}}
#'
#'     For the partial credit model (when \code{itemtype = 'Rasch'}; unidimensional only) the above
#'     model is further constrained so that \eqn{ak = (0,1,\ldots, K-1)}, \eqn{a_1 = 1}, and the
#'     latent variance of \eqn{\theta_1} is freely estimated. Alternatively, the partial credit model
#'     can be obtained by constraining all the slope parameters in the gpcms to be equal.
#'     More specific scoring functions may be included by passing a suitable list of matrices
#'     to the \code{gpcm_mats} element of \code{item_args}.
#'
#'     In the nominal model this parametrization helps to identify the empirical ordering of the
#'     categories by inspecting the \eqn{ak} values. Larger values indicate that the item category
#'     is more positively related to the latent trait(s) being measured. For instance, if an item
#'     was truly ordinal (such as a Likert scale), and had 4 response categories, we would expect
#'     to see \eqn{ak_0 < ak_1 < ak_2 < ak_3} following estimation. If on the other hand
#'     \eqn{ak_0 > ak_1} then it would appear that the second category is less related to the
#'     trait than the first, and therefore the second category should be understood as the
#'     'lowest score'.
#'
#'     NOTE: The nominal model can become numerically unstable if poor choices for the high and low
#'     values are chosen, resulting in \code{ak} values greater than \code{abs(10)} or more. It is
#'     recommended to choose high and low anchors that cause the estimated parameters to fall
#'     between 0 and \eqn{K - 1} either by theoretical means or by re-estimating
#'     the model with better values following convergence.
#'   }
#'    \item{gpcmIRT and rsm}{
#'      The gpcmIRT model is the classical generalized partial credit model for unidimensional response
#'      data. It will obtain the same fit as the \code{gpcm} presented above, however the parameterization
#'      allows for the Rasch/generalized rating scale model as a special case.
#'
#'      E.g., for a K = 4 category response model,
#'
#'      \deqn{P(x = 0 | \theta, \psi) = exp(0) / G}
#'      \deqn{P(x = 1 | \theta, \psi) = exp(a(\theta - b1) + c) / G}
#'      \deqn{P(x = 2 | \theta, \psi) = exp(a(2\theta - b1 - b2) + 2c) / G}
#'      \deqn{P(x = 3 | \theta, \psi) = exp(a(3\theta - b1 - b2 - b3) + 3c) / G}
#'      where
#'      \deqn{G = exp(0) + exp(a(\theta - b1) + c) + exp(a(2\theta - b1 - b2) + 2c) +
#'        exp(a(3\theta - b1 - b2 - b3) + 3c)}
#'      Here \eqn{a} is the slope parameter, the \eqn{b} parameters are the threshold
#'      values for each adjacent category, and \eqn{c} is the so-called difficulty parameter when
#'      a rating scale model is fitted (otherwise, \eqn{c = 0} and it drops out of the computations).
#'
#'      The gpcmIRT can be constrained to the partial credit IRT model by either constraining all the
#'      slopes to be equal, or setting the slopes to 1 and freeing the latent variance parameter.
#'
#'      Finally, the rsm is a more constrained version of the (generalized) partial
#'      credit model where the spacing is equal
#'      across item blocks and only adjusted by a single 'difficulty' parameter (c). Note that this
#'      is analogous to the relationship between the graded model and the grsm (with an additional
#'      constraint regarding the fixed discrimination parameters).
#'    }
#'    \item{sequential/Tutz/gsequential}{
#'     For items that are completed in ordered steps, where each step can only be reached by passing
#'     the previous one. The multidimensional sequential response model has the form
#'     \deqn{P(x = k | \theta, \psi) = \prod (1 - F(a_1 \theta_1 + a_2 \theta_2 + d_{sk}))
#'       F(a_1 \theta_1 + a_2 \theta_2 + d_{jk})}
#'     where \eqn{F(\cdot)} is the cumulative logistic function. More formally, with
#'     \eqn{z_j = a_1 \theta_1 + a_2 \theta_2 + d_j} for the \eqn{j = 1, \dots, K-1} steps,
#'     \deqn{F(z_j) = P(x \ge j | x \ge j - 1, \theta, \psi)}
#'     is the probability of continuing past step \eqn{j} given that it was reached, so that
#'     \eqn{P(x = k | \theta, \psi) = [1 - F(z_{k+1})] \prod_{j \le k} F(z_j)}
#'     (the bracketed term is omitted for the highest category).
#'     The Tutz variant of this model (Tutz, 1990) (via \code{itemtype = 'Tutz'})
#'     assumes that the slope terms are all equal to 1 and the latent
#'     variance terms are estimated (i.e., is a Rasch variant).
#'
#'     The continuation ratio (CR) model is a special case of this model: the default
#'     \code{'sequential'} item is the (forward, logit) CR model, and \code{'Tutz'} is the
#'     one-parameter CR model. Other members of the CR family are available through
#'     \code{item_args}. The \code{link} element changes \eqn{F(\cdot)} to the
#'     cumulative normal (\code{'probit'}) or complementary log-log
#'     (\code{F(z) = 1 - exp(-exp(z))}; \code{'cloglog'}) function, where the forward cloglog
#'     CR model is equivalent to a graded model with a cloglog link (Laara and Matthews, 1985).
#'     Setting \code{direction = 'backward'} instead defines the steps from the top
#'     of the scale, \eqn{F(z_j) = P(x = j | x \le j, \theta, \psi)}, so that
#'     \eqn{P(x = k | \theta, \psi) = F(z_k) \prod_{j > k} [1 - F(z_j)]}, where
#'     \eqn{F(z_0) = 1}.
#'
#'     Finally, \code{itemtype = 'gsequential'} is the generalized CR model, where each step
#'     has its own slopes, \eqn{z_j = a_{1j} \theta_1 + a_{2j} \theta_2 + d_j}. The slope
#'     for factor \eqn{f} at step \eqn{j} is labeled \code{af_j} (e.g., \code{a1_2}).
#'     The traditional IRT parameterization (\code{coef(mod, IRTpars = TRUE)}) for
#'     unidimensional sequential items uses the step difficulties \eqn{b_j = -d_j / a_j}
#'   }
#'   \item{ideal}{
#'     For items that people are most likely to endorse when their trait level is close to the location
#'     of the item, and less likely when it is either lower or higher. The ideal point model has the form, with the upper bound constraint on \eqn{d} set to 0:
#'     \deqn{P(x = 1 | \theta, \psi) = exp(-0.5 * (a_1 * \theta_1 + a_2 * \theta_2 + d)^2)}
#'   }
#'   \item{partcomp}{For items that require several traits at once, where a high level on
#'     one trait cannot fully make up for a low level on another. Partially non-compensatory models consist of the product of 2PL probability curves.
#'     \deqn{P(x = 1 | \theta, \psi) = g + (1 - g) (\frac{1}{1 + exp(-(a_1 * \theta_1 + d_1))}^c_1 *
#'     \frac{1}{1 + exp(-(a_2 * \theta_2 + d_2))}^c_2)}
#'
#'     where \eqn{c_1} and \eqn{c_2} are binary indicator variables reflecting whether the item should include
#'     the selected component (1) or not (0). Note that constraining the slopes to
#'     be equal across items will reduce the model to Embretson's (Whitely's) multicomponent model (1980).
#'   }
#'   \item{PCgraded}{Generalization of the partially non-compensatory models to graded response models
#'     as described in Chalmers (2020). Note that for numerical stability reasons the intercepts
#'     per dimension are expressed in a deviation form to satisfy the ordered-intercept constraint
#'     during optimization. The setup is generally the same as \code{partcomp} in terms of model
#'     declaration, while in the \code{K=2} case this reduces to the partially non-compensatory
#'     2PL as a special case.
#'   }
#'   \item{2-4PLNRM}{Nested logistic curves for modeling distractor items. Requires a scoring key.
#'     The model is broken into two components for the probability of endorsement. For successful
#'     endorsement the probability trace is the 1-4PL model, while for unsuccessful endorsement:
#'     \deqn{P(x = 0 | \theta, \psi) =
#'     (1 - P_{1-4PL}(x = 1 | \theta, \psi)) * P_{nominal}(x = k | \theta, \psi)}
#'     which is the product of the complement of the dichotomous trace line with the nominal
#'     response model. In the nominal model, the slope parameters defined above are constrained
#'     to be 1's, while the last value of the \eqn{ak} is freely estimated.
#'   }
#'   \item{mcm}{Multiple-choice model of Thissen and Steinberg (1984). The \eqn{K} observed
#'     response options are augmented with a latent "don't know" (DK) category, \eqn{h = 0}, whose
#'     members guess among the options with probabilities \eqn{\pi_k}. Using the multidimensional
#'     nominal parameterization,
#'     \deqn{P(x = k | \theta, \psi) = \frac{exp(ak_k (a' \theta) + d_k) +
#'     \pi_k exp(ak_0 (a' \theta) + d_0)}{\sum_{h=0}^{K} exp(ak_h (a' \theta) + d_h)},
#'     \quad \pi_k = \frac{exp(t_k)}{\sum_{j=1}^{K} exp(t_j)}}
#'     For identification \eqn{ak_0 = d_0 = t_1 = 0}, and the \eqn{ak} value for the keyed
#'     option is fixed to \eqn{K} to set the metric of the slopes. If \code{key} is not supplied
#'     for an item then its most frequently selected option is used as the anchor. Note that this
#'     choice only changes the parameterization, not the fitted model. Using \code{coef(mod, IRTpars = TRUE)}
#'     returns the original Thissen and Steinberg (1984) parameterization for unidimensional
#'     models, where the \eqn{a_h} and \eqn{c_h} contrasts sum to zero (with \eqn{h=0} being the
#'     DK category) and \eqn{d_k = \pi_k}.
#'     NOTE: the DK parameters are only weakly identified (they are informed mainly by the
#'     region of the latent trait where the DK category dominates), so the likelihood is
#'     often flat, can have multiple modes, and ML estimates may drift to the boundary
#'     (e.g., \eqn{|t_k| \rightarrow \infty}). Weakly informative priors on the \eqn{t} and
#'     \eqn{d} parameters, such as \code{PRIOR = (1-J, t2, norm, 0, 1), (1-J, d1, norm, 0, 2)}
#'     (for each \eqn{t_k} and \eqn{d_k}) in \code{\link{mirt.model}}, are therefore recommended
#'   }
#'   \item{btm and btmspline}{Binomial trials model (Spray, 1990) for the number of successes,
#'     \eqn{x = 0, \ldots, n}, in \eqn{n} independent attempts (e.g., repeated trials of a
#'     psychomotor task), where each attempt succeeds with probability \eqn{p(\theta)}:
#'     \deqn{P(x = k | \theta, \psi) = {n \choose k} p(\theta)^k (1 - p(\theta))^{n-k}}
#'     For \code{'btm'}, \eqn{logit(p(\theta)) = a'\theta + d} (Spray's one-parameter model
#'     is obtained by fixing the slopes, e.g., to 1 while freeing the latent variance), and
#'     \code{coef(mod, IRTpars = TRUE)} returns \eqn{b = -d/a}. For \code{'btmspline'},
#'     \eqn{logit(p(\theta))} is a spline function of a unidimensional \eqn{\theta},
#'     defined via \code{spline_args} as for the \code{'spline'} itemtype (e.g., use
#'     \code{fun = 'iSpline'} for a monotonic function). The data must contain the
#'     counts of successes, and \eqn{n} is taken to be the largest observed count for the item.
#'     If the number of attempts is larger than any observed count then
#'     declare all the item categories using \code{technical = list(customK = ...)} (where
#'     \code{customK} is \eqn{n + 1} for binomial trials items)
#'   }
#'   \item{poisson, rpcm, negbin, and cmp}{Count data models for unbounded counts
#'     \eqn{x = 0, 1, 2, \ldots} (e.g., the number of words read or ideas generated in a fixed
#'     time), with the log-linear mean function
#'     \deqn{\log(\mu(\theta)) = a'\theta + d}
#'     For \code{'poisson'} (two-parameter Poisson counts model) \eqn{x} is Poisson with mean
#'     \eqn{\mu(\theta)}, while \code{'rpcm'} is the Rasch Poisson counts model (Rasch, 1960), where
#'     the slopes are fixed to 1 and the latent variance is freely estimated (as with \code{'Rasch'}).
#'     \code{'negbin'} is the negative binomial counts model (Hung, 2012), with
#'     \eqn{Var(x | \theta) = \mu(\theta) + \alpha \mu(\theta)^2} for overdispersed counts, where
#'     \eqn{\alpha \ge 0} is estimated and \eqn{\alpha = 0} is the Poisson model. \code{'cmp'} is the
#'     mean-parameterized Conway-Maxwell-Poisson counts model (Huang, 2017; Forthmann, Guhne, and
#'     Doebler, 2020; Beisemann, 2022)
#'     \deqn{P(x = k | \theta, \psi) = \frac{\lambda(\theta)^k}{(k!)^\nu Z(\lambda(\theta), \nu)}}
#'     where \eqn{\lambda(\theta)} is chosen so that \eqn{E(x | \theta) = \mu(\theta)}, and the
#'     dispersion \eqn{\nu} (estimated as \code{log_nu}) gives overdispersion when \eqn{\nu < 1} and
#'     underdispersion when \eqn{\nu > 1}. \code{coef(mod, IRTpars = TRUE)} returns \eqn{b = -d/a}
#'     (for unidimensional items), \eqn{\alpha}, and \eqn{\nu}.
#'     The data must contain the raw counts. Internally the categories are the counts
#'     \eqn{0, \ldots, n} (\eqn{n} = largest observed count) plus a final category for
#'     \eqn{P(x > n)}, so the likelihood is exact while the post-estimation functions (e.g.,
#'     \code{\link{expected.item}}, \code{\link{iteminfo}}, and \code{\link{itemplot}}) treat
#'     counts above \eqn{n} as \eqn{n + 1}. Use \code{technical = list(customK = ...)} to
#'     include more categories in these functions. These itemtypes use a default \code{TOL} of
#'     \code{1e-5}, as count data log-likelihoods are steep
#'   }
#'   \item{ibm}{Inverse binomial model (Spray, 1990) for repeated, independent attempts that
#'     continue until a fixed number of successes, \eqn{r}, is reached. The response is the
#'     number of failures, \eqn{x = 0, 1, 2, \ldots}, before the \eqn{r}-th success:
#'     \deqn{P(x = k | \theta, \psi) = {k + r - 1 \choose k} p(\theta)^r (1 - p(\theta))^k}
#'     where \eqn{logit(p(\theta)) = a'\theta + d} is the success probability, so that larger
#'     values of \eqn{a'\theta} imply fewer failures (if the number of attempts was recorded
#'     instead, subtract \eqn{r}). The number of required successes must be given for each
#'     item via \code{item_args} (e.g., \code{item_args = list(item1 = list(size = 5))}).
#'     As the counts are unbounded, the item categories are the counts
#'     \eqn{0, \ldots, m - 1} along with a final category for the tail probability
#'     \eqn{P(x \ge m)}, where \eqn{m} is one more than the largest observed count; hence, the
#'     likelihood of the observed counts is exact. Because the number of failures can be very
#'     large for low \eqn{\theta} values, counts larger than a cap (the \code{cap} element of
#'     \code{item_args}, default 100) are treated as right-censored, \eqn{x \ge cap}, in which
#'     case \eqn{m = cap}. This also matches designs where the attempts stop after a fixed
#'     number of failures. Use \code{cap = Inf} to model every count exactly.
#'     As with \code{'btm'},
#'     \code{coef(mod, IRTpars = TRUE)} returns \eqn{b = -d/a}
#'   }
#'   \item{crm}{Continuous response model (Samejima, 1973) for responses in an open interval
#'     \eqn{(L, U)}, such as visual analogue scales, in the parameterization of Wang and Zeng
#'     (1998). The responses are transformed to \eqn{z = logit((x - L)/(U - L))}, and
#'     \deqn{f(z | \theta, \psi) = \frac{a}{\alpha\sqrt{2\pi}}
#'       \exp\left(-\frac{a^2}{2}\left(\theta - b - \frac{z}{\alpha}\right)^2\right)}
#'     so that \eqn{z} is normally distributed with mean \eqn{\alpha(\theta - b)} and standard
#'     deviation \eqn{\alpha / a}, where \eqn{a > 0} and \eqn{\alpha > 0}. The bounds default
#'     to \eqn{L = 0} and \eqn{U = 1} and are set for each item via \code{item_args}
#'     (e.g., \code{item_args = list(item1 = list(bounds = c(0, 100)))}); responses must lie
#'     strictly between the bounds. The log-likelihood includes the Jacobian of the
#'     transformation, so it is on the scale of the supplied responses. The parameters are
#'     labelled \code{a1}, \code{b}, and \code{alpha} (\code{a}, \code{b}, and \code{alpha} with
#'     \code{coef(mod, IRTpars = TRUE)}). Currently limited to unidimensional models estimated
#'     with \code{method = 'EM'} or \code{'MHRM'} (which may include discrete items, multiple
#'     groups, and latent regression predictors), or with \code{\link{mixedmirt}}, where
#'     item-level fixed and random effects shift the mean of \eqn{z}.
#'     With \code{'MHRM'} the log-likelihood is computed by quadrature, and
#'     \code{SE.type = 'FMHRM'} is recommended as the information matrix accumulated during the
#'     (often short) MH-RM run can underestimate the information matrix elements and resulting
#'     standard errors.
#'
#'     The Fisher information for \eqn{\theta} is the constant \eqn{a^2}. \code{fscores()}
#'     (EAP, MAP, ML, WLE, and plausible values), \code{iteminfo()}, \code{testinfo()},
#'     \code{expected.item()} and \code{expected.test()} (expected responses on the scale of
#'     the supplied responses), \code{plot()}, \code{itemplot()} (where \code{type = 'trace'}
#'     shows conditional quantiles of the responses), \code{simdata()}, and
#'     \code{imputeMissing()} support these items. Item fit, \code{M2()}, \code{residuals()},
#'     the DIF/DRF functions, and the goodness-of-fit statistics based on the response
#'     patterns (\code{G2}, \code{RMSEA}, etc) are not defined
#'   }
#'   \item{ggum}{The (multidimensional) generalized graded unfolding model is an
#'     ideal point model for ordinal response data (see 'ideal' above). The form is
#'     \deqn{P(z=k|\theta,\psi)=\frac{exp\left[\left(z\sqrt{\sum_{d=1}^{D}
#'     a_{id}^{2}(\theta_{jd}-b_{id})^{2}}\right)+\sum_{k=0}^{z}\psi_{ik}\right]+
#'     exp\left[\left((M-z)\sqrt{\sum_{d=1}^{D}a_{id}^{2}(\theta_{jd}-b_{id})^{2}}\right)+
#'     \sum_{k=0}^{z}\psi_{ik}\right]}{\sum_{w=0}^{C}\left(exp\left[\left(w
#'     \sqrt{\sum_{d=1}^{D}a_{id}^{2}(\theta_{jd}-b_{id})^{2}}\right)+
#'     \sum_{k=0}^{z}\psi_{ik}\right]+exp\left[\left((M-w)
#'     \sqrt{\sum_{d=1}^{D}a_{id}^{2}(\theta_{jd}-b_{id})^{2}}\right)+
#'     \sum_{k=0}^{z}\psi_{ik}\right]\right)}}
#'     where \eqn{\theta_{jd}} is the location of the \eqn{j}th individual on the \eqn{d}th dimension,
#'     \eqn{b_{id}} is the difficulty location of the \eqn{i}th item on the \eqn{d}th dimension,
#'     \eqn{a_{id}} is the discrimination of the \eqn{j}th individual on the \eqn{d}th dimension
#'     (where the discrimination values are constrained to be positive),
#'     \eqn{\psi_{ik}} is the \eqn{k}th subjective response category threshold for the \eqn{i}th item,
#'     assumed to be symmetric about the item and constant across dimensions, where
#'     \eqn{\psi_{ik} = \sum_{d=1}^D a_{id} t_{ik}}
#'     \eqn{z = 1,2,\ldots, C} (where \eqn{C} is the number of categories minus 1),
#'     and \eqn{M = 2C + 1}.
#'     }
#'
#'   \item{(g)hcm, (g)alm, (g)sslm, and (g)paralla}{Following Luo (2001), this family of response models
#'     can be characterized under the same ordinal response functioning structure, differing only in their
#'     linking functions (\eqn{\psi(x)}). For example, for a two-dimensional model the equation used is
#'     \deqn{p_k =
#'       \frac{\psi (\rho_k)}{\psi (\rho_k) + \psi (a_1 \theta_1 + a_2 \theta_2 + d)} }
#'     which is expressed in slope-intercept form to accommodate multidimensionality.
#'     The "generalized" versions of this family estimate the slope and \code{rho}
#'     parameters, which allow each item
#'     to differ in the steepness of the unfolding model functions; otherwise, slopes are fixed to the
#'     value of 1, though the \code{rho} parameters must be set to 0 manually.
#'     For ordered polytomous items the response function follows the Guttman-scaling logic
#'     \deqn{P_1 = q_1\cdot q_2 \cdot q_3 \cdots q_k}
#'     \deqn{P_2 = p_1\cdot q_2 \cdot q_3 \cdots q_k}
#'     \deqn{P_3 = p_1\cdot p_2 \cdot q_3 \cdots q_k}
#'     \deqn{\cdots}
#'     \deqn{P_K = p_1\cdot p_2 \cdot p_3 \cdots p_k}
#'     Note that for estimation purposes the \code{rho} parameters are expressed in log units so that they
#'     remain positive during estimation. Hence, the parameterization used herein is
#'     \deqn{p_k =
#'       \frac{\psi (exp(\rho^*_k))}{\psi (exp(\rho^*_k))) + \psi (a_1 \theta_1 + a_2 \theta_2 + d)} }
#'     where \eqn{\rho^*_k} is in natural log units. Currently supported models in this family are the:
#'     \itemize{
#'       \item (generalized) hyperbolic cosine model (\eqn{\psi (x) = cosh(x)}),
#'       \item (generalized) absolute logistic model (\eqn{\psi (x) = exp(|x|)}),
#'       \item (generalized) simple squared logistic model (\eqn{\psi (x) = exp(x^2)}), and
#'       \item (generalized) parallellogram analysis model (\eqn{\psi (x) = x^2}), respectively.
#'     }
#'      all of which are available for dichotomous and ordered polytomous response option items.
#'   }
#'
#'   \item{spline}{Spline response models let the data determine the shape of the response curves, which may be
#'     non-linear and non-monotonic. The form is
#'     \deqn{P(x = 1|\theta, \eta) = \frac{1}{1 + exp(-(\eta_1 * X_1 + \eta_2 * X_2 + \cdots + \eta_n * X_n))}}
#'     where the \eqn{X_n} are from the spline design matrix \eqn{X} organized from the grid of \eqn{\theta}
#'     values. B-splines with a natural or polynomial basis are supported, and the \code{intercept} input is
#'     set to \code{TRUE} by default.}
#'
#'   \item{monospline}{A spline response curve that can only increase with the trait. The structure of the monotone spline is the same as the \code{'spline'} type, however
#'   is built from a constrained version of an I-spline from \code{\link[splines2]{iSpline}}, which are cumulative
#'   sums of B-splines. In this case, the intercept is left as an unconstrained parameter to be estimated,
#'   however all other terms are constrained to
#'   be positive. For this model to work correctly \code{intercept} must always be \code{TRUE}.}
#'
#'   \item{monopoly}{A flexible response curve that can only increase with the trait. Monotone polynomial model for polytomous response data of the form
#'     \deqn{P(x = k | \theta, \psi) =
#'     \frac{exp(\sum_1^k (m^*(\psi) + \xi_{c-1})}
#'     {\sum_1^C exp(\sum_1^K (m^*(\psi) + \xi_{c-1}))}}
#'     where \eqn{m^*(\psi)} is the monotone polynomial function without the intercept.
#'     }
#' }
#'
#' @section HTML help files, exercises, and examples:
#'
#' To access examples, vignettes, and exercise files that have been generated with knitr please
#' visit \url{https://github.com/philchalmers/mirt/wiki}.
#'
#' @aliases mirt
#' @param data a \code{matrix} or \code{data.frame} of item responses, with one row per person
#'   and one column per item. Responses must be numeric (typically integers),
#'   with missing data coded as \code{NA}. To convert text or factor responses to integers
#'   see \code{\link{likert2int}} and \code{\link{data.matrix}}, and to score multiple-choice
#'   tests see \code{\link{key2binary}}
#' @param model the structure of the model. Can be 1 (default) for a unidimensional
#'   model, a number greater than 1 for an exploratory model with this many factors, or a string using
#'   the \code{\link{mirt.model}} syntax (or an object returned from this function) to declare which
#'   items measure which factors, along with constraints, prior distributions, etc
#' @param itemtype type of model to use for each item. Can be a) a single value to be
#'   used for all items, b) a vector with one value per item, or c) if applicable,
#'   a matrix with columns equal to the number of items and rows equal to the number of
#'   latent classes. The \code{NULL} default uses the 2PL model for dichotomous items and
#'   the graded response model for polytomous items. The available types are listed below (see the IRT
#'   Models section for their equations):
#'   \itemize{
#'     \item \code{'Rasch'} - Rasch/partial credit model by constraining slopes to 1 and freely estimating
#'       the variance parameters (alternatively, can be specified by applying equality constraints to the
#'       slope parameters in \code{'gpcm'} and \code{'2PL'}; Rasch, 1960)
#'     \item \code{'1PL'}, \code{'2PL'}, \code{'3PL'}, \code{'3PLu'}, and \code{'4PL'} - 1-4 parameter logistic model,
#'       where \code{3PL} estimates the lower asymptote only while \code{3PLu} estimates the upper asymptote only
#'       (Lord and Novick, 1968; Lord, 1980). Note that specifying \code{'1PL'} will not automatically estimate
#'       the variance of the latent trait compared to the \code{'Rasch'} type
#'     \item \code{'5PL'} - 5 parameter logistic model to estimate asymmetric logistic
#'      response curves. Currently restricted to unidimensional models
#'     \item \code{'CLL'} - complementary log-log link model.
#'       Currently restricted to unidimensional models
#'     \item \code{'ULL'} - unipolar log-logistic model (Lucke, 2015). Note the use of this itemtype
#'       will automatically use a log-normal distribution for the latent traits
#'     \item \code{'graded'} - graded response model (Samejima, 1969)
#'     \item \code{'PCgraded'} - partially non-compensatory graded response model (Chalmers, 2020)
#'     \item \code{'grsm'} - graded ratings scale model in the
#'       classical IRT parameterization (restricted to unidimensional models; Muraki, 1992)
#'     \item \code{'gpcm'} and \code{'gpcmIRT'} - generalized partial credit model in the slope-intercept
#'       and classical parameterization. \code{'gpcmIRT'} is restricted to unidimensional models. Note that
#'       optional scoring matrices for \code{'gpcm'} are available with the \code{gpcm_mats} element of \code{item_args} (Muraki, 1992)
#'     \item \code{'rsm'} - Rasch rating scale model using the \code{'gpcmIRT'} structure
#'       (unidimensional only; Andrich, 1978)
#'     \item \code{'nominal'} - nominal response model (Bock, 1972)
#'     \item \code{'ideal'} - dichotomous ideal point model (Maydeu-Olivares, 2006)
#'     \item \code{'ggum'} - generalized graded unfolding model (Roberts, Donoghue, & Laughlin, 2000)
#'       and its multidimensional extension
#'     \item \code{'hcm' and 'ghcm'} - (generalized) hyperbolic cosine model (Andrich and Luo, 1993; Andrich, 1996) for
#'      dichotomous or ordered polytomous items (see Luo, 2001)
#'     \item \code{'alm' and 'galm'} - (generalized) absolute logistic model (Luo and Andrich, 2005) for dichotomous
#'      or ordered polytomous items
#'     \item \code{'sslm' and 'gsslm'} - (generalized) simple squared logistic model (Andrich, 1988) for
#'      dichotomous or ordered polytomous items (see Luo, 2001)
#'     \item \code{'paralla' and 'gparalla'} - (generalized) parallellogram analysis model (Hoijtink, 1990)
#'      for dichotomous or ordered polytomous items (see Luo, 2001)
#'     \item \code{'sequential'} - multidimensional sequential response model (Tutz, 1990) in slope-intercept form
#'     \item \code{'Tutz'} - same as the \code{'sequential'} itemtype, except the slopes are fixed to 1
#'       and the latent variance terms are freely estimated (similar to the \code{'Rasch'} itemtype input)
#'     \item \code{'gsequential'} - generalized sequential (continuation ratio) model with
#'       step-specific slopes. The \code{'sequential'}, \code{'Tutz'}, and \code{'gsequential'}
#'       itemtypes contain the continuation ratio models, where the link function and direction
#'       of the steps can be modified via \code{item_args}
#'     \item \code{'PC1PL'}, \code{'PC2PL'}, and \code{'PC3PL'} - 1-3 parameter partially compensatory model.
#'       Note that constraining the slopes to be equal across items will also reduce the model to
#'       Embretson's (a.k.a. Whitely's) multicomponent model (1980), while for \code{'PC1PL'} the
#'       slopes are fixed to 1 while the latent trait variance terms are estimated
#'     \item \code{'2PLNRM'}, \code{'3PLNRM'}, \code{'3PLuNRM'}, and \code{'4PLNRM'} - 2-4 parameter nested
#'       logistic model, where \code{3PLNRM} estimates the lower asymptote only while \code{3PLuNRM} estimates
#'       the upper asymptote only (Suh and Bolt, 2010)
#'     \item \code{'mcm'} - multiple-choice model containing a latent "don't know" category
#'       (Thissen and Steinberg, 1984)
#'     \item \code{'ibm'} - inverse binomial model (Spray, 1990) for the number of failures
#'       before a fixed number of successes, where the number of successes is set via \code{item_args}
#'     \item \code{'btm'} and \code{'btmspline'} - binomial trials model (Spray, 1990) for the
#'       number of successes in repeated, independent attempts, with a logistic or spline
#'       success probability function
#'     \item \code{'crm'} - continuous response model for bounded continuous responses
#'       (Samejima, 1973; Wang and Zeng, 1998)
#'     \item \code{'poisson'}, \code{'rpcm'}, \code{'negbin'}, and \code{'cmp'} - count data
#'       models with a log-linear mean: two-parameter Poisson, Rasch Poisson counts (Rasch, 1960),
#'       negative binomial (Hung, 2012), and Conway-Maxwell-Poisson (Forthmann, Guhne, and
#'       Doebler, 2020; Beisemann, 2022) counts models
#'     \item \code{'spline'} - spline response model with the \code{\link{bs}} (default)
#'       or the \code{\link{ns}} function
#'     \item \code{'monospline'} - monotonic spline response model with a constrained version of the
#'       I-spline basis from \code{\link[splines2]{iSpline}} (Ramsay and Winsberg, 1991; Winsberg, Thissen, and Wainer, 1984)
#'     \item \code{'monopoly'} - monotonic polynomial model for unidimensional tests
#'       for dichotomous and polytomous response data (Falk and Cai, 2016)
#'  }
#'
#'  Other types of items can be defined using the \code{\link{createItem}} function
#' @param item_args a named list of additional options for the items. Elements with the names
#'   below apply to all items at once
#'   \describe{
#'     \item{guess}{fixed guessing (lower bound) parameters. Can be a single
#'       value to use for all items, or a numeric vector with one value per item (default 0)}
#'     \item{upper}{fixed upper bound parameters. Can be a single
#'       value to use for all items, or a numeric vector with one value per item (default 1)}
#'     \item{gpcm_mats}{a list of matrices, one per item, specifying the scores given to each category in
#'       the (generalized) partial credit model. If omitted, the standard gpcm format will be used
#'       (i.e., \code{seq(0, k, by = 1)} for each trait). This input should be used if traits
#'       should be scored different for each category (e.g., \code{matrix(c(0:3, 1,0,0,0), 4, 2)} for a
#'       two-dimensional model where the first trait is scored like a gpcm, but the second trait is only
#'       positively indicated when the first category is selected). Can be used when \code{itemtype}s
#'       are \code{'gpcm'} or \code{'Rasch'}, but only when the respective element in
#'       \code{gpcm_mats} is not \code{NULL}}
#'     \item{grsm.block}{a numeric vector indicating which items belong to the same block when
#'       using the grsm, where items in a block share the same category spacing. NA represents items that do
#'       not belong to a grsm block. For example, to specify two blocks of 3 with a 2PL item for
#'       the last item: \code{grsm.block = c(rep(1,3), rep(2,3), NA)}. If omitted then all items are assumed
#'       to be within the same block and therefore must have the same number of item categories}
#'     \item{rsm.block}{same as \code{grsm.block}, but for \code{'rsm'} blocks}
#'     \item{monopoly.k}{a vector of values (or a single value to be repeated for each item) which indicate
#'       how flexible the monotone polynomial is, where the degree of the polynomial
#'       is \code{monopoly.k * 2 + 1} (e.g., \code{monopoly.k = 2} fits a
#'       5th degree polynomial). Default is \code{monopoly.k = 1}, which fits a 3rd degree polynomial}
#'   }
#'   For example, \code{item_args = list(guess = 0.2)}. Elements can also be named after the items,
#'   in which case each is a list of options for that item only. These lists accept a single value
#'   (or matrix, for \code{gpcm_mats}) of any of the settings above, which replaces the value used
#'   for all items; for example, \code{item_args = list(guess = 0.2, item1 = list(guess = 0.25))}.
#'
#'   The following options can only be given for specific items. The \code{'sequential'},
#'   \code{'Tutz'}, and \code{'gsequential'} itemtypes accept
#'   \describe{
#'     \item{link}{the step function: \code{'logit'} (default), \code{'probit'}, or \code{'cloglog'}}
#'     \item{direction}{\code{'forward'} (default) or \code{'backward'} continuation ratios}
#'   }
#'   the \code{'ibm'} itemtype accepts
#'   \describe{
#'     \item{size}{the number of successes required before the attempts stop (required)}
#'     \item{cap}{the largest number of failures modelled individually; larger counts are
#'       treated as right-censored at the cap (default 100; use \code{Inf} for no cap)}
#'   }
#'   and the \code{'crm'} itemtype accepts
#'   \describe{
#'     \item{bounds}{the lower and upper bounds of the responses (default \code{c(0, 1)})}
#'     \item{squeeze}{logical; if \code{TRUE}, the rescaled responses \eqn{u} are moved
#'       inside the interval with \eqn{(u(n - 1) + 0.5)/n} (Smithson and Verkuilen, 2006),
#'       which allows responses on the bounds. Default is \code{FALSE}}
#'   }
#'   For example, \code{item_args = list(item1 = list(link = 'cloglog'))}, or to apply the same
#'   options to all items use
#'   \code{setNames(rep(list(list(link = 'probit')), ncol(data)), colnames(data))}.
#'   These options are stored in the item objects but not in the starting values
#'   \code{data.frame}, so the same \code{item_args} must be supplied when passing a modified
#'   \code{pars} input
#' @param method a character string specifying the estimation algorithm. The default \code{'EM'} is
#'   generally effective for models with 1-3 factors, while the
#'   other methods are mainly intended for models with 3 or more factors. Can be:
#'
#'   \itemize{
#'     \item \code{'EM'} for the standard EM algorithm with fixed quadrature (Bock and Aitkin, 1981)
#'     \item \code{'QMCEM'} for quasi-Monte Carlo EM estimation
#'     \item \code{'MCEM'} for Monte Carlo EM estimation
#'     \item \code{'AQEM'} for the EM algorithm with adaptive quadrature (Schilling and
#'       Bock, 2005), which is also useful for long tests. See the section on adaptive
#'       quadrature for details
#'     \item \code{'MHRM'} for the Metropolis-Hastings Robbins-Monro algorithm (Cai, 2010a, 2010b)
#'     \item \code{'SEM'} for the Stochastic EM algorithm (i.e., the first two stages of the MH-RM
#'       algorithm, using an optimizer other than a single Newton-Raphson iteration)
#'     \item \code{'BL'} for the Bock and Lieberman (1970) approach (generally not recommended for
#'       longer tests)
#'   }
#'
#'   Note that when the estimation is stochastic the \code{SE.type} is automatically changed to
#'   \code{SE.type = 'MHRM'} by default to avoid the use of quadrature
#' @param optimizer a character string indicating which numerical optimizer to use. Most users do not
#'   need to change this. By default, the EM
#'   algorithm will use the \code{'BFGS'} when there are no upper and lower bounds box-constraints and
#'   \code{'nlminb'} when there are.
#'
#'   Other options include the Newton-Raphson (\code{'NR'}),
#'   which can be more efficient than the \code{'BFGS'} (steps use the absolute eigenvalues of the
#'   Hessian so that saddle points are avoided) but not as stable for more complex
#'   IRT models (such as the nominal or nested logit models)
#'   and the related \code{'NR1'} which is also the Newton-Raphson
#'   but consists of only 1 update that has been coupled with RM Hessian (only
#'   applicable when the MH-RM algorithm is used). The MH-RM algorithm uses the \code{'NR1'} by default,
#'   though currently the \code{'BFGS'}, \code{'L-BFGS-B'}, and \code{'NR'}
#'   are also supported with this method (with
#'   fewer iterations by default) to emulate stochastic EM updates.
#'   As well, the \code{'Nelder-Mead'} and \code{'SANN'}
#'   estimators are available, but their routine use generally is not required or recommended.
#'
#'   Additionally, estimation subroutines from the \code{Rsolnp} and \code{nloptr}
#'   packages are available by passing the arguments \code{'solnp'} and \code{'nloptr'},
#'   respectively. This should be used in conjunction with the \code{solnp_args} and
#'   \code{nloptr_args} specified below. If equality constraints were specified in the
#'   model definition only the parameter with the lowest \code{parnum}
#'   in the \code{pars = 'values'} data.frame is used in the estimation vector passed
#'   to the objective function, and group hyper-parameters are omitted.
#'   Equality and inequality functions should be of the form \code{function(p, optim_args)},
#'   where \code{optim_args} is a list of internal parameters that largely can be ignored
#'   when defining constraints (though use of \code{browser()} here may be helpful)
#' @param SE logical; compute the standard errors of the parameters? These are required for confidence
#'   intervals and \code{\link{wald}} tests. See \code{SE.type} for the methods available
#' @param SE.type how the standard errors are computed (more specifically, the parameter
#'   information matrix they are based on). The default, \code{'Oakes'}, is suitable for
#'   most models. Can be:
#'
#'   \itemize{
#'     \item \code{'Richardson'}, \code{'forward'}, or \code{'central'} for the numerical Richardson,
#'       forward difference, and central difference evaluation of observed Hessian matrix
#'     \item \code{'crossprod'} and \code{'Louis'} for standard error computations based on the variance of the
#'       Fisher scores as well as Louis' (1982) exact computation of the observed information matrix.
#'       Note that Louis' estimates can take a long time to obtain for large sample sizes and long tests
#'     \item \code{'sandwich'} for the sandwich covariance estimate based on the
#'       \code{'crossprod'} and \code{'Oakes'} estimates (see Chalmers, 2018, for details)
#'     \item \code{'sandwich.Louis'} for the sandwich covariance estimate based on the
#'       \code{'crossprod'} and \code{'Louis'} estimates
#'     \item \code{'Oakes'} for Oakes' (1999) method using a central difference approximation
#'       (see Chalmers, 2018, for details)
#'     \item \code{'SEM'} for the supplemented EM (disables the \code{accelerate} option automatically; EM only)
#'     \item \code{'Fisher'} for the expected information, \code{'complete'} for information based
#'       on the complete-data Hessian used in EM algorithm
#'     \item \code{'MHRM'} and \code{'FMHRM'} for stochastic approximations of observed information matrix
#'       based on the Robbins-Monro filter or a fixed number of MHRM draws without the RM filter.
#'       These are the only options supported when \code{method = 'MHRM'}
#'     \item \code{'numerical'} to obtain the numerical estimate from a call to \code{\link{optim}}
#'       when \code{method = 'BL'}
#'  }
#'
#'   For latent regression models (\code{formula} with \code{covdata}) estimated with
#'   the EM algorithm only \code{'Oakes'}, \code{'Richardson'}, \code{'forward'},
#'   and \code{'central'} are available.
#'
#'   Note that the \code{'SEM'} method becomes very sensitive if the ML solution
#'   has not been reached with sufficient precision, and may be further sensitive
#'   if the history of the EM cycles is not stable/sufficient for convergence of the respective estimates.
#'   Increasing the number of iterations (increasing \code{NCYCLES} and decreasing
#'   \code{TOL}, see below) will help to improve the accuracy, and can be
#'   run in parallel if a \code{\link{mirtCluster}} object has been defined (this will be
#'   used for Oakes' method as well). Additionally,
#'   inspecting the symmetry of the ACOV matrix for convergence issues by passing
#'   \code{technical = list(symmetric = FALSE)} can be helpful to determine if a sufficient
#'   solution has been reached
#'
#' @param accelerate method used to speed up the EM algorithm. Default
#'   is \code{'Ramsay'}, but may also be \code{'squarem'} for the SQUAREM procedure (specifically,
#'   the gSqS3 approach) described in Varadhan and Roland (2008).
#'   To disable the acceleration, pass \code{'none'}
#' @param constrain a list of equality constraints, where each element is a vector containing the
#'   numbers of the parameters that should be equal. For example, to set parameters 1 and 5
#'   equal, and also set parameters 2, 6, and 10 equal use
#'   \code{constrain = list(c(1,5), c(2,6,10))}. Use \code{pars = 'values'} to look up the parameter
#'   numbers. Constraints can also be specified using the
#'   \code{\link{mirt.model}} syntax (recommended)
# @param parprior a list of user declared prior item probabilities. To see how to define the
#   parameters correctly use \code{pars = 'values'} initially to see how the parameters are
#   labeled. Can define either normal (e.g., intercepts, lower/guessing and upper bounds),
#   log-normal (e.g., for univariate slopes), or beta prior probabilities.
#   To specify a prior the form is c('priortype', ...), where normal priors
#   are \code{parprior = list(c(parnumbers, 'norm', mean, sd))},
#   \code{parprior = list(c(parnumbers, 'lnorm', log_mean, log_sd))} for log-normal, and
#   \code{parprior = list(c(parnumbers, 'beta', alpha, beta))} for beta, and
#   \code{parprior = list(c(parnumbers, 'expbeta', alpha, beta))} for the beta distribution
#   after applying the function \code{\link{plogis}} to the input value
#   (note, this is specifically for applying a beta
#   prior to the lower/upper-bound parameters in 3/4PL models). Priors can also be
#   specified using \code{\link{mirt.model}} syntax (recommended)
#' @param pars a data.frame containing the starting values, and whether each parameter is
#'   estimated, among other information. Use \code{pars = 'values'} to return this data.frame without
#'   fitting the model. It can then be modified and passed back
#'   with \code{pars = mymodifiedpars}
#' @param itemdesign a \code{data.frame} with one row per item and columns
#'   containing properties of the items (e.g., the content area or item format) that are used to
#'   predict the item intercepts. To include only some of the items use fewer rows,
#'   where the \code{rownames} must then be defined and matched with \code{colnames} in the \code{data}
#'   input. Used in combination with \code{item.formula}. Providing this input will fix the
#'   associated \code{'d'} intercepts to 0, where applicable
#' @param item.formula an R formula indicating how the variables in \code{itemdesign} predict the item
#'   intercepts (e.g.,
#'   the LLTM; Fischer, 1983). Note that only the right-hand side of the formula is required
#'   for compensatory models.
#'
#'   For non-compensatory \code{itemtype}s (e.g., \code{'PC1PL'}) the formula must include
#'   the name of the latent trait in the left hand side of the expression to indicate which
#'   of the trait specification should have their intercepts decomposed (see MLTM; Embretson, 1984)
#' @param quadpts number of quadrature points per dimension (must be larger than 2). More points give
#'   more accurate results, but take longer.
#'   By default this is based on the number of factors:
#'   \code{switch(as.character(nfact), '1'=61, '2'=31, '3'=15, '4'=9, '5'=7, 3)}.
#'   However, if the method input is set to \code{'QMCEM'} and this argument is left blank then
#'   the default number of quasi-Monte Carlo integration nodes will be set to 5000 in total.
#'   For \code{method = 'AQEM'} this is the number of adaptive nodes per dimension for each
#'   response pattern, with default
#'   \code{switch(as.character(nfact), '1'=11, '2'=7, '3'=5, '4'=4, '5'=3, '6'=3, 2)}

#' @param TOL convergence threshold; estimation stops when the parameters change by less than this
#'   value. Defaults are .0001 for EM and .001 for MH-RM. If
#'   \code{SE.type = 'SEM'} and this value is not specified, the default is set to \code{1e-5}.
#'   To evaluate the model using only the starting values pass \code{TOL = NaN}, and
#'   to evaluate the starting values without the log-likelihood pass \code{TOL = NA}
#' @param dentype the shape of the latent trait distribution. The default assumes a normal
#'   distribution, while the other options can be used when this is not realistic. Can be:
#'
#'   \itemize{
#'     \item \code{'Gaussian'} (default) assumes a (multivariate) normal distribution, with
#'       means and a variance-covariance matrix
#'     \item \code{'empiricalhist'} or \code{'EH'} estimates the shape of the distribution using an
#'       empirical histogram (Bock and Aitkin, 1981). Only applicable for unidimensional models
#'       estimated with the EM algorithm.
#'       For this option, the number of cycles, TOL, and quadpts are adjusted to accommodate for
#'       less precision during estimation (namely: \code{TOL = 3e-5}, \code{NCYCLES = 2000}, \code{quadpts = 121}).
#'       Standard errors account for the estimation of the histogram, and freely estimated latent
#'       means and variances are treated as moments of the histogram. This applies to every
#'       \code{SE.type} except \code{'complete'}, \code{'Fisher'}, and \code{'SEM'}
#'     \item \code{'empiricalhist_Woods'} or \code{'EHW'} is the same as \code{'EH'},
#'       but uses the extrapolation-interpolation method described by Woods (2007) for
#'       the tails of the distribution. NOTE: to improve stability
#'       in the presence of extreme response styles (i.e., all highest or lowest in each item) the \code{technical} option
#'       \code{zeroExtreme = TRUE} may be required to down-weight the contribution of these problematic patterns
#'     \item \code{'Davidian-#'} estimates a smooth curve for the distribution (Davidian curves; Woods
#'       and Lin, 2009),
#'       where the \code{#} placeholder represents the number of Davidian parameters to estimate
#'       (e.g., \code{'Davidian-6'} will estimate 6 smoothing parameters). By default, the number of
#'       \code{quadpts} is increased to 121, and this method is only applicable for
#'       unidimensional models estimated with the EM algorithm
#'     \item \code{'mixture-#'} estimates a mixture of \code{#} latent classes, each with its own
#'       Gaussian latent density and item parameters (e.g., \code{'mixture-2'}). This is equivalent
#'       to \code{multipleGroup(data, model, dentype = 'mixture-#')}, which also provides the
#'       \code{nruns} argument for multiple random starts; see \code{\link{multipleGroup}}
#'    }
#'
#'    Note that when \code{itemtype = 'ULL'} then a log-normal(0,1) density is used to support the unipolar scaling
#' @param survey.weights an optional numeric vector containing a weight for each person in the
#'   data (EM estimation only). If not specified, everyone is weighted equally. By default these are
#'   treated as frequency weights, so the log-likelihood and standard errors
#'   reflect a sample size of \code{sum(survey.weights)} (a message is printed when this is not the
#'   number of cases). For sampling weights see \code{survey.weights.type}. The weights are also used
#'   by \code{\link{itemfit}}, \code{\link{M2}}, and \code{residuals()}
#' @param survey.weights.type how the \code{survey.weights} are used. Can be:
#'
#'   \itemize{
#'     \item \code{'frequency'} (default) for frequency weights, where a weight of 3 represents
#'       three cases with the same responses
#'     \item \code{'sampling'} for sampling (inverse probability) weights, where a weight of 3 is one
#'       case that represents three cases in the population. The scale of the weights is irrelevant,
#'       and they are rescaled to sum to the number of cases. \code{SE.type = 'Oakes'} and
#'       \code{'sandwich'} both give the robust covariance \eqn{A^{-1} B A^{-1}}, where \eqn{A} is the
#'       weighted Oakes information and \eqn{B = \sum_i w_i^2 s_i s_i'} is based on the case-wise scores;
#'       other \code{SE.type}s are not adjusted. The limited- and full-information fit statistics
#'       are divided by the design effect \eqn{\sum w^2 / \sum w}, which is a first-order
#'       approximation. Strata and clusters are not included, and likelihood-ratio tests and
#'       information criteria are not adjusted, so use \code{\link{wald}} tests to compare
#'       nested models
#'   }
#' @param GenRandomPars logical; use random starting values instead of the default ones? Refitting a
#'   model with different starting values helps to check whether the same solution is found
#' @param covdata a data.frame of person-level covariates used to predict the latent traits (latent
#'   regression)
#' @param formula an R formula (or list of formulas) indicating how the covariates in \code{covdata}
#'   predict the latent traits (e.g., \code{~ age + gender}). If a named list
#'   of formulas is supplied (where the names correspond to the latent trait names in \code{model})
#'   then specific regression effects can be estimated for each factor. Supplying a single formula
#'   will use the same predictors for all latent traits
#' @param key a numeric vector giving the correct response to each item. Required when using nested
#'   logit item types, and must be the same length as the number of items. For \code{itemtype = 'mcm'}
#'   the key defines which option's slope is used to set the metric (see above).
#'   Items that are not nested logit or \code{'mcm'}
#'   will ignore this vector, so use \code{NA} in item locations that are not applicable
#' @param calcNull logical; fit the null (independence) model as well, which provides additional fit
#'   statistics (e.g., TLI)?
#'   Only applicable if the data contains no NA's and the data is not overly sparse
#' @param large a \code{logical} indicating whether to skip the step where identical response
#'   patterns are combined. This step avoids repeating computations, but can be slow for very large
#'   datasets. The default \code{FALSE} combines the patterns, and provides the correct degrees of
#'   freedom for the model, while \code{TRUE} treats each row in \code{data} as a unique pattern. This
#'   affects goodness of fit statistics such as G2, and nested model comparisons
#'   such as \code{anova(mod1, mod2)}. As such, model
#'   objects should only be compared if they were all fitted using the same setting
#'
#'   Alternatively, use \code{large = 'return'} to return the table of combined patterns without fitting
#'   a model. This object can be passed back
#'   into the \code{large} argument when fitting models, so that the patterns are only combined once
#'   (again, only useful when the dataset is very large).
#'   This strategy is shown below:
#'   \describe{
#'   \item{Compute organized data}{e.g., \code{internaldat <- mirt(Science, 1, large = 'return')}}
#'   \item{Pass the organized data to all estimation functions}{e.g.,
#'   \code{mod <- mirt(Science, 1, large = internaldat)}}
#' }
#' @param draws the number of Monte Carlo draws to estimate the log-likelihood for the MH-RM
#'   algorithm. Default is 5000
#' @param verbose logical; print the progress of the estimation, including the log-likelihood
#'   after each iteration? Default is TRUE in interactive sessions
#' @param spline_args a named list of lists containing the settings for items that use the
#'   \code{'spline'} or \code{'monospline'} itemtypes. The names refer to the
#'   items, and each internal list contains arguments to be passed to \code{\link{bs}} (default),
#'   \code{\link{ns}}, or \code{\link[splines2]{iSpline}}. For example, if items called
#'   'read2' and 'read5' were both of itemtype 'spline', but 'read5' should use the
#'   \code{\link{ns}} form, then the input might be of the form:
#'
#'   \code{spline_args = list(read2 = list(degree = 4),
#'                            read5 = list(fun = 'ns', knots = c(-2, 2)))}
#'
#'   This changes the \code{bs()} function for 'read2' to use \code{degree = 4},
#'   while 'read5' uses the \code{ns()} function with knots at \code{c(-2, 2)}
#' @param technical a list containing lower level technical settings for the estimation. Most users will
#'   not need to change these. May be:
#'   \describe{
#'     \item{NCYCLES}{maximum number of EM or MH-RM cycles; defaults are 500 and 2000}
#'     \item{MAXQUAD}{maximum number of quadrature points in total, which you can increase if you have
#'       more than 4GB of RAM on your PC; default 20000}
#'     \item{theta_lim}{range of integration grid for each dimension; default is \code{c(-6, 6)}.
#'       This may also be passed directly as an argument (e.g., \code{mirt(..., theta_lim = c(-4, 4))}). Note that
#'       when \code{itemtype = 'ULL'} a log-normal distribution is used and the range is changed to
#'       \code{c(.01, 6^2)}, where the second term is the square of the \code{theta_lim} input instead}
#'     \item{set.seed}{seed number used during estimation. Default is 12345}
#'     \item{SEtol}{standard error tolerance criteria for the S-EM and MHRM computation of the
#'       information matrix. Default is 1e-3}
#'     \item{symmetric}{logical; force S-EM/Oakes information matrix estimates to be symmetric? Default is TRUE
#'       so that computation of standard errors are more stable. Setting this to FALSE can help
#'       to detect solutions that have not reached the ML estimate}
#'     \item{SEM_window}{ratio of values used to define the S-EM window based on the
#'       observed likelihood differences across EM iterations. The default is
#'       \code{c(0, 1 - SEtol)}, which uses nearly all of the EM cycles. To use a smaller window change this
#'       to something like \code{c(.9, .999)} to start at a point farther into the EM history}
#'     \item{warn}{logical; include warning messages during estimation? Default is TRUE}
#'     \item{message}{logical; include general messages during estimation? Default is TRUE}
#'     \item{customK}{a numeric vector used to explicitly declare the number of response
#'       categories for each item. This should only be used when constructing mirt model for
#'       reasons other than parameter estimation (such as to obtain factor scores), and requires
#'       that the input data all have 0 as the lowest category. The format is the same as the
#'       \code{extract.mirt(mod, 'K')} slot in all converged models}
#'     \item{customPriorFun}{a custom function used to determine the normalized density for
#'       integration in the EM algorithm. Must be of the form \code{function(Theta, Etable){...}},
#'       and return a numeric vector with the same length as number of rows in \code{Theta}. The
#'       \code{Etable} input contains the aggregated table generated from the current E-step
#'       computations. For proper integration, the returned vector should sum to
#'       1 (i.e., normalized). Note that if using the \code{Etable} it will be NULL
#'       on the first call, therefore the prior will have to deal with this issue accordingly}
#'     \item{zeroExtreme}{logical; assign extreme response patterns a \code{survey.weight} of 0
#'       (formally equivalent to removing these data vectors during estimation)?
#'       When \code{dentype = 'EHW'}, where Woods' extrapolation is utilized,
#'       this option may be required if the extrapolation causes expected densities to tend towards
#'       positive or negative infinity. The default is \code{FALSE}}
#'     \item{customTheta}{a custom \code{Theta} grid, in matrix form, used for integration.
#'       If not defined, the grid is determined internally based on the number of \code{quadpts}}
#'     \item{fixedTheta}{a \code{matrix} of latent trait values taken to be fixed and known. This
#'       will perform a single M-step optimization to obtain item parameter estimates, holding constant
#'       the elements in \code{fixedTheta}, using the \code{'MHRM'} engine with the BFGS/L-BFGS-B
#'       algorithm. Matrix input must have as many rows as there are rows in \code{data}}
#'     \item{nconstrain}{same specification as the \code{constrain} list argument,
#'       however imposes a negative equality constraint instead (e.g., \eqn{a12 = -a21}, which
#'       is specified as \code{nconstrain = list(c(12, 21))}). Note that each specification
#'       in the list must be of length 2, where the second element is taken to be -1 times the
#'       first element}
#'     \item{delta}{the deviation term used in numerical estimates when computing the ACOV matrix
#'       with the 'forward' or 'central' numerical approaches, as well as Oakes' method with the
#'       Richardson extrapolation. Default is 1e-5}
#'     \item{parallel}{logical; use the parallel cluster defined by \code{\link{mirtCluster}}?
#'       Default is TRUE}
#'      \item{storeEMhistory}{logical; store the iteration history when using the EM algorithm?
#'      Default is FALSE. When TRUE, use \code{\link{extract.mirt}} to extract}
#'     \item{internal_constraints}{logical; include the internal constraints when using certain
#'       IRT models (e.g., 'grsm' itemtype). Disable this if you want to use special optimizers
#'       such as the solnp. Default is \code{TRUE}}
#'     \item{gain}{a vector of two values specifying the numerator and exponent
#'          values for the RM gain function \eqn{(val1 / cycle)^val2}.
#'          Default is \code{c(0.10, 0.75)}}
#'     \item{BURNIN}{number of burn in cycles (stage 1) in MH-RM; default is 150}
#'     \item{SEMCYCLES}{number of SEM cycles (stage 2) in MH-RM; default is 100}
#'     \item{MHDRAWS}{number of Metropolis-Hasting draws to use in the MH-RM at each iteration; default is 5}
#'     \item{MHcand}{a vector of values used to tune the MH sampler. Larger values will
#'       cause the acceptance ratio to decrease. One value is required for each group in
#'       unconditional item factor analysis (\code{mixedmirt()} requires additional values
#'       for random effect). If null, these values are determined internally, attempting to
#'       tune the acceptance of the draws to be between .1 and .4}
#'     \item{MHRM_SE_draws}{number of fixed draws to use when \code{SE=TRUE} and \code{SE.type = 'FMHRM'}
#'       and the maximum number of draws when \code{SE.type = 'MHRM'}. Default is 2000}
#'     \item{MCEM_draws}{a function used to determine the number of quadrature points to draw for the
#'       \code{'MCEM'} method. Must include one argument which indicates the iteration number of the
#'       EM cycle. Default is \code{function(cycles) 500 + (cycles - 1)*2}, which starts the number of
#'       draws at 500 and increases by 2 after each full EM iteration}
#'     \item{QMC.type}{type of quasi-Monte Carlo sequence to use. Defaults to \code{'Halton'} sequence,
#'       though can be \code{'shift'} for the Cranley-Patterson rotation, or \code{'scramble'}
#'       to create a randomized-digit Halton set. The latter two approaches are random and therefore
#'       depend on the \code{.Random.seed} state}
#'     \item{AQ_type}{adaptation rule for \code{method = 'AQEM'}: \code{'mean'} (posterior
#'       mean and covariance) or \code{'mode'} (posterior mode and curvature). Default is
#'       \code{'mean'} when \code{quadpts >= 3} and \code{'mode'} otherwise}
#'     \item{AQ_tol}{for \code{method = 'AQEM'}, the adaptive grids are rebuilt in an EM cycle
#'       only when a location or scale value changes by more than this amount. Default is
#'       \code{1e-3}}
#'     \item{AQ_maxit}{for \code{method = 'AQEM'}, the maximum number of adaptation steps per EM
#'       cycle (E-steps for \code{AQ_type = 'mean'}, Newton-Raphson steps for \code{'mode'}).
#'       Defaults are 2 and 10}
#'     \item{AQ_prune}{for \code{method = 'AQEM'}, drop the nodes of the product Gauss-Hermite
#'       rule whose weight is less than \code{AQ_prune} times the largest weight, which removes
#'       the outermost corner nodes in higher dimensions. Default is 0 (no pruning)}
#'     \item{AQ_freeze}{for \code{method = 'AQEM'}, the number of EM cycles after which the
#'       adaptive grids are no longer moved every cycle, so that the EM algorithm can settle on
#'       a fixed set of nodes. Once it has converged the grids are adapted to the solution
#'       again, and if they had drifted (by more than .05) the EM cycles continue on the new
#'       grids, at most \code{AQ_refresh} times (default 3). A warning is raised if the grids
#'       still do not match the solution after that. Default is 300}
#'     \item{info_if_converged}{logical; compute the information matrix when using the MH-RM algorithm
#'       only if the model converged within a suitable number of iterations? Default is \code{TRUE}}
#'     \item{logLik_if_converged}{logical; compute the observed log-likelihood when using the MH-RM algorithm
#'       only if the model converged within a suitable number of iterations? Default is \code{TRUE}}
#'     \item{keep_vcov_PD}{logical; attempt to keep the variance-covariance matrix of the latent traits
#'       positive definite during estimation in the EM algorithm? This generally improves the convergence
#'       properties when the traits are highly correlated. Default is \code{TRUE}}
#'   }
#' @param solnp_args a list of arguments to be passed to the \code{Rsolnp::solnp()} function for
#'   equality constraints, inequality constraints, etc
#' @param nloptr_args a list of arguments to be passed to the \code{nloptr::nloptr()}
#'   function for equality constraints, inequality constraints, etc
#' @param control a list passed to the respective optimizers (i.e., \code{optim()}, \code{nlminb()},
#'   etc). Additional arguments have been included for the \code{'NR'} optimizer: \code{'tol'}
#'   for the convergence tolerance in the M-step (default is \code{TOL/1000}), while the default
#'   number of iterations for the Newton-Raphson optimizer is 50 (modified with the \code{'maxit'}
#'   control input)
#' @param ... additional arguments to be passed. Names that are not used by the estimation
#'   functions give a warning (see \code{warn} in \code{technical}). The settings \code{guess},
#'   \code{upper}, \code{gpcm_mats}, \code{grsm.block}, \code{rsm.block}, and \code{monopoly.k}
#'   were separate arguments in earlier versions of \code{mirt}; they are still accepted here, but
#'   this use is deprecated and prints a message. Please use \code{item_args} instead
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso  \code{\link{bfactor}},  \code{\link{multipleGroup}},  \code{\link{mixedmirt}},
#'   \code{\link{expand.table}}, \code{\link{key2binary}}, \code{\link{mod2values}},
#'   \code{\link{extract.item}}, \code{\link{iteminfo}}, \code{\link{testinfo}},
#'   \code{\link{probtrace}}, \code{\link{simdata}}, \code{\link{averageMI}},
#'   \code{\link{fixef}}, \code{\link{extract.mirt}}, \code{\link{itemstats}}
#'
#' @references
#'
#' Andrich, D. (1978). A rating scale formulation for ordered response categories.
#' \emph{Psychometrika, 43}, 561-573.
#'
#' Andrich, D. (1996). Hyperbolic cosine latent trait models for unfolding direct-responses and pairwise
#' preferences. \emph{Applied Psychological Measurement, 20}, 269-290.
#'
#' Andrich, D., and Luo, G. (1993). A hyperbolic cosine latent trait model for unfolding dichotomous single-
#'     stimulus responses. \emph{Applied Psychological Measurement, 17}, 253-276.
#'
#' Andrich, D. (1988). The application of an unfolding model of the PIRT type to the measurement of
#' attitude. \emph{Applied Psychological Measurement, 12}, 33-51.
#'
#' Beisemann, M. (2022). A flexible approach to modelling over-, under- and equidispersed count
#' data in IRT: The two-parameter Conway-Maxwell-Poisson model. \emph{British Journal of
#' Mathematical and Statistical Psychology, 75}(3), 411-443.
#'
#' Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation of
#' item parameters: Application of an EM algorithm. \emph{Psychometrika,
#' 46}(4), 443-459.
#'
#' Bock, R. D., Gibbons, R., & Muraki, E. (1988). Full-Information Item Factor
#' Analysis. \emph{Applied Psychological Measurement, 12}(3), 261-280.
#'
#' Bock, R. D. & Lieberman, M. (1970). Fitting a response model for n dichotomously
#' scored items. \emph{Psychometrika, 35}, 179-197.
#'
#' Cai, L. (2010a). High-Dimensional exploratory item factor analysis by a
#' Metropolis-Hastings Robbins-Monro algorithm. \emph{Psychometrika, 75},
#' 33-57.
#'
#' Cai, L. (2010b). Metropolis-Hastings Robbins-Monro algorithm for confirmatory
#' item factor analysis. \emph{Journal of Educational and Behavioral
#' Statistics, 35}, 307-335.
#'
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#'
#' Chalmers, R. P. (2015). Extended Mixed-Effects Item Response Models with the MH-RM Algorithm.
#' \emph{Journal of Educational Measurement, 52}, 200-222. \doi{10.1111/jedm.12072}
#'
#' Chalmers, R. P. (2018). Numerical Approximation of the Observed Information Matrix with Oakes' Identity.
#' \emph{British Journal of Mathematical and Statistical Psychology} \emph{DOI: 10.1111/bmsp.12127}
#'
#' Chalmers, R. P. & Flora, D. (2014). Maximum-likelihood Estimation of Noncompensatory IRT
#' Models with the MH-RM Algorithm. \emph{Applied Psychological Measurement, 38}, 339-358.
#' \doi{10.1177/0146621614520958}
#'
#' Chen, W. H. & Thissen, D. (1997). Local dependence indices for item pairs using item
#' response theory. \emph{Journal of Educational and Behavioral Statistics, 22}, 265-289.
#'
#' Embretson, S. E. (1984). A general latent trait model for response processes.
#' \emph{Psychometrika, 49}, 175-186.
#'
#' Falk, C. F. & Cai, L. (2016). Maximum Marginal Likelihood Estimation of a
#' Monotonic Polynomial Generalized Partial Credit Model with Applications to
#' Multiple Group Analysis. \emph{Psychometrika, 81}, 434-460.
#'
#' Fischer, G. H. (1983). Logistic latent trait models with linear constraints.
#' \emph{Psychometrika, 48}, 3-26.
#'
#' Forthmann, B., Guhne, D., & Doebler, P. (2020). Revisiting dispersion in count data item
#' response theory models: The Conway-Maxwell-Poisson counts model. \emph{British Journal of
#' Mathematical and Statistical Psychology, 73}(S1), 32-50.
#'
#' Hemker, B. T., van der Ark, L. A., & Sijtsma, K. (2001). On measurement properties of
#' continuation ratio models. \emph{Psychometrika, 66}, 487-506.
#'
#' Hoijtink H. (1990). PARELLA: Measurement of latent traits by proximity items.
#' The Netherlands: University of Groningen.
#'
#' Huang, A. (2017). Mean-parametrized Conway-Maxwell-Poisson regression models for dispersed
#' counts. \emph{Statistical Modelling, 17}(6), 359-380.
#'
#' Hung, L.-F. (2012). A negative binomial regression model for accuracy tests.
#' \emph{Applied Psychological Measurement, 36}(2), 88-103.
#'
#' Laara, E. & Matthews, J. N. S. (1985). The equivalence of two models for ordinal data.
#' \emph{Biometrika, 72}, 206-207.
#'
#' Liu, Q. & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#' \emph{Biometrika, 81}(3), 624-629.
#'
#' Lord, F. M. & Novick, M. R. (1968). Statistical theory of mental test scores. Addison-Wesley.
#'
#' Lucke, J. F. (2015). Unipolar item response models. In S. P. Reise & D. A. Revicki
#' (Eds.), Handbook of item response theory modeling: Applications to
#' typical performance assessment (pp. 272-284). New York, NY:  Routledge/Taylor & Francis Group.
#'
#' Luo G. (2001). A class of probabilistic unfolding models for polytomous responses. \emph{Journal of Mathematical
#' Psychology. 45}(2):224-248. \code{10.1006/jmps.2000.1310}
#'
#' Luo G, and Andrich D. (2005). Information functions for the general dichotomous unfolding model. In: Alagumalai S,
#' Curtis D.D., & Hungi N., editor. \code{Applied Rasch Measurement: A Book of Exemplars: Dordrecht, The
#' Netherlands: Springer}.
#'
#' Maydeu-Olivares, A., Hernandez, A. & McDonald, R. P. (2006).
#' A Multidimensional Ideal Point Item Response Theory Model for Binary Data.
#' \emph{Multivariate Behavioral Research, 41}, 445-471.
#'
#' Muraki, E. (1990). Fitting a polytomous item response model to Likert-type data.
#' \emph{Applied Psychological Measurement, 14}, 59-71.
#'
#' Muraki, E. (1992). A generalized partial credit model: Application of an EM algorithm.
#' \emph{Applied Psychological Measurement, 16}, 159-176.
#'
#' Muraki, E. & Carlson, E. B. (1995). Full-information factor analysis for polytomous
#' item responses. \emph{Applied Psychological Measurement, 19}, 73-90.
#'
#' Naylor, J. C. & Smith, A. F. M. (1982). Applications of a method for the efficient
#' computation of posterior distributions. \emph{Applied Statistics, 31}(3), 214-225.
#'
#' Pinheiro, J. C. & Bates, D. M. (1995). Approximations to the log-likelihood function in the
#' nonlinear mixed-effects model. \emph{Journal of Computational and Graphical Statistics, 4}(1),
#' 12-35.
#'
#' Rabe-Hesketh, S., Skrondal, A., & Pickles, A. (2005). Maximum likelihood estimation of limited
#' and discrete dependent variable models with nested random effects.
#' \emph{Journal of Econometrics, 128}(2), 301-323.
#'
#' Ramsay, J. O. (1975). Solving implicit equations in psychometric data analysis.
#' \emph{Psychometrika, 40}, 337-360.
#'
#' Ramsay, J. O. & Winsberg, S. (1991). Maximum marginal likelihood estimation for
#' Semiparametric item analysis. \emph{Psychometrika, 56}(3), 365-379.
#'
#' Rasch, G. (1960). Probabilistic models for some intelligence and attainment tests.
#' \emph{Danish Institute for Educational Research}.
#'
#' Roberts, J. S., Donoghue, J. R., & Laughlin, J. E. (2000).
#' A General Item Response Theory Model for Unfolding Unidimensional Polytomous Responses.
#' \emph{Applied Psychological Measurement, 24}, 3-32.
#'
#' Samejima, F. (1969). Estimation of latent ability using a response pattern of
#' graded scores. \emph{Psychometrika Monographs}, 34.
#'
#' Samejima, F. (1973). Homogeneous case of the continuous response model.
#' \emph{Psychometrika, 38}(2), 203-219.
#'
#' Schilling, S. & Bock, R. D. (2005). High-dimensional maximum marginal likelihood item factor
#' analysis by adaptive quadrature. \emph{Psychometrika, 70}(3), 533-555.
#'
#' Shim, H., Bonifay, W., & Wiedermann, W. (2022). Parsimonious asymmetric item response
#' theory modeling with the complementary log-log link. \emph{Behavior Research Methods, 55},
#' 200-219.
#'
#' Spray, J. A. (1990). One-parameter item response theory models for psychomotor tests
#' involving repeated, independent attempts. \emph{Research Quarterly for Exercise and Sport,
#' 61}(2), 162-168. \doi{10.1080/02701367.1990.10608670}
#'
#' Smithson, M. & Verkuilen, J. (2006). A better lemon squeezer? Maximum-likelihood regression
#' with beta-distributed dependent variables. \emph{Psychological Methods, 11}(1), 54-71.
#'
#' Suh, Y. & Bolt, D. (2010). Nested logit models for multiple-choice item response data.
#' \emph{Psychometrika, 75}, 454-473.
#'
#' Sympson, J. B. (1977). A model for testing with multidimensional items.
#' Proceedings of the 1977 Computerized Adaptive Testing Conference.
#'
#' Thissen, D. (1982). Marginal maximum likelihood estimation for the one-parameter logistic model.
#' \emph{Psychometrika, 47}, 175-186.
#'
#' Thissen, D. & Steinberg, L. (1984). A response model for multiple choice items.
#' \emph{Psychometrika, 49}, 501-519.
#'
#' Tutz, G. (1990). Sequential item response models with ordered response.
#' \emph{British Journal of Mathematical and Statistical Psychology, 43}, 39-55.
#'
#' Varadhan, R. & Roland, C. (2008). Simple and Globally Convergent Methods for Accelerating
#' the Convergence of Any EM Algorithm. \emph{Scandinavian Journal of Statistics, 35}, 335-353.
#'
#' Wang, T. & Zeng, L. (1998). Item parameter estimation for a continuous response model using
#' an EM algorithm. \emph{Applied Psychological Measurement, 22}(4), 333-344.
#'
#' Whitely, S. E. (1980). Multicomponent latent trait models for ability tests.
#' \emph{Psychometrika, 45}(4), 470-494.
#'
#' Wood, R., Wilson, D. T., Gibbons, R. D., Schilling, S. G., Muraki, E., &
#' Bock, R. D. (2003). \emph{TESTFACT 4 for Windows: Test Scoring, Item Statistics,
#' and Full-information Item Factor Analysis} [Computer software]. Lincolnwood,
#' IL: Scientific Software International.
#'
#' Woods, C. M., and Lin, N. (2009). Item Response Theory With Estimation of the Latent Density Using Davidian Curves.
#' \emph{Applied Psychological Measurement},33(2), 102-117.
#'
#' @keywords models
#' @export mirt
#' @examples
#'
#' # load LSAT section 7 data and compute 1 and 2 factor models
#' data <- expand.table(LSAT7)
#' itemstats(data)
#'
#' (mod1 <- mirt(data, 1))
#' coef(mod1)
#' summary(mod1)
#' plot(mod1)
#' plot(mod1, type = 'trace')
#'
#' \donttest{
#' (mod2 <- mirt(data, 1, SE = TRUE)) #standard errors via the Oakes method
#' (mod2 <- mirt(data, 1, SE = TRUE, SE.type = 'SEM')) #standard errors with SEM method
#' coef(mod2)
#' (mod3 <- mirt(data, 1, SE = TRUE, SE.type = 'Richardson')) #with numerical Richardson method
#' residuals(mod1)
#' plot(mod1) #test score function
#' plot(mod1, type = 'trace') #trace lines
#' plot(mod2, type = 'info') #test information
#' plot(mod2, MI=200) #expected total score with 95% confidence intervals
#'
#' # estimated 3PL model for item 5 only
#' (mod1.3PL <- mirt(data, 1, itemtype = c('2PL', '2PL', '2PL', '2PL', '3PL')))
#' coef(mod1.3PL)
#'
#' # internally g and u pars are stored as logits, so usually a good idea to include normal prior
#' #  to help stabilize the parameters. For a value around .182 use a mean
#' #  of -1.5 (since 1 / (1 + exp(-(-1.5))) == .182)
#' model <- 'F = 1-5
#'          PRIOR = (5, g, norm, -1.5, 3)'
#' mod1.3PL.norm <- mirt(data, model, itemtype = c('2PL', '2PL', '2PL', '2PL', '3PL'))
#' coef(mod1.3PL.norm)
#' #limited information fit statistics
#' M2(mod1.3PL.norm)
#'
#' # unidimensional ideal point model
#' idealpt <- mirt(data, 1, itemtype = 'ideal')
#' plot(idealpt, type = 'trace', facet_items = TRUE)
#' plot(idealpt, type = 'trace', facet_items = FALSE)
#'
#' # two factors (exploratory)
#' mod2 <- mirt(data, 2)
#' coef(mod2)
#' summary(mod2, rotate = 'oblimin') #oblimin rotation
#' residuals(mod2)
#' plot(mod2)
#' plot(mod2, rotate = 'oblimin')
#'
#' anova(mod1, mod2) #compare the two models
#' scoresfull <- fscores(mod2) #factor scores for each response pattern
#' head(scoresfull)
#' scorestable <- fscores(mod2, full.scores = FALSE) #save factor score table
#' head(scorestable)
#'
#' # confirmatory (as an example, model is not identified since you need 3 items per factor)
#' # Two ways to define a confirmatory model: with mirt.model, or with a string
#'
#' # these model definitions are equivalent
#' cmodel <- mirt.model('
#'    F1 = 1,4,5
#'    F2 = 2,3')
#' cmodel2 <- 'F1 = 1,4,5
#'             F2 = 2,3'
#'
#' cmod <- mirt(data, cmodel)
#' # cmod <- mirt(data, cmodel2) # same as above
#' coef(cmod)
#' anova(cmod, mod2)
#' # check if identified by computing information matrix
#' (cmod <- mirt(data, cmodel, SE = TRUE))
#'
#' ###########
#' # data from the 'ltm' package in numeric format
#' itemstats(Science)
#'
#' pmod1 <- mirt(Science, 1)
#' plot(pmod1)
#' plot(pmod1, type = 'trace')
#' plot(pmod1, type = 'itemscore')
#' summary(pmod1)
#'
#' # Constrain all slopes to be equal with the constrain = list() input or mirt.model() syntax
#' # first obtain parameter index
#' values <- mirt(Science,1, pars = 'values')
#' values #note that slopes are numbered 1,5,9,13, or index with values$parnum[values$parname == 'a1']
#' (pmod1_equalslopes <- mirt(Science, 1, constrain = list(c(1,5,9,13))))
#' coef(pmod1_equalslopes)
#'
#' # using mirt.model syntax, constrain all item slopes to be equal
#' model <- 'F = 1-4
#'           CONSTRAIN = (1-4, a1)'
#' (pmod1_equalslopes <- mirt(Science, model))
#' coef(pmod1_equalslopes)
#'
#' coef(pmod1_equalslopes)
#' anova(pmod1_equalslopes, pmod1) #significantly worse fit with almost all criteria
#'
#' pmod2 <- mirt(Science, 2)
#' summary(pmod2)
#' plot(pmod2, rotate = 'oblimin')
#' itemplot(pmod2, 1, rotate = 'oblimin')
#' anova(pmod1, pmod2)
#'
#' # unidimensional fit with a generalized partial credit and nominal model
#' (gpcmod <- mirt(Science, 1, 'gpcm'))
#' coef(gpcmod)
#'
#' # for the nominal model the lowest and highest categories are assumed to be the
#' #  theoretically lowest and highest categories that related to the latent trait(s)
#' (nomod <- mirt(Science, 1, 'nominal'))
#' coef(nomod) #ordering of ak values suggest that the items are indeed ordinal
#' anova(gpcmod, nomod)
#' itemplot(nomod, 3)
#'
#' # generalized graded unfolding model
#' (ggum <- mirt(Science, 1, 'ggum'))
#' coef(ggum, simplify=TRUE)
#' plot(ggum)
#' plot(ggum, type = 'trace')
#' plot(ggum, type = 'itemscore')
#'
#' # monotonic polyomial models
#' (monopoly <- mirt(Science, 1, 'monopoly'))
#' coef(monopoly, simplify=TRUE)
#' plot(monopoly)
#' plot(monopoly, type = 'trace')
#' plot(monopoly, type = 'itemscore')
#'
#' # unipolar IRT model
#' unimod <- mirt(Science, itemtype = 'ULL')
#' coef(unimod, simplify=TRUE)
#' plot(unimod)
#' plot(unimod, type = 'trace')
#' itemplot(unimod, 1)
#'
#' # following use the correct log-normal density for latent trait
#' itemfit(unimod)
#' M2(unimod, type = 'C2')
#' fs <- fscores(unimod)
#' hist(fs, 20)
#' fscores(unimod, method = 'EAPsum', full.scores = FALSE)
#'
#' ## example applying survey weights.
#' # weight the first half of the cases to be more representative of population
#' survey.weights <- c(rep(2, nrow(Science)/2), rep(1, nrow(Science)/2))
#' survey.weights <- survey.weights/sum(survey.weights) * nrow(Science)
#' unweighted <- mirt(Science, 1)
#' weighted <- mirt(Science, 1, survey.weights=survey.weights)
#'
#' # as sampling weights, with robust standard errors
#' sampling <- mirt(Science, 1, survey.weights=survey.weights,
#'                  survey.weights.type='sampling', SE=TRUE)
#' coef(sampling, printSE=TRUE)
#'
#' ###########
#' # empirical dimensionality testing that includes 'guessing'
#'
#' data(SAT12)
#' data <- key2binary(SAT12,
#'   key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' itemstats(data)
#'
#' mod1 <- mirt(data, 1)
#' extract.mirt(mod1, 'time') #time elapsed for each estimation component
#'
#' # optionally use Newton-Raphson for (generally) faster convergence in the M-step's
#' mod1 <- mirt(data, 1, optimizer = 'NR')
#' extract.mirt(mod1, 'time')
#'
#' }
#'
#' \dontrun{
#' mod2 <- mirt(data, 2, optimizer = 'NR')
#' # difficulty converging with reduced quadpts, reduce TOL
#' mod3 <- mirt(data, 3, TOL = .001, optimizer = 'NR')
#' anova(mod1,mod2)
#' anova(mod2, mod3) #negative AIC, 2 factors probably best
#'
#' # same as above, but using the QMCEM method for generally better accuracy in mod3
#' mod3 <- mirt(data, 3, method = 'QMCEM', TOL = .001, optimizer = 'NR')
#' anova(mod2, mod3)
#' }
#'
#' \donttest{
#'
#' # with fixed guessing parameters
#' mod1g <- mirt(data, 1, item_args = list(guess = .1))
#' coef(mod1g)
#'
#' ###########
#' # graded rating scale example
#'
#' # make some data
#' set.seed(1234)
#' a <- matrix(rep(1, 10))
#' d <- matrix(c(1,0.5,-.5,-1), 10, 4, byrow = TRUE)
#' c <- seq(-1, 1, length.out=10)
#' data <- simdata(a, d + c, 2000, itemtype = rep('graded',10))
#' itemstats(data)
#'
#' mod1 <- mirt(data, 1)
#' mod2 <- mirt(data, 1, itemtype = 'grsm')
#' coef(mod2)
#' anova(mod2, mod1) #not sig, mod2 should be preferred
#' itemplot(mod2, 1)
#' itemplot(mod2, 5)
#' itemplot(mod2, 10)
#'
#' ###########
#' # 2PL nominal response model example (Suh and Bolt, 2010)
#' data(SAT12)
#' SAT12[SAT12 == 8] <- NA #set 8 as a missing value
#' head(SAT12)
#'
#' # correct answer key
#' key <- c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5)
#' scoredSAT12 <- key2binary(SAT12, key)
#' mod0 <- mirt(scoredSAT12, 1)
#'
#' # for first 5 items use 2PLNRM and nominal
#' scoredSAT12[,1:5] <- as.matrix(SAT12[,1:5])
#' mod1 <- mirt(scoredSAT12, 1, c(rep('nominal',5),rep('2PL', 27)))
#' mod2 <- mirt(scoredSAT12, 1, c(rep('2PLNRM',5),rep('2PL', 27)), key=key)
#' coef(mod0)$Item.1
#' coef(mod1)$Item.1
#' coef(mod2)$Item.1
#' itemplot(mod0, 1)
#' itemplot(mod1, 1)
#' itemplot(mod2, 1)
#'
#' # compare added information from distractors
#' Theta <- matrix(seq(-4,4,.01))
#' par(mfrow = c(2,3))
#' for(i in 1:5){
#'     info <- iteminfo(extract.item(mod0,i), Theta)
#'     info2 <- iteminfo(extract.item(mod2,i), Theta)
#'     plot(Theta, info2, type = 'l', main = paste('Information for item', i), ylab = 'Information')
#'     lines(Theta, info, col = 'red')
#' }
#' par(mfrow = c(1,1))
#'
#' # test information
#' plot(Theta, testinfo(mod2, Theta), type = 'l', main = 'Test information', ylab = 'Information')
#' lines(Theta, testinfo(mod0, Theta), col = 'red')
#'
#' ###########
#' # Thissen and Steinberg (1984) multiple-choice model for the first 5 items,
#' # using weakly informative priors for the "don't know" (DK) parameters
#'
#' itemtype <- c(rep('mcm', 5), rep('2PL', 27))
#' sv <- mirt(scoredSAT12, 1, itemtype, key=key, pars='values')
#' subset(sv, item == 'Item.1') # item.1 parameters
#'
#' # put weak priors on t and d parameters in whole test
#' pick <- sv$class == 'mcm' & sv$est & grepl('^[td][0-9]', sv$parname)
#' sv$prior.type[pick] <- 'norm'
#' sv$prior_1[pick] <- 0
#' sv$prior_2[pick] <- ifelse(substr(sv$parname[pick], 1, 1) == 't', 1, 2)
#'
#' mcmmod <- mirt(scoredSAT12, 1, itemtype, key=key, pars=sv)
#' coef(mcmmod, simplify=TRUE)
#' coef(mcmmod)$Item.1
#' coef(mcmmod, IRTpars=TRUE)$Item.1 # original parameterization (a0, c0 for DK category)
#' itemplot(mcmmod, 1)
#'
#' ###########
#' # Binomial trials model (Spray, 1990) for the number of successes in 10 attempts
#' set.seed(1234)
#' N <- 2000
#' theta <- rnorm(N, sd = 1.2)
#' d <- c(-1.5, -.5, 0, .5, 1.5)
#' dat <- sapply(d, function(d) rbinom(N, size = 10, prob = plogis(theta + d)))
#' colnames(dat) <- paste0('Task', 1:5)
#' head(dat)
#'
#' # customK declares the 11 possible counts (0-10), including any that were not observed
#' btmmod <- mirt(dat, 1, 'btm', technical = list(customK = rep(11, 5)))
#' coef(btmmod, simplify = TRUE)
#'
#' # Spray's one-parameter model: slopes fixed to 1 and the latent variance freed
#' model <- 'F = 1-5
#'           START = (1-5, a1, 1)
#'           FIXED = (1-5, a1)
#'           FREE = (GROUP, COV_11)'
#' spray <- mirt(dat, model, 'btm', technical = list(customK = rep(11, 5)))
#' coef(spray, simplify = TRUE, IRTpars = TRUE)
#' anova(spray, btmmod)
#'
#' # spline success probability functions (monotonic I-spline for the first task)
#' splmod <- mirt(dat, 1, 'btmspline', technical = list(customK = rep(11, 5)),
#'                spline_args = list(Task1 = list(fun = 'iSpline', df = 4)))
#' anova(btmmod, splmod)
#' itemplot(splmod, 1, type = 'score')
#'
#' # inverse binomial model: attempts continue until 'size' successes (failures recorded)
#' size <- c(3, 5, 5, 8, 10)
#' a <- matrix(c(1, 1.3, .8, 1.1, 1.5))
#' d <- matrix(c(.5, 0, 1, .2, -.3))
#' ibm_args <- setNames(lapply(size, function(r) list(size = r)), paste0('Item_', 1:5))
#' dat <- simdata(a, d, N = 1000, itemtype = 'ibm', item_args = ibm_args)
#' ibmmod <- mirt(dat, 1, 'ibm', item_args = ibm_args)
#' coef(ibmmod, simplify = TRUE, IRTpars = TRUE)
#' itemplot(ibmmod, 1, type = 'score')
#'
#' ###########
#' # continuous response model (Wang and Zeng, 1998) for 0-100 visual analogue scales
#' set.seed(1)
#' N <- 1000
#' theta <- rnorm(N)
#' a <- c(1, 1.5, 2, .8); b <- c(-.5, 0, .5, 1); alpha <- c(1, .8, 1.2, .5)
#' z <- sapply(1:4, function(j) alpha[j] * (theta - b[j]) + rnorm(N, 0, alpha[j] / a[j]))
#' vas <- data.frame(100 * plogis(z))
#' bounds <- setNames(rep(list(list(bounds = c(0, 100))), 4), colnames(vas))
#' crmmod <- mirt(vas, 1, 'crm', item_args = bounds)
#' coef(crmmod, simplify = TRUE, IRTpars = TRUE)
#'
#' # combined with dichotomous items measuring the same trait
#' dich <- simdata(matrix(1.2, 5), matrix(seq(-1, 1, length.out = 5)), N,
#'                 itemtype = '2PL', Theta = matrix(theta))
#' dat <- cbind(vas, dich)
#' mixmod <- mirt(dat, 1, c(rep('crm', 4), rep('2PL', 5)), item_args = bounds)
#' coef(mixmod, simplify = TRUE)
#' head(fscores(mixmod, full.scores.SE = TRUE))
#' itemplot(mixmod, 1)  # conditional quantiles of the responses
#' plot(mixmod, type = 'infoSE')
#'
#' ###########
#' # Continuation ratio (CR) models via the sequential itemtypes
#' crmod <- mirt(Science, 1, 'sequential') # forward logit CR model
#' coef(crmod, simplify = TRUE, IRTpars = TRUE) # step difficulties b = -d/a
#'
#' # same link and direction options for all items
#' cr_args <- function(...) setNames(rep(list(list(...)), ncol(Science)), colnames(Science))
#' crcll <- mirt(Science, 1, 'sequential', item_args = cr_args(link = 'cloglog'))
#' crback <- mirt(Science, 1, 'sequential', item_args = cr_args(direction = 'backward'))
#' anova(crmod, crcll)
#' anova(crmod, crback)
#'
#' # generalized CR model with step-specific slopes
#' gcrmod <- mirt(Science, 1, 'gsequential')
#' coef(gcrmod, simplify = TRUE)
#' anova(crmod, gcrmod)
#' itemplot(gcrmod, 1)
#'
#' ###########
#' # Count data models for the number of responses in a fixed time
#' set.seed(1)
#' N <- 1000
#' theta <- rnorm(N)
#' d <- c(1, 1.5, 2, 2.5, 3)
#' dat <- sapply(d, function(d) rnbinom(N, size = 5, mu = exp(.3 * theta + d)))
#' colnames(dat) <- paste0('Count', 1:5)
#'
#' rpcm <- mirt(dat, 1, 'rpcm') # Rasch Poisson counts model
#' pois <- mirt(dat, 1, 'poisson')
#' nb <- mirt(dat, 1, 'negbin')
#' coef(nb, simplify = TRUE, IRTpars = TRUE) # alpha = 1/size = .2
#' anova(rpcm, pois)
#' anova(pois, nb)
#' itemplot(nb, 1, type = 'score')
#'
#' \donttest{
#' # Conway-Maxwell-Poisson counts model (log_nu < 0 indicates overdispersion)
#' cmp <- mirt(dat, 1, 'cmp')
#' coef(cmp, simplify = TRUE)
#' anova(cmp, nb)
#' }
#'
#' ###########
#' # using the MH-RM algorithm
#' data(LSAT7)
#' fulldata <- expand.table(LSAT7)
#' (mod1 <- mirt(fulldata, 1, method = 'MHRM'))
#'
#' # Confirmatory models
#'
#' # simulate data
#' a <- matrix(c(
#' 1.5,NA,
#' 0.5,NA,
#' 1.0,NA,
#' 1.0,0.5,
#'  NA,1.5,
#'  NA,0.5,
#'  NA,1.0,
#'  NA,1.0),ncol=2,byrow=TRUE)
#'
#' d <- matrix(c(
#' -1.0,NA,NA,
#' -1.5,NA,NA,
#'  1.5,NA,NA,
#'  0.0,NA,NA,
#' 3.0,2.0,-0.5,
#' 2.5,1.0,-1,
#' 2.0,0.0,NA,
#' 1.0,NA,NA),ncol=3,byrow=TRUE)
#'
#' sigma <- diag(2)
#' sigma[1,2] <- sigma[2,1] <- .4
#' items <- c(rep('2PL',4), rep('graded',3), '2PL')
#' dataset <- simdata(a,d,2000,items,sigma)
#'
#' # analyses
#' # CIFA for 2 factor crossed structure
#'
#' model.1 <- '
#'   F1 = 1-4
#'   F2 = 4-8
#'   COV = F1*F2'
#'
#' # compute model, and use parallel computation of the log-likelihood
#' if(interactive()) mirtCluster()
#' mod1 <- mirt(dataset, model.1, method = 'MHRM')
#' coef(mod1)
#' summary(mod1)
#' residuals(mod1)
#'
#' }
#'
#' \dontrun{
#' #####
#' # bifactor
#' model.3 <- '
#'   G = 1-8
#'   F1 = 1-4
#'   F2 = 5-8'
#'
#' mod3 <- mirt(dataset,model.3, method = 'MHRM')
#' coef(mod3)
#' summary(mod3)
#' residuals(mod3)
#' anova(mod1,mod3)
#' }
#'
#' \donttest{
#'
#' #####
#' # polynomial/combinations
#' data(SAT12)
#' data <- key2binary(SAT12,
#'                   key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#'
#' model.quad <- '
#'        F1 = 1-32
#'   (F1*F1) = 1-32'
#'
#'
#' model.combo <- '
#'        F1 = 1-16
#'        F2 = 17-32
#'   (F1*F2) = 1-8'
#'
#' (mod.quad <- mirt(data, model.quad))
#' summary(mod.quad)
#' (mod.combo <- mirt(data, model.combo))
#' anova(mod.combo, mod.quad)
#'
#' # non-linear item and test plots
#' plot(mod.quad)
#' plot(mod.combo, type = 'SE')
#' itemplot(mod.quad, 1, type = 'score')
#' itemplot(mod.combo, 2, type = 'score')
#' itemplot(mod.combo, 2, type = 'infocontour')
#'
#' ## empirical histogram examples (normal, skew and bimodality)
#' # make some data
#' set.seed(1234)
#' a <- matrix(rlnorm(50, .2, .2))
#' d <- matrix(rnorm(50))
#' ThetaNormal <- matrix(rnorm(2000))
#' ThetaBimodal <- scale(matrix(c(rnorm(1000, -2), rnorm(1000,2)))) #bimodal
#' ThetaSkew <- scale(matrix(rchisq(2000, 3))) #positive skew
#' datNormal <- simdata(a, d, 2000, itemtype = '2PL', Theta=ThetaNormal)
#' datBimodal <- simdata(a, d, 2000, itemtype = '2PL', Theta=ThetaBimodal)
#' datSkew <- simdata(a, d, 2000, itemtype = '2PL', Theta=ThetaSkew)
#'
#' normal <- mirt(datNormal, 1, dentype = "empiricalhist")
#' plot(normal, type = 'empiricalhist')
#' histogram(ThetaNormal, breaks=30)
#'
#' bimodal <- mirt(datBimodal, 1, dentype = "empiricalhist")
#' plot(bimodal, type = 'empiricalhist')
#' histogram(ThetaBimodal, breaks=30)
#'
#' skew <- mirt(datSkew, 1, dentype = "empiricalhist")
#' plot(skew, type = 'empiricalhist')
#' histogram(ThetaSkew, breaks=30)
#'
#' #####
#' # non-linear parameter constraints with Rsolnp package (nloptr supported as well):
#' # Find Rasch model subject to the constraint that the intercepts sum to 0
#'
#' dat <- expand.table(LSAT6)
#' itemstats(dat)
#'
#' # free latent mean and variance terms
#' model <- 'Theta = 1-5
#'           MEAN = Theta
#'           COV = Theta*Theta'
#'
#' # view how vector of parameters is organized internally
#' sv <- mirt(dat, model, itemtype = 'Rasch', pars = 'values')
#' sv[sv$est, ]
#'
#' # constraint: create function for solnp to compute constraint, and declare value in eqB
#' eqfun <- function(p, optim_args) sum(p[1:5]) #could use browser() here, if it helps
#' LB <- c(rep(-15, 6), 1e-4) # more reasonable lower bound for variance term
#'
#' mod <- mirt(dat, model, pars=sv, itemtype = 'Rasch', optimizer = 'solnp',
#'    solnp_args=list(eqfun=eqfun, eqB=0, LB=LB))
#' print(mod)
#' coef(mod)
#' (ds <- sapply(coef(mod)[1:5], function(x) x[,'d']))
#' sum(ds)
#'
#' # same likelihood location as: mirt(dat, 1, itemtype = 'Rasch')
#'
#'
#' #######
#' # Latent regression Rasch model, followed by factor score regression
#'
#' # Example assumes that exogenous variables relate to latent trait,
#' # and latent trait related to endogenous variables not included in the
#' # measurement model. Equates to the following structure
#' #
#' # Exogenous (X3 not related):
#' # Theta ~ beta*X1 + beta*X2 + 0*X3 + e
#' #
#' # Endogenous:
#' # Y0 ~ 0*Theta + e      (no relationship)
#' # Y1 ~ gamma*Theta + e
#' # Y2 ~ gamma*Theta + gamma*Theta^2 + e
#'
#' # generate suitable data
#' set.seed(1234)
#' N <- 1000
#'
#' # covariates (exogeneous variables for Theta)
#' X1 <- rnorm(N); X2 <- rnorm(N)
#' covdata <- data.frame(X1, X2, X3 = rnorm(N))
#' Theta <- matrix(0.2 * X1  -0.3 * X2 + rnorm(N, sd=sqrt(1 - .2^2 - .3^2)))
#' var(Theta)
#'
#' # relation to endogenous variables, Y1 and Y2, not included in measurement model
#' Y0 <- rnorm(N)   # no relationship
#' Y1 <- .5 * Theta + rnorm(N)
#' Y2 <- .5 * Theta + .25 * Theta^2 + rnorm(N)
#'
#' # true relationship between Y and Theta
#' lm(Y0 ~ Theta) |> summary()
#' lm(Y1 ~ Theta) |> summary()
#' lm(Y2 ~ Theta + I(Theta^2)) |> summary()
#'
#' # items and response data
#' a <- matrix(1, 20); d <- matrix(rnorm(20))
#' dat <- simdata(a, d, N, itemtype = '2PL', Theta=Theta)
#'
#' # unconditional Rasch model
#' mod0 <- mirt(dat, 1, 'Rasch', SE=TRUE)
#' coef(mod0, printSE=TRUE)
#'
#' #######
#' # For exogenous predictor variables (e.g., Theta ~ X1 + X2 + e)
#' #   include directly in model, and perform LR/Wald tests
#' #######
#' #
#' # conditional model using X1, X2, and X3 (bad) as predictors of Theta
#' mod1 <- mirt(dat, 1, 'Rasch', covdata=covdata, formula = ~ X1 + X2 + X3, SE=TRUE)
#' coef(mod1, printSE=TRUE)
#' coef(mod1, simplify=TRUE)
#' anova(mod0, mod1)  # jointly significant predictors of theta
#'
#' # large sample z-ratios and p-values via Wald tests
#' cfs <- coef(mod1, printSE=TRUE)
#' (z <- cfs$lr.betas[[1]] / cfs$lr.betas[[2]])
#' ps <- round(pnorm(abs(z[,1]), lower.tail=FALSE)*2, 3)
#' names(ps) <- paste0('p.', names(ps))
#' ps
#'
#' # drop X3 predictor for nested LR comparison
#' mod1b <- mirt(dat, 1, 'Rasch', covdata=covdata, formula = ~ X1 + X2)
#' anova(mod1b, mod1)  # same information as Wald test
#'
#' #####
#' # For exogenous Y's, treat scores as in factor score regression.
#' #  However, update the VCOV/SEs and R^2 as the regression
#' #  assumes the scores in the IV side are error-free (too optimistic)
#' #####
#'
#' # EAP estimates and SEs
#' fs <- fscores(mod1b, full.scores.SE=TRUE)
#' theta <- fs[,1]
#'
#' # relationship with endogenous Y variable
#' summary(lmmod0 <- lm(Y0 ~ theta))
#' summary(lmmod1 <- lm(Y1 ~ theta))
#' summary(lmmod2 <- lm(Y2 ~ theta + I(theta^2)))
#'
#' # improve SEs/R^2 in regression model by accounting for unreliability
#' (rxx <- empirical_rxx(fs))
#'
#' # updates most lm() output, but not everything (do not use for other purposes!)
#' update.summary <- function(lmmod, rxx){
#'   so <- summary(lmmod)
#'   so$r.squared <- so$r.squared / rxx
#'   so$adj.r.squared <- so$adj.r.squared / rxx
#'   so$cov.unscaled  <- vcov(lmmod) / rxx
#'   so$coefficients[,2] <- sqrt(diag(so$cov.unscaled))
#'   so$coefficients[,3] <- so$coefficients[,1] / so$coefficients[,2]
#'   so$coefficients[,4] <- pt(abs(so$coefficients[,3]), df=lmmod$df.residual,
#'     lower.tail = FALSE) * 2
#'   so
#' }
#'
#' update.summary(lmmod0, rxx)
#' update.summary(lmmod1, rxx)
#' update.summary(lmmod2, rxx)
#'
#'
#' ############
#' # Example using Gauss-Hermite quadrature with custom input functions
#'
#' \dontrun{
#' library(fastGHQuad)
#' data(SAT12)
#' data <- key2binary(SAT12,
#'                    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' GH <- gaussHermiteData(50)
#' Theta <- matrix(GH$x)
#'
#' # This prior works for uni- and multi-dimensional models
#' prior <- function(Theta, Etable){
#'     P <- grid <- GH$w / sqrt(pi)
#'     if(ncol(Theta) > 1)
#'         for(i in 2:ncol(Theta))
#'             P <- expand.grid(P, grid)
#'      if(!is.vector(P)) P <- apply(P, 1, prod)
#'      P
#' }
#'
#' GHmod1 <- mirt(data, 1, optimizer = 'NR',
#'               technical = list(customTheta = Theta, customPriorFun = prior))
#' coef(GHmod1, simplify=TRUE)
#'
#' Theta2 <- as.matrix(expand.grid(Theta, Theta))
#' GHmod2 <- mirt(data, 2, optimizer = 'NR', TOL = .0002,
#'               technical = list(customTheta = Theta2, customPriorFun = prior))
#' summary(GHmod2, suppress=.2)
#' }
#'
#' ############
#' # Davidian curve example
#'
#' dat <- key2binary(SAT12,
#'                    key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' dav <- mirt(dat, 1, dentype = 'Davidian-4') # use four smoothing parameters
#' plot(dav, type = 'Davidian') # shape of latent trait distribution
#' coef(dav, simplify=TRUE)
#'
#' fs <- fscores(dav) # assume normal prior
#' fs2 <- fscores(dav, use_dentype_estimate=TRUE) # use Davidian estimated prior shape
#' head(cbind(fs, fs2))
#'
#' itemfit(dav) # assume normal prior
#' itemfit(dav, use_dentype_estimate=TRUE) # use Davidian estimated prior shape
#'
#' ############
#' # Unfolding models
#'
#' # polytomous hyperbolic cosine model with
#' #  estimated latitude of acceptance (rho parameters)
#' mod <- mirt(Science, model=1, itemtype = 'hcm')
#' coef(mod, simplify=TRUE)$items
#' coef(mod, simplify=TRUE, IRTpars=TRUE)$items
#'
#' plot(mod)
#' plot(mod, type = 'trace')
#' plot(mod, type = 'itemscore')
#'
#' # EAP estimates
#' fs <- fscores(mod)
#' head(fs)
#'
#' itemfit(mod)
#' M2(mod, type = 'C2')
#'
#' ###########
#' # 5PL and restricted 5PL example
#' dat <- expand.table(LSAT7)
#'
#' mod2PL <- mirt(dat)
#' mod2PL
#'
#' # Following does not converge without including strong priors
#' # mod5PL <- mirt(dat, itemtype = '5PL')
#' # mod5PL
#'
#' # restricted version of 5PL (asymmetric 2PL)
#' model <- 'Theta = 1-5
#'           FIXED = (1-5, g), (1-5, u)'
#'
#' mod2PL_asym <- mirt(dat, model=model, itemtype = '5PL')
#' mod2PL_asym
#' coef(mod2PL_asym, simplify=TRUE)
#' coef(mod2PL_asym, simplify=TRUE, IRTpars=TRUE)
#'
#' # no big difference statistically or visually
#' anova(mod2PL, mod2PL_asym)
#' plot(mod2PL, type = 'trace')
#' plot(mod2PL_asym, type = 'trace')
#'
#'
#' ###################
#' # LLTM example
#'
#' a <- matrix(rep(1,30))
#' d <- rep(c(1,0, -1),each = 10)  # first easy, then medium, last difficult
#' dat <- simdata(a, d, 1000, itemtype = '2PL')
#'
#' # unconditional model for intercept comparisons
#' mod <- mirt(dat, itemtype = 'Rasch')
#' coef(mod, simplify=TRUE)
#'
#' # Suppose that the first 10 items were suspected to be easy, followed by 10 medium difficulty items,
#' # then finally the last 10 items are difficult,
#' # and we wish to test this item structure hypothesis (more intercept designs are possible
#' # by including more columns).
#' itemdesign <- data.frame(difficulty =
#'    factor(c(rep('easy', 10), rep('medium', 10), rep('hard', 10))))
#' rownames(itemdesign) <- colnames(dat)
#' itemdesign
#'
#' # LLTM with mirt()
#' lltm <- mirt(dat, itemtype = 'Rasch', SE=TRUE,
#'    item.formula = ~ 0 + difficulty, itemdesign=itemdesign)
#' coef(lltm, simplify=TRUE)
#' coef(lltm, printSE=TRUE)
#' anova(lltm, mod)  # models fit effectively the same; hence, intercept variability well captured
#'
#' # additional information for LLTM
#' plot(lltm)
#' plot(lltm, type = 'trace')
#' itemplot(lltm, item=1)
#' itemfit(lltm)
#' head(fscores(lltm))  #EAP estimates
#' fscores(lltm, method='EAPsum', full.scores=FALSE)
#' M2(lltm) # goodness of fit
#' head(personfit(lltm))
#' residuals(lltm)
#'
#' # intercept across items also possible by removing ~ 0 portion, just interpreted differently
#' lltm.int <- mirt(dat, itemtype = 'Rasch',
#'    item.formula = ~ difficulty, itemdesign=itemdesign)
#' anova(lltm, lltm.int) # same
#' coef(lltm.int, simplify=TRUE)
#'
#' # using unconditional modeling for first four items
#' itemdesign.sub <- itemdesign[5:nrow(itemdesign), , drop=FALSE]
#' itemdesign.sub    # note that rownames are required in this case
#' lltm.4 <- mirt(dat, itemtype = 'Rasch',
#'    item.formula = ~ 0 + difficulty, itemdesign=itemdesign.sub)
#' coef(lltm.4, simplify=TRUE) # first four items are the standard Rasch
#' anova(lltm, lltm.4) # similar fit, hence more constrained model preferred
#'
#' # LLTM with mixedmirt() (more flexible in general, but slower)
#' LLTM <- mixedmirt(dat, model=1, fixed = ~ 0 + difficulty,
#'                   itemdesign=itemdesign, SE=FALSE)
#' summary(LLTM)
#' coef(LLTM)
#' }
#'
#' \dontrun{
#'
#' # LLTM with random error estimate (not supported with mirt() )
#' LLTM.e <- mixedmirt(dat, model=1, fixed = ~ 0 + difficulty,
#'                   random = ~ 1|items, itemdesign=itemdesign, SE=FALSE)
#' coef(LLTM.e)
#'
#'
#' ###################
#' # General MLTM example (Embretson, 1984)
#'
#' set.seed(42)
#'
#' as <- matrix(rep(1,60), ncol=2)
#' as[11:18,1] <- as[1:9,2] <- 0
#' d1 <- rep(c(3,1),each = 6)  # first easy, then medium, last difficult for first trait
#' d2 <- rep(c(0,1,2),times = 4)    # difficult to easy
#' d <- rnorm(18)
#' ds <- rbind(cbind(d1=NA, d2=d), cbind(d1, d2))
#' (pars <- data.frame(a=as, d=ds))
#' dat <- simdata(as, ds, 2500,
#'   itemtype = c(rep('dich', 18), rep('partcomp', 12)))
#' itemstats(dat)
#'
#' # unconditional model
#' syntax <- "theta1 = 1-9, 19-30
#'            theta2 = 10-30
#'            COV = theta1*theta2"
#' itemtype <- c(rep('Rasch', 18), rep('PC1PL', 12))
#' mod <- mirt(dat, syntax, itemtype=itemtype)
#' coef(mod, simplify=TRUE)
#' data.frame(est=coef(mod, simplify=TRUE)$items, pop=data.frame(a=as, d=ds))
#' itemplot(mod, 1)
#' itemplot(mod, 30)
#'
#' # MLTM design only for PC1PL items
#' itemdesign <- data.frame(t1_difficulty= factor(d1, labels=c('medium', 'easy')),
#'                         t2_difficulty=factor(d2, labels=c('hard', 'medium', 'easy')))
#' rownames(itemdesign) <- colnames(dat)[19:30]
#' itemdesign
#'
#' # fit MLTM design, leaving first 18 items as 'Rasch' type
#' mltm <- mirt(dat, syntax, itemtype=itemtype, itemdesign=itemdesign,
#'              item.formula = list(theta1 ~ 0 + t1_difficulty,
#'                                  theta2 ~ 0 + t2_difficulty), SE=TRUE)
#' coef(mltm, simplify=TRUE)
#' coef(mltm, printSE=TRUE)
#' anova(mltm, mod) # similar fit; hence more constrained version preferred
#' M2(mltm) # goodness of fit
#' head(personfit(mltm))
#' residuals(mltm)
#'
#' # EAP estimates
#' fscores(mltm) |> head()
#'
#' }
mirt <- function(data, model = 1, itemtype = NULL, item_args = list(), SE = FALSE,
                 covdata = NULL, formula = NULL, itemdesign=NULL, item.formula = NULL,
                 SE.type = 'Oakes', method = 'EM',
                 optimizer = NULL, dentype = 'Gaussian',
                 pars = NULL, constrain = NULL,
                 calcNull = FALSE, draws = 5000, survey.weights = NULL,
                 survey.weights.type = 'frequency',
                 quadpts = NULL, TOL = NULL, key = NULL,
                 large = FALSE, GenRandomPars = FALSE,
                 accelerate = 'Ramsay', verbose = interactive(),
                 solnp_args = list(), nloptr_args = list(), spline_args = list(),
                 control = list(), technical = list(), ...)
{
    Call <- match.call()
    check_dots(names(list(...)), 'mirt', technical)
    latent.regression <- latentRegression_obj(data=data, covdata=covdata,
                                              dentype=dentype, formula=formula, method=method,
                                              survey.weights=survey.weights)
    if(!is.null(latent.regression$data)){
        data <- latent.regression$data
        survey.weights <- latent.regression$survey.weights
    }
    mixed.design <- make.mixed.design(item.formula=item.formula,
                                      itemdesign=itemdesign, data=data)
    # mixture models estimate the class memberships, so use the same single
    # 'full' group that multipleGroup() uses for them
    group <- rep(if(grepl('mixture', dentype[1L])) 'full' else 'all', nrow(data))
    mod <- ESTIMATION(data=data, model=model, group=group,
                      itemtype=itemtype, item_args=item_args,
                      pars=pars, method=method, constrain=constrain, SE=SE, TOL=TOL,
                      quadpts=quadpts, mixed.design=mixed.design,
                      technical=technical, verbose=verbose, survey.weights=survey.weights,
                      survey.weights.type=survey.weights.type,
                      calcNull=calcNull, SE.type=SE.type, large=large, key=key,
                      accelerate=accelerate, draws=draws,
                      GenRandomPars=GenRandomPars, optimizer=optimizer,
                      solnp_args=solnp_args, nloptr_args=nloptr_args,
                      latent.regression=latent.regression,
                      control=control, spline_args=spline_args,
                      dentype=dentype, ...)
    if(is(mod, 'SingleGroupClass') || is(mod, 'MixtureClass'))
        mod@Call <- Call
    return(mod)
}
