#' Multidimensional item response theory in R
#'
#' Fits, evaluates, and applies item response theory (IRT) models to dichotomous, polytomous, and
#' other types of item response data, using one or more latent traits. The main functions are:
#'
#' \describe{
#'   \item{\code{\link{mirt}}}{exploratory and confirmatory IRT models for a single group}
#'   \item{\code{\link{bfactor}}}{bifactor and two-tier models (e.g., for testlets)}
#'   \item{\code{\link{multipleGroup}}}{multiple-group and mixture models, including the study of
#'     differential item functioning (see also \code{\link{DIF}} and \code{\link{DRF}})}
#'   \item{\code{\link{mixedmirt}}}{models with person and item covariates, and random effects}
#'   \item{\code{\link{mdirt}}}{latent class, DINA, DINO, and other models with discrete latent
#'     variables}
#' }
#'
#' The item response models that these functions can fit, and advice on choosing between them, are
#' described in \code{\link{itemtypes}}.
#'
#' After fitting a model, common next steps are to inspect the parameters
#' (\code{\link{coef-method}} and \code{\link{summary-method}}), evaluate the fit
#' (\code{\link{M2}}, \code{\link{itemfit}}, and \code{\link{personfit}}), plot the results
#' (\code{\link{plot-method}} and \code{\link{itemplot}}), and estimate scores for each person
#' (\code{\link{fscores}}).
#'
#' Users interested in the most recent version of this package can visit
#' \url{https://github.com/philchalmers/mirt} and follow the instructions
#' for installing the package from source. Questions regarding the package can
#' be sent to the mirt-package Google Group, located at
#' \url{https://groups.google.com/forum/#!forum/mirt-package}. User contributed files,
#' workshop files, and evaluated help files are also available on the package wiki
#' (\url{https://github.com/philchalmers/mirt/wiki}).
#'
#'
#'
#' @name mirt-package
#' @title Multidimensional item response theory in R
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @useDynLib mirt
#' @import stats lattice GPArotation Rcpp stats4 methods mgcv splines vegan dcurver pbapply
#' @importFrom utils write.table flush.console packageVersion capture.output head tail
#' @importFrom gridExtra grid.arrange
#' @importFrom graphics symbols
#' @importFrom Deriv Deriv
#' @importFrom SimDesign manageWarnings
#' @importFrom splines2 iSpline
#' @exportMethod anova residuals summary logLik vcov
#' @references
#' Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
#' Package for the R Environment. \emph{Journal of Statistical Software, 48}(6), 1-29.
#' \doi{10.18637/jss.v048.i06}
#' @keywords package
NULL

#' Science: attitudes toward science and technology
#'
#' Responses from 392 people to four items measuring attitudes toward science and
#' technology, each with four ordered categories. The data were borrowed from the \code{ltm} package
#' (see the first example of its \code{grm()} function), where more complete documentation can be
#' found, and originate from Karlheinz and Melich (1992).
#'
#'
#' @name Science
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#'
#' Karlheinz, R. and Melich, A. (1992). Euro-Barometer 38.1:
#' \emph{Consumer Protection and Perceptions of Science and Technology}.
#' INRA (Europe), Brussels. [computer file]
#'
#' @keywords data
#' @examples
#'
#' \donttest{
#' itemstats(Science)
#'
#' mod <- mirt(Science, 1)
#' plot(mod, type = 'trace')
#' }
NULL

#' Simulated datasets for projective IRT DIF analyses
#'
#' Three simulated datasets for demonstrating how to test for DIF with projective IRT models
#' (see \code{\link{pirt}}), stored as a list. Each dataset contains a \code{group} variable
#' followed by the item responses.
#'
#' @name pirt_DIF
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#'
#' @keywords data
#' @examples
#'
#' \donttest{
#' data(pirt_DIF)
#'
#' # dataset 1
#' dat1 <- pirt_DIF$dat1
#' group <- dat1$group
#' dat <- dat1[,-1]
#' itemstats(dat, group=group)
#'
#' }
NULL

#' SLF: Social Life Feelings data
#'
#' Responses (endorsed or not endorsed) from 1490 German respondents to five statements about
#' perceptions of social life, analyzed by Bartholomew (1998).
#'
#' @name SLF
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Bartholomew, D., J. (1998). Scaling unobservable constructs in social science. Journal of the Royal
#' Statistical Society - Series C, 47, 1-13.
#' @keywords data
#' @examples
#'
#' \donttest{
#' # tabular format
#' data(SLF)
#' SLF
#'
#' # full dataset
#' full <- expand.table(SLF)
#' itemstats(full)
#'
#' mod <- mirt(full)
#' plot(mod, type = 'trace')
#'
#' }
NULL

#' SAT12: grade 12 science assessment test
#'
#' Responses to a 32-item multiple-choice science test (SAT) for grade 12 students, covering
#' chemistry, biology, and physics. Obtained from the TESTFACT manual (Wood et al., 2003). The
#' data contain the options that were selected, and must be scored before fitting models for
#' dichotomous items (see \code{\link{key2binary}}). The scoring key for these data is
#' [1, 4, 5, 2, 3, 1, 2, 1, 3, 1, 2, 4, 2, 1, 5, 3, 4, 4, 1, 4, 3, 3, 4, 1, 3, 5, 1, 3, 1, 5, 4, 5],
#' respectively. However, careful analysis using the nominal response model suggests that the
#' scoring key for item 32 may be incorrect, and should be changed from 5 to 3.
#'
#'
#' @name SAT12
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#'
#' Wood, R., Wilson, D. T., Gibbons, R. D., Schilling, S. G., Muraki, E., & Bock, R. D. (2003).
#' TESTFACT 4 for Windows: Test Scoring, Item Statistics, and Full-information Item Factor Analysis
#' [Computer software]. Lincolnwood, IL: Scientific Software International.
#'
#' @keywords data
#' @examples
#'
#' \donttest{
#'
#' itemstats(SAT12, use_ts = FALSE)
#'
#' # score the data (missing scored as 0)
#' head(SAT12)
#' dat <- key2binary(SAT12,
#'     key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' head(dat)
#' itemstats(dat)
#'
#' # score the data, missing (value of 8) treated as NA
#' SAT12missing <- SAT12
#' SAT12missing[SAT12missing == 8] <- NA
#' dat <- key2binary(SAT12missing,
#'     key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,5))
#' head(dat)
#'
#' # potentially better scoring for item 32 (based on nominal model finding)
#' dat <- key2binary(SAT12,
#'     key = c(1,4,5,2,3,1,2,1,3,1,2,4,2,1,5,3,4,4,1,4,3,3,4,1,3,5,1,3,1,5,4,3))
#'
#' # fit 2PL model to each item
#' mod <- mirt(dat)
#' plot(mod)
#' itemfit(mod)
#'
#' # fit monotonic spline model to items 4 through 6 to improve fit
#' itemtype <- rep('2PL', 32)
#' itemtype[4:6] <- 'monospline'
#' mod_mspline <- mirt(dat, itemtype = itemtype)
#' anova(mod, mod_mspline)
#'
#' plot(mod, which.items=4:6, type = 'trace')
#' plot(mod_mspline, which.items=4:6, type = 'trace')
#'
#' }
NULL

#' LSAT7: Law School Admissions Test, section 7
#'
#' Responses to five items, scored as correct or incorrect, from section 7 of the Law School
#' Admissions Test. Obtained from Bock & Lieberman (1970). The data are stored as a table of response patterns
#' and their frequencies; use \code{\link{expand.table}} to obtain one row per person.
#'
#'
#' @name LSAT7
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#' Bock, R. D., & Lieberman, M. (1970). Fitting a response model for \emph{n}
#' dichotomously scored items. \emph{Psychometrika, 35}(2), 179-197.
#'
#' @keywords data
#' @examples
#'
#' \donttest{
#' dat <- expand.table(LSAT7)
#' head(dat)
#' itemstats(dat)
#'
#' # fit 2PL model for each item
#' (mod <- mirt(dat))
#' coef(mod)
#'
#' }
#'
#' \dontrun{
#' # monotonic splines models (see Winsberg, Thissen, and Wainer, 1984)
#' mod_monospline <- mirt(dat, itemtype = 'monospline')
#' anova(mod, mod_monospline)
#' plot(mod_monospline)
#'
#' # compare item 1 trace-lines
#' i1 <- extract.item(mod, 1)
#' i1mono <- extract.item(mod_monospline, 1)
#' theta <- matrix(seq(-6, 6, length.out=100))
#' twoPL <- probtrace(i1, theta)[,2]
#' monospline <- probtrace(i1mono, theta)[,2]
#'
#' plot(twoPL ~ theta, type = 'l')
#' lines(monospline ~ theta, col='red')
#'
#' }
NULL

#' LSAT6: Law School Admissions Test, section 6
#'
#' Responses to five items, scored as correct or incorrect, from section 6 of the Law School
#' Admissions Test. Obtained from Thissen (1982). The data are stored as a table of response patterns
#' and their frequencies; use \code{\link{expand.table}} to obtain one row per person.
#'
#'
#' @name LSAT6
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#'
#' Thissen, D. (1982). Marginal maximum likelihood estimation for the one-parameter logistic model.
#' \emph{Psychometrika, 47}, 175-186.
#'
#' @keywords data
#' @examples
#'
#' \donttest{
#' dat <- expand.table(LSAT6)
#' head(dat)
#' itemstats(dat)
#'
#' model <- 'F = 1-5
#'          CONSTRAIN = (1-5, a1)'
#' (mod <- mirt(dat, model))
#' M2(mod)
#' itemfit(mod)
#' coef(mod, simplify=TRUE)
#'
#' # equivalentely, but with a different parameterization
#' mod2 <- mirt(dat, 1, itemtype = 'Rasch')
#' anova(mod, mod2) #equal
#' M2(mod2)
#' itemfit(mod2)
#' coef(mod2, simplify=TRUE)
#' sqrt(coef(mod2)$GroupPars[2]) #latent SD equal to the slope in mod
#'
#' }
NULL

#' deAyala: mathematics test data
#'
#' Responses to five mathematics items, obtained from de Ayala (2009; pg. 14). The data are stored as
#' a table of response patterns and their frequencies; use \code{\link{expand.table}} to obtain one
#' row per person.
#'
#'
#' @name deAyala
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#'
#' de Ayala, R. J. (2009). \emph{The theory and practice of item response theory}. Guilford Press.
#'
#' @keywords data
#' @examples
#'
#' \donttest{
#' dat <- expand.table(deAyala)
#' head(dat)
#' itemstats(dat)
#'
#' }
NULL

#' Bock1997: polytomous example data
#'
#' Responses to three items, obtained from Table 3 in Bock (1997). The data are stored as a table of
#' response patterns and their frequencies; use \code{\link{expand.table}} to obtain one row per
#' person.
#'
#'
#' @name Bock1997
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @keywords data
#' @references
#' Bock, R. D. (1997). The Nominal Categories Model. In van der Linden, W. J. & Hambleton, R. K.
#' \emph{Handbook of modern item response theory}. New York: Springer.
#'
#' @examples
#'
#' \donttest{
#' dat <- expand.table(Bock1997)
#' head(dat)
#' itemstats(dat, use_ts=FALSE)
#'
#' mod <- mirt(dat, 1, 'nominal')
#'
#' # reproduce table 3 in Bock (1997)
#' fs <- round(fscores(mod, verbose = FALSE, full.scores = FALSE)[,c('F1','SE_F1')],2)
#' fttd <- residuals(mod, type = 'exp')
#' table <- data.frame(fttd[,-ncol(fttd)], fs)
#' table
#'
#' mod <- mirt(dat, 1, 'nominal')
#' coef(mod)
#'
#'  }
NULL

#' ASVAB: arithmetic reasoning test data
#'
#' Responses to four items from the arithmetic reasoning test of the Armed Services Vocational
#' Aptitude Battery (ASVAB), Form 8A, obtained from Mislevy (1985). The data are stored as a table
#' containing the frequencies of the 16 possible response patterns for samples of white males,
#' white females, black males, and black females.
#'
#' @name ASVAB
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#'
#' Mislevy, R. J. (1985). Estimation of latent group effects.
#' \emph{Journal of the American Statistical Association, 80}, 993-997.
#'
#' @keywords data
#' @examples
#'
#' data(ASVAB)
#' datWM <- expand.table(subset(ASVAB, select=c(Item.1:Item.4, White_Male)))
#' datWF <- expand.table(subset(ASVAB, select=c(Item.1:Item.4, White_Female)))
#' datBM <- expand.table(subset(ASVAB, select=c(Item.1:Item.4, Black_Male)))
#' datBF <- expand.table(subset(ASVAB, select=c(Item.1:Item.4, Black_Female)))
#'
#' dat <- rbind(datWM, datWF, datBM, datBF)
#' sex <- rep(c("Male", "Female", "Male", "Female"),
#'   times=c(nrow(datWM), nrow(datWF), nrow(datBM), nrow(datBF))) |> factor()
#' color <- rep(c("White", "Black"),
#'   times=c(nrow(datWM) + nrow(datWF), nrow(datBM) + nrow(datBF))) |> factor()
#' group <- sex:color
#'
#' itemstats(dat, group=group)
#'
NULL

#' Attitude: attitudes toward capital punishment
#'
#' Responses to an eight-item survey on attitudes toward capital punishment, obtained from Andrich
#' (1988). The data are stored as a table of response patterns and their frequencies.
#'
#' The items in this survey were:
#' \enumerate{
#'   \item Capital punishment is one of the most hideous practices of our time.
#'   \item The state cannot teach the sacredness of human life by destroying it.
#'   \item Capital punishment is not an effective deterrent to crime.
#'   \item I don't believe in capital punishment but I am not sure it
#'     isn't necessary.
#'   \item I think capital punishment is necessary but I wish it were not.
#'   \item Until we find a more civilized way to prevent crime we must have capital
#'    punishment.
#'   \item Capital punishment is justified because it does act as a
#'    deterrent to crime.
#'   \item Capital punishment gives the criminal what he deserves.
#' }
#'
#'
#' @name Attitude
#' @docType data
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @references
#'
#' Andrich, D. (1988). The Application of an Unfolding Model of the PIRT
#' Type to the Measurement of Attitude. \emph{Applied Psychological Measurement, 12}, 33-51.
#'
#' @keywords data
#' @examples
#'
#' head(Attitude)
#' df <- expand.table(Attitude)
#' itemstats(df)
#'
#' \donttest{
#'
#' # estimate SSLM with estimated " latitude of acceptance" (rho)
#' mod.rho <- mirt(df, 1, itemtype = 'sslm')
#' coef(mod.rho)
#' coef(mod.rho, simplify=TRUE)  # slope-intercept-log_rho
#' coef(mod.rho, simplify=TRUE, IRTpars=TRUE)  # discrimination-difficulty-rho
#' plot(mod.rho)
#' plot(mod.rho, type = 'trace')
#'
#' # without estimating rho, and fixing to rho^2 = 1  (hence,
#' #   log_rho = -exp(1) = -2.718282 in order to obtain (exp(exp(log_rho))) = 1)
#' syntax <- "Theta = 1-8
#'            FIXED = (1-8, log_rho1)
#'            START = (1-8, log_rho1, -2.71828)"
#' mod <- mirt(df, syntax, itemtype = 'sslm')  # model found in Andrich (1988)
#' coef(mod)
#' coef(mod, simplify=TRUE)  # slope-intercept-log_rho
#' coef(mod, simplify=TRUE, IRTpars=TRUE)  # discrimination-difficulty-rho
#' plot(mod)
#' plot(mod, type = 'trace') # notice that all curves have a fixed height of .5
#'
#' # goodness of fit (less constrained model fits better)
#' anova(mod, mod.rho) # original model fits much worse
#' M2(mod)
#' M2(mod.rho)
#' itemfit(mod, p.adjust='fdr')
#' itemfit(mod.rho, p.adjust='fdr')
#'
#' }
#'
#'
NULL
