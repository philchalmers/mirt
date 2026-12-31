#include "Misc.h"
#include "Estep.h"

#ifdef _OPENMP
#include <omp.h>
#endif

// reduction expression contributed by Matthias von Davier, 04/04/2020
#pragma omp declare reduction(vec_double_plus : std::vector<double> : \
    std::transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), std::plus<double>())) \
    initializer(omp_priv = decltype(omp_orig)(omp_orig.size()))

const double ABSMIN = std::numeric_limits<double>::min();

// Underflow protection for long tests. The per-pattern likelihood is a product
// over all items at each quadrature node; with many items (e.g., ~700+ CDI items)
// it can underflow to 0 at every node, giving 0/0 = NaN. Patterns whose largest
// nodal value falls below RESCALE_TRIGGER are recomputed with running rescaling,
// tracking the scale on the log metric so log(expected) stays exact.
const double RESCALE_TRIGGER = 1e-250;
const double RESCALE_LIMIT = 1e-100;

// posterior must enter holding the prior for this pattern; returns log scale factor
static inline double _rescaled_product(vector<double> &posterior, const IntegerMatrix &data,
    const NumericMatrix &itemtrace, const int &pat)
{
    const int nquad = posterior.size();
    const int nitems = data.ncol();
    double logscale = 0.0;
    for (int item = 0; item < nitems; ++item){
        if(!data(pat,item)) continue;
        double m = 0.0;
        for(int q = 0; q < nquad; ++q){
            posterior[q] *= itemtrace(q,item);
            if(posterior[q] > m) m = posterior[q];
        }
        if(m < RESCALE_LIMIT && m > 0.0){
            for(int q = 0; q < nquad; ++q)
                posterior[q] /= m;
            logscale += std::log(m);
        }
    }
    return logscale;
}

// sum of (possibly rescaled) posterior, then the floored expected value and its log
static inline double _sum_posterior(const vector<double> &posterior, const double &logscale,
    double &expd, double &logexpd)
{
    const double maxp = *std::max_element(posterior.begin(), posterior.end());
    double sum = 0.0;
    if(maxp > 0.0){
        for(size_t i = 0; i < posterior.size(); ++i)
            sum += posterior[i]/maxp;
        sum *= maxp;
    } else sum = maxp; // 0 (true zero likelihood) or NaN propagates
    if(sum > 0.0){
        logexpd = std::log(sum) + logscale;
        expd = std::exp(logexpd);
        if(expd < ABSMIN) expd = ABSMIN;
    } else if(sum == 0.0){
        expd = ABSMIN;
        logexpd = std::log(ABSMIN);
    } else {
        expd = logexpd = sum;
    }
    return sum;
}

void _Estep(vector<double> &expected, vector<double> &r1vec, vector<double> &r1g,
    const vector<double> &prior, const vector<double> &r, 
    const IntegerMatrix &data, const NumericMatrix &itemtrace,
    const vector<double> &wmiss, const bool &Etable, vector<double> *logexpected)
{
    const int nquad = prior.size();
    const int nitems = data.ncol();
    const int npat = r.size();

    #pragma omp parallel
    {
        vector<double> posterior(nquad);
        #pragma omp for reduction(vec_double_plus : r1vec, r1g)
        for (int pat = 0; pat < npat; ++pat){
            if(r[pat] < ABSMIN) continue;
            for(int q = 0; q < nquad; ++q)
                posterior[q] = prior[q];
            for (int item = 0; item < nitems; ++item)
                if(data(pat,item)){
                    double *post = &posterior[0];
                    const double *P = &itemtrace(0,item);
                    #pragma omp simd
                    for(int q = 0; q < nquad; ++q)
                        post[q] *= P[q];
                }
            double logscale = 0.0;
            if(!(*std::max_element(posterior.begin(), posterior.end()) >= RESCALE_TRIGGER)){
                for(int q = 0; q < nquad; ++q)
                    posterior[q] = prior[q];
                logscale = _rescaled_product(posterior, data, itemtrace, pat);
            }
            double expd, logexpd;
            const double sum = _sum_posterior(posterior, logscale, expd, logexpd);
            expected[pat] = expd;
            if(logexpected) (*logexpected)[pat] = logexpd;
            if(Etable){
                if(sum > 0.0){
                    for(int q = 0; q < nquad; ++q)
                        posterior[q] = r[pat] * posterior[q] / sum;
                }
                for (int item = 0; item < nitems; ++item){
                    if (data(pat,item)){
                        double *r1item = &r1vec[item*nquad];
                        double *rg = &r1g[0];
                        const double *post = &posterior[0];
                        const double w = wmiss[pat];
                        #pragma omp simd
                        for(int q = 0; q < nquad; ++q){
                            r1item[q] += post[q];
                            rg[q] += w * post[q];
                        }
                    }
                }
            }
        } //end main
    }
}

//Estep for mirt
RcppExport SEXP Estep(SEXP Ritemtrace, SEXP Rprior, SEXP RX, SEXP Rr, 
                      SEXP Rwmiss, SEXP REtable, SEXP Romp_threads)
{
    BEGIN_RCPP

    const vector<double> prior = as< vector<double> >(Rprior);
    const vector<double> r = as< vector<double> >(Rr);
    const vector<double> wmiss = as< vector<double> >(Rwmiss);
    const bool Etable = as<bool>(REtable);
    const int omp_threads = as<int>(Romp_threads);
    if_omp_set_num_threads(omp_threads);
    const IntegerMatrix data(RX);
    const NumericMatrix itemtrace(Ritemtrace);
    const int nquad = prior.size();
    const int nitems = data.ncol();
    const int npat = r.size();
    vector<double> expected(npat, 0.0);
    vector<double> logexpected(npat, 0.0);
    vector<double> r1vec(nquad*nitems, 0.0);
    vector<double> r1g(nquad, 0.0);
    List ret;

    _Estep(expected, r1vec, r1g, prior, r, data, itemtrace, wmiss, Etable, &logexpected);
    NumericMatrix r1 = vec2mat(r1vec, nquad, nitems);
    ret["r1"] = r1;
    ret["r1g"] = wrap(r1g);
    ret["expected"] = wrap(expected);
    ret["logexpected"] = wrap(logexpected);
    return(ret);

    END_RCPP
}

void _Estep2(vector<double> &expected, vector<double> &r1vec, vector<double> &r1g,
    const NumericMatrix &prior, const vector<double> &r, const IntegerMatrix &data, 
    const NumericMatrix &itemtrace, const vector<double> &wmiss, const bool &Etable,
    vector<double> &logexpected)
{
    const int nquad = prior.ncol();
    const int nitems = data.ncol();
    const int npat = data.nrow();

    #pragma omp parallel
    {
        vector<double> posterior(nquad);
        #pragma omp for reduction(vec_double_plus : r1vec, r1g)
        for (int pat = 0; pat < npat; ++pat){
            if(r[pat] < ABSMIN) continue;
            for(int q = 0; q < nquad; ++q)
                posterior[q] = prior(pat,q);
            for (int item = 0; item < nitems; ++item)
                if(data(pat,item)){
                    double *post = &posterior[0];
                    const double *P = &itemtrace(0,item);
                    #pragma omp simd
                    for(int q = 0; q < nquad; ++q)
                        post[q] *= P[q];
                }
            double logscale = 0.0;
            if(!(*std::max_element(posterior.begin(), posterior.end()) >= RESCALE_TRIGGER)){
                for(int q = 0; q < nquad; ++q)
                    posterior[q] = prior(pat,q);
                logscale = _rescaled_product(posterior, data, itemtrace, pat);
            }
            double expd, logexpd;
            const double sum = _sum_posterior(posterior, logscale, expd, logexpd);
            expected[pat] = expd;
            logexpected[pat] = logexpd;
            if(Etable){
                const double denom = sum > 0.0 ? sum : expd;
                for(int q = 0; q < nquad; ++q)
                     posterior[q] = r[pat] * posterior[q] / denom;
                 for (int item = 0; item < nitems; ++item){
                     if (data(pat,item)){
                         double *r1item = &r1vec[item*nquad];
                         double *rg = &r1g[0];
                         const double *post = &posterior[0];
                         const double w = wmiss[pat];
                         #pragma omp simd
                         for(int q = 0; q < nquad; ++q){
                             r1item[q] += post[q];
                             rg[q] += w * post[q];
                         }
                     }
                 }
            }
         } //end main
    }
}

//Estep for mirt
RcppExport SEXP Estep2(SEXP Ritemtrace, SEXP Rprior, SEXP RX, SEXP Rr,
                       SEXP Rwmiss, SEXP REtable, SEXP Romp_threads)
{
    BEGIN_RCPP

    const NumericMatrix prior(Rprior);
    const vector<double> r = as< vector<double> >(Rr);
    const IntegerMatrix data(RX);
    const NumericMatrix itemtrace(Ritemtrace);
    const vector<double> wmiss = as< vector<double> >(Rwmiss);
    const bool Etable = as<bool>(REtable);
    const int omp_threads = as<int>(Romp_threads);
    if_omp_set_num_threads(omp_threads);
    const int nquad = prior.ncol();
    const int nitems = data.ncol();
    const int npat = data.nrow();
    vector<double> expected(npat, 0.0);
    vector<double> logexpected(npat, 0.0);
    vector<double> r1vec(nquad*nitems, 0.0);
    vector<double> r1g(nquad, 0.0);
    List ret;

    _Estep2(expected, r1vec, r1g, prior, r, data, itemtrace, wmiss, Etable, logexpected);
    NumericMatrix r1 = vec2mat(r1vec, nquad, nitems);
    ret["r1"] = r1;
    ret["r1g"] = wrap(r1g);
    ret["expected"] = wrap(expected);
    ret["logexpected"] = wrap(logexpected);
    return(ret);

    END_RCPP
}

void _Estepbfactor(vector<double> &expected, vector<double> &r1, vector<double> &ri, vector<double> &ris,
    const NumericMatrix &itemtrace, const NumericMatrix &prior, const vector<double> &Priorbetween,
    const vector<double> &r, const IntegerMatrix &data, const IntegerMatrix &sitems,
    const vector<double> &wmiss, const bool &Etable)
{
    const int sfact = sitems.ncol();
    const int nitems = data.ncol();
    const int npquad = prior.nrow();
    const int nbquad = Priorbetween.size();
    const int nquad = nbquad * npquad;
    const int npat = r.size();
    NumericMatrix Prior(nquad, sfact);
    for (int fact = 0; fact < sfact; ++fact){
        int ind = 0;
        for (int j = 0; j < npquad; ++j){
            for (int i = 0; i < nbquad; ++i){
                Prior(ind,fact) = Priorbetween[i] * prior(j, fact);
                ++ind;
            }
        }
    }

    #pragma omp parallel
    {
        vector<double> Elk(nbquad*sfact), posterior(nquad*sfact);
        vector<double> likelihoods(nquad*sfact), Plk(nbquad*sfact), Pls(nbquad), PlsPlk(nbquad);
        #pragma omp for reduction(vec_double_plus : r1, ri, ris)
        for (int pat = 0; pat < npat; ++pat){
        if(r[pat] < ABSMIN) continue;
        std::fill(likelihoods.begin(), likelihoods.end(), 1.0);
        std::fill(Plk.begin(), Plk.end(), 0.0);
        for (int fact = 0; fact < sfact; ++fact){
            for (int item = 0; item < nitems; ++item){
                if (data(pat,item) && sitems(item,fact)){
                    double *lik = &likelihoods[nquad*fact];
                    const double *P = &itemtrace(0,item);
                    #pragma omp simd
                    for (int k = 0; k < nquad; ++k)
                        lik[k] *= P[k];
                }
            }
        }
        for (int fact = 0; fact < sfact; ++fact){
            double *plk = &Plk[nbquad*fact];
            for (int q = 0; q < npquad; ++q){
                const double *lik = &likelihoods[nquad*fact + nbquad*q];
                const double pr = prior(q, fact);
                #pragma omp simd
                for (int i = 0; i < nbquad; ++i)
                    plk[i] += lik[i] * pr;
            }
        }
        std::fill(Pls.begin(), Pls.end(), 1.0);
        for (int i = 0; i < nbquad; ++i){
            for(int fact = 0; fact < sfact; ++fact)
                Pls[i] = Pls[i] * Plk[i + fact*nbquad];
            PlsPlk[i] = Pls[i] * Priorbetween[i];
        }
        double sumexp = 0.0;
        const double maxPlsPlk = *std::max_element(PlsPlk.begin(), PlsPlk.end());
        for (int i = 0; i < nbquad; ++i)
            sumexp += PlsPlk[i] / maxPlsPlk;
        expected[pat] = sumexp * maxPlsPlk;
        if(Etable){
            for (int fact = 0; fact < sfact; ++fact)
                for (int i = 0; i < nbquad; ++i)
                    Elk[i + fact*nbquad] = r[pat] * Pls[i] / Plk[i + fact*nbquad] / expected[pat];
            for (int fact = 0; fact < sfact; ++fact){
                const double *E = &Elk[nbquad*fact];
                for (int q = 0; q < npquad; ++q){
                    const double *lik = &likelihoods[nquad*fact + nbquad*q];
                    double *post = &posterior[nquad*fact + nbquad*q];
                    #pragma omp simd
                    for (int i = 0; i < nbquad; ++i)
                        post[i] = lik[i] * E[i];
                }
            }
            for (int fact = 0; fact < sfact; ++fact)
            	for (int i = 0; i < npquad; ++i)
            		for (int j = 0; j < nbquad; ++j)
                		ris[i + npquad*fact] += posterior[j + i*nbquad + nquad*fact] *
                		     prior(i, fact) * Priorbetween[j];
            for (int i = 0; i < nbquad; ++i)
            	ri[i] += r[pat] * Priorbetween[i] * Pls[i] / expected[pat];
            for (int item = 0; item < nitems; ++item)
                if (data(pat,item))
                    for (int fact = 0; fact < sfact; ++fact)
                        if (sitems(item,fact)){
                            double *r1item = &r1[nquad*item];
                            const double *post = &posterior[nquad*fact];
                            #pragma omp simd
                            for(int q = 0; q < nquad; ++q)
                                r1item[q] += post[q];
                        }
        }
        }   //end main
    }

    if(Etable){
        for (int item = 0; item < nitems; ++item)
            for (int fact = 0; fact < sfact; ++fact)
                if(sitems(item, fact))
                    for(int q = 0; q < nquad; ++q)
                        r1[q + nquad*item] *= Prior(q, fact);
    }
}

//Estep for bfactor
RcppExport SEXP Estepbfactor(SEXP Ritemtrace, SEXP Rprior, SEXP RPriorbetween, SEXP RX,
    SEXP Rr, SEXP Rsitems, SEXP Rwmiss, SEXP REtable, SEXP Romp_threads)
{
    BEGIN_RCPP

    List ret;
    const NumericMatrix itemtrace(Ritemtrace);
    const NumericMatrix prior(Rprior);
    const vector<double> Priorbetween = as< vector<double> >(RPriorbetween);
    const vector<double> r = as< vector<double> >(Rr);
    const bool Etable = as<bool>(REtable);
    const vector<double> wmiss = as< vector<double> >(Rwmiss);
    const int omp_threads = as<int>(Romp_threads);
    if_omp_set_num_threads(omp_threads);
    const IntegerMatrix data(RX);
    const IntegerMatrix sitems(Rsitems);
    const int nitems = data.ncol();
    const int npquad = prior.nrow();
    const int nbquad = Priorbetween.size();
    const int nquad = nbquad * npquad;
    const int npat = r.size();
    vector<double> expected(npat);
    vector<double> r1vec(nquad*nitems, 0.0);
    vector<double> r2vec(nbquad, 0.0);
    vector<double> r3vec(npquad*prior.ncol(), 0.0);

    _Estepbfactor(expected, r1vec, r2vec, r3vec, itemtrace, prior, Priorbetween, r,
        data, sitems, wmiss, Etable);
    NumericMatrix r1 = vec2mat(r1vec, nquad, nitems);
    ret["r1"] = r1;
    ret["expected"] = wrap(expected);
    ret["r2"] = wrap(r2vec);
    NumericMatrix r3 = vec2mat(r3vec, npquad, prior.ncol());
    ret["r3"] = r3;
    return(ret);

    END_RCPP
}

RcppExport SEXP EAPgroup(SEXP Ritemtrace, SEXP Rtabdata, SEXP RTheta, SEXP Rprior, SEXP Rmu)
{
    BEGIN_RCPP

    const NumericMatrix itemtrace(Ritemtrace);
    const IntegerMatrix tabdata(Rtabdata);
    const NumericMatrix Theta(RTheta);
    const NumericMatrix prior(Rprior);
    const NumericMatrix mu(Rmu);
    const int n = prior.ncol();
    const int N = tabdata.nrow();
    const int nitems = tabdata.ncol();
    const int nfact = Theta.ncol();
    vector<double> scores(N * nfact);
    vector<double> scores2(N * nfact*(nfact + 1)/2);

    for(int pat = 0; pat < N; ++pat){

        vector<double> L(n);
        for(int j = 0; j < n; ++j)
            L[j] = prior(pat, j);
        for(int j = 0; j < n; ++j){
            for(int i = 0; i < nitems; ++i)
                if(tabdata(pat, i))
                    L[j] *= itemtrace(j, i);
        }

        vector<double> thetas(nfact, 0.0);
        double denom = 0.0;
        const double maxL = *std::max_element(L.begin(), L.end());
        for(int j = 0; j < n; ++j)
            denom += L[j]/maxL;
        denom *= maxL;

        for(int k = 0; k < nfact; ++k){
            for(int j = 0; j < n; ++j)
                thetas[k] += Theta(j, k) * L[j] / denom;
            scores[pat + k*N] = thetas[k];
        }

        int ind = 0;
        vector<double> thetas2(nfact*(nfact+1)/2, 0.0);
        for(int i = 0; i < nfact; ++i){
            for(int k = 0; k < nfact; ++k){
                if(i <= k){
                    for(int j = 0; j < n; ++j)
                        thetas2[ind] += (Theta(j, i) - thetas[i]) * (Theta(j, k) - thetas[k]) *
                            L[j] / denom;
                    thetas2[ind] += (thetas[i] - mu(pat,i)) * (thetas[k] - mu(pat,k));
                    scores2[pat + ind*N] = thetas2[ind];
                    ind += 1;
                }
            }
        }
    }

    List ret;
    ret["scores"] = vec2mat(scores, N, nfact);
    ret["scores2"] = vec2mat(scores2, N, nfact*(nfact + 1)/2);
    return(ret);

    END_RCPP
}

RcppExport SEXP calcL1_cpp(SEXP Ritemtrace, SEXP RK, SEXP Ritemloc)
{
    BEGIN_RCPP

    const NumericMatrix itemtrace(Ritemtrace);
    const IntegerVector K(RK);
    const IntegerVector itemloc(Ritemloc);
    const int J = K.size();
    const int nquad = itemtrace.ncol();

    int maxScore = 0;
    for(int i = 0; i < J; ++i)
        maxScore += K[i] - 1;
    const int nrows = maxScore + 1;

    NumericMatrix L0(nrows, nquad);
    NumericMatrix L1(nrows, nquad);

    const int firstStart = itemloc[0] - 1;
    for(int cat = 0; cat < K[0]; ++cat)
        for(int q = 0; q < nquad; ++q)
            L0(cat, q) = itemtrace(firstStart + cat, q);

    int maxPrev = K[0] - 1;
    for(int item = 1; item < J; ++item){
        std::fill(L1.begin(), L1.end(), 0.0);
        const int itemStart = itemloc[item] - 1;
        for(int score = 0; score <= maxPrev; ++score){
            for(int cat = 0; cat < K[item]; ++cat){
                const int newScore = score + cat;
                for(int q = 0; q < nquad; ++q)
                    L1(newScore, q) += L0(score, q) * itemtrace(itemStart + cat, q);
            }
        }
        maxPrev += K[item] - 1;
        std::swap(L0, L1);
    }

    IntegerVector SumScores(nrows);
    for(int i = 0; i < nrows; ++i)
        SumScores[i] = i;

    List ret;
    ret["L1"] = L0;
    ret["Sum.Scores"] = SumScores;
    return ret;

    END_RCPP
}
