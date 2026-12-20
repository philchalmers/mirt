#include "Misc.h"

#ifdef _OPENMP
#include <omp.h>
#endif

// E-step for adaptive quadrature (method = 'AQEM'). Each response pattern has its own
// block of Q quadrature nodes, stacked block-wise in the rows of itemtrace (row k*Q + q
// is node q of the k-th pattern in pat). logprior holds the log of the adaptive node
// weights, which already include the latent density, so the pattern likelihood is
// sum_q exp(logprior + sum_items log P). Work is done on the log scale, so long tests
// cannot underflow.
RcppExport SEXP EstepAQ(SEXP Ritemtrace, SEXP Rlogprior, SEXP RX, SEXP Rr, SEXP Rpat,
    SEXP RQ, SEXP Romp_threads)
{
    BEGIN_RCPP

    const NumericMatrix itemtrace(Ritemtrace);
    const vector<double> logprior = as< vector<double> >(Rlogprior);
    const IntegerMatrix data(RX);
    const vector<double> r = as< vector<double> >(Rr);
    const vector<int> pat = as< vector<int> >(Rpat);
    const int Q = as<int>(RQ);
    const int omp_threads = as<int>(Romp_threads);
    if_omp_set_num_threads(omp_threads);
    const int nitems = data.ncol();
    const int npat = pat.size();
    const int nrow = itemtrace.nrow();
    const double ABSMIN = std::numeric_limits<double>::min();
    const double LOGABSMIN = std::log(ABSMIN);
    NumericMatrix r1(nrow, nitems);
    vector<double> r1g(nrow, 0.0), post(nrow, 0.0);
    vector<double> expected(npat, 0.0), logexpected(npat, 0.0);

    #pragma omp parallel for
    for(int k = 0; k < npat; ++k){
        const int p = pat[k];
        const int start = k * Q;
        vector<double> lp(Q);
        for(int q = 0; q < Q; ++q)
            lp[q] = logprior[start + q];
        bool anyobs = false;
        for(int item = 0; item < nitems; ++item){
            if(!data(p, item)) continue;
            anyobs = true;
            for(int q = 0; q < Q; ++q){
                double P = itemtrace(start + q, item);
                if(!(P > ABSMIN)) P = ABSMIN;
                lp[q] += std::log(P);
            }
        }
        double M = lp[0];
        for(int q = 1; q < Q; ++q)
            if(lp[q] > M) M = lp[q];
        if(!std::isfinite(M)){
            expected[k] = ABSMIN;
            logexpected[k] = LOGABSMIN;
            continue;
        }
        double sum = 0.0;
        for(int q = 0; q < Q; ++q){
            lp[q] = std::exp(lp[q] - M);
            sum += lp[q];
        }
        logexpected[k] = M + std::log(sum);
        expected[k] = std::exp(logexpected[k]);
        if(expected[k] < ABSMIN) expected[k] = ABSMIN;
        for(int q = 0; q < Q; ++q){
            const double w = lp[q] / sum;
            post[start + q] = w;
            const double rw = r[k] * w;
            if(anyobs) r1g[start + q] = rw;
            for(int item = 0; item < nitems; ++item)
                if(data(p, item))
                    r1(start + q, item) = rw;
        }
    }

    List ret;
    ret["r1"] = r1;
    ret["r1g"] = wrap(r1g);
    ret["post"] = wrap(post);
    ret["expected"] = wrap(expected);
    ret["logexpected"] = wrap(logexpected);
    return(ret);

    END_RCPP
}

// log-likelihood of pattern pat[k] at each of the S rows k*S + 0:(S-1) of itemtrace;
// used to locate posterior modes and curvatures for the adaptive grids
RcppExport SEXP AQloglik(SEXP Ritemtrace, SEXP RX, SEXP Rpat, SEXP RS, SEXP Romp_threads)
{
    BEGIN_RCPP

    const NumericMatrix itemtrace(Ritemtrace);
    const IntegerMatrix data(RX);
    const vector<int> pat = as< vector<int> >(Rpat);
    const int S = as<int>(RS);
    const int omp_threads = as<int>(Romp_threads);
    if_omp_set_num_threads(omp_threads);
    const int nitems = data.ncol();
    const int npat = pat.size();
    const double ABSMIN = std::numeric_limits<double>::min();
    vector<double> ll(npat * S, 0.0);

    #pragma omp parallel for
    for(int k = 0; k < npat; ++k){
        const int p = pat[k];
        for(int item = 0; item < nitems; ++item){
            if(!data(p, item)) continue;
            for(int s = 0; s < S; ++s){
                double P = itemtrace(k*S + s, item);
                if(!(P > ABSMIN)) P = ABSMIN;
                ll[k*S + s] += std::log(P);
            }
        }
    }
    return(wrap(ll));

    END_RCPP
}
