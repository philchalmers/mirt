#include "Misc.h"

// Missing information in the EM algorithm (Louis, 1982) for one group: the sum over response
// patterns of r * Cov(s | y), where s are the complete-data scores and the covariance is over
// the posterior distribution of theta. With one trace line per item category the score of an
// answered item only depends on its category and the node, so sum r * E(s_i s_j | y) follows
// from the expected two-way tables of the categories at each node.
//
// Dimensions: nquad nodes, ncats categories in total (columns of RX and Ritemtrace)
//   Rprior    prior weight of each node
//   RX        patterns x ncats indicator matrix, with frequencies Rr
//   Rdlogp    nquad x ncats x k array, derivative of log(P) for the k-th parameter of the item
//   Ritem     item of each category (from 0)
//   Rfirst    column of each item's first parameter in the returned matrix (from 0)
//   Rnpars    number of parameters in each item
//   Rdlogg    nquad x ngpars matrix, derivative of the log latent density
//   Rgfirst   column of the first latent density parameter (from 0)
RcppExport SEXP missingInfo(SEXP Ritemtrace, SEXP Rprior, SEXP RX, SEXP Rr, SEXP Rdlogp,
    SEXP Ritem, SEXP Rfirst, SEXP Rnpars, SEXP Rdlogg, SEXP Rgfirst)
{
    BEGIN_RCPP

    const NumericMatrix itemtrace(Ritemtrace);
    const NumericVector prior(Rprior);
    const IntegerMatrix X(RX);
    const NumericVector r(Rr);
    const NumericVector dlogp(Rdlogp);
    const IntegerVector item(Ritem);
    const IntegerVector first(Rfirst);
    const IntegerVector npars(Rnpars);
    const NumericMatrix dlogg(Rdlogg);
    const int gfirst = as<int>(Rgfirst);
    const int nquad = itemtrace.nrow();
    const int ncats = itemtrace.ncol();
    const int npat = X.nrow();
    const int ngpars = dlogg.ncol();
    const int P = gfirst + ngpars;
    NumericMatrix info(P, P);

    // observed categories of the patterns that occur
    vector<int> pats, start(1, 0), cats;
    for(int i = 0; i < npat; ++i){
        if(r[i] <= 0.0) continue;
        pats.push_back(i);
        for(int c = 0; c < ncats; ++c)
            if(X(i,c)) cats.push_back(c);
        start.push_back(cats.size());
    }

    // patterns are split into blocks to limit the memory for the posteriors
    const int nobs = pats.size();
    const int block = std::max(500, 8000000 / nquad);
    vector<double> table((size_t) ncats * ncats), margin(ncats), post(nquad);
    for(int from = 0; from < nobs; from += block){
        const int n = std::min(block, nobs - from);
        vector<double> posterior((size_t) n * nquad, 0.0);
        vector<double> Es((size_t) n * P, 0.0);
        for(int i = 0; i < n; ++i){
            for(int q = 0; q < nquad; ++q) post[q] = prior[q];
            for(int k = start[from+i]; k < start[from+i+1]; ++k){
                const double *trace = &itemtrace[(size_t) cats[k] * nquad];
                double maxp = 0.0;
                for(int q = 0; q < nquad; ++q){
                    post[q] *= trace[q];
                    if(post[q] > maxp) maxp = post[q];
                }
                if(maxp < 1e-100 && maxp > 0.0) // avoid underflow in long tests
                    for(int q = 0; q < nquad; ++q) post[q] /= maxp;
            }
            const double sum = vecsum(post);
            if(!(sum > 0.0)) continue;
            for(int q = 0; q < nquad; ++q)
                posterior[i + (size_t) q * n] = post[q] / sum;
        }

        for(int q = 0; q < nquad; ++q){
            std::fill(table.begin(), table.end(), 0.0);
            std::fill(margin.begin(), margin.end(), 0.0);
            double total = 0.0;
            for(int i = 0; i < n; ++i){
                const double p = posterior[i + (size_t) q * n];
                if(p < 1e-20) continue;
                const double w = r[pats[from+i]] * p;
                total += w;
                for(int k = start[from+i]; k < start[from+i+1]; ++k){
                    const int c = cats[k], it = item[c];
                    margin[c] += w;
                    double *column = &table[(size_t) c * ncats];
                    for(int l = start[from+i]; l <= k; ++l) column[cats[l]] += w;
                    for(int par = 0; par < npars[it]; ++par)
                        Es[i + (size_t) (first[it] + par) * n] +=
                            p * dlogp[q + nquad * (c + (size_t) ncats * par)];
                }
                for(int g = 0; g < ngpars; ++g)
                    Es[i + (size_t) (gfirst + g) * n] += p * dlogg(q,g);
            }
            // E(s s') at this node, upper triangle only
            for(int c2 = 0; c2 < ncats; ++c2){
                const int i2 = item[c2];
                for(int par2 = 0; par2 < npars[i2]; ++par2){
                    const double d2 = dlogp[q + nquad * (c2 + (size_t) ncats * par2)];
                    if(d2 == 0.0) continue;
                    for(int c1 = 0; c1 <= c2; ++c1){
                        const double w = table[c1 + (size_t) c2 * ncats] * d2;
                        if(w == 0.0) continue;
                        const int i1 = item[c1];
                        for(int par1 = 0; par1 < npars[i1]; ++par1)
                            info(first[i1] + par1, first[i2] + par2) +=
                                w * dlogp[q + nquad * (c1 + (size_t) ncats * par1)];
                    }
                    for(int g = 0; g < ngpars; ++g)
                        info(first[i2] + par2, gfirst + g) += margin[c2] * d2 * dlogg(q,g);
                }
            }
            for(int g = 0; g < ngpars; ++g)
                for(int h = 0; h <= g; ++h)
                    info(gfirst + h, gfirst + g) += total * dlogg(q,g) * dlogg(q,h);
        }

        // minus E(s) E(s)'
        for(int b = 0; b < P; ++b){
            for(int a = 0; a <= b; ++a){
                const double *Ea = &Es[(size_t) a * n], *Eb = &Es[(size_t) b * n];
                double sum = 0.0;
                for(int i = 0; i < n; ++i) sum += r[pats[from+i]] * Ea[i] * Eb[i];
                info(a,b) -= sum;
            }
        }
    }
    for(int b = 0; b < P; ++b)
        for(int a = 0; a < b; ++a)
            info(b,a) = info(a,b);
    return(info);

    END_RCPP
}
