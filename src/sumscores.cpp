#include "Misc.h"

// Distribution of the sum of two independent scores at each node, up to a total of nmax - 1.
// The rows of A and B are the scores 0, 1, 2, ..., and the columns are the nodes
RcppExport SEXP combine_scores_cpp(SEXP RA, SEXP RB, SEXP Rnmax)
{
    BEGIN_RCPP

    const NumericMatrix A(RA);
    const NumericMatrix B(RB);
    const int nA = A.nrow();
    const int nB = B.nrow();
    const int nquad = A.ncol();
    const int n = std::min(nA + nB - 1, as<int>(Rnmax));
    NumericMatrix ret(n, nquad);
    for(int q = 0; q < nquad; ++q){
        const double *a = &A(0, q);
        double *out = &ret(0, q);
        for(int j = 0; j < std::min(nB, n); ++j){
            const double b = B(j, q);
            const int stop = std::min(nA, n - j);
            for(int i = 0; i < stop; ++i)
                out[i + j] += a[i] * b;
        }
    }
    return(ret);

    END_RCPP
}
