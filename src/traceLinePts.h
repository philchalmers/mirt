#ifndef _TRACELINEPTS_H
#define _TRACELINEPTS_H

void itemTrace(vector<double> &, vector<double> &, const vector<double> &, const double *,
        const NumericMatrix &, const double *, const double *, const NumericVector &);

void P_dich(vector<double> &, const vector<double> &, const NumericMatrix &,
    const NumericVector &, const int &, const int &);

void P_graded(vector<double> &, const vector<double> &,
    const NumericMatrix &, const NumericVector &, const int &,
    const int &, const int &, const int &, const int &);

void center_b(vector<double> &);

void P_gpcmIRT(vector<double> &, const vector<double> &,
    const NumericMatrix &, const NumericVector &, const int &,
    const int &, const int &);

void P_nominal(vector<double> &, const vector<double> &,
    const NumericMatrix &, const NumericVector &, const int &,
    const int &, const int &, const int &, const int &);

void P_nominal2(vector<double> &, const vector<double> &,
    const NumericMatrix &, const NumericVector &, const int &,
    const int &, const int &, const int &, const int &);

void P_nested(vector<double> &, const vector<double> &,
    const NumericMatrix &, const int &, const int &, const int &,
    const int &, const NumericVector &);

void P_comp(vector<double> &, const vector<double> &,
    const NumericMatrix &, const int &, const int &,
    const IntegerVector &, const IntegerVector &,const IntegerVector &);

void P_lca(vector<double> &, const vector<double> &, const NumericMatrix &,
	const NumericMatrix &, const int &, const int &, const int &, const int &);

void P_switch(vector<double> &, const vector<double> &,
    const NumericMatrix &, const NumericVector &,
    const int &, const int &, const int &, const int &, const int &);

void P_monopoly(vector<double> &, const vector<double> &,
    const NumericMatrix &, const int &,
    const int &, const int &, const int &);

struct ItemTraceData {
    vector<double> par;
    NumericVector ot;
    IntegerVector cpow;
    IntegerVector factor_ind;
    IntegerVector fixed_ind;
    NumericMatrix item_Q;
    NumericMatrix theta_fixed;
    int ncat;
    int itemclass;
    int correct;
    int has_mat;
    int k;
    int usefixed;
};

void _computeItemTrace_serial(vector<double> &, const NumericMatrix &,
    const List &, const NumericVector &, const vector<int> &, const int &,
    const int &, const int &, const int &);

void _computeItemTrace(vector<double> &, const NumericMatrix &,
    const ItemTraceData &, const vector<int> &, const int &, const int &, const int &);

#endif
