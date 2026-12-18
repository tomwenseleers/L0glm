#include <Rcpp.h>
#include <cmath>
#include <vector>

// H is the inverse active information, C the regression of candidates on the
// active columns, U the residual information, b the working active solution
// and v the residual scores. Dropping two columns changes U by a rank-two
// update. Reuse it for every incoming pair, with no per-pair allocation.
// [[Rcpp::export(rng = false)]]
Rcpp::List local_pair_search_cpp(Rcpp::NumericMatrix H, Rcpp::NumericMatrix C,
    Rcpp::NumericMatrix U, Rcpp::NumericVector b, Rcpp::NumericVector v,
    Rcpp::IntegerVector eligible) {
    const int k = H.ncol(), m = U.ncol(), r = eligible.size();
    if (H.nrow()!=k || C.nrow()!=k || C.ncol()!=m || U.nrow()!=m ||
        b.size()!=k || v.size()!=m) Rcpp::stop("Incompatible pair score blocks.");
    for (int j : eligible)
        if (j<1 || j>k) Rcpp::stop("Invalid active index.");
    std::vector<double> u(m), w(m), diag(m), g(m);
    int d1=0, d2=0, a1=0, a2=0;
    double best=R_NegInf, count=0;
    for (int l=1; l<r; ++l) {
        Rcpp::checkUserInterrupt();
        for (int f=0; f<l; ++f) {
            const int i=eligible[f]-1, j=eligible[l]-1;
            const double det=H(i,i)*H(j,j)-H(i,j)*H(i,j);
            if (!(det>1e-12*H(i,i)*H(j,j))) continue;
            const double aa=H(j,j)/det, ab=-H(i,j)/det, bb=H(i,i)/det;
            const double loss=b[i]*(aa*b[i]+ab*b[j])+b[j]*(ab*b[i]+bb*b[j]);
            for (int a=0; a<m; ++a) {
                u[a]=aa*C(i,a)+ab*C(j,a);
                w[a]=ab*C(i,a)+bb*C(j,a);
                diag[a]=U(a,a)+C(i,a)*u[a]+C(j,a)*w[a];
                g[a]=v[a]+b[i]*u[a]+b[j]*w[a];
            }
            for (int a=1; a<m; ++a) {
                const double cia=C(i,a), cja=C(j,a);
                for (int t=0; t<a; ++t) {
                    const double off=U(t,a)+cia*u[t]+cja*w[t];
                    const double prod=diag[a]*diag[t], denom=prod-off*off;
                    if (!(diag[t]>0 && diag[a]>0 && denom>1e-10*prod)) continue;
                    const double gain=(diag[a]*g[t]*g[t]+diag[t]*g[a]*g[a]-2*off*g[a]*g[t])/denom-loss;
                    if (!std::isfinite(gain)) continue;
                    ++count;
                    if (gain>best) {
                        best=gain;
                        d1=i+1; d2=j+1; a1=t+1; a2=a+1;
                    }
                }
            }
        }
    }
    const double total=0.25*r*(r-1)*m*(m-1);
    return Rcpp::List::create(Rcpp::Named("gain")=best,
        Rcpp::Named("out")=Rcpp::IntegerVector::create(d1,d2),
        Rcpp::Named("inward")=Rcpp::IntegerVector::create(a1,a2),
        Rcpp::Named("scored")=count, Rcpp::Named("skipped")=total-count);
}
