#include <Rcpp.h>
using namespace Rcpp;

// w(i,j) is the signed gain for putting predictor level i below j.
// [[Rcpp::export]]
List peak_dp(NumericMatrix w) {
    int m = w.nrow();
    if (m < 1 || w.ncol()!=m) stop("Expected a nonempty square matrix");
    NumericMatrix prefix(m+1,m+1), dp(m,m);
    IntegerMatrix cut(m,m);
    for (int i=0; i<m; ++i)
        for (int j=0; j<m; ++j)
            prefix(i+1,j+1)=w(i,j)+prefix(i,j+1)+prefix(i+1,j)-prefix(i,j);
    for (int len=2; len<=m; ++len) {
        checkUserInterrupt();
        for (int a=0,b=len-1; b<m; ++a,++b) {
            double best=0;
            int choice=0;
            for (int k=a+1; k<=b; ++k) {
                // Split [a,b] into [a,k) and [k,b]. Either end can be lowest.
                double g=prefix(k,b+1)-prefix(a,b+1)-prefix(k,k)+prefix(a,k);
                double left=g+dp(k,b), right=-g+dp(a,k-1);
                if (left>best) {best=left; choice=k;}
                if (right>best) {best=right; choice=-k;}
            }
            dp(a,b)=best;
            cut(a,b)=choice;
        }
    }
    IntegerVector ranks(m);
    int a=0,b=m-1,id=1;
    while (a<=b) {
        int k=cut(a,b);
        if (k>0) while (a<k) ranks[a++]=id;
        else if (k<0) while (b>=-k) ranks[b--]=id;
        else while (a<=b) ranks[a++]=id;
        ++id;
    }
    return List::create(_["gain"]=dp(0,m-1),_["ranks"]=ranks);
}
