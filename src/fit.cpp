#include <Rcpp.h>
using namespace Rcpp;

// Sorted by x. Each candidate k pools levels k through j (zero-based).
// [[Rcpp::export]]
List fit_blocks(NumericVector x, NumericVector y, bool separate = false) {
    int n = x.size();
    std::vector<int> start{0};
    for (int i=1; i<n; ++i) if (x[i]!=x[i-1]) start.push_back(i);
    int m = start.size();
    start.push_back(n);
    std::vector<double> dp(m+1), cost(m);
    std::vector<int> prev(m+1);
    std::vector<bool> multiple(m+1);
    for (int j=0; j<m; ++j) {
        checkUserInterrupt();
        cost[j] = dp[j];
        dp[j+1] = dp[j];
        prev[j+1] = j;
        multiple[j+1] = multiple[j];
        double suffix = 0;
        for (int k=j-1; k>=0; --k) {
            // Distinguishing two levels gains +1 for a win, -1 for a reversal, zero for tied responses.
            for (int i=start[k]; i<start[k+1]; ++i)
                for (int l=start[j]; l<start[j+1]; ++l)
                    suffix += (y[i]<y[l]) - (y[i]>y[l]);
            cost[k] += suffix;
            if (cost[k] < dp[j+1]) {
                dp[j+1] = cost[k];
                prev[j+1] = k;
                multiple[j+1] = multiple[k];
            } else if (cost[k] == dp[j+1]) multiple[j+1] = true;
        }
    }
    IntegerVector block(n);
    int id=0;
    for (int j=m; j>0; j=prev[j]) {
        ++id;
        for (int i=start[prev[j]]; i<start[j]; ++i) block[i]=id;
    }
    for (int i=0; i<n; ++i) block[i]=id+1-block[i];
    NumericVector gain(n), denom(n);
    for (int j=1; j<n; ++j) {
        if (j%256==0) checkUserInterrupt();
        for (int i=0; i<j; ++i) {
            if (y[i]!=y[j]) { ++denom[i]; ++denom[j]; }
            if (separate ? x[i]!=x[j] : block[i]!=block[j]) {
                int g = (y[i]<y[j]) - (y[i]>y[j]);
                gain[i]+=g; gain[j]+=g;
            }
        }
    }
    return List::create(_["block"]=block, _["gain"]=gain,
                        _["denom"]=denom, _["multiple"]=bool(multiple[m]));
}
