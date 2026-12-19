#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

namespace {
struct Fit { double stat=0,p[4]={}; };
struct Table {
    double n[4],N;
    Table(NumericMatrix m,int i) {
        N=0;
        for(int j=0;j<4;j++){
            n[j]=m(i,j);
            if(!std::isfinite(n[j]) || n[j]<0) stop("Invalid cell counts");
            N+=n[j];
        }
        if(N<2) stop("Need at least two observations");
    }
    // Signed score = P(X=1|Y=1) - P(X=1|Y=0).
    // Keep the observed Y margins. Profile the two binomials at u+t and u.
    Fit fit(double t) const {
        double lo=0, hi=1-t;
        for(int i=0;i<64;i++){
            double u=(lo+hi)/2, v=(1-t)-u;
            if(u==lo || u==hi) break;
            double score=n[2]/u + n[3]/(u+t) - n[0]/(1-u) - n[1]/v;
            if(score>0) lo=u;
            else hi=u;
        }
        double u=(lo+hi)/2, y0=(n[0]+n[2])/N, y1=(n[1]+n[3])/N;
        if(n[2]==0 && n[3]<=t*(n[0]+n[1]/(1-t))) u=0;
        if(n[1]==0 && n[0]<=t*(n[3]+n[2]/(1-t))) u=1-t;
        Fit f;
        f.p[0]=y0*(1-u); f.p[1]=y1*((1-t)-u);
        f.p[2]=y0*u; f.p[3]=y1*(u+t);
        for(int j=0;j<4;j++) if(f.p[j]>0) {
            double e=N*f.p[j], d=n[j]-e;
            f.stat+=d*d/e;
        }
        return f;
    }
    double endpoint(double in,double out,double crit) const {
        for(int j=0;j<31;j++){
            double mid=(in+out)/2;
            if(fit(mid).stat<=crit) in=mid;
            else out=mid;
        }
        return (in+out)/2;
    }
};
}

// [[Rcpp::export]]
NumericMatrix rao_tables(NumericMatrix counts,double crit,double null_value=-1) {
    if(counts.ncol()!=4 || !(crit>0) || !(null_value<1)) stop("Invalid arguments");
    bool inspect=null_value>=0;
    NumericMatrix out(counts.nrow(),inspect?5:2);
    for(int i=0;i<counts.nrow();i++) {
        if(i%100==0) checkUserInterrupt();
        Table tab(counts,i);
        double a=tab.n[0],b=tab.n[1],c=tab.n[2],d=tab.n[3];
        if(!(a+b) || !(c+d) || !(a+c) || !(b+d)) {
            if(inspect) stop("Empty margin");
            out(i,1)=1; continue;
        }
        if(inspect) {
            Fit f=tab.fit(null_value);
            for(int j=0;j<4;j++) out(i,j)=f.p[j];
            out(i,4)=f.stat;
            continue;
        }
        double s=(a*d-b*c)/((a+c)*(b+d));
        bool accept0=tab.fit(0).stat<=crit;
        if(s<=0 && !accept0) continue;
        if(s>0 && !accept0) out(i,0)=tab.endpoint(s,0,crit);
        out(i,1)=s>=1?1:tab.endpoint(std::max(0.,s),1,crit);
    }
    return out;
}
