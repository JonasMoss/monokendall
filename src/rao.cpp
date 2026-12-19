#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

namespace {
// Second-order arithmetic for the two nuisance coordinates.
struct J {
    double v,x,y,xx,xy,yy;
    J(double a,double b=0,double c=0,double d=0,double e=0,double f=0):
        v(a),x(b),y(c),xx(d),xy(e),yy(f) {}
};
J operator+(J a,J b) {
    return {a.v+b.v,a.x+b.x,a.y+b.y,a.xx+b.xx,a.xy+b.xy,a.yy+b.yy};
}
J operator*(J a,J b) {
    return {a.v*b.v,a.x*b.v+a.v*b.x,a.y*b.v+a.v*b.y,
            a.xx*b.v+2*a.x*b.x+a.v*b.xx,
            a.xy*b.v+a.x*b.y+a.y*b.x+a.v*b.xy,
            a.yy*b.v+2*a.y*b.y+a.v*b.yy};
}
J chain(J a,double v,double d,double dd) {
    return {v,d*a.x,d*a.y,d*a.xx+dd*a.x*a.x,
            d*a.xy+dd*a.x*a.y,d*a.yy+dd*a.y*a.y};
}
J inv(J a) { double z=1/a.v; return chain(a,z,-z*z,2*z*z*z); }
J ln(J a) { return chain(a,std::log(a.v),1/a.v,-1/(a.v*a.v)); }
struct Fit {
    double h,u,loss=INFINITY,stat=0,p[4]={};
    bool ok=false;
};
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
    // Unnormalized cells (A,A*B,C,1), A=exp(h). The constraint is
    // B(1+tA)+C(1+t/A)+(1+t)BC=1-t. u allocates the first term.
    J objective(double h,double u,double t,Fit& f) const {
        double a=std::exp(h);
        J A(a,a,0,a), U(u,0,1);
        J B=(1-t)*U*inv(1+t*A);
        J C=(1-t)*J(1-u,0,-1)*inv(1+t*inv(A)+(1+t)*B);
        J w[]={A,A*B,C,1};
        J sum=A+w[1]+C+1, value=N*ln(sum);
        for(int i=0;i<4;i++) {
            if(n[i]>0) value=value+(-n[i])*ln(w[i]);
            f.p[i]=w[i].v/sum.v;
        }
        f.h=h; f.u=u; f.loss=value.v;
        return value;
    }
    Fit solve(double t,double h,double u) const {
        Fit f;
        for(int it=0;it<80;it++) {
            J g=objective(h,u,t,f);
            bool edge=(u==0 && g.y>=0)||(u==1 && g.y<=0);
            double gy=edge?0:g.y;
            double a=std::max(g.xx,1e-4*N),b=edge?0:g.xy;
            double c=std::max(g.yy,1e-4*N);
            if(a*c<=1.001*b*b) b=0;
            double det=a*c-b*b;
            double dh=(b*gy-c*g.x)/det,du=(b*g.x-a*gy)/det;
            if((u==0 && du<0)||(u==1 && du>0)) {
                du=0; dh=-g.x/a;
            }
            double step=std::min(1.,2./(std::abs(dh)+1e-20));
            if(du<0) step=std::min(step,(n[1]?0.95:1.)*u/(-du));
            if(du>0) step=std::min(step,(n[2]?0.95:1.)*(1-u)/du);
            if(std::abs(g.x)+std::abs(gy)<1e-9*N ||
               (std::abs(dh)+std::abs(du)<1e-11 && !edge && u>0 && u<1)) {
                f.ok=true; break;
            }
            Fit tmp;
            for(int k=0;k<45;k++) {
                double hh=h+step*dh,uu=std::clamp(u+step*du,0.,1.);
                if(!n[1] && uu<1e-14) uu=0;
                if(!n[2] && uu>1-1e-14) uu=1;
                if(std::abs(hh)<50 && objective(hh,uu,t,tmp).v<=
                   g.v+1e-4*step*(g.x*dh+g.y*du)+1e-14*N) {
                    h=hh; u=uu; break;
                }
                step*=.5;
            }
        }
        for(int i=0;i<4;i++) if(f.p[i]>0) {
            double e=N*f.p[i],d=n[i]-e;
            f.stat+=d*d/e;
        }
        return f;
    }
    Fit fit(double t) const {
        if(t==0) {
            // Given X, let r=P(Y=0|X=0), v=P(Y=1|X=1).
            // At zero r*v=1/2 and log likelihood is concave in log r.
            double x=(n[0]+n[1])/N, l=.5, hi=1;
            for(int j=0;j<55;j++){
                double r=(l+hi)/2;
                double slope=(n[0]-n[3])*(1-r)*(2*r-1)
                    -n[1]*r*(2*r-1)+n[2]*(1-r);
                if(slope>0) l=r; else hi=r;
            }
            double r=(l+hi)/2;
            if(!n[1] && !n[2] && n[0]==n[3]) r=std::sqrt(.5);
            if(r-.5<1e-14) r=.5;
            if(1-r<1e-14) r=1;
            Fit f;
            f.p[0]=x*r; f.p[1]=x*(1-r);
            f.p[3]=(1-x)*.5/r; f.p[2]=(1-x)*(1-.5/r);
            for(int j=0;j<4;j++) if(f.p[j]>0) {
                double e=N*f.p[j],d=n[j]-e;
                f.stat+=d*d/e;
            }
            f.ok=true;
            return f;
        }
        double h=std::log((n[0]+.5)/(n[3]+.5));
        double u=(n[1]+.5)/(n[1]+n[2]+1);
        Fit f=solve(t,h,u);
        if(n[0]==n[3] && n[1]==n[2]) {
            Fit sym=solve(t,0,1/(1+std::sqrt(2/(1+t))));
            if(sym.ok && (!f.ok || sym.loss<=f.loss+1e-11)) f=sym;
        }
        // Independent starts guard against local solutions on sparse tables.
        for(double z : {-2.,2.}) {
            Fit g=solve(t,z,.5);
            if(g.ok && (!f.ok || g.loss<f.loss-1e-11)) f=g;
        }
        if(!f.ok) stop("Constrained optimization failed at t=%.10g",t);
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
        double s=(2*a*d-(a+b)*(c+d))/((a+c)*(b+d));
        bool accept0=tab.fit(0).stat<=crit;
        if(s<=0 && !accept0) continue;
        if(s>0 && !accept0) out(i,0)=tab.endpoint(s,0,crit);
        out(i,1)=s>=1?1:tab.endpoint(std::max(0.,s),1,crit);
    }
    return out;
}
