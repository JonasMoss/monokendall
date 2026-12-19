library(monokendall)
n <- 60
abc <- as.matrix(expand.grid(a=0:n,b=0:n,c=0:n))
abc <- abc[rowSums(abc)<=n,,drop=FALSE]
N <- cbind(abc,d=n-rowSums(abc))
crit <- qchisq(.95,1)
rao <- monokendall:::rao_tables
ci <- rao(N,crit)
a <- N[,1]; b <- N[,2]; c0 <- N[,3]; d <- N[,4]
D <- (a+c0)*(b+d)
den <- cbind(b+d,a+c0,b+d,a+c0)
gain <- cbind(d-c0,-c0-d,-a-b,a-b)
s <- (2*a*d-(a+b)*(c0+d))/pmax(1,D)
phi <- n*(gain-s*den)/pmax(1,D)
se <- sqrt(rowSums(N*phi^2)/(n*(n-1)))
w <- qnorm(.975)*se
clip <- function(v) pmin(1,pmax(0,v))
bad <- D==0 | se<1e-14
lo <- cbind(Wald=ifelse(bad,0,clip(s-w)),Rao=ci[,1])
hi <- cbind(Wald=ifelse(bad,1,clip(s+w)),Rao=ci[,2])
stopifnot(all(lo<=hi), all(lo[,2]<=clip(s)+1e-8),all(hi[,2]>=clip(s)-1e-8))
key <- function(m) as.vector(m %*% (n+1)^(0:3))
revix <- match(key(N[,4:1]),key(N))
stopifnot(max(abs(ci-ci[revix,]))<1e-7)
# Check whether the positive acceptance set agrees with interval inversion.
ok <- (a+b)*(c0+d)*D>0
for(t in c(.01,.1,.25,.5,.75,.9)) {
    stat <- rao(N[ok,],crit,t)[,5]
    inside <- ci[ok,1]<=t & ci[ok,2]>=t
    stopifnot(all((stat<=crit)==inside | abs(stat-crit)<1e-6))
}
lc <- lgamma(n+1)-rowSums(lgamma(N+1))
evaluate <- function(p) {
    p <- unname(p)
    stopifnot(abs(sum(p)-1)<1e-12,all(p>=0))
    lp <- log(p)
    lp[p==0] <- 0
    prob <- exp(lc+as.vector(N%*%lp))
    if(any(p==0)) prob[rowSums(N[,p==0,drop=FALSE])>0] <- 0
    truth <- max(0,(2*p[1]*p[4]-sum(p[1:2])*sum(p[3:4]))/
                     (sum(p[c(1,3)])*sum(p[c(2,4)])))
    cov <- colSums(prob*(lo<=truth+1e-9 & hi>=truth-1e-9))
    width <- colSums(prob*(hi-lo))
    stopifnot(abs(sum(prob)-1)<1e-10)
    c(a=p[1],b=p[2],c=p[3],d=p[4],xi=truth,coverage=cov,width=width)
}
sym <- function(p) c(p,1-p,1-p,p)/2
examples <- rbind(sym(1/sqrt(2)),sym(.8),sym(.9),
    c(.4,.05,.15,.4),c(.55,.05,.1,.3),c(.7,.05,.05,.2),
    c(.45,.03,.02,.5),c(.7,.01,.04,.25),c(.65,.1,.2,.05),
    c(.6,0,.1,.3),c(.5,0,0,.5))
res <- function(m) as.data.frame(t(apply(m,1,evaluate)))
print(round(res(examples),5))
symgrid <- res(t(vapply((708:950)/1000,sym,numeric(4))))
p <- as.matrix(expand.grid(a=1:17,b=1:17,c=1:17))
p <- p[rowSums(p)<20,]
grid <- res(cbind(p,20-rowSums(p))/20)
for (g in list(symgrid,subset(grid,xi>0),subset(grid,xi==0))) {
    print(nrow(g))
    print(colMeans(g[,6:9]))
    print(apply(g[,6:7],2,min))
}
write.csv(grid,"rao-grid.csv",row.names=FALSE)
positive <- subset(grid,xi>0)
print(colSums(cbind(closer=abs(positive$coverage.Rao-.95)<abs(positive$coverage.Wald-.95),
                   shorter=positive$width.Rao<positive$width.Wald)))
png("rao-coverage.png",width=1600,height=850,res=155)
par(mfrow=c(1,2),mar=c(4,4,3,1),las=1,cex=.97)
pal <- c("#B44C28","#116A73")
plot(100*coverage.Wald~xi,positive,ylim=c(91.8,95.6),pch=16,col=pal[1],
     xlab="Population score",ylab="Coverage (%)",main="Unrestricted grid, positive scores")
abline(h=95,lty=2,col="grey40")
points(100*coverage.Rao~xi,positive,col=pal[2],pch=16)
legend("bottomleft",c("Projected Wald","Constrained Rao"),pch=16,col=pal,bty="n")
plot(100*coverage.Wald~I(a+d),symgrid,type="l",ylim=c(86,98),col=pal[1],
     xlab="Agreement probability",ylab="Coverage (%)",main="Symmetric benchmark",lwd=2)
abline(h=95,lty=2,col="grey40")
lines(100*coverage.Rao~I(a+d),symgrid,col=pal[2],lwd=2)
dev.off()
