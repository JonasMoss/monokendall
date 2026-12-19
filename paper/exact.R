# Enumerate every 2x2 table, columns 00,01,10,11.
source("../R/score.R")
n <- 60
abc <- as.matrix(expand.grid(a=0:n,b=0:n,c=0:n))
abc <- abc[rowSums(abc)<=n,,drop=FALSE]
N <- cbind(abc,d=n-rowSums(abc))
a <- N[,1]; b <- N[,2]; c0 <- N[,3]; d <- N[,4]
D <- (a+c0)*(b+d)
den <- cbind(b+d,a+c0,b+d,a+c0)
gain <- cbind(d-c0,-c0-d,-a-b,a-b)
s <- (2*a*d-(a+b)*(c0+d))/pmax(1,D)
phi <- n*(gain-s*den)/pmax(1,D)
se <- sqrt(rowSums(N*phi^2)/(n*(n-1)))
w <- qnorm(.975)*se
clip <- function(v) pmin(1,pmax(0,v))
r <- sqrt(2*log(40)/floor(n/2))*choose(n,2)/pmax(1,D)
bad <- D==0 | se<1e-14
lo <- cbind(projected=ifelse(bad,0,clip(s-w)),bounded=clip(pmax(0,s)-r))
hi <- cbind(projected=ifelse(bad,1,clip(s+w)),bounded=clip(pmax(0,s)+r))
A <- n*gain/pmax(1,D)-2*s
B <- n*den/pmax(1,D)-2
covmean <- function(x,y) rowSums(N*x*y)/(n*(n-1))
sc <- score_bounds(s,covmean(A,A),covmean(A,B),covmean(B,B),qnorm(.975))
sc[bad,1] <- 0
sc[bad,2] <- 1
wi <- wilson_bounds(a+d,n,qnorm(.975))
lo <- cbind(lo,score=sc[,1],wilson=wi[,1])
hi <- cbind(hi,score=sc[,2],wilson=wi[,2])
# Group by sufficient statistic. Given k, conditional weights do not depend on p.
k <- a+d
phat <- k/n
half <- qnorm(.975)*sqrt(phat*(1-phat)/n)
lo <- cbind(lo,matched=clip(2*clip(phat-half)^2-1))
hi <- cbind(hi,matched=clip(2*clip(phat+half)^2-1))
weights <- dbinom(a,k,.5)*dbinom(b,n-k,.5)
stopifnot(all(abs(rowsum(weights,k)-1)<1e-10),all(lo<=hi))
evaluate <- function(p) {
    prob <- weights*dbinom(k,n,p)
    truth <- max(0,2*p^2-1)
    coverage <- colSums(prob*(lo<=truth+1e-12 & hi>=truth-1e-12))
    width <- colSums(prob*(hi-lo))
    stopifnot(abs(sum(prob)-1)<1e-10,coverage[2]>=.95)
    data.frame(p,truth,method=names(coverage),coverage,width,row.names=NULL)
}
results <- do.call(rbind,lapply(c(.65,1/sqrt(2),.73,.8,.9),evaluate))
print(results,digits=5)
grid <- do.call(rbind,lapply((708:950)/1000,evaluate))
print(aggregate(cbind(coverage,width)~method,grid,mean))
print(aggregate(coverage~method,grid,min))
png("coverage.png",width=1500,height=850,res=155)
par(mar=c(4,4,3,1),las=1)
cols <- c(projected="#214A83",score="#CC561F",wilson="#007860")
plot(0,type="n",xlim=range(grid$p),ylim=c(.86,.99),xlab="Agreement probability p",
     ylab="Coverage (%)",yaxt="n",main="Coverage of nominal 95% intervals, n = 60")
axis(2,at=seq(.86,.98,.02),labels=seq(86,98,2))
abline(h=.95,col="grey40",lty=2)
for (i in seq_along(cols)) {
    z <- grid[grid$method==names(cols)[i],]
    lines(z$p,z$coverage,col=cols[i],lwd=1.7,lty=c(1,3,1)[i])
}
legend("bottomleft",legend=c("Projected Wald","Studentized score","Wilson (symmetric model)"),
       col=cols,lty=c(1,3,1),lwd=2,bty="n",cex=.85)
dev.off()
