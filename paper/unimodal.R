# Run in paper/ with Rcpp and monokendall installed.
library(monokendall)
Rcpp::sourceCpp("peak.cpp", cacheDir="build")
peak_tau <- function(x,y) {
  stopifnot(is.numeric(x), is.numeric(y) || is.logical(y), length(x)==length(y),
            all(is.finite(x)), all(is.finite(y)), length(unique(y))>1)
  lev <- sort(unique(x))
  ix <- match(x,lev)
  v <- sign(outer(as.numeric(y),as.numeric(y),function(a,b) b-a))
  w <- t(rowsum(t(rowsum(v,ix)),ix))
  fit <- peak_dp(w)
  list(estimate=fit$gain/(sum(abs(v))/2), block=fit$ranks[ix],
       peak=range(lev[fit$ranks==max(fit$ranks)]))
}

# Enumerate every weak ordering, including ties across opposite sides.
orders <- function(m) {
  z <- as.matrix(expand.grid(rep(list(seq_len(m)),m)))
  z[apply(z,1,function(r) {
    d <- diff(r)
    length(unique(r))==max(r) && !any(d>0 & cumsum(d<0)>0)
  }),,drop=FALSE]
}
set.seed(19)
for (m in 1:6) {
  rules <- orders(m)
  for (i in 1:40) {
    x <- sample(c(seq_len(m),sample.int(m,5,TRUE)))
    y <- sample(c(1:2,sample.int(4,length(x)-2,TRUE)))
    fit <- peak_tau(x,y)
    v <- sign(outer(y,y,"-"))
    score <- function(b) sum(v*sign(outer(b,b,"-")))/sum(abs(v))
    stopifnot(fit$estimate==max(apply(rules,1,function(r) score(r[x]))),
              score(fit$block)==fit$estimate,
              any(rowSums(sweep(rules,2,fit$block[match(seq_len(m),x)],"!="))==0))
  }
}
compare <- function(label,x,y) {
  f <- peak_tau(x,y)
  mono <- function(x) unname(mono_tau(x,y,conf_int=FALSE)$estimate)
  data.frame(label,increasing=mono(x),decreasing=mono(-x),peak=f$estimate,
             top=paste(unique(f$peak),collapse="-"))
}
por <- read.csv("build/data/student-por.csv",sep=";")
dk <- read.csv("build/data/danish.csv")
ey <- read.csv("build/data/witness.csv")
toy <- 1:9
print(rbind(compare("Hill",toy,-abs(toy-5)),
            compare("Grades",por$G2,por$G3>=10),
            compare("Vocabulary",dk$words,dk$combines),
            compare("Confidence",ey$confidence,ey$correct)),digits=7)
