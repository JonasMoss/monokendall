# Run from paper/ after examples.py. Binary outcome, ordered predictor.
library(monokendall)
por <- read.csv("build/data/student-por.csv", sep = ";")
dk <- read.csv("build/data/danish.csv")
ey <- read.csv("build/data/witness.csv")

trace_pair <- function(label, x, y) {
  y <- as.numeric(y)
  stopifnot(!anyNA(x), !anyNA(y), all(y %in% 0:1))
  z <- sort(unique(x))
  m <- length(z)
  u <- tabulate(match(x[y == 0], z), m)
  v <- tabulate(match(x[y == 1], z), m)
  a <- c(0, cumsum(u))
  b <- c(0, cumsum(v))
  q <- sum(u)*sum(v)
  qr <- (length(x)^2 - sum((u+v)^2))/2
  # The reverse fit can only split or pool.
  reverse <- function(l) pmax(0, (sum(a[1:m]*v-b[1:m]*u)-l*sum(u*v))/qr)
  fit <- function(l) {
    s <- t <- numeric(m+1)
    prev <- integer(m)
    for (j in seq_len(m)) {
      i <- seq_len(j)
      h <- a[j+1]-a[i]
      k <- b[j+1]-b[i]
      # Append one block to each possible prefix.
      win <- s[i]+a[i]*k-b[i]*h
      tie <- t[i]+a[i]*h+b[i]*k
      p <- which.max(win-l*tie)
      prev[j] <- p
      s[j+1] <- win[p]
      t[j+1] <- tie[p]
    }
    starts <- numeric()
    j <- m
    while (j > 0) {
      starts <- c(z[prev[j]], starts)
      j <- prev[j]-1
    }
    data.frame(s=s[m+1], t=t[m+1], starts=paste(starts, collapse="/"))
  }
  # Search at intersections of candidate supporting lines.
  between <- function(left, right) {
    if (left$t == right$t) return(NULL)
    l <- (left$s-right$s)/(left$t-right$t)
    mid <- fit(l)
    if (mid$s-left$s <= l*(mid$t-left$t)+1e-7) return(NULL)
    rbind(between(left, mid), mid, between(mid, right))
  }
  lo <- fit(0)
  hi <- fit(1)
  path <- unique(rbind(lo, between(lo,hi), hi))
  path$from <- c(0, diff(path$s)/diff(path$t))
  forward <- function(l) vapply(l, function(w) max(path$s-w*path$t)/q, numeric(1))
  stopifnot(abs(forward(0)-mono_tau(x,y,conf_int=FALSE)$estimate)<1e-9,
            abs(reverse(0)-mono_tau(y,x,conf_int=FALSE)$estimate)<1e-9)
  grid <- seq(0,1,by=.01)
  if (label == "Eyewitness") {
    lines <- vapply(0:1023, function(mask) {
      g <- cumsum(c(1, as.integer(intToBits(mask))[1:10]))
      keep <- outer(g,g,"<")
      c(sum((outer(u,v)-outer(v,u))[keep]), sum((outer(u,u)+outer(v,v))[keep]))
    }, numeric(2))
    for (l in c(grid,path$from))
      stopifnot(abs(max(lines[1,]-l*lines[2,])/q-forward(l))<1e-10)
    print(path)
    print(uniroot(function(l) forward(l)-reverse(l), c(0,1),tol=1e-10)$root)
  }
  print(label)
  print(round(cbind(grid,forward(grid),reverse(grid))[c(1,11,26,51,76,101),],4))
  list(label=label,path=data.frame(label,path,q,reverse0=reverse(0),reverseSlope=-sum(u*v)/qr),
       l=grid,f=forward(grid),r=reverse(grid))
}
results <- list(trace_pair("Eyewitness",ey$confidence,ey$correct),
                trace_pair("Portuguese grades",por$G2,por$G3>=10),
                trace_pair("Danish vocabulary",dk$words,dk$combines))
write.csv(do.call(rbind,lapply(results, function(o) o$path)), "lambda.csv",row.names=FALSE)
png("lambda.png",width=1440,height=530,res=125)
par(mfrow=c(1,3),mar=c(4.3,3.5,3,1),mgp=c(2.4,.65,0),las=1,bty="n",fg="#364456")
cols <- c("#006E72","#B44819")
for (o in results) {
  plot(o$l,o$f,type="n",ylim=c(0,1),main=o$label,xlab=expression(lambda),ylab="")
  abline(h=seq(0,1,.2),col="#e3e8ec")
  lines(o$l,o$r,col=cols[2],lwd=3,lty=2)
  lines(o$l,o$f,col=cols[1],lwd=3)
  if (o$label=="Eyewitness")
    legend("topright",c("Predict binary","Predict ordinal"),col=cols,lty=1:2,lwd=3,bty="n")
}
dev.off()
