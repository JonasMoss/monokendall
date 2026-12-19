# From paper/, after python examples.py. The comparisons are exploratory.
library(monokendall)
datafile <- function(file) file.path("build", "data", file)
por <- read.csv(datafile("student-por.csv"), sep = ";")
mat <- read.csv(datafile("student-mat.csv"), sep = ";")
dk <- read.csv(datafile("danish.csv"))
ey <- read.csv(datafile("witness.csv"))
set.seed(20261219)
folds <- function(n) sample(rep(1:5, length.out = n))
fd <- folds(nrow(dk))
fe <- folds(nrow(ey))

# Assign unseen predictor values at the midpoint between neighboring blocks.
# Compare pairs within each test fold only, pooling loss totals across folds.
held <- function(x, y, fold) {
  loss <- base <- 0
  for (k in unique(fold)) {
    test <- fold == k
    train <- x[!test]
    b <- mono_tau(train, y[!test], conf_int = FALSE)$block
    cut <- (head(tapply(train, b, max), -1) + tail(tapply(train, b, min), -1))/2
    pred <- findInterval(x[test], as.numeric(cut))
    actual <- sign(outer(y[test], y[test], "-"))
    loss <- loss + sum(abs(actual - sign(outer(pred, pred, "-"))))
    base <- base + sum(abs(actual))
  }
  1 - loss/base
}

evaluate <- function(pair, x, y, fold) {
  y <- as.numeric(y)
  stopifnot(!anyNA(x), !anyNA(y), all(y %in% 0:1))
  fit <- mono_tau(x, y, conf_int = FALSE)
  revfit <- mono_tau(y, x, conf_int = FALSE)
  data.frame(pair, n = length(x), tau_b = cor(x, y, method = "kendall"),
    forward = unname(fit$estimate), reverse = unname(revfit$estimate),
    held_forward = held(x,y,fold), held_reverse = held(y,x,fold),
    blocks = paste(tapply(x,fit$block,min),collapse = "/"))
}
out <- rbind(
  evaluate("Portuguese G2", por$G2, por$G3>=10, por$school),
  evaluate("Portuguese G1", por$G1, por$G3>=10, por$school),
  evaluate("Math G2", mat$G2, mat$G3>=10, mat$school),
  evaluate("Math G1", mat$G1, mat$G3>=10, mat$school),
  evaluate("Danish vocabulary",dk$words,dk$combines,fd),
  evaluate("Lineup confidence",ey$confidence,ey$correct,fe))
print(out,digits=4)
write.csv(out,"examples.csv",row.names=FALSE)
print(with(dk,table(words>=64,combines)))
print(with(por,table(G2>=9,G3>=10)))
print(range(dk$months))
print(with(ey,table(confidence,correct)))

# Plot observed proportions, retaining the actual predictor in every fit.
draw <- function() {
  ink <- "#18344B"
  teal <- "#00786C"
  red <- "#B34A26"
  grey <- "#536B7B"
  par(mfrow=c(1,3),mar=c(4.2,3.4,4.1,1),mgp=c(2.2,.6,0),las=1,
      xaxs="i",yaxs="i",fg=ink,col.axis=grey,col.lab=ink,tcl=-.2)
  panel <- function(x,y,xt,limits,cutoff,title,subtitle,xlab) {
    plot.new()
    plot.window(limits,c(-.04,1.04))
    at <- (0:4)/4
    abline(h=at,col="#D9E2E6")
    axis(2,at,paste0(100*at,"%"),tick=FALSE,cex.axis=.78)
    axis(1,xt,cex.axis=.83)
    mtext(title,3,2.35,adj=0,font=2,cex=.99,col=ink)
    mtext(subtitle,3,1,adj=0,cex=.78,col=grey)
    mtext(xlab,1,2,cex=.85,col=ink)
    if(is.finite(cutoff)) abline(v=cutoff,lty=2,col=red,lwd=1.6)
    z <- sort(unique(x))
    rate <- tapply(y,x,mean)
    lines(z,rate,col=teal,lwd=1.7)
    points(z,rate,pch=21,bg=teal,col="white",cex=1.3)
  }
  panel(por$G2,por$G3>=10,c(0,5,9,15,19),c(-.6,19.6),8.5,
        "A   School grades","Final grade at least 10  (n = 649)","Second-period grade")
  panel(25*floor(dk$words/25)+12.5,dk$combines,seq(0,700,175),c(-10,755),63.5,
        "B   Early language","Combining words  (n = 3,606)","Words produced")
  panel(ey$confidence,ey$correct,seq(0,100,20),c(-4,104),NA,
        "C   Eyewitness decisions","Correct decision  (n = 2,773)","Confidence rating")
}
pdf("examples.pdf",width=11.5,height=3.75,pointsize=12,useDingbats=FALSE)
draw()
dev.off()
png("examples.png",width=1380,height=450,res=120,pointsize=12)
draw()
dev.off()

# Independent enumeration of all 1,023 nonconstant confidence groupings.
cells <- table(ey$confidence,ey$correct)
gain <- 2*outer(cells[,1],cells[,2])-outer(rowSums(cells),rowSums(cells))
scores <- vapply(1:1023,function(m) {
  block <- cumsum(c(1,as.integer(intToBits(m))[1:10]))
  sum(gain[outer(block,block,"<")])/prod(colSums(cells))
},numeric(1))
stopifnot(max(scores)<0)
print(max(scores))
