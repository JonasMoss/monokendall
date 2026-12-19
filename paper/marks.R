# Run in paper/. All observations are constructed.
library(monokendall)
y <- 1:10
x <- as.integer(y >= 8)
changed <- x
changed[7:8] <- c(1, 0)
fit <- function(a, b) mono_tau(a, b, conf_int = FALSE)
xi <- function(a,b) unname(fit(a,b)$estimate)
stopifnot(
  abs(cor(x,y,method="kendall")-sqrt(21/45))<1e-12,
  xi(y,x)==1, abs(xi(x,y)-21/45)<1e-12,
  abs(xi(y,changed)-12/21)<1e-12, fit(y,changed)$multiple
)
pdf("marks.pdf", width=7.1, height=2.64, useDingbats=FALSE, pointsize=11)
ink <- "#172F42"
teal <- "#00796D"
rust <- "#BD4A24"
cols <- c(rust,teal)[x+1]
par(mfrow=c(1,2), mar=c(3.6,3.6,2.5,0.9), mgp=c(2,0.5,0),
    fg=ink,col.axis=ink,col.lab=ink,col.main=ink,las=1, tcl=-.2,
    xaxs="i", yaxs="i",family="Helvetica")
plot.new()
plot.window(c(.4,10.6),c(-.28,1.28))
title("A   Predict the result",adj=0,line=.9,cex.main=1.12)
axis(1,y)
axis(2,0:1,c("Fail","Pass"),tick=FALSE)
mtext("Exam mark",1,line=1.8)
lines(c(.6,7.5,7.5,10.4),c(0,0,1,1),col="#8396A3",lwd=2)
points(y,x,pch=c(16,17)[x+1],cex=1.2,col=cols)
text(3.7,.79,"Pass at 8 or above",col=ink)
plot.new()
plot.window(c(-.49,1.49),c(.3,10.7))
title("B   Predict the mark",adj=0,line=.9,cex.main=1.12)
axis(1,0:1,c("Fail","Pass"))
axis(2,c(1,4,7,8,10),tick=FALSE)
mtext("Exam result",1,line=1.8)
mtext("Mark",2,line=1.7,las=0)
segments(0:1,c(1,8),0:1,c(7,10),col="#8396A3",lwd=2)
points(x,y,pch=c(16,17)[x+1],cex=1.05,col=cols)
text(.15,4,"7 possible marks",adj=0,col=rust)
text(.85,9,"3 possible marks",adj=1,col=teal)
dev.off()
