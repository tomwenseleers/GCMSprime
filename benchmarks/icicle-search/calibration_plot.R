# Rebuild from published counts, from the repository root.
z <- read.csv("benchmarks/icicle-search/calibration.csv")
dest <- "GCMSprime/vignettes/articles/figures/icicle-calibration.png"
plot_calibration <- function(z, dest) {
  zcrit <- qnorm(.975)
  n <- z$n
  mid <- (z$observed+zcrit^2/(2*n))/(1+zcrit^2/n)
  half <- zcrit*sqrt(z$observed*(1-z$observed)/n+zcrit^2/(4*n^2))/(1+zcrit^2/n)
  z$lo <- pmax(0,mid-half)
  z$hi <- pmin(1,mid+half)
  grDevices::png(dest,width=1660,height=910,res=149,bg="white",type="cairo")
  on.exit(dev.off())
  ink <- "#142B40"
  muted <- "#445E74"
  accent <- c("#007D76","#994C28")
  par(mfrow=c(1,2),mai=c(.36,.39,.61,.18),omi=c(.92,.56,.14,.12),
      pty="s",las=1,mgp=c(2,.55,0),tck=-.012,col.axis=muted,fg=muted,
      family="sans",cex.axis=1.1,xaxs="i",yaxs="i")
  for (j in 1:2) {
    d <- z[z$panel==unique(z$panel)[j],]
    col <- accent[j]
    plot.new()
    plot.window(xlim=c(-.025,1.025),ylim=c(-.025,1.025),asp=1)
    ticks <- seq(0,1,.2)
    abline(h=ticks,v=ticks,col="#E0E9EC",lwd=1.2)
    segments(0,0,1,1,col="#74899A",lty="dashed",lwd=2)
    axis(1,at=ticks,labels=round(100*ticks),col="#A4B5BF")
    axis(2,at=ticks,labels=round(100*ticks),col="#A4B5BF")
    with(d,{
      segments(p,lo,p,hi,col=col,lwd=2.2)
      segments(p-.017,lo,p+.017,lo,col=col,lwd=2.2)
      segments(p-.017,hi,p+.017,hi,col=col,lwd=2.2)
      points(p,observed,pch=21,bg=col,col="white",cex=2,lwd=1.5)
      side <- if (j==1) ifelse(p>.9 | observed>p+.03,2,4) else
        ifelse(p<.2 | (p>.8 & p<.9),2,4)
      text(p,observed,n,pos=side,offset=.6,col=col,cex=1.04,font=2,xpd=NA)
    })
    mtext(sprintf("%s   (n = %s)",d$panel[1],format(sum(d$n),big.mark=",")),
          side=3,line=1.85,font=2,col=ink,cex=1.25)
    mtext(sprintf("Predicted %.1f%%     Observed %.1f%%",
                  100*weighted.mean(d$p,d$n),100*sum(d$correct)/sum(d$n)),
          side=3,line=.48,col=muted,cex=1.03)
  }
  mtext("Mean predicted probability (%)",side=1,outer=TRUE,line=.5,cex=1.1,col=ink)
  mtext("Correct first hits (%)",side=2,outer=TRUE,line=.5,las=0,cex=1.12,col=ink)
  mtext("Labels give the number of hits in each bin. Bars show 95% Wilson intervals. The dashed line marks perfect calibration.",
        side=1,outer=TRUE,line=2.32,cex=.91,col=muted)
}
plot_calibration(z,dest)
