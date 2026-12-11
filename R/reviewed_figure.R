# Clinical benchmark and structural sensitivity figure for the revised manuscript.
plot_reviewed <- function(directory, checks, contrasts) {
  png(file.path(directory,"figure1_clinical_checks.png"),width=2100,height=970,res=210)
  on.exit(dev.off())
  layout(matrix(1:2,nrow=1), widths=c(1,1.03))
  cols <- c("#28608B","#A94C28")
  par(mar=c(4.3,4.5,2.5,1.3),mgp=c(2.55,0.8,0),las=1,cex=0.96)
  dat <- subset(checks,study=="Clarity AD" & mapping=="Primary")
  plot(NA,xlim=c(0,80),ylim=c(0,2.3),xlab="Elapsed weeks",ylab="CDR-SB change",
       main="A   Clarity AD",bty="l",font.main=2)
  for (j in 1:2) {
    arm <- c("Placebo","Lecanemab")[j]
    a <- dat[dat$arm == arm, ]  # subset() would compare the arm column with itself
    lines(c(0,a$week),c(0,a$direct),col=cols[j],lwd=2)
    points(a$week,a$observed,pch=c(16,17)[j],col=cols[j],cex=0.82)
  }
  legend("topleft",c("Placebo","Lecanemab"),col=cols,pch=c(16,17),lwd=2,
         bty="n",cex=0.88)
  mtext("Points show observed means. Lines show direct transfer.",side=1,line=3.5,cex=0.73)
  par(mar=c(4.3,7.4,2.5,0.8))
  nms <- c("Amyloid_only","Plaque_emphasis","Primary","Tau_emphasis")
  plot(NA,xlim=c(-.001,.05),ylim=c(0.6,4.65),axes=FALSE,xlab="",ylab="",
       main="B   Add-on effects at week 76",font.main=2)
  axis(1,at=seq(0,.05,.01),labels=format(seq(0,.05,.01),nsmall=2))
  axis(2,at=1:4,labels=c("Amyloid only","Plaque emphasis","Reference","Tau emphasis"),tick=FALSE,cex.axis=.85)
  abline(v=0,col="grey65")
  for (j in 1:2) {
    d <- subset(contrasts,arm==c("Double","Triple")[j])
    points(d$gain[match(nms,d$mapping)],(1:4)+c(.10,-.10)[j],col=cols[j],pch=c(16,17)[j])
  }
  legend("topright",c("Etalanetug","Sitagliptin"),col=cols,pch=c(16,17),bty="n",cex=.8)
  mtext("Incremental CDR-SB points",side=1,line=2.4)
}
