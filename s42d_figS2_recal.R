setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
p <- read.csv("output/china_preds.csv")
lp <- qlogis(pmin(pmax(p$p_full,1e-6),1-1e-6))
cal0 <- glm(p$y ~ offset(lp), family=binomial())
d_int <- coef(cal0)[1]
p_adj <- plogis(lp + d_int)
cat("recalibration intercept:", round(d_int,3), "\n")
nb2 <- function(y, pr, th) sapply(th, function(t){ w <- pr>=t; sum(w & y==1)/length(y) - sum(w & y==0)/length(y) * t/(1-t) })
th <- c(0.02,0.05,0.08,0.10,0.15,0.20)
print(data.frame(th, locked=round(nb2(p$y,p$p_full,th),4), recal=round(nb2(p$y,p_adj,th),4),
      all=round(sapply(th,function(t) mean(p$y)-(1-mean(p$y))*t/(1-t)),4)))

# rebuild figS2 with locked + recalibrated curves
nb_full <- nb2(p$y, p$p_full, seq(0.01,0.30,by=0.005))
nb_rec  <- nb2(p$y, p_adj,   seq(0.01,0.30,by=0.005))
ths <- seq(0.01,0.30,by=0.005)
nb_all <- sapply(ths, function(t) mean(p$y)-(1-mean(p$y))*t/(1-t))
dec <- cut(p_adj, breaks=quantile(p_adj, seq(0,1,.1)), include.lowest=TRUE)
cal <- aggregate(cbind(obs=p$y, pred=p_adj) ~ dec, FUN=mean)
mkfig <- function() {
  par(mfrow=c(1,2), mar=c(4,4,2,1), cex=0.85)
  plot(ths, nb_rec, type="l", col="#4C78A8", lwd=2, ylim=range(c(nb_full,nb_rec,nb_all,0)),
       xlab="Threshold probability", ylab="Net benefit", main="")
  lines(ths, nb_full, col="#E45756", lwd=2, lty=1)
  lines(ths, nb_all, col="grey50", lty=2); abline(h=0, col="grey70", lty=3)
  legend("topright", c("Intercept-recalibrated","Locked (unrecalibrated)","Treat all","Treat none"),
         col=c("#4C78A8","#E45756","grey50","grey70"), lty=c(1,1,2,3), bty="n", cex=0.8)
  title(main="A  Decision-curve analysis (China)", adj=0, font.main=1)
  plot(cal$pred, cal$obs, pch=19, col="#4C78A8",
       xlab="Mean predicted risk (intercept-recalibrated)", ylab="Observed event rate", main="")
  abline(0,1,lty=2,col="grey50")
  title(main="B  Calibration after intercept recalibration", adj=0, font.main=1)
}
png("output/figures/figS2_china_dca_cal.png", width=7.0, height=3.6, units="in", res=300); mkfig(); dev.off()
tiff("submission_package/03_figures/Cui_figS2.tif", width=7.0, height=3.6, units="in", res=300, compression="lzw"); mkfig(); dev.off()
cat("figS2 rebuilt with recalibrated curve\n")
