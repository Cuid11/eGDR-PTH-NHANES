# s42: China baseline table (with SMD vs NHANES) + China DCA/calibration supplementary figure
suppressMessages(library(dplyr))
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
con <- file("output/s42_china_baseline.txt", "wt"); sink(con, split=TRUE)

cn <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
nh <- readRDS("output/analytic.rds")

q <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x,na.rm=TRUE), quantile(x,.25,na.rm=TRUE), quantile(x,.75,na.rm=TRUE))
ms <- function(x) sprintf("%.1f ± %.1f", mean(x,na.rm=TRUE), sd(x,na.rm=TRUE))
pct <- function(x) sprintf("%.1f%%", 100*mean(x,na.rm=TRUE))
navail <- function(x) sum(!is.na(x))

smd_c <- function(a, b) (mean(a,na.rm=TRUE)-mean(b,na.rm=TRUE)) /
  sqrt((sd(a,na.rm=TRUE)^2+sd(b,na.rm=TRUE)^2)/2)
smd_b <- function(a, b) (mean(a,na.rm=TRUE)-mean(b,na.rm=TRUE)) /
  sqrt((mean(a,na.rm=TRUE)*(1-mean(a,na.rm=TRUE))+mean(b,na.rm=TRUE)*(1-mean(b,na.rm=TRUE)))/2)

cat("==== China baseline (All / PTH<=65 / PTH>65) + SMD vs NHANES ====\n")
hi <- cn$pth_high65==1; lo <- cn$pth_high65==0
row <- function(label, v, nhvar=NULL, type="c", avail=TRUE) {
  cnall <- if(type=="c") ms(cn[[v]]) else pct(cn[[v]])
  cnlo  <- if(type=="c") ms(cn[[v]][lo]) else pct(cn[[v]][lo])
  cnhi  <- if(type=="c") ms(cn[[v]][hi]) else pct(cn[[v]][hi])
  s <- ""
  if (!is.null(nhvar)) s <- sprintf("%.2f", if(type=="c") smd_c(cn[[v]], nh[[nhvar]]) else smd_b(cn[[v]], nh[[nhvar]]))
  av <- if(avail) sprintf(" [n=%d]", navail(cn[[v]])) else ""
  cat(sprintf("%-34s %-20s %-20s %-20s SMD %s%s\n", label, cnall, cnlo, cnhi, s, av))
}
row("Age, yr", "age", "age")
row("Female", "female", "female", "b")
row("Diabetes", "diabetes", "diabetes", "b")
row("Hypertension", "htn", "htn", "b")
row("HbA1c, % (median IQR)", "hba1c"); cat("   NHANES hba1c mean:", ms(nh$hba1c), "\n")
row("Waist, cm", "waist", "BMXWAIST")
row("BMI", "bmi", "bmi")
row("eGDR", "egdr", "egdr")
row("PTH, pg/mL (median IQR)", "pth"); cat("   NHANES pth:", q(nh$pth), "\n")
row("25(OH)D, nmol/L (median IQR)", "vitd"); cat("   NHANES vitd:", q(nh$vitd), "\n")
row("Uric acid, mg/dL", "ua", "LBXSUA")
row("eGFR", "egfr", "egfr")
row("Corrected calcium, mg/dL", "ca_corr", "ca_corr")
row("Phosphate, mg/dL", "LBXSPH", "LBXSPH")
row("Smoking", "smoke", "smoke", "b")
row("Alcohol", "alcohol", "alcohol", "b")
row("CVD history", "cvd", "cvd", "b")
row("Cancer history", "cancer", "cancer", "b")
row("CKD history", "ckd_hx", NULL, "b")
cat(sprintf("Fasting glucose [n=%d], insulin [n=%d], TG [n=%d]\n",
            navail(cn$glu_f), navail(cn$ins_f), navail(cn$tg)))

## ---- China DCA + calibration supplementary figure ----
p <- read.csv("output/china_preds.csv")
nb <- function(y, pr, th) sapply(th, function(t){ w <- pr>=t; (mean(y[w])/1 - 0) * mean(w) - (t/(1-t)) * mean(!y[w] & w) })
# standard net benefit: TP/n - FP/n * t/(1-t)
nb2 <- function(y, pr, th) sapply(th, function(t){ w <- pr>=t; sum(w & y==1)/length(y) - sum(w & y==0)/length(y) * t/(1-t) })
th <- seq(0.01, 0.30, by=0.005)
nb_full <- nb2(p$y, p$p_full, th); nb_xgb <- nb2(p$y, p$p_xgb, th)
nb_all  <- sapply(th, function(t) mean(p$y) - (1-mean(p$y))*t/(1-t))

# calibration deciles for p_full
dec <- cut(p$p_full, breaks=quantile(p$p_full, seq(0,1,.1)), include.lowest=TRUE)
cal <- aggregate(cbind(obs=p$y, pred=p$p_full) ~ dec, FUN=mean)

mkfig <- function() {
  par(mfrow=c(1,2), mar=c(4,4,2,1), cex=0.85)
  plot(th, nb_full, type="l", col="#4C78A8", lwd=2, ylim=range(c(nb_full,nb_xgb,nb_all,0)),
       xlab="Threshold probability", ylab="Net benefit", main="")
  lines(th, nb_xgb, col="#E45756", lwd=2)
  lines(th, nb_all, col="grey50", lty=2); abline(h=0, col="grey70", lty=3)
  legend("topright", c("Logistic + eGDR (locked)","XGBoost (locked)","Treat all","Treat none"),
         col=c("#4C78A8","#E45756","grey50","grey70"), lty=c(1,1,2,3), bty="n", cex=0.8)
  title(main="A  Decision-curve analysis (China)", adj=0, font.main=1)
  plot(cal$pred, cal$obs, pch=19, col="#4C78A8", xlim=range(cal$pred)*c(.8,1.2),
       ylim=range(c(cal$obs,cal$pred))*c(.8,1.2),
       xlab="Mean predicted risk", ylab="Observed event rate", main="")
  abline(0,1,lty=2,col="grey50")
  title(main="B  Calibration (China, logistic + eGDR)", adj=0, font.main=1)
}
png("output/figures/figS2_china_dca_cal.png", width=7.0, height=3.6, units="in", res=300)
mkfig(); dev.off()
tiff("submission_package/03_figures/Cui_figS2.tif", width=7.0, height=3.6, units="in", res=300, compression="lzw")
mkfig(); dev.off()
cat("\nfigS2 (China DCA + calibration) written\n")
sink(); close(con); cat("DONE s42\n")
