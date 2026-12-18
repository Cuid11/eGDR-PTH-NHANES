# s41d: render figS1 to PNG (reading/04 version) + TIFF (submission package)
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
d <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
nh <- readRDS("output/analytic.rds")
mk <- function() {
  par(mfrow=c(1,2), mar=c(4,4,2,1), cex=0.85)
  hist(nh$egdr, breaks=40, col="#4C78A8", border="white", main="",
       xlab="eGDR (mg/kg/min)", ylab="Participants", freq=TRUE)
  title(main="A  NHANES 2003-2006", adj=0, font.main=1)
  abline(v=8.2, lty=2, col="grey40")
  hist(d$egdr, breaks=40, col="#E45756", border="white", main="",
       xlab="eGDR (mg/kg/min)", ylab="Participants", freq=TRUE)
  title(main="B  Chinese hospital cohort", adj=0, font.main=1)
  abline(v=8.2, lty=2, col="grey40")
}
png("output/figures/figS1_egdr_distribution.png", width=7.0, height=3.6, units="in", res=300)
mk(); dev.off()
tiff("submission_package/03_figures/Cui_figS1.tif", width=7.0, height=3.6, units="in", res=300, compression="lzw")
mk(); dev.off()
cat("figS1 PNG + TIFF written\n")
