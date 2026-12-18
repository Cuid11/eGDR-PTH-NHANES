suppressMessages({library(dplyr); library(mice)})
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
d <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
d$logpth <- log(d$pth); d$egdr_z <- as.numeric(scale(d$egdr))
d$src <- as.integer(d$source=="dm")
covs <- "age + female + smoke + alcohol + cvd + cancer + egfr + ca_corr + LBXSPH"
impvars <- c("pth_high65","logpth","egdr_z","vitd","ua","age","female","smoke","alcohol",
             "cvd","cancer","egfr","ca_corr","LBXSPH","bmi","hba1c","diabetes","htn","src","waist")
di <- d[, impvars]
ini <- mice(di, maxit=0, printFlag=FALSE); meth <- ini$method
meth["pth_high65"] <- "logreg"
set.seed(2027)
imp <- mice(di, m=10, maxit=20, method=meth, predictorMatrix=ini$predictorMatrix, printFlag=FALSE)
fc <- with(imp, lm(as.formula(paste("logpth ~ egdr_z +", covs))))
rc <- summary(pool(fc)); r <- rc[rc$term=="egdr_z",]
cat(sprintf("MICE+src contin: beta %.4f (%.4f to %.4f) P=%.4f\n",
  r$estimate, r$estimate-1.96*r$std.error, r$estimate+1.96*r$std.error, r$p.value))
fb <- with(imp, glm(as.formula(paste("pth_high65 ~ egdr_z +", covs)), family=binomial()))
rb <- summary(pool(fb)); r2 <- rb[rb$term=="egdr_z",]
cat(sprintf("MICE+src binary : OR %.3f (%.3f-%.3f) P=%.4f\n",
  exp(r2$estimate), exp(r2$estimate-1.96*r2$std.error), exp(r2$estimate+1.96*r2$std.error), r2$p.value))
cc <- d[complete.cases(d[,c("logpth","egdr_z","age","female","smoke","alcohol","cvd","cancer","egfr","ca_corr","LBXSPH")]),]
m1 <- lm(as.formula(paste("logpth ~ egdr_z +", covs)), data=cc)
m2 <- lm(logpth ~ egdr_z + age + female + smoke + alcohol + cvd + cancer, data=cc)
cat(sprintf("CC full-adj: beta %.4f P=%.4f | CC no-renal-adj: beta %.4f P=%.4f (n=%d)\n",
  coef(m1)["egdr_z"], summary(m1)$coefficients["egdr_z",4],
  coef(m2)["egdr_z"], summary(m2)$coefficients["egdr_z",4], nrow(cc)))
