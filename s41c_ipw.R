# s41c: IPW sensitivity for outcome/covariate-dependent missingness (two-phase weighting)
# Selection model uses always-observed vars incl. outcome (valid for R depends on X,Y observed)
suppressMessages(library(dplyr))
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
con <- file("output/s41c_ipw.txt", "wt"); sink(con, split=TRUE)
d <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
d$logpth <- log(d$pth); d$egdr_z <- as.numeric(scale(d$egdr))
d$src <- as.integer(d$source=="dm")
covs <- "age + female + smoke + alcohol + cvd + cancer + egfr + ca_corr + LBXSPH"
renvars <- c("logpth","egdr_z","pth_high65","age","female","smoke","alcohol","cvd","cancer","egfr","ca_corr","LBXSPH")
d$R <- as.integer(complete.cases(d[, renvars]))
cat("complete (renal panel):", sum(d$R==1), " of ", nrow(d), "\n")

# selection model on always-available vars (+ outcome, per two-phase design theory)
selvars <- c("age","female","src","waist","bmi","hba1c","htn","diabetes",
             "cvd","cancer","ckd_hx","logpth")
seldf <- d[complete.cases(d[, c("R", selvars)]),]
cat("selection model n =", nrow(seldf), "\n")
fsel <- glm(as.formula(paste("R ~", paste(selvars, collapse="+"))), data=seldf, family=binomial())
seldf$ps <- pmin(pmax(predict(fsel, type="response"), 0.05), 1)
cat("propensity range:", round(range(seldf$ps),3), "\n")

cc <- seldf[seldf$R==1,]; cc$w <- 1/cc$ps
cat("IPW weight range:", round(range(cc$w),2), " mean:", round(mean(cc$w),2), "\n")

m_cc  <- lm(as.formula(paste("logpth ~ egdr_z +", covs)), data=cc)
m_ipw <- lm(as.formula(paste("logpth ~ egdr_z +", covs)), data=cc, weights=w)
# robust SE via sandwich if available, else bootstrap
set.seed(2028); B <- 500
bt <- replicate(B, {
  i <- sample(seq_len(nrow(cc)), replace=TRUE)
  coef(lm(as.formula(paste("logpth ~ egdr_z +", covs)), data=cc[i,], weights=cc$w[i]))["egdr_z"]
})
se_b <- sd(bt)
est <- coef(m_ipw)["egdr_z"]
cat(sprintf("CC     : beta %.4f  P=%.4f\n", coef(m_cc)["egdr_z"], summary(m_cc)$coefficients["egdr_z",4]))
cat(sprintf("IPW    : beta %.4f  bootSE %.4f  95%%CI (%.4f, %.4f)  P=%.4f\n",
            est, se_b, est-1.96*se_b, est+1.96*se_b, 2*pnorm(-abs(est/se_b))))
cat("reference: MICE beta -0.0001 (P=1.0) ; CC no-renal-adj beta -0.0290 (P=0.004)\n")

# binary IPW
set.seed(2029)
bb <- replicate(B, {
  i <- sample(seq_len(nrow(cc)), replace=TRUE)
  coef(glm(as.formula(paste("pth_high65 ~ egdr_z +", covs)), data=cc[i,],
           family=binomial(), weights=cc$w[i]))["egdr_z"]
})
estb <- coef(glm(as.formula(paste("pth_high65 ~ egdr_z +", covs)), data=cc,
                 family=binomial(), weights=cc$w))["egdr_z"]
seb <- sd(bb)
cat(sprintf("IPW binary: OR %.3f (%.3f-%.3f) P=%.4f\n",
            exp(estb), exp(estb-1.96*seb), exp(estb+1.96*seb), 2*pnorm(-abs(estb/seb))))
sink(); close(con)
cat("DONE s41c\n")
