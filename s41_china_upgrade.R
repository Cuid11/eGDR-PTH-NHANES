# s41: China-cohort replication upgrade (v6.6)
#  1. Association without pa (per local validation protocol: pa/educ excluded by design)
#     - complete case (no pa), MICE (m=10) on full n=3297
#     - continuous log(PTH) designated primary replication outcome (assay grounds)
#  2. Threshold sensitivity: local ULN (=65 pg/mL, coincides) + prevalence-matched cutoff
#  3. Between-cohort compatibility z-test + minimum detectable effect (power statement)
#  4. Exploratory: joint dual mediation (25(OH)D + UA), bootstrap B=1000
#  5. Exploratory: eGDR vs HOMA-IR / TyG head-to-head
#  6. Two-cohort eGDR distribution histogram (supplementary figure)
suppressMessages({library(dplyr); library(mice); library(pROC)})
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
con <- file("output/s41_china_upgrade.txt", "wt"); sink(con, split=TRUE)

d <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
d$logpth <- log(d$pth)
d$egdr_z <- as.numeric(scale(d$egdr))
SD_CN <- sd(d$egdr); SD_NH <- 2.56
cat("China n =", nrow(d), " SD(eGDR) =", round(SD_CN,3), "\n")

## design-based covariate set: pa and educ excluded (local protocol sec.4/6)
covs <- "age + female + smoke + alcohol + cvd + cancer + egfr + ca_corr + LBXSPH"

cat("\n========== 1. ASSOCIATION, NO-pa ==========\n")
ccvars <- c("pth_high65","logpth","egdr_z","age","female","smoke","alcohol",
            "cvd","cancer","egfr","ca_corr","LBXSPH")
cc <- d[complete.cases(d[,ccvars]),]
cat("complete-case (no pa): n =", nrow(cc), " events =", sum(cc$pth_high65), "\n")

fit_bin <- glm(as.formula(paste("pth_high65 ~ egdr_z +", covs)), data=cc, family=binomial())
b <- summary(fit_bin)$coefficients["egdr_z",]; ci <- confint.default(fit_bin)["egdr_z",]
cat(sprintf("CC  binary : OR %.3f (%.3f-%.3f) P=%.4f  [SE=%.3f]\n",
            exp(b[1]), exp(ci[1]), exp(ci[2]), b[4], b[2]))
fit_con <- lm(as.formula(paste("logpth ~ egdr_z +", covs)), data=cc)
b2 <- summary(fit_con)$coefficients["egdr_z",]; ci2 <- confint.default(fit_con)["egdr_z",]
cat(sprintf("CC  contin : beta %.4f (%.4f to %.4f) P=%.4f  [SE=%.4f]\n",
            b2[1], ci2[1], ci2[2], b2[4], b2[2]))
SE_CC_BIN <- b[2]; SE_CC_CON <- b2[2]; N_CC <- nrow(cc)

## MICE on full cohort (same strategy as NHANES main analysis, unweighted pooled)
cat("\n--- MICE (m=10, unweighted pooled) ---\n")
impvars <- c("pth_high65","logpth","egdr_z","vitd","ua","age","female","smoke","alcohol",
             "cvd","cancer","egfr","ca_corr","LBXSPH","bmi","hba1c","diabetes","htn")
di <- d[, impvars]
ini <- mice(di, maxit=0, printFlag=FALSE)
meth <- ini$method; pred <- ini$predictorMatrix
meth["pth_high65"] <- "logreg"
set.seed(2026)
imp <- mice(di, m=10, maxit=20, method=meth, predictorMatrix=pred, printFlag=FALSE)
fb <- with(imp, glm(as.formula(paste("pth_high65 ~ egdr_z +", covs)), family=binomial()))
fc <- with(imp, lm(as.formula(paste("logpth ~ egdr_z +", covs))))
pb <- summary(pool(fb)); pc <- summary(pool(fc))
rb <- pb[pb$term=="egdr_z",]; rc <- pc[pc$term=="egdr_z",]
cat(sprintf("MICE binary : OR %.3f (%.3f-%.3f) P=%.4f  [SE=%.3f, n=%d]\n",
            exp(rb$estimate), exp(rb$estimate-1.96*rb$std.error),
            exp(rb$estimate+1.96*rb$std.error), rb$p.value, rb$std.error, nrow(d)))
cat(sprintf("MICE contin : beta %.4f (%.4f to %.4f) P=%.4f  [SE=%.4f]\n",
            rc$estimate, rc$estimate-1.96*rc$std.error, rc$estimate+1.96*rc$std.error,
            rc$p.value, rc$std.error))

cat("\n--- current s38 model (with pa) for reference ---\n")
cat("binary OR 0.898 (0.698-1.155) P=0.40 n=1608 ; contin beta -0.0194 P=0.064\n")

## ========== 2. threshold sensitivity ==========
cat("\n========== 2. THRESHOLD SENSITIVITY ==========\n")
cat("Local assay (Roche cobas) reference 15-65 pg/mL: ULN = 65 -> coincides with primary cutoff (documented).\n")
qc <- as.numeric(quantile(d$pth, 1-0.114))   # prevalence-matched to NHANES 11.4%
cat(sprintf("Prevalence-matched cutoff (top 11.4%% of China cohort): PTH >= %.1f pg/mL\n", qc))
d$pth_pm <- as.integer(d$pth >= qc)
ccpm <- d[complete.cases(d[,ccvars]),]
ccpm$pth_pm <- as.integer(ccpm$pth >= qc)
fpm <- glm(as.formula(paste("pth_pm ~ egdr_z +", covs)), data=ccpm, family=binomial())
bpm <- summary(fpm)$coefficients["egdr_z",]; cipm <- confint.default(fpm)["egdr_z",]
cat(sprintf("CC  binary (prevalence-matched): OR %.3f (%.3f-%.3f) P=%.4f [n=%d, events=%d]\n",
            exp(bpm[1]), exp(cipm[1]), exp(cipm[2]), bpm[4], nrow(ccpm), sum(ccpm$pth_pm)))

## ========== 3. compatibility + power ==========
cat("\n========== 3. BETWEEN-COHORT COMPATIBILITY & POWER ==========\n")
OR_NH <- 0.715; SE_NH <- (log(0.790)-log(0.647))/(2*1.96)
comp <- function(or2, se2, tag) {
  z <- (log(or2)-log(OR_NH))/sqrt(SE_NH^2+se2^2)
  cat(sprintf("%s: z = %.2f, P = %.3f -> estimates %s\n", tag, z, 2*pnorm(-abs(z)),
              ifelse(2*pnorm(-abs(z))>0.05,"statistically compatible","differ")))
  mde <- exp(-qnorm(0.975)*se2 - qnorm(0.80)*se2)  # OR per SD detectable w/ 80% power (protective side)
  cat(sprintf("   MDE (80%% power, 2-sided .05): OR per SD = %.3f\n", mde))
}
comp(exp(b[1]), SE_CC_BIN, sprintf("CC no-pa (n=%d)", N_CC))
comp(exp(rb$estimate), rb$std.error, "MICE (n=3297)")
cat(sprintf("per-unit OR scale: NHANES %.3f vs China CC %.3f (attenuation %.0f%%)\n",
            OR_NH^(1/SD_NH), exp(b[1])^(1/SD_CN),
            100*(1-(1-exp(b[1])^(1/SD_CN))/(1-OR_NH^(1/SD_NH)))))
cat(sprintf("per-SD beta magnitude ratio China/NHANES = %.2f\n", b2[1]/-0.0700))

## ========== 4. exploratory: joint dual mediation ==========
cat("\n========== 4. EXPLORATORY DUAL MEDIATION (25(OH)D + UA) ==========\n")
mcovs <- c("age","female","smoke","alcohol","cvd","cancer","egfr","ca_corr","LBXSPH")
mvars <- c("egdr_z","vitd","ua","logpth", mcovs)
cm <- d[complete.cases(d[,mvars]),]
cat("mediation complete-case n =", nrow(cm), "\n")
estf <- function(x) {
  a1 <- unname(coef(lm(reformulate(c("egdr_z",mcovs), response="vitd"), data=x))["egdr_z"])
  a2 <- unname(coef(lm(reformulate(c("egdr_z",mcovs), response="ua"),   data=x))["egdr_z"])
  m  <- lm(reformulate(c("egdr_z","vitd","ua",mcovs), response="logpth"), data=x)
  b1 <- unname(coef(m)["vitd"]); b2 <- unname(coef(m)["ua"]); cp <- unname(coef(m)["egdr_z"])
  jind <- a1*b1 + a2*b2
  c(a1=a1, a2=a2, b1=b1, b2=b2, jind=jind, direct=cp, prop=jind/(jind+cp))
}
pt <- estf(cm)
set.seed(2026); B <- 1000
res <- matrix(NA, B, 2, dimnames=list(NULL, c("jind","prop"))); ok <- 0
for (i in seq_len(B)) {
  r <- tryCatch(estf(cm[sample(seq_len(nrow(cm)), replace=TRUE),]), error=function(e) NULL)
  if (!is.null(r)) { ok <- ok+1; res[ok,] <- c(r["jind"], r["prop"]) }
}
res <- res[complete.cases(res),,drop=FALSE]
cat(sprintf("a1=%.4f a2=%.4f b1=%.5f b2=%.5f\n", pt["a1"],pt["a2"],pt["b1"],pt["b2"]))
cat(sprintf("joint indirect = %.5f (%.5f to %.5f)\n", pt["jind"],
            quantile(res[,"jind"],.025), quantile(res[,"jind"],.975)))
cat(sprintf("JOINT proportion mediated = %.1f%% (%.1f to %.1f) [boots=%d]\n",
            100*pt["prop"], 100*quantile(res[,"prop"],.025), 100*quantile(res[,"prop"],.975), nrow(res)))
cat("NHANES joint proportion: 52.0% (single 28.6/27.6, same-sample sum 56.8)\n")

## ========== 5. exploratory: HOMA-IR / TyG head-to-head ==========
cat("\n========== 5. EXPLORATORY eGDR vs HOMA-IR vs TyG ==========\n")
d$homa <- d$glu_f * d$ins_f / 22.5
d$tyg  <- log((d$tg*88.57) * (d$glu_f*18.0) / 2)
hvars <- c("pth_high65","logpth","egdr_z","homa","tyg", mcovs)
ch <- d[complete.cases(d[,hvars]),]
ch$homa_z <- as.numeric(scale(log(ch$homa))); ch$tyg_z <- as.numeric(scale(ch$tyg))
cat("head-to-head complete-case n =", nrow(ch), " events =", sum(ch$pth_high65), "\n")
for (v in c("egdr_z","homa_z","tyg_z")) {
  f <- glm(as.formula(paste("pth_high65 ~", v, "+", paste(mcovs,collapse="+"))),
           data=ch, family=binomial())
  bb <- summary(f)$coefficients[v,]; cci <- confint.default(f)[v,]
  fc2 <- lm(as.formula(paste("logpth ~", v, "+", paste(mcovs,collapse="+"))), data=ch)
  bc <- summary(fc2)$coefficients[v,]
  cat(sprintf("%-7s binary OR %.3f (%.3f-%.3f) P=%.3g | contin beta %+.4f P=%.3g\n",
              v, exp(bb[1]), exp(cci[1]), exp(cci[2]), bb[4], bc[1], bc[4]))
}
ra <- roc(ch$pth_high65, ch$egdr_z, quiet=TRUE)
rh <- roc(ch$pth_high65, -ch$homa_z, quiet=TRUE)
rt <- roc(ch$pth_high65, -ch$tyg_z, quiet=TRUE)
cat(sprintf("univariable AUC: eGDR %.3f, HOMA-IR %.3f, TyG %.3f\n",
            auc(ra), auc(rh), auc(rt)))

## ========== 6. two-cohort eGDR distribution figure ==========
cat("\n========== 6. eGDR DISTRIBUTION FIGURE ==========\n")
nh <- readRDS("output/analytic.rds")
tiff("output/figS_eGDR_distribution.tif", width=7.0, height=3.6, units="in",
     res=300, compression="lzw")
par(mfrow=c(1,2), mar=c(4,4,2,1), cex=0.85)
hist(nh$egdr, breaks=40, col="#4C78A8", border="white", main="",
     xlab="eGDR (mg/kg/min)", ylab="Participants", freq=TRUE)
title(main="A  NHANES 2003-2006", adj=0, font.main=1)
abline(v=8.2, lty=2, col="grey40")
hist(d$egdr, breaks=40, col="#E45756", border="white", main="",
     xlab="eGDR (mg/kg/min)", ylab="Participants", freq=TRUE)
title(main="B  Chinese hospital cohort", adj=0, font.main=1)
abline(v=8.2, lty=2, col="grey40")
dev.off()
cat("saved output/figS_eGDR_distribution.tif\n")
cat(sprintf("China: median eGDR %.1f, %% below 8.2 = %.1f%%\n",
            median(d$egdr), 100*mean(d$egdr<8.2)))
cat(sprintf("NHANES: median eGDR %.1f, %% below 8.2 = %.1f%%\n",
            median(nh$egdr,na.rm=TRUE), 100*mean(nh$egdr<8.2,na.rm=TRUE)))

sink(); close(con)
cat("DONE s41 -> output/s41_china_upgrade.txt\n")
