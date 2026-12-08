# s38: external validation of eGDR-PTH association + locked prediction models
# on the China hospital cohort (Northern Theater General Hospital)
suppressMessages({library(dplyr); library(pROC); library(glmnet); library(xgboost); library(ranger); library(rms)})
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
con <- file("output/china_validation.txt", "wt"); sink(con, split=TRUE)

d <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
feats <- c("egdr","age","female","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH",
           "diabetes","htn","alcohol","pa","cvd","cancer")
cat("China cohort n:", nrow(d), " PTH>65:", sum(d$pth_high65,na.rm=TRUE),
    sprintf("(%.1f%%)\n\n", 100*mean(d$pth_high65,na.rm=TRUE)))

## ============ PART 1: association replication ============
cat("========== ASSOCIATION REPLICATION ==========\n")
d$egdr_z <- as.numeric(scale(d$egdr))
# adapted M3N: drop race (homogeneous) & educ (>2/3 missing); keep the rest
covs <- "age + female + smoke + alcohol + pa + cvd + cancer + egfr + ca_corr + LBXSPH"
fml <- as.formula(paste("pth_high65 ~ egdr_z +", covs))
m1 <- glm(fml, data=d, family=binomial())
ci <- confint.default(m1)
or <- exp(coef(m1)["egdr_z"]); lo <- exp(ci["egdr_z",1]); hi <- exp(ci["egdr_z",2])
cat(sprintf("eGDR per SD -> PTH>65: OR %.3f (%.3f-%.3f) P=%.2g  [n=%d, events=%d]\n",
            or, lo, hi, summary(m1)$coefficients["egdr_z",4],
            nobs(m1), sum(m1$data$pth_high65)))
cat("  NHANES main model: OR 0.715 (0.647-0.790)\n")
# continuous log(PTH)
m2 <- lm(as.formula(paste("log(pth) ~ egdr_z +", covs)), data=d)
ci2 <- confint.default(m2)
cat(sprintf("log(PTH) per SD eGDR: beta %.4f (%.4f to %.4f) P=%.2g\n",
            coef(m2)["egdr_z"], ci2["egdr_z",1], ci2["egdr_z",2],
            summary(m2)$coefficients["egdr_z",4]))
# direct-effect analogue (+ vitd)
m3 <- glm(as.formula(paste("pth_high65 ~ egdr_z + vitd +", covs)), data=d, family=binomial())
ci3 <- confint.default(m3)
cat(sprintf("+25(OH)D (direct effect): OR %.3f (%.3f-%.3f) P=%.2g\n",
            exp(coef(m3)["egdr_z"]), exp(ci3["egdr_z",1]), exp(ci3["egdr_z",2]),
            summary(m3)$coefficients["egdr_z",4]))

## ============ PART 2: locked prediction models ============
cat("\n========== PREDICTION VALIDATION (locked models, no refit) ==========\n")
M <- readRDS("output/ml_models.rds")

score_all <- function(dd, label) {
  y <- dd$pth_high65
  X <- as.matrix(dd[, feats])
  p_base <- as.numeric(predict(M$lg_base, newdata=dd, type="response"))
  p_full <- as.numeric(predict(M$lg_full, newdata=dd, type="response"))
  p_lasso <- as.numeric(predict(M$lasso, X, type="response", s="lambda.min"))
  p_xgb  <- as.numeric(predict(M$xgb, xgb.DMatrix(X)))
  p_rf   <- as.numeric(predict(M$rf, data=data.frame(X))$predictions[,"1"])
  preds <- list(base=p_base, full=p_full, lasso=p_lasso, xgb=p_xgb, rf=p_rf)
  cat(sprintf("\n--- %s (n=%d, events=%d, %.1f%%) ---\n", label, nrow(dd), sum(y), 100*mean(y)))
  res <- data.frame(model=names(preds), AUC=NA, lo=NA, hi=NA, cal_int=NA, cal_slope=NA, brier=NA)
  for (i in seq_along(preds)) {
    p <- preds[[i]]
    r <- roc(y, p, quiet=TRUE); ci <- ci.auc(r)
    lp <- qlogis(pmin(pmax(p,1e-6),1-1e-6))
    cal <- glm(y ~ lp, family=binomial())
    cal0 <- glm(y ~ offset(lp), family=binomial())
    res[i,] <- list(names(preds)[i], as.numeric(ci[2]), as.numeric(ci[1]), as.numeric(ci[3]),
                    coef(cal0)[1], coef(cal)[2], mean((p-y)^2))
    cat(sprintf("%-6s AUC %.3f (%.3f-%.3f)  cal-int %.3f  cal-slope %.3f  Brier %.4f\n",
                names(preds)[i], ci[2], ci[1], ci[3], coef(cal0)[1], coef(cal)[2], mean((p-y)^2)))
  }
  cat("  NHANES test AUCs: base .758 full .758 lasso .759 xgb .767 rf .769\n")
  list(preds=preds, y=y, res=res)
}

cc <- d %>% filter(complete.cases(d[, c(feats,"pth_high65")]))
out1 <- score_all(cc, "primary complete-case")
write.csv(out1$res, "output/china_validation_auc.csv", row.names=FALSE)

# sensitivity: pa imputed to 0 (mode)
d2 <- d; d2$pa[is.na(d2$pa)] <- 0
cc2 <- d2 %>% filter(complete.cases(d2[, c(feats,"pth_high65")]))
out2 <- score_all(cc2, "sensitivity: pa imputed to mode(0)")
write.csv(out2$res, "output/china_validation_auc_pa0.csv", row.names=FALSE)

## ============ PART 3: nomogram (3-var) validation ============
cat("\n========== NOMOGRAM (eGDR+25(OH)D+eGFR) ==========\n")
nh <- readRDS("output/analytic.rds")
nh$w <- nh$wt4yr / mean(nh$wt4yr, na.rm=TRUE)
ddist <- datadist(nh); options(datadist="ddist")
fnom <- lrm(pth_high65 ~ egdr + vitd + egfr, data=nh, weights=w, x=TRUE, y=TRUE)
for (obj in list(list(cc,"primary"), list(cc2,"pa=0 sens"))) {
  dd <- obj[[1]]
  lp <- predict(fnom, newdata=dd)
  ok <- !is.na(lp)
  rc <- roc(dd$pth_high65[ok], as.numeric(lp[ok]), quiet=TRUE)
  cat(sprintf("%-12s C-index %.3f (%.3f-%.3f)  [NHANES internal 0.720]\n",
              obj[[2]], as.numeric(rc$auc), ci.auc(rc)[1], ci.auc(rc)[3]))
}
sink(); close(con)
cat("DONE -> output/china_validation.txt\n")
