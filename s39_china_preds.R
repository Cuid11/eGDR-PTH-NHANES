# s39: save China-cohort predictions (locked models) for fig4A ROC overlay
suppressMessages({library(dplyr); library(glmnet); library(xgboost); library(ranger)})
setwd("D:/投稿/预测模型/预测模型/eGDR_PTH")
d <- read.csv("本院数据/hospital_cohort.csv", fileEncoding="UTF-8-BOM")
feats <- c("egdr","age","female","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH",
           "diabetes","htn","alcohol","pa","cvd","cancer")
cc <- d %>% filter(complete.cases(d[, c(feats,"pth_high65")]))
M <- readRDS("output/ml_models.rds")
X <- as.matrix(cc[, feats])
out <- data.frame(
  y = cc$pth_high65,
  p_full = as.numeric(predict(M$lg_full, newdata=cc, type="response")),
  p_xgb  = as.numeric(predict(M$xgb, xgb.DMatrix(X)))
)
write.csv(out, "output/china_preds.csv", row.names=FALSE)
cat("saved output/china_preds.csv  n=", nrow(out), " events=", sum(out$y), "\n", sep="")
