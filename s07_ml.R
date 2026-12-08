# eGDR x PTH: ML prediction module (train 2003-04 / temporal external validation 2005-06)
suppressMessages({library(dplyr); library(pROC); library(glmnet); library(xgboost); library(ranger)})
set.seed(2026)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

d <- readRDS("output/analytic.rds")
feats <- c("egdr","age","female","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH",
           "diabetes","htn","alcohol","pa","cvd","cancer")
cc <- d %>% filter(complete.cases(d[, c(feats, "pth_high65","SDDSRVYR","smoke","race","educ")]))
cat("complete-case n:", nrow(cc), " events:", sum(cc$pth_high65==1), "\n")
tr <- cc %>% filter(SDDSRVYR==3); te <- cc %>% filter(SDDSRVYR==4)
cat("train n:", nrow(tr), " events:", sum(tr$pth_high65==1),
    " | test n:", nrow(te), " events:", sum(te$pth_high65==1), "\n")

mkxy <- function(df, vars) list(x=as.matrix(df[, vars]), y=df$pth_high65)
base_vars  <- setdiff(feats, "egdr")
full_vars  <- feats
X <- list(
  base = list(tr=mkxy(tr, base_vars), te=mkxy(te, base_vars)),
  full = list(tr=mkxy(tr, full_vars), te=mkxy(te, full_vars))
)

## 1) logistic base vs +eGDR
fit_log <- function(v) {
  trd <- tr[, c("pth_high65", v)]; ted <- te[, c("pth_high65", v)]
  m <- glm(pth_high65 ~ ., data=trd, family=binomial())
  list(tr=as.numeric(predict(m, ted, type="response")), model=m)
}
lg_base <- fit_log(base_vars); lg_full <- fit_log(full_vars)

## 2) LASSO
lasso <- cv.glmnet(X$full$tr$x, X$full$tr$y, family="binomial", alpha=1, nfolds=10)
pr_lasso <- as.numeric(predict(lasso, X$full$te$x, type="response", s="lambda.min"))

## 3) XGBoost
dxtr <- xgb.DMatrix(X$full$tr$x, label=X$full$tr$y)
dxte <- xgb.DMatrix(X$full$te$x, label=X$full$te$y)
neg <- sum(X$full$tr$y==0); pos <- sum(X$full$tr$y==1)
xgb <- xgb.train(params=list(objective="binary:logistic", eval_metric="logloss",
                             max_depth=3, eta=0.05, subsample=0.8, colsample_bytree=0.8),
                 data=dxtr, nrounds=400, watchlist=list(train=dxtr),
                 scale_pos_weight=neg/pos, verbose=0,
                 callbacks=list(xgb.cb.early.stop(30, maximize=FALSE)))
pr_xgb <- as.numeric(predict(xgb, dxte))
cat("xgb best_iter:", xgb$best_iteration, "\n")

## 4) Random forest
rf <- ranger(dependent.variable.name="y", data=data.frame(y=factor(X$full$tr$y), X$full$tr$x),
             probability=TRUE, num.trees=600, respect.unordered.factors="partition")
pr_rf <- as.numeric(predict(rf, data=data.frame(X$full$te$x))$predictions[,"1"])

## ---- AUC table (external test) ----
auc <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, quiet=TRUE)))
y_te <- X$full$te$y
aucs <- data.frame(
  model=c("Logistic (base)","Logistic (+eGDR)","LASSO (+eGDR)","XGBoost (+eGDR)","RandomForest (+eGDR)"),
  AUC=c(auc(y_te, lg_base$tr), auc(y_te, lg_full$tr), auc(y_te, pr_lasso), auc(y_te, pr_xgb), auc(y_te, pr_rf)))
print(aucs)
write.csv(aucs, "output/ml_auc.csv", row.names=FALSE)

# DeLong: base vs +eGDR
roc_b <- pROC::roc(y_te, lg_base$tr, quiet=TRUE); roc_f <- pROC::roc(y_te, lg_full$tr, quiet=TRUE)
dl <- pROC::roc.test(roc_b, roc_f)
cat(sprintf("DeLong base vs +eGDR: delta=%.4f p=%.4g\n", dl$estimate[2]-dl$estimate[1], dl$p.value))

# NRI/IDI via PredictABEL (te 需带预测列)
suppressMessages(library(PredictABEL))
te2 <- te; te2$pr_base <- lg_base$tr; te2$pr_full <- lg_full$tr
rc <- tryCatch(reclassification(data=te2, cOutcome=which(names(te2)=="pth_high65"),
  predrisk1=te2$pr_base, predrisk2=te2$pr_full, cutoff=c(0,0.15,0.3,1)), error=function(e) cat("NRI skipped:", e$message, "\n"))
# calibration slopes
cal_slope <- function(y, p) { lp <- qlogis(pmin(pmax(p,1e-6),1-1e-6)); coef(glm(y~lp, family=binomial()))[2] }
cat(sprintf("calibration slopes: base=%.3f full=%.3f lasso=%.3f xgb=%.3f rf=%.3f\n",
  cal_slope(y_te, lg_base$tr), cal_slope(y_te, lg_full$tr), cal_slope(y_te, pr_lasso),
  cal_slope(y_te, pr_xgb), cal_slope(y_te, pr_rf)))

## ---- Figure 4: ROC panel ----
suppressMessages(library(ggplot2))
rocs <- list("Logistic base"=roc_b, "Logistic +eGDR"=roc_f,
             "LASSO"=pROC::roc(y_te, pr_lasso, quiet=TRUE),
             "XGBoost"=pROC::roc(y_te, pr_xgb, quiet=TRUE),
             "RandomForest"=pROC::roc(y_te, pr_rf, quiet=TRUE))
roc_df <- bind_rows(lapply(names(rocs), function(nm) {
  r <- rocs[[nm]]
  data.frame(model=paste0(nm, " (AUC=", sprintf("%.3f", as.numeric(r$auc)), ")"),
             fpr=1-r$specificities, tpr=r$sensitivities)
}))
roc_df$model <- factor(roc_df$model, levels=unique(roc_df$model))
p4 <- ggplot(roc_df, aes(fpr, tpr, color=model)) +
  geom_line(linewidth=0.9) + geom_abline(slope=1, intercept=0, linetype="dashed", color="grey50") +
  scale_color_manual(values=c("grey60","#2C7FB8","#41AB5D","#CB181D","#8073AC")) +
  labs(x="1 - Specificity", y="Sensitivity", color=NULL,
       title="External validation ROC (train 2003-04, test 2005-06)") +
  theme_classic(base_size=13) + theme(legend.position=c(0.68,0.32))
ggsave("output/figures/fig4_roc.png", p4, width=7, height=6, dpi=300)

## ---- Figure 5: calibration ----
cal_df <- bind_rows(lapply(list("Logistic +eGDR"=lg_full$tr, "LASSO"=pr_lasso, "XGBoost"=pr_xgb, "RandomForest"=pr_rf), function(p) {
  bins <- cut(p, breaks=quantile(p, seq(0,1,length.out=11)), include.lowest=TRUE)
  data.frame(pred=tapply(p, bins, mean), obs=tapply(y_te, bins, mean))
}), .id="model")
p5 <- ggplot(cal_df, aes(pred, obs, color=model)) +
  geom_point(size=2) + geom_line(linewidth=0.7) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="grey50") +
  scale_color_manual(values=c("#2C7FB8","#41AB5D","#CB181D","#8073AC")) +
  labs(x="Mean predicted risk", y="Observed event rate", color=NULL,
       title="Calibration on external test (deciles of risk)") +
  theme_classic(base_size=13) + theme(legend.position=c(0.7,0.25))
ggsave("output/figures/fig5_calibration.png", p5, width=7, height=6, dpi=300)

saveRDS(list(lg_base=lg_base$model, lg_full=lg_full$model, lasso=lasso, xgb=xgb, rf=rf,
             preds=list(base=lg_base$tr, full=lg_full$tr, lasso=pr_lasso, xgb=pr_xgb, rf=pr_rf),
             y_te=y_te, te=te, tr=tr), "output/ml_models.rds")
cat("DONE\n")
