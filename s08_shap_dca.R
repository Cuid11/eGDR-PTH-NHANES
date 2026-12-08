# eGDR x PTH: SHAP + DCA + nomogram
suppressMessages({library(dplyr); library(ggplot2); library(SHAPforxgboost); library(xgboost);
                  library(dcurves); library(rms)})
set.seed(2026)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
M <- readRDS("output/ml_models.rds")
xgb <- M$xgb; te <- M$te; tr <- M$tr

## ---- Figure 6: SHAP summary (XGBoost) ----
feats <- c("egdr","age","female","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH",
           "diabetes","htn","alcohol","pa","cvd","cancer")
Xte <- as.matrix(te[, feats])
shap <- SHAPforxgboost::shap.prep(xgb, X_train = Xte, top_n = 15)
labmap <- c(egdr="eGDR", age="Age", female="Female", bmi="BMI", hba1c="HbA1c",
            egfr="eGFR", vitd="25(OH)D", ca_corr="Corr. calcium", LBXSPH="Phosphorus",
            diabetes="Diabetes", htn="Hypertension", alcohol="Alcohol", pa="Phys. activity",
            cvd="CVD", cancer="Cancer")
p6 <- SHAPforxgboost::shap.plot.summary(shap) +
  ggplot2::scale_x_discrete(labels=labmap) +
  labs(title="SHAP summary (XGBoost, external test set)")
ggsave("output/figures/fig6_shap.png", p6, width=8, height=6, dpi=300)
imp <- shap[, .(mean_abs = mean(abs(value))), by=variable][order(-mean_abs)]
cat("SHAP importance:\n"); print(imp)
write.csv(imp, "output/shap_importance.csv", row.names=FALSE)

## ---- Figure 7: DCA ----
dca_df <- data.frame(y = M$y_te,
  log_full = M$preds$full, lasso = M$preds$lasso, xgb = M$preds$xgb, rf = M$preds$rf)
dc <- dca(y ~ log_full + lasso + xgb + rf, data = dca_df, thresholds = seq(0.05, 0.5, by=0.01))
p7 <- plot_dca(dc, colors=c("#2C7FB8","#41AB5D","#CB181D","#8073AC"),
               smooth=FALSE) +
  labs(title="Decision curve analysis (external test set)")
ggsave("output/figures/fig7_dca.png", p7, width=8, height=5.5, dpi=300)

## ---- Nomogram: parsimonious model eGDR + age + 25(OH)D + eGFR ----
d <- readRDS("output/analytic.rds")
dd <- datadist(d); options(datadist="dd")
d$w <- d$wt4yr / mean(d$wt4yr, na.rm=TRUE)
f <- lrm(pth_high65 ~ egdr + age + vitd + egfr, data=d, weights=w, x=TRUE, y=TRUE)
print(f)
nom <- nomogram(f, fun=plogis, funlabel="Risk of elevated PTH", fun.at=seq(0.05,0.5,0.05),
                lp=FALSE, bestmods=FALSE)
png("output/figures/fig8_nomogram.png", width=2400, height=1500, res=300)
plot(nom, lmgp=0.3, cex.var=0.9)
dev.off()
cat("DONE\n")
