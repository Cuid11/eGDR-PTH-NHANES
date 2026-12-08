# s35: v5.8 figure consolidation (9 -> 5) for JCEM color-charge reduction.
# Output: fig2_assoc.png (A: RCS + B: forest, stacked; will be grayscaled)
#         fig4_prediction.png (A: ROC, B: calibration, C: DCA, D: SHAP; stays COLOR)
# Statistics identical to s22/s30/s34 -- presentation only.
suppressMessages({library(dplyr); library(survey); library(rms); library(ggplot2)
                  library(grid); library(pROC); library(dcurves)
                  library(SHAPforxgboost); library(patchwork)})
options(survey.lonely.psu = "adjust")
dir.create("output/figures_v4", recursive = TRUE, showWarnings = FALSE)

C_BLUE <- "#2C7FB8"; C_BLUE_D <- "#17609A"; C_GREY <- "grey45"
save_fig <- function(file, plot, width, height, dpi=300) {
  png(file, width=width*dpi, height=height*dpi, res=dpi, type="cairo")
  print(plot); dev.off()
}

d <- readRDS("output/analytic.rds")

## ================= Fig 2A: RCS (s30 code, NEW M3) =================
COVS <- "age + sex + race + educ + smoke + alcohol + pa + cvd + cancer + egfr + ca_corr + LBXSPH"
knots <- as.numeric(quantile(d$egdr, c(.05,.35,.65,.95), na.rm=TRUE))
sp <- Hmisc::rcspline.eval(d$egdr, knots=knots, inclx=FALSE)
d$egdr_s1 <- sp[,1]; d$egdr_s2 <- sp[,2]
des_s <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=d, nest=TRUE)
m_rcs <- svyglm(as.formula(paste("pth_high65 ~ egdr + egdr_s1 + egdr_s2 +", COVS)), design=des_s, family=quasibinomial())
ref <- median(d$egdr, na.rm=TRUE)
grid_x <- seq(quantile(d$egdr, .01, na.rm=TRUE), quantile(d$egdr, .99, na.rm=TRUE), length.out=100)
nd0 <- d[rep(1,100),]
nd0$age <- mean(d$age,na.rm=TRUE); nd0$sex <- factor("Female",levels=levels(d$sex))
nd0$race <- factor("NHWhite",levels=levels(d$race)); nd0$educ <- factor(">HS",levels=levels(d$educ))
nd0$smoke <- factor("Never",levels=levels(d$smoke)); nd0$alcohol <- 1; nd0$pa <- 1
nd0$cvd <- 0; nd0$cancer <- 0
nd0$egfr <- mean(d$egfr,na.rm=TRUE); nd0$ca_corr <- mean(d$ca_corr,na.rm=TRUE); nd0$LBXSPH <- mean(d$LBXSPH,na.rm=TRUE)
nd0$egdr <- grid_x
spn <- Hmisc::rcspline.eval(grid_x, knots=knots, inclx=FALSE)
nd0$egdr_s1 <- spn[,1]; nd0$egdr_s2 <- spn[,2]
ndr <- nd0[1,]; ndr$egdr <- ref
spr <- Hmisc::rcspline.eval(ref, knots=knots, inclx=FALSE)
ndr$egdr_s1 <- spr[,1]; ndr$egdr_s2 <- spr[,2]
pv <- predict(m_rcs, newdata=nd0, se.fit=TRUE)
lp0 <- as.numeric(predict(m_rcs, newdata=ndr))
se <- as.numeric(sqrt(attr(pv,"var")))
rcs_df <- data.frame(egdr=grid_x, OR=exp(as.numeric(pv)-lp0),
                     lo=exp(as.numeric(pv)-lp0-1.96*se), hi=exp(as.numeric(pv)-lp0+1.96*se))
thA <- theme_classic(base_size=13) +
  theme(plot.title=element_text(size=14,face="bold",hjust=0.5),
        axis.title=element_text(size=12.5), axis.text=element_text(size=11.5))
pA <- ggplot(rcs_df, aes(egdr, OR)) +
  geom_ribbon(aes(ymin=lo,ymax=hi), fill=C_BLUE, alpha=0.16) +
  geom_line(color=C_BLUE_D, linewidth=1.2) +
  geom_hline(yintercept=1, linetype="dashed", color=C_GREY) +
  annotate("text", x=max(grid_x)*0.99, y=1.06, label="OR = 1", hjust=1, size=3.8, color=C_GREY) +
  geom_vline(xintercept=ref, linetype="dotted", color="grey60") +
  geom_rug(data=d, aes(x=egdr), y=NULL, sides="b", alpha=0.02, inherit.aes=FALSE) +
  scale_y_log10(breaks=c(0.5,0.75,1,1.5,2), minor_breaks=c(0.6,0.7,0.8,0.9,1.25,1.75)) +
  labs(x="eGDR (mg/kg/min)", y="OR for elevated PTH (>65 pg/mL), log scale",
       title="Dose-response (restricted cubic spline)") +
  annotate("text", x=quantile(grid_x,.06), y=2.4, hjust=0,
           label="P for nonlinearity = 0.20", size=4.2) + thA

## ================= Fig 2B: forest (s30 values, s26) =================
sg <- data.frame(
  group=c("Overall","Female","Male","Age <60","Age >=60","Non-diabetic","Diabetic",
          "Non-CKD","CKD (eGFR<60)","25(OH)D <50","25(OH)D >=50"),
  n=c(7847,3807,4040,5064,2783,6747,1094,7064,756,3073,4771),
  OR=c(0.715,0.708,0.741,0.631,0.899,0.637,0.820,0.694,0.842,0.753,0.762),
  lo=c(0.647,0.613,0.634,0.546,0.748,0.568,0.615,0.621,0.648,0.645,0.627),
  hi=c(0.790,0.818,0.865,0.730,1.079,0.714,1.093,0.775,1.095,0.879,0.925),
  p_int=c(NA,0.145,0.145,0.096,0.096,0.212,0.212,0.458,0.458,0.982,0.982),
  stringsAsFactors=FALSE)
sg$label <- sprintf("%.3f (%.3f-%.3f)", sg$OR, sg$lo, sg$hi)
sg$ylab <- sprintf("%s  (n=%d)", sg$group, sg$n)
sg$ylab <- factor(sg$ylab, levels=rev(sg$ylab))
pB <- ggplot(sg, aes(OR, ylab)) +
  geom_vline(xintercept=1, linetype="dashed", color=C_GREY) +
  geom_errorbarh(aes(xmin=lo,xmax=hi), height=0.22, color=C_BLUE, linewidth=0.9) +
  geom_point(size=3, color=C_BLUE) +
  geom_text(aes(x=1.42, label=label), size=3.5, hjust=0) +
  geom_text(aes(x=2.62, label=ifelse(is.na(p_int),"",sprintf("P-int=%.3f",p_int))), size=3.1, hjust=0, color="grey30") +
  scale_x_continuous(trans="log10", limits=c(0.45,3.9), breaks=c(0.5,0.7,1,1.5,2)) +
  labs(x="OR per 1-SD higher eGDR (log scale)", y=NULL,
       title="Subgroup analyses") + thA

fig2 <- (pA / pB) + plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(size=15, face="bold"))
save_fig("output/figures_v4/fig2_assoc.png", fig2, 7.4, 9.4)

## ================= Fig 4 panels: data =================
M <- readRDS("output/ml_models.rds")
y <- M$y_te; P <- M$preds
m_egdr <- glm(pth_high65 ~ egdr, data=M$tr, family=binomial())
P$egdr_only <- as.numeric(predict(m_egdr, M$te, type="response"))
mods_roc <- c(base="Logistic base", full="Logistic + eGDR", egdr_only="eGDR alone",
              lasso="LASSO", xgb="XGBoost", rf="RandomForest")
aucs <- sapply(names(mods_roc), function(k) as.numeric(auc(roc(y,P[[k]],quiet=TRUE))))
colv <- c("Logistic base"="grey55","Logistic + eGDR"=C_BLUE,"eGDR alone"="#F16913",
          "LASSO"="#41AB5D","XGBoost"="#CB181D","RandomForest"="#8073AC")
thS <- theme_classic(base_size=9) +
  theme(plot.title=element_text(size=10.5,face="bold",hjust=0.5),
        axis.title=element_text(size=9), axis.text=element_text(size=8),
        legend.text=element_text(size=7), legend.title=element_blank(),
        legend.key.size=unit(0.32,"cm"), legend.background=element_blank())

## ---- Fig 4A: ROC ----
roc_list <- lapply(names(mods_roc), function(k) roc(y,P[[k]],quiet=TRUE))
names(roc_list) <- mods_roc[names(mods_roc)]
roc_df <- do.call(rbind, lapply(names(roc_list), function(nm){
  r <- roc_list[[nm]]; data.frame(model=nm, fpr=1-r$specificities, tpr=r$sensitivities)}))
roc_df$model <- factor(roc_df$model, levels=mods_roc)
lv_text <- paste0(mods_roc," (",sprintf("%.3f",aucs[names(mods_roc)]),")")
names(lv_text) <- mods_roc
p4A <- ggplot(roc_df, aes(fpr,tpr,color=model)) +
  geom_abline(slope=1,intercept=0,linetype="dashed",color="grey70") +
  geom_line(linewidth=0.7,alpha=0.92) + scale_color_manual(values=colv,labels=lv_text) +
  coord_equal() +
  annotate("text",x=0.97,y=0.40,label="DeLong: + eGDR vs base\nΔAUC = −0.0006, P = 0.55",size=2.6,color="grey35",hjust=1) +
  labs(x="1 - Specificity", y="Sensitivity", title="ROC") + thS +
  theme(legend.position=c(0.98,0.03), legend.justification=c(1,0))

## China external-validation overlay (dashed): locked logistic + eGDR, from s39
cp <- read.csv("output/china_preds.csv")
roc_cn <- roc(cp$y, cp$p_full, quiet=TRUE)
cn_df <- data.frame(fpr=1-roc_cn$specificities, tpr=roc_cn$sensitivities)
p4A <- p4A +
  geom_line(data=cn_df, aes(fpr,tpr), inherit.aes=FALSE,
            color=C_BLUE_D, linetype="dashed", linewidth=0.9) +
  annotate("text", x=0.97, y=0.53, hjust=1, size=2.6, color=C_BLUE_D,
           label=sprintf("China cohort (dashed):\nLogistic + eGDR, AUC %.3f", as.numeric(roc_cn$auc)))

## ---- Fig 4B: calibration ----
cal_one <- function(pr,nm){
  f <- glm(y ~ I(qlogis(pmin(pmax(pr,1e-6),1-1e-6))), family=binomial)
  slope <- coef(f)[2]; brier <- mean((y-pr)^2)
  dec <- cut(pr, breaks=quantile(pr,probs=seq(0,1,0.1),na.rm=TRUE), include.lowest=TRUE)
  data.frame(model=nm,pred=tapply(pr,dec,mean),obs=tapply(y,dec,mean),slope=slope,brier=brier)
}
mods <- c(base="Logistic base",full="Logistic + eGDR",lasso="LASSO",xgb="XGBoost",rf="RandomForest")
cal_df <- do.call(rbind, lapply(names(mods), function(k) cal_one(P[[k]],mods[k])))
slopes <- setNames(round(as.numeric(sapply(mods,function(m) unique(cal_df$slope[cal_df$model==m])[1])),2), names(mods))
briers <- setNames(round(as.numeric(sapply(mods,function(m) unique(cal_df$brier[cal_df$model==m])[1])),3), names(mods))
slope_lab <- setNames(sprintf("%s (%.2f, %.3f)",mods,slopes[names(mods)],briers[names(mods)]),mods)
cal_df$model <- factor(slope_lab[cal_df$model], levels=slope_lab[mods])
cols_cal <- colv[mods]; names(cols_cal) <- slope_lab[mods]
p4B <- ggplot(cal_df, aes(pred,obs,color=model)) +
  geom_abline(slope=1,intercept=0,linetype="dashed",color="grey60") +
  geom_line(linewidth=0.7) + geom_point(size=1.6) + scale_color_manual(values=cols_cal) +
  coord_cartesian(xlim=c(0,0.6),ylim=c(0,0.6)) +
  labs(x="Mean predicted risk", y="Observed event rate",
       title="Calibration (slope, Brier)") + thS +
  theme(legend.position=c(0.02,0.98), legend.justification=c(0,1))

## ---- Fig 4C: DCA ----
dca_df <- data.frame(y=y, log_base=P$base, log_full=P$full, lasso=P$lasso, xgb=P$xgb, rf=P$rf)
dc <- dca(y ~ log_base + log_full + lasso + xgb + rf, data=dca_df, thresholds=seq(0.05,0.5,by=0.01))
dd <- as.data.frame(dc$dca)
namemap <- c(log_base="Logistic base",log_full="Logistic + eGDR",lasso="LASSO",xgb="XGBoost",rf="RandomForest")
dd$model <- ifelse(dd$variable %in% names(namemap), namemap[dd$variable],
                   ifelse(dd$variable=="all","Treat all","Treat none"))
p4C <- ggplot(dd, aes(threshold,net_benefit,color=model)) +
  annotate("rect", xmin=0.05, xmax=0.20, ymin=-0.10, ymax=Inf, fill=C_BLUE, alpha=0.06) +
  geom_line(linewidth=0.7) +
  scale_color_manual(values=c("Logistic base"="grey55","Logistic + eGDR"=C_BLUE,"LASSO"="#41AB5D",
                              "XGBoost"="#CB181D","RandomForest"="#8073AC","Treat all"="grey75","Treat none"="grey30")) +
  annotate("text",x=0.125,y=0.112,label="clinically relevant\nthreshold range",size=2.6,color=C_BLUE_D,hjust=0.5) +
  coord_cartesian(ylim=c(-0.10,0.12)) +
  labs(x="Threshold probability", y="Net benefit", title="Decision curve analysis") + thS +
  guides(color=guide_legend(ncol=1)) +
  theme(legend.position=c(0.98,0.62), legend.justification=c(1,0.5))

## ---- Fig 4D: SHAP (s34 ordering fix) ----
set.seed(2026)
feats <- c("egdr","age","female","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH",
           "diabetes","htn","alcohol","pa","cvd","cancer")
Xte <- as.matrix(M$te[,feats])
shap <- SHAPforxgboost::shap.prep(M$xgb, X_train=Xte, top_n=15)
labmap <- c(egdr="eGDR",age="Age",female="Female",bmi="BMI",hba1c="HbA1c",egfr="eGFR",
            vitd="25(OH)D",ca_corr="Corr. calcium",LBXSPH="Phosphorus",diabetes="Diabetes",
            htn="Hypertension",alcohol="Alcohol",pa="Phys. activity",cvd="CVD",cancer="Cancer")
imp_ord <- shap[, .(m = mean(abs(value))), by = variable][order(m)]$variable
shap$variable <- factor(as.character(shap$variable), levels = imp_ord)
p4D <- SHAPforxgboost::shap.plot.summary(shap) +
  scale_x_discrete(limits = imp_ord, labels = labmap) +
  annotate("text", x=2.6, y=3.4, label="color: low (purple) -> high (yellow)\nfeature value",
           size=2.4, color="grey30") +
  labs(x="SHAP value (impact on model output)", y=NULL, title="SHAP importance") +
  theme_classic(base_size=9) +
  theme(plot.title=element_text(size=10.5,face="bold",hjust=0.5),
        axis.text.y=element_text(size=8.5,color="grey20"),
        axis.text.x=element_text(size=8), axis.title=element_text(size=9),
        legend.position="none")

fig4 <- ((p4A | p4B) / (p4C | p4D)) + plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(size=13, face="bold"))
save_fig("output/figures_v4/fig4_prediction.png", fig4, 8.0, 7.2)

cat("DONE composite figs\n")
