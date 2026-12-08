# eGDR x elevated PTH: main association analysis
suppressMessages({library(dplyr); library(survey); library(rms)})
options(survey.lonely.psu = "adjust")
d <- readRDS("output/analytic.rds")
d$egdr_z <- as.numeric(scale(d$egdr))
q <- quantile(d$egdr, c(0, 1/3, 2/3, 1), na.rm = TRUE)
d$egdr_t <- cut(d$egdr, q, include.lowest = TRUE, labels = c("T1","T2","T3"))
cat("n:", nrow(d), " PTH>65:", sum(d$pth_high65==1), "\n")

des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=d, nest=TRUE)

fitrow <- function(fml, design, term="egdr_z") {
  m <- svyglm(fml, design=design, family=quasibinomial())
  co <- summary(m)$coefficients; ci <- confint(m)
  c(OR=exp(co[term,1]), lo=exp(ci[term,1]), hi=exp(ci[term,2]), p=co[term,4])
}
pr <- function(lab, r) cat(sprintf("%-26s OR=%.3f (%.3f-%.3f) p=%.4g\n", lab, r[1], r[2], r[3], r[4]))

cat("\n== PTH>65 vs <=65, OR per 1-SD higher eGDR ==\n")
pr("M1 age+sex+race", fitrow(pth_high65 ~ egdr_z + age + sex + race, des))
pr("M2 +SES/lifestyle", fitrow(pth_high65 ~ egdr_z + age + sex + race + educ + smoke + alcohol + pa, des))
pr("M3 +clinical", fitrow(pth_high65 ~ egdr_z + age + sex + race + educ + smoke + alcohol + pa +
                            cvd + cancer + egfr + vitd + ca_corr + LBXSPH, des))
pr("M3b +diabetes+bmi", fitrow(pth_high65 ~ egdr_z + age + sex + race + educ + smoke + alcohol + pa +
                                 cvd + cancer + egfr + vitd + ca_corr + LBXSPH + diabetes + bmi, des))

cat("\n== PTH>74 (sensitivity cut-off), M3 ==\n")
pr("M3", fitrow(pth_high74 ~ egdr_z + age + sex + race + educ + smoke + alcohol + pa +
                 cvd + cancer + egfr + vitd + ca_corr + LBXSPH, des))

cat("\n== eGDR tertiles (ref T1), PTH>65, M3 ==\n")
mt <- svyglm(pth_high65 ~ egdr_t + age + sex + race + educ + smoke + alcohol + pa +
               cvd + cancer + egfr + vitd + ca_corr + LBXSPH, design=des, family=quasibinomial())
co <- summary(mt)$coefficients; ci <- confint(mt)
for (tm in c("egdr_tT2","egdr_tT3"))
  cat(sprintf("%s OR=%.3f (%.3f-%.3f) p=%.4g\n", tm, exp(co[tm,1]), exp(ci[tm,1]), exp(ci[tm,2]), co[tm,4]))
# trend
d$egdr_tn <- as.numeric(d$egdr_t)
des_t <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=d, nest=TRUE)
r <- fitrow(pth_high65 ~ egdr_tn + age + sex + race + educ + smoke + alcohol + pa +
              cvd + cancer + egfr + vitd + ca_corr + LBXSPH, des_t, "egdr_tn")
pr("P-trend", r)

cat("\n== continuous log(PTH), M3 ==\n")
d$logpth <- log(d$pth)
des2 <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=d, nest=TRUE)
ml <- svyglm(logpth ~ egdr_z + age + sex + race + educ + smoke + alcohol + pa +
               cvd + cancer + egfr + vitd + ca_corr + LBXSPH, design=des2)
co <- summary(ml)$coefficients; ci <- confint(ml)
cat(sprintf("beta=%.4f (%.4f-%.4f) p=%.4g\n", co["egdr_z",1], ci["egdr_z",1], ci["egdr_z",2], co["egdr_z",4]))

cat("\n== RCS (egdr, 4 knots), M3 covariates ==\n")
dd <- datadist(d); options(datadist="dd")
d$w <- d$wt4yr / mean(d$wt4yr)
f <- Glm(pth_high65 ~ rcs(egdr,4) + age + sex + race + educ + smoke + alcohol + pa +
           cvd + cancer + egfr + vitd + ca_corr + LBXSPH, data=d, weights=w, family=binomial())
print(anova(f)[c("egdr"," Nonlinear"), c("d.f.","P")])

cat("\n== subgroups (M3, OR per 1-SD eGDR) ==\n")
subs <- list(female=quote(sex=="Female"), male=quote(sex=="Male"),
             age60m=quote(age<60), age60p=quote(age>=60),
             dm=quote(diabetes==1), nodm=quote(diabetes==0),
             ckd=quote(egfr<60), nockd=quote(egfr>=60),
             vitdlow=quote(vitd<50), vitdok=quote(vitd>=50))
for (nm in names(subs)) {
  sub <- d %>% filter(eval(subs[[nm]]))
  sdes <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=sub, nest=TRUE)
  r <- tryCatch(fitrow(pth_high65 ~ egdr_z + age + sex + race + educ + smoke + alcohol + pa +
                         cvd + cancer + egfr + vitd + ca_corr + LBXSPH, sdes),
                error=function(e) NULL)
  if (is.null(r)) cat(nm, ": model failed\n") else
    cat(sprintf("%-8s n=%4d ev=%4d OR=%.3f (%.3f-%.3f) p=%.4g\n",
                nm, nrow(sub), sum(sub$pth_high65==1), r[1], r[2], r[3], r[4]))
}
cat("DONE\n")
