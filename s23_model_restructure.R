# s23: model restructure per review — M3 WITHOUT 25(OH)D as main model (total effect),
# M3+25(OH)D as direct-effect estimate, E-value for new main OR.
# Covers PTH outcome suite + mortality suite under both adjustment sets.
suppressMessages({library(dplyr); library(survey); library(survival); library(rms)})
options(survey.lonely.psu = "adjust")
con <- file("output/s23_restructure.txt", "wt"); sink(con)

M2C <- "age + sex + race + educ + smoke + alcohol + pa"
M3N <- paste(M2C, "+ cvd + cancer + egfr + ca_corr + LBXSPH")          # NEW main (no vitD)
M3D <- paste(M3N, "+ vitd")                                            # direct effect (old M3)
M3B <- paste(M3D, "+ diabetes + bmi")                                  # further adiposity/glycemia

eval <- function(rr) ifelse(rr > 1, rr + sqrt(rr * (rr - 1)), NA)

d <- readRDS("output/analytic.rds")
d$egdr_z <- as.numeric(scale(d$egdr))
q <- quantile(d$egdr, c(0, 1/3, 2/3, 1), na.rm = TRUE)
d$egdr_t <- cut(d$egdr, q, include.lowest = TRUE, labels = c("T1","T2","T3"))
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt4yr, data = d, nest = TRUE)

fitrow <- function(outcome, term, covs, fam = quasibinomial()) {
  m <- svyglm(as.formula(paste(outcome, "~", term, "+", covs)), design = des, family = fam)
  co <- summary(m)$coefficients; b <- co[term, 1]; se <- co[term, 2]
  c(est = b, lo = b - 1.96 * se, hi = b + 1.96 * se, p = co[term, 4])
}
pr_or <- function(lab, r) cat(sprintf("%-42s OR=%.3f (%.3f-%.3f) p=%.4g\n", lab, exp(r[1]), exp(r[2]), exp(r[3]), r[4]))
pr_b  <- function(lab, r) cat(sprintf("%-42s beta=%.4f (%.4f-%.4f) p=%.4g\n", lab, r[1], r[2], r[3], r[4]))

cat("== RESTRUCTURED MODEL SEQUENCE: PTH>65, OR per 1-SD eGDR ==\n")
cat("n:", nrow(d), " events:", sum(d$pth_high65 == 1, na.rm = TRUE), "\n")
r1 <- fitrow("pth_high65", "egdr_z", "age + sex + race"); pr_or("M1 demographic", r1)
r2 <- fitrow("pth_high65", "egdr_z", M2C); pr_or("M2 +SES/lifestyle", r2)
r3 <- fitrow("pth_high65", "egdr_z", M3N); pr_or("M3 clinical (NO vitD) [MAIN/total]", r3)
r4 <- fitrow("pth_high65", "egdr_z", M3D); pr_or("M3+25(OH)D [direct effect]", r4)
r5 <- fitrow("pth_high65", "egdr_z", M3B); pr_or("M3+25(OH)D+diabetes+BMI", r5)

cat("\n== E-value for NEW main model (M3 no vitD) ==\n")
or_main <- exp(r3[1]); rr_main <- 1 / or_main  # protective -> reciprocal
lo_main <- exp(r3[3])  # CI bound closest to null (upper bound for protective OR)
rr_lo <- 1 / lo_main
cat(sprintf("OR=%.3f -> RR=%.3f, E-value=%.2f; CI nearest null %.3f -> RR %.3f, E-value=%.2f\n",
            or_main, rr_main, eval(rr_main), lo_main, rr_lo, eval(rr_lo)))

cat("\n== PTH>74 (assay upper reference limit), NEW M3 ==\n")
pr_or("eGDR per SD -> PTH>74", fitrow("pth_high74", "egdr_z", M3N))
pr_or("eGDR per SD -> PTH>74 (+vitD)", fitrow("pth_high74", "egdr_z", M3D))

cat("\n== eGDR tertiles (ref T1), PTH>65, NEW M3 ==\n")
m <- svyglm(as.formula(paste("pth_high65 ~ egdr_t +", M3N)), design = des, family = quasibinomial())
co <- summary(m)$coefficients
for (tm in c("egdr_tT2", "egdr_tT3"))
  cat(sprintf("%-42s OR=%.3f (%.3f-%.3f) p=%.4g\n", tm, exp(co[tm,1]),
              exp(co[tm,1]-1.96*co[tm,2]), exp(co[tm,1]+1.96*co[tm,2]), co[tm,4]))
m2 <- svyglm(as.formula(paste("pth_high65 ~ as.numeric(egdr_t) +", M3N)), design = des, family = quasibinomial())
co2 <- summary(m2)$coefficients
cat(sprintf("%-42s OR=%.3f (%.3f-%.3f) p=%.4g\n", "P-trend", exp(co2[2,1]),
            exp(co2[2,1]-1.96*co2[2,2]), exp(co2[2,1]+1.96*co2[2,2]), co2[2,4]))
# tertiles + vitD (direct)
m <- svyglm(as.formula(paste("pth_high65 ~ egdr_t +", M3D)), design = des, family = quasibinomial())
co <- summary(m)$coefficients
for (tm in c("egdr_tT2", "egdr_tT3"))
  cat(sprintf("%-42s OR=%.3f (%.3f-%.3f) p=%.4g\n", paste(tm, "(+vitD)"), exp(co[tm,1]),
              exp(co[tm,1]-1.96*co[tm,2]), exp(co[tm,1]+1.96*co[tm,2]), co[tm,4]))

cat("\n== continuous log(PTH), NEW M3 ==\n")
pr_b("log(PTH) per SD eGDR", fitrow("log(pth)", "egdr_z", M3N, gaussian()))
pr_b("log(PTH) per SD eGDR (+vitD)", fitrow("log(pth)", "egdr_z", M3D, gaussian()))

cat("\n== RCS nonlinearity (4 knots), NEW M3 ==\n")
dd <- datadist(d); options(datadist = "dd")
m <- Glm(as.formula(paste("pth_high65 ~ rcs(egdr, 4) +", M3N)), data = d,
         weights = d$wt4yr, family = binomial())
print(anova(m)[, c("d.f.", "P")])

# ---------------- mortality suite ----------------
cat("\n== MORTALITY SUITE (analytic_mort.rds), NEW M3 vs +vitD ==\n")
dm <- readRDS("output/analytic_mort.rds")
desm <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt4yr, data = dm, nest = TRUE)
coxrow <- function(outcome, term, covs, data_des = desm) {
  m <- svycoxph(as.formula(paste("Surv(time_yr,", outcome, ") ~", term, "+", covs)), design = data_des)
  co <- summary(m)$coefficients
  c(HR = exp(co[term, 1]), lo = exp(co[term, 1] - 1.96 * co[term, 3]),
    hi = exp(co[term, 1] + 1.96 * co[term, 3]), p = co[term, 6])
}
pr_hr <- function(lab, r) cat(sprintf("%-46s HR=%.3f (%.3f-%.3f) p=%.4g\n", lab, r[1], r[2], r[3], r[4]))

cat("-- eGDR per SD -> all-cause mortality --\n")
pr_hr("NEW M3 (no vitD)", coxrow("death", "egdr_z", M3N))
pr_hr("M3 + vitD (old)", coxrow("death", "egdr_z", M3D))
cat("-- eGDR per SD -> CVD mortality --\n")
pr_hr("NEW M3 (no vitD)", coxrow("cvd_death", "egdr_z", M3N))
pr_hr("M3 + vitD (old)", coxrow("cvd_death", "egdr_z", M3D))
cat("-- PTH>65 -> all-cause / CVD mortality --\n")
dm$pth_high <- dm$pth_high65
desm <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt4yr, data = dm, nest = TRUE)
pr_hr("PTH>65 all-cause, NEW M3", coxrow("death", "pth_high", M3N))
pr_hr("PTH>65 all-cause, +vitD", coxrow("death", "pth_high", M3D))
pr_hr("PTH>65 CVD, NEW M3", coxrow("cvd_death", "pth_high", M3N))
pr_hr("PTH>65 CVD, +vitD", coxrow("cvd_death", "pth_high", M3D))
cat("-- log(PTH) -> all-cause mortality --\n")
pr_hr("log(PTH) all-cause, NEW M3", coxrow("death", "log(pth)", M3N))
pr_hr("log(PTH) all-cause, +vitD", coxrow("death", "log(pth)", M3D))
cat("-- eGDR tertiles -> all-cause mortality --\n")
m <- svycoxph(as.formula(paste("Surv(time_yr, death) ~ egdr_t +", M3N)), design = desm)
co <- summary(m)$coefficients
for (tm in c("egdr_tT2", "egdr_tT3"))
  cat(sprintf("%-46s HR=%.3f (%.3f-%.3f) p=%.4g\n", paste(tm, "NEW M3"), exp(co[tm,1]),
              exp(co[tm,1]-1.96*co[tm,3]), exp(co[tm,1]+1.96*co[tm,3]), co[tm,6]))
m <- svycoxph(as.formula(paste("Surv(time_yr, death) ~ egdr_t +", M3D)), design = desm)
co <- summary(m)$coefficients
for (tm in c("egdr_tT2", "egdr_tT3"))
  cat(sprintf("%-46s HR=%.3f (%.3f-%.3f) p=%.4g\n", paste(tm, "+vitD"), exp(co[tm,1]),
              exp(co[tm,1]-1.96*co[tm,3]), exp(co[tm,1]+1.96*co[tm,3]), co[tm,6]))
cat("DONE\n")
sink(); close(con)
cat("s23 done\n")
