# eGDR x PTH: mediation analysis (25(OH)D pathway)
suppressMessages({library(dplyr); library(mediation)})
d <- readRDS("output/analytic_mort.rds")
d$egdr_z <- as.numeric(scale(d$egdr))
d$logpth <- log(d$pth)
d$w <- d$wt4yr / mean(d$wt4yr, na.rm=TRUE)
cc <- d %>% filter(complete.cases(egdr_z, logpth, vitd, age, sex, race, educ, smoke, alcohol, pa,
                                  cvd, cancer, egfr, ca_corr, LBXSPH, w))
cat("complete-case n:", nrow(cc), "\n")

covs <- "age + sex + race + educ + smoke + alcohol + pa + cvd + cancer + egfr + ca_corr + LBXSPH"
med.m <- lm(as.formula(paste("vitd ~ egdr_z +", covs)), data=cc, weights=w)
out.m <- lm(as.formula(paste("logpth ~ egdr_z + vitd +", covs)), data=cc, weights=w)
cat("a path (eGDR->25OHD): beta=", round(coef(med.m)["egdr_z"],3),
    " p=", format.pval(summary(med.m)$coefficients["egdr_z",4]), "\n")
cat("b path (25OHD->logPTH | eGDR): beta=", round(coef(out.m)["vitd"],5),
    " p=", format.pval(summary(out.m)$coefficients["vitd",4]), "\n")
cat("c' path (eGDR->logPTH | 25OHD): beta=", round(coef(out.m)["egdr_z"],4),
    " p=", format.pval(summary(out.m)$coefficients["egdr_z",4]), "\n")

set.seed(2026)
mm <- mediate(med.m, out.m, treat="egdr_z", mediator="vitd", boot=TRUE, sims=2000)
s <- summary(mm)
cat("\n== Mediation: eGDR -> 25(OH)D -> log(PTH) ==\n")
cat(sprintf("ACME (indirect): %.5f (%.5f-%.5f) p=%.4g\n", s$d.avg, s$d.avg.ci[1], s$d.avg.ci[2], s$d.avg.p))
cat(sprintf("ADE  (direct):   %.5f (%.5f-%.5f) p=%.4g\n", s$z.avg, s$z.avg.ci[1], s$z.avg.ci[2], s$z.avg.p))
cat(sprintf("Total effect:    %.5f (%.5f-%.5f) p=%.4g\n", s$tau.coef, s$tau.ci[1], s$tau.ci[2], s$tau.p))
cat(sprintf("Proportion mediated: %.1f%% (%.1f-%.1f) p=%.4g\n",
            100*s$n.avg, 100*s$n.avg.ci[1], 100*s$n.avg.ci[2], s$n.avg.p))

# eGDR -> PTH -> mortality, marginal (b path weak); report product anyway for transparency
cc2 <- cc %>% filter(!is.na(time_yr), !is.na(death))
suppressMessages(library(survival))
med.m2 <- lm(as.formula(paste("logpth ~ egdr_z +", covs)), data=cc2, weights=w)
out.m2 <- coxph(as.formula(paste("Surv(time_yr, death) ~ egdr_z + logpth +", covs)), data=cc2, weights=w)
set.seed(2026)
mm2 <- tryCatch(mediate(med.m2, out.m2, treat="egdr_z", mediator="logpth", boot=TRUE, sims=1000),
                error=function(e) e)
if (inherits(mm2, "error")) cat("mortality mediation failed:", mm2$message, "\n") else {
  s2 <- summary(mm2)
  cat("\n== Mediation: eGDR -> logPTH -> all-cause death (log-HR scale) ==\n")
  cat(sprintf("ACME: %.6f (%.6f-%.6f) p=%.4g\n", s2$d.avg, s2$d.avg.ci[1], s2$d.avg.ci[2], s2$d.avg.p))
  cat(sprintf("ADE:  %.6f (%.6f-%.6f) p=%.4g\n", s2$z.avg, s2$z.avg.ci[1], s2$z.avg.ci[2], s2$z.avg.p))
  cat(sprintf("Prop mediated: %.2f%% (p=%.4g)\n", 100*s2$n.avg, s2$n.avg.p))
}
cat("DONE\n")
