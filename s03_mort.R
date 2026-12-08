# eGDR x PTH: mortality module (NDI linked, through 2019)
suppressMessages({library(dplyr); library(survey); library(survival)})
options(survey.lonely.psu = "adjust")

# ---- parse NDI public mortality files (fixed-width) ----
read_mort <- function(f) {
  m <- read.fwf(f, widths = c(6,8,1,1,3,1,1,21,3,3),
                col.names = c("SEQN","skip1","eligstat","mortstat","ucod_leading",
                              "diab_flag","hyper_flag","skip2","permth_int","permth_exm"),
                colClasses = "character")
  m %>% transmute(SEQN = as.numeric(SEQN),
                  eligstat = as.numeric(na_if(eligstat, ".")),
                  mortstat = as.numeric(na_if(mortstat, ".")),
                  ucod_leading = as.numeric(na_if(ucod_leading, ".")),
                  permth_int = as.numeric(na_if(permth_int, ".")),
                  permth_exm = as.numeric(na_if(permth_exm, ".")))
}
mort <- bind_rows(read_mort("data_raw/MORT_C.dat"), read_mort("data_raw/MORT_D.dat"))
cat("mort rows:", nrow(mort), " deaths:", sum(mort$mortstat==1, na.rm=TRUE), "\n")

d <- readRDS("output/analytic.rds") %>% left_join(mort, by = "SEQN")
d <- d %>% filter(eligstat == 1) %>%
  mutate(time_yr = permth_exm / 12,
         death = mortstat,
         cvd_death = as.integer(mortstat==1 & ucod_leading %in% c(1,5)),
         egdr_z = as.numeric(scale(egdr)))
q <- quantile(d$egdr, c(0,1/3,2/3,1), na.rm=TRUE)
d$egdr_t <- cut(d$egdr, q, include.lowest=TRUE, labels=c("T1","T2","T3"))
saveRDS(d, "output/analytic_mort.rds")
cat("linked n:", nrow(d), " deaths:", sum(d$death==1, na.rm=TRUE),
    " median FU:", round(median(d$time_yr, na.rm=TRUE),1), "yr\n")
cat("PTH>65 subgroup: n=", sum(d$pth_high65==1), " deaths=", sum(d$death==1 & d$pth_high65==1, na.rm=TRUE), "\n")

fitcox <- function(data, label) {
  des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=data, nest=TRUE)
  covs <- c("M1" = "age + sex + race",
            "M2" = "age + sex + race + educ + smoke + alcohol + pa",
            "M3" = "age + sex + race + educ + smoke + alcohol + pa + cvd + cancer + egfr + vitd + ca_corr + LBXSPH")
  for (nm in names(covs)) {
    fml <- as.formula(paste("Surv(time_yr, death) ~ egdr_z +", covs[nm]))
    m <- tryCatch(svycoxph(fml, design=des), error=function(e) NULL)
    if (is.null(m)) { cat(label, nm, "failed\n"); next }
    co <- summary(m)$coefficients
    cat(sprintf("%-18s %s  HR=%.3f (%.3f-%.3f) p=%.4g\n", label, nm,
                exp(co["egdr_z",1]), exp(co["egdr_z",1]-1.96*co["egdr_z",3]),
                exp(co["egdr_z",1]+1.96*co["egdr_z",3]), co["egdr_z",6]))
  }
}

cat("\n== eGDR -> all-cause mortality ==\n")
fitcox(d, "full cohort")
fitcox(d %>% filter(pth_high65==1), "PTH>65 subgrp")
fitcox(d %>% filter(pth_high65==0), "PTH normal")

# PTH -> mortality (for mediation path b and context)
cat("\n== PTH -> all-cause mortality (context for mediation) ==\n")
d$pth_high <- d$pth_high65
des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~wt4yr, data=d, nest=TRUE)
m <- svycoxph(Surv(time_yr, death) ~ pth_high + age + sex + race + educ + smoke + alcohol + pa +
                cvd + cancer + egfr + vitd + ca_corr + LBXSPH, design=des)
co <- summary(m)$coefficients
cat(sprintf("PTH>65: HR=%.3f (%.3f-%.3f) p=%.4g\n", exp(co["pth_high",1]),
            exp(co["pth_high",1]-1.96*co["pth_high",3]), exp(co["pth_high",1]+1.96*co["pth_high",3]), co["pth_high",6]))
# continuous log PTH
m <- svycoxph(Surv(time_yr, death) ~ log(pth) + age + sex + race + educ + smoke + alcohol + pa +
                cvd + cancer + egfr + vitd + ca_corr + LBXSPH, design=des)
co <- summary(m)$coefficients
cat(sprintf("log(PTH): HR=%.3f (%.3f-%.3f) p=%.4g\n", exp(co[1,1]),
            exp(co[1,1]-1.96*co[1,3]), exp(co[1,1]+1.96*co[1,3]), co[1,6]))

# tertiles in full cohort, M3
m <- svycoxph(Surv(time_yr, death) ~ egdr_t + age + sex + race + educ + smoke + alcohol + pa +
                cvd + cancer + egfr + vitd + ca_corr + LBXSPH, design=des)
co <- summary(m)$coefficients
cat("\n== eGDR tertiles -> mortality, M3 ==\n")
for (tm in c("egdr_tT2","egdr_tT3"))
  cat(sprintf("%s HR=%.3f (%.3f-%.3f) p=%.4g\n", tm, exp(co[tm,1]),
              exp(co[tm,1]-1.96*co[tm,3]), exp(co[tm,1]+1.96*co[tm,3]), co[tm,6]))
cat("DONE\n")
