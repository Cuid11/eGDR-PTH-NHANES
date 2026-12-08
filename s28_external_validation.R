# s28: EXTERNAL VALIDATION — eGDR -> all-cause & CVD mortality, NHANES 1999-2018
# EXCLUDING the 2003-2006 discovery cycles (independent cohort, linked mortality through 2019)
suppressMessages({library(haven); library(dplyr); library(survey); library(survival)})
options(survey.lonely.psu = "adjust")
con <- file("output/s28_external_validation.txt", "wt"); sink(con)

EXT <- "data_ext"
cycles <- c("A","B","E","F","G","H","I","J")

pick <- function(cyc, stem, cols) {
  f <- file.path(EXT, paste0(stem, "_", cyc, ".xpt"))
  if (!file.exists(f)) { cat("MISS:", stem, cyc, "\n"); return(NULL) }
  x <- read_xpt(f)
  cols <- intersect(cols, names(x))
  x %>% select(SEQN, all_of(cols)) %>% mutate(across(everything(), as.numeric)) %>% mutate(cycle = cyc)
}

demo <- bind_rows(lapply(cycles, pick, "DEMO",
  c("RIDAGEYR","RIAGENDR","RIDRETH1","DMDEDUC2","RIDEXPRG","WTMEC2YR","SDMVPSU","SDMVSTRA","SDDSRVYR")))
bmx  <- bind_rows(lapply(cycles, pick, "BMX", c("BMXWAIST","BMXBMI")))
bpx  <- bind_rows(lapply(cycles, pick, "BPX", c("BPXSY1","BPXSY2","BPXSY3","BPXSY4",
                                                "BPXDI1","BPXDI2","BPXDI3","BPXDI4")))
bpq  <- bind_rows(lapply(cycles, pick, "BPQ", c("BPQ040A")))
diq  <- bind_rows(lapply(cycles, pick, "DIQ", c("DIQ010")))
smq  <- bind_rows(lapply(cycles, pick, "SMQ", c("SMQ020","SMQ040")))
mcq  <- bind_rows(lapply(cycles, pick, "MCQ", c("MCQ160B","MCQ160C","MCQ160D","MCQ160E","MCQ160F","MCQ220")))
# HbA1c: GHB for E-J; LAB10 (A) / L10_B (B) carry LBXGH
ghb_new <- bind_rows(lapply(c("E","F","G","H","I","J"), pick, "GHB", c("LBXGH")))
ghb_a <- pick("A", "LAB10", c("LBXGH")); ghb_b <- pick("B", "L10", c("LBXGH"))
ghb <- bind_rows(ghb_new, ghb_a, ghb_b)
# creatinine: BIOPRO for E-J; LAB18 (A) / L40_B (B) carry LBXSCR
bio_new <- bind_rows(lapply(c("E","F","G","H","I","J"), pick, "BIOPRO", c("LBXSCR")))
bio_a <- pick("A", "LAB18", c("LBXSCR")); bio_b <- pick("B", "L40", c("LBXSCR"))
bio <- bind_rows(bio_new, bio_a, bio_b)
# alcohol: ALQ101 (2003+), ALQ100 (1999-2000), ALD100 (2001-2002), ALQ130 drinks/day, ALQ121 (2017-2018)
alq <- bind_rows(lapply(cycles, pick, "ALQ", c("ALQ101","ALQ100","ALD100","ALQ130","ALQ121")))

d <- demo %>%
  left_join(bmx, by = c("SEQN","cycle")) %>% left_join(bpx, by = c("SEQN","cycle")) %>%
  left_join(bpq, by = c("SEQN","cycle")) %>% left_join(diq, by = c("SEQN","cycle")) %>%
  left_join(smq, by = c("SEQN","cycle")) %>% left_join(mcq, by = c("SEQN","cycle")) %>%
  left_join(ghb, by = c("SEQN","cycle")) %>% left_join(bio, by = c("SEQN","cycle")) %>%
  left_join(alq, by = c("SEQN","cycle"))
cat("merged rows:", nrow(d), "\n")

na_if9 <- function(x) ifelse(x %in% c(7,9,77,99,777,999,7777,9999), NA, x)
d <- d %>% mutate(across(c(DIQ010,BPQ040A,SMQ020,SMQ040,ALQ101,ALQ100,ALD100,
                           MCQ160B,MCQ160C,MCQ160D,MCQ160E,MCQ160F,MCQ220,DMDEDUC2), na_if9))

sbp_m <- rowMeans(d[, intersect(paste0("BPXSY",1:4), names(d))], na.rm = TRUE); sbp_m[is.nan(sbp_m)] <- NA
dbp_m <- rowMeans(d[, intersect(paste0("BPXDI",1:4), names(d))], na.rm = TRUE); dbp_m[is.nan(dbp_m)] <- NA
d$sbp <- sbp_m; d$dbp <- dbp_m

d <- d %>% mutate(
  htn = as.integer((!is.na(sbp) & sbp >= 140) | (!is.na(dbp) & dbp >= 90) | (!is.na(BPQ040A) & BPQ040A == 1)),
  htn = ifelse(is.na(sbp) & is.na(dbp) & is.na(BPQ040A), NA, htn),
  hba1c = LBXGH,
  egdr = 21.158 - 0.09 * BMXWAIST - 3.407 * htn - 0.551 * hba1c,
  female = as.integer(RIAGENDR == 2),
  egfr = 142 * pmin(LBXSCR / ifelse(female == 1, 0.7, 0.9), 1)^ifelse(female == 1, -0.241, -0.302) *
         pmax(LBXSCR / ifelse(female == 1, 0.7, 0.9), 1)^(-1.200) * 0.9938^RIDAGEYR * ifelse(female == 1, 1.012, 1),
  age = RIDAGEYR,
  sex = factor(female, 0:1, c("Male","Female")),
  race = factor(RIDRETH1, 1:5, c("MexAm","OtherHisp","NHWhite","NHBlack","Other")),
  educ = factor(ifelse(DMDEDUC2 <= 2, "<HS", ifelse(DMDEDUC2 == 3, "HS", ifelse(DMDEDUC2 >= 4, ">HS", NA)))),
  smoke = factor(ifelse(SMQ040 %in% c(1,2), "Current", ifelse(SMQ020 == 1, "Former", "Never"))),
  alcohol = as.integer((!is.na(ALQ130) & ALQ130 > 0) | (!is.na(ALQ101) & ALQ101 == 1) |
                       (!is.na(ALQ100) & ALQ100 == 1) | (!is.na(ALD100) & ALD100 == 1) |
                       (!is.na(ALQ121) & ALQ121 > 0)),
  diabetes = as.integer(DIQ010 == 1 | hba1c >= 6.5),
  cvd = as.integer(MCQ160B == 1 | MCQ160C == 1 | MCQ160D == 1 | MCQ160E == 1 | MCQ160F == 1),
  cancer = as.integer(MCQ220 == 1),
  wt = WTMEC2YR / 8
)

# mortality linkage (same fixed-width layout as discovery cycles)
read_mort <- function(f) {
  m <- read.fwf(f, widths = c(6,8,1,1,3,1,1,21,3,3),
                col.names = c("SEQN","skip1","eligstat","mortstat","ucod_leading",
                              "diab_flag","hyper_flag","skip2","permth_int","permth_exm"),
                colClasses = "character")
  m %>% transmute(SEQN = as.numeric(SEQN),
                  eligstat = as.numeric(na_if(eligstat, ".")),
                  mortstat = as.numeric(na_if(mortstat, ".")),
                  ucod_leading = as.numeric(na_if(ucod_leading, ".")),
                  permth_exm = as.numeric(na_if(permth_exm, ".")))
}
mort <- bind_rows(lapply(cycles, function(cy) read_mort(file.path(EXT, paste0("MORT_", cy, ".dat")))))
d <- d %>% left_join(mort, by = "SEQN")

d1 <- d %>% filter(age >= 20) %>% filter(is.na(RIDEXPRG) | RIDEXPRG != 1) %>%
  filter(!is.na(egdr)) %>% filter(!is.na(wt), !is.na(SDMVPSU), !is.na(SDMVSTRA)) %>%
  filter(eligstat == 1) %>%
  mutate(time_yr = permth_exm / 12,
         death = mortstat,
         cvd_death = as.integer(mortstat == 1 & ucod_leading %in% c(1,5)),
         egdr_z = as.numeric(scale(egdr)))
cat("external cohort: n =", nrow(d1), " deaths =", sum(d1$death == 1, na.rm = TRUE),
    " cvd deaths =", sum(d1$cvd_death == 1, na.rm = TRUE),
    " median FU =", round(median(d1$time_yr, na.rm = TRUE), 1), "yr\n")
cat("per-cycle n:\n"); print(table(d1$cycle))
saveRDS(d1, "output/external_cohort.rds")

M1 <- "age + sex + race"
M2 <- paste(M1, "+ educ + smoke + alcohol")
M3E <- paste(M2, "+ cvd + cancer + egfr + diabetes")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, data = d1, nest = TRUE)
coxrow <- function(outcome, covs, label) {
  m <- svycoxph(as.formula(paste("Surv(time_yr,", outcome, ") ~ egdr_z +", covs)), design = des)
  co <- summary(m)$coefficients
  cat(sprintf("%-44s HR=%.3f (%.3f-%.3f) p=%.4g\n", label,
              exp(co["egdr_z",1]), exp(co["egdr_z",1] - 1.96 * co["egdr_z",3]),
              exp(co["egdr_z",1] + 1.96 * co["egdr_z",3]), co["egdr_z",6]))
}
cat("\n== eGDR per SD -> all-cause mortality (external, 1999-2018 excl. 2003-2006) ==\n")
coxrow("death", M1, "M1 demographic")
coxrow("death", M2, "M2 +SES/lifestyle")
coxrow("death", M3E, "M3 +clinical (external set)")
cat("== eGDR per SD -> CVD mortality ==\n")
coxrow("cvd_death", M1, "M1 demographic")
coxrow("cvd_death", M2, "M2 +SES/lifestyle")
coxrow("cvd_death", M3E, "M3 +clinical (external set)")

cat("\n== per-cycle HR (M3 external set) ==\n")
for (cy in cycles) {
  sub <- subset(des, cycle == cy)
  m <- tryCatch(svycoxph(as.formula(paste("Surv(time_yr, death) ~ egdr_z +", M3E)), design = sub),
                error = function(e) NULL)
  if (is.null(m)) { cat(cy, "failed\n"); next }
  co <- summary(m)$coefficients
  cat(sprintf("cycle %s: n=%d deaths=%d  HR=%.3f (%.3f-%.3f) p=%.4g\n", cy,
              nrow(sub$variables), sum(sub$variables$death == 1, na.rm = TRUE),
              exp(co["egdr_z",1]), exp(co["egdr_z",1] - 1.96 * co["egdr_z",3]),
              exp(co["egdr_z",1] + 1.96 * co["egdr_z",3]), co["egdr_z",6]))
}
cat("DONE\n")
sink(); close(con)
cat("s28 done\n")
