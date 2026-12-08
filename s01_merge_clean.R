# eGDR x PTH: merge & clean (NHANES 2003-2006, cycles C + D)
suppressMessages({library(haven); library(dplyr)})
RAW <- "data_raw"
cyc <- c("C","D")

pick <- function(suf, stem, cols) {
  f <- file.path(RAW, paste0(stem, "_", suf, ".xpt"))
  if (!file.exists(f)) { cat("MISS:", stem, suf, "\n"); return(NULL) }
  x <- read_xpt(f)
  cols <- intersect(cols, names(x))
  x %>% select(SEQN, all_of(cols)) %>% mutate(across(everything(), as.numeric))
}

demo <- bind_rows(lapply(cyc, pick, "DEMO",
  c("RIDAGEYR","RIAGENDR","RIDRETH1","DMDEDUC2","DMDMARTL","RIDEXPRG",
    "WTINT2YR","WTMEC2YR","SDMVPSU","SDMVSTRA","INDFMPIR","SDDSRVYR")))
bmx  <- bind_rows(lapply(cyc, pick, "BMX", c("BMXWAIST","BMXBMI")))
bpx  <- bind_rows(lapply(cyc, pick, "BPX", c("BPXSY1","BPXSY2","BPXSY3","BPXSY4",
                                             "BPXDI1","BPXDI2","BPXDI3","BPXDI4")))
bpq  <- bind_rows(lapply(cyc, pick, "BPQ", c("BPQ020","BPQ040A")))
diq  <- bind_rows(lapply(cyc, pick, "DIQ", c("DIQ010")))
ghb  <- bind_rows(lapply(cyc, pick, "GHB", c("LBXGH")))
glu  <- bind_rows(lapply(cyc, pick, "GLU", c("LBXGLU","LBXIN","WTSAF2YR")))
tchol<- bind_rows(lapply(cyc, pick, "TCHOL", c("LBXTC")))
hdl  <- bind_rows(lapply(cyc, pick, "HDL", c("LBXHDD","LBDHDD")))
tg   <- bind_rows(lapply(cyc, pick, "TRIGLY", c("LBXTR","LBDLDL")))
bio  <- bind_rows(lapply(cyc, pick, "BIOPRO", c("LBXSCR","LBXSUA","LBXSCA","LBXSPH","LBXSAL")))
smq  <- bind_rows(lapply(cyc, pick, "SMQ", c("SMQ020","SMQ040")))
alq  <- bind_rows(lapply(cyc, pick, "ALQ", c("ALQ101","ALQ130")))
mcq  <- bind_rows(lapply(cyc, pick, "MCQ", c("MCQ160B","MCQ160C","MCQ160D","MCQ160E","MCQ160F","MCQ220")))
paq  <- bind_rows(lapply(cyc, pick, "PAQ", c("PAQ605","PAQ620","PAD200","PAD320")))
vid  <- bind_rows(lapply(cyc, pick, "VID", c("LBDVIDMS")))
pth  <- bind_rows(lapply(cyc, pick, "PTH", c("LBXPT21","LBXCRP")))

d <- demo %>%
  left_join(bmx,by="SEQN") %>% left_join(bpx,by="SEQN") %>%
  left_join(bpq,by="SEQN") %>% left_join(diq,by="SEQN") %>%
  left_join(ghb,by="SEQN") %>% left_join(glu,by="SEQN") %>%
  left_join(tchol,by="SEQN") %>% left_join(hdl,by="SEQN") %>%
  left_join(tg,by="SEQN") %>% left_join(bio,by="SEQN") %>%
  left_join(smq,by="SEQN") %>% left_join(alq,by="SEQN") %>%
  left_join(mcq,by="SEQN") %>% left_join(paq,by="SEQN") %>%
  left_join(vid,by="SEQN") %>% left_join(pth,by="SEQN")

na_if9 <- function(x) ifelse(x %in% c(7,9,77,99,777,999,7777,9999), NA, x)
d <- d %>% mutate(across(c(DIQ010,BPQ020,BPQ040A,SMQ020,SMQ040,ALQ101,
                MCQ160B,MCQ160C,MCQ160D,MCQ160E,MCQ160F,MCQ220,DMDEDUC2,DMDMARTL), na_if9))

d$hdl_c <- coalesce(d$LBDHDD, d$LBXHDD)   # D: LBDHDD, C: LBXHDD

sbp_m <- rowMeans(d[, intersect(paste0("BPXSY",1:4), names(d))], na.rm=TRUE); sbp_m[is.nan(sbp_m)] <- NA
dbp_m <- rowMeans(d[, intersect(paste0("BPXDI",1:4), names(d))], na.rm=TRUE); dbp_m[is.nan(dbp_m)] <- NA
d$sbp <- sbp_m; d$dbp <- dbp_m

d <- d %>% mutate(
  htn  = as.integer((!is.na(sbp)&sbp>=140)|(!is.na(dbp)&dbp>=90)|(!is.na(BPQ040A)&BPQ040A==1)),
  htn  = ifelse(is.na(sbp)&is.na(dbp)&is.na(BPQ040A), NA, htn),
  hba1c = LBXGH,
  egdr = 21.158 - 0.09*BMXWAIST - 3.407*htn - 0.551*hba1c,
  female = as.integer(RIAGENDR==2),
  egfr = 142 * pmin(LBXSCR/ifelse(female==1,0.7,0.9),1)^ifelse(female==1,-0.241,-0.302) *
         pmax(LBXSCR/ifelse(female==1,0.7,0.9),1)^(-1.200) * 0.9938^RIDAGEYR * ifelse(female==1,1.012,1),
  pth = LBXPT21,
  pth_high65 = as.integer(pth > 65),
  pth_high74 = as.integer(pth > 74),
  crp = LBXCRP,
  vitd = LBDVIDMS,
  # albumin-corrected calcium (albumin g/L -> g/dL)
  ca_corr = LBXSCA + 0.8 * (4 - LBXSAL),
  age = RIDAGEYR,
  sex = factor(female, 0:1, c("Male","Female")),
  race = factor(RIDRETH1, 1:5, c("MexAm","OtherHisp","NHWhite","NHBlack","Other")),
  educ = factor(ifelse(DMDEDUC2<=2,"<HS", ifelse(DMDEDUC2==3,"HS", ifelse(DMDEDUC2>=4,">HS",NA)))),
  married = as.integer(DMDMARTL==1),
  smoke = factor(ifelse(SMQ040 %in% c(1,2),"Current", ifelse(SMQ020==1,"Former","Never"))),
  alcohol = as.integer(ALQ101==1 | (!is.na(ALQ130)&ALQ130>0)),
  pa = as.integer(PAD200==1 | PAD320==1),
  diabetes = as.integer(DIQ010==1 | hba1c>=6.5 | (!is.na(LBXGLU)&LBXGLU>=126)),
  cvd = as.integer(MCQ160B==1|MCQ160C==1|MCQ160D==1|MCQ160E==1|MCQ160F==1),
  cancer = as.integer(MCQ220==1),
  bmi = BMXBMI,
  wt4yr = WTMEC2YR/2
)
d <- d %>% mutate(across(c(pth_high65,pth_high74), ~ ifelse(is.na(pth), NA, .)))

dir.create("output", showWarnings=FALSE)
saveRDS(d, "output/merged_raw.rds")

n0 <- nrow(d)
d1 <- d %>% filter(age>=20)
d2 <- d1 %>% filter(is.na(RIDEXPRG)|RIDEXPRG!=1)
d3 <- d2 %>% filter(!is.na(pth))
d4 <- d3 %>% filter(!is.na(egdr))
d5 <- d4 %>% filter(!is.na(wt4yr), !is.na(SDMVPSU), !is.na(SDMVSTRA))
flow <- data.frame(step=c("all 2003-2006","age>=20","non-pregnant","has PTH","has eGDR","has weight/PSU"),
                   n=c(n0,nrow(d1),nrow(d2),nrow(d3),nrow(d4),nrow(d5)))
print(flow)
write.csv(flow, "output/flow_counts.csv", row.names=FALSE)
saveRDS(d5, "output/analytic.rds")
cat("PTH>65:", sum(d5$pth_high65==1,na.rm=TRUE), sprintf("(%.1f%%)\n",100*mean(d5$pth_high65==1,na.rm=TRUE)))
cat("PTH>74:", sum(d5$pth_high74==1,na.rm=TRUE), sprintf("(%.1f%%)\n",100*mean(d5$pth_high74==1,na.rm=TRUE)))
cat("eGDR median:", round(median(d5$egdr,na.rm=TRUE),2), "\n")
cat("by cycle:\n"); print(table(d5$SDDSRVYR))
