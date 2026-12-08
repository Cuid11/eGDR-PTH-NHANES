# s04c: eGDR -> logPTH -> all-cause mortality mediation, covariate set aligned with M3 (adds vitd)
# resolves fig3 (b HR=1.31, direct=-0.136, no vitd) vs Table 3 (logPTH HR=1.201, M3 with vitd) inconsistency
suppressMessages({library(dplyr); library(survival)})
con <- file("output/s04c_med2_vitd.txt", "wt"); sink(con)
d <- readRDS("output/analytic_mort.rds")
d$egdr_z <- as.numeric(scale(d$egdr))
d$logpth <- log(d$pth)
d$w <- d$wt4yr / mean(d$wt4yr, na.rm=TRUE)
covs <- c("age","sex","race","educ","smoke","alcohol","pa","cvd","cancer","egfr","vitd","ca_corr","LBXSPH")
keep <- c("egdr_z","logpth","time_yr","death","w",covs)
cc <- d[complete.cases(d[, keep]), ]
cat("n:", nrow(cc), " deaths:", sum(cc$death==1), "\n")

fml_a <- reformulate(c("egdr_z", covs), response="logpth")
fml_b <- reformulate(c("egdr_z","logpth",covs), response="Surv(time_yr, death)")
estf <- function(dd) {
  a <- unname(coef(lm(fml_a, data=dd, weights=w))["egdr_z"])
  m <- coxph(fml_b, data=dd, weights=w)
  b <- unname(coef(m)["logpth"]); cprime <- unname(coef(m)["egdr_z"])
  c(a=a, b=b, indirect=a*b, direct=cprime)
}
point <- estf(cc)
print(point)

set.seed(2026)
B <- 1000
res <- matrix(NA, nrow=B, ncol=5, dimnames=list(NULL, c("a","b","indirect","direct","prop")))
for (i in seq_len(B)) {
  r <- tryCatch(estf(cc[sample(seq_len(nrow(cc)), replace=TRUE), ]), error=function(e) NULL)
  if (!is.null(r)) { res[i,1:4] <- r; res[i,5] <- r["indirect"]/(r["indirect"]+r["direct"]) }
}
res <- res[complete.cases(res), ]
cat("successful boots:", nrow(res), "\n")
prop_pt <- point["indirect"] / (point["indirect"] + point["direct"])
cat(sprintf("a path: %.4f\nb path (HR per 1-unit logPTH): %.3f\n", point["a"], exp(point["b"])))
cat(sprintf("direct (HR): %.3f\n", exp(point["direct"])))
cat(sprintf("indirect (log-HR): %.5f (%.5f-%.5f)\n", point["indirect"],
            quantile(res[,"indirect"],.025), quantile(res[,"indirect"],.975)))
cat(sprintf("direct   (log-HR): %.5f (%.5f-%.5f)\n", point["direct"],
            quantile(res[,"direct"],.025), quantile(res[,"direct"],.975)))
cat(sprintf("proportion mediated: %.1f%% (%.1f-%.1f)\n", 100*prop_pt,
            100*quantile(res[,"prop"],.025,na.rm=TRUE), 100*quantile(res[,"prop"],.975,na.rm=TRUE)))
sink(NULL); close(con)
cat("DONE\n")
