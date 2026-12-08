# s33: joint two-mediator model (25(OH)D + uric acid) for eGDR -> log(PTH)
# Motivation: single-mediator proportions (28.6% vitD, 27.6% UA) are NOT additive
# because the mediators are correlated. Joint product-of-coefficients:
#   a1: vitd ~ egdr_z + covs ; a2: ua ~ egdr_z + covs
#   b-model: logpth ~ egdr_z + vitd + ua + covs  -> b1, b2 conditional on each other
#   joint indirect = a1*b1 + a2*b2 ; joint prop = joint_ind / (joint_ind + c')
# Same weighted-lm bootstrap style as s31 (s23b pattern), B = 1000.
con <- file("output/s33_joint_mediation.txt", "wt"); sink(con)
d <- readRDS("output/analytic.rds")
d$logpth <- log(d$pth)
d$ua <- d$LBXSUA
d$w <- d$wt4yr / mean(d$wt4yr, na.rm = TRUE)
d$egdr_z <- as.numeric(scale(d$egdr))
covs <- c("age","sex","race","educ","smoke","alcohol","pa","cvd","cancer","egfr","ca_corr","LBXSPH")
keep <- c("egdr_z", "vitd", "ua", "logpth", "w", covs)
cc <- d[complete.cases(d[, keep]), ]
cat("complete-case n =", nrow(cc), "\n")

estf <- function(x) {
  a1 <- unname(coef(lm(reformulate(c("egdr_z", covs), response = "vitd"), data = x, weights = w))["egdr_z"])
  a2 <- unname(coef(lm(reformulate(c("egdr_z", covs), response = "ua"),   data = x, weights = w))["egdr_z"])
  m  <- lm(reformulate(c("egdr_z", "vitd", "ua", covs), response = "logpth"), data = x, weights = w)
  b1 <- unname(coef(m)["vitd"]); b2 <- unname(coef(m)["ua"]); cp <- unname(coef(m)["egdr_z"])
  jind <- a1 * b1 + a2 * b2
  # single-mediator props in the SAME sample for the overlap comparison
  m1 <- lm(reformulate(c("egdr_z", "vitd", covs), response = "logpth"), data = x, weights = w)
  i1 <- a1 * unname(coef(m1)["vitd"]); p1 <- i1 / (i1 + unname(coef(m1)["egdr_z"]))
  m2 <- lm(reformulate(c("egdr_z", "ua", covs), response = "logpth"), data = x, weights = w)
  i2 <- a2 * unname(coef(m2)["ua"]);   p2 <- i2 / (i2 + unname(coef(m2)["egdr_z"]))
  c(a1 = a1, a2 = a2, b1 = b1, b2 = b2, jind = jind, direct = cp,
    prop = jind / (jind + cp), p1 = p1, p2 = p2)
}
point <- estf(cc)
set.seed(2026)
B <- 1000
res <- matrix(NA, B, 3, dimnames = list(NULL, c("jind", "prop", "psum")))
ok <- 0
for (i in seq_len(B)) {
  r <- tryCatch(estf(cc[sample(seq_len(nrow(cc)), replace = TRUE), ]), error = function(e) NULL)
  if (!is.null(r)) { ok <- ok + 1; res[ok, ] <- c(r["jind"], r["prop"], r["p1"] + r["p2"]) }
}
res <- res[complete.cases(res), , drop = FALSE]
cat(sprintf("a1 (eGDR->25(OH)D) = %.4f\n", point["a1"]))
cat(sprintf("a2 (eGDR->uric acid) = %.4f\n", point["a2"]))
cat(sprintf("b1 (25(OH)D->logPTH | UA) = %.5f\n", point["b1"]))
cat(sprintf("b2 (UA->logPTH | 25(OH)D) = %.5f\n", point["b2"]))
cat(sprintf("joint indirect = %.5f (95%% boot CI %.5f to %.5f)\n",
            point["jind"], quantile(res[, "jind"], .025), quantile(res[, "jind"], .975)))
cat(sprintf("direct effect (both mediators in model) = %.5f\n", point["direct"]))
cat(sprintf("JOINT proportion mediated = %.1f%% (95%% boot CI %.1f to %.1f) [boots=%d]\n",
            100 * point["prop"], 100 * quantile(res[, "prop"], .025), 100 * quantile(res[, "prop"], .975), nrow(res)))
cat(sprintf("single-mediator props in same sample: vitD %.1f%% , UA %.1f%% , sum %.1f%%\n",
            100 * point["p1"], 100 * point["p2"], 100 * (point["p1"] + point["p2"])))
cat(sprintf("bootstrap mean of single-prop sum = %.1f%%  (vs joint %.1f%%)\n",
            100 * mean(res[, "psum"]), 100 * point["prop"]))
sink(NULL); close(con)
cat("DONE s33\n")
