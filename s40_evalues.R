# s40 E-values for unmeasured confounding (VanderWeele & Ding 2017)
# Treating OR/HR as approximate RR; protective estimates inverted (>1 scale).
# Estimates = final manuscript values (NEW M3; s23_restructure.txt / s02_out.txt)
ev <- function(risk){ if(risk<1) risk <- 1/risk; risk + sqrt(risk*(risk-1)) }
out <- data.frame(
  effect = c("eGDR -> elevated PTH, OR per SD (point)",
             "   ... CI limit 0.790",
             "eGDR -> all-cause death, HR per SD (point)",
             "   ... CI limit 0.931",
             "eGDR -> CV death, HR per SD (point)",
             "   ... CI limit 0.852",
             "elevated PTH -> CV death, HR (point)",
             "   ... CI limit 1.219"),
  estimate = c(0.715, 0.790, 0.867, 0.931, 0.751, 0.852, 1.573, 1.219)
)
out$evalue <- round(sapply(out$estimate, ev), 2)
sink("D:/投稿/预测模型/预测模型/eGDR_PTH/output/s40_evalues.txt")
for(i in seq_len(nrow(out)))
  cat(out$effect[i], "| estimate", out$estimate[i], "| E-value", out$evalue[i], "\n")
sink()
print(out)
