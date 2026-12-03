# ==============================================================================
# A_06_type_by_movetype.R -- Thread A deep-dive: is harvest > fire/pest specific to
#   regen_exit, or does the same ranking show up in to_regen and between-states too
#   (just masked by the overall move-type null there)?
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A")

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]

cat("counts, move x type:\n"); print(dcast(inp, move ~ dist, value.var = "label", fun.aggregate = length))

for (mv in levels(inp$move)) {
  d <- inp[move == mv]
  m1 <- fit_meta(d, mods = ~ dist - 1); m2 <- fit_meta(d, mods = ~ dist)
  g <- data.table(move = mv, term = sub("^dist", "", rownames(m1$b)), k = sapply(sub("^dist", "", rownames(m1$b)), function(x) d[dist == x, .N]),
                  ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub), p = m1$pval)
  cat(sprintf("\n=== move = %s (k_total=%d) ===\n", mv, nrow(d)))
  print(g)
  cat(sprintf("QM type-differ test: QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))
}
