suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub))]
inp[, grp := factor(fifelse(to == "fir", "to_fir", fifelse(from == "fir", "from_fir", "neither")), levels = c("neither", "from_fir", "to_fir"))]

m1 <- fit_meta(inp, mods = ~ grp - 1); m2 <- fit_meta(inp, mods = ~ grp)
g <- data.table(term = rownames(m1$b), k = sapply(levels(inp$grp), function(x) inp[grp==x,.N]), ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub), p = m1$pval)
cat("pooled, all types:\n"); print(g); cat(sprintf("omnibus QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))

cat("\nby disturbance type:\n")
for (d in levels(inp$dist)) {
  dd <- inp[dist == d]
  mm1 <- fit_meta(dd, mods = ~ grp - 1)
  gg <- data.table(dist = d, term = rownames(mm1$b), k = sapply(rownames(mm1$b), function(x) dd[grp==sub("^grp","",x),.N]), ratio = exp(mm1$b[,1]), p = mm1$pval)
  print(gg)
}
