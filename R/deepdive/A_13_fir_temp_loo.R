suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]
fir <- inp[from == "fir" & sub == "harv_light"]
temperate_dest <- c("sugar_maple","red_maple","white_birch","yellow_birch","trembling_aspen","other_temperate")
ft <- fir[to %in% temperate_dest]
cat("the 6 routes (ratio, se):\n"); print(ft[, .(label, ratio=round(exp(yi),2), se=round(sqrt(vi),2))])

cat("\nfull pooled estimate (k=6):\n")
m0 <- fit_meta(ft, mods = ~ 1)
cat(sprintf("ratio=%.3f  p=%.4f\n", exp(m0$b[1,1]), m0$pval[1]))

cat("\nleave-one-out:\n")
for (i in seq_len(nrow(ft))) {
  sub <- ft[-i]
  m <- tryCatch(fit_meta(sub, mods = ~ 1), error=function(e) NULL)
  if (is.null(m)) { cat(sprintf("dropping %-25s: model failed\n", ft$label[i])); next }
  cat(sprintf("dropping %-25s (own ratio=%.2f): remaining ratio=%.3f  p=%.4f\n", ft$label[i], exp(ft$yi[i]), exp(m$b[1,1]), m$pval[1]))
}
