suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]

fir <- inp[from == "fir"]
temperate_dest <- c("sugar_maple","red_maple","white_birch","yellow_birch","trembling_aspen","other_temperate")
boreal_regen_dest <- c("black_spruce","white_spruce","cedar","regen")
fir[, destgrp := fcase(to %in% temperate_dest, "fir_to_temperate",
                        to %in% boreal_regen_dest, "fir_to_boreal_regen",
                        default = NA_character_)]
cat("unmatched destinations (if any):\n"); print(fir[is.na(destgrp), .(to, dist)])
fir <- fir[!is.na(destgrp)]
fir[, destgrp := factor(destgrp, levels = c("fir_to_boreal_regen","fir_to_temperate"))]

cat("\nk by dest group x disturbance type:\n")
print(dcast(fir, destgrp ~ dist, value.var = "label", fun.aggregate = length))

for (d in c("harv_light","harv_heavy")) {
  dd <- fir[dist == d]
  cat(sprintf("\n=== %s: fir_to_temperate vs fir_to_boreal_regen (k=%d) ===\n", d, dd[,.N]))
  m1 <- tryCatch(fit_meta(dd, mods = ~ destgrp - 1), error=function(e) {cat("model1 failed:",conditionMessage(e),"\n"); NULL})
  m2 <- tryCatch(fit_meta(dd, mods = ~ destgrp), error=function(e) {cat("model2 failed:",conditionMessage(e),"\n"); NULL})
  if (!is.null(m1)) {
    g <- data.table(term = rownames(m1$b), k = sapply(levels(dd$destgrp), function(x) dd[destgrp==x,.N]),
                    ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub), p = m1$pval)
    print(g)
  }
  if (!is.null(m2)) cat(sprintf("  difference test: QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))
}

cat("\npooled across both harvest types combined:\n")
dd <- fir[dist %in% c("harv_light","harv_heavy")]
dd[, dist := droplevels(dist)]
m1 <- fit_meta(dd, mods = ~ destgrp - 1); m2 <- fit_meta(dd, mods = ~ destgrp)
g <- data.table(term = rownames(m1$b), k = sapply(levels(dd$destgrp), function(x) dd[destgrp==x,.N]),
                ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub), p = m1$pval)
print(g)
cat(sprintf("difference test: QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))
