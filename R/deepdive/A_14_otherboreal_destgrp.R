suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]
inp[, th_from := GRP[from]]
ob <- inp[th_from == "boreal" & from != "fir"]   # black_spruce, white_spruce, jack_pine as origin
temperate_dest <- c("sugar_maple","red_maple","white_birch","yellow_birch","trembling_aspen","other_temperate")
boreal_regen_dest <- c("black_spruce","white_spruce","cedar","regen","fir")
ob[, destgrp := fcase(to %in% temperate_dest, "to_temperate", to %in% boreal_regen_dest, "to_boreal_regen", default = NA_character_)]
cat("unmatched:\n"); print(ob[is.na(destgrp), .(from, to, dist)])
ob <- ob[!is.na(destgrp)]
ob[, destgrp := factor(destgrp, levels = c("to_boreal_regen","to_temperate"))]

cat("\nraw routes, harv_light and harv_heavy:\n")
print(ob[dist %in% c("harv_light","harv_heavy"), .(label, dist, destgrp, ratio=round(exp(yi),2), se=round(sqrt(vi),2))][order(dist,destgrp)])

for (d in c("harv_light","harv_heavy")) {
  dd <- ob[dist == d]
  cat(sprintf("\n=== %s: other_boreal_origin, to_temperate vs to_boreal_regen (k=%d) ===\n", d, dd[,.N]))
  if (dd[,uniqueN(destgrp)] < 2) { cat("only one group present, skipping\n"); next }
  m1 <- tryCatch(fit_meta(dd, mods = ~ destgrp - 1), error=function(e){cat("fail:",conditionMessage(e),"\n");NULL})
  m2 <- tryCatch(fit_meta(dd, mods = ~ destgrp), error=function(e) NULL)
  if (!is.null(m1)) {
    g <- data.table(term=rownames(m1$b), k=sapply(levels(dd$destgrp), function(x) dd[destgrp==x,.N]),
                    ratio=exp(m1$b[,1]), ratio_lo=exp(m1$ci.lb), ratio_hi=exp(m1$ci.ub), p=m1$pval)
    print(g)
  }
  if (!is.null(m2)) cat(sprintf("  difference test: QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))
}
