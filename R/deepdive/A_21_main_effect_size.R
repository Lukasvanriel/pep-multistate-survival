# ==============================================================================
# A_21_main_effect_size.R -- Thread A deep-dive, open item 2 (2 Dec).
# Question: does heavy harvest simply have a larger main (non-interaction) disturbance hazard effect than light
#   harvest, for regen_exit and fir->temperate routes? If so, that (not TSD shape, A_16, null) would explain why
#   heavy harvest dominates outcome-scale interaction despite a weaker rate-scale interaction coefficient.
# Source: 2_06b_hr_by_transition.csv at tau = 1 (hazard ratio at the start of disturbance, i.e. the main effect,
#   with no TSD decay and no GDD interaction -- distinct from 2_07a's GDD x disturbance interaction coefficient,
#   which is what A_04/A_12 pooled). Pooled via the project's fit_meta() (metafor::rma.mv, crossed random effects).
# Result: REFUTED. Light harvest's pooled main hazard ratio is larger in magnitude AND significant for both route
#   sets; heavy harvest's is smaller and null. See docs/deepdive/A_additivity.md section 2.6 for the numbers.
# Run from the project root (reads only): Rscript R/deepdive/A_21_main_effect_size.R
# ==============================================================================
suppressPackageStartupMessages({library(data.table); library(here)})
source(here::here("R","analysis","engine.R")); source(here::here("R","00_groups.R"))
x <- fread("data-output/final/analysis/2_hazard/2_06b_hr_by_transition.csv")
x <- x[tau == 1]  # tau=1: hazard ratio at the start of disturbance (TSD ~ 0), the main, non-interaction disturbance effect
# regen_exit set (as A_04/A_16): move == "out of regen"
re <- x[move == "out of regen" & disturbance %in% c("light harvest","heavy harvest")]
cat("regen_exit routes with a modelled hazard term, by disturbance:\n"); print(re[, .N, by=disturbance])
cat("\n-- regen_exit main hazard ratio (mult), by route --\n")
print(dcast(re, from+to~disturbance, value.var="mult"))
for (dt in c("light harvest","heavy harvest")) {
  d <- re[disturbance==dt][, label := paste(from,to,sep="->")][, `:=`(yi=est, vi=se^2)]
  m <- fit_meta(d)
  cat(sprintf("\nregen_exit, %s: pooled mult = %.3f [%.3f, %.3f], p=%.4f, k=%d\n", dt, exp(m$beta[1]), exp(m$ci.lb), exp(m$ci.ub), m$pval[1], m$k))
}
# fir-origin, destination in temperate thermal group (as A_12): from == "fir", GRP[to] == "temperate"
fi <- x[from=="fir" & disturbance %in% c("light harvest","heavy harvest") & GRP[to]=="temperate"]
cat("\nfir->temperate routes with a modelled hazard term, by disturbance:\n"); print(fi[, .N, by=disturbance])
print(dcast(fi, from+to~disturbance, value.var="mult"))
for (dt in c("light harvest","heavy harvest")) {
  d <- fi[disturbance==dt][, label := paste(from,to,sep="->")][, `:=`(yi=est, vi=se^2)]
  if (nrow(d) >= 2) { m <- fit_meta(d); cat(sprintf("\nfir->temperate, %s: pooled mult = %.3f [%.3f, %.3f], p=%.4f, k=%d\n", dt, exp(m$beta[1]), exp(m$ci.lb), exp(m$ci.ub), m$pval[1], m$k)) }
  else cat(sprintf("\nfir->temperate, %s: k=%d, too few for meta-regression, raw mult=%.3f\n", dt, nrow(d), d$mult))
}
