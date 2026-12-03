suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))

hr <- fread(file.path(RESULTS_DIR, "hazard_ratios_final.csv"))
regen_exit <- c("regen->white_spruce","regen->cedar","regen->yellow_birch","regen->white_birch",
                 "regen->other_temperate","regen->trembling_aspen","regen->jack_pine","regen->other_pioneer",
                 "regen->red_maple","regen->fir","regen->black_spruce")

sub <- hr[label %in% regen_exit & contrast %in% c("harv_light_tsd_coef","harv_heavy_tsd_coef")]
w <- dcast(sub, label ~ contrast, value.var = c("log_hr","se"))
setnames(w, old=names(w), new=gsub("harv_", "", names(w)))
w[, `:=`(from="regen", to=sub("regen->","",label))]
w[, diff := log_hr_heavy_tsd_coef - log_hr_light_tsd_coef]
w[, vi := se_heavy_tsd_coef^2 + se_light_tsd_coef^2]   # naive independence assumption
w[, yi := diff]
cat("per-route TSD-coefficient difference (heavy - light), naive SE:\n")
print(w[, .(label, light=round(log_hr_light_tsd_coef,2), heavy=round(log_hr_heavy_tsd_coef,2), diff=round(diff,2), se=round(sqrt(vi),2))])

m <- fit_meta(w)
cat(sprintf("\npooled diff (heavy TSD coef - light TSD coef) across regen_exit routes: %.3f [%.3f, %.3f], p=%.4f\n",
            m$b[1,1], m$ci.lb, m$ci.ub, m$pval[1]))

cat("\nleave-one-out:\n")
for (i in seq_len(nrow(w))) {
  mm <- tryCatch(fit_meta(w[-i]), error=function(e) NULL)
  if (!is.null(mm)) cat(sprintf("dropping %-24s: diff=%.3f p=%.4f\n", w$label[i], mm$b[1,1], mm$pval[1]))
}
