suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]
inp[, th_from := GRP[from]]
boreal <- inp[th_from == "boreal"]   # from in {black_spruce, white_spruce, jack_pine, fir}; excludes regen_exit by construction (origin is never regen here)
boreal[, grp := factor(fifelse(from == "fir", "fir_origin", "other_boreal_origin"), levels = c("other_boreal_origin", "fir_origin"))]

cat("boreal-origin routes (all move types, all disturbance types), by from-species and type:\n")
print(dcast(boreal, from ~ dist, value.var = "label", fun.aggregate = length))
cat("\nmove type breakdown:\n"); print(boreal[, .N, by = .(grp, move)])

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }

cat("\n=== pooled across ALL disturbance types and move types: fir_origin vs other_boreal_origin ===\n")
m1 <- fit_meta(boreal, mods = ~ grp - 1); m2 <- fit_meta(boreal, mods = ~ grp)
g <- data.table(term = rownames(m1$b), k = sapply(levels(boreal$grp), function(x) boreal[grp==x,.N]), ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub), p = m1$pval)
print(g)
cat(sprintf("difference test: QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))

cat("\n=== same, split by disturbance type (fir_origin vs other_boreal_origin, per type) ===\n")
for (d in levels(boreal$dist)) {
  dd <- boreal[dist == d]
  if (dd[, uniqueN(grp)] < 2 || dd[,.N] < 4) { cat(d, ": insufficient routes to split (n=", dd[,.N], ")\n"); next }
  mm1 <- tryCatch(fit_meta(dd, mods = ~ grp - 1), error=function(e) NULL)
  mm2 <- tryCatch(fit_meta(dd, mods = ~ grp), error=function(e) NULL)
  if (is.null(mm1)) { cat(d, ": model failed\n"); next }
  gg <- data.table(dist = d, term = rownames(mm1$b), k = sapply(levels(dd$grp), function(x) dd[grp==x,.N]), ratio = exp(mm1$b[,1]), ratio_lo = exp(mm1$ci.lb), ratio_hi = exp(mm1$ci.ub), p = mm1$pval)
  print(gg)
  if (!is.null(mm2)) cat(sprintf("  %s difference test: QM=%.3f df=%d p=%.4f\n", d, mm2$QM, mm2$m, mm2$QMp))
}

cat("\nraw routes (ratio, se) for context:\n")
print(boreal[order(dist, grp, from), .(label, dist, grp, ratio = round(exp(yi),2), se=round(sqrt(vi),2))])
