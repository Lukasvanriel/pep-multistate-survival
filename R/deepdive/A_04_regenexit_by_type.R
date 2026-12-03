# ==============================================================================
# A_04_regenexit_by_type.R -- Thread A deep-dive: within the regen_exit routes
#   (A_02/A_03: overall ratio 0.53, p=0.0002, I2=0.73 -- still heterogeneous),
#   is the effect general across disturbance types or driven by one/two of them?
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A")

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = class)]
re <- inp[move == "regen_exit"]
cat("regen_exit routes by disturbance type:\n"); print(re[, .N, by = dist])
cat("\nindividual routes (point estimate, raw ratio, SE):\n")
print(re[, .(label, dist, ratio = round(exp(yi), 2), se = round(sqrt(vi), 2))][order(dist, label)])

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }

m0 <- fit_meta(re); h0 <- het(m0, re)
m1 <- fit_meta(re, mods = ~ dist - 1); m2 <- fit_meta(re, mods = ~ dist); h1 <- het(m2, re)
cat(sprintf("\n[baseline, all regen_exit] ratio %.3f [%.3f,%.3f] p=%.4f | tau2=%.4f I2=%.3f\n",
            exp(m0$b[1,1]), exp(m0$ci.lb), exp(m0$ci.ub), m0$pval, h0$tau2, h0$I2))
g <- data.table(term = rownames(m1$b), k = NA_integer_, est = m1$b[,1], se = m1$se, ci_lo = m1$ci.lb, ci_hi = m1$ci.ub, p = m1$pval,
                ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub))
for (i in seq_len(nrow(g))) g$k[i] <- re[dist == sub("^dist", "", g$term[i]), .N]
print(g)
cat(sprintf("\nQM (type explains variance within regen_exit): QM=%.3f df=%d p=%.4f | tau2 %.4f -> %.4f | I2 %.3f -> %.3f\n",
            m2$QM, m2$m, m2$QMp, h0$tau2, h1$tau2, h0$I2, h1$I2))

fwrite(g, file.path(OUT, "A_04_regenexit_by_type.csv"))
fwrite(re[, .(label, dist, ratio = exp(yi), se = sqrt(vi))][order(dist, label)], file.path(OUT, "A_04_regenexit_routes_raw.csv"))
cat("\nWritten.\n")
