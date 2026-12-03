suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A")

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]

cat("=== jack_pine: all its interaction rows ===\n")
print(inp[label == "regen->jack_pine", .(label, dist, ratio = round(exp(yi),2), se = round(sqrt(vi),2), n_events)])

cat("\n=== between-states, light harvest only (k=45): per-route raw values, sorted by ratio ===\n")
bl <- inp[move == "between" & dist == "harv_light"]
print(bl[order(exp(yi)), .(label, ratio = round(exp(yi),2), se = round(sqrt(vi),2), n_events)])

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }
m0 <- fit_meta(bl); h0 <- het(m0, bl)
cat(sprintf("\npooled (all 45): ratio %.3f [%.3f,%.3f] p=%.4f | tau2=%.4f I2=%.3f\n", exp(m0$b[1,1]), exp(m0$ci.lb), exp(m0$ci.ub), m0$pval, h0$tau2, h0$I2))

cat("\n--- leave-one-out: pooled ratio dropping each route in turn (flagging routes that shift it past 1 when dropped, or change p across 0.05) ---\n")
labs <- bl$label
loo <- rbindlist(lapply(labs, function(l) {
  sub_d <- bl[label != l]
  mm <- tryCatch(fit_meta(sub_d), error = function(e) NULL)
  if (is.null(mm)) return(NULL)
  data.table(dropped = l, k = nrow(sub_d), ratio = exp(mm$b[1,1]), ci_lo = exp(mm$ci.lb), ci_hi = exp(mm$ci.ub), p = mm$pval)
}))
loo[, sig := p < 0.05]
cat("range of pooled ratio across all leave-one-out refits:", round(min(loo$ratio),3), "-", round(max(loo$ratio),3), "\n")
cat("number of refits where p >= 0.05 (i.e. one route flips significance):", loo[, sum(!sig)], "of", nrow(loo), "\n")
print(loo[order(ratio)][1:5])
print(loo[order(-ratio)][1:5])
fwrite(loo, file.path(OUT, "A_07_between_light_loo.csv"))
