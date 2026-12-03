# ==============================================================================
# A_05_thin_undist.R -- Thread A deep-dive: do the harvest regen_exit routes with
#   very few undisturbed events (n_undist < 5 or < 3) drive the pooled 0.36-0.47
#   weakening result (A_04)? Flag them, then recompute pooled ratio excluding them.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A")

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = class)]
ts <- fread(file.path(TABLE_DIR, "transition_set.csv"))[, .(label = paste(from, to, sep = "->"), n_undist, n_harv0)]
re <- inp[move == "regen_exit"][ts, on = "label", nomatch = NULL]
reh <- re[dist %in% c("harv_heavy", "harv_light")]

cat("harvest regen_exit routes, n_undist and n_harv0:\n")
print(reh[order(dist, n_undist), .(label, dist, ratio = round(exp(yi),2), se = round(sqrt(vi),2), n_undist, n_harv0)])

cat("\nroutes with n_undist < 5:\n"); print(unique(reh[n_undist < 5, .(label, n_undist, n_harv0)]))
cat("\nroutes with n_undist < 3:\n"); print(unique(reh[n_undist < 3, .(label, n_undist, n_harv0)]))

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }

for (thresh in c(0, 3, 5)) {
  sub_d <- reh[n_undist >= thresh]
  m <- fit_meta(sub_d)
  cat(sprintf("\n[n_undist >= %d] k=%d (dropped %d) -- pooled ratio %.3f [%.3f, %.3f], p=%.4f\n",
              thresh, nrow(sub_d), nrow(reh) - nrow(sub_d), exp(m$b[1,1]), exp(m$ci.lb), exp(m$ci.ub), m$pval))
}

cat("\n--- same, split by type (heavy / light), n_undist >= 5 only ---\n")
for (d in c("harv_heavy", "harv_light")) {
  sub_d <- reh[dist == d & n_undist >= 5]
  m <- fit_meta(sub_d)
  cat(sprintf("%s, n_undist>=5: k=%d, ratio %.3f [%.3f, %.3f], p=%.4f\n", d, nrow(sub_d), exp(m$b[1,1]), exp(m$ci.lb), exp(m$ci.ub), m$pval))
}
