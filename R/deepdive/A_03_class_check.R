# ==============================================================================
# A_03_class_check.R -- Thread A deep-dive: is the regen_exit interaction (A_02,
#   ratio 0.53, p=8e-6) real, or driven by class B routes (harvest-dependent,
#   weakly identified undisturbed baseline)? Same 177-row meta-regression.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = sub, move = factor(class, levels = c("between", "to_regen", "regen_exit")))]
inp[, cls := factor(CLSMAP[label], levels = c("A", "B", "C"))]

cat("class counts, all 177 routes:\n"); print(inp[, .N, by = cls])
cat("\nclass counts WITHIN regen_exit (the flagged move type):\n"); print(inp[move == "regen_exit", .N, by = cls])
cat("\nclass counts WITHIN the other two move types (check class isn't just a move-type proxy):\n"); print(inp[move != "regen_exit", .N, by = .(move, cls)])

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }

cat("\n=== class A/B/C, ALL 177 routes ===\n")
m0 <- fit_meta(inp); h0 <- het(m0, inp)
m1 <- fit_meta(inp, mods = ~ cls - 1); m2 <- fit_meta(inp, mods = ~ cls); h1 <- het(m2, inp)
g <- data.table(term = rownames(m1$b), est = m1$b[,1], se = m1$se, ci_lo = m1$ci.lb, ci_hi = m1$ci.ub, p = m1$pval, ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub))
print(g)
cat(sprintf("QM=%.3f df=%d p=%.4f | tau2 %.4f -> %.4f | I2 %.3f -> %.3f\n", m2$QM, m2$m, m2$QMp, h0$tau2, h1$tau2, h0$I2, h1$I2))

cat("\n=== class A vs B, WITHIN regen_exit only (k = ", nrow(inp[move == "regen_exit"]), ") ===\n")
re <- inp[move == "regen_exit"]
re[, cls2 := factor(fifelse(cls == "C", NA_character_, as.character(cls)), levels = c("A", "B"))]
stopifnot(re[, sum(is.na(cls2))] == 0 || re[, sum(cls == "C")] == re[, sum(is.na(cls2))])  # report if any C present
print(re[, .N, by = cls])
mre0 <- fit_meta(re[!is.na(cls2)]); hre0 <- het(mre0, re[!is.na(cls2)])
mre1 <- fit_meta(re[!is.na(cls2)], mods = ~ cls2 - 1); mre2 <- fit_meta(re[!is.na(cls2)], mods = ~ cls2); hre1 <- het(mre2, re[!is.na(cls2)])
g2 <- data.table(term = rownames(mre1$b), est = mre1$b[,1], se = mre1$se, ci_lo = mre1$ci.lb, ci_hi = mre1$ci.ub, p = mre1$pval, ratio = exp(mre1$b[,1]), ratio_lo = exp(mre1$ci.lb), ratio_hi = exp(mre1$ci.ub))
print(g2)
cat(sprintf("within regen_exit, overall ratio %.3f [%.3f,%.3f] p=%.4f | class A vs B difference QM=%.3f df=%d p=%.4f | tau2 %.4f -> %.4f | I2 %.3f -> %.3f\n",
            exp(mre0$b[1,1]), exp(mre0$ci.lb), exp(mre0$ci.ub), mre0$pval, mre2$QM, mre2$m, mre2$QMp, hre0$tau2, hre1$tau2, hre0$I2, hre1$I2))

fwrite(g, file.path(OUT, "A_03_class_all_routes.csv"))
fwrite(g2, file.path(OUT, "A_03_class_within_regen_exit.csv"))
cat("\nWritten A_03_class_all_routes.csv and A_03_class_within_regen_exit.csv\n")
