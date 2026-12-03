# ==============================================================================
# A_02_other_splits.R -- Thread A deep-dive, three more splits of the same 177-row
#   GDD x disturbance interaction meta-regression (synthesis_inputs_final.csv,
#   block C_interaction), reusing fit_meta() (engine.R) unchanged:
#   (1) move type (regen_exit / to_regen / between states)
#   (2) crosses boreal<->temperate (the two thermal groups the ecotone concerns)
#   (3) robust flag (GDD value inside vs outside the route's observed disturbed range)
# Diagnostic only; no change to R/analysis/.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = sub, move = class)]
inp[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
inp[, `:=`(th_from = GRP[from], th_to = GRP[to])]
inp[, cross_bt := factor(fifelse((th_from == "boreal" & th_to == "temperate") | (th_from == "temperate" & th_to == "boreal"), "crosses_boreal_temperate", "other"),
                         levels = c("other", "crosses_boreal_temperate"))]
inp[, robust_f := factor(fifelse(robust == "TRUE", "robust", "not_robust"), levels = c("not_robust", "robust"))]
inp[, move := factor(move, levels = c("between", "to_regen", "regen_exit"))]

cat("counts -- move:\n"); print(inp[, .N, by = move])
cat("counts -- cross_bt:\n"); print(inp[, .N, by = cross_bt])
cat("counts -- robust_f:\n"); print(inp[, .N, by = robust_f])

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }
m0 <- fit_meta(inp); h0 <- het(m0, inp)
cat(sprintf("\n[baseline] overall mean ratio %.3f [%.3f, %.3f], p=%.3f | tau2=%.4f I2=%.3f\n",
            exp(m0$b[1,1]), exp(m0$ci.lb), exp(m0$ci.ub), m0$pval, h0$tau2, h0$I2))

run_split <- function(moderator_name, mod_var) {
  f1 <- as.formula(paste0("~ ", mod_var, " - 1")); f2 <- as.formula(paste0("~ ", mod_var))
  mm1 <- fit_meta(inp, mods = f1); mm2 <- fit_meta(inp, mods = f2); h1 <- het(mm2, inp)
  cat(sprintf("\n=== %s ===\n", moderator_name))
  g <- data.table(term = rownames(mm1$b), k = NA_integer_, est = mm1$b[,1], se = mm1$se, ci_lo = mm1$ci.lb, ci_hi = mm1$ci.ub, p = mm1$pval,
                  ratio = exp(mm1$b[,1]), ratio_lo = exp(mm1$ci.lb), ratio_hi = exp(mm1$ci.ub))
  print(g)
  cat(sprintf("QM (omnibus, moderator explains variance): QM=%.3f df=%d p=%.4f | tau2 %.4f -> %.4f | I2 %.3f -> %.3f\n",
              mm2$QM, mm2$m, mm2$QMp, h0$tau2, h1$tau2, h0$I2, h1$I2))
  list(group_means = g, qm = data.table(moderator = moderator_name, QM = mm2$QM, QM_df = mm2$m, QM_p = mm2$QMp,
                                         tau2_before = h0$tau2, tau2_after = h1$tau2, I2_before = h0$I2, I2_after = h1$I2))
}

r_move   <- run_split("move type", "move")
r_cross  <- run_split("crosses boreal<->temperate", "cross_bt")
r_robust <- run_split("robust (in observed GDD range)", "robust_f")

qm_all <- rbindlist(list(r_move$qm, r_cross$qm, r_robust$qm))
fwrite(qm_all, file.path(OUT, "A_02_other_splits_summary.csv"))
fwrite(rbind(cbind(moderator = "move type", r_move$group_means), cbind(moderator = "crosses boreal<->temperate", r_cross$group_means),
             cbind(moderator = "robust", r_robust$group_means)), file.path(OUT, "A_02_other_splits_group_means.csv"))
cat("\nWritten A_02_other_splits_summary.csv and A_02_other_splits_group_means.csv\n")
