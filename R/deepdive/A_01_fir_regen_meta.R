# ==============================================================================
# A_01_fir_regen_meta.R -- Thread A deep-dive, Q: is the hazard-scale GDD x disturbance
#   interaction localized to fir/regen routes, or is apparent localization explained by
#   those routes having more events (hence smaller SE)? Diagnostic only, no new model fit.
# Reuses 2_07a's input (synthesis_inputs_final.csv, block C_interaction) and the committed
# fit_meta() (engine.R), with routes regrouped by "involves fir or regen" instead of by
# disturbance type. Read-only re-use of existing engine code; no change to R/analysis/.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "deepdive", "A"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = sub)]
inp[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
inp[, fir_regen := factor(fifelse(from %in% c("fir", "regen") | to %in% c("fir", "regen"), "fir_or_regen", "other"), levels = c("other", "fir_or_regen"))]

cat("n routes total:", nrow(inp), "| fir/regen:", inp[fir_regen == "fir_or_regen", .N], "| other:", inp[fir_regen == "other", .N], "\n")

m0 <- fit_meta(inp)
m_fr  <- fit_meta(inp, mods = ~ fir_regen - 1)
m_fr2 <- fit_meta(inp, mods = ~ fir_regen)

cat("\n--- C1 overall mean (check vs 2_07a_meta.csv) ---\n")
print(data.table(est = m0$b[,1], ci_lo = m0$ci.lb, ci_hi = m0$ci.ub, ratio = exp(m0$b[,1]), ratio_lo = exp(m0$ci.lb), ratio_hi = exp(m0$ci.ub), p = m0$pval, k = m0$k))

cat("\n--- mean per group (no intercept): ratio = exp(mean log interaction) ---\n")
g <- data.table(term = rownames(m_fr$b), est = m_fr$b[,1], se = m_fr$se, ci_lo = m_fr$ci.lb, ci_hi = m_fr$ci.ub, p = m_fr$pval,
                ratio = exp(m_fr$b[,1]), ratio_lo = exp(m_fr$ci.lb), ratio_hi = exp(m_fr$ci.ub))
print(g)

cat("\n--- difference test (fir/regen vs other; H0: no difference) ---\n")
d <- data.table(term = rownames(m_fr2$b), est = m_fr2$b[,1], se = m_fr2$se, ci_lo = m_fr2$ci.lb, ci_hi = m_fr2$ci.ub, p = m_fr2$pval, ratio = exp(m_fr2$b[,1]))
print(d)
cat(sprintf("\nQM test (fir_regen moderator explains variance beyond chance): QM = %.3f, df = %d, p = %.4f\n", m_fr2$QM, m_fr2$m, m_fr2$QMp))

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }
cat("\n--- heterogeneity: overall (m0) vs after fir/regen moderator (m_fr2) ---\n")
h0 <- het(m0, inp); h1 <- het(m_fr2, inp)
cat(sprintf("tau2 overall: %.4f -> after moderator: %.4f  (I2 overall: %.3f -> %.3f)\n", h0$tau2, h1$tau2, h0$I2, h1$I2))

out <- rbind(cbind(model = "mean per group (no intercept)", g), cbind(model = "difference (fir/regen - other)", d), fill = TRUE)
fwrite(out, file.path(OUT, "A_01_fir_regen_meta.csv"))
fwrite(data.table(QM = m_fr2$QM, QM_df = m_fr2$m, QM_p = m_fr2$QMp, tau2_overall = h0$tau2, tau2_after = h1$tau2, I2_overall = h0$I2, I2_after = h1$I2),
       file.path(OUT, "A_01_fir_regen_meta_summary.csv"))
cat("\nWritten:", file.path(OUT, "A_01_fir_regen_meta.csv"), "\n")
