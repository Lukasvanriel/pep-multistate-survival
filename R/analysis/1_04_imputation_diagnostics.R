# ==============================================================================
# 1_04_imputation_diagnostics.R -- Chapter 2 analysis, section 1 (Model assumptions), row 4: imputation diagnostics.
# Run from the project root:  Rscript R/analysis/1_04_imputation_diagnostics.R
#
# Question: is imputing change times valid (multiple imputation of interval-censored change times, Rubin pooling)? This row looks at the imputation
# itself; whether it recovers the truth (simulation) is not part of it (Lukas, 2026-11-17: wait for the re-run simulations).
# Choices (Lukas, 2026-11-17): (1) M = 30 adequacy: Monte Carlo error of the pooled estimate as a share of its SE, sqrt(B / M) / sqrt(T), and the
#   rule of thumb M >= 100 x fmi (White, Royston & Wood 2011, Stat Med 30:377-399); (2) fmi by parameter type (table + figure);
#   (3) source counts of imputed quantities: overall and per origin state; (4) pooled estimates vs the stage-1 midpoint fits (shift in SE units).
# Parameter types: alpha; intercept; climate and soil (z_gdd_3, z_cmi_gs, z_soil_pc1); disturbance (fire_f, pest_f, harv_light, harv_heavy);
#   GDD x disturbance (gdd_x_*); TSD (tsd_*).
# Inputs (read-only): results/pooled_<RUN_TAG>_final.csv; fits/{mi_diag,mi_diag_redraw,p2_source,p2_source_redraw,p1_fallback_by_state,
#   p1_fallback_by_state_redraw}_<RUN_TAG>.csv; fits/stage1.rds (midpoint fits); data/tables/<RUN_TAG>/transition_set.csv.
# Checks (script stops otherwise): T = W + (1 + 1/M) B for every pooled row; per imputation the P2 sources add up to the events (8,770) and
#   rule + draw = events of the modelled transitions; stage-1 rows match the pooled rows one to one.
# Outputs: data-output/<RUN_TAG>/analysis/1_assumptions/1_04_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "config.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "1_assumptions"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
TYPES <- c("alpha", "intercept", "climate and soil", "disturbance", "GDD x disturbance", "TSD")
ptype <- function(p) factor(fcase(p == "alpha", "alpha", p == "(Intercept)", "intercept", p %in% c("z_gdd_3", "z_cmi_gs", "z_soil_pc1"), "climate and soil",
                                  p %in% c("fire_f", "pest_f", "harv_light", "harv_heavy"), "disturbance", startsWith(p, "gdd_x_"), "GDD x disturbance",
                                  startsWith(p, "tsd_"), "TSD"), levels = TYPES)
rd <- function(stem) rbind(fread(file.path(FIT_DIR, sprintf("%s_%s.csv", stem, RUN_TAG))), fread(file.path(FIT_DIR, sprintf("%s_redraw_%s.csv", stem, RUN_TAG))), fill = TRUE)
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), axis.title.x = element_blank())

# ---- 1. Monte Carlo error of the pooled estimates; fmi by type -----------------------------------------------------------------------
pl <- fread(file.path(RESULTS_DIR, sprintf("pooled_%s_final.csv", RUN_TAG)))[, .(k, label, parameter, pooled_est, W_bar, B, total_var, m_eff, se, fmi)]
stopifnot(nrow(pl) == 987L, !anyNA(pl$fmi), all(abs(pl$total_var - (pl$W_bar + (1 + 1 / pl$m_eff) * pl$B)) <= 1e-9 * pmax(1, pl$total_var)), all(pl$m_eff == 30L))
pl[, type := ptype(parameter)]; stopifnot(!anyNA(pl$type))
pl[, `:=`(mc_error_share_of_se = sqrt(B / m_eff) / sqrt(total_var), M_needed_100fmi = 100 * fmi)][, rule_exceeded := m_eff < M_needed_100fmi]
fwrite(pl[order(k, type, parameter)], file.path(OUT, "1_04_mc_error_by_parameter.csv"))
sm <- pl[, .(n = .N, fmi_median = median(fmi), fmi_p25 = quantile(fmi, .25), fmi_p75 = quantile(fmi, .75), fmi_max = max(fmi),
             mc_error_median = median(mc_error_share_of_se), mc_error_max = max(mc_error_share_of_se),
             n_rule_exceeded = sum(rule_exceeded), share_rule_exceeded = mean(rule_exceeded)), by = type][order(type)]
sm <- rbind(sm, pl[, .(type = factor("all", levels = c(TYPES, "all")), n = .N, fmi_median = median(fmi), fmi_p25 = quantile(fmi, .25), fmi_p75 = quantile(fmi, .75), fmi_max = max(fmi),
                       mc_error_median = median(mc_error_share_of_se), mc_error_max = max(mc_error_share_of_se), n_rule_exceeded = sum(rule_exceeded), share_rule_exceeded = mean(rule_exceeded))])
fwrite(sm, file.path(OUT, "1_04_fmi_mc_error_by_type.csv")); cat("fmi and Monte Carlo error by parameter type:\n"); print(sm, digits = 3)
cat("\nLargest Monte Carlo error (share of SE):\n"); print(pl[order(-mc_error_share_of_se)][1:8, .(label, parameter, fmi, mc_error_share_of_se, M_needed_100fmi)], digits = 3)
p1 <- ggplot(pl, aes(type, fmi)) + geom_jitter(width = 0.18, height = 0, size = 0.7, alpha = 0.45, colour = "grey35") +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.4, colour = "#B2182B") + geom_hline(yintercept = 0.3, linetype = "dashed", colour = "grey30") +
  labs(y = "fraction of missing information", caption = "red bar: median; dashed: fmi = 0.3 (30 imputations = 100 x fmi); one point per transition and parameter") + th
ggsave(file.path(OUT, "1_04_fmi_by_type.png"), p1, width = 7, height = 4.5, dpi = 200); ggsave(file.path(OUT, "1_04_fmi_by_type.pdf"), p1, width = 7, height = 4.5)

# ---- 2. source counts of imputed quantities -----------------------------------------------------------------------------------------
ts <- fread(file.path(TABLE_DIR, "transition_set.csv")); n_mod <- ts[kept == TRUE, sum(n_events)]; n_all <- ts[, sum(n_events)]
md <- unique(rd("mi_diag"), by = "m"); p2 <- unique(rd("p2_source"), by = c("m", "transition", "exit_source")); fb <- unique(rd("p1_fallback_by_state"), by = c("first_state", "m"))
p2m <- p2[, .(n = sum(n)), by = .(m, exit_source)]
stopifnot("p2_source disagrees with mi_diag" = all(dcast(p2m, m ~ exit_source, value.var = "n", fill = 0)[md, on = "m"][, p2_rule == rule & p2_draw == draw & p2_uniform == uniform]),
          "P2 sources do not add up to the events" = all(md$p2_events == n_all), "rule + draw != events of the modelled transitions" = all(md$p2_rule + md$p2_draw == n_mod))
n_plots <- fb[m == min(m), sum(n_plots)]; stopifnot(n_plots == 11286L)
ov <- rbindlist(list(
  md[, .(quantity = "P2 change times imputed (events)", mean = mean(p2_events), min = min(p2_events), max = max(p2_events))],
  md[, .(quantity = "  by the heavy-harvest rule", mean = mean(p2_rule), min = min(p2_rule), max = max(p2_rule))],
  md[, .(quantity = "  drawn from the fitted model", mean = mean(p2_draw), min = min(p2_draw), max = max(p2_draw))],
  md[, .(quantity = "  uniform in the interval (unmodelled destinations)", mean = mean(p2_uniform), min = min(p2_uniform), max = max(p2_uniform))],
  md[, .(quantity = "  rule time at the interval end", mean = mean(p2_rule_at_end), min = min(p2_rule_at_end), max = max(p2_rule_at_end))],
  md[, .(quantity = "P1 plots with fallback entry (W/2)", mean = mean(p1_fallback), min = min(p1_fallback), max = max(p1_fallback))]))
ov[, `:=`(share_of_base = mean / fifelse(startsWith(quantity, "P1"), n_plots, md$p2_events[1]), n_imputations = nrow(md))]
fwrite(ov, file.path(OUT, "1_04_imputed_sources_overall.csv")); cat("\nImputed quantities per imputation (", nrow(md), " imputations):\n", sep = ""); print(ov, digits = 4)
p2o <- p2[, .(n = sum(n)), by = .(m, origin = sub("->.*", "", transition), exit_source)][, .(n = mean(n)), by = .(origin, exit_source)]
p2w <- dcast(p2o, origin ~ exit_source, value.var = "n", fill = 0); setnames(p2w, c("draw", "rule", "uniform"), c("p2_draw_mean", "p2_rule_mean", "p2_uniform_mean"), skip_absent = TRUE)
fbo <- fb[, .(n_plots = n_plots[1], p1_fallback_share_mean = mean(share), p1_fallback_share_min = min(share), p1_fallback_share_max = max(share)), by = .(origin = first_state)]
by_o <- merge(fbo, p2w, by = "origin", all = TRUE)[order(-p1_fallback_share_mean)]
fwrite(by_o, file.path(OUT, "1_04_imputed_sources_by_origin.csv")); cat("\nBy origin state:\n"); print(by_o, digits = 3)

# ---- 3. pooled estimates vs stage-1 midpoint fits -----------------------------------------------------------------------------------
s1 <- as.data.table(readRDS(file.path(FIT_DIR, "stage1.rds"))$tidy)[, .(label, parameter, est_midpoint = est, fit_error)]
x <- merge(pl[, .(k, label, parameter, type, pooled_est, se)], s1, by = c("label", "parameter"), all = TRUE)
stopifnot("stage-1 rows do not match the pooled rows" = nrow(x) == 987L, !anyNA(x$pooled_est), !anyNA(x$fit_error))
cat("\nStage-1 rows with fit error / NA estimate (dropped from the comparison):", x[fit_error == TRUE | is.na(est_midpoint), .N], "\n")
x <- x[!(fit_error == TRUE | is.na(est_midpoint))][, shift_se := (est_midpoint - pooled_est) / se]
fwrite(x[order(k, type, parameter)], file.path(OUT, "1_04_midpoint_vs_pooled.csv"))
ms <- x[, .(n = .N, median_signed = median(shift_se), median_abs = median(abs(shift_se)), p95_abs = quantile(abs(shift_se), .95), max_abs = max(abs(shift_se)),
            n_gt_0.5se = sum(abs(shift_se) > .5), n_gt_1se = sum(abs(shift_se) > 1)), by = type][order(type)]
ms <- rbind(ms, x[, .(type = factor("all", levels = c(TYPES, "all")), n = .N, median_signed = median(shift_se), median_abs = median(abs(shift_se)), p95_abs = quantile(abs(shift_se), .95),
                      max_abs = max(abs(shift_se)), n_gt_0.5se = sum(abs(shift_se) > .5), n_gt_1se = sum(abs(shift_se) > 1))])
fwrite(ms, file.path(OUT, "1_04_midpoint_shift_by_type.csv")); cat("\nMidpoint minus pooled estimate, in pooled-SE units:\n"); print(ms, digits = 3)
cat("\nLargest shifts:\n"); print(x[order(-abs(shift_se))][1:10, .(label, parameter, est_midpoint, pooled_est, se, shift_se)], digits = 3)
lim <- as.numeric(quantile(abs(x$shift_se), .99))
p2f <- ggplot(x, aes(type, pmax(pmin(shift_se, lim), -lim))) + geom_hline(yintercept = 0, colour = "grey30") +
  geom_jitter(width = 0.18, height = 0, size = 0.7, alpha = 0.45, colour = "grey35") + stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.4, colour = "#B2182B") +
  labs(y = "midpoint imputation minus pooled estimate (SE)", caption = sprintf("red bar: median; values beyond +/- %.1f SE (99th percentile of |shift|) drawn at the edge", lim)) + th
ggsave(file.path(OUT, "1_04_midpoint_shift_by_type.png"), p2f, width = 7, height = 4.5, dpi = 200); ggsave(file.path(OUT, "1_04_midpoint_shift_by_type.pdf"), p2f, width = 7, height = 4.5)
cat("\nWrote 1_04_* to ", OUT, "\n", sep = "")
