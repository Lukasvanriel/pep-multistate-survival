# ==============================================================================
# 1_01_convergence.R -- Chapter 2 analysis, section 1 (Model assumptions), row 1: convergence, failed fits.
# Run from the project root:  Rscript R/analysis/1_01_convergence.R
#
# Question: are the fits valid? Reports, per transition, how many candidate fits (imputation draws) failed the validity screen of
# R/08_final_pool.R (error/NA; alpha-SD ratio < 0.1; |z_MAP| > 3 for alpha or intercept), how many replacements were needed, and the
# diagnostics kept next to the screen (INLA mode.status, "Failed to factorize Q" warnings, cap diagnostic, sampled/INLA SD ratio).
# Choices (Lukas, 2026-11-17): failure rate (a) over imputations m = 1-30 and (b) over all candidates; both also for the transitions with
#   at least one failed fit; table incl. cap diagnostic and covariance SD ratio; black_spruce->regen: estimates of valid vs rejected fits
#   side by side; 90-row table plus summary tables. No figure.
# Inputs (read-only): data-output/<RUN_TAG>/fits/{mi_raw,mi_raw_redraw}_<RUN_TAG>.csv, results/{fit_validity,cap_check,cov_check}_<RUN_TAG>.csv,
#   data/tables/<RUN_TAG>/transition_set.csv.
# Check: the screen is re-derived from the raw fits and must equal the stored reason / valid / used of fit_validity (stops otherwise).
# Outputs: data-output/<RUN_TAG>/analysis/1_assumptions/1_01_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "config.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "1_assumptions"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200); M_MI <- 30L; TARGET <- 30L; RATIO_MIN <- 0.1; Z_MAP_MAX <- 3   # as R/08_final_pool.R

raw <- rbind(fread(file.path(FIT_DIR, sprintf("mi_raw_%s.csv", RUN_TAG))), fread(file.path(FIT_DIR, sprintf("mi_raw_redraw_%s.csv", RUN_TAG))))
fv  <- fread(file.path(RESULTS_DIR, sprintf("fit_validity_%s.csv", RUN_TAG)))
cap <- fread(file.path(RESULTS_DIR, sprintf("cap_check_%s.csv", RUN_TAG)))
cov <- fread(file.path(RESULTS_DIR, sprintf("cov_check_%s.csv", RUN_TAG)))
ts  <- fread(file.path(TABLE_DIR, "transition_set.csv"))[kept == TRUE, .(label = paste0(from, "->", to), n_events)]
stopifnot(!anyDuplicated(raw[, .(k, m, parameter)]))

# ---- 1. re-derive the screen from the raw fits; must equal the stored one ---------------------------------------------------------
a <- raw[parameter == "alpha", .(k, label, m, alpha = est, a_sd = sd, n_events, fit_error, z_map_alpha, z_map_intercept, mode_status, log_warn)]
i <- raw[parameter == "(Intercept)", .(k, m, icpt = est)]
x <- merge(a, i, by = c("k", "m"), all.x = TRUE); x[, ratio := a_sd / (0.78 * alpha / sqrt(n_events))]
x[, reason := fifelse(fit_error %in% TRUE | is.na(alpha) | is.na(a_sd) | is.na(icpt), "error/NA",
              fifelse(ratio < RATIO_MIN, "alpha_sd_ratio",
              fifelse(is.na(z_map_alpha) | is.na(z_map_intercept) | abs(z_map_alpha) > Z_MAP_MAX | abs(z_map_intercept) > Z_MAP_MAX, "z_map", "ok")))]
x[, valid := reason == "ok"][order(k, m), rank_valid := ifelse(valid, cumsum(valid), NA_integer_), by = k]; x[, used := valid & rank_valid <= TARGET]
chk <- merge(x[, .(k, m, reason, valid, used)], fv[, .(k, m, reason_f = reason, valid_f = valid, used_f = used)], by = c("k", "m"), all = TRUE)
stopifnot("fit_validity and raw fits differ in (k, m)" = nrow(chk) == nrow(x), !anyNA(chk$reason), !anyNA(chk$reason_f),
          "re-derived screen differs from fit_validity" = all(chk$reason == chk$reason_f & chk$valid == chk$valid_f & chk$used == chk$used_f),
          "not 30 used per transition" = all(x[used == TRUE, .N, by = k]$N == TARGET), uniqueN(x$k) == 90L)
cat("Screen re-derived from raw fits equals fit_validity: ", nrow(x), " fits, ", uniqueN(x$k), " transitions.\n", sep = "")
x[, factorize := grepl("Failed to factorize Q", log_warn, fixed = TRUE)]
x[, in30 := m <= M_MI]

# ---- 2. per-transition table ---------------------------------------------------------------------------------------------------
tab <- x[, .(candidates = .N, fits_m1_30 = sum(in30), invalid_m1_30 = sum(in30 & !valid), invalid_all = sum(!valid),
             inv_alpha_sd_ratio = sum(reason == "alpha_sd_ratio"), inv_z_map = sum(reason == "z_map"), inv_error_NA = sum(reason == "error/NA"),
             n_used = sum(used), n_replacement_used = sum(used & m > M_MI), max_m_used = max(m[used]),
             used_mode_status_not0 = sum(used & !(mode_status %in% 0)), used_factorize_warning = sum(used & factorize)), by = .(k, label)]
tab[, `:=`(fail_rate_m1_30 = invalid_m1_30 / fits_m1_30, fail_rate_all = invalid_all / candidates)]
tab <- merge(tab, ts, by = "label", all.x = TRUE)
tab <- merge(tab, cap[, .(label, share_used_maxH_map_gt_cap = share_maxH_map_gt_cap, share_used_maxH_inla_gt_cap = share_maxH_inla_gt_cap, median_maxH_map, median_z_map_max)], by = "label", all.x = TRUE)
cv <- cov[, .(sd_ratio_min = min(ratio_sampled_to_inla), sd_ratio_max = max(ratio_sampled_to_inla)), by = .(label, par = fifelse(parameter == "alpha", "alpha", "betas"))]
cv_a <- cv[par == "alpha", .(label, alpha_sd_ratio_min = sd_ratio_min, alpha_sd_ratio_max = sd_ratio_max)]
cv_b <- cv[par == "betas", .(label, beta_sd_ratio_min = sd_ratio_min, beta_sd_ratio_max = sd_ratio_max)]
n_out <- cov[parameter == "alpha", .(alpha_sd_ratio_outside_0.8_1.25 = sum(ratio_sampled_to_inla < 0.8 | ratio_sampled_to_inla > 1.25)), by = label]
tab <- Reduce(function(p, q) merge(p, q, by = "label", all.x = TRUE), list(tab, cv_a, cv_b, n_out))[order(k)]
stopifnot(nrow(tab) == 90L, !anyNA(tab$n_events), !anyNA(tab$share_used_maxH_map_gt_cap), !anyNA(tab$alpha_sd_ratio_min))
fwrite(tab, file.path(OUT, "1_01_fits_by_transition.csv"))

# ---- 3. summary tables ---------------------------------------------------------------------------------------------------------
smry <- function(sel, lab) data.table(set = lab, transitions = sel[, .N], fits_m1_30 = sum(sel$fits_m1_30), invalid_m1_30 = sum(sel$invalid_m1_30),
  rate_m1_30 = sum(sel$invalid_m1_30) / sum(sel$fits_m1_30), candidates = sum(sel$candidates), invalid_all = sum(sel$invalid_all), rate_all = sum(sel$invalid_all) / sum(sel$candidates),
  alpha_sd_ratio = sum(sel$inv_alpha_sd_ratio), z_map = sum(sel$inv_z_map), error_NA = sum(sel$inv_error_NA))
S <- rbind(smry(tab, "all 90 transitions"),
           smry(tab[invalid_m1_30 > 0], "transitions with >= 1 failed fit in m = 1-30"),
           smry(tab[invalid_all > 0], "transitions with >= 1 failed fit among all candidates"),
           smry(tab[label != "black_spruce->regen"], "all except black_spruce->regen"),
           smry(tab[invalid_all > 0 & label != "black_spruce->regen"], "transitions with >= 1 failed fit, except black_spruce->regen"))
fwrite(S, file.path(OUT, "1_01_summary_failure_rates.csv"))
S2 <- rbind(data.table(item = c("transitions needing replacement fits (used fit with m > 30)", "used fits that are replacements", "used fits with INLA mode.status != 0",
                                "used fits with a 'Failed to factorize Q' warning", "used fits with sampled/INLA alpha SD ratio outside 0.8-1.25"),
                       value = c(tab[n_replacement_used > 0, .N], tab[, sum(n_replacement_used)], tab[, sum(used_mode_status_not0)], tab[, sum(used_factorize_warning)], tab[, sum(alpha_sd_ratio_outside_0.8_1.25)])),
            data.table(item = c("transitions with >= 1 used fit whose max cumulative hazard (MAP) exceeds the INLA cap 22.85", "of these: used fits above the cap"),
                       value = c(tab[share_used_maxH_map_gt_cap > 0, .N], tab[, round(sum(share_used_maxH_map_gt_cap * n_used))])))
fwrite(S2, file.path(OUT, "1_01_summary_other.csv"))
cat("\nFailure rates:\n"); print(S); cat("\nOther counts:\n"); print(S2)
cat("\nTransitions with failed fits (all candidates):\n"); print(tab[invalid_all > 0, .(label, n_events, candidates, invalid_m1_30, invalid_all, inv_alpha_sd_ratio, inv_z_map, inv_error_NA, n_replacement_used, max_m_used)][order(-invalid_all)])

# ---- 4. black_spruce->regen: estimates of valid (= used) vs rejected fits -------------------------------------------------------
KB <- x[label == "black_spruce->regen", k]; stopifnot(length(unique(KB)) == 1L)
g <- x[k == KB[1], .(m, grp = fifelse(valid, "valid (used)", paste0("rejected: ", reason)))]
b <- merge(raw[k == KB[1], .(m, parameter, est, sd)], g, by = "m")
cmp <- b[!is.na(est), .(n_fits = .N, median = median(est), p25 = quantile(est, .25), p75 = quantile(est, .75), min = min(est), max = max(est), median_sd = median(sd, na.rm = TRUE)), by = .(parameter, group = grp)]
cmp[, parameter := factor(parameter, levels = unique(raw$parameter))]; setorder(cmp, parameter, group)
fwrite(cmp, file.path(OUT, "1_01_black_spruce_regen_valid_vs_rejected.csv"))
cat("\nblack_spruce->regen, groups:\n"); print(g[, .N, by = grp])
print(cmp[parameter %in% c("alpha", "(Intercept)", "z_gdd_3", "z_cmi_gs", "z_soil_pc1")], digits = 3)
cat("\nWrote 1_01_* to ", OUT, "\n", sep = "")
