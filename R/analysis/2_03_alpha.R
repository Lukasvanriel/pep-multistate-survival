# ==============================================================================
# 2_03_alpha.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 3: alpha and the test of alpha = 1.
# Run from the project root:  Rscript R/analysis/2_03_alpha.R
#
# Question: do rates depend on time in state (memory)? Weibull h(t) ~ t^(alpha - 1); alpha = 1 is a constant hazard (Markov), nested in the Weibull.
# Choices (Lukas, 18 Nov 2026): (1) per route: pooled alpha with the 95% CI of the old alpha_report (log-alpha scale, back-transformed, t interval with the
#   Barnard-Rubin df of pooled_final_final.csv), test of alpha = 1 = t test of log alpha = 0 with the same df (two-sided p; "CI excludes 1" = p < 0.05);
#   (2) multiplicity over the 90 routes: raw p and the count of routes with the CI excluding 1, plus a Benjamini-Hochberg adjustment (q < 0.05 flag);
#   (3) group summaries as in rows 2_01 / 2_02: median alpha over the group's routes, computed in every one of the 2,000 joint draws (same seed, same draws as
#   2_01 / 2_02, alpha <= 0 redrawn), 95% interval over the draws, groupings = all routes, origin thermal group, origin shade-tolerance group (other_temperate
#   has none), type of move; plus the tolerance-group results of R/12 block E1 (random-effects meta-regression of log alpha; "all" and "robust" subsets) read from
#   synthesis_final.csv, not recomputed; (4) figures: heatmap of the 90 alphas (bold = CI excludes 1), per-route CI forest, group forest, tables;
#   (5) the 5 routes with the INLA cap flag (alpha_report) marked with a triangle and listed in the table.
# Checks (script stops otherwise): 90 routes; point alpha of the draws = pooled alpha = alpha_report (1e-9); the old CI is reproduced from log_est, log_se, df_br
#   (1e-9); "CI excludes 1" equals p < 0.05 for all 90; type of move = alpha_report class; 5 cap-flagged routes; the E1 rows exist (4 groups x 2 subsets).
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_03_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

# ---- inputs and checks ----------------------------------------------------------------------------------------------------------------------------------
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); lbs <- m$modelled; stopifnot(length(lbs) == 90L)
AL <- baseline_draws(m, t = 10)$AL                       # 90 x (1 + N_DRAW); column 1 = pooled point estimate
pooled <- fread(file.path(RESULTS_DIR, sprintf("pooled_%s_final.csv", RUN_TAG)))[parameter == "alpha"]; pa <- pooled[match(lbs, label)]
ar <- fread(file.path(RESULTS_DIR, sprintf("alpha_report_%s.csv", RUN_TAG))); ap <- ar[match(lbs, label)]
stopifnot(!anyNA(pa$label), !anyNA(ap$label), max(abs(AL[, 1] - pa$pooled_est)) < 1e-9, max(abs(pa$pooled_est - ap$alpha)) < 1e-9)
tcrit <- qt(0.975, pa$df_br); lo <- exp(pa$log_est - tcrit * pa$log_se); hi <- exp(pa$log_est + tcrit * pa$log_se)
stopifnot(max(abs(lo - ap$alpha_ci_lo_log)) < 1e-9, max(abs(hi - ap$alpha_ci_hi_log)) < 1e-9)
tstat <- pa$log_est / pa$log_se; pval <- 2 * pt(-abs(tstat), pa$df_br); qval <- p.adjust(pval, "BH")
stopifnot(all((lo > 1 | hi < 1) == (pval < 0.05)))

tr <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
tr[, move := fcase(from == "regen", "out of regen", to == "regen", "into regen", default = "between states")]
stopifnot(all(tr$move == c("out of regen", "into regen", "between states")[match(ap$class, c("regen_exit", "to_regen", "between"))]))
tr[, `:=`(thermal = GRP[from], tolerance = TOL_GROUP[from], events = ap$events, alpha = pa$pooled_est, alpha_se = pa$se, alpha_from_log = pa$est_from_log, ci_lo = lo, ci_hi = hi,
          log_alpha_se = pa$log_se, df_br = pa$df_br, fmi = pa$fmi, t = tstat, p = pval, q_BH = qval,
          excludes_1 = pval < 0.05, excludes_1_BH = qval < 0.05, direction = fifelse(pval < 0.05, fifelse(pa$pooled_est > 1, "above 1", "below 1"), "not different from 1"),
          cap_flag = ap$cap_flag, share_maxH_inla_gt_cap = ap$share_maxH_inla_gt_cap, share_maxH_map_gt_cap = ap$share_maxH_map_gt_cap)]
stopifnot(tr[cap_flag == TRUE, .N] == 5L)
fwrite(tr[order(match(from, ORDER), match(to, ORDER))], file.path(OUT, "2_03_alpha_by_transition.csv"))

# ---- group summaries (median alpha of the group's routes, per draw) ----------------------------------------------------------------------------------------
grp <- rbindlist(list(tr[, .(grouping = "all routes", group = "all routes", label)], tr[, .(grouping = "origin thermal group", group = thermal, label)],
                      tr[!is.na(tolerance), .(grouping = "origin shade tolerance", group = tolerance, label)], tr[, .(grouping = "type of move", group = move, label)]))
stopifnot(grp[grouping == "origin shade tolerance", .N] == 80L)
gs <- grp[, { v <- apply(AL[label, , drop = FALSE], 2, median); i <- match(label, tr$label)
  .(n_routes = .N, n_ci_excludes_1 = sum(tr$excludes_1[i]), n_BH_q05 = sum(tr$excludes_1_BH[i]), n_above_1 = sum(tr$alpha[i] > 1), alpha_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975),
    median_of_draws = median(v[-1]))}, by = .(grouping, group)]
gs[, grouping := factor(grouping, levels = c("all routes", "origin thermal group", "origin shade tolerance", "type of move"))]; setorder(gs, grouping, -alpha_median_of_routes)
fwrite(gs, file.path(OUT, "2_03_alpha_by_group.csv"))

# ---- E1 (R/12): alpha by shade-tolerance group, read from synthesis_final.csv ---------------------------------------------------------------------------------
sy <- fread(file.path(RESULTS_DIR, sprintf("synthesis_%s.csv", RUN_TAG)))
e1m <- sy[model == "E1_logalpha_tolgroup_means"]; e1d <- sy[model == "E1_logalpha_tolgroup_diff"]
stopifnot(nrow(e1m) == 8L, setequal(e1m$subset, c("all", "robust")), nrow(e1d) >= 8L)
e1 <- rbind(e1m[, .(model = "group means (alpha)", subset, term = sub("^tol_group", "", term), k, alpha = ratio, lo = ratio_lo, hi = ratio_hi, p, QM, QMp)],
            e1d[term != "intrcpt", .(model = "difference to intolerant (ratio of alpha)", subset, term = sub("^tol_group", "", term), k, alpha = ratio, lo = ratio_lo, hi = ratio_hi, p, QM, QMp)])
e1[, QM_tests := fifelse(model == "group means (alpha)", "all group alphas = 1", "any difference between the groups")]
fwrite(e1, file.path(OUT, "2_03_E1_tolerance_groups.csv"))

# ---- figures ------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
# heatmap
g <- merge(CJ(from = ORDER, to = ORDER)[from != to], tr[, .(from, to, alpha, excludes_1, cap_flag)], by = c("from", "to"), all.x = TRUE)
g[, `:=`(status = fifelse(is.na(alpha), "notmod", "value"), v = log(alpha), txt = sprintf("%.2f", alpha), from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER))]
cap <- max(quantile(abs(g$v), 0.98, na.rm = TRUE), log(1.5)); g[, txtcol := fifelse(status == "value" & abs(v) / cap > 0.65, "white", "black")]
ph <- ggplot(g, aes(to, from)) + geom_tile(data = g[status == "notmod"], fill = "grey92", colour = "white") + geom_tile(data = g[status == "value"], aes(fill = v), colour = "white") +
  geom_text(data = g[status == "value"], aes(label = txt, colour = txtcol, fontface = ifelse(excludes_1, "bold", "plain")), size = 2.1) + scale_colour_identity() +
  geom_text(data = g[cap_flag %in% TRUE], label = "▲", size = 1.6, colour = "black", nudge_x = 0.36, nudge_y = 0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish, breaks = log(c(0.5, 0.75, 1, 1.5, 2, 3)),
                       labels = function(x) sprintf("%.2f", exp(x)), name = "α\n(log scale)") +
  scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() +
  labs(x = "destination", y = "origin", title = "Weibull shape α by route", subtitle = "red: hazard rises with time in state, blue: falls; bold = 95% CI excludes 1; ▲ = INLA cap flag; grey = not modelled") +
  theme(axis.text.x = element_text(angle = 45, hjust = 0), panel.grid = element_blank())
save_fig(ph, "2_03_alpha_heatmap", 7.5, 7)
# per-route forest
d <- copy(tr)[, key := paste(from, to, sep = "|")]; d[, from_f := factor(from, levels = ORDER)]; setorder(d, from_f, alpha); d[, key := factor(key, levels = rev(key))]
pr <- ggplot(d, aes(alpha, key)) + geom_vline(xintercept = 1, linetype = 2) + geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0, colour = "grey60", orientation = "y") +
  geom_point(aes(shape = cap_flag, colour = excludes_1), size = 1.6) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c(`FALSE` = "no", `TRUE` = "yes"), name = "INLA cap flag") +
  scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "black"), labels = c(`FALSE` = "no", `TRUE` = "yes"), name = "95% CI excludes 1") +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) + scale_y_discrete(labels = setNames(sprintf("%s (%d)", lab(d$to), d$events), as.character(d$key))) +
  facet_grid(from_f ~ ., scales = "free_y", space = "free_y", labeller = as_labeller(lab), switch = "y") +
  labs(x = "Weibull shape α (log scale)", y = "destination (events)", title = "Weibull shape α by route", subtitle = "α > 1: hazard rises with time in state; 95% CI") +
  theme(strip.text.y.left = element_text(angle = 0), strip.placement = "outside", panel.spacing = unit(1, "pt"), axis.text.y = element_text(size = 6))
save_fig(pr, "2_03_alpha_forest_routes", 7, 13)
# group forest
fd <- copy(gs)[, ylab := sprintf("%s (%d)", lab(group), n_routes)][, key := factor(paste(grouping, ylab, sep = "|"), levels = rev(paste(grouping, ylab, sep = "|")))]
pf <- ggplot(fd, aes(alpha_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.35, linewidth = 0.5) +
  scale_x_log10(breaks = c(0.75, 1, 1.25, 1.5, 2)) + scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) + facet_grid(grouping ~ ., scales = "free_y", space = "free_y") +
  labs(x = "median α of the group's routes (log scale)", y = NULL, title = "Weibull shape α by group", subtitle = "median over the routes of the group, 95% interval over the draws; routes per group in brackets") +
  theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(pf, "2_03_alpha_forest_groups", 7, 5)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------
cat(sprintf("\n90 routes; alpha point: min %.2f, median %.2f, max %.2f; above 1: %d, below 1: %d\n", min(tr$alpha), median(tr$alpha), max(tr$alpha), sum(tr$alpha > 1), sum(tr$alpha < 1)))
cat(sprintf("95%% CI excludes 1: %d (above 1: %d, below 1: %d); BH q < 0.05: %d; df_br range %.1f-%.0f\n", sum(tr$excludes_1), sum(tr$direction == "above 1"), sum(tr$direction == "below 1"), sum(tr$excludes_1_BH), min(tr$df_br), max(tr$df_br)))
cat("cap-flagged:", paste(tr[cap_flag == TRUE, sprintf("%s (alpha %.2f, p %.1e)", label, alpha, p)], collapse = "; "), "\n")
print(gs, digits = 3); print(e1[model == "group means (alpha)"], digits = 3); print(e1[model != "group means (alpha)", .(subset, term, alpha, lo, hi, p, QMp)], digits = 3)
