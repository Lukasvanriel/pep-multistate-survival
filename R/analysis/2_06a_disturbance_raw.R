# ==============================================================================
# 2_06a_disturbance_raw.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 6a: the raw disturbance parameters beta_d and c_d.
# Run from the project root:  Rscript R/analysis/2_06a_disturbance_raw.R
#
# Model (R/covariate_spec.R): eta = intercept + climate terms + sum_d [ beta_d * flag_d + beta_GDDxd * z_GDD * flag_d + c_d * flag_d * log(TSD + 1) ].
#   beta_d (columns fire_f, pest_f, harv_light, harv_heavy) = effect of the disturbance at TSD = 0 and mean GDD (log hazard ratio against undisturbed);
#   c_d (tsd_fire, tsd_pest, tsd_harv_light, tsd_harv_heavy) = change of that log effect per unit of log(TSD in years + 1). TSD in years: no time conversion.
#   exp(beta_d) is NOT "the disturbance effect": it is the starting point at TSD = 0 (mostly outside the data) and is estimated opposite to c_d; the effect at observed
#   times is row 6b.
# Choices (Lukas, 18 Nov 2026): (1) exp(beta_d) and exp(c_d) per route and disturbance type, pooled 95% CI; (2) t test of each parameter = 0 with its Barnard-Rubin
#   df, raw p, Benjamini-Hochberg within each parameter x disturbance type; (3) groups for each disturbance type and parameter: all routes, origin thermal group,
#   origin tolerance group (other_temperate none), type of move, thermal group pair, tolerance group pair -- every cell shown with its number of routes;
#   (4) group summary = median log parameter over the group's routes in every one of the 2,000 joint draws (same seed and draws as rows 2_01 - 2_05, alpha <= 0
#   redrawn), shown as a multiplier, 95% interval over the draws; (5) all routes that carry the term (already filtered by the fits), no flags; (6) figures: 4-panel
#   heatmaps of exp(beta_d) and exp(c_d), forests of group medians, group-pair forests, tables.
# Checks (script stops otherwise): 14 / 28 / 69 / 69 routes with beta_d and 14 / 28 / 69 / 68 with c_d; draw point estimate = pooled estimate (1e-9); old rows <d>_tsd_coef
#   have the same estimate (1e-9) and an SE within 5% of pooled_final (SE / df taken from pooled_final for both parameters; difference printed); the main-term-only route (heavy harvest, A6) is the one without c_d.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_06a_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
DT <- c(fire = "fire", pest = "pest", harv_light = "light harvest", harv_heavy = "heavy harvest")
PN <- list(beta = c(fire = "fire_f", pest = "pest_f", harv_light = "harv_light", harv_heavy = "harv_heavy"),
           c = c(fire = "tsd_fire", pest = "tsd_pest", harv_light = "tsd_harv_light", harv_heavy = "tsd_harv_heavy"))
PL <- c(beta = "exp(β): effect at the moment of disturbance", c = "exp(c): change per unit of log(time since disturbance + 1)")
NEXP <- list(beta = c(fire = 14L, pest = 28L, harv_light = 69L, harv_heavy = 69L), c = c(fire = 14L, pest = 28L, harv_light = 69L, harv_heavy = 68L))

m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); lbs <- m$modelled; stopifnot(length(lbs) == 90L)
pooled <- m$pooled
tr0 <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
tr0[, `:=`(class = CLSMAP[label], move = fcase(from == "regen", "out of regen", to == "regen", "into regen", default = "between states"),
           thermal = GRP[from], thermal_to = GRP[to], tolerance = TOL_GROUP[from], tolerance_to = TOL_GROUP[to])]
hrf <- fread(file.path(RESULTS_DIR, sprintf("hazard_ratios_%s.csv", RUN_TAG)))

LB <- list(); TR <- list()
for (par in names(PN)) for (d in names(DT)) {
  pn <- PN[[par]][[d]]; pp <- pooled[parameter == pn]; stopifnot(nrow(pp) == NEXP[[par]][[d]], all(pp$label %in% lbs))
  B <- matrix(NA_real_, length(lbs), 1 + N_DRAW, dimnames = list(lbs, NULL))
  for (lb in pp$label) B[lb, ] <- m$PAR[[lb]][, pn]
  stopifnot(max(abs(B[pp$label, 1] - pp$pooled_est)) < 1e-9)
  tc <- qt(0.975, pp$df_br); p <- 2 * pt(-abs(pp$pooled_est / pp$se), pp$df_br)
  if (par == "c") { h <- hrf[contrast == paste0(d, "_tsd_coef")][match(pp$label, label)]; stopifnot(!anyNA(h$label), max(abs(pp$pooled_est - h$log_hr)) < 1e-9)
    # SE / df of pooled_final (source of the draws) vs the old 09 rows: same estimates, Rubin variance recomputed in 09 (diagnosed 18 Nov: 0.2-0.5% differences)
    rel <- abs(pp$se / h$se - 1); stopifnot(max(rel) < 0.05); p_old <- 2 * pt(-abs(h$log_hr / h$se), h$df)
    cat(sprintf("%s c: SE pooled_final vs 09 rows: max relative difference %.2f%%; routes whose 'CI excludes 1' differs: %d\n", d, 100 * max(rel), sum((p < 0.05) != (p_old < 0.05)))) }
  t1 <- tr0[match(pp$label, label)][, `:=`(disturbance = DT[[d]], parameter = par, est = pp$pooled_est, se = pp$se, df = pp$df_br, mult = exp(pp$pooled_est),
        ci_lo = exp(pp$pooled_est - tc * pp$se), ci_hi = exp(pp$pooled_est + tc * pp$se), p = p, q_BH = p.adjust(p, "BH"))]
  t1[, `:=`(excludes_1 = p < 0.05, excludes_1_BH = q_BH < 0.05, direction = fifelse(p >= 0.05, "unclear", fifelse(est > 0, "above 1", "below 1")))]
  LB[[paste(par, d)]] <- B; TR[[paste(par, d)]] <- t1 }
stopifnot(setequal(setdiff(pooled[parameter == "harv_heavy", label], pooled[parameter == "tsd_harv_heavy", label]), hrf[contrast == "harv_heavy_vs_none", label]))
tr <- rbindlist(TR); tr[, `:=`(disturbance = factor(disturbance, levels = DT), parameter = factor(parameter, levels = c("beta", "c")))]
fwrite(tr[order(parameter, disturbance, match(from, ORDER), match(to, ORDER)), .(parameter, disturbance, label, class, from, to, move, thermal, tolerance, mult, ci_lo, ci_hi, est, se, df, p, q_BH, excludes_1, excludes_1_BH, direction)],
       file.path(OUT, "2_06a_raw_by_transition.csv"))

# ---- groups -------------------------------------------------------------------------------------------------------------------------------------------------
dd <- list(tr0[, .(grouping = "all routes", group = "all routes", label)], tr0[, .(grouping = "origin thermal group", group = thermal, label)],
           tr0[!is.na(tolerance), .(grouping = "origin shade tolerance", group = tolerance, label)], tr0[, .(grouping = "type of move", group = move, label)],
           tr0[, .(grouping = "thermal group pair", group = paste(thermal, "to", thermal_to), label)],
           tr0[!is.na(tolerance) & !is.na(tolerance_to), .(grouping = "tolerance group pair", group = paste(tolerance, "to", tolerance_to), label)])
grp <- rbindlist(dd); GL <- c("all routes", "origin thermal group", "origin shade tolerance", "type of move", "thermal group pair", "tolerance group pair")
gs <- rbindlist(lapply(names(TR), function(k) { B <- LB[[k]]; t1 <- TR[[k]]
  grp[, { l <- label[!is.na(B[label, 1])]; if (!length(l)) NULL else { v <- exp(apply(B[l, , drop = FALSE], 2, median)); i <- match(l, t1$label)
    .(n_routes = length(l), n_class_B = sum(CLSMAP[l] == "B"), n_class_C = sum(CLSMAP[l] == "C"), n_above_1 = sum(t1$direction[i] == "above 1"), n_below_1 = sum(t1$direction[i] == "below 1"), n_unclear = sum(t1$direction[i] == "unclear"),
      n_BH_above = sum(t1$excludes_1_BH[i] & t1$est[i] > 0), n_BH_below = sum(t1$excludes_1_BH[i] & t1$est[i] < 0),
      mult_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975), median_of_draws = median(v[-1]))} }, by = .(grouping, group)][, `:=`(parameter = t1$parameter[1], disturbance = t1$disturbance[1])] }))
gs[, `:=`(grouping = factor(grouping, levels = GL), parameter = factor(parameter, levels = c("beta", "c")), disturbance = factor(disturbance, levels = DT))]
setcolorder(gs, c("parameter", "disturbance", "grouping", "group")); setorder(gs, parameter, disturbance, grouping, group)
gs[, class_composition := cc_text(n_class_B, n_class_C, n_routes)]; fwrite(gs, file.path(OUT, "2_06a_raw_by_group.csv"))

# ---- figures -------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
fmt <- function(x) fifelse(x >= 100, sprintf("%.0f", x), fifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x)))
heat <- function(par, title, sub) {
  t1 <- tr[parameter == par]; g <- CJ(from = ORDER, to = ORDER, disturbance = factor(DT, levels = DT))[from != to]
  g <- merge(g, t1[, .(from, to, disturbance, mult, excludes_1)], by = c("from", "to", "disturbance"), all.x = TRUE)
  g <- merge(g, unique(tr0[, .(from, to)])[, ok := TRUE], by = c("from", "to"), all.x = TRUE)
  g[, `:=`(status = fcase(is.na(ok), "notmod", is.na(mult), "noterm", default = "value"), v = log(mult), from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER))]
  CAPS <- c(2, 3, 4, 5, 10, 20, 50, 100, 200, 500); cap_hr <- CAPS[which(CAPS >= exp(quantile(abs(g$v), 0.95, na.rm = TRUE)))[1]]; cap <- log(cap_hr); g[, txtcol := fifelse(status == "value" & abs(v) / cap > 0.65, "white", "black")]
  ggplot(g, aes(to, from)) + geom_tile(data = g[status != "value"], fill = "grey92", colour = "white") + geom_tile(data = g[status == "value"], aes(fill = v), colour = "white") +
    geom_text(data = g[status == "value"], aes(label = fmt(mult), colour = txtcol, fontface = ifelse(excludes_1, "bold", "plain")), size = 1.9) + scale_colour_identity() + corner_cls(g[status == "value"]) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish,
                         breaks = log(c(1 / cap_hr, 1 / sqrt(cap_hr), 1, sqrt(cap_hr), cap_hr)), labels = function(x) sprintf("%g", signif(exp(x), 2)), name = "multiplier\n(log scale)") +
    scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() + facet_wrap(~ disturbance, nrow = 2) +
    labs(x = "destination", y = "origin", title = title, subtitle = sprintf("%s; bold = 95%% CI excludes 1; grey = not modelled or no term for this disturbance; colour capped at %g and %g", sub, 1 / cap_hr, cap_hr)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 6), axis.text.y = element_text(size = 6), panel.grid = element_blank()) }
save_fig(heat("beta", "Disturbance effect at the moment of disturbance (exp β)", "hazard multiplier at time since disturbance 0 and mean GDD, against undisturbed"), "2_06a_beta_heatmap", 14, 13)
save_fig(heat("c", "Change of the disturbance effect with time since disturbance (exp c)", "multiplier per unit of log(time since disturbance + 1); below 1: the hazard falls with time since disturbance"), "2_06a_c_heatmap", 14, 13)
fore <- function(par, title) { fd <- gs[parameter == par & grouping %in% GL[1:4]]; fd[, key := factor(group, levels = rev(unique(c("all routes", "boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant", "out of regen", "into regen", "between states"))))]
  fd[, grouping := factor(grouping, levels = GL[1:4])]; fd <- fd[!is.na(key)]
  ggplot(fd, aes(mult_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) +
    geom_text(aes(x = hi, label = paste0("n=", n_routes, cc_sfx(n_class_B, n_class_C))), hjust = -0.2, size = 2.2, colour = "grey30") + scale_x_log10(expand = expansion(mult = c(0.05, 0.3))) + scale_y_discrete(labels = lab) + facet_grid(grouping ~ disturbance, scales = "free", space = "free_y") +
    labs(x = "median multiplier of the group's routes (log scale)", y = NULL, title = title, subtitle = "median over the routes of the group, 95% interval over the draws; n = routes in the group") +
    theme(strip.text.y = element_text(angle = 0, hjust = 0)) }
save_fig(fore("beta", "Disturbance effect at the moment of disturbance (exp β), by group"), "2_06a_beta_forest_groups", 13, 6)
save_fig(fore("c", "Change with time since disturbance (exp c), by group"), "2_06a_c_forest_groups", 13, 6)
pairf <- function(par, title) { pp <- gs[parameter == par & grouping %in% GL[5:6]][, c("o", "d") := tstrsplit(as.character(group), " to ", fixed = TRUE)]
  pp[, row := factor(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ..."), levels = unique(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ...")[order(grouping, match(o, c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))]))]
  pp[, key := factor(d, levels = rev(c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))]
  ggplot(pp, aes(mult_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) +
    geom_text(aes(x = hi, label = paste0("n=", n_routes, cc_sfx(n_class_B, n_class_C))), hjust = -0.2, size = 2.2, colour = "grey30") + scale_x_log10(expand = expansion(mult = c(0.05, 0.3))) + scale_y_discrete(labels = lab, drop = TRUE) + facet_grid(row ~ disturbance, scales = "free_y", space = "free_y") +
    labs(x = "median multiplier of the pair's routes (log scale)", y = "destination group", title = title, subtitle = "median over the routes of the pair, 95% interval over the draws; n = routes in the pair") +
    theme(strip.text.y = element_text(angle = 0, hjust = 0)) }
save_fig(pairf("beta", "Disturbance effect at the moment of disturbance (exp β), by origin and destination group"), "2_06a_beta_forest_group_pairs", 13, 11)
save_fig(pairf("c", "Change with time since disturbance (exp c), by origin and destination group"), "2_06a_c_forest_group_pairs", 13, 11)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------
print(tr[, .(routes = .N, mult_min = min(mult), mult_median = median(mult), mult_max = max(mult), ci_above_1 = sum(direction == "above 1"), ci_below_1 = sum(direction == "below 1"),
             unclear = sum(direction == "unclear"), BH_up = sum(excludes_1_BH & est > 0), BH_down = sum(excludes_1_BH & est < 0)), by = .(parameter, disturbance)], digits = 3)
print(gs[grouping %in% GL[1:4], .(parameter, disturbance, grouping, group, n_routes, n_above_1, n_below_1, n_unclear, mult = mult_median_of_routes, lo, hi)], digits = 3, nrows = 400)
