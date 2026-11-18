# ==============================================================================
# 2_07a_gdd_interaction_raw.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 7a: the raw GDD x disturbance interaction.
# Run from the project root:  Rscript R/analysis/2_07a_gdd_interaction_raw.R
#
# Model (R/covariate_spec.R): eta = ... + beta_GDD z_GDD + sum_d [ ... + beta_GDDxd * z_GDD * flag_d ... ]. beta_GDDxd (columns gdd_x_fire, gdd_x_pest, gdd_x_harv_light,
#   gdd_x_harv_heavy) = extra log hazard ratio per +1 SD GDD inside stands with disturbance d, against undisturbed stands. exp(beta_GDDxd) = ratio of the +1 SD GDD hazard
#   ratio, disturbed / undisturbed; 1 = same GDD effect. The GDD effect inside disturbed stands is beta_GDD + beta_GDDxd (row 7b shows combined effects).
# Choices (Lukas, 18 Nov 2026): (1) exp(beta_GDDxd) per route and disturbance type, pooled 95% CI; t test of beta_GDDxd = 0 with its Barnard-Rubin df (pooled_final SE / df,
#   as 2_06a), raw p, Benjamini-Hochberg within disturbance type; (2) label per route: "no clear change" (p >= 0.05), "weakens" (p < 0.05, beta_GDDxd and beta_GDD of opposite sign),
#   "strengthens" (same sign); (3) groups as in 2_06a (all routes, origin thermal group, origin tolerance group, type of move, thermal pair, tolerance pair), every cell with its n;
#   summary = median log interaction over the group's routes in each of the 2,000 joint draws (seed 20261118, alpha <= 0 redrawn), 95% interval over the draws; (4) cross-route
#   tests with the meta-regression of R/12 block C (metafor::rma.mv, REML, t tests, random origin / destination / route + estimate-level term because a route has up to four
#   estimates): C1 overall mean + Q, tau^2, I^2; C2 mean per disturbance type (all means = 0 test) and the test that the types differ; C4 between-state moves vs dSTI (kept).
#   Inputs of the meta-regression = synthesis_inputs_final.csv block C_interaction (09 SE), as R/12; per-route tests use pooled_final SE (difference printed).
# Excluded: regen->sugar_maple (no undisturbed events, hence no GDD main term, A11: beta_GDDxd is then the GDD slope in disturbed stands, not a ratio of slopes).
# Checks (script stops otherwise): 14 / 28 / 68 / 67 routes; draw point = pooled estimate (1e-9); estimate = 09 row (1e-9); SE within 5% of 09; C1, C2, C4 reproduce
#   synthesis_final.csv (subset all, 1e-6).
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_07a_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
DT <- c(fire = "fire", pest = "pest", harv_light = "light harvest", harv_heavy = "heavy harvest")
GP <- c(fire = "gdd_x_fire", pest = "gdd_x_pest", harv_light = "gdd_x_harv_light", harv_heavy = "gdd_x_harv_heavy")
NEXP <- c(fire = 14L, pest = 28L, harv_light = 68L, harv_heavy = 67L)

m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); lbs <- m$modelled; stopifnot(length(lbs) == 90L); pooled <- m$pooled
tr0 <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
tr0[, `:=`(class = CLSMAP[label], move = fcase(from == "regen", "out of regen", to == "regen", "into regen", default = "between states"),
           thermal = GRP[from], thermal_to = GRP[to], tolerance = TOL_GROUP[from], tolerance_to = TOL_GROUP[to])]
hrf <- fread(file.path(RESULTS_DIR, sprintf("hazard_ratios_%s.csv", RUN_TAG)))
a11 <- setdiff(unique(hrf$label), hrf[contrast == "per_sd_gdd_3", label]); stopifnot(setequal(a11, "regen->sugar_maple"))

LB <- list(); TR <- list()
for (d in names(DT)) {
  pn <- GP[[d]]; pp <- pooled[parameter == pn & !label %in% a11]; stopifnot(nrow(pp) == NEXP[[d]], all(pp$label %in% lbs))
  B <- matrix(NA_real_, length(lbs), 1 + N_DRAW, dimnames = list(lbs, NULL)); for (lb in pp$label) B[lb, ] <- m$PAR[[lb]][, pn]
  stopifnot(max(abs(B[pp$label, 1] - pp$pooled_est)) < 1e-9)
  h <- hrf[contrast == paste0(d, "_gdd_interaction")][match(pp$label, label)]; stopifnot(!anyNA(h$label), max(abs(pp$pooled_est - h$log_hr)) < 1e-9)
  rel <- abs(pp$se / h$se - 1); stopifnot(max(rel) < 0.05)
  tc <- qt(0.975, pp$df_br); p <- 2 * pt(-abs(pp$pooled_est / pp$se), pp$df_br); p_old <- 2 * pt(-abs(h$log_hr / h$se), h$df)
  cat(sprintf("%s: SE pooled_final vs 09 rows: max relative difference %.2f%%; routes whose 'CI excludes 1' differs: %d\n", d, 100 * max(rel), sum((p < 0.05) != (p_old < 0.05))))
  bg <- pooled[parameter == "z_gdd_3"][match(pp$label, label), pooled_est]; stopifnot(!anyNA(bg))
  t1 <- tr0[match(pp$label, label)][, `:=`(disturbance = DT[[d]], est = pp$pooled_est, se = pp$se, df = pp$df_br, beta_gdd = bg, mult = exp(pp$pooled_est),
        ci_lo = exp(pp$pooled_est - tc * pp$se), ci_hi = exp(pp$pooled_est + tc * pp$se), p = p, q_BH = p.adjust(p, "BH"))]
  t1[, `:=`(excludes_1 = p < 0.05, excludes_1_BH = q_BH < 0.05, direction = fifelse(p >= 0.05, "unclear", fifelse(est > 0, "above 1", "below 1")),
            change = fcase(p >= 0.05, "no clear change", sign(est) != sign(beta_gdd), "weakens", default = "strengthens"))]
  LB[[d]] <- B; TR[[d]] <- t1 }
tr <- rbindlist(TR); tr[, disturbance := factor(disturbance, levels = DT)]
cat("routes with 'weakens' where the interaction overshoots (GDD slope in disturbed stands has the opposite sign of beta_GDD):", tr[change == "weakens", sum(sign(beta_gdd + est) != sign(beta_gdd))], "\n")
fwrite(tr[order(disturbance, match(from, ORDER), match(to, ORDER)), .(disturbance, label, class, from, to, move, thermal, tolerance, beta_gdd, mult, ci_lo, ci_hi, est, se, df, p, q_BH, excludes_1, excludes_1_BH, direction, change)],
       file.path(OUT, "2_07a_interaction_by_transition.csv"))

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
      n_weakens = sum(t1$change[i] == "weakens"), n_strengthens = sum(t1$change[i] == "strengthens"), n_no_clear_change = sum(t1$change[i] == "no clear change"),
      mult_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975), median_of_draws = median(v[-1]))} }, by = .(grouping, group)][, disturbance := t1$disturbance[1]] }))
gs[, `:=`(grouping = factor(grouping, levels = GL), disturbance = factor(disturbance, levels = DT))]
setcolorder(gs, c("disturbance", "grouping", "group")); setorder(gs, disturbance, grouping, group)
gs[, class_composition := cc_text(n_class_B, n_class_C, n_routes)]; fwrite(gs, file.path(OUT, "2_07a_interaction_by_group.csv"))

# ---- cross-route tests (R/12 block C) ----------------------------------------------------------------------------------------------------------------------------
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
stopifnot(nrow(inp) == sum(NEXP), setequal(paste(inp$sub, inp$label), tr[, paste(names(DT)[match(disturbance, DT)], label)]))
inp[, `:=`(yi = log_hr, vi = se^2, dist = sub)]
s2typ <- function(vi) { w <- 1 / vi; (length(vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)) }
mrow <- function(mm, dat, name, qm_tests) { sg <- setNames(mm$sigma2, c("origin", "destination", "route", "estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg); s2 <- s2typ(dat$vi)
  data.table(model = name, term = rownames(mm$b), k = mm$k, est = mm$b[, 1], se = mm$se, ci_lo = mm$ci.lb, ci_hi = mm$ci.ub, p = mm$pval, ratio = exp(mm$b[, 1]), ratio_lo = exp(mm$ci.lb), ratio_hi = exp(mm$ci.ub),
             QM_tests = qm_tests, QM_F = mm$QM, QM_p = mm$QMp, Q = mm$QE, Q_df = mm$k - mm$p, Q_p = mm$QEp, tau2 = tau2, tau2_origin = sg[["origin"]], tau2_destination = sg[["destination"]],
             tau2_route = sg[["route"]], tau2_estimate = if ("estimate" %in% names(sg)) sg[["estimate"]] else NA_real_, sampling_var = s2, I2 = tau2 / (tau2 + s2)) }
inp[, dist := factor(dist)]
m1 <- fit_meta(inp); m2 <- fit_meta(inp, mods = ~ dist - 1); m3 <- fit_meta(inp, mods = ~ dist); inb <- inp[class == "between"]; m4 <- fit_meta(inb, mods = ~ dIndex)
sy <- fread(file.path(RESULTS_DIR, sprintf("synthesis_%s.csv", RUN_TAG)))[subset == "all"]
o1 <- sy[model == "C1_interaction_overall"]; o2 <- sy[model == "C2_interaction_by_dist"]; o4 <- sy[model == "C4_interaction_between_vs_dSTI"]
stopifnot(o1$k == m1$k, abs(o1$est - m1$b[1, 1]) < 1e-6, nrow(o2) == 4L, max(abs(o2$est[match(sub("^dist", "", rownames(m2$b)), sub("^cell", "", o2$term))] - m2$b[, 1])) < 1e-6,
          o4$k[1] == m4$k, identical(o4$term, c("intrcpt", "dSTI")), max(abs(o4$est - m4$b[, 1])) < 1e-6)
cat("check passed: C1, C2, C4 reproduce synthesis_final.csv (all routes)\n")
meta <- rbind(mrow(m1, inp, "C1 overall mean", "intercept = 0"), mrow(m2, inp, "C2 mean per disturbance type", "all means = 0"),
              mrow(m3, inp, "C2b types differ", "no difference between types"), mrow(m4, inb, "C4 between-state moves vs dSTI", "dSTI slope = 0"))
fwrite(meta, file.path(OUT, "2_07a_meta.csv"))

# ---- figures -------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
fmt <- function(x) fifelse(x >= 100, sprintf("%.0f", x), fifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x)))
heat <- function() {
  g <- CJ(from = ORDER, to = ORDER, disturbance = factor(DT, levels = DT))[from != to]
  g <- merge(g, tr[, .(from, to, disturbance, mult, excludes_1)], by = c("from", "to", "disturbance"), all.x = TRUE)
  g <- merge(g, unique(tr0[, .(from, to)])[, ok := TRUE], by = c("from", "to"), all.x = TRUE)
  g[, `:=`(status = fcase(is.na(ok), "notmod", is.na(mult), "noterm", default = "value"), v = log(mult), from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER))]
  CAPS <- c(2, 3, 4, 5, 10, 20, 50, 100, 200, 500); cap_hr <- CAPS[which(CAPS >= exp(quantile(abs(g$v), 0.95, na.rm = TRUE)))[1]]; cap <- log(cap_hr); g[, txtcol := fifelse(status == "value" & abs(v) / cap > 0.65, "white", "black")]
  ggplot(g, aes(to, from)) + geom_tile(data = g[status != "value"], fill = "grey92", colour = "white") + geom_tile(data = g[status == "value"], aes(fill = v), colour = "white") +
    geom_text(data = g[status == "value"], aes(label = fmt(mult), colour = txtcol, fontface = ifelse(excludes_1, "bold", "plain")), size = 1.9) + scale_colour_identity() + corner_cls(g[status == "value"]) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish,
                         breaks = log(c(1 / cap_hr, 1 / sqrt(cap_hr), 1, sqrt(cap_hr), cap_hr)), labels = function(x) sprintf("%g", signif(exp(x), 2)), name = "multiplier\n(log scale)") +
    scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() + facet_wrap(~ disturbance, nrow = 2) +
    labs(x = "destination", y = "origin", title = "GDD effect in disturbed relative to undisturbed stands (exp of the GDD × disturbance interaction)",
         subtitle = sprintf("ratio of the hazard ratio per SD of GDD, disturbed / undisturbed; 1 = same GDD effect; bold = 95%% CI excludes 1; grey = not modelled or no term; colour capped at %g and %g", 1 / cap_hr, cap_hr)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 6), axis.text.y = element_text(size = 6), panel.grid = element_blank()) }
save_fig(heat(), "2_07a_interaction_heatmap", 14, 13)
fore <- function(title) { fd <- gs[grouping %in% GL[1:4]]; fd[, key := factor(group, levels = rev(unique(c("all routes", "boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant", "out of regen", "into regen", "between states"))))]
  fd[, grouping := factor(grouping, levels = GL[1:4])]; fd <- fd[!is.na(key)]
  ggplot(fd, aes(mult_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) +
    geom_text(aes(x = hi, label = paste0("n=", n_routes, cc_sfx(n_class_B, n_class_C))), hjust = -0.2, size = 2.2, colour = "grey30") + scale_x_log10(expand = expansion(mult = c(0.05, 0.3))) + scale_y_discrete(labels = lab) + facet_grid(grouping ~ disturbance, scales = "free", space = "free_y") +
    labs(x = "median ratio of the GDD effect, disturbed / undisturbed (log scale)", y = NULL, title = title, subtitle = "median over the routes of the group, 95% interval over the draws; n = routes in the group") +
    theme(strip.text.y = element_text(angle = 0, hjust = 0)) }
save_fig(fore("GDD × disturbance interaction (exp), by group"), "2_07a_interaction_forest_groups", 13, 6)
pairf <- function(title) { pp <- gs[grouping %in% GL[5:6]][, c("o", "d") := tstrsplit(as.character(group), " to ", fixed = TRUE)]
  pp[, row := factor(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ..."), levels = unique(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ...")[order(grouping, match(o, c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))]))]
  pp[, key := factor(d, levels = rev(c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))]
  ggplot(pp, aes(mult_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) +
    geom_text(aes(x = hi, label = paste0("n=", n_routes, cc_sfx(n_class_B, n_class_C))), hjust = -0.2, size = 2.2, colour = "grey30") + scale_x_log10(expand = expansion(mult = c(0.05, 0.3))) + scale_y_discrete(labels = lab, drop = TRUE) + facet_grid(row ~ disturbance, scales = "free_y", space = "free_y") +
    labs(x = "median ratio of the GDD effect, disturbed / undisturbed (log scale)", y = "destination group", title = title, subtitle = "median over the routes of the pair, 95% interval over the draws; n = routes in the pair") +
    theme(strip.text.y = element_text(angle = 0, hjust = 0)) }
save_fig(pairf("GDD × disturbance interaction (exp), by origin and destination group"), "2_07a_interaction_forest_group_pairs", 13, 11)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------
print(tr[, .(routes = .N, mult_min = min(mult), mult_median = median(mult), mult_max = max(mult), ci_above_1 = sum(direction == "above 1"), ci_below_1 = sum(direction == "below 1"), unclear = sum(direction == "unclear"),
             BH_up = sum(excludes_1_BH & est > 0), BH_down = sum(excludes_1_BH & est < 0), weakens = sum(change == "weakens"), strengthens = sum(change == "strengthens"), no_clear = sum(change == "no clear change")), by = disturbance], digits = 3)
print(gs[grouping %in% GL[1:4], .(disturbance, grouping, group, n_routes, n_above_1, n_below_1, n_unclear, weakens = n_weakens, strengthens = n_strengthens, mult = mult_median_of_routes, lo, hi)], digits = 3, nrows = 400)
print(meta[, .(model, term, k, ratio, ratio_lo, ratio_hi, p, QM_tests, QM_p, Q, Q_df, Q_p, tau2, I2)], digits = 3)
