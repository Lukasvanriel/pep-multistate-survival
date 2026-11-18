# ==============================================================================
# 2_04_climate_soil.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 4: GDD, CMI and soil effects (hazard ratio per +1 SD).
# Run from the project root:  Rscript R/analysis/2_04_climate_soil.R
#
# Question: how do climate and site change the rates? beta = log hazard ratio per +1 SD of the z-scored covariate (undisturbed plots, other covariates at the
#   mean); alpha is shared within a transition, so the ratio is the same at every time in state. No time conversion is involved.
# Choices (Lukas, 18 Nov 2026): (1) per route: HR = exp(pooled beta), SE and Barnard-Rubin df from pooled_final_final.csv (Rubin total variance: one source, as the draws and rows 6-7), t test of log HR = 0 with that df
#   (two-sided p; "CI excludes 1" = p < 0.05), Benjamini-Hochberg within each covariate (90 / 90 / 89 routes) beside the raw p;
#   (2) groupings (each covariate): all routes, origin thermal group, origin shade-tolerance group (other_temperate none), type of move, and group pairs
#   (origin -> destination thermal group; origin -> destination tolerance group, routes with both groups known); (3) summary = median log HR over the group's routes
#   computed in every one of the 2,000 joint draws (same seed and draws as rows 2_01 - 2_03, alpha <= 0 redrawn), shown as HR, 95% interval over the draws;
#   (4) direction counts per group: routes with CI above 1, below 1, unclear, and the BH counts; (5) A2 / A3 of R/12 (thermophilization) read from
#   synthesis_final.csv, not recomputed (indices come from the same data); (6) figures: heatmap of the HRs of the 90 routes x 3 covariates (log colour scale),
#   group forests, group-pair forests, tables; regen->sugar_maple (no GDD term, A11) shown as "no term".
# Checks (script stops otherwise): 90 / 90 / 89 routes; draw point estimate = pooled beta = log_hr of hazard_ratios_final (1e-9); "CI excludes 1" equals p < 0.05; SE of the old 09 rows compared and printed (diagnostic); only regen->sugar_maple lacks GDD; the A2 / A3 rows exist.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_04_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
COV <- c(per_sd_gdd_3 = "GDD", per_sd_cmi_gs = "CMI", per_sd_soil_pc1 = "soil PC1"); PAR_OF <- c(per_sd_gdd_3 = "z_gdd_3", per_sd_cmi_gs = "z_cmi_gs", per_sd_soil_pc1 = "z_soil_pc1")

# ---- inputs and checks ----------------------------------------------------------------------------------------------------------------------------------
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); lbs <- m$modelled; stopifnot(length(lbs) == 90L); pooled_all <- m$pooled
hr <- fread(file.path(RESULTS_DIR, sprintf("hazard_ratios_%s.csv", RUN_TAG)))[contrast %in% names(COV)]
stopifnot(hr[contrast == "per_sd_gdd_3", .N] == 89L, hr[contrast == "per_sd_cmi_gs", .N] == 90L, hr[contrast == "per_sd_soil_pc1", .N] == 90L)
stopifnot(setequal(setdiff(lbs, hr[contrast == "per_sd_gdd_3", label]), "regen->sugar_maple"))
tr0 <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
tr0[, `:=`(class = CLSMAP[label], move = fcase(from == "regen", "out of regen", to == "regen", "into regen", default = "between states"),
           thermal = GRP[from], thermal_to = GRP[to], tolerance = TOL_GROUP[from], tolerance_to = TOL_GROUP[to])]
ev <- fread(file.path(RESULTS_DIR, sprintf("alpha_report_%s.csv", RUN_TAG))); tr0[, events := ev$events[match(label, ev$label)]]

LB <- list(); TR <- list()   # log HR draws (90 x (1 + N_DRAW), NA where the term is absent) and per-route table, per covariate
for (cv in names(COV)) {
  B <- t(vapply(lbs, function(lb) { x <- m$PAR[[lb]]; if (PAR_OF[[cv]] %in% colnames(x)) x[, PAR_OF[[cv]]] else rep(NA_real_, nrow(x)) }, numeric(1 + N_DRAW))); rownames(B) <- lbs
  h <- hr[contrast == cv][match(lbs, label)]; ok <- !is.na(h$label)
  po <- pooled_all[parameter == PAR_OF[[cv]]][match(lbs, label)]; stopifnot(identical(!is.na(po$label), ok))
  stopifnot(max(abs(B[ok, 1] - h$log_hr[ok])) < 1e-9, max(abs(po$pooled_est[ok] - h$log_hr[ok])) < 1e-9)
  est <- po$pooled_est; se <- po$se; dfb <- po$df_br; tc <- qt(0.975, dfb); lo <- exp(est - tc * se); hi <- exp(est + tc * se); pv <- 2 * pt(-abs(est / se), dfb); p_old <- 2 * pt(-abs(h$log_hr / h$se), h$df)
  cat(sprintf("%s: SE pooled_final vs 09 rows: max relative difference %.2f%%; routes whose 'CI excludes 1' differs: %d\n", COV[[cv]], 100 * max(abs(se[ok] / h$se[ok] - 1)), sum(((pv < 0.05) != (p_old < 0.05))[ok])))
  stopifnot(all((lo > 1 | hi < 1)[ok] == (pv < 0.05)[ok]))
  t1 <- copy(tr0)[, `:=`(covariate = COV[[cv]], hr = exp(est), ci_lo = lo, ci_hi = hi, log_hr = est, se = se, df = dfb, p = pv, q_BH = NA_real_)]
  t1[ok, q_BH := p.adjust(pv[ok], "BH")]
  t1[, `:=`(excludes_1 = p < 0.05, excludes_1_BH = q_BH < 0.05, direction = fifelse(is.na(p), "no term", fifelse(p >= 0.05, "unclear", fifelse(hr > 1, "above 1", "below 1"))))]
  LB[[cv]] <- B; TR[[cv]] <- t1 }
tr <- rbindlist(TR); tr[, covariate := factor(covariate, levels = COV)]
fwrite(tr[order(covariate, match(from, ORDER), match(to, ORDER)), .(covariate, label, class, from, to, move, thermal, tolerance, events, hr, ci_lo, ci_hi, log_hr, se, df, p, q_BH, excludes_1, excludes_1_BH, direction)],
       file.path(OUT, "2_04_hr_by_transition.csv"))

# ---- group summaries ---------------------------------------------------------------------------------------------------------------------------------------
dd <- list(tr0[, .(grouping = "all routes", group = "all routes", label)], tr0[, .(grouping = "origin thermal group", group = thermal, label)],
           tr0[!is.na(tolerance), .(grouping = "origin shade tolerance", group = tolerance, label)], tr0[, .(grouping = "type of move", group = move, label)],
           tr0[, .(grouping = "thermal group pair", group = paste(thermal, "to", thermal_to), label)],
           tr0[!is.na(tolerance) & !is.na(tolerance_to), .(grouping = "tolerance group pair", group = paste(tolerance, "to", tolerance_to), label)])
grp <- rbindlist(dd); stopifnot(grp[grouping == "origin shade tolerance", .N] == 80L)
GL <- c("all routes", "origin thermal group", "origin shade tolerance", "type of move", "thermal group pair", "tolerance group pair")
gs <- rbindlist(lapply(names(COV), function(cv) { B <- LB[[cv]]; t1 <- TR[[cv]]
  grp[, { l <- label[!is.na(B[label, 1])]; if (!length(l)) NULL else { v <- exp(apply(B[l, , drop = FALSE], 2, median)); i <- match(l, t1$label)
    .(n_routes = length(l), n_class_B = sum(CLSMAP[l] == "B"), n_class_C = sum(CLSMAP[l] == "C"), n_above_1 = sum(t1$direction[i] == "above 1"), n_below_1 = sum(t1$direction[i] == "below 1"), n_unclear = sum(t1$direction[i] == "unclear"),
      n_BH_above = sum(t1$excludes_1_BH[i] & t1$hr[i] > 1), n_BH_below = sum(t1$excludes_1_BH[i] & t1$hr[i] < 1),
      hr_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975), median_of_draws = median(v[-1]))} }, by = .(grouping, group)][, covariate := COV[[cv]]] }))
gs[, `:=`(grouping = factor(grouping, levels = GL), covariate = factor(covariate, levels = COV))]
setcolorder(gs, c("covariate", "grouping", "group")); setorder(gs, covariate, grouping, group)
gs[, class_composition := cc_text(n_class_B, n_class_C, n_routes)]; fwrite(gs, file.path(OUT, "2_04_hr_by_group.csv"))

# ---- A2 / A3 of R/12 (thermophilization), read from synthesis_final.csv --------------------------------------------------------------------------------------
sy <- fread(file.path(RESULTS_DIR, sprintf("synthesis_%s.csv", RUN_TAG)))
a <- sy[grepl("^A[123]", model)]; stopifnot(nrow(a) > 0L, any(grepl("^A2", a$model)), any(grepl("^A3", a$model)))
fwrite(a[, .(model, subset, term, k, est, se, ci_lo, ci_hi, p, ratio, ratio_lo, ratio_hi, sigma2, QM, QMp, note)], file.path(OUT, "2_04_A_thermophilization.csv"))

# ---- figures ----------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
# heatmap: 3 panels, shared log colour scale
g <- CJ(from = ORDER, to = ORDER, covariate = factor(COV, levels = COV))[from != to]
g <- merge(g, tr[direction != "no term", .(from, to, covariate, hr, excludes_1)], by = c("from", "to", "covariate"), all.x = TRUE)
mod <- unique(tr0[, .(from, to)])[, ok := TRUE]; g <- merge(g, mod, by = c("from", "to"), all.x = TRUE)
g[, `:=`(status = fcase(is.na(ok), "notmod", is.na(hr), "noterm", default = "value"), v = log(hr), txt = fifelse(hr >= 10, sprintf("%.0f", hr), sprintf("%.2f", hr)),
         from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER))]
cap <- log(4); g[, txtcol := fifelse(status == "value" & abs(v) / cap > 0.65, "white", "black")]
ph <- ggplot(g, aes(to, from)) + geom_tile(data = g[status == "notmod"], fill = "grey92", colour = "white") + geom_tile(data = g[status == "noterm"], fill = "grey92", colour = "white") +
  geom_tile(data = g[status == "value"], aes(fill = v), colour = "white") +
  geom_text(data = g[status == "value"], aes(label = txt, colour = txtcol, fontface = ifelse(excludes_1, "bold", "plain")), size = 1.9) + scale_colour_identity() + corner_cls(g[status == "value"]) +
  geom_text(data = g[status == "noterm"], label = "–", size = 2.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish, breaks = log(c(0.25, 0.5, 1, 2, 4)),
                       labels = function(x) sprintf("%.2f", exp(x)), name = "hazard ratio\n(log scale)") +
  scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() + facet_wrap(~ covariate, nrow = 1) +
  labs(x = "destination", y = "origin", title = "Hazard ratio per SD of GDD, CMI and soil PC1",
       subtitle = "red: faster, blue: slower; bold = 95% CI excludes 1; – = no GDD term (regen to sugar maple); grey = not modelled; colour capped at 0.25 and 4") +
  theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 6.5), axis.text.y = element_text(size = 6.5), panel.grid = element_blank())
save_fig(ph, "2_04_hr_heatmap", 20, 7.5)
# group forest
fd <- copy(gs[grouping %in% GL[1:4]]); fd[, key := factor(paste(grouping, group, sep = "|"), levels = rev(unique(paste(grouping, group, sep = "|"))))]
fd[, ylab := sprintf("%s (%s)", lab(group), cc_lab(max(n_routes), n_class_B[which.max(n_routes)], n_class_C[which.max(n_routes)])), by = key]; lk <- setNames(fd$ylab, as.character(fd$key))
pf <- ggplot(fd, aes(hr_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 4)) + scale_y_discrete(labels = function(x) lk[x]) + facet_grid(grouping ~ covariate, scales = "free", space = "free_y") +
  coord_cartesian(clip = "on") + labs(x = "median hazard ratio of the group's routes (log scale)", y = NULL, title = "Hazard ratio per SD of GDD, CMI and soil PC1, by group",
       subtitle = "median over the routes of the group, 95% interval over the draws; routes per group in brackets (GDD: one route fewer where regen to sugar maple is in the group)") + theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(pf, "2_04_hr_forest_groups", 11, 5.5)
# group-pair forests: rows = origin group, y = destination group
pp <- gs[grouping %in% GL[5:6]][, c("o", "d") := tstrsplit(as.character(group), " to ", fixed = TRUE)]
pp[, `:=`(row = paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ..."), dlab = d)]
pp[, `:=`(row = factor(row, levels = unique(row[order(grouping, match(o, c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))])), key = paste(row, dlab, sep = "|"))]
pp[, nmax := max(n_routes), by = .(row, d)]; pp[, key := paste(row, sprintf("%s (%s)", d, cc_lab(nmax, n_class_B[which.max(n_routes)], n_class_C[which.max(n_routes)])), sep = "|")]; pp[, key := factor(key, levels = rev(unique(key[order(row, d)])))]
pq <- ggplot(pp, aes(hr_median_of_routes, key)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8)) + scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) + facet_grid(row ~ covariate, scales = "free", space = "free_y") +
  labs(x = "median hazard ratio of the group's routes (log scale)", y = "destination group (routes)", title = "Hazard ratio per SD by origin and destination group",
       subtitle = "median over the routes of the pair, 95% interval over the draws; GDD: one route fewer for regen to temperate (sugar maple has no GDD term)") + theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(pq, "2_04_hr_forest_group_pairs", 11, 11)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------
for (cn in COV) { t1 <- tr[covariate == cn & direction != "no term"]
  cat(sprintf("\n%s: %d routes; HR min %.2f, median %.2f, max %.2f; CI above 1: %d, below 1: %d, unclear: %d; BH q < 0.05: %d (above %d, below %d)\n", cn, nrow(t1), min(t1$hr), median(t1$hr), max(t1$hr),
              sum(t1$direction == "above 1"), sum(t1$direction == "below 1"), sum(t1$direction == "unclear"), sum(t1$excludes_1_BH), sum(t1$excludes_1_BH & t1$hr > 1), sum(t1$excludes_1_BH & t1$hr < 1))) }
print(gs[grouping %in% GL[1:4], .(covariate, grouping, group, n_routes, n_above_1, n_below_1, n_unclear, hr = hr_median_of_routes, lo, hi)], digits = 3, nrows = 100)
print(a[, .(model, subset, term, k, ratio, ratio_lo, ratio_hi, p, QMp)], digits = 3)
