# ==============================================================================
# 2_01_baseline_rates.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 1: baseline rate.
# Run from the project root:  Rscript R/analysis/2_01_baseline_rates.R
#
# Question: how fast does each transition run by itself? Quantity: the baseline hazard at time in state t = 10 y, h(10) = alpha * 10^(alpha - 1) * exp(b0y),
#   b0y = intercept - alpha * log(10) (fits are on a decade scale; b0y is the intercept on the years scale), at the reference covariates:
#   GDD, CMI, soil z = 0 (network mean), no disturbance. Single-route quantity (competing exits ignored); per year.
# Choices (Lukas, 18 Nov 2026): (1) h(10 y) as the rate; (2) reference covariates z = 0, undisturbed; (3) grouping: all 90 routes, origin thermal group (GRP),
#   origin shade-tolerance group (TOL_GROUP; other_temperate has none, so its 10 routes are out of this grouping), type of move (into regen / out of regen / between
#   states); group summary = MEDIAN of the group's routes' h(10), computed in every draw; (4) uncertainty: 2,000 joint draws of (intercept, alpha, betas) from
#   Rubin's total covariance T = W + (1 + 1/M) B (engine.R load_model), draws with alpha <= 0 redrawn (engine option alpha_nonpos = "redraw"); interval = 2.5-97.5%
#   of the draws; (5) every fitted transition is included, no flags; (6) output: heatmap of the 90 routes (two versions: log and linear colour scale, to choose
#   from), forest plot of the groups, tables behind them.
# Checks (script stops otherwise): 90 transitions; point row of the draws gives b0y = intercept_years_final.csv and h(10) = A2 (R/13_figures_A.R, A2_baseline_h10.csv);
#   alpha = alpha_report_final.csv; type of move = class in alpha_report; every route in exactly one group per grouping.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_01_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

# ---- draws and h(10) ------------------------------------------------------------------------------------------------------------------------------------
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
lbs <- m$modelled; stopifnot(length(lbs) == 90L)
bd <- baseline_draws(m, t = 10); H <- bd$H; B0 <- bd$B0; AL <- bd$AL   # 90 x (1 + N_DRAW); column 1 = point estimate
stopifnot(all(is.finite(H)), all(AL > 0))

# ---- checks against the old outputs --------------------------------------------------------------------------------------------------------------------
iy <- fread(file.path(RESULTS_DIR, sprintf("intercept_years_%s.csv", RUN_TAG))); ar <- fread(file.path(RESULTS_DIR, sprintf("alpha_report_%s.csv", RUN_TAG)))
a2 <- fread(file.path(FIG_DIR, "A", "A2_baseline_h10.csv"))
stopifnot(max(abs(B0[iy$label, 1] - iy$pooled_est)) < 1e-9, max(abs(AL[ar$label, 1] - ar$alpha)) < 1e-9, max(abs(H[a2$label, 1] / a2$h10_per_year - 1)) < 1e-9)

# ---- table per transition ---------------------------------------------------------------------------------------------------------------------------------
EV <- setNames(ar$events, ar$label)   # events per transition (named vector: a data.table lookup inside a data.table call resolves `label` to the wrong table)
tr <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
tr[, move := fcase(from == "regen", "out of regen", to == "regen", "into regen", default = "between states")]
stopifnot(all(tr$move == c("out of regen", "into regen", "between states")[match(ar[match(tr$label, label), class], c("regen_exit", "to_regen", "between"))]))
tr[, `:=`(class = CLSMAP[label], thermal = GRP[from], tolerance = TOL_GROUP[from], events = EV[label],
          alpha = AL[label, 1], b0y = B0[label, 1], h10 = H[label, 1],
          h10_median = apply(H[label, -1], 1, median), h10_lo = apply(H[label, -1], 1, quantile, 0.025), h10_hi = apply(H[label, -1], 1, quantile, 0.975),
          b0y_se = apply(B0[label, -1], 1, sd), n_redrawn = m$n_redrawn[label])]
fwrite(tr[order(match(from, ORDER), match(to, ORDER))], file.path(OUT, "2_01_h10_by_transition.csv"))

# ---- group summaries (median of the group's routes, per draw) ---------------------------------------------------------------------------------------
grp_def <- rbindlist(list(
  tr[, .(grouping = "all routes", group = "all 90 routes", label)],
  tr[, .(grouping = "origin thermal group", group = thermal, label)],
  tr[!is.na(tolerance), .(grouping = "origin shade tolerance", group = tolerance, label)],
  tr[, .(grouping = "type of move", group = move, label)]))
chk <- grp_def[, .N, by = .(grouping, label)]; stopifnot(chk[, max(N)] == 1L, chk[grouping != "origin shade tolerance", .N, by = grouping][, all(N == 90L)],
                                                   chk[grouping == "origin shade tolerance", .N] == 90L - tr[from == "other_temperate", .N])
gs <- grp_def[, { v <- apply(H[label, , drop = FALSE], 2, median)
  .(n_routes = .N, n_class_B = sum(CLSMAP[label] == "B"), n_class_C = sum(CLSMAP[label] == "C"), h10_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975), median_of_draws = median(v[-1]))}, by = .(grouping, group)]
gs[, grouping := factor(grouping, levels = c("all routes", "origin thermal group", "origin shade tolerance", "type of move"))]
setorder(gs, grouping, -h10_median_of_routes); gs[, class_composition := cc_text(n_class_B, n_class_C, n_routes)]; fwrite(gs, file.path(OUT, "2_01_h10_by_group.csv"))
fwrite(data.table(label = names(m$n_redrawn), n_redrawn = m$n_redrawn)[n_redrawn > 0], file.path(OUT, "2_01_alpha_redraws.csv"))

# ---- figures: heatmaps (log and linear colour scale) ----------------------------------------------------------------------------------------------
g <- merge(CJ(from = ORDER, to = ORDER)[from != to], tr[, .(from, to, h10)], by = c("from", "to"), all.x = TRUE)
g[, `:=`(from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER), txt = ifelse(is.na(h10), NA_character_, formatC(signif(h10 * 1e3, 2), format = "fg", digits = 2)))]
sup <- function(x) chartr("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹", x)
heat <- function(log_scale) {
  rel <- if (log_scale) (log10(g$h10) - log10(min(g$h10, na.rm = TRUE))) / diff(log10(range(g$h10, na.rm = TRUE))) else g$h10 / max(g$h10, na.rm = TRUE)
  d <- copy(g)[, txtcol := ifelse(!is.na(rel) & rel > 0.6, "white", "black")]
  p <- ggplot(d, aes(to, from)) + geom_tile(data = d[is.na(h10)], fill = "grey92", colour = "white") + geom_tile(data = d[!is.na(h10)], aes(fill = h10), colour = "white") +
    geom_text(data = d[!is.na(h10)], aes(label = txt, colour = txtcol), size = 2.1) + scale_colour_identity() + corner_cls(d[!is.na(h10)]) +
    scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) +
    labs(x = "destination", y = "origin", title = "Baseline hazard at 10 y in the state, h(10)", subtitle = "cell text in 10⁻³ per year; undisturbed, mean climate and soil; each route on its own; grey = not modelled") +
    coord_equal() + theme(axis.text.x = element_text(angle = 45, hjust = 0), panel.grid = element_blank())
  if (log_scale) p + scale_fill_viridis_c(option = "magma", direction = -1, trans = "log10", breaks = 10^(-5:-2), labels = function(x) paste0("10", sup(as.character(log10(x)))), name = "per year\n(log scale)")
  else p + scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 9e-3), breaks = seq(0, 8e-3, 2e-3), labels = function(x) format(x * 1e3), name = expression(10^{-3}~year^{-1}), oob = scales::squish)
}
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
save_fig(heat(TRUE), "2_01_h10_heatmap_log", 7.5, 7); save_fig(heat(FALSE), "2_01_h10_heatmap_linear", 7.5, 7)

# ---- forest plot of the groups ---------------------------------------------------------------------------------------------------------------------------
fd <- copy(gs)[, ylab := sprintf("%s (%s)", lab(group), cc_lab(n_routes, n_class_B, n_class_C))]
fd[, ylab := factor(paste(grouping, ylab, sep = "|"), levels = rev(paste(grouping, ylab, sep = "|")))]
pf <- ggplot(fd, aes(h10_median_of_routes, ylab)) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.35, linewidth = 0.5) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) + scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) +
  facet_grid(grouping ~ ., scales = "free_y", space = "free_y") +
  labs(x = "median h(10) of the group's routes, per year (log scale)", y = NULL, title = "Baseline hazard at 10 y by group", subtitle = "median over the routes of the group, 95% interval over the draws; brackets: routes, class B / C routes") +
  theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(pf, "2_01_h10_forest_groups", 7, 5)

# ---- console summary ----------------------------------------------------------------------------------------------------------------------------------
cat(sprintf("\n90 routes, %d draws; alpha <= 0 draws redrawn: %d in total (%s)\n", N_DRAW, sum(m$n_redrawn), paste(names(m$n_redrawn)[m$n_redrawn > 0], m$n_redrawn[m$n_redrawn > 0], collapse = ", ")))
cat(sprintf("h(10) per year: min %.2e (%s), median %.2e, max %.2e (%s)\n", min(tr$h10), tr[which.min(h10), label], median(tr$h10), max(tr$h10), tr[which.max(h10), label]))
print(gs, digits = 3)
cat(sprintf("interval width, ratio hi/lo of h(10): median %.1f, max %.0f (%s)\n", median(tr$h10_hi / tr$h10_lo), max(tr$h10_hi / tr$h10_lo), tr[which.max(h10_hi / h10_lo), label]))
