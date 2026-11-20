# Step 2, row 6: combined overview of all driver scenarios on the common window measures: change in S(10), S(25), S(50) (percentage points), ratio of the mean time within the first 50 y, change in the entropy of the window
# shares (nats). Reads the paired tables of the scenario scripts that exist (6a: GDD, CMI, soil; 6b: memory; 6c: disturbance), no model calculation. Cell / point = median over draws of the paired effect;
# bold / filled marks = 95% interval over draws excludes the null (0, or 1 for the ratio). Group effects = median over the group's states (per draw), group intervals describe the fitted states (not tests of group differences).
# Full-stay entropy, CIF and shares stay in the per-scenario tables. Outputs: data-output/final/analysis/3_one_stay/3_06_overview_*.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R")); source(here::here("R", "13_fig_helpers.R"))
ROW <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); SC <- file.path(ROW, "3_06_scenarios")
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
MS <- list(S10 = list(file = "S", hz = 10, lab = "Change in chance of still being in the state at 10 y (percentage points)", null = 0, fmt = "%.0f"),
           S25 = list(file = "S", hz = 25, lab = "Change in chance of still being in the state at 25 y (percentage points)", null = 0, fmt = "%.0f"),
           S50 = list(file = "S", hz = 50, lab = "Change in chance of still being in the state at 50 y (percentage points)", null = 0, fmt = "%.0f"),
           H50 = list(file = "entropy_window", hz = NA, lab = "Change in entropy of destinations (nats)", null = 0, fmt = "%.2f"))
SRC <- c(`6a` = "6a", `6b` = "6b", `6c` = "6c"); sgn <- function(v) ifelse(v < 0, "−1 SD", "+1 SD")
slab <- function(src, driver, level) switch(src, `6a` = paste(driver, sgn(level)), `6b` = paste0("memory a = ", level, " y"), `6c` = paste0(lab(driver), " d = ", level, " y"))
rdm <- function(src, m, part) { f <- file.path(SC, src, sprintf("%s_%s_by_%s.csv", src, MS[[m]]$file, part)); if (!file.exists(f)) return(NULL); d <- fread(f); if (!is.na(MS[[m]]$hz)) d <- d[horizon == MS[[m]]$hz]
  d[, scenario := mapply(slab, src, driver, level)][, `:=`(src = src, measure = m)]; d }
get <- function(part) rbindlist(lapply(names(MS), function(m) rbindlist(lapply(SRC, function(s) rdm(s, m, part)), fill = TRUE)), fill = TRUE)
st <- get("state"); gr <- get("group"); stopifnot(nrow(st) > 0)
SORD <- unique(st[order(match(src, SRC), match(driver, c("GDD", "CMI", "soil", "memory", "fire", "pest", "harv_light", "harv_heavy")), level), scenario]); st[, scenario := factor(scenario, SORD)]; gr[, scenario := factor(scenario, SORD)]
sig <- function(d, null) d$eff_lo > null | d$eff_hi < null
for (m in names(MS)) { st[measure == m, excl_null := sig(.SD, MS[[m]]$null)]; gr[measure == m, excl_null := sig(.SD, MS[[m]]$null)] }
tab <- st[, .(measure, scenario, origin, effect_median = eff_median, lo = eff_lo, hi = eff_hi, interval_excludes_null = excl_null)][order(measure, scenario, match(origin, ORDER))]; fwrite(tab, file.path(ROW, "3_06_overview_by_state.csv"))
tabg <- gr[, .(measure, scenario, grouping, group, effect_median = eff_median, lo = eff_lo, hi = eff_hi, interval_excludes_null = excl_null)][order(measure, scenario, match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD6))]; fwrite(tabg, file.path(ROW, "3_06_overview_by_group.csv"))
ns <- nlevels(st$scenario); cat("scenarios:", ns, "\n")
for (m in names(MS)) { z <- MS[[m]]; d <- st[measure == m][, `:=`(o = factor(lab(origin), rev(lab(ORDER))), txt = sprintf(z$fmt, eff_median))]
  lim <- max(abs(d$eff_median)); sc <- scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = z$lab)
  big <- abs(d$eff_median) > 0.6 * lim
  p <- ggplot(d, aes(scenario, o, fill = eff_median)) + geom_tile(colour = "white") + geom_text(aes(label = txt, fontface = ifelse(excl_null, "bold", "plain"), colour = big), size = 2.5, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + sc +
    labs(x = NULL, y = NULL) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
  w <- max(6, 1.2 + 0.62 * ns); ggsave(file.path(ROW, sprintf("3_06_overview_heatmap_%s.png", m)), p, width = w, height = 6, dpi = 200); ggsave(file.path(ROW, sprintf("3_06_overview_heatmap_%s.pdf", m)), p, width = w, height = 6, device = grDevices::cairo_pdf)
  g <- gr[measure == m][, `:=`(g = factor(group, rev(GORD6)), grouping = factor(grouping, c("all states", "thermal group", "shade tolerance")))]
  pf <- ggplot(g, aes(eff_median, g)) + geom_vline(xintercept = z$null, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = eff_lo, xmax = eff_hi, shape = excl_null), size = 0.25, linewidth = 0.4, colour = "#08306b") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
    facet_grid(grouping ~ scenario, scales = "free_y", space = "free_y") + labs(x = z$lab, y = NULL) + theme(strip.text.x = element_text(size = 7))
  ggsave(file.path(ROW, sprintf("3_06_overview_forest_%s.png", m)), pf, width = max(7, 1.2 + 1.5 * ns), height = 5.5, dpi = 200); ggsave(file.path(ROW, sprintf("3_06_overview_forest_%s.pdf", m)), pf, width = max(7, 1.2 + 1.5 * ns), height = 5.5, device = grDevices::cairo_pdf) }
cat("COMPLETE; share of state cells with the interval excluding the null:\n"); print(st[, .(cells = .N, excluding_null = sum(excl_null), share = round(mean(excl_null), 2)), by = .(measure, scenario)], nrow = 60)
