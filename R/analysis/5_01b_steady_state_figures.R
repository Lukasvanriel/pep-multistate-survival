# 5_01b_steady_state_figures.R -- Step 4 row 1: figures of the steady state along GDD (reads only; after 5_01_steady_state.R). Run: Rscript R/analysis/5_01b_steady_state_figures.R
# Figures (data-output/<RUN_TAG>/analysis/5_long_run/5_01_figures/): 5_01_composition_by_regime (stacked shares of the 13 states, point estimate, one panel per regime), 5_01_groups_by_regime (thermal group shares, median and 95% interval over draws,
# one panel per group, one line per regime), 5_01_effect_groups (regime minus undisturbed, percentage points, median and 95% interval), 5_01_flag_shares (share of stands with a flag / with the effect on, per regime, point estimate).
suppressPackageStartupMessages({ library(data.table); library(here) }); source(here::here("R", "analysis", "engine_long.R")); l5_fig_setup(); FD <- file.path(LR_DIR, "5_01_figures")
st <- fread(file.path(LR_DIR, "5_01_steady_by_state.csv")); gr <- fread(file.path(LR_DIR, "5_01_steady_by_group.csv")); eg <- fread(file.path(LR_DIR, "5_01_effect_by_group.csv")); fl <- fread(file.path(LR_DIR, "5_01_flag_shares.csv"))
RL <- function(x) factor(L5_RLAB[x], L5_RLAB)
a <- st[, .(regime = RL(regime), zg, state = factor(state, rev(ORDER)), v = 100 * point)]
p <- ggplot(a, aes(zg, v, fill = state)) + geom_area(colour = "white", linewidth = 0.1) + facet_wrap(~regime, ncol = 3) + scale_fill_manual(values = L5_PAL, labels = l5_lab, breaks = ORDER, name = NULL) + scale_x_continuous(breaks = -2:2) +
  labs(x = "GDD (SD)", y = "Stands (%)") + theme(legend.position = "right"); l5_save(p, FD, "5_01_composition_by_regime", 11, 6)
g <- gr[grouping == "thermal"][, `:=`(regime = RL(regime), group = factor(group, c("boreal", "pioneer", "temperate", "regen")))]
p <- ggplot(g, aes(zg, 100 * median, colour = regime, fill = regime)) + geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.5) + facet_wrap(~group, nrow = 1) +
  scale_colour_manual(values = setNames(L5_RCOL, L5_RLAB), name = NULL) + scale_fill_manual(values = setNames(L5_RCOL, L5_RLAB), name = NULL) + scale_x_continuous(breaks = -2:2) + labs(x = "GDD (SD)", y = "Stands (%)") + theme(legend.position = "bottom")
l5_save(p, FD, "5_01_groups_by_regime", 11, 3.6)
e <- eg[grouping == "thermal"][, `:=`(regime = RL(regime), group = factor(group, c("boreal", "pioneer", "temperate", "regen")))]
p <- ggplot(e, aes(zg, median, colour = regime, fill = regime)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.5) + facet_wrap(~group, nrow = 1) +
  scale_colour_manual(values = setNames(L5_RCOL[-1], L5_RLAB[-1]), name = NULL) + scale_fill_manual(values = setNames(L5_RCOL[-1], L5_RLAB[-1]), name = NULL) + scale_x_continuous(breaks = -2:2) + labs(x = "GDD (SD)", y = "Change in stands (percentage points)") + theme(legend.position = "bottom")
l5_save(p, FD, "5_01_effect_groups", 11, 3.6)
f <- fl[regime != "undisturbed" & flag %in% c("flag_any", "eff_any", "flag_fire", "flag_pest", "flag_light", "flag_heavy", "eff_fire", "eff_pest", "eff_light", "eff_heavy")][, `:=`(regime = RL(regime), kind = sub("^(flag|eff)_", "", flag), what = ifelse(grepl("^flag", flag), "Flag present", "Effect still on"))]
f[, kind := factor(kind, c("any", "fire", "pest", "light", "heavy"))]; p <- ggplot(f, aes(zg, 100 * point, colour = regime)) + geom_line(linewidth = 0.5) + facet_grid(what ~ kind) + scale_colour_manual(values = setNames(L5_RCOL[-1], L5_RLAB[-1]), name = NULL) +
  scale_x_continuous(breaks = -2:2) + labs(x = "GDD (SD)", y = "Stands (%)") + theme(legend.position = "bottom"); l5_save(p, FD, "5_01_flag_shares", 11, 4.5)
