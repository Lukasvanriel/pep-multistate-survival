# 5_05b_convergence_figures.R -- Step 4 row 5: figures of the convergence time (reads only; after 5_05_convergence.R). Run: Rscript R/analysis/5_05b_convergence_figures.R
# Figures (5_long_run/5_05_figures/): 5_05_distance_curves (distance to the run's own steady state, noise floor subtracted, over 0-300 y, one panel per bin, one line per regime, median and 95% interval, the half of the start distance marked),
# 5_05_halving (halving time per bin and regime, median and 95% interval over draws; censored limits drawn at 1,000 y).
suppressPackageStartupMessages({ library(data.table); library(here) }); source(here::here("R", "analysis", "engine_long.R")); l5_fig_setup(); FD <- file.path(LR_DIR, "5_05_figures")
cv <- fread(file.path(LR_DIR, "5_05_distance_curves.csv")); ht <- fread(file.path(LR_DIR, "5_05_halving.csv")); RL <- function(x) factor(L5_RLAB[x], L5_RLAB); CC <- setNames(L5_RCOL, L5_RLAB)
bl <- function(b, z) sprintf("%s (GDD %+.2f SD)", b, z); cv[, `:=`(regime = RL(regime), panel = bl(bin, zg))]
h0 <- cv[t == 0, .(half = 0.5 * median(point), panel = panel[1]), by = .(bin)]
p <- ggplot(cv[t <= 300], aes(t, median, colour = regime, fill = regime)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.1, colour = NA) + geom_line(linewidth = 0.5) + facet_wrap(~panel, nrow = 1) + scale_colour_manual(values = CC, name = NULL) + scale_fill_manual(values = CC, name = NULL) +
  labs(x = "Years", y = "Distance to the steady state (total variation)") + theme(legend.position = "bottom"); l5_save(p, FD, "5_05_distance_curves", 12, 3.8)
d <- copy(ht)[, `:=`(regime = RL(regime), panel = bl(bin, zg))]; cl <- function(v) pmin(v, 1000); p <- ggplot(d, aes(panel, cl(median), colour = regime)) + geom_pointrange(aes(ymin = cl(lo), ymax = cl(hi)), position = position_dodge(0.6), size = 0.3) + scale_colour_manual(values = CC, name = NULL) +
  labs(x = NULL, y = "Halving time (years)") + theme(legend.position = "bottom", axis.text.x = element_text(angle = 25, hjust = 1)); l5_save(p, FD, "5_05_halving", 8, 4)
