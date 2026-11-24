# 5_04b_entropy_figures.R -- Step 4 row 4: figures of the system entropy (reads only; after 5_04_entropy.R). Run: Rscript R/analysis/5_04b_entropy_figures.R
# Figures (5_long_run/5_04_figures/): 5_04_entropy (undisturbed analytic; regimes with the undisturbed destination mix weighted by the regime's pi = composition-based, complete), 5_04_simulated (simulated entropy, partial sum over states with at least 100 moves),
# 5_04_masked (share of pi left out of the simulated sum).
suppressPackageStartupMessages({ library(data.table); library(here) }); source(here::here("R", "analysis", "engine_long.R")); l5_fig_setup(); FD <- file.path(LR_DIR, "5_04_figures")
t <- fread(file.path(LR_DIR, "5_04_entropy.csv")); RL <- function(x) factor(L5_RLAB[x], L5_RLAB); CC <- setNames(L5_RCOL, L5_RLAB); R4 <- c("observed", "fire_pest", "harvest", "heavy_to_light")
mkp <- function(d, ylab, nm, w = 7, h = 4.5) { p <- ggplot(d, aes(zg, median, colour = regime, fill = regime)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.5) + scale_colour_manual(values = CC, name = NULL) + scale_fill_manual(values = CC, name = NULL) +
  scale_x_continuous(breaks = -2:2) + labs(x = "GDD (SD)", y = ylab) + theme(legend.position = "bottom"); l5_save(p, FD, nm, w, h) }
mkp(t[(measure == "entropy" & regime == "undisturbed") | (measure == "entropy_composition" & regime %in% R4)][, regime := RL(regime)], "System entropy (nats)", "5_04_entropy")
mkp(t[(measure == "entropy" & regime == "undisturbed") | (measure == "entropy_sim" & regime %in% R4)][, regime := RL(regime)], "System entropy, states with 100 or more moves (nats)", "5_04_simulated")
d <- t[measure == "masked_pi" & regime %in% c("undisturbed_simulated", R4)][, regime := factor(ifelse(regime == "undisturbed_simulated", "Undisturbed", L5_RLAB[regime]), L5_RLAB)]; d[, `:=`(median = 100 * median, lo = 100 * lo, hi = 100 * hi)]
mkp(d, "Stand-years in states with fewer than 100 moves (%)", "5_04_masked")
