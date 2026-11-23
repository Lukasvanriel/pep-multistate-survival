# ==============================================================================
# 4_05b_balance_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 5: figures of the balance point along GDD (reads only).
# Run from the project root:  Rscript R/analysis/4_05b_balance_figures.R      (after 4_05_balance.R)
# Figures (data-output/<RUN_TAG>/analysis/4_process/4_05_figures/); rows = pair, columns = horizon 10 / 25 / 50 y:
#   4_05_F_curves     first passage F_A->B (solid) and F_B->A (dashed) along GDD, median over draws with 95% interval (percent of stands)
#   4_05_difference   D = F_A->B - F_B->A (percentage points), median with 95% interval; zero line; points = where the median curve crosses 0; shaded band = grid values where the interval includes 0 (balance zone)
#   4_05_balance_by_horizon   crossing of the median curve with 0 against the horizon, one panel per pair (open symbol = more than one crossing; none drawn where D does not change sign in the observed range)
# GDD axis in standard deviations of plot GDD (0 = mean); the Step 2 contrasts -1 / +1 are marked by ticks.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); FD <- file.path(OUT, "4_05_figures"); dir.create(FD, showWarnings = FALSE)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
TCOL <- c(boreal = "#08306B", pioneer = "#E6B800", temperate = "#B2182B", regen = "#777777"); HL <- c(`10` = "After 10 years", `25` = "After 25 years", `50` = "After 50 years")
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
cu <- fread(file.path(OUT, "4_05_curve.csv")); fg <- fread(file.path(OUT, "4_05_F_by_group.csv")); ba <- fread(file.path(OUT, "4_05_balance.csv"))
PL <- function(a, b) sprintf("%s - %s", a, b); cu[, `:=`(hz = factor(HL[as.character(horizon)], HL), pr = factor(PL(group_A, group_B), unique(PL(group_A, group_B))))]; ba[, `:=`(hz = factor(HL[as.character(horizon)], HL), pr = factor(PL(group_A, group_B), levels(cu$pr)))]
PRS <- unique(cu[, .(pair, group_A, group_B)]); fg[, hz := factor(HL[as.character(horizon)], HL)]
fa <- rbindlist(lapply(seq_len(nrow(PRS)), function(i) { a <- PRS$group_A[i]; b <- PRS$group_B[i]; rbind(fg[start_group == a & target == b][, `:=`(dir = sprintf("%s to %s", a, b), pr = PL(a, b))], fg[start_group == b & target == a][, `:=`(dir = sprintf("%s to %s", b, a), pr = PL(a, b))]) }))
fa[, `:=`(pr = factor(pr, levels(cu$pr)), lt = ifelse(sub(" to .*$", "", dir) == sub(" - .*$", "", pr), "A to B", "B to A"))]
RB <- scale_x_continuous(breaks = -2:2, minor_breaks = NULL)
sv(ggplot(fa, aes(gdd, 100 * median, colour = start_group, fill = start_group, linetype = lt)) + geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.6) + facet_grid(pr ~ hz) + RB +
     scale_colour_manual(values = TCOL, name = "Starting in") + scale_fill_manual(values = TCOL, name = "Starting in") + scale_linetype_manual(values = c(`A to B` = "solid", `B to A` = "dashed"), name = "Passage (first to second group in the label)") +
     labs(x = "GDD (SD)", y = "Stands that entered the other group (%)", caption = "Median over draws with 95% interval; start group = median over its start states.") + theme(legend.position = "bottom"), "4_05_F_curves", 10.5, 8.6)
xz <- rbindlist(lapply(seq_len(nrow(ba)), function(i) { z <- cu[pair == ba$pair[i] & horizon == ba$horizon[i], gdd]; d <- cu[pair == ba$pair[i] & horizon == ba$horizon[i], median]; ok <- which(!is.na(d) & d != 0); s <- sign(d[ok]); k <- which(s[-1] != s[-length(s)]); a <- ok[k]; b <- ok[k + 1L]
  if (!length(k)) return(NULL); data.table(pair = ba$pair[i], horizon = ba$horizon[i], x = z[a] - d[a] * (z[b] - z[a]) / (d[b] - d[a]), n = length(k)) }))
if (nrow(xz)) xz[, `:=`(hz = factor(HL[as.character(horizon)], HL), pr = factor(ba$pr[match(pair, ba$pair)], levels(cu$pr)))]
cu[, zone := lo <= 0 & hi >= 0]
sv(ggplot(cu, aes(gdd, median)) + geom_hline(yintercept = 0, colour = "grey40") + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#6BAED6", alpha = 0.35) + geom_line(linewidth = 0.6, colour = "#08306B") + geom_point(data = cu[zone == TRUE], aes(y = 0), shape = "|", size = 3, colour = "grey30") +
     { if (nrow(xz)) geom_point(data = xz, aes(x, 0), shape = 21, fill = "white", size = 2.4, stroke = 0.9) } + facet_grid(pr ~ hz) + RB + labs(x = "GDD (SD)", y = "F first group to second group minus the reverse (percentage points)",
     caption = "Median over draws with 95% interval. Open circle: the median curve crosses 0 (balance point). Ticks on the zero line: GDD values where the interval includes 0 (balance zone). Above 0: passage from the first group named in the pair label into the second is the more likely direction.") +
     theme(plot.caption = element_text(size = 7)), "4_05_difference", 10.5, 8.6)
if (nrow(xz)) sv(ggplot(xz, aes(horizon, x, shape = n > 1)) + geom_line(aes(group = pair), colour = "grey70") + geom_point(size = 2.4, fill = "white", stroke = 0.9, colour = "#08306B") + scale_shape_manual(values = c(`FALSE` = 19, `TRUE` = 21), guide = "none") + facet_wrap(~pr, nrow = 1) + scale_x_continuous(breaks = c(10, 25, 50)) +
     labs(x = "Years since the start", y = "GDD at which the median curve crosses 0 (SD)", caption = "Open symbol: more than one crossing (all listed in 4_05_balance.csv)."), "4_05_balance_by_horizon", 9, 3.6)
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
