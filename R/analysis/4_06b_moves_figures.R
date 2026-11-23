# ==============================================================================
# 4_06b_moves_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 6: figures of the number of moves and returns (reads only).
# Run from the project root:  Rscript R/analysis/4_06b_moves_figures.R      (after 4_06_moves.R)
# Figures (data-output/<RUN_TAG>/analysis/4_process/4_06_figures/); columns = horizon 10 / 25 / 50 y, rows = start state or start group; point estimate for the reference, median over draws for the effects:
#   4_06_matrix_{state,group_thermal,group_tolerance}_prob    P(at least 1 move), P(at least 2 moves), P(return to the start state) (percent of stands)
#   4_06_matrix_{state,group_thermal,group_tolerance}_moves   expected number of moves
#   4_06_effect_matrix_{state,group_thermal,group_tolerance}_{prob,moves}   GDD -1 / +1 SD minus reference (percentage points; moves); bold = 95% interval excludes 0
#   4_06_evolution_state      the four quantities over 10 / 25 / 50 y, one line per start state, one column per scenario (three time points only)
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); FD <- file.path(OUT, "4_06_figures"); dir.create(FD, showWarnings = FALSE)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
PAL <- c(regen = "#777777", jack_pine = "#9E9A2B", white_spruce = "#6BAED6", black_spruce = "#08306B", fir = "#238B45", white_birch = "#A6761D", trembling_aspen = "#FD8D3C", other_pioneer = "#E6B800",
         yellow_birch = "#E7298A", red_maple = "#CB181D", sugar_maple = "#7A0177", cedar = "#66C2A4", other_temperate = "#9E9AC8")
SL <- c(gdd_m1 = "GDD -1 SD", gdd_p1 = "GDD +1 SD", reference = "Reference"); PL <- c(P_ge1 = "At least 1 move", P_ge2 = "At least 2 moves", P_return = "Returned to the start state")
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
MTH <- theme(panel.grid = element_blank(), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
pct <- function(v, th = 0.5) ifelse(is.na(v) | abs(v) < th, "", sprintf("%d", as.integer(sign(v) * floor(abs(v) + 0.5)))); dec <- function(v, th = 0.05) ifelse(is.na(v) | abs(v) < th, "", sprintf("%.1f", v))
ts <- fread(file.path(OUT, "4_06_moves_by_state.csv")); tg <- fread(file.path(OUT, "4_06_moves_by_group.csv")); ds <- fread(file.path(OUT, "4_06_diff_by_state.csv")); dg <- fread(file.path(OUT, "4_06_diff_by_group.csv"))
stopifnot(nrow(ts) > 0, nrow(tg) > 0, nrow(ds) > 0, nrow(dg) > 0)
SEQ <- scale_fill_gradient(low = "white", high = "#08519c", limits = c(0, 100), trans = "sqrt", breaks = c(0, 5, 25, 50, 100), name = "Stands (%)", na.value = "grey85")
SEQM <- function(mx) scale_fill_gradient(low = "white", high = "#08519c", limits = c(0, mx), name = "Expected number of moves", na.value = "grey85")
EFF <- function(lim, nm) scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = nm, na.value = "grey85")
LV <- list(state = list(T = ts, D = ds, key = "start", rows = ORDER, rl = function(x) factor(lab(x), rev(lab(ORDER))), fw = 3.2, h = 5.6),
           group_thermal = list(T = tg[grouping == "thermal"], D = dg[grouping == "thermal"], key = "start_group", rows = c("boreal", "pioneer", "temperate", "regen"), rl = function(x) factor(x, rev(c("boreal", "pioneer", "temperate", "regen"))), fw = 3.6, h = 3.2),
           group_tolerance = list(T = tg[grouping == "tolerance"], D = dg[grouping == "tolerance"], key = "start_group", rows = c("intolerant", "intermediate", "tolerant"), rl = function(x) factor(x, rev(c("intolerant", "intermediate", "tolerant"))), fw = 3.6, h = 2.8))
for (lv in names(LV)) { L <- LV[[lv]]; k <- L$key; cap <- if (lv == "state") NULL else "Start-group values are medians over the group's start states."
  a <- L$T[scenario == "reference" & measure %in% names(PL)][, `:=`(v = 100 * point, o = L$rl(get(k)), pn = factor(PL[measure], PL), x = factor(horizon))]
  sv(ggplot(a, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = v > 40), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ + facet_wrap(~pn, nrow = 1) +
       labs(x = "Years since the start", y = "From", caption = paste(c("Share of stands, undisturbed, GDD 0. Returns are under-predicted about 2x, so the last panel is a lower bound.", cap), collapse = " ")) + MTH, sprintf("4_06_matrix_%s_prob", lv), 9.5, L$h)
  b <- L$T[scenario == "reference" & measure == "E_N"][, `:=`(v = point, o = L$rl(get(k)), x = factor(horizon))]
  sv(ggplot(b, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = dec(v), colour = v > 0.55 * max(v)), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQM(max(b$v)) +
       labs(x = "Years since the start", y = "From", caption = paste(c("Expected number of moves, undisturbed, GDD 0.", cap), collapse = " ")) + MTH, sprintf("4_06_matrix_%s_moves", lv), 4.2, L$h)
  e <- L$D[measure %in% names(PL) & scenario %in% c("gdd_m1", "gdd_p1")][, `:=`(excl = lo > 0 | hi < 0, o = L$rl(get(k)), pn = factor(PL[measure], PL), x = factor(horizon), sc = factor(SL[scenario], SL[1:2]))]; lim <- max(abs(e$median))
  sv(ggplot(e, aes(x, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * lim), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
       EFF(lim, "Change (percentage points)") + facet_grid(sc ~ pn) + labs(x = "Years since the start", y = "From", caption = paste(c("Compared with the reference.", cap), collapse = " ")) + MTH, sprintf("4_06_effect_matrix_%s_prob", lv), 9.5, L$h * 1.7)
  m <- L$D[measure == "E_N" & scenario %in% c("gdd_m1", "gdd_p1")][, `:=`(excl = lo > 0 | hi < 0, o = L$rl(get(k)), x = factor(horizon), sc = factor(SL[scenario], SL[1:2]))]; lm <- max(abs(m$median))
  sv(ggplot(m, aes(x, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(abs(median) < 0.005, "", sprintf("%.2f", median)), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * lm), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
       EFF(lm, "Change in expected moves") + facet_grid(. ~ sc) + labs(x = "Years since the start", y = "From", caption = paste(c("Compared with the reference.", cap), collapse = " ")) + MTH, sprintf("4_06_effect_matrix_%s_moves", lv), 6.2, L$h) }
d <- rbind(ts[measure %in% c("E_N", names(PL)), .(scenario, start, horizon, measure, v = ifelse(measure == "E_N", point, 100 * point))])[, `:=`(sc = factor(SL[scenario], SL[c("reference", "gdd_m1", "gdd_p1")]), pn = factor(ifelse(measure == "E_N", "Expected number of moves", PL[measure]), c("Expected number of moves", PL)), st = factor(start, ORDER))]
sv(ggplot(d, aes(horizon, v, colour = st, group = st)) + geom_line(linewidth = 0.55) + geom_point(size = 0.8) + scale_colour_manual(values = PAL, labels = lab, name = "Start state") + facet_grid(pn ~ sc, scales = "free_y") + scale_x_continuous(breaks = c(10, 25, 50)) +
     labs(x = "Years since the start", y = "Moves, or percent of stands", caption = "Point estimates, three time points only.") + theme(legend.position = "right"), "4_06_evolution_state", 10.5, 8.6)
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
