# ==============================================================================
# 4_07b_tolerance_shift_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 7: figures of the tolerance shift of moves (reads only).
# Run from the project root:  Rscript R/analysis/4_07b_tolerance_shift_figures.R      (after 4_07_tolerance_shift.R)
# Figures (data-output/<RUN_TAG>/analysis/4_process/4_07_figures/); positive = moves go towards more shade-tolerant states (score units); point estimate for the reference, median over draws for the effects:
#   4_07_matrix_{state,group_thermal,group_tolerance}      jump sum (rows = start state / group, columns = horizon)
#   4_07_excluded_{state,group_thermal,group_tolerance}    share of the expected moves left out because they involve regen or other_temperate (no score)
#   4_07_effect_matrix_{state,group_thermal,group_tolerance}   GDD -1 / +1 SD minus reference (bold = 95% interval excludes 0)
#   4_07_routes_50y           the routes that carry the shift at 50 y per start state: contribution E[N_r] (s_to - s_from) of the five routes with the largest absolute contribution (reference, point estimate)
#   4_07_evolution_state      jump sum over 10 / 25 / 50 y, one line per start state, one column per scenario (three time points only)
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); FD <- file.path(OUT, "4_07_figures"); dir.create(FD, showWarnings = FALSE)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
PAL <- c(regen = "#777777", jack_pine = "#9E9A2B", white_spruce = "#6BAED6", black_spruce = "#08306B", fir = "#238B45", white_birch = "#A6761D", trembling_aspen = "#FD8D3C", other_pioneer = "#E6B800",
         yellow_birch = "#E7298A", red_maple = "#CB181D", sugar_maple = "#7A0177", cedar = "#66C2A4", other_temperate = "#9E9AC8")
SL <- c(gdd_m1 = "GDD -1 SD", gdd_p1 = "GDD +1 SD", reference = "Reference")
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
MTH <- theme(panel.grid = element_blank(), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
dec <- function(v, th = 0.005, f = "%.2f") ifelse(is.na(v) | abs(v) < th, "", sprintf(f, v)); pct <- function(v, th = 0.5) ifelse(is.na(v) | abs(v) < th, "", sprintf("%d", as.integer(sign(v) * floor(abs(v) + 0.5))))
ts <- fread(file.path(OUT, "4_07_shift_by_state.csv")); tg <- fread(file.path(OUT, "4_07_shift_by_group.csv")); ds <- fread(file.path(OUT, "4_07_diff_by_state.csv")); dg <- fread(file.path(OUT, "4_07_diff_by_group.csv")); rs <- fread(file.path(OUT, "4_07_route_by_state.csv"))
stopifnot(nrow(ts) > 0, nrow(tg) > 0, nrow(ds) > 0, nrow(dg) > 0, nrow(rs) > 0)
DIV <- function(lim, nm) scale_fill_gradient2(low = "#1B9E77", mid = "white", high = "#7570B3", limits = c(-lim, lim), name = nm, na.value = "grey85")   # towards intolerant: green, towards tolerant: purple
EFF <- function(lim, nm) scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = nm, na.value = "grey85")
LV <- list(state = list(T = ts, D = ds, key = "start", rl = function(x) factor(lab(x), rev(lab(ORDER))), fw = 3.2, h = 5.6),
           group_thermal = list(T = tg[grouping == "thermal"], D = dg[grouping == "thermal"], key = "start_group", rl = function(x) factor(x, rev(c("boreal", "pioneer", "temperate", "regen"))), fw = 3.6, h = 3.2),
           group_tolerance = list(T = tg[grouping == "tolerance"], D = dg[grouping == "tolerance"], key = "start_group", rl = function(x) factor(x, rev(c("intolerant", "intermediate", "tolerant"))), fw = 3.6, h = 2.8))
for (lv in names(LV)) { L <- LV[[lv]]; k <- L$key
  a <- L$T[scenario == "reference" & measure == "jump_sum"][, `:=`(v = point, o = L$rl(get(k)), x = factor(horizon))]; lim <- max(abs(a$v), na.rm = TRUE)
  b <- L$T[scenario == "reference" & measure == "excluded_share"][, `:=`(v = 100 * point, o = L$rl(get(k)), x = factor(horizon))]
  sv(ggplot(a, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = dec(v), colour = abs(v) > 0.6 * lim), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + DIV(lim, "Jump sum (score units)") +
       labs(x = "Years since the start", y = "From", caption = "Positive (purple): moves towards more shade-tolerant states; negative (green): towards less tolerant. Undisturbed, GDD 0. Moves involving regen or other temperate are not scored.") + MTH, sprintf("4_07_matrix_%s", lv), 4.6, L$h)
  sv(ggplot(b, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = v > 50), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
       scale_fill_gradient(low = "white", high = "#666666", limits = c(0, 100), name = "Moves not scored (%)", na.value = "grey85") + labs(x = "Years since the start", y = "From", caption = "Share of the expected moves that involve regen or other temperate (no score) and are left out of the jump sum.") + MTH, sprintf("4_07_excluded_%s", lv), 4.6, L$h)
  e <- L$D[measure == "jump_sum" & scenario %in% c("gdd_m1", "gdd_p1")][, `:=`(excl = !is.na(lo) & (lo > 0 | hi < 0), o = L$rl(get(k)), x = factor(horizon), sc = factor(SL[scenario], SL[1:2]))]; le <- max(abs(e$median), na.rm = TRUE)
  sv(ggplot(e, aes(x, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = dec(median), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * le), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
       EFF(le, "Change in jump sum (score units)") + facet_grid(. ~ sc) + labs(x = "Years since the start", y = "From", caption = "Compared with the reference; median over draws, bold = 95% interval excludes 0.") + MTH, sprintf("4_07_effect_matrix_%s", lv), 6.2, L$h) }
r <- rs[scenario == "reference" & horizon == 50 & !is.na(contribution_point)][, ac := abs(contribution_point)][order(-ac), head(.SD, 5), by = start][, `:=`(rt = reorder(paste(lab(from), "to", lab(to)), contribution_point), pn = factor(lab(start), lab(ORDER)))]
sv(ggplot(r, aes(contribution_point, rt, fill = contribution_point > 0)) + geom_col() + scale_fill_manual(values = c(`TRUE` = "#7570B3", `FALSE` = "#1B9E77"), guide = "none") + facet_wrap(~pn, scales = "free_y", ncol = 3) +
     labs(x = "Contribution to the jump sum at 50 years (expected moves x score difference)", y = NULL, caption = "Five routes with the largest absolute contribution per start state; routes involving regen or other temperate are not scored. Positive (purple): towards more shade-tolerant.") + theme(axis.text.y = element_text(size = 6)), "4_07_routes_50y", 10.5, 11)
d <- ts[measure == "jump_sum"][, `:=`(sc = factor(SL[scenario], SL[c("reference", "gdd_m1", "gdd_p1")]), st = factor(start, ORDER), v = point)]
sv(ggplot(d, aes(horizon, v, colour = st, group = st)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line(linewidth = 0.55) + geom_point(size = 0.8) + scale_colour_manual(values = PAL, labels = lab, name = "Start state") + facet_wrap(~sc, nrow = 1) + scale_x_continuous(breaks = c(10, 25, 50)) +
     labs(x = "Years since the start", y = "Jump sum (score units)", caption = "Point estimates, three time points only. Positive: towards more shade-tolerant states.") + theme(legend.position = "right"), "4_07_evolution_state", 10.5, 4.2)
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
