# ==============================================================================
# 4_01b_composition_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 1: figures of the composition at 10 / 25 / 50 y (reads only).
# Run from the project root:  Rscript R/analysis/4_01b_composition_figures.R      (after 4_01_composition.R)
# Style as Step 2 (theme_bw 9, From / To matrices, blue-white-red for changes, bold = 95% interval excludes 0, PNG + cairo PDF); colours of the thermal groups as 0_02 / 0_04.
# Figures (data-output/<RUN_TAG>/analysis/4_process/4_01_figures/):
#   4_01_matrix_state_reference            P_ij at 10 / 25 / 50 y, start state (From) x state (To), reference, point estimate, percent of stands (values below 0.5 not printed)
#   4_01_matrix_group_{thermal,tolerance}_reference    same for start groups (median over the group's start states) and destination groups
#   4_01_effect_matrix_state               GDD -1 / +1 SD minus reference (percentage points, median over draws; bold = 95% interval excludes 0; values below 0.5 in size not printed)
#   4_01_effect_matrix_group_{thermal,tolerance}       same for groups
#   4_01_evolution_{reference,gdd_m1,gdd_p1}    share of stands in each state every 5 y from 0 to 50 y, one panel per start state, point estimate (sums to 1), one colour per state (palette PAL of R/13_fig_helpers.R, copied), regen on top, legend on the right
# Checks (stop otherwise): `occ_t` at 10 / 25 / 50 y equals `occ` (point row); the stack sums to 1 at every time; matrix values equal the CSV tables.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); SIM <- file.path(OUT, "sim"); FD <- file.path(OUT, "4_01_figures"); dir.create(FD, showWarnings = FALSE)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
PAL <- c(regen = "#777777", jack_pine = "#9E9A2B", white_spruce = "#6BAED6", black_spruce = "#08306B", fir = "#238B45", white_birch = "#A6761D", trembling_aspen = "#FD8D3C", other_pioneer = "#E6B800",
         yellow_birch = "#E7298A", red_maple = "#CB181D", sugar_maple = "#7A0177", cedar = "#66C2A4", other_temperate = "#9E9AC8")   # state colours of R/13_fig_helpers.R (copied; old scripts are read-only references)
GCOL <- c(boreal = "#08306B", pioneer = "#E6B800", regen = "#777777", temperate = "#B2182B")
HL <- c(`10` = "After 10 years", `25` = "After 25 years", `50` = "After 50 years"); SL <- c(gdd_m1 = "GDD -1 SD", gdd_p1 = "GDD +1 SD")
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
pct <- function(v, th = 0.5) ifelse(abs(v) < th, "", sprintf("%d", as.integer(sign(v) * floor(abs(v) + 0.5))))   # round half away from zero (no "0" or "-0" cells)
st <- fread(file.path(OUT, "4_01_occupancy_by_state.csv")); sd_ <- fread(file.path(OUT, "4_01_diff_by_state.csv"))
gr <- fread(file.path(OUT, "4_01_occupancy_by_group.csv")); gd <- fread(file.path(OUT, "4_01_diff_by_group.csv"))
SEQ <- function(lim = 100) scale_fill_gradient(low = "white", high = "#08519c", limits = c(0, lim), trans = "sqrt", breaks = c(0, 5, 25, 50, 100), name = "Stands (%)")
MTH <- theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))

# ---- reference matrices -----------------------------------------------------------------------------------------------------------------------------------
a <- st[scenario == "reference"][, `:=`(v = 100 * point, o = factor(lab(start), rev(lab(ORDER))), d = factor(lab(dest), lab(ORDER)), hz = factor(HL[as.character(horizon)], HL))]
sv(ggplot(a, aes(d, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = v > 40), size = 2, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ() + facet_wrap(~hz, ncol = 3) + labs(x = "To", y = "From") + MTH,
   "4_01_matrix_state_reference", 15, 6.3)
GL <- list(thermal = c("boreal", "pioneer", "temperate", "regen"), tolerance = c("intolerant", "intermediate", "tolerant", "other_temperate", "regen"))
SGL <- list(thermal = GL$thermal, tolerance = GL$tolerance[1:3])
for (g in names(GL)) { b <- gr[grouping == g & scenario == "reference"][, `:=`(v = 100 * point, o = factor(lab(start_group), rev(lab(SGL[[g]]))), d = factor(lab(dest_group), lab(GL[[g]])), hz = factor(HL[as.character(horizon)], HL))]
  sv(ggplot(b, aes(d, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = v > 40), size = 3, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ() + facet_wrap(~hz, ncol = 3) + labs(x = "To", y = "From") + MTH + theme(axis.text.x = element_text(angle = 0, hjust = 0.5)),
     sprintf("4_01_matrix_group_%s_reference", g), 11, if (g == "thermal") 3.6 else 3.2) }

# ---- GDD effect matrices ------------------------------------------------------------------------------------------------------------------------------------
EFF <- function(lim) scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = "Change (percentage points)")
e <- sd_[, `:=`(excl = lo > 0 | hi < 0, o = factor(lab(start), rev(lab(ORDER))), d = factor(lab(dest), lab(ORDER)), hz = factor(HL[as.character(horizon)], HL), sc = factor(SL[scenario], SL))]
lim <- max(abs(e$median)); sv(ggplot(e, aes(d, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * lim), size = 2, show.legend = FALSE) +
   scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + EFF(lim) + facet_grid(sc ~ hz) + labs(x = "To", y = "From") + MTH, "4_01_effect_matrix_state", 15, 11.5)
for (g in names(GL)) { b <- gd[grouping == g][, `:=`(excl = lo > 0 | hi < 0, o = factor(lab(start_group), rev(lab(SGL[[g]]))), d = factor(lab(dest_group), lab(GL[[g]])), hz = factor(HL[as.character(horizon)], HL), sc = factor(SL[scenario], SL))]
  l <- max(abs(b$median)); sv(ggplot(b, aes(d, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * l), size = 3, show.legend = FALSE) +
     scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + EFF(l) + facet_grid(sc ~ hz) + labs(x = "To", y = "From") + MTH + theme(axis.text.x = element_text(angle = 0, hjust = 0.5)), sprintf("4_01_effect_matrix_group_%s", g), 11, if (g == "thermal") 5.6 else 5) }

# ---- evolution over time from each start state --------------------------------------------------------------------------------------------------------------
TT <- seq(5, 50, 5); EV <- list()
for (s in c("reference", "gdd_m1", "gdd_p1")) { x <- readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", s))); n <- x$settings$n
  for (o in ORDER) { r <- x$res[[o]]; ot <- r$occ_t; stopifnot(identical(dimnames(ot)[[3]], as.character(TT)), all(ot[1, , c("10", "25", "50")] == r$occ[1, , ]), all(colSums(ot[1, , ]) == n))
    m <- cbind(`0` = tabulate(match(o, ORDER), nS) * n, ot[1, , ]) / n; EV[[length(EV) + 1L]] <- data.table(scenario = s, start = o, dest = rep(ORDER, ncol(m)), t = rep(c(0, TT), each = nS), p = as.vector(m)) } }
EV <- rbindlist(EV); stopifnot(abs(EV[, sum(p), by = .(scenario, start, t)]$V1 - 1) < 1e-12)
chk <- merge(EV[t == 50 & scenario == "reference", .(start, dest, p)], st[scenario == "reference" & horizon == 50, .(start, dest, point)], by = c("start", "dest")); stopifnot(max(abs(chk$p - chk$point)) < 1e-12)
stopifnot(setequal(names(PAL), ORDER))
EV[, `:=`(dest = factor(dest, ORDER), panel = factor(lab(start), lab(ORDER)))]
for (s in c("reference", "gdd_m1", "gdd_p1")) sv(ggplot(EV[scenario == s], aes(t, p, fill = dest, group = dest)) + geom_area(colour = "white", linewidth = 0.1, outline.type = "lower") +
   scale_fill_manual(values = PAL, labels = lab(ORDER), name = "State at time t", guide = guide_legend(reverse = FALSE)) + facet_wrap(~panel, ncol = 5) + scale_x_continuous(breaks = c(0, 25, 50), expand = expansion(mult = c(0.04, 0.05))) +
   scale_y_continuous(labels = scales::percent, expand = c(0, 0)) + labs(x = "Years since the start", y = "Share of stands") + theme(legend.position = "right", panel.grid.minor = element_blank()), sprintf("4_01_evolution_%s", s), 16, 9.5)
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
