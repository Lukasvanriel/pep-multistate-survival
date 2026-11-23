# ==============================================================================
# 4_02b_disturbance_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 2: figures of the composition after a disturbance event (reads only).
# Run from the project root:  Rscript R/analysis/4_02b_disturbance_figures.R      (after 4_02_disturbance.R)
# Style as row 1 (4_01b) and Steps 1-2. Figures (data-output/<RUN_TAG>/analysis/4_process/4_02_figures/), type = fire / pest / harv_light / harv_heavy:
#   4_02_effect_matrix_<type>_<horizon>y    disturbed minus undisturbed occupancy (percentage points, median over draws; bold = 95% interval excludes 0; values below 0.5 in size not printed),
#                                           start state (From) x state (To), one panel per time since disturbance d = 0 / 10 / 25 / 40 y (12 figures)
#   4_02_path_<type>                        path split of P_ii(t): never left / left and came back / in another state, share of stands (point estimate); one panel per start state, rows = 10 / 25 / 50 y,
#                                           bars = undisturbed and d = 0 / 10 / 25 / 40 y (4 figures)
#   4_02_evolution_<type>_d<d>              share of stands in each state every 5 y, one panel per start state, point estimate, one colour per state (as 4_01_evolution; 16 figures)
#   4_02_effect_matrix_group_{thermal,tolerance}_<type>   same for start groups (median over the group's start states) x destination groups; rows = 10 / 25 / 50 y, panels = d (8 figures)
#   4_02_path_group_{thermal,tolerance}_<type>            path split for start groups (median per component, so a bar need not sum to 100%), as the state figure (8 figures)
# Checks (stop otherwise): `occ_t` at 10 / 25 / 50 y equals `occ` (point row) and the stack sums to 1 at every time; path-figure values equal the 4_02 CSV tables and each bar sums to 1.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); SIM <- file.path(OUT, "sim"); FD <- file.path(OUT, "4_02_figures"); dir.create(FD, showWarnings = FALSE)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
PAL <- c(regen = "#777777", jack_pine = "#9E9A2B", white_spruce = "#6BAED6", black_spruce = "#08306B", fir = "#238B45", white_birch = "#A6761D", trembling_aspen = "#FD8D3C", other_pioneer = "#E6B800",
         yellow_birch = "#E7298A", red_maple = "#CB181D", sugar_maple = "#7A0177", cedar = "#66C2A4", other_temperate = "#9E9AC8")   # state colours of R/13_fig_helpers.R (copied)
DT <- c("fire", "pest", "harv_light", "harv_heavy"); DV <- c(0, 10, 25, 40); TL <- c(fire = "Fire", pest = "Pest outbreak", harv_light = "Light harvest", harv_heavy = "Heavy harvest")
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
pct <- function(v, th = 0.5) ifelse(abs(v) < th, "", sprintf("%d", as.integer(sign(v) * floor(abs(v) + 0.5))))
sd_ <- fread(file.path(OUT, "4_02_diff_by_state.csv")); tp <- fread(file.path(OUT, "4_02_path_by_state.csv"))
DL <- function(d) factor(sprintf("%d y after the event", d), sprintf("%d y after the event", DV))
MTH <- theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))

# ---- change matrices ------------------------------------------------------------------------------------------------------------------------------------------
lim <- max(abs(sd_$median))
for (tp_ in DT) for (h in c(10, 25, 50)) { e <- sd_[type == tp_ & horizon == h][, `:=`(excl = lo > 0 | hi < 0, o = factor(lab(start), rev(lab(ORDER))), dd = factor(lab(dest), lab(ORDER)), pn = DL(d))]
  sv(ggplot(e, aes(dd, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * lim), size = 2, show.legend = FALSE) +
     scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = "Change (percentage points)") +
     facet_wrap(~pn, ncol = 4) + labs(x = "To", y = "From", title = sprintf("%s: after %d years, compared with no disturbance", TL[[tp_]], h)) + MTH, sprintf("4_02_effect_matrix_%s_%dy", tp_, h), 17, 6.2) }

# ---- path split --------------------------------------------------------------------------------------------------------------------------------------------------
CL <- c(never_left = "Never left", left_and_back = "Left and came back", elsewhere = "In another state"); CC <- c(never_left = "#08519c", left_and_back = "#9ecae1", elsewhere = "#d9d9d9")
rf <- unique(tp[d == 0, .(type, start, component, horizon, v = ref_point)])[, bar := "none"]; ds <- tp[, .(type, start, component, horizon, v = point, bar = sprintf("%d", d))]
PA <- rbind(rf, ds); BL <- c("none", sprintf("%d", DV))
stopifnot(all(abs(PA[, sum(v), by = .(type, start, horizon, bar)]$V1 - 1) < 1e-12), max(abs(merge(ds, tp[, .(type, start, component, horizon, bar = sprintf("%d", d), point)], by = c("type", "start", "component", "horizon", "bar"))[, v - point])) < 1e-12)
PA[, `:=`(comp = factor(CL[component], rev(CL)), bar = factor(bar, BL), pn = factor(lab(start), lab(ORDER)), hz = factor(sprintf("After %d years", horizon), sprintf("After %d years", c(10, 25, 50))))]
for (tp_ in DT) sv(ggplot(PA[type == tp_], aes(bar, v, fill = comp)) + geom_col(width = 0.85, colour = "white", linewidth = 0.1) + scale_fill_manual(values = setNames(CC, CL[names(CC)]), name = NULL, breaks = unname(CL)) +
   scale_y_continuous(labels = scales::percent, expand = c(0, 0)) + facet_grid(hz ~ pn) + labs(x = "Years since the disturbance (none = undisturbed)", y = "Share of stands", title = sprintf("%s: where stands starting in each state are", TL[[tp_]])) +
   theme(axis.text.x = element_text(size = 6), legend.position = "bottom", panel.grid = element_blank()), sprintf("4_02_path_%s", tp_), 17, 7)

# ---- evolution over time from each start state -------------------------------------------------------------------------------------------------------------------
TT <- seq(5, 50, 5)
for (tp_ in DT) for (d in DV) { x <- readRDS(file.path(SIM, sprintf("sim_disturbance_%s_d%d.rds", tp_, d))); n <- x$settings$n; EV <- list()
  for (o in ORDER) { r <- x$res[[o]]; ot <- r$occ_t; stopifnot(identical(dimnames(ot)[[3]], as.character(TT)), all(ot[1, , c("10", "25", "50")] == r$occ[1, , ]), all(colSums(ot[1, , ]) == n))
    m <- cbind(`0` = tabulate(match(o, ORDER), nS) * n, ot[1, , ]) / n; EV[[o]] <- data.table(start = o, dest = rep(ORDER, ncol(m)), t = rep(c(0, TT), each = nS), p = as.vector(m)) }
  EV <- rbindlist(EV); stopifnot(abs(EV[, sum(p), by = .(start, t)]$V1 - 1) < 1e-12); EV[, `:=`(dest = factor(dest, ORDER), panel = factor(lab(start), lab(ORDER)))]
  sv(ggplot(EV, aes(t, p, fill = dest, group = dest)) + geom_area(colour = "white", linewidth = 0.1, outline.type = "lower") + scale_fill_manual(values = PAL, labels = lab(ORDER), name = "State at time t") +
     facet_wrap(~panel, ncol = 5) + scale_x_continuous(breaks = c(0, 25, 50), expand = expansion(mult = c(0.04, 0.05))) + scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
     labs(x = "Years since the start", y = "Share of stands", title = sprintf("%s, %d years after the event at the start", TL[[tp_]], d)) + theme(legend.position = "right", panel.grid.minor = element_blank()), sprintf("4_02_evolution_%s_d%d", tp_, d), 16, 9.5) }
# ---- groups (as row 1: start group = median over its start states, destination = sum over its states) --------------------------------------------------------------------
gd <- fread(file.path(OUT, "4_02_diff_by_group.csv")); gp <- fread(file.path(OUT, "4_02_path_by_group.csv"))
GL <- list(thermal = c("boreal", "pioneer", "temperate", "regen"), tolerance = c("intolerant", "intermediate", "tolerant", "other_temperate", "regen")); SGL <- list(thermal = GL$thermal, tolerance = GL$tolerance[1:3])
for (g in names(GL)) { limg <- max(abs(gd[grouping == g]$median))
  for (tp_ in DT) { b <- gd[grouping == g & type == tp_][, `:=`(excl = lo > 0 | hi < 0, o = factor(lab(start_group), rev(lab(SGL[[g]]))), dd = factor(lab(dest_group), lab(GL[[g]])), pn = DL(d), hz = factor(sprintf("After %d years", horizon), sprintf("After %d years", c(10, 25, 50))))]
    sv(ggplot(b, aes(dd, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = abs(median) > 0.6 * limg), size = 3, show.legend = FALSE) +
       scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-limg, limg), name = "Change (percentage points)") +
       facet_grid(hz ~ pn) + labs(x = "To", y = "From", title = sprintf("%s: compared with no disturbance", TL[[tp_]])) + MTH + theme(axis.text.x = element_text(angle = 0, hjust = 0.5)), sprintf("4_02_effect_matrix_group_%s_%s", g, tp_), 11, 6.5)
    q <- rbind(unique(gp[grouping == g & type == tp_ & d == 0, .(start_group, component, horizon, v = ref_point, bar = "none")]), gp[grouping == g & type == tp_, .(start_group, component, horizon, v = point, bar = sprintf("%d", d))])
    q[, `:=`(comp = factor(CL[component], rev(CL)), bar = factor(bar, BL), pn = factor(lab(start_group), lab(SGL[[g]])), hz = factor(sprintf("After %d years", horizon), sprintf("After %d years", c(10, 25, 50))))]
    sv(ggplot(q, aes(bar, v, fill = comp)) + geom_col(width = 0.85, colour = "white", linewidth = 0.1) + scale_fill_manual(values = setNames(CC, CL[names(CC)]), name = NULL, breaks = unname(CL)) +
       scale_y_continuous(labels = scales::percent, expand = c(0, 0)) + facet_grid(hz ~ pn) + labs(x = "Years since the disturbance (none = undisturbed)", y = "Share of stands", title = sprintf("%s: where stands starting in each group are", TL[[tp_]]), caption = "Group values are medians over the start states of the group.") +
       theme(legend.position = "bottom", panel.grid = element_blank()), sprintf("4_02_path_group_%s_%s", g, tp_), if (g == "thermal") 9 else 8, 6.5) } }
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
