# ==============================================================================
# 4_04b_pathway_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 4: figures of the pathway probabilities (reads only).
# Run from the project root:  Rscript R/analysis/4_04b_pathway_figures.R      (after 4_04_pathways.R)
# Style as rows 1-3. Figures (data-output/<RUN_TAG>/analysis/4_process/4_04_figures/); columns = route (the group k entered before the target j), panels = target j (and horizon); grey = undefined (the stand starts in j or in k)
# or, for shares, fewer than 5% of stands reach j:
#   4_04_matrix_state_joint, 4_04_matrix_group_joint   probability of passing through k before entering j and entering j by 10 / 25 / 50 y (percent of stands; reference, point estimate), with the last column "all routes" = F_j (row 3)
#   4_04_matrix_state_share, 4_04_matrix_group_share   share of the stands that reach j by t that came through k (percent; reference, point estimate)
#   4_04_effect_matrix_{state,group}_{joint,share}_{gdd_m1,gdd_p1}   GDD -1 / +1 SD minus reference, percentage points (median over draws; bold = 95% interval excludes 0)
#   4_04_evolution_state_<j>   probability over 10 / 25 / 50 y per start state, one line per route (and F_j in black), reference solid, GDD -1 dashed, GDD +1 dotted (point estimate; only three time points: the pathway field is not saved every 5 y)
#   4_04_dist_effect_matrix_{state,group}_joint_<type>_<j>   probability after a disturbance event minus undisturbed, percentage points, panels = time since disturbance d = 0 / 10 / 25 / 40 y and horizon (24 figures; shares and the GDD interaction are in the tables only)
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); FD <- file.path(OUT, "4_04_figures"); dir.create(FD, showWarnings = FALSE)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
TG4 <- c("boreal", "pioneer", "temperate", "regen"); JT <- c("temperate", "boreal", "pioneer"); ALL <- "all routes"
TCOL <- c(boreal = "#08306B", pioneer = "#E6B800", temperate = "#B2182B", regen = "#777777", `all routes` = "black")
HL <- c(`10` = "After 10 years", `25` = "After 25 years", `50` = "After 50 years"); SL <- c(gdd_m1 = "GDD -1 SD", gdd_p1 = "GDD +1 SD"); DV <- c(0, 10, 25, 40)
TL <- c(fire = "Fire", pest = "Pest outbreak", harv_light = "Light harvest", harv_heavy = "Heavy harvest"); JL <- function(j) factor(paste("Enters", j), paste("Enters", JT))
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
pct <- function(v, th = 0.5) ifelse(is.na(v) | abs(v) < th, "", sprintf("%d", as.integer(sign(v) * floor(abs(v) + 0.5))))
MTH <- theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
SEQ <- function(nm) scale_fill_gradient(low = "white", high = "#08519c", limits = c(0, 100), trans = "sqrt", breaks = c(0, 5, 25, 50, 100), name = nm, na.value = "grey85")
EFF <- function(lim) scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = "Change (percentage points)", na.value = "grey85")
ts <- fread(file.path(OUT, "4_04_pathway_by_state.csv")); tg <- fread(file.path(OUT, "4_04_pathway_by_group.csv")); ds <- fread(file.path(OUT, "4_04_diff_by_state.csv")); dg <- fread(file.path(OUT, "4_04_diff_by_group.csv"))
vs <- fread(file.path(OUT, "4_04_dist_diff_by_state.csv")); vg <- fread(file.path(OUT, "4_04_dist_diff_by_group.csv"))
stopifnot(nrow(ts) > 0, nrow(tg) > 0, nrow(ds) > 0, nrow(dg) > 0, nrow(vs) > 0, nrow(vg) > 0)
LV <- list(state = list(T = ts, D = ds, V = vs, key = "start", rows = ORDER, rl = function(x) factor(lab(x), rev(lab(ORDER))), fw = 3.0, h = 9.4, hd = 3.4),
           group = list(T = tg, D = dg, V = vg, key = "start_group", rows = TG4, rl = function(x) factor(x, rev(TG4)), fw = 3.5, h = 5, hd = 3.6))

for (lv in names(LV)) { L <- LV[[lv]]; k <- L$key
  # ---- reference matrices: joint (with the F column) and share ---
  a <- rbind(L$T[scenario == "reference" & measure == "joint", c(k, "route", "target", "horizon", "point"), with = FALSE][, v := 100 * point],
             unique(L$T[scenario == "reference" & measure == "F_target", c(k, "target", "horizon", "point"), with = FALSE], by = c(k, "target", "horizon"))[, `:=`(route = ALL, v = 100 * point)], fill = TRUE)
  a <- merge(CJ(r_ = L$rows, route = c(TG4, ALL), target = JT, horizon = c(10L, 25L, 50L)) |> setnames("r_", k), a[, c(k, "route", "target", "horizon", "v"), with = FALSE], by = c(k, "route", "target", "horizon"), all.x = TRUE)
  a[, `:=`(o = L$rl(get(k)), x = factor(route, c(TG4, ALL)), pn = JL(target), hz = factor(HL[as.character(horizon)], HL))]
  sv(ggplot(a, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = !is.na(v) & v > 40), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ("Stands (%)") +
       facet_grid(hz ~ pn) + labs(x = "Group entered first (route)", y = "From", caption = "Probability of entering the group on top by that time after passing through the group below; last column: any route. Grey: the stand starts in either group.") + MTH, sprintf("4_04_matrix_%s_joint", lv), 11, L$h)
  b <- L$T[scenario == "reference" & measure == "share", c(k, "route", "target", "horizon", "point", "reportable"), with = FALSE][, v := ifelse(reportable == 1, 100 * point, NA_real_)]
  b <- merge(CJ(r_ = L$rows, route = TG4, target = JT, horizon = c(10L, 25L, 50L)) |> setnames("r_", k), b[, c(k, "route", "target", "horizon", "v"), with = FALSE], by = c(k, "route", "target", "horizon"), all.x = TRUE)
  b[, `:=`(o = L$rl(get(k)), x = factor(route, TG4), pn = JL(target), hz = factor(HL[as.character(horizon)], HL))]
  sv(ggplot(b, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = !is.na(v) & v > 40), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ("Of the stands that entered (%)") +
       facet_grid(hz ~ pn) + labs(x = "Group entered first (route)", y = "From", caption = "Share of the stands that entered the group on top that had passed through the group below (shares of different routes do not add to 100). Grey: undefined, or fewer than 5% of stands enter.") + MTH, sprintf("4_04_matrix_%s_share", lv), 11, L$h)
  # ---- GDD effect matrices ---
  for (ms in c("joint", "share")) { e <- L$D[measure == ms]; e[, v := ifelse(reportable == 1, median, NA_real_)]; lim <- max(abs(e$v), na.rm = TRUE)
    for (sc in names(SL)) { f <- merge(CJ(r_ = L$rows, route = TG4, target = JT, horizon = c(10L, 25L, 50L)) |> setnames("r_", k), e[scenario == sc, c(k, "route", "target", "horizon", "v", "lo", "hi"), with = FALSE], by = c(k, "route", "target", "horizon"), all.x = TRUE)
      f[, `:=`(excl = !is.na(v) & (lo > 0 | hi < 0), o = L$rl(get(k)), x = factor(route, TG4), pn = JL(target), hz = factor(HL[as.character(horizon)], HL))]
      sv(ggplot(f, aes(x, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), fontface = ifelse(excl, "bold", "plain"), colour = !is.na(v) & abs(v) > 0.6 * lim), size = L$fw, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
           EFF(lim) + facet_grid(hz ~ pn) + labs(x = "Group entered first (route)", y = "From", title = SL[[sc]], caption = "Compared with the reference. Grey: undefined, or fewer than 5% of stands enter.") + MTH, sprintf("4_04_effect_matrix_%s_%s_%s", lv, ms, sc), 11, L$h) } } }

# ---- evolution over 10 / 25 / 50 y (state level, point estimate) ---------------------------------------------------------------------------------------------------------------
for (j in JT) { d <- rbind(ts[measure == "joint" & target == j, .(scenario, start, line = route, horizon, v = 100 * point)], unique(ts[measure == "F_target" & target == j, .(scenario, start, horizon, point)], by = c("scenario", "start", "horizon"))[, .(scenario, start, line = ALL, horizon, v = 100 * point)])
  d[, `:=`(line = factor(line, c(TG4, ALL)), sc = factor(scenario, c("reference", "gdd_m1", "gdd_p1")), panel = factor(lab(start), lab(ORDER)), g_ = paste(line, scenario))]
  sv(ggplot(d, aes(horizon, v, colour = line, linetype = sc, group = g_)) + geom_line(linewidth = 0.55) + geom_point(size = 0.8) + scale_colour_manual(values = TCOL, name = "Route", drop = FALSE) + scale_linetype_manual(values = c(reference = "solid", gdd_m1 = "dashed", gdd_p1 = "dotted"), labels = c(reference = "Reference", gdd_m1 = "GDD -1 SD", gdd_p1 = "GDD +1 SD"), name = NULL) +
       facet_wrap(~panel, ncol = 5) + scale_x_continuous(breaks = c(10, 25, 50)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) + labs(x = "Years since the start", y = sprintf("Stands that entered %s (%%)", j), caption = "Coloured: after passing through that group first; black: any route. A line is missing where the stand starts in either group.") +
       theme(legend.position = "right"), sprintf("4_04_evolution_state_%s", j), 13, 7.6) }

# ---- disturbance: probability after a disturbance event minus undisturbed -----------------------------------------------------------------------------------------------------------
for (lv in names(LV)) { L <- LV[[lv]]; k <- L$key; v <- L$V[measure == "joint"]; v[, w := ifelse(reportable == 1, median, NA_real_)]; lim <- max(abs(v$w), na.rm = TRUE)
  for (tp_ in names(TL)) for (j in JT) { e <- v[type == tp_ & target == j]
    f <- merge(CJ(r_ = L$rows, route = setdiff(TG4, j), d = DV, horizon = c(10L, 25L, 50L)) |> setnames("r_", k), e[, c(k, "route", "d", "horizon", "w", "lo", "hi"), with = FALSE], by = c(k, "route", "d", "horizon"), all.x = TRUE)
    f[, `:=`(excl = !is.na(w) & (lo > 0 | hi < 0), o = L$rl(get(k)), x = factor(route, TG4), pn = factor(sprintf("%d y after the event", d), sprintf("%d y after the event", DV)), hz = factor(HL[as.character(horizon)], HL))]
    sv(ggplot(f, aes(x, o, fill = w)) + geom_tile(colour = "white") + geom_text(aes(label = pct(w), fontface = ifelse(excl, "bold", "plain"), colour = !is.na(w) & abs(w) > 0.6 * lim), size = L$fw - 0.4, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
         EFF(lim) + facet_grid(hz ~ pn) + labs(x = "Group entered first (route)", y = "From", title = sprintf("%s: entering %s after passing through the group on the x axis, compared with no disturbance", TL[[tp_]], j), caption = "Grey: the stand starts in either group.") + MTH, sprintf("4_04_dist_effect_matrix_%s_joint_%s_%s", lv, tp_, j), 11.5, if (lv == "state") 9.6 else 6.2) } }
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
