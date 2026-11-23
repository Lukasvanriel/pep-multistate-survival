# ==============================================================================
# 4_03b_first_passage_figures.R -- Chapter 2 analysis, section 4 (Step 3), row 3: figures of the first passage into a group (reads only).
# Run from the project root:  Rscript R/analysis/4_03b_first_passage_figures.R      (after 4_03_first_passage.R)
# Style as rows 1-2. Figures (data-output/<RUN_TAG>/analysis/4_process/4_03_figures/):
#   4_03_matrix_state_{thermal,tolerance}           F at 10 / 25 / 50 y, start state (From) x target group (To), reference, point estimate, percent of stands (values below 0.5 not printed); grey = the stand starts in the group
#   4_03_matrix_group_{thermal,tolerance}           same for start groups (median over the group's start states)
#   4_03_effect_matrix_state_{thermal,tolerance}    GDD -1 / +1 SD minus reference (percentage points, median over draws; bold = 95% interval excludes 0; values below 0.5 in size not printed)
#   4_03_effect_matrix_group_{thermal,tolerance}    same for start groups
#   4_03_curves_{thermal,tolerance}_{reference,gdd_m1,gdd_p1}   share of stands that have entered each target group, every 5 y from 0 to 50 y, one panel per start state, point estimate, one line per target group
# Checks (stop otherwise): `gfe_t` at 10 / 25 / 50 y equals the 4_03 tables (point row); curves start at 0 and do not decrease.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); SIM <- file.path(OUT, "sim"); FD <- file.path(OUT, "4_03_figures"); dir.create(FD, showWarnings = FALSE)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
TCOL <- list(thermal = c(boreal = "#08306B", pioneer = "#E6B800", temperate = "#B2182B", regen = "#777777"), tolerance = c(intolerant = "#E6B800", intermediate = "#7570B3", tolerant = "#1B9E77"))   # thermal as 0_02 / 0_04
HL <- c(`10` = "After 10 years", `25` = "After 25 years", `50` = "After 50 years"); SL <- c(gdd_m1 = "GDD -1 SD", gdd_p1 = "GDD +1 SD")
TG <- list(thermal = c("boreal", "pioneer", "temperate", "regen"), tolerance = c("intolerant", "intermediate", "tolerant")); SGL <- TG
sv <- function(p, nm, w, h) { cat("figure", nm, "\n"); ggsave(file.path(FD, paste0(nm, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(FD, paste0(nm, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
pct <- function(v, th = 0.5) ifelse(is.na(v) | abs(v) < th, "", sprintf("%d", as.integer(sign(v) * floor(abs(v) + 0.5))))
st <- fread(file.path(OUT, "4_03_first_passage_by_state.csv")); sd_ <- fread(file.path(OUT, "4_03_diff_by_state.csv"))
gr <- fread(file.path(OUT, "4_03_first_passage_by_group.csv")); gd <- fread(file.path(OUT, "4_03_diff_by_group.csv"))
SEQ <- scale_fill_gradient(low = "white", high = "#08519c", limits = c(0, 100), trans = "sqrt", breaks = c(0, 5, 25, 50, 100), name = "Stands that entered (%)", na.value = "grey85")
EFF <- function(lim) scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = "Change (percentage points)", na.value = "grey85")
MTH <- theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 0, hjust = 0.5), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
for (g in names(TG)) {
  # ---- reference matrices (state rows; undefined cells = start inside the group: grey) ---
  a <- st[scenario == "reference" & grouping == g]; grid <- CJ(start = ORDER, target = TG[[g]], horizon = c(10L, 25L, 50L)); a <- merge(grid, a[, .(start, target, horizon, point)], by = c("start", "target", "horizon"), all.x = TRUE)
  a[, `:=`(v = 100 * point, o = factor(lab(start), rev(lab(ORDER))), d = factor(target, TG[[g]]), hz = factor(HL[as.character(horizon)], HL))]
  sv(ggplot(a, aes(d, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = !is.na(v) & v > 40), size = 3, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ +
       facet_wrap(~hz, ncol = 3) + labs(x = "Group entered", y = "From", caption = "Grey: the stand starts in the group.") + MTH, sprintf("4_03_matrix_state_%s", g), if (g == "thermal") 10 else 8.5, 5.4)
  b <- gr[scenario == "reference" & grouping == g]; grid <- CJ(start_group = SGL[[g]], target = TG[[g]], horizon = c(10L, 25L, 50L)); b <- merge(grid, b[, .(start_group, target, horizon, point)], by = c("start_group", "target", "horizon"), all.x = TRUE)
  b[, `:=`(v = 100 * point, o = factor(start_group, rev(SGL[[g]])), d = factor(target, TG[[g]]), hz = factor(HL[as.character(horizon)], HL))]
  sv(ggplot(b, aes(d, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = pct(v), colour = !is.na(v) & v > 40), size = 3.5, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + SEQ +
       facet_wrap(~hz, ncol = 3) + labs(x = "Group entered", y = "From", caption = "Grey: the stands start in the group. Start-group values are medians over the group's start states.") + MTH, sprintf("4_03_matrix_group_%s", g), if (g == "thermal") 9 else 8, 3.6)
  # ---- GDD effect matrices ---
  e <- sd_[grouping == g]; grid <- CJ(start = ORDER, target = TG[[g]], horizon = c(10L, 25L, 50L), scenario = names(SL)); e <- merge(grid, e, by = c("start", "target", "horizon", "scenario"), all.x = TRUE)
  e[, `:=`(excl = !is.na(lo) & (lo > 0 | hi < 0), o = factor(lab(start), rev(lab(ORDER))), d = factor(target, TG[[g]]), hz = factor(HL[as.character(horizon)], HL), sc = factor(SL[scenario], SL))]; lim <- max(abs(e$median), na.rm = TRUE)
  sv(ggplot(e, aes(d, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = !is.na(median) & abs(median) > 0.6 * lim), size = 3, show.legend = FALSE) +
       scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + EFF(lim) + facet_grid(sc ~ hz) + labs(x = "Group entered", y = "From", caption = "Grey: the stand starts in the group.") + MTH, sprintf("4_03_effect_matrix_state_%s", g), if (g == "thermal") 10 else 8.5, 9.4)
  f <- gd[grouping == g]; grid <- CJ(start_group = SGL[[g]], target = TG[[g]], horizon = c(10L, 25L, 50L), scenario = names(SL)); f <- merge(grid, f, by = c("start_group", "target", "horizon", "scenario"), all.x = TRUE)
  f[, `:=`(excl = !is.na(lo) & (lo > 0 | hi < 0), o = factor(start_group, rev(SGL[[g]])), d = factor(target, TG[[g]]), hz = factor(HL[as.character(horizon)], HL), sc = factor(SL[scenario], SL))]; l2 <- max(abs(f$median), na.rm = TRUE)
  sv(ggplot(f, aes(d, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = pct(median), fontface = ifelse(excl, "bold", "plain"), colour = !is.na(median) & abs(median) > 0.6 * l2), size = 3.5, show.legend = FALSE) +
       scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + EFF(l2) + facet_grid(sc ~ hz) + labs(x = "Group entered", y = "From", caption = "Grey: the stands start in the group. Start-group values are medians over the group's start states.") + MTH, sprintf("4_03_effect_matrix_group_%s", g), if (g == "thermal") 9 else 8, 5) }

# ---- curves: share of stands that have entered each target group, every 5 y --------------------------------------------------------------------------------------
TT <- seq(5, 50, 5); CV <- list(); chk <- TRUE
for (s in c("reference", "gdd_m1", "gdd_p1")) { x <- readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", s))); n <- x$settings$n
  for (o in ORDER) { r <- x$res[[o]]; gt <- r$gfe_t; GN <- dimnames(gt)[[2]]; stopifnot(identical(dimnames(gt)[[3]], as.character(TT)))
    for (q in seq_along(GN)) { gg <- sub(":.*$", "", GN[q]); tg <- sub("^[a-z]+: ", "", GN[q]); if (o %in% x$groups$groups[[GN[q]]]) next
      p <- c(0, gt[1, q, ] / n); chk <- chk && all(diff(p) >= 0)
      CV[[length(CV) + 1L]] <- data.table(scenario = s, grouping = gg, start = o, target = tg, t = c(0, TT), p = p) } } }
CV <- rbindlist(CV); stopifnot(chk)
cmp <- merge(CV[scenario == "reference" & t %in% c(10, 25, 50), .(start, grouping, target, horizon = as.integer(t), p)], st[scenario == "reference", .(start, grouping, target, horizon, point)], by = c("start", "grouping", "target", "horizon"))
stopifnot(nrow(cmp) == nrow(st[scenario == "reference"]), max(abs(cmp$p - cmp$point)) < 1e-12)
for (g in names(TG)) for (s in c("reference", "gdd_m1", "gdd_p1")) { d <- CV[scenario == s & grouping == g][, `:=`(target = factor(target, TG[[g]]), panel = factor(lab(start), lab(ORDER)))]
  sv(ggplot(d, aes(t, p, colour = target)) + geom_line(linewidth = 0.6) + scale_colour_manual(values = TCOL[[g]], name = "Group entered", drop = FALSE) + facet_wrap(~panel, ncol = 5) +
       scale_x_continuous(breaks = c(0, 25, 50)) + scale_y_continuous(labels = scales::percent, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) + labs(x = "Years since the start", y = "Share of stands that have entered the group", caption = "A line is missing where the stand starts in the group.") +
       theme(legend.position = "right"), sprintf("4_03_curves_%s_%s", g, s), 13, 7.6) }
cat("figures:", length(list.files(FD, "png$")), "png in", FD, "\n")
