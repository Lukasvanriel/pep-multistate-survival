# ==============================================================================
# 2_06b_disturbance_effect.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 6b: the disturbance effect at a time since disturbance (TSD).
# Run from the project root:  Rscript R/analysis/2_06b_disturbance_effect.R   (after 2_06a)
#
# HR_d(tau) = exp( beta_d + c_d * log(tau + 1) ): hazard of a disturbed stand over that of an undisturbed stand, per route and disturbance type, at GDD z = 0 (mean;
#   the GDD dependence is row 7), tau in years since the disturbance. beta_d and c_d are the raw parameters of 2_06a.
# Choices (Lukas, 18 Nov 2026): (1) tau = 1, 10, 25, 50 y (the horizon points of the later composition rows); (2) a value at a tau outside the 5th-95th percentile of
#   the TSD at the route's events (hazard_ratios_final: tsd_ev_p05 / p95) is marked "+" and drawn lighter; (3) per route and tau: t test of log HR = 0 with the SE and
#   df of the 09 / A5 convention (beta-c covariance included; Rubin with B from the INLA means of the used fits), raw p, Benjamini-Hochberg within disturbance type x tau;
#   (4) "decay" = no new test: a label per route from 6a ("fades": beta and c of opposite sign and c's 95% CI excludes 0 [6a t test]; "strengthens": same sign and
#   c's CI excludes 0; "no clear change"), plus a continuous decay plot of the group-median HR over tau = 0-50 y (solid inside the observed TSD range of the group,
#   dashed outside) for type of move and origin thermal group; (5) groups for each disturbance type and tau: all routes, origin thermal group, origin tolerance group,
#   type of move, thermal group pair, tolerance group pair; every cell with its n; group summary = median log HR over the group's routes in every one of the 2,000
#   joint draws (same draws as 2_01 - 2_06a), 95% interval over the draws; (6) figures: one heatmap per tau (4 panels), forests of the group medians at the four tau,
#   group-pair forests, decay curves, tables.
# Routes: those with a TSD term. Excluded: other_temperate->yellow_birch heavy harvest (main term only, no c). regen->sugar_maple (class B; no undisturbed events, so the old R/12 A5
#   convention gave only a one-sided bound) is INCLUDED since the checker fix of 18 Nov (from the pooled model terms), flagged class B. Light harvest 69, heavy harvest 68.
# Checks (script stops otherwise): the linear combination reproduces the 09 rows "<d>_vs_none z=0 tau=1/10/30/60y" (log HR 1e-6, CI 1e-3); draw point = linear
#   combination point (1e-9); route counts 14 / 28 / 68 / 67.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_06b_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L; TAU <- c(1, 10, 25, 50); TCURVE <- seq(0, 50, by = 0.5)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
DT <- c(fire = "fire", pest = "pest", harv_light = "light harvest", harv_heavy = "heavy harvest")
TERMS <- list(fire = c("fire_f", "gdd_x_fire", "tsd_fire"), pest = c("pest_f", "gdd_x_pest", "tsd_pest"),
              harv_light = c("harv_light", "gdd_x_harv_light", "tsd_harv_light"), harv_heavy = c("harv_heavy", "gdd_x_harv_heavy", "tsd_harv_heavy"))
NEXP <- c(fire = 14L, pest = 28L, harv_light = 69L, harv_heavy = 68L)

m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); lbs <- m$modelled; stopifnot(length(lbs) == 90L); pooled <- m$pooled
hrf <- fread(file.path(RESULTS_DIR, sprintf("hazard_ratios_%s.csv", RUN_TAG)))
ar <- fread(file.path(RESULTS_DIR, sprintf("alpha_report_%s.csv", RUN_TAG)))
cvl <- readRDS(file.path(RESULTS_DIR, sprintf("pooled_%s_final_cov.rds", RUN_TAG)))
tr0 <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
tr0[, `:=`(class = CLSMAP[label], move = fcase(from == "regen", "out of regen", to == "regen", "into regen", default = "between states"),
           thermal = GRP[from], thermal_to = GRP[to], tolerance = TOL_GROUP[from], tolerance_to = TOL_GROUP[to])]

# ---- linear combination with the 09 / A5 convention (copied from R/14_figures_A5.R lincomb; B from the INLA means of the used fits) ------------------------------------
PE <- lapply(split(pooled[, .(label, parameter, pooled_est)], by = "label", keep.by = FALSE), function(x) setNames(x$pooled_est, x$parameter))
fv  <- fread(file.path(RESULTS_DIR, sprintf("fit_validity_%s.csv", RUN_TAG)))[used == TRUE, .(label, m)]
mir <- rbindlist(lapply(file.path(FIT_DIR, sprintf(c("mi_raw_%s.csv", "mi_raw_redraw_%s.csv"), RUN_TAG)), function(f) if (file.exists(f)) fread(f)[, .(label, m, parameter, est)]))
mir <- unique(mir[fv, on = c("label", "m"), nomatch = NULL], by = c("label", "m", "parameter")); stopifnot(all(mir[, uniqueN(m), by = label]$V1 == 30L))
BI <- lapply(split(mir, by = "label"), function(x) stats::cov(as.matrix(dcast(x, m ~ parameter, value.var = "est")[, -1])))
nu_com <- sapply(lbs, function(lb) max(ar[label == lb, events] - length(cvl[[lb]]$mean), 1))
lincomb <- function(lb, C) {
  mm <- cvl[[lb]]; C <- C[, colnames(C) %in% names(mm$mean), drop = FALSE]; nm <- colnames(C)
  est <- drop(C %*% PE[[lb]][nm]); W <- rowSums((C %*% mm$W[nm, nm, drop = FALSE]) * C); B <- rowSums((C %*% BI[[lb]][nm, nm, drop = FALSE]) * C)
  M <- mm$M; Tt <- W + (1 + 1 / M) * B; r <- ifelse(W > 0, (1 + 1 / M) * B / W, NA_real_); lam <- r / (1 + r)
  nu_old <- ifelse(is.finite(lam) & lam > 0, (M - 1) / lam^2, Inf); nc <- nu_com[[lb]]; nu_obs <- (nc + 1) / (nc + 3) * nc * (1 - lam)
  df <- ifelse(is.finite(nu_old), 1 / (1 / nu_old + 1 / nu_obs), nu_obs); se <- sqrt(Tt); q <- qt(0.975, df)
  data.table(est = est, se = se, df = df, lo = est - q * se, hi = est + q * se) }
dist_C <- function(d, tau) { C <- cbind(1, 0, f_tsd(tau)); colnames(C) <- TERMS[[d]]; C }

# ---- check against 09 ---------------------------------------------------------------------------------------------------------------------------------------------
chk <- hrf[grepl("^(fire|pest|harv_light|harv_heavy)_vs_none z=0 tau=", contrast) & is.na(bound)]
chk[, tau := as.numeric(sub(".*tau=([0-9]+)y", "\\1", contrast))]
mine <- chk[, { r <- lincomb(label[1], dist_C(dist[1], tau)); .(est = r$est, lo = r$lo, hi = r$hi, log_hr, lhl = log(hr_lo), lhh = log(hr_hi)) }, by = .(label, dist, tau)]
dm <- mine[, .(est = max(abs(est - log_hr)), lo = max(abs(lo - lhl)), hi = max(abs(hi - lhh)))]
cat(sprintf("check vs 09 (%d contrasts): max |diff| log HR %.2e, lower %.2e, upper %.2e\n", nrow(mine), dm$est, dm$lo, dm$hi)); stopifnot(dm$est < 1e-6, dm$lo < 1e-3, dm$hi < 1e-3)

# ---- routes, observed TSD ranges, 6a change label ---------------------------------------------------------------------------------------------------------------------
rt <- rbindlist(lapply(names(DT), function(d) { x <- hrf[contrast == paste0(d, "_tsd_coef") & is.na(bound), .(label, tsd_ev_p05, tsd_ev_p95)]; x[, dist := d]; x }))
# regen->sugar_maple (class B, no undisturbed events: the hazard ratio vs undisturbed is a one-sided bound in the old 09 rows) is included from the pooled model terms (checker fix 18 Nov)
stopifnot(all(rt[, .N, by = dist][match(names(NEXP), dist), N] == NEXP), !anyNA(rt$tsd_ev_p05))
sg <- function(d, lb) { b <- pooled[label == lb & parameter == TERMS[[d]][1]]; cc <- pooled[label == lb & parameter == TERMS[[d]][3]]
  p <- 2 * pt(-abs(cc$pooled_est / cc$se), cc$df_br)
  fifelse(p >= 0.05, "no clear change", fifelse(sign(b$pooled_est) != sign(cc$pooled_est), "fades", "strengthens")) }
rt[, change := mapply(sg, dist, label)]

# ---- per route and tau ----------------------------------------------------------------------------------------------------------------------------------------------
LC <- rbindlist(lapply(seq_len(nrow(rt)), function(i) { r <- lincomb(rt$label[i], dist_C(rt$dist[i], TAU)); cbind(rt[i], tau = TAU, r) }))
LC[, `:=`(p = 2 * pt(-abs(est / se), df), mult = exp(est), ci_lo = exp(lo), ci_hi = exp(hi), outside = tau < tsd_ev_p05 | tau > tsd_ev_p95)]
LC[, q_BH := p.adjust(p, "BH"), by = .(dist, tau)]
LC[, `:=`(excludes_1 = p < 0.05, excludes_1_BH = q_BH < 0.05, direction = fifelse(p >= 0.05, "unclear", fifelse(est > 0, "above 1", "below 1")))]
LC <- merge(LC, tr0, by = "label"); LC[, disturbance := factor(DT[dist], levels = DT)]
fwrite(LC[order(disturbance, tau, match(from, ORDER), match(to, ORDER)), .(disturbance, tau, label, class, from, to, move, thermal, tolerance, mult, ci_lo, ci_hi, est, se, df, p, q_BH, excludes_1, excludes_1_BH,
       direction, outside_observed_range = outside, tsd_events_p05 = tsd_ev_p05, tsd_events_p95 = tsd_ev_p95, change_with_time = change)], file.path(OUT, "2_06b_hr_by_transition.csv"))

# ---- joint draws of log HR(tau) per route: beta + c f(tau) --------------------------------------------------------------------------------------------------------------
LH <- function(d, tau) { x <- rt[dist == d]; B <- t(vapply(x$label, function(lb) m$PAR[[lb]][, TERMS[[d]][1]], numeric(1 + N_DRAW))); Cc <- t(vapply(x$label, function(lb) m$PAR[[lb]][, TERMS[[d]][3]], numeric(1 + N_DRAW)))
  L <- B + Cc * f_tsd(tau); rownames(L) <- x$label; L }
for (d in names(DT)) for (tt in TAU) { L <- LH(d, tt); z <- LC[dist == d & tau == tt]; stopifnot(max(abs(L[z$label, 1] - z$est)) < 1e-9) }
cat("check passed: draw point estimates = linear combination at tau = 1, 10, 25, 50 for all four disturbances\n")

# ---- groups ---------------------------------------------------------------------------------------------------------------------------------------------------------
GL <- c("all routes", "origin thermal group", "origin shade tolerance", "type of move", "thermal group pair", "tolerance group pair")
grp <- rbindlist(list(tr0[, .(grouping = "all routes", group = "all routes", label)], tr0[, .(grouping = "origin thermal group", group = thermal, label)],
           tr0[!is.na(tolerance), .(grouping = "origin shade tolerance", group = tolerance, label)], tr0[, .(grouping = "type of move", group = move, label)],
           tr0[, .(grouping = "thermal group pair", group = paste(thermal, "to", thermal_to), label)],
           tr0[!is.na(tolerance) & !is.na(tolerance_to), .(grouping = "tolerance group pair", group = paste(tolerance, "to", tolerance_to), label)]))
gmed <- function(L, l) apply(L[l, , drop = FALSE], 2, median)
gs <- rbindlist(lapply(names(DT), function(d) rbindlist(lapply(TAU, function(tt) { L <- LH(d, tt); z <- LC[dist == d & tau == tt]
  grp[label %in% rownames(L), { l <- label; v <- exp(gmed(L, l)); i <- match(l, z$label); ch <- rt[dist == d][match(l, label), change]
    .(n_routes = length(l), n_class_B = sum(CLSMAP[l] == "B"), n_class_C = sum(CLSMAP[l] == "C"), n_in_observed_range = sum(!z$outside[i]), n_above_1 = sum(z$direction[i] == "above 1"), n_below_1 = sum(z$direction[i] == "below 1"), n_unclear = sum(z$direction[i] == "unclear"),
      n_fades = sum(ch == "fades"), n_strengthens = sum(ch == "strengthens"), n_no_clear_change = sum(ch == "no clear change"),
      mult_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975), median_of_draws = median(v[-1]))}, by = .(grouping, group)][, `:=`(disturbance = DT[[d]], tau = tt)] }))))
gs[, `:=`(grouping = factor(grouping, levels = GL), disturbance = factor(disturbance, levels = DT))]; setorder(gs, disturbance, tau, grouping, group)
gs[, class_composition := cc_text(n_class_B, n_class_C, n_routes)]; fwrite(gs, file.path(OUT, "2_06b_hr_by_group.csv"))

# ---- decay curves (group median over tau = 0-50 y) -----------------------------------------------------------------------------------------------------------------------
CG <- grp[grouping %in% c("type of move", "origin thermal group")]
cv <- rbindlist(lapply(names(DT), function(d) { x <- rt[dist == d]; B <- t(vapply(x$label, function(lb) m$PAR[[lb]][, TERMS[[d]][1]], numeric(1 + N_DRAW))); Cc <- t(vapply(x$label, function(lb) m$PAR[[lb]][, TERMS[[d]][3]], numeric(1 + N_DRAW)))
  rownames(B) <- rownames(Cc) <- x$label
  CG[label %in% x$label, { l <- label; rg <- x[match(l, label), .(a = median(tsd_ev_p05), b = median(tsd_ev_p95))]
    rbindlist(lapply(TCURVE, function(tt) { v <- exp(apply(B[l, , drop = FALSE] + Cc[l, , drop = FALSE] * f_tsd(tt), 2, median)); data.table(tau = tt, mult = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975)) }))[
      , `:=`(n_routes = length(l), n_class_B = sum(CLSMAP[l] == "B"), n_class_C = sum(CLSMAP[l] == "C"), range_lo = rg$a, range_hi = rg$b)] }, by = .(grouping, group)][, disturbance := DT[[d]]] }))
cv[, `:=`(disturbance = factor(disturbance, levels = DT), inrange = tau >= range_lo & tau <= range_hi)]
fwrite(cv, file.path(OUT, "2_06b_decay_curves.csv"))

# ---- figures --------------------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
fmt <- function(x) fifelse(x >= 100, sprintf("%.0f", x), fifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x)))
nolab <- function(x) as.character(signif(x, 3))
CAPS <- c(2, 3, 4, 5, 10, 20, 50, 100, 200, 500); cap_hr <- CAPS[which(CAPS >= exp(quantile(abs(LC$est), 0.95)))[1]]; cap <- log(cap_hr)
heat <- function(dd) { z <- LC[disturbance == dd]; g <- CJ(from = ORDER, to = ORDER, tau = TAU)[from != to]
  g <- merge(g, z[, .(from, to, tau, mult, excludes_1, outside)], by = c("from", "to", "tau"), all.x = TRUE); g <- merge(g, unique(tr0[, .(from, to)])[, ok := TRUE], by = c("from", "to"), all.x = TRUE)
  g[, `:=`(status = fcase(is.na(ok), "notmod", is.na(mult), "noterm", default = "value"), v = log(mult), from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER), tau_f = factor(sprintf("%d %s since disturbance", tau, ifelse(tau == 1, "year", "years")), levels = sprintf("%d %s since disturbance", TAU, ifelse(TAU == 1, "year", "years"))))]
  g[, `:=`(txt = paste0(fmt(mult), fifelse(outside %in% TRUE, "+", "")), txtcol = fifelse(status == "value" & abs(v) / cap > 0.65, fifelse(outside %in% TRUE, "grey85", "white"), fifelse(outside %in% TRUE, "grey45", "black")))]
  ggplot(g, aes(to, from)) + geom_tile(data = g[status != "value"], fill = "grey92", colour = "white") + geom_tile(data = g[status == "value"], aes(fill = v), colour = "white") +
    geom_text(data = g[status == "value"], aes(label = txt, colour = txtcol, fontface = ifelse(excludes_1, "bold", "plain")), size = 1.9) + scale_colour_identity() + corner_cls(g[status == "value"]) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish, breaks = log(c(1 / cap_hr, 1 / sqrt(cap_hr), 1, sqrt(cap_hr), cap_hr)),
                         labels = function(x) sprintf("%g", signif(exp(x), 2)), name = "hazard ratio\n(log scale)") +
    scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() + facet_wrap(~ tau_f, nrow = 2) +
    labs(x = "destination", y = "origin", title = sprintf("Effect of %s on the hazard, by time since disturbance", gsub("_", " ", sub("harv_", "harvest ", as.character(dd)))),
         subtitle = sprintf("hazard ratio against undisturbed at mean GDD; bold = 95%% CI excludes 1; + (lighter) = outside the TSD range of the route's events; grey = no term or not identified; colour capped at %g and %g", 1 / cap_hr, cap_hr)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 6), axis.text.y = element_text(size = 6), panel.grid = element_blank()) }
for (dd in DT) save_fig(heat(dd), sprintf("2_06b_hr_heatmap_%s", gsub(" ", "_", dd)), 14, 13)
PAL <- c(`1` = "#fdae61", `10` = "#d7191c", `25` = "#2c7bb6", `50` = "#1a1a6c")
gs[, tau_f := factor(tau, levels = TAU)]
fore <- function(fd, rowvar, title, w, h) { fd <- copy(fd); fd[, grp_f := factor(group, levels = rev(unique(c("all routes", "boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant", "out of regen", "into regen", "between states"))))]
  fd <- fd[!is.na(grp_f)]; kc <- intersect(c("disturbance", "grouping", "row"), names(fd)); fd[, nx := max(hi), by = c(kc, "group")]
  p <- ggplot(fd, aes(mult_median_of_routes, grp_f, colour = tau_f)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25, linewidth = 0.4, position = position_dodge(width = 0.7)) +
    geom_text(data = unique(fd[, c(kc, "grp_f", "n_routes", "n_class_B", "n_class_C", "nx"), with = FALSE]), aes(x = nx, y = grp_f, label = paste0("n=", n_routes, cc_sfx(n_class_B, n_class_C))), inherit.aes = FALSE, hjust = -0.25, size = 2.2, colour = "grey30") +
    scale_colour_manual(values = PAL, name = "years since\ndisturbance") + guides(colour = guide_legend(reverse = TRUE)) + scale_x_log10(labels = nolab, expand = expansion(mult = c(0.05, 0.3))) + scale_y_discrete(labels = lab) +
    labs(x = "median hazard ratio of the group's routes (log scale)", y = NULL, title = title, subtitle = "median over the routes of the group, 95% interval over the draws; n = routes in the group") + theme(strip.text.y = element_text(angle = 0, hjust = 0))
  p + facet_grid(rowvar, scales = "free", space = "free_y") }
save_fig(fore(gs[grouping %in% GL[1:4]], grouping ~ disturbance, "Disturbance effect over time since disturbance, by group", 13, 8), "2_06b_hr_forest_groups", 13, 8.5)
pp <- gs[grouping %in% GL[5:6]][, c("o", "d") := tstrsplit(as.character(group), " to ", fixed = TRUE)]
pp[, row := factor(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ..."), levels = unique(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ...")[order(grouping, match(o, c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))]))]
pp[, group := d]; save_fig(fore(pp, row ~ disturbance, "Disturbance effect over time since disturbance, by origin and destination group", 13, 15), "2_06b_hr_forest_group_pairs", 13, 16)
curve <- function(gname, title) { d <- cv[grouping == gname]; d[, g := factor(group, levels = unique(c("boreal", "pioneer", "temperate", "regen", "out of regen", "into regen", "between states")))]
  pl <- d[tau == 0][order(g), .(lab = paste0(as.character(disturbance[1]), "\n(n: ", paste0(group, " ", n_routes, cc_sfx(n_class_B, n_class_C), collapse = ", "), ")")), by = disturbance][order(disturbance)]
  d <- merge(d, pl, by = "disturbance"); d[, lab := factor(lab, levels = pl$lab)]
  ggplot(d, aes(tau, mult, colour = g, fill = g)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) +
    geom_line(linetype = "dashed", linewidth = 0.4) + geom_line(data = d[inrange == TRUE], linewidth = 0.9) +
    scale_y_log10(labels = nolab) + scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) + scale_colour_brewer(palette = "Dark2", name = NULL) + scale_fill_brewer(palette = "Dark2", name = NULL) +
    facet_wrap(~ lab, nrow = 1, scales = "free_y") + labs(x = "years since disturbance", y = "median hazard ratio of the group's routes (log scale)", title = title,
      subtitle = "solid: inside the TSD range of the group's events (median of the routes' 5th-95th percentile); dashed: outside; band = 95% interval over the draws; n = routes per group") + theme(legend.position = "bottom") }
save_fig(curve("type of move", "How the disturbance effect changes with time since disturbance, by type of move"), "2_06b_decay_curves_type_of_move", 13, 4.5)
save_fig(curve("origin thermal group", "How the disturbance effect changes with time since disturbance, by origin thermal group"), "2_06b_decay_curves_origin_thermal", 13, 4.5)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------------------
print(LC[, .(routes = uniqueN(label), mult_min = min(mult), mult_median = median(mult), mult_max = max(mult), above_1 = sum(direction == "above 1"), below_1 = sum(direction == "below 1"), unclear = sum(direction == "unclear"),
             BH_up = sum(excludes_1_BH & est > 0), BH_down = sum(excludes_1_BH & est < 0), outside_range = sum(outside)), by = .(disturbance, tau)][order(disturbance, tau)], digits = 3)
print(rt[, .N, by = .(dist, change)][order(dist, change)])
print(gs[grouping %in% GL[1:4], .(disturbance, tau, grouping, group, n_routes, n_in_observed_range, n_above_1, n_below_1, n_unclear, mult = mult_median_of_routes, lo, hi)], digits = 3, nrows = 700)
