# ==============================================================================
# 2_07b_gdd_disturbance_effect.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 7b: the disturbance effect at GDD z = -1 / 0 / +1.
# Run from the project root:  Rscript R/analysis/2_07b_gdd_disturbance_effect.R   (after 2_06b)
#
# HR_d(z, tau) = exp( beta_d + beta_GDDxd * z + c_d * log(tau + 1) ): hazard of a disturbed stand over that of an undisturbed stand, per route and disturbance type, at GDD
#   z (in SD of the z-scored GDD; 0 = mean, so z = 0 is exactly the 2_06b value) and tau years since disturbance.
# Choices (Lukas, 18 Nov 2026): (1) quantity as above, z = -1, 0, +1; (2) matrices at tau = 10 y only (one figure per disturbance, three panels z = -1, 0, +1); group
#   forests, group-pair forests and tables at tau = 1, 10, 25, 50 y for each z; (3) a cell is marked "+" and drawn lighter when tau is outside the 5th-95th percentile of the
#   TSD at the route's events (as 2_06b) OR z is outside the 5th-95th percentile of GDD (z-score) in the route's disturbed at-risk intervals (origin state, disturbance flag
#   on; as R/14 A5); both flags are in the table; (4) per route, z and tau: t test of log HR = 0 (09 / A5 convention: beta, interaction and c covariance, Rubin with B from the INLA
#   means of the used fits), raw p, Benjamini-Hochberg within disturbance type x z x tau; (5) groups as in 2_06b (six groupings, n in every cell, median log HR over the
#   group's routes in each of the 2,000 joint draws, 95% interval over the draws).
# Routes: as 2_06b (light harvest 68, heavy harvest 67, fire 14, pest 28; regen->sugar_maple light / heavy harvest and other_temperate->yellow_birch heavy harvest excluded).
# Checks (script stops otherwise): the linear combination reproduces the 09 rows "<d>_vs_none z=-1/0/1 tau=1/10/30/60y" (log HR 1e-6, CI 1e-3); draw point = linear combination
#   (1e-9) at all z and tau; z = 0 equals the 2_06b table (1e-9); route counts 14 / 28 / 68 / 67.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_07b_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L; TAU <- c(1, 10, 25, 50); Z <- c(-1, 0, 1); TAU_MAT <- 10
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
DT <- c(fire = "fire", pest = "pest", harv_light = "light harvest", harv_heavy = "heavy harvest")
TERMS <- list(fire = c("fire_f", "gdd_x_fire", "tsd_fire"), pest = c("pest_f", "gdd_x_pest", "tsd_pest"),
              harv_light = c("harv_light", "gdd_x_harv_light", "tsd_harv_light"), harv_heavy = c("harv_heavy", "gdd_x_harv_heavy", "tsd_harv_heavy"))
NEXP <- c(fire = 14L, pest = 28L, harv_light = 68L, harv_heavy = 67L)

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
dist_C <- function(d, z, tau) { C <- cbind(1, z, f_tsd(tau)); colnames(C) <- TERMS[[d]]; C }


# ---- check against 09 ---------------------------------------------------------------------------------------------------------------------------------------------
chk <- hrf[grepl("^(fire|pest|harv_light|harv_heavy)_vs_none z=", contrast) & is.na(bound)]
chk[, `:=`(z = as.numeric(sub(".* z=(-?[0-9]+) .*", "\\1", contrast)), tau = as.numeric(sub(".*tau=([0-9]+)y", "\\1", contrast)))]
mine <- chk[, { r <- lincomb(label[1], dist_C(dist[1], z, tau)); .(z, tau, est = r$est, lo = r$lo, hi = r$hi, log_hr, lhl = log(hr_lo), lhh = log(hr_hi)) }, by = .(label, dist)]
dm <- mine[, .(est = max(abs(est - log_hr)), lo = max(abs(lo - lhl)), hi = max(abs(hi - lhh)))]
cat(sprintf("check vs 09 (%d contrasts): max |diff| log HR %.2e, lower %.2e, upper %.2e\n", nrow(mine), dm$est, dm$lo, dm$hi)); stopifnot(dm$est < 1e-6, dm$lo < 1e-3, dm$hi < 1e-3)

# ---- routes and observed TSD ranges (as 2_06b) ------------------------------------------------------------------------------------------------------------------------
rt <- rbindlist(lapply(names(DT), function(d) { x <- hrf[contrast == paste0(d, "_tsd_coef") & is.na(bound), .(label, tsd_ev_p05, tsd_ev_p95)]; x[, dist := d]; x }))
bad <- hrf[!is.na(bound), unique(paste(label, dist))]; rt <- rt[!paste(label, dist) %in% bad]
stopifnot(all(rt[, .N, by = dist][match(names(NEXP), dist), N] == NEXP), !anyNA(rt$tsd_ev_p05))
rt <- merge(rt, tr0[, .(label, from)], by = "label")

# ---- observed GDD range (z-score) in the route's disturbed at-risk intervals (as R/14 A5) --------------------------------------------------------------------------------
iv <- readRDS(file.path(TABLE_DIR, "visit_intervals.rds")); setDT(iv)
sc <- readRDS(file.path(FIT_DIR, "scaling.rds")); gmean <- sc[var == "gdd_3", mean]; gsd <- sc[var == "gdd_3", sd]
flag_on <- list(fire = quote(fire == 1), pest = quote(pest == 1), harv_light = quote(harv == 1), harv_heavy = quote(harv == 2))
zr <- rbindlist(lapply(names(DT), function(d) iv[eval(flag_on[[d]]), .(dist = d, z_p05 = quantile((gdd_3 - gmean) / gsd, .05, na.rm = TRUE), z_p95 = quantile((gdd_3 - gmean) / gsd, .95, na.rm = TRUE), n_risk_int = .N), by = .(from = state_start)]))
rt <- merge(rt, zr, by = c("from", "dist"), all.x = TRUE)

# ---- per route, z and tau --------------------------------------------------------------------------------------------------------------------------------------------------
GR <- CJ(z = Z, tau = TAU)
LC <- rbindlist(lapply(seq_len(nrow(rt)), function(i) { r <- lincomb(rt$label[i], dist_C(rt$dist[i], GR$z, GR$tau)); cbind(rt[i], GR, r) }))
LC[, `:=`(p = 2 * pt(-abs(est / se), df), mult = exp(est), ci_lo = exp(lo), ci_hi = exp(hi), outside_tsd = tau < tsd_ev_p05 | tau > tsd_ev_p95, outside_gdd = is.na(z_p05) | z < z_p05 | z > z_p95)]
LC[, outside := outside_tsd | outside_gdd]
LC[, q_BH := p.adjust(p, "BH"), by = .(dist, z, tau)]
LC[, `:=`(excludes_1 = p < 0.05, excludes_1_BH = q_BH < 0.05, direction = fifelse(p >= 0.05, "unclear", fifelse(est > 0, "above 1", "below 1")))]
LC <- merge(LC[, !"from"], tr0, by = "label"); LC[, disturbance := factor(DT[dist], levels = DT)]
b6 <- fread(file.path(OUT, "2_06b_hr_by_transition.csv")); j <- merge(LC[z == 0, .(disturbance = as.character(disturbance), label, tau, est)], b6[, .(disturbance, label, tau, est6 = est)], by = c("disturbance", "label", "tau"))
stopifnot(nrow(j) == nrow(LC[z == 0]), max(abs(j$est - j$est6)) < 1e-9); cat("check passed: z = 0 equals the 2_06b table\n")
fwrite(LC[order(disturbance, z, tau, match(from, ORDER), match(to, ORDER)), .(disturbance, z, tau, label, class, from, to, move, thermal, tolerance, mult, ci_lo, ci_hi, est, se, df, p, q_BH, excludes_1, excludes_1_BH,
       direction, outside_observed_range = outside, outside_tsd_range = outside_tsd, outside_gdd_range = outside_gdd, tsd_events_p05 = tsd_ev_p05, tsd_events_p95 = tsd_ev_p95, gdd_z_p05 = z_p05, gdd_z_p95 = z_p95)],
       file.path(OUT, "2_07b_hr_by_transition.csv"))

# ---- joint draws of log HR(z, tau) per route -------------------------------------------------------------------------------------------------------------------------------
LH <- function(d, z, tau) { x <- rt[dist == d]; g <- function(k) t(vapply(x$label, function(lb) m$PAR[[lb]][, TERMS[[d]][k]], numeric(1 + N_DRAW)))
  L <- g(1) + g(2) * z + g(3) * f_tsd(tau); rownames(L) <- x$label; L }
for (d in names(DT)) for (zz in Z) for (tt in TAU) { L <- LH(d, zz, tt); w <- LC[dist == d & z == zz & tau == tt]; stopifnot(max(abs(L[w$label, 1] - w$est)) < 1e-9) }
cat("check passed: draw point estimates = linear combination at all z and tau, all four disturbances\n")

# ---- groups ---------------------------------------------------------------------------------------------------------------------------------------------------------------
GL <- c("all routes", "origin thermal group", "origin shade tolerance", "type of move", "thermal group pair", "tolerance group pair")
grp <- rbindlist(list(tr0[, .(grouping = "all routes", group = "all routes", label)], tr0[, .(grouping = "origin thermal group", group = thermal, label)],
           tr0[!is.na(tolerance), .(grouping = "origin shade tolerance", group = tolerance, label)], tr0[, .(grouping = "type of move", group = move, label)],
           tr0[, .(grouping = "thermal group pair", group = paste(thermal, "to", thermal_to), label)],
           tr0[!is.na(tolerance) & !is.na(tolerance_to), .(grouping = "tolerance group pair", group = paste(tolerance, "to", tolerance_to), label)]))
gs <- rbindlist(lapply(names(DT), function(d) rbindlist(lapply(Z, function(zz) rbindlist(lapply(TAU, function(tt) { L <- LH(d, zz, tt); w <- LC[dist == d & z == zz & tau == tt]
  grp[label %in% rownames(L), { l <- label; v <- exp(apply(L[l, , drop = FALSE], 2, median)); i <- match(l, w$label)
    .(n_routes = length(l), n_class_B = sum(CLSMAP[l] == "B"), n_class_C = sum(CLSMAP[l] == "C"), n_in_observed_range = sum(!w$outside[i]), n_above_1 = sum(w$direction[i] == "above 1"), n_below_1 = sum(w$direction[i] == "below 1"), n_unclear = sum(w$direction[i] == "unclear"),
      mult_median_of_routes = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975), median_of_draws = median(v[-1]))}, by = .(grouping, group)][, `:=`(disturbance = DT[[d]], z = zz, tau = tt)] }))))))
gs[, `:=`(grouping = factor(grouping, levels = GL), disturbance = factor(disturbance, levels = DT))]; setorder(gs, disturbance, z, tau, grouping, group)
gs[, class_composition := cc_text(n_class_B, n_class_C, n_routes)]; fwrite(gs, file.path(OUT, "2_07b_hr_by_group.csv"))

# ---- figures ---------------------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
fmt <- function(x) fifelse(x >= 100, sprintf("%.0f", x), fifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x)))
ZL <- c(`-1` = "GDD 1 SD below the mean", `0` = "mean GDD", `1` = "GDD 1 SD above the mean")
CAPS <- c(2, 3, 4, 5, 10, 20, 50, 100, 200, 500); cap_hr <- CAPS[which(CAPS >= exp(quantile(abs(LC[tau == TAU_MAT, est]), 0.95)))[1]]; cap <- log(cap_hr)
heat <- function(dd) { w <- LC[disturbance == dd & tau == TAU_MAT]; g <- CJ(from = ORDER, to = ORDER, z = Z)[from != to]
  g <- merge(g, w[, .(from, to, z, mult, excludes_1, outside)], by = c("from", "to", "z"), all.x = TRUE); g <- merge(g, unique(tr0[, .(from, to)])[, ok := TRUE], by = c("from", "to"), all.x = TRUE)
  g[, `:=`(status = fcase(is.na(ok), "notmod", is.na(mult), "noterm", default = "value"), v = log(mult), from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER), z_f = factor(ZL[as.character(z)], levels = ZL))]
  g[, `:=`(txt = paste0(fmt(mult), fifelse(outside %in% TRUE, "+", "")), txtcol = fifelse(status == "value" & abs(v) / cap > 0.65, fifelse(outside %in% TRUE, "grey85", "white"), fifelse(outside %in% TRUE, "grey45", "black")))]
  ggplot(g, aes(to, from)) + geom_tile(data = g[status != "value"], fill = "grey92", colour = "white") + geom_tile(data = g[status == "value"], aes(fill = v), colour = "white") +
    geom_text(data = g[status == "value"], aes(label = txt, colour = txtcol, fontface = ifelse(excludes_1, "bold", "plain")), size = 1.9) + scale_colour_identity() + corner_cls(g[status == "value"]) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish, breaks = log(c(1 / cap_hr, 1 / sqrt(cap_hr), 1, sqrt(cap_hr), cap_hr)),
                         labels = function(x) sprintf("%g", signif(exp(x), 2)), name = "hazard ratio\n(log scale)") +
    scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() + facet_wrap(~ z_f, nrow = 2) +
    labs(x = "destination", y = "origin", title = sprintf("Effect of %s on the hazard %d years after the disturbance, by GDD", as.character(dd), TAU_MAT),
         subtitle = sprintf("hazard ratio against undisturbed; bold = 95%% CI excludes 1; + (lighter) = outside the observed range of time since disturbance or of GDD for the route; grey = no term or not identified; colour capped at %g and %g", 1 / cap_hr, cap_hr)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 6), axis.text.y = element_text(size = 6), panel.grid = element_blank()) }
for (dd in DT) save_fig(heat(dd), sprintf("2_07b_hr_heatmap_%s", gsub(" ", "_", dd)), 14, 13)
PAL <- c(`1` = "#fdae61", `10` = "#d7191c", `25` = "#2c7bb6", `50` = "#1a1a6c"); gs[, tau_f := factor(tau, levels = TAU)]
ZN <- c(`-1` = "gddminus1", `0` = "gdd0", `1` = "gddplus1")
fore <- function(fd, rowvar, title, zz) { fd <- copy(fd); fd[, grp_f := factor(group, levels = rev(unique(c("all routes", "boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant", "out of regen", "into regen", "between states"))))]
  fd <- fd[!is.na(grp_f)]; kc <- intersect(c("disturbance", "grouping", "row"), names(fd)); fd[, nx := max(hi), by = c(kc, "group")]
  ggplot(fd, aes(mult_median_of_routes, grp_f, colour = tau_f)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25, linewidth = 0.4, position = position_dodge(width = 0.7)) +
    geom_text(data = unique(fd[, c(kc, "grp_f", "n_routes", "n_class_B", "n_class_C", "nx"), with = FALSE]), aes(x = nx, y = grp_f, label = paste0("n=", n_routes, cc_sfx(n_class_B, n_class_C))), inherit.aes = FALSE, hjust = -0.25, size = 2.2, colour = "grey30") +
    scale_colour_manual(values = PAL, name = "years since\ndisturbance") + guides(colour = guide_legend(reverse = TRUE)) + scale_x_log10(labels = function(x) as.character(signif(x, 3)), expand = expansion(mult = c(0.05, 0.3))) + scale_y_discrete(labels = lab) +
    labs(x = "median hazard ratio of the group's routes (log scale)", y = NULL, title = sprintf("%s: %s", title, ZL[[as.character(zz)]]), subtitle = "median over the routes of the group, 95% interval over the draws; n = routes in the group") + theme(strip.text.y = element_text(angle = 0, hjust = 0)) +
    facet_grid(rowvar, scales = "free", space = "free_y") }
for (zz in Z) {
  save_fig(fore(gs[z == zz & grouping %in% GL[1:4]], grouping ~ disturbance, "Disturbance effect over time since disturbance, by group", zz), sprintf("2_07b_hr_forest_groups_%s", ZN[[as.character(zz)]]), 13, 8.5)
  pp <- gs[z == zz & grouping %in% GL[5:6]][, c("o", "d") := tstrsplit(as.character(group), " to ", fixed = TRUE)]
  pp[, row := factor(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ..."), levels = unique(paste(fifelse(grouping == "thermal group pair", "thermal: ", "tolerance: "), o, "to ...")[order(grouping, match(o, c("boreal", "pioneer", "temperate", "regen", "intolerant", "intermediate", "tolerant")))]))]
  pp[, group := d]
  save_fig(fore(pp, row ~ disturbance, "Disturbance effect, by origin and destination group", zz), sprintf("2_07b_hr_forest_group_pairs_%s", ZN[[as.character(zz)]]), 13, 20) }

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------------------
print(LC[, .(routes = uniqueN(label), outside_n = sum(outside), outside_gdd_n = sum(outside_gdd), ci_above_1 = sum(direction == "above 1"), ci_below_1 = sum(direction == "below 1"), unclear = sum(direction == "unclear"),
             BH_up = sum(excludes_1_BH & est > 0), BH_down = sum(excludes_1_BH & est < 0), median_HR = median(mult)), by = .(disturbance, z, tau)][order(disturbance, z, tau)], digits = 3, nrows = 100)
print(gs[grouping == "all routes", .(disturbance, z, tau, n_routes, n_in_observed_range, mult = mult_median_of_routes, lo, hi)], digits = 3, nrows = 100)
