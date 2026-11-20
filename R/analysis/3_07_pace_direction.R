# Step 2, row 7, script 3_07_pace_direction.R: pace vs direction of the driver effects on the exit hazards (plan, Step 2 row 7, decided 20 Nov).
# h_ij(t) = h_i.(t) x m_ij(t), total exit hazard h_i. = sum_j h_ij, destination mix m_ij = h_ij / h_i.. Split on the hazard scale, on logs: log HR_ij(t) = log(pace_i) + log(direction_ij), exact.
# Per draw, for each driver scenario of row 6 (25) against the reference stand, at time in state t = 10, 25, 50 y (hazards at t, not accumulated):
#   pace_i = h_i.(driver, t) / h_i.(reference, t)   (one value per state);   direction_ij = m_ij(driver, t) / m_ij(reference, t)   (one per destination).
# Scenarios: GDD, CMI, soil at -1 / +1 SD (6a); memory a = 10 / 25 / 40 y, hazards at age a + t vs t (6b); fire, pest, light and heavy harvest at d = 0 / 10 / 25 / 40 y, TSD = d + t (6c).
# Checks: pace x direction_ij = HR_ij(t) from the parameter formula (GDD/CMI/soil exp(beta z); disturbance exp(term + c log(d + t + 1)); memory ((a + t) / t)^(alpha - 1)); sum_j m_ij(reference) x direction_ij = 1;
#   comparison with the Step 1 hazard ratios (2_04, 2_06b) where they exist. Groups as row 6: group value = median over the group's states per draw; type of move for the direction factor only.
# S, CIF and destination shares are not split here (row 6). 2,000 joint draws, seed 20261118, alpha <= 0 redrawn (as rows 1-6). Stages (env STAGE): calc -> figs. Resumable (BUDGET seconds per call): PENDING -> run again.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R")); source(here::here("R", "13_fig_helpers.R"))
STAGE <- Sys.getenv("STAGE", "calc"); BUDGET <- as.numeric(Sys.getenv("BUDGET", "120")); T00 <- Sys.time(); el <- function() as.numeric(difftime(Sys.time(), T00, units = "secs"))
N_DRAW <- 2000L; SEED <- 20261118L; TT <- c(10, 25, 50); CACHE <- file.path(Sys.getenv("HOME"), "cache", "7"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
ROW <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); FD <- file.path(ROW, "3_07_scenarios"); dir.create(FD, recursive = TRUE, showWarnings = FALSE); STEP1 <- file.path(RUN_OUT_DIR, "analysis", "2_hazard")
pending <- function(what) { cat("PENDING:", what, "- run again (", round(el()), "s )\n"); quit(save = "no") }
DL <- c(fire = "Fire", pest = "Pest", harv_light = "Light harvest", harv_heavy = "Heavy harvest")
SCN <- rbind(data.table(id = c("gdd_m1", "gdd_p1", "cmi_m1", "cmi_p1", "soil_m1", "soil_p1"), driver = rep(c("GDD", "CMI", "soil"), each = 2), level = rep(c(-1, 1), 3), dist = "none", d = 0, a = 0),
             data.table(id = paste0("mem_a", c(10, 25, 40)), driver = "memory", level = c(10, 25, 40), dist = "none", d = 0, a = c(10, 25, 40)),
             CJ(driver = names(DL), level = c(0, 10, 25, 40), sorted = FALSE)[, `:=`(id = paste0(driver, "_d", level), dist = driver, d = level, a = 0)][, .(id, driver, level, dist, d, a)])
SCN[, `:=`(zg = fifelse(driver == "GDD", level, 0), zc = fifelse(driver == "CMI", level, 0), zs = fifelse(driver == "soil", level, 0))]
SCN[, label := fcase(driver %in% c("GDD", "CMI", "soil"), paste(driver, ifelse(level < 0, "−1 SD", "+1 SD")), driver == "memory", paste0("Memory, a = ", level, " y"), default = paste0(DL[driver], ", d = ", level, " y"))]
SCN[, slab := fcase(driver %in% c("GDD", "CMI", "soil"), paste(driver, ifelse(level < 0, "\u22121 SD", "+1 SD")), driver == "memory", paste0("memory a = ", level, " y"), default = paste0(lab(driver), " d = ", level, " y"))]   # labels as the row 6 overview
stopifnot(nrow(SCN) == 25L)

# hazards of state o at time in state t: draws x exits (columns = destination states); sc = row of SCN (NULL = reference)
hz <- function(m, o, t, sc = NULL) { ex <- m$EX[[o]]; zg <- if (is.null(sc)) 0 else sc$zg; zc <- if (is.null(sc)) 0 else sc$zc; zs <- if (is.null(sc)) 0 else sc$zs
  a <- if (is.null(sc)) 0 else sc$a; dist <- if (is.null(sc)) "none" else sc$dist; d <- if (is.null(sc)) 0 else sc$d
  H <- sapply(ex$lb, function(lb) { X <- m$PAR[[lb]]; al <- X[, "alpha"]
    eta <- X[, "b0y"] + gcol(X, "z_gdd_3") * zg + gcol(X, "z_cmi_gs") * zc + gcol(X, "z_soil_pc1") * zs; tm <- DIST_TERMS[[dist]]
    if (dist != "none" && tm[1] %in% colnames(X)) eta <- eta + X[, tm[1]] + gcol(X, tm[2]) * zg + gcol(X, tm[3]) * f_tsd(d + t)
    al * (a + t)^(al - 1) * exp(eta) }); if (!is.matrix(H)) H <- matrix(H, ncol = length(ex$lb)); colnames(H) <- ex$to; H }
# hazard ratio from the parameter formula (independent of hz): draws x exits
hr_formula <- function(m, o, t, sc) { ex <- m$EX[[o]]
  H <- sapply(ex$lb, function(lb) { X <- m$PAR[[lb]]; tm <- DIST_TERMS[[sc$dist]]
    if (sc$driver %in% c("GDD", "CMI", "soil")) exp(gcol(X, "z_gdd_3") * sc$zg + gcol(X, "z_cmi_gs") * sc$zc + gcol(X, "z_soil_pc1") * sc$zs)
    else if (sc$driver == "memory") ((sc$a + t) / t)^(X[, "alpha"] - 1)
    else if (tm[1] %in% colnames(X)) exp(X[, tm[1]] + gcol(X, tm[3]) * f_tsd(sc$d + t)) else rep(1, nrow(X)) }); if (!is.matrix(H)) H <- matrix(H, ncol = length(ex$lb)); colnames(H) <- ex$to; H }

calc_one <- function(m, sc, t) { nd <- nrow(m$PAR[[1]]); mk <- function() matrix(NA_real_, nd, 13, dimnames = list(NULL, ORDER)); ar <- function() array(NA_real_, c(nd, 13, 13), dimnames = list(NULL, ORDER, ORDER))
  Tr <- mk(); Ts <- mk(); Mx <- ar(); Mxs <- ar(); Dr <- ar(); chk <- list(); n_ex <- 0L; e1 <- 0; e2 <- 0; fin <- TRUE
  for (o in ORDER) { Hr <- hz(m, o, t); Hs <- hz(m, o, t, sc); to <- m$EX[[o]]$to; tr <- rowSums(Hr); ts <- rowSums(Hs); mr <- Hr / tr; ms <- Hs / ts; dir <- ms / mr; pace <- ts / tr; HF <- hr_formula(m, o, t, sc)
    Tr[, o] <- tr; Ts[, o] <- ts; Mx[, o, to] <- mr; Mxs[, o, to] <- ms; Dr[, o, to] <- dir
    e1 <- max(e1, abs(pace * dir / HF - 1)); e2 <- max(e2, abs(rowSums(mr * dir) - 1)); n_ex <- n_ex + length(to); fin <- fin && all(is.finite(c(pace, dir))) }
  list(Tr = Tr, Ts = Ts, Mr = Mx, Ms = Mxs, D = Dr, chk = data.table(scenario = sc$id, t = t, n_exits = n_ex, max_rel_dev_pace_x_dir_vs_HR = e1, max_dev_sum_mix_x_dir_vs_1 = e2, all_finite = fin)) }

drop_scn <- function(x) x[, !grepl("^scn_", names(x)), with = FALSE]
id_cols <- function(x, sc, t) cbind(data.table(scenario = sc$id, driver = sc$driver, level = sc$level, t = t), x)

# ==== stage calc ================================================================================================================================================================================
if (STAGE == "calc") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  SH <- as.integer(strsplit(Sys.getenv("SHARD", "1/1"), "/")[[1]]); mine <- which((seq_len(nrow(SCN)) - 1L) %% SH[2] == SH[1] - 1L)
  for (i in mine) { sc <- SCN[i]; f <- file.path(CACHE, paste0(sc$id, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(sc$id)
    R <- lapply(TT, function(t) { x <- calc_one(m, sc, t); ts <- tab_state(x$Tr, x$Ts, "ratio"); td <- tab_dest(x$Mr, x$Ms, "ratio")
      list(chk = x$chk, pace_state = id_cols(drop_scn(ts$state), sc, t), pace_group = id_cols(drop_scn(ts$group), sc, t), trans = id_cols(drop_scn(td$trans), sc, t), og_state = id_cols(drop_scn(td$og_state), sc, t), mt = id_cols(drop_scn(td$mt), sc, t)) })
    saveRDS(R, f); cat(sc$id, round(el()), "s\n") }
  ids <- SCN$id; if (SH[2] > 1L || !all(file.exists(file.path(CACHE, paste0(ids, ".rds"))))) { cat("shard", SH[1], "done", round(el()), "s\n"); quit(save = "no") }
  L <- lapply(ids, function(s) readRDS(file.path(CACHE, paste0(s, ".rds")))); g <- function(k) rbindlist(lapply(L, function(R) rbindlist(lapply(R, `[[`, k))))
  pn <- function(x) { x <- x[, !grepl("^ref_", names(x)), with = FALSE]; setnames(x, names(x), sub("^eff_", "pace_", names(x))); x }
  fwrite(pn(g("pace_state")), file.path(ROW, "3_07_pace_by_state.csv")); x <- pn(g("pace_group")); fwrite(x[grouping != "all states"], file.path(ROW, "3_07_pace_by_group.csv"))
  nm_dir <- function(x) { setnames(x, names(x), sub("^eff_", "direction_", sub("^ref_", "refmix_", names(x)))); x }
  fwrite(nm_dir(g("trans")), file.path(ROW, "3_07_direction_by_transition.csv")); x <- nm_dir(g("og_state")); fwrite(x[grouping != "all states"], file.path(ROW, "3_07_direction_origin_group_to_state.csv"))
  fwrite(nm_dir(g("mt")), file.path(ROW, "3_07_direction_by_move_type.csv")); fwrite(g("chk"), file.path(ROW, "3_07_checks.csv"))
  cat("tables written", round(el()), "s\n") }

# ==== stage check: Step 1 hazard ratios ===================================================================================================================================================
if (STAGE == "check") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); a4 <- fread(file.path(STEP1, "2_04_hr_by_transition.csv")); a6 <- fread(file.path(STEP1, "2_06b_hr_by_transition.csv"))
  CV <- c(GDD = "GDD", CMI = "CMI", soil = "soil PC1"); DN <- c(fire = "fire", pest = "pest", harv_light = "light harvest", harv_heavy = "heavy harvest"); out <- list()
  for (i in seq_len(nrow(SCN))) { sc <- SCN[i]; if (sc$driver == "memory") next
    for (t in TT) { hp <- rbindlist(lapply(ORDER, function(o) { Hr <- hz(m, o, t); Hs <- hz(m, o, t, sc); data.table(from = o, to = ORDER[m$EX[[o]]$to], hr = unname((Hs / Hr)[1, ])) }))
      if (sc$driver %in% names(CV)) { s1 <- a4[covariate == CV[[sc$driver]], .(from, to, s1 = hr^sc$level)] } else { tsd_k <- sc$d + t; if (!(tsd_k %in% unique(a6$tau))) next; s1 <- a6[disturbance == DN[[sc$driver]] & tau == tsd_k, .(from, to, s1 = mult)] }
      z <- merge(hp, s1, by = c("from", "to"), all = TRUE); both <- z[!is.na(hr) & !is.na(s1)]; no_s1 <- z[!is.na(hr) & is.na(s1)]; no_model <- z[is.na(hr) & !is.na(s1)]
      out[[length(out) + 1L]] <- data.table(scenario = sc$id, t = t, n_compared = nrow(both), max_rel_dev = if (nrow(both)) max(abs(both$hr / both$s1 - 1)) else NA_real_, n_dev_gt_1e6 = sum(abs(both$hr / both$s1 - 1) > 1e-6),
        n_model_exits_not_in_step1 = nrow(no_s1), n_those_with_hr_ne_1 = sum(abs(no_s1$hr - 1) > 1e-9), n_step1_routes_not_in_model = nrow(no_model)) } }
  r <- rbindlist(out); fwrite(r, file.path(ROW, "3_07_check_step1.csv")); print(r, nrows = 200) }

# ==== stage hr: hazard ratio per transition (pace x direction), for the pace-vs-direction figure ==============================================================================================
if (STAGE == "hr") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  one <- function(i) { sc <- SCN[i]; rbindlist(lapply(TT, function(t) rbindlist(lapply(ORDER, function(o) { R <- hz(m, o, t, sc) / hz(m, o, t); to <- ORDER[m$EX[[o]]$to]
    rbindlist(lapply(seq_len(ncol(R)), function(k) { q <- q4(R[, k]); data.table(scenario = sc$id, driver = sc$driver, level = sc$level, t = t, origin = o, dest = to[k], hr_point = q[["point"]], hr_median = q[["median"]], hr_lo = q[["lo"]], hr_hi = q[["hi"]]) })) })))) }
  fwrite(rbindlist(parallel::mclapply(seq_len(nrow(SCN)), one, mc.cores = 6L)), file.path(ROW, "3_07_hr_by_transition.csv")); cat("COMPLETE (", round(el()), "s )\n") }

# ==== shared by figs and over ===================================================================================================================================================================
if (STAGE %in% c("figs", "over", "sharefigs")) {
  theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
  TG <- c("regen", "boreal", "pioneer", "temperate"); ORD <- ORDER[order(match(GRP[ORDER], TG), match(ORDER, ORDER))]; tl <- function(t) factor(paste(t, "y"), paste(TT, "y")); BRK <- c(0.1, 0.2, 0.33, 0.5, 0.67, 1, 1.5, 2, 3, 5, 10)
  ps <- fread(file.path(ROW, "3_07_pace_by_state.csv")); pg <- fread(file.path(ROW, "3_07_pace_by_group.csv")); tr <- fread(file.path(ROW, "3_07_direction_by_transition.csv")); mt <- fread(file.path(ROW, "3_07_direction_by_move_type.csv")); hr <- fread(file.path(ROW, "3_07_hr_by_transition.csv"))
  FORCE <- nzchar(Sys.getenv("FORCE"))
  sv2 <- function(p, f, w, h, dpi = 150) { if (file.exists(f) && !FORCE) return(invisible()); ggsave(f, p, width = w, height = h, dpi = dpi); ggsave(sub("png$", "pdf", f), p, width = w, height = h, device = grDevices::cairo_pdf) }
  fillsc <- function(L, name, lim = NULL) { br <- BRK[abs(log10(BRK)) <= L + 1e-9]; scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-L, L), oob = scales::squish, breaks = log10(br), labels = br, name = name) }
  heat_theme <- theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
  txtsc <- scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"))
}

# ==== stage figs: per-scenario figures (3_07_scenarios/) ========================================================================================================================================
if (STAGE == "figs") {
  one <- function(i) { sc <- SCN[i]; if (el() > BUDGET) return(invisible()); s <- sc$id; fp <- function(nm) file.path(FD, sprintf("3_07_%s_%s.png", s, nm))
    d <- ps[scenario == s]; d[, `:=`(o = factor(lab(origin), rev(lab(ORD))), th = factor(thermal, TG), tt = tl(t), ex = pace_lo > 1 | pace_hi < 1)]
    sv2(ggplot(d, aes(pace_point, o)) + geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = pace_lo, xmax = pace_hi, shape = ex), size = 0.25, linewidth = 0.4, colour = "#08306b") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + scale_x_log10() +
          facet_grid(th ~ tt, scales = "free_y", space = "free_y") + labs(x = "Pace factor (log scale)", y = NULL), fp("pace_by_state"), 10, 6.5)
    d <- pg[scenario == s]; d[, `:=`(g = factor(group, rev(c(TG, "intolerant", "intermediate", "tolerant"))), gr = factor(grouping, c("thermal group", "shade tolerance")), tt = tl(t), ex = pace_lo > 1 | pace_hi < 1)]
    sv2(ggplot(d, aes(pace_point, g)) + geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = pace_lo, xmax = pace_hi, shape = ex), size = 0.3, linewidth = 0.45, colour = "#08306b") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + scale_x_log10() +
          facet_grid(gr ~ tt, scales = "free_y", space = "free_y") + labs(x = "Pace factor (log scale)", y = NULL), fp("pace_by_group"), 10, 4)
    d <- tr[scenario == s]; d[, `:=`(o = factor(lab(origin), rev(lab(ORDER))), de = factor(lab(dest), lab(ORDER)), tt = tl(t), v = log10(direction_point), ex = direction_lo > 1 | direction_hi < 1, txt = fmt_hr(direction_point))]
    L <- max(log10(1.5), quantile(abs(d$v), 0.98, na.rm = TRUE)); d[, big := abs(v) > 0.6 * L]
    sv2(ggplot(d, aes(de, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = txt, fontface = ifelse(ex, "bold", "plain"), colour = big), size = 2, show.legend = FALSE) + txtsc + fillsc(L, "Direction factor (log scale)") +
          facet_wrap(~tt, nrow = 1) + labs(x = NULL, y = NULL) + heat_theme, fp("direction_heatmap"), 16, 5.5)
    d <- mt[scenario == s]; d[, `:=`(o = factor(lab(origin), rev(lab(ORD))), ty = factor(type, c("into regen", "out of regen", "between states")), tt = tl(t))]
    sv2(ggplot(d, aes(direction_point, o, colour = ty)) + geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = direction_lo, xmax = direction_hi), position = position_dodge(0.6), size = 0.25, linewidth = 0.4) +
          scale_x_log10() + scale_colour_manual(values = c("into regen" = "#E69F00", "out of regen" = "#009E73", "between states" = "#0072B2"), name = NULL) + facet_wrap(~tt, nrow = 1) + labs(x = "Direction factor (log scale)", y = NULL) + theme(legend.position = "bottom"), fp("direction_by_move_type"), 10, 6.5)
    z <- merge(merge(hr[scenario == s], tr[scenario == s, .(t, origin, dest, direction_point, direction_lo, direction_hi)], by = c("t", "origin", "dest")), ps[scenario == s, .(t, origin, pace_point, pace_lo, pace_hi)], by = c("t", "origin"))
    lg <- rbindlist(list(z[, .(t, origin, dest, part = "Pace", y = pace_point, lo = pace_lo, hi = pace_hi)], z[, .(t, origin, dest, part = "Direction", y = direction_point, lo = direction_lo, hi = direction_hi)], z[, .(t, origin, dest, part = "Hazard ratio", y = hr_point, lo = hr_lo, hi = hr_hi)]))
    lg[, `:=`(part = factor(part, c("Pace", "Direction", "Hazard ratio")), de = factor(lab(dest), rev(lab(ORDER))), o = factor(paste("From:", lab(origin)), paste("From:", lab(ORDER))), tt = tl(t))]
    sv2(ggplot(lg, aes(y, de, colour = part, shape = part)) + geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.8), size = 0.2, linewidth = 0.35) + scale_x_log10() +
          scale_colour_manual(values = c(Pace = "#2166ac", Direction = "#b2182b", `Hazard ratio` = "black"), name = NULL) + scale_shape_manual(values = c(Pace = 16, Direction = 16, `Hazard ratio` = 18), name = NULL) +
          facet_grid(o ~ tt, scales = "free_y", space = "free_y") + labs(x = "Factor (log scale)", y = "To") + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0, hjust = 0, size = 7)), fp("pace_vs_direction"), 11, 26)
    cat("figures", s, round(el()), "s\n") }
  invisible(parallel::mclapply(seq_len(nrow(SCN)), one, mc.cores = 6L))
  nf <- length(list.files(FD, "\\.png$")); cat(nf, "of", 5 * nrow(SCN), "PNG files\n"); if (nf < 5 * nrow(SCN)) pending("figures") else cat("COMPLETE (", round(el()), "s )\n") }

# ==== stage over: overview figures in 3_one_stay/ (as 3_06_overview_*) ==========================================================================================================================
if (STAGE == "over") {
  ns <- nrow(SCN); lv <- SCN$slab; SC <- function(x) factor(SCN$slab[match(x, SCN$id)], lv); w <- max(6, 1.2 + 0.62 * ns); BR <- c(0.25, 0.5, 1, 2, 4, 8)
  for (t0 in TT) {
    d <- ps[t == t0][, `:=`(sc = SC(scenario), o = factor(lab(origin), rev(lab(ORDER))), ex = pace_lo > 1 | pace_hi < 1, v = log10(pace_point), txt = sprintf("%.2f", pace_point))]; L <- max(abs(d$v)); d[, big := abs(v) > 0.6 * L]; br <- BR[abs(log10(BR)) <= L + 1e-9]
    p <- ggplot(d, aes(sc, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = txt, fontface = ifelse(ex, "bold", "plain"), colour = big), size = 2.5, show.legend = FALSE) + txtsc +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-L, L), breaks = log10(br), labels = br, name = sprintf("Pace factor at %d y (log scale)", t0)) + labs(x = NULL, y = NULL) + heat_theme
    sv2(p, file.path(FD, sprintf("3_07_overview_pace_heatmap_%dy.png", t0)), w, 6, 200)
    g <- pg[t == t0][, `:=`(sc = SC(scenario), g = factor(group, rev(c("all 13 states", TG, "intolerant", "intermediate", "tolerant"))), grouping = factor(grouping, c("thermal group", "shade tolerance")), ex = pace_lo > 1 | pace_hi < 1)]
    pf <- ggplot(g, aes(pace_point, g)) + geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = pace_lo, xmax = pace_hi, shape = ex), size = 0.25, linewidth = 0.4, colour = "#08306b") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + scale_x_log10() +
      facet_grid(grouping ~ sc, scales = "free_y", space = "free_y") + labs(x = sprintf("Pace factor at %d y (log scale)", t0), y = NULL) + theme(strip.text.x = element_text(size = 7))
    sv2(pf, file.path(FD, sprintf("3_07_overview_pace_forest_%dy.png", t0)), max(7, 1.2 + 1.5 * ns), 5.5, 200)
    d <- tr[t == t0][, `:=`(sc = SC(scenario), key = paste0(lab(origin), " → ", lab(dest)), v = log10(direction_point), ex = direction_lo > 1 | direction_hi < 1, txt = fmt_hr(direction_point))]
    kk <- unique(d[order(match(origin, ORDER), match(dest, ORDER)), key]); d[, `:=`(key = factor(key, rev(kk)), big = abs(v) > 0.6)]
    p <- ggplot(d, aes(sc, key, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = txt, fontface = ifelse(ex, "bold", "plain"), colour = big), size = 2.1, show.legend = FALSE) + txtsc + fillsc(1, sprintf("Direction factor at %d y (log scale)", t0)) + labs(x = NULL, y = NULL) + heat_theme + theme(axis.text.y = element_text(size = 6))
    sv2(p, file.path(FD, sprintf("3_07_overview_direction_heatmap_%dy.png", t0)), w, 2 + 0.17 * length(kk), 200); cat("overview", t0, round(el()), "s\n") }
  cat("COMPLETE (", round(el()), "s )\n") }

# ==== stage share: pace share per transition and per group (Lukas, 20 Nov) ====================================================================================================================
# pace share = |log pace| / (|log pace| + |log direction|) per draw and transition: 1 = all pace, 0 = all direction, 0.5 = equal weight (log HR = log pace + log direction). Undefined (NA) where both factors are exactly 1
# (exit not affected, in a state with no affected exit). Group value per draw = median over the group's transitions with a defined share (as the row 6 group rule); groups as Step 1 forests: all routes, origin thermal group,
# origin shade tolerance, type of move.
if (STAGE == "share") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  TRN <- rbindlist(lapply(ORDER, function(o) data.table(origin = o, dest = ORDER[m$EX[[o]]$to]))); TRN[, `:=`(thermal = unname(GRP[origin]), tol = unname(TOL_GROUP[origin]), mtype = fifelse(origin == "regen", "out of regen", fifelse(dest == "regen", "into regen", "between states")))]
  GL <- list(list(grouping = "all routes", group = "all routes", idx = seq_len(nrow(TRN)))); add <- function(g, v) for (u in unique(v[!is.na(v)])) GL[[length(GL) + 1L]] <<- list(grouping = g, group = u, idx = which(v == u))
  add("origin thermal group", TRN$thermal); add("origin shade tolerance", TRN$tol); add("type of move", TRN$mtype)
  qq <- function(v) { if (is.na(v[1])) return(c(point = NA_real_, median = NA_real_, lo = NA_real_, hi = NA_real_)); w <- v[-1]; c(point = v[1], median = median(w, na.rm = TRUE), lo = unname(quantile(w, 0.025, na.rm = TRUE)), hi = unname(quantile(w, 0.975, na.rm = TRUE))) }
  one <- function(i) { sc <- SCN[i]; lapply(TT, function(t) { x <- calc_one(m, sc, t); lp <- abs(log(x$Ts / x$Tr)); SH <- matrix(NA_real_, nrow(lp), nrow(TRN))
      for (k in seq_len(nrow(TRN))) { ld <- log(x$D[, TRN$origin[k], TRN$dest[k]]); den <- lp[, TRN$origin[k]] + abs(ld); SH[, k] <- ifelse(den < 1e-12 | abs(log(x$Ts[, TRN$origin[k]] / x$Tr[, TRN$origin[k]]) + ld) < 1e-9, NA_real_, lp[, TRN$origin[k]] / den) }   # exit not affected (own hazard ratio 1): pace and direction cancel, share = 0.5 by construction -> undefined
      tr <- rbindlist(lapply(seq_len(nrow(TRN)), function(k) { q <- qq(SH[, k]); data.table(scenario = sc$id, driver = sc$driver, level = sc$level, t = t, origin = TRN$origin[k], dest = TRN$dest[k], share_point = q[["point"]], share_median = q[["median"]], share_lo = q[["lo"]], share_hi = q[["hi"]]) }))
      gr <- rbindlist(lapply(GL, function(g) { v <- apply(SH[, g$idx, drop = FALSE], 1, function(r) if (all(is.na(r))) NA_real_ else median(r, na.rm = TRUE)); q <- qq(v)
        data.table(scenario = sc$id, driver = sc$driver, level = sc$level, t = t, grouping = g$grouping, group = g$group, n_transitions = length(g$idx), n_defined = sum(!is.na(SH[1, g$idx])), share_point = q[["point"]], share_median = q[["median"]], share_lo = q[["lo"]], share_hi = q[["hi"]]) }))
      list(tr = tr, gr = gr) }) }
  R <- parallel::mclapply(seq_len(nrow(SCN)), one, mc.cores = 6L); bad <- vapply(R, function(z) inherits(z, "try-error"), TRUE); if (any(bad)) stop("share failed: ", R[bad][[1]])
  tr <- rbindlist(lapply(R, function(z) rbindlist(lapply(z, `[[`, "tr")))); gr <- rbindlist(lapply(R, function(z) rbindlist(lapply(z, `[[`, "gr"))))
  fwrite(tr, file.path(ROW, "3_07_share_by_transition.csv")); fwrite(gr, file.path(ROW, "3_07_share_by_group.csv"))
  # checks: share in [0, 1]; point share equals the share recomputed from the pace and direction tables (pooled estimates)
  ps <- fread(file.path(ROW, "3_07_pace_by_state.csv")); dt <- fread(file.path(ROW, "3_07_direction_by_transition.csv"))
  z <- merge(merge(tr, dt[, .(scenario, t, origin, dest, dir = direction_point)], by = c("scenario", "t", "origin", "dest")), ps[, .(scenario, t, origin, pace = pace_point)], by = c("scenario", "t", "origin"))
  z[, chk := ifelse(abs(log(pace) + log(dir)) < 1e-9, NA_real_, abs(log(pace)) / (abs(log(pace)) + abs(log(dir))))]; ck <- data.table(n_transition_rows = nrow(tr), n_group_rows = nrow(gr), n_undefined_point = sum(is.na(tr$share_point)), min_share = min(c(tr$share_point, tr$share_lo, gr$share_point, gr$share_lo), na.rm = TRUE),
    max_share = max(c(tr$share_point, tr$share_hi, gr$share_point, gr$share_hi), na.rm = TRUE), max_abs_dev_vs_tables = max(abs(z$chk - z$share_point), na.rm = TRUE), n_undefined_both_tables = sum(is.na(z$chk) & is.na(z$share_point)))
  fwrite(ck, file.path(ROW, "3_07_checks_share.csv")); print(ck); cat("COMPLETE (", round(el()), "s )\n") }

# ==== stage sharefigs: pace share, heatmaps (form of Step 1, heat() of 13_fig_helpers.R: origin x destination, one figure per driver and t, panels = levels) and forests (form of 3_06_overview_forest) ====
if (STAGE == "sharefigs") {
  sh <- fread(file.path(ROW, "3_07_share_by_transition.csv")); sg <- fread(file.path(ROW, "3_07_share_by_group.csv")); SCL <- function(x) SCN$slab[match(x, SCN$id)]
  FAM <- list(climate_site = list(ids = c("gdd_m1", "gdd_p1", "cmi_m1", "cmi_p1", "soil_m1", "soil_p1"), name = "GDD, CMI and soil", ncol = 3, w = 21, h = 13.5), memory = list(ids = paste0("mem_a", c(10, 25, 40)), name = "memory", ncol = 3, w = 21, h = 7.5),
              fire = list(ids = paste0("fire_d", c(0, 10, 25, 40)), name = "fire", ncol = 2, w = 14, h = 13), pest = list(ids = paste0("pest_d", c(0, 10, 25, 40)), name = "pest", ncol = 2, w = 14, h = 13),
              harv_light = list(ids = paste0("harv_light_d", c(0, 10, 25, 40)), name = "light harvest", ncol = 2, w = 14, h = 13), harv_heavy = list(ids = paste0("harv_heavy_d", c(0, 10, 25, 40)), name = "heavy harvest", ncol = 2, w = 14, h = 13))
  for (fm in names(FAM)) for (t0 in TT) { z <- FAM[[fm]]; lv <- SCL(z$ids)
    d <- merge(sh[t == t0 & scenario %in% z$ids], hr[t == t0, .(scenario, origin, dest, hr_lo, hr_hi)], by = c("scenario", "origin", "dest"))
    d <- d[, .(panel = factor(SCL(scenario), lv), from = origin, to = dest, status = fifelse(is.na(share_point), "noterm", "value"), fillv = share_point - 0.5, txt = fifelse(is.na(share_point), "–", sprintf("%.2f", share_point)), bold = hr_lo > 1 | hr_hi < 1)]
    g0 <- CJ(panel = factor(lv, lv), from = ORDER, to = ORDER)[from != to]; g0 <- g0[!d, on = .(panel, from, to)]; g0[, `:=`(status = "notmod", fillv = NA_real_, txt = "", bold = FALSE)]
    p <- heat(rbind(d, g0), "Pace share", limits = c(-0.5, 0.5), title = paste("Pace share of the effect on the exit hazard:", z$name), subtitle = sprintf("%d years in the state; red = mostly pace, blue = mostly direction; bold = 95%% interval of the hazard ratio excludes 1; – = exit not affected", t0),
              trans_lab = function(x) sprintf("%.2f", x + 0.5), breaks = c(-0.5, -0.25, 0, 0.25, 0.5)) + facet_wrap(~panel, ncol = z$ncol)
    sv2(p, file.path(FD, sprintf("3_07_share_heatmap_%s_%dy.png", fm, t0)), z$w, z$h, 200) }
  TGS <- c("regen", "boreal", "pioneer", "temperate"); GORDER <- c("all routes", TGS, "intolerant", "intermediate", "tolerant", "into regen", "out of regen", "between states"); ns <- nrow(SCN)
  HC <- c(`10` = "#6baed6", `25` = "#2171b5", `50` = "#08306b"); fcol <- scale_colour_manual(values = HC, labels = paste(TT, "y"), name = "Years in the state")
  fshp <- scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "95% interval excludes 0.5", `FALSE` = "95% interval includes 0.5"), name = NULL); vl <- geom_vline(xintercept = 0.5, colour = "grey50", linetype = "dashed", linewidth = 0.3)
  fth <- theme(legend.position = "bottom", strip.text.x = element_text(size = 7)); xs <- scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)); ww <- max(7, 1.2 + 1.5 * ns)
  # forest per transition (unaffected exits left out), all horizons in one figure
  d <- sh[!is.na(share_point)]; d[, `:=`(sc = factor(SCL(scenario), SCN$slab), o = factor(paste("From:", lab(origin)), paste("From:", lab(ORDER))), de = factor(lab(dest), rev(lab(ORDER))), tt = factor(t), ex = fcoalesce(share_lo > 0.5 | share_hi < 0.5, FALSE))]
  p1 <- ggplot(d, aes(share_point, de, colour = tt, shape = ex)) + vl + geom_pointrange(aes(xmin = share_lo, xmax = share_hi), position = position_dodge(0.8), size = 0.15, linewidth = 0.3, na.rm = TRUE) + fcol + fshp + xs +
    facet_grid(o ~ sc, scales = "free_y", space = "free_y") + labs(x = "Pace share", y = "To") + fth + theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 7), panel.spacing.x = unit(0.1, "cm"))
  sv2(p1, file.path(ROW, "3_07_share_forest_by_transition.png"), ww, 28, 150)
  # forest per group (medians over the affected transitions only), all horizons in one figure
  g <- sg[!is.na(share_point)]; g[, `:=`(sc = factor(SCL(scenario), SCN$slab), grouping = factor(grouping, c("all routes", "origin thermal group", "origin shade tolerance", "type of move")), gl = sprintf("%s (%d)", lab(group), n_transitions), tt = factor(t), ex = fcoalesce(share_lo > 0.5 | share_hi < 0.5, FALSE))]
  lvl <- unique(g[order(grouping, match(group, GORDER)), gl]); g[, gl := factor(gl, rev(lvl))]
  p2 <- ggplot(g, aes(share_point, gl, colour = tt, shape = ex)) + vl + geom_pointrange(aes(xmin = share_lo, xmax = share_hi), position = position_dodge(0.7), size = 0.2, linewidth = 0.35, na.rm = TRUE) + fcol + fshp + xs +
    facet_grid(grouping ~ sc, scales = "free_y", space = "free_y") + labs(x = "Pace share (median over the group's affected transitions)", y = NULL) + fth
  sv2(p2, file.path(ROW, "3_07_share_forest_by_group.png"), ww, 8, 150)
  cat("COMPLETE (", round(el()), "s )\n") }
