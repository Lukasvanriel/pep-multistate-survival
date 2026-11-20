# Step 2, row 7, script 3_07_pace_direction.R: pace vs direction of the driver effects on the exit hazards (plan, Step 2 row 7, decided 20 Nov).
# h_ij(t) = h_i.(t) x m_ij(t), total exit hazard h_i. = sum_j h_ij, destination mix m_ij = h_ij / h_i.. Split on the hazard scale, on logs: log HR_ij(t) = log(pace_i) + log(direction_ij), exact.
# Per draw, for each driver scenario of row 6 (25) against the reference stand, at time in state t = 10, 25, 50 y (hazards at t, not accumulated):
#   pace_i = h_i.(driver, t) / h_i.(reference, t)   (one value per state);   direction_ij = m_ij(driver, t) / m_ij(reference, t)   (one per destination).
# Scenarios: GDD, CMI, soil at -1 / +1 SD (6a); memory a = 10 / 25 / 40 y, hazards at age a + t vs t (6b); fire, pest, light and heavy harvest at d = 0 / 10 / 25 / 40 y, TSD = d + t (6c).
# Checks: pace x direction_ij = HR_ij(t) from the parameter formula (GDD/CMI/soil exp(beta z); disturbance exp(term + c log(d + t + 1)); memory ((a + t) / t)^(alpha - 1)); sum_j m_ij(reference) x direction_ij = 1;
#   comparison with the Step 1 hazard ratios (2_04, 2_06b) where they exist. Groups as row 6: group value = median over the group's states per draw; type of move for the direction factor only.
# S, CIF and destination shares are not split here (row 6). 2,000 joint draws, seed 20261118, alpha <= 0 redrawn (as rows 1-6). Stages (env STAGE): calc -> check / hr / figs / over / share. Resumable (BUDGET seconds per call): PENDING -> run again.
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

# ==== stage share: pace share per state (Lukas, 20 Nov; replaces the per-transition share) ==================================================================================================
# Built as the entropy of row 5: each route counts by its share. Per state i, scenario, t = 10 / 25 / 50 y and draw:
#   pace size = |log pace_i|;  direction size = sum_j m_ij(reference, t) x |log direction_ij|;  pace share = pace size / (pace size + direction size)  (1 = only pace, 0 = only direction).
# Undefined (NA) where pace size + direction size = 0 (no exit of the state is affected). Report point (pooled estimate = row 1 of the draws), median, 2.5 / 97.5 percentiles over draws.
# Groups: thermal group and shade-tolerance group; group value per draw = median over the group's states with a defined share (as rows 1-6). No grouping over transitions, no "all routes".
if (STAGE == "share") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); gdef <- group_defs()[grouping != "all states"]; SP <- split(gdef, by = c("grouping", "group"), drop = TRUE)
  qq <- function(v) { if (is.na(v[1])) return(setNames(rep(NA_real_, 4), Q_NAMES)); w <- v[-1]; c(point = v[1], median = median(w, na.rm = TRUE), lo = unname(quantile(w, 0.025, na.rm = TRUE)), hi = unname(quantile(w, 0.975, na.rm = TRUE))) }
  gmed <- function(M, idx) { idx <- idx[!is.na(M[1, idx])]; if (!length(idx)) return(rep(NA_real_, nrow(M))); if (length(idx) == 1L) M[, idx] else apply(M[, idx, drop = FALSE], 1, median) }
  one <- function(i) { sc <- SCN[i]; f <- file.path(CACHE, paste0("share_", sc$id, ".rds")); if (file.exists(f)) return(readRDS(f))
    R <- lapply(TT, function(t) { x <- calc_one(m, sc, t); nd <- nrow(x$Tr); PS <- abs(log(x$Ts / x$Tr)); DS <- matrix(NA_real_, nd, 13, dimnames = list(NULL, ORDER))
      for (o in ORDER) { to <- m$EX[[o]]$to; DS[, o] <- rowSums(x$Mr[, o, to, drop = FALSE] * abs(log(x$D[, o, to, drop = FALSE])), na.rm = TRUE) }
      SH <- ifelse(PS + DS < 1e-12, NA_real_, PS / (PS + DS)); ids <- list(scenario = sc$id, driver = sc$driver, level = sc$level, t = t)
      one_tab <- function(M) as.list(setNames(qq(M), Q_NAMES))
      st <- rbindlist(lapply(ORDER, function(o) { r <- c(ids, list(origin = o, thermal = GRP[[o]], tolerance = TOL_GROUP[[o]]))
        as.data.table(c(r, setNames(as.list(qq(PS[, o])), paste0("pacesize_", Q_NAMES)), setNames(as.list(qq(DS[, o])), paste0("dirsize_", Q_NAMES)), setNames(as.list(qq(SH[, o])), paste0("share_", Q_NAMES)))) }))
      gr <- rbindlist(lapply(SP, function(g) { as.data.table(c(ids, list(grouping = g$grouping[1], group = g$group[1], n_states = nrow(g), n_defined = sum(!is.na(SH[1, g$origin]))),
        setNames(as.list(qq(gmed(PS, g$origin))), paste0("pacesize_", Q_NAMES)), setNames(as.list(qq(gmed(DS, g$origin))), paste0("dirsize_", Q_NAMES)), setNames(as.list(qq(gmed(SH, g$origin))), paste0("share_", Q_NAMES)))) }))
      list(st = st, gr = gr, rng = c(min = min(SH, na.rm = TRUE), max = max(SH, na.rm = TRUE))) }); saveRDS(R, f); R }
  R <- parallel::mclapply(seq_len(nrow(SCN)), one, mc.cores = 4L); bad <- vapply(R, function(z) inherits(z, "try-error"), TRUE); if (any(bad)) stop("share failed: ", R[bad][[1]])
  st <- rbindlist(lapply(R, function(z) rbindlist(lapply(z, `[[`, "st")))); gr <- rbindlist(lapply(R, function(z) rbindlist(lapply(z, `[[`, "gr"))))
  gr <- gr[order(match(scenario, SCN$id), t, match(grouping, GKIND), match(group, GORD6))]
  fwrite(st, file.path(ROW, "3_07_share_by_state.csv")); fwrite(gr, file.path(ROW, "3_07_share_by_group.csv"))
  # checks: (1) share in [0, 1] in every draw; (2) point values recomputed from the pace and direction tables (pooled estimates); (3) undefined only where every exit of the state is unaffected (pace and direction 1)
  ps <- fread(file.path(ROW, "3_07_pace_by_state.csv")); dt <- fread(file.path(ROW, "3_07_direction_by_transition.csv"))
  dd <- dt[, .(dsz = sum(refmix_point * abs(log(direction_point)), na.rm = TRUE)), by = .(scenario, t, origin)]
  z <- merge(merge(st, ps[, .(scenario, t, origin, pace = pace_point)], by = c("scenario", "t", "origin")), dd, by = c("scenario", "t", "origin")); z[, `:=`(psz = abs(log(pace)), shc = fifelse(abs(log(pace)) + dsz < 1e-12, NA_real_, abs(log(pace)) / (abs(log(pace)) + dsz)))]
  ck <- data.table(n_state_rows = nrow(st), n_group_rows = nrow(gr), n_undefined_state_rows = sum(is.na(st$share_point)), min_share_any_draw = min(vapply(R, function(y) min(vapply(y, function(w) w$rng[["min"]], 0)), 0)), max_share_any_draw = max(vapply(R, function(y) max(vapply(y, function(w) w$rng[["max"]], 0)), 0)),
    max_abs_dev_pacesize = max(abs(z$psz - z$pacesize_point)), max_abs_dev_dirsize = max(abs(z$dsz - z$dirsize_point)), max_abs_dev_share = max(abs(z$shc - z$share_point), na.rm = TRUE), n_undefined_mismatch = sum(is.na(z$shc) != is.na(z$share_point)))
  fwrite(ck, file.path(ROW, "3_07_checks_share.csv")); print(t(ck)); print(st[origin == "black_spruce" & scenario == "gdd_p1" & t == 25, .(pacesize_point, dirsize_point, share_point)]); cat("COMPLETE (", round(el()), "s )\n") }
