# Shared figure code of the row 6 scenario scripts (6a drivers, 6b memory, 6c disturbance). One figure per figure type of rows 1-5 and per driver: top = reference stand and the scenarios (point estimate, 95% interval over
# draws, as rows 1-5), bottom = paired difference (same units as the tables). PNG and PDF. CIF: one figure per horizon (_10y, _25y, _50y). Figures are drawn from the tables of the scenario script.
# Arguments: prefix (file prefix, e.g. "6a"), drv (value of the `driver` column), part (state / cif / swin / sfull), outdir (folder with the CSVs; figures go to outdir/figures), slab (function: level -> series label),
# slev (series labels in order), ser (named colours: "Reference" label + slev), ref_name, ylab_mfull (axis label of the full-stay mean-time figure), T0 / budget / pending (resumable runs), force, hz_only.
scenario_figs <- function(prefix, drv, part, outdir, slab, slev, ser, ref_name = "Reference", ylab_mfull = "Mean time in the state (years)",
                          T0 = Sys.time(), budget = Inf, pending = function(what) stop("pending ", what), force = FALSE, hz_only = NULL, hz_all = c(10, 25, 50), ncol_hm = 2, hm_w = 14, full = TRUE, top_lab = identity, bot_lab = identity) {   # top_lab / bot_lab (row 8): functions on the y-axis labels of the top (values) and bottom (effect) panels
  stopifnot(part %in% c("state", "cif", "swin", "sfull")); FD <- file.path(outdir, "figures"); dir.create(FD, showWarnings = FALSE); el <- function() as.numeric(difftime(Sys.time(), T0, units = "secs"))
  theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"), axis.text.x = element_text(angle = 40, hjust = 1)))
  SER <- ser; rd <- function(nm) { d <- fread(file.path(outdir, sprintf("%s_%s.csv", prefix, nm))); d[driver == drv] }
  fx <- function(v, lv) factor(lab(v), levels = lab(lv)); GL <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")
  pair_fig <- function(d, x, yv, ye, ratio = FALSE, panel = NULL, ncol = 4, hz = FALSE, grp = FALSE, free_x = TRUE) {
    d <- copy(d); d[, series := factor(slab(level), slev)]; keys <- c(x, panel, if (hz) "horizon", if (grp) "grouping")
    pick <- function(pre, ser) { z <- d[, c(keys, if (!is.null(ser)) "series", paste0(pre, c("_point", "_lo", "_hi"))), with = FALSE]; setnames(z, paste0(pre, c("_point", "_lo", "_hi")), c("y", "lo", "hi")); z }
    ref <- unique(pick("ref", NULL))[, series := ref_name]; v <- rbind(ref, pick("scn", TRUE)); v[, series := factor(series, c(ref_name, slev))]; e <- pick("eff", TRUE)
    mk <- function(dat, ylab, h0, lg) { p <- ggplot(dat, aes(.data[[x]], y, colour = series)) + { if (!is.null(h0)) geom_hline(yintercept = h0, colour = "grey60", linewidth = 0.3) } +
        geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7), size = 0.22, linewidth = 0.35) + scale_colour_manual(values = SER, name = NULL, drop = FALSE) + labs(x = NULL, y = ylab)
      if (lg) p <- p + scale_y_log10(); fs <- if (free_x) "free_x" else "fixed"
      if (grp && hz) p + facet_grid(horizon ~ grouping, scales = fs, space = if (free_x) "free_x" else "fixed") else if (grp) p + facet_grid(. ~ grouping, scales = fs, space = if (free_x) "free_x" else "fixed") else if (hz) p + facet_grid(horizon ~ .)
      else if (!is.null(panel)) p + facet_wrap(as.formula(paste("~", panel)), ncol = ncol, scales = fs) else p }
    (mk(v, yv, NULL, FALSE) / (mk(e, ye, if (ratio) 1 else 0, ratio) + guides(colour = "none"))) & theme(legend.position = "bottom") }
  sv <- function(p, nm, w, h) { f <- file.path(FD, sprintf("%s_%s_%s.png", prefix, tolower(drv), nm)); if (file.exists(f) && !force) return(invisible()); if (el() > budget) pending(nm)
    ggsave(f, p, width = w, height = h, dpi = 150); ggsave(sub("png$", "pdf", f), p, width = w, height = h, device = grDevices::cairo_pdf); cat("figure", nm, round(el()), "s\n") }
  if (part == "state") {
    SP <- list(S = list("S", "Chance of still being in the state", "Change (percentage points)", FALSE, TRUE),
               meantime_full = list("meantime_full", ylab_mfull, "Ratio of mean time (log scale)", TRUE, FALSE), entropy_window = list("entropy_window", "Entropy of the destinations (nats)", "Change in entropy (nats)", FALSE, FALSE),
               entropy_full = list("entropy_full", "Entropy of the destinations (nats)", "Change in entropy (nats)", FALSE, FALSE))
    if (!full) SP <- SP[c("S", "entropy_window")]
    for (k in names(SP)) { z <- SP[[k]]; hz <- z[[5]]; st <- rd(paste0(z[[1]], "_by_state")); gr <- rd(paste0(z[[1]], "_by_group")); if (hz) { st[, horizon := factor(paste(horizon, "y"), paste(hz_all, "y"))]; gr[, horizon := factor(paste(horizon, "y"), paste(hz_all, "y"))] }
      st[, o := fx(origin, ORDER)]; gr[, g := factor(group, GL)]; gr[, grouping := factor(grouping, c("all states", "thermal group", "shade tolerance"))]
      sv(pair_fig(st, "o", top_lab(z[[2]]), bot_lab(z[[3]]), ratio = z[[4]], hz = hz), paste0(k, "_by_state"), 10, if (hz) 11 else 7.5); sv(pair_fig(gr, "g", top_lab(z[[2]]), bot_lab(z[[3]]), ratio = z[[4]], hz = hz, grp = TRUE), paste0(k, "_by_group"), 10, if (hz) 11 else 7.5) } }
  if (part == "sfull" && !full) return(invisible(FALSE))
  if (part %in% c("cif", "swin", "sfull")) for (HH in if (part == "cif") (if (!is.null(hz_only)) hz_only else hz_all) else 50) {
    SFX <- if (part == "cif") paste0("_", HH, "y") else ""; nm <- c(cif = "cif", swin = "share_window", sfull = "share_full")[[part]]
    Y <- c(cif = paste0("Chance of leaving to this state within ", HH, " y"), swin = "Share of exits to this state (stands that left within 50 y)", sfull = "Share of exits to this state (full stay)")[[part]]
    YD <- sub("state", "group of states", Y); YM <- sub("to this state", "by this type of move", Y); EF <- "Change (percentage points)"; flt <- function(d) if ("horizon" %in% names(d)) d[horizon == HH] else d
    tr <- flt(rd(paste0(nm, "_by_transition"))); tr[, `:=`(d = fx(dest, ORDER), panel = factor(paste("From:", lab(origin)), paste("From:", lab(ORDER))))]
    sv(pair_fig(tr, "d", top_lab(Y), bot_lab(EF), panel = "panel", ncol = 4), paste0(nm, "_by_transition", SFX), 10, 19)
    gs <- flt(rd(paste0(nm, "_origin_group_to_state"))); gs <- gs[!(grouping == "shade tolerance" & group == "regen")]; pl <- unique(ifelse(gs$grouping == "all states", "From all states", paste0("From ", gs$group)))
    gs[, `:=`(d = fx(dest, ORDER), panel = factor(ifelse(grouping == "all states", "From all states", paste0("From ", group)), pl))]; sv(pair_fig(gs, "d", top_lab(Y), bot_lab(EF), panel = "panel", ncol = 3), paste0(nm, "_by_origin_group_to_state", SFX), 10, 15)
    mt <- flt(rd(paste0(nm, "_by_move_type"))); mt[, `:=`(ty = factor(type, c("into regen", "out of regen", "between states")), panel = factor(paste("From:", lab(origin)), paste("From:", lab(ORDER))))]; sv(pair_fig(mt, "ty", top_lab(YM), bot_lab(EF), panel = "panel", ncol = 4), paste0(nm, "_by_move_type", SFX), 10, 19)
    od <- flt(rd(paste0(nm, "_origin_to_dest_group"))); og <- flt(rd(paste0(nm, "_origin_group_to_dest_group")))
    for (ty in c("thermal group", "shade tolerance")) { tg <- if (ty == "thermal group") "thermal" else "tolerance"; a <- od[dgrouping == ty]; a[, `:=`(d = factor(dgroup, GL), panel = factor(paste("From:", lab(origin)), paste("From:", lab(ORDER))))]
      sv(pair_fig(a, "d", top_lab(YD), bot_lab(EF), panel = "panel", ncol = 4), sprintf("%s_by_dest_group_%s%s", nm, tg, SFX), 10, 19)
      b <- og[dgrouping == ty]; pl <- unique(ifelse(b$grouping == "all states", "From all states", paste0("From ", b$group))); b[, `:=`(d = factor(dgroup, GL), panel = factor(ifelse(grouping == "all states", "From all states", paste0("From ", group)), pl))]
      sv(pair_fig(b, "d", top_lab(YD), bot_lab(EF), panel = "panel", ncol = 3), sprintf("%s_by_origin_group_to_dest_group_%s%s", nm, tg, SFX), 10, 15) }
    if (part != "cif") { hm <- tr[, .(origin, dest, level, v = eff_median)]; hm[, `:=`(o = factor(lab(origin), rev(lab(ORDER))), d = factor(lab(dest), lab(ORDER)), series = factor(slab(level), slev), txt = sprintf("%.1f", v))]
      lim <- max(abs(hm$v)); p <- ggplot(hm, aes(d, o, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = txt, colour = abs(v) > 0.6 * lim), size = 2, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
        scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), na.value = "grey93", name = bot_lab("Change (percentage points)")) + facet_wrap(~series, ncol = ncol_hm) + labs(x = "To", y = "From") + theme(panel.grid = element_blank(), legend.position = "bottom")
      sv(p, paste0(nm, "_heatmap", SFX), hm_w, 6.5) } }
  invisible(TRUE) }
