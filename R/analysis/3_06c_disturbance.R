# Step 2, row 6, script 3_06c: disturbance. Each disturbance type (fire, pest, light harvest, heavy harvest) at time since disturbance d = 0, 10, 25, 40 y at the start of the stay, against the undisturbed reference, all 13 states.
# Convention (plan, Conventions "Disturbance"): the stand is followed from entry (time in state t starts at 0); the disturbance has already happened, so its terms are on from t = 0 and TSD(t) = d + t; the hazard of an exit with a
# term for the disturbance is alpha t^(alpha-1) exp(eta_0 + beta_k + c_k log(d + t + 1)); exits without a term keep their undisturbed rate; GDD / CMI / soil 0 (the GDD x disturbance term is zero). NOT implemented: a disturbance
# switched on part-way through the stay. Window outcomes only (10/25/50 y from entry): S, CIF per destination, window shares CIF_ij(50)/(1 - S(50)), their entropy. Not integrated beyond 50 y.
# Method: stay_curve's grid (step 0.1 y, exact Weibull increments, TSD at the step midpoint); in each step the leavers S(start of step) x (1 - exp(-dH)), with dH the step's total from the exact Weibull increments, are split across the exits in proportion to their share of dH (exact within-step split, brief 19 Nov); the reference is the exact undisturbed
# calculation (6a, same integrals as rows 1-5). Refinement check at 0.05 and 0.01 y on all draws (stage refine, reported in 6c_check_refinement.csv). Effects per draw as paired differences against the reference: percentage
# points (S, CIF, shares), nats (entropy), ratio (mean time); group value / effect = median over the group's states per draw. 2,000 joint draws, seed 20261118, alpha <= 0 redrawn (as rows 1-6b).
# Stages (env STAGE): calc -> refine -> tables (paired tables, CSVs, checks) -> figs (env FIG_DRIVER = fire / pest / harv_light / harv_heavy, FIG_PART = state / cif / swin). Resumable (45 s per call): PENDING -> run again.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R")); source(here::here("R", "13_fig_helpers.R"))
STAGE <- Sys.getenv("STAGE", "calc"); BUDGET <- as.numeric(Sys.getenv("BUDGET", "20")); T00 <- Sys.time(); el <- function() as.numeric(difftime(Sys.time(), T00, units = "secs"))
N_DRAW <- 2000L; SEED <- 20261118L; CACHE <- file.path(Sys.getenv("HOME"), "cache", "6c_C"); CACHE_OLD <- file.path(Sys.getenv("HOME"), "cache", "6c")
# 6c_C = exact within-step split (19 Nov); 6c = first run with the midpoint-survival split (kept for the before / after comparison)
HZ <- c(10, 25, 50); H_REF <- c(0.05, 0.01); CHUNK <- 200L
OUT6 <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay", "3_06_scenarios", "6c"); ROW <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE); dir.create(OUT6, recursive = TRUE, showWarnings = FALSE)
SCN <- CJ(driver = c("fire", "pest", "harv_light", "harv_heavy"), level = c(0, 10, 25, 40), sorted = FALSE); SCN[, id := paste0(driver, "_d", level)]; setcolorder(SCN, "id")
done <- function() { cat("COMPLETE (", round(el()), "s )\n"); invisible() }; pending <- function(what) { cat("PENDING:", what, "- run again (", round(el()), "s )\n"); quit(save = "no") }
ONLY <- Sys.getenv("ONLY"); IDS <- if (nzchar(ONLY)) strsplit(ONLY, ",")[[1]] else SCN$id

# ==== stage calc ===============================================================================================================================================================
if (STAGE == "calc") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  f <- file.path(CACHE, "ref.rds"); if (!file.exists(f) && !nzchar(ONLY)) { options(share_cache = file.path(CACHE, "sh_ref")); r <- scenario_outcomes(m); r$P <- r$CIF <- r$S_hor <- NULL; saveRDS(r, f); cat("reference (undisturbed, exact):", round(el()), "s\n") }
  for (s in IDS) { f <- file.path(CACHE, paste0(s, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(s); sc <- SCN[id == s]; saveRDS(disturbed_outcomes(m, sc$driver, sc$level), f); cat(s, round(el()), "s\n") }
  if (!all(file.exists(file.path(CACHE, c("ref.rds", paste0(SCN$id, ".rds")))))) pending("other scenarios"); done() }

# ==== stage refine =============================================================================================================================================================
# Grid refinement: every scenario recomputed at step 0.05 and 0.01 y on all 2,001 parameter rows (in chunks of 200 rows) and compared with the 0.1 y results.
if (STAGE == "refine") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); nd <- nrow(m$PAR[[1]]); CH <- split(seq_len(nd), ceiling(seq_len(nd) / CHUNK))
  for (s in IDS) { sc <- SCN[id == s]; x1 <- readRDS(file.path(CACHE, paste0(s, ".rds")))
    for (h in H_REF) for (k in seq_along(CH)) { f <- file.path(CACHE, sprintf("rf_%s_%s_%02d.rds", s, h, k)); if (file.exists(f)) next; if (el() > BUDGET) pending(sprintf("refine %s h = %s", s, h)); rw <- CH[[k]]
      xh <- disturbed_outcomes(m, sc$driver, sc$level, h = h, rows = rw, cores = 1L); mx <- function(A, B) { D <- abs(A - B); c(all = max(D, na.rm = TRUE), point = if (1L %in% rw) max(if (length(dim(D)) == 3L) D[1, , ] else D[1, ], na.rm = TRUE) else NA_real_) }
      q <- c(lapply(c("S10", "S25", "S50", "Hwin"), function(v) mx(xh$by[[v]], x1$by[[v]][rw, , drop = FALSE])), lapply(c("cif10", "cif25", "cif50", "wshare"), function(v) mx(xh$dest[[v]], x1$dest[[v]][rw, , , drop = FALSE])))
      names(q) <- c("S10", "S25", "S50", "Hwin", "cif10", "cif25", "cif50", "wshare"); saveRDS(list(q = q, xh = xh), f) }
    cat("refine", s, round(el()), "s\n") }
  if (length(list.files(CACHE, pattern = "^rf_")) < nrow(SCN) * length(H_REF) * length(CH)) pending("other scenarios"); done() }

# ==== stage tables =============================================================================================================================================================
if (STAGE == "tables") {
  ref <- readRDS(file.path(CACHE, "ref.rds")); obj <- c(list(ref = ref), setNames(lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0(s, ".rds")))), SCN$id))
  for (s in IDS) { f <- file.path(CACHE, paste0("tab_", s, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("tables", s)); saveRDS(scn_tabs(ref, obj[[s]], HZ, full = FALSE), f); cat("tables", s, round(el()), "s\n") }
  if (!all(file.exists(file.path(CACHE, paste0("tab_", SCN$id, ".rds"))))) pending("tables (other scenarios)")
  if (length(list.files(CACHE, pattern = "^rf_")) < nrow(SCN) * length(H_REF) * length(split(seq_len(N_DRAW + 1L), ceiling(seq_len(N_DRAW + 1L) / CHUNK)))) pending("refinement not finished (stage refine)")
  tg <- lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0("tab_", s, ".rds")))); names(tg) <- SCN$id; write_scn_tables(tg, SCN, OUT6, "6c", HZ, full = FALSE); cat("tables written to", OUT6, "\n")
  # refinement summary (largest difference over all draws, states and routes; point = pooled estimates)
  rf <- rbindlist(lapply(SCN$id, function(s) rbindlist(lapply(H_REF, function(h) { z <- lapply(list.files(CACHE, pattern = sprintf("^rf_%s_%s_", s, h), full.names = TRUE), readRDS); z <- lapply(z, `[[`, "q")
    rbindlist(lapply(setdiff(names(z[[1]]), "m50"), function(v) data.table(id = s, h = h, quantity = v, max_abs_diff_all_draws = max(vapply(z, function(q) q[[v]]["all"], 0)), max_abs_diff_point = max(vapply(z, function(q) q[[v]]["point"], 0), na.rm = TRUE)))) }))))
  rf <- merge(SCN[, .(id, driver, level)], rf, by = "id", sort = FALSE); fwrite(rf, file.path(OUT6, "6c_check_refinement.csv")); rfs <- rf[, .(max_all = max(max_abs_diff_all_draws), max_point = max(max_abs_diff_point)), by = .(h, quantity)]; cat("\nGrid refinement (0.1 y results against h; largest over all 16 scenarios, draws, states, routes):\n"); print(rfs, nrow = 30)
  # ---- checks ----------------------------------------------------------------------------------------------------------------------------------------------------------------
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); chk <- list(); ckf <- function(name, val, lim) { chk[[name]] <<- c(val, lim); if (!is.finite(val) || val > lim) stop("FATAL CHECK: ", name, " value ", signif(val, 3), " limit ", lim) }
  ck <- function(name, val, lim) { chk[[name]] <<- c(val, lim); stopifnot(is.finite(val)); if (val > lim) cat("CHECK EXCEEDS LIMIT:", substr(name, 1, 110), "value", signif(val, 3), "limit", lim, "\n") }; K <- vapply(ORDER, function(o) length(m$EX[[o]]$to), 0L)
  r1 <- fread(file.path(ROW, "3_01_stay_by_state.csv")); r2 <- fread(file.path(ROW, "3_02_mean_time_by_state.csv")); r3 <- fread(file.path(ROW, "3_03_cif_by_transition.csv")); r4 <- fread(file.path(ROW, "3_04_share_by_transition.csv")); r5 <- fread(file.path(ROW, "3_05_entropy_by_state.csv"))
  ck("reference = row 1 S(10/25/50), point and median", max(unlist(lapply(HZ, function(h) { x <- r1[horizon == h]; c(abs(x$S_point - ref$by[[paste0("S", h)]][1, x$origin]), abs(x$S_median - apply(ref$by[[paste0("S", h)]][-1, x$origin], 2, median))) }))), 1e-8)
  ck("reference = row 2 full mean time, point and median", max(abs(r2$m_point - ref$by$mfull[1, r2$origin]), abs(r2$m_median - apply(ref$by$mfull[-1, r2$origin], 2, median))), 1e-8)
  ck("reference = row 3 CIF(10/25/50), point", max(unlist(lapply(HZ, function(h) { x <- r3[horizon == h]; abs(x$point - mapply(function(o, d) ref$dest[[paste0("cif", h)]][1, o, d], x$origin, x$dest)) }))), 1e-8)
  ck("reference = row 4 shares, point and median", max(abs(r4$point - mapply(function(o, d) ref$dest$pfull[1, o, d], r4$origin, r4$dest)), abs(r4$median - mapply(function(o, d) median(ref$dest$pfull[-1, o, d]), r4$origin, r4$dest))), 1e-8)
  ck("reference = row 5 entropy, point and median", max(abs(r5$H_point - ref$by$Hfull[1, r5$origin]), abs(r5$H_median - apply(ref$by$Hfull[-1, r5$origin], 2, median))), 1e-8)
  nterm <- function(o, dist) sum(vapply(m$EX[[o]]$lb, function(lb) DIST_TERMS[[dist]][1] %in% colnames(m$PAR[[lb]]), TRUE))   # exits of origin o with a term for the disturbance
  for (s in SCN$id) { x <- obj[[s]]; sc <- SCN[id == s]; nm <- function(t) paste0(t, " [", s, "]")
    ckf(nm("S + sum CIF = 1 at 10, 25 and 50 y, every draw and state (exact split)"), max(vapply(ORDER, function(o) max(abs(x$by$S10[, o] + rowSums(x$dest$cif10[, o, ], na.rm = TRUE) - 1), abs(x$by$S25[, o] + rowSums(x$dest$cif25[, o, ], na.rm = TRUE) - 1), abs(x$by$S50[, o] + rowSums(x$dest$cif50[, o, ], na.rm = TRUE) - 1)), 0)), 1e-10)
    ck(nm("window shares sum to 1"), max(vapply(ORDER, function(o) max(abs(rowSums(x$dest$wshare[, o, ], na.rm = TRUE) - 1)), 0)), 1e-5)
    ck(nm("S nonincreasing in time, CIF nondecreasing in time (all draws, 1e-12)"), max(0, max(x$by$S25 - x$by$S10), max(x$by$S50 - x$by$S25), -min(x$by$S50), max(x$by$S10 - 1), max(x$dest$cif10 - x$dest$cif25, na.rm = TRUE), max(x$dest$cif25 - x$dest$cif50, na.rm = TRUE), -min(x$dest$cif10, na.rm = TRUE)), 1e-12)
    ck(nm("0 <= window entropy <= log K"), max(0, -min(x$by$Hwin), max(sweep(x$by$Hwin, 2, log(K[ORDER])))), 1e-8)
    nt <- vapply(ORDER, nterm, 0L, dist = sc$driver); un <- ORDER[nt == 0L]   # origins in which no exit has a term for this disturbance: must equal the undisturbed reference
    if (length(un)) ck(nm(sprintf("origins without any term for the disturbance (%s) equal the reference, S(10/25/50) and CIF", paste(un, collapse = ", "))), max(sapply(un, function(o) max(abs(x$by$S10[, o] - ref$by$S10[, o]), abs(x$by$S25[, o] - ref$by$S25[, o]), abs(x$by$S50[, o] - ref$by$S50[, o]), abs(x$dest$cif50[, o, ] - ref$dest$cif50[, o, ]), na.rm = TRUE))), 1e-8) }
  chk[["origins with no exit carrying a term for the disturbance (fire / pest / harv_light / harv_heavy)"]] <- c(NA, NA)
  # old B (R/16_figures_B.R, scen 'dist', mode 'entry', GDD 0): TSD = t, i.e. d = 0 on the same 0.1 y grid and the same CIF scheme: stay50, cif50, next50
  B <- fread(file.path(RUN_OUT_DIR, "figures", "B", "B_quantities.csv"))[scen == "dist" & mode == "entry" & zg == 0 & zc == 0 & zs == 0]; cmp <- list()
  for (dd in unique(SCN$driver)) { b <- B[dist == dd]; x <- obj[[paste0(dd, "_d0")]]
    cmp[[dd]] <- rbindlist(list(b[quantity == "stay50", .(quantity = "S(50)", origin, dest = NA_character_, B = est)][, new := x$by$S50[1, origin]],
      b[quantity == "cif50", .(quantity = "CIF(50)", origin, dest, B = est)][, new := mapply(function(o, d) x$dest$cif50[1, o, d], origin, dest)], b[quantity == "next50", .(quantity = "share among leavers (window)", origin, dest, B = est)][, new := mapply(function(o, d) x$dest$wshare[1, o, d], origin, dest)]))[, driver := dd] }
  cmp <- rbindlist(cmp); cmp[, diff := new - B]; fwrite(cmp, file.path(OUT6, "6c_check_old_B.csv")); print(cmp[, .(n = .N, max_abs_diff = max(abs(diff))), by = .(driver, quantity)], nrow = 30)
  ck("difference to old B (midpoint-survival split) at d = 0, all quantities, 4 disturbances; reported, no limit", cmp[, max(abs(diff))], Inf)
  for (v in c("S10", "S25", "S50", "cif10", "cif25", "cif50", "wshare")) ck(sprintf("grid refinement 0.01 y vs 0.1 y, %s (all draws, all scenarios)", v), rf[h == 0.01 & quantity == v, max(max_abs_diff_all_draws)], 1e-4)
  ck("grid refinement 0.01 y vs 0.1 y, window entropy (nats)", rf[h == 0.01 & quantity == "Hwin", max(max_abs_diff_all_draws)], 1e-3)
  e <- fread(file.path(OUT6, "6c_S_by_state.csv"))[horizon == 50]; ck("effect point = 100 (disturbed - reference), S(50)", max(abs(e$eff_point - 100 * (e$scn_point - e$ref_point))), 1e-9)
  cat("\nChecks (value, limit):\n"); print(data.table(check = substr(names(chk), 1, 100), value = signif(vapply(chk, `[`, 0, 1), 3), limit = vapply(chk, `[`, 0, 2))[, pass := is.na(value) | value <= limit], nrow = 200); fwrite(data.table(check = names(chk), value = vapply(chk, `[`, 0, 1), limit = vapply(chk, `[`, 0, 2)), file.path(OUT6, "6c_checks.csv"))
  done() }

# ==== stage fine ===============================================================================================================================================================
# Tables of the 0.01 y refinement (all 2,001 parameter rows, assembled from the chunks of stage refine) written to CACHE/fine_tables, for the comparison in stage compare.
if (STAGE == "fine") {
  ref <- readRDS(file.path(CACHE, "ref.rds")); nd <- N_DRAW + 1L; CH <- split(seq_len(nd), ceiling(seq_len(nd) / CHUNK)); dir.create(file.path(CACHE, "fine_tables"), showWarnings = FALSE)
  for (s in IDS) { f <- file.path(CACHE, paste0("tabfine_", s, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("fine", s))
    xs <- lapply(seq_along(CH), function(k) readRDS(file.path(CACHE, sprintf("rf_%s_%s_%02d.rds", s, 0.01, k)))$xh); x <- xs[[1]]
    for (v in names(x$by)) x$by[[v]] <- do.call(rbind, lapply(xs, function(z) z$by[[v]])); for (v in names(x$dest)) { A <- array(NA_real_, c(nd, 13, 13), dimnames = list(NULL, ORDER, ORDER)); for (k in seq_along(CH)) A[CH[[k]], , ] <- xs[[k]]$dest[[v]]; x$dest[[v]] <- A }
    saveRDS(scn_tabs(ref, x, HZ, full = FALSE), f); cat("fine", s, round(el()), "s\n") }
  if (!all(file.exists(file.path(CACHE, paste0("tabfine_", SCN$id, ".rds"))))) pending("fine (other scenarios)")
  tg <- lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0("tabfine_", s, ".rds")))); names(tg) <- SCN$id; write_scn_tables(tg, SCN, file.path(CACHE, "fine_tables"), "6c", HZ, full = FALSE); done() }

# ==== stage compare ============================================================================================================================================================
# Effect tables (median and 95% limits) of (a) the first run with the midpoint-survival split (old), (b) the exact split at 0.1 y (new, the reported tables), (c) the exact split at 0.01 y (fine). Largest absolute differences per table and, separately,
# for the (scenario, origin) pairs that had S(50) + sum CIF(50) off by more than 1e-3 in the first run. Units: percentage points (S, CIF, shares), ratio (mean time), nats (entropy).
if (STAGE == "compare") {
  OLD <- file.path(Sys.getenv("HOME"), "6c_old_tables"); FINE <- file.path(CACHE, "fine_tables"); TB <- c("S_by_state", "cif_by_transition", "share_window_by_transition", "entropy_window_by_state", "S_by_group", "cif_origin_group_to_dest_group", "share_window_origin_group_to_dest_group")
  aff <- rbindlist(lapply(SCN$id, function(s) { x <- readRDS(file.path(CACHE_OLD, paste0(s, ".rds"))); E <- sapply(ORDER, function(o) abs(x$by$S50[, o] + rowSums(x$dest$cif50[, o, ], na.rm = TRUE) - 1)); data.table(id = s, origin = ORDER, n_cells = colSums(E > 1e-3)) }))[n_cells > 0]
  cat("previously affected (scenario, origin) pairs:", nrow(aff), "; cells:", sum(aff$n_cells), "\n"); keyc <- c("driver", "level", "origin", "dest", "horizon", "grouping", "group", "dgrouping", "dgroup", "move_type"); out <- list()
  for (tb in TB) { f <- sprintf("6c_%s.csv", tb); a <- fread(file.path(OLD, f)); b <- fread(file.path(OUT6, f)); c <- fread(file.path(FINE, f)); k <- intersect(keyc, names(a)); ec <- c("eff_median", "eff_lo", "eff_hi"); sc <- if (grepl("^(S|cif|share)", tb)) 100 else 1
    mg <- function(x, y) merge(x[, c(k, ec), with = FALSE], y[, c(k, ec), with = FALSE], by = k, suffixes = c(".x", ".y")); dif <- function(m, sub = NULL) { if (!is.null(sub)) m <- m[sub(m)]; sapply(ec, function(e) if (nrow(m)) max(abs(m[[paste0(e, ".x")]] - m[[paste0(e, ".y")]])) else NA_real_) }
    on <- mg(a, b); nf <- mg(b, c); isaff <- function(m) { id <- paste0(m$driver, "_d", m$level); paste(id, m$origin) %in% paste(aff$id, aff$origin) }
    r <- rbind(data.table(table = tb, comparison = "old (midpoint split, 0.1 y) vs exact 0.1 y", subset = "all", t(dif(on))), data.table(table = tb, comparison = "exact 0.1 y vs exact 0.01 y", subset = "all", t(dif(nf))),
      if ("origin" %in% k) rbind(data.table(table = tb, comparison = "old (midpoint split, 0.1 y) vs exact 0.1 y", subset = "previously affected origins", t(dif(on, isaff))), data.table(table = tb, comparison = "exact 0.1 y vs exact 0.01 y", subset = "previously affected origins", t(dif(nf, isaff)))))
    r[, (ec) := lapply(.SD, function(v) v * 1), .SDcols = ec]; out[[tb]] <- r }
  out <- rbindlist(out); fwrite(out, file.path(OUT6, "6c_check_exact_split.csv")); options(width = 200); print(out[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)], nrow = 80); done() }

# ==== stage figs ===============================================================================================================================================================
# Figure code shared with 6a and 6b: R/analysis/scenario_figs.R (window outcomes only, so no full-stay figures). Env: FIG_DRIVER, FIG_PART, FORCE, HZ_ONLY.
if (STAGE == "figs") { source(here::here("R", "analysis", "scenario_figs.R")); DRV <- Sys.getenv("FIG_DRIVER"); stopifnot(DRV %in% SCN$driver); SL <- paste0("d = ", sort(unique(SCN$level)), " y")
  scenario_figs("6c", DRV, Sys.getenv("FIG_PART"), OUT6, slab = function(l) paste0("d = ", l, " y"), slev = SL, ser = setNames(c("grey45", "#fdae6b", "#f16913", "#d94801", "#7f2704"), c("Undisturbed (reference)", SL)), ref_name = "Undisturbed (reference)",
                T0 = T00, budget = BUDGET, pending = pending, force = nzchar(Sys.getenv("FORCE")), hz_only = if (nzchar(Sys.getenv("HZ_ONLY"))) as.numeric(Sys.getenv("HZ_ONLY")) else NULL, hz_all = HZ, ncol_hm = 4, hm_w = 24, full = FALSE)
  done() }
