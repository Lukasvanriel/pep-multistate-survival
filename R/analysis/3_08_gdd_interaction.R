# Step 2, row 8 (script 3_08): does the GDD effect on the one-stay outcomes differ between disturbed and undisturbed stands? (Lukas, 20 Nov)
# Undisturbed stands (U): on the same 0.1 y grid as the disturbed stands (stage calcU; see there); 6a (exact integrals) is used only for the comparison checks.
# Scenarios: each disturbance (fire, pest, light harvest, heavy harvest) at time since disturbance d = 0, 10, 25, 40 y at the start of the stay (as 6c: from entry, TSD(t) = d + t, terms on from t = 0), at GDD z = -1 and +1 SD
# (CMI, soil 0), against the same disturbed stand at GDD 0 (the 6c scenario); the undisturbed GDD effect is the 6a scenario recomputed on the same grid (GDD -1 / +1 SD against GDD 0). All 13 states, window outcomes of row 6c: S(10/25/50), CIF per
# destination at 10/25/50, window shares CIF_ij(50) / (1 - S(50)), entropy of those shares. New runs: 32 (4 disturbances x 4 d x 2 GDD levels); the disturbed GDD 0 stands (6c, cache 6c_C) and the undisturbed stands (6a, cache 6a) are reused.
# Quantity per draw (paired): difference of differences, DD = [GDD effect in the disturbed stand] - [GDD effect in the undisturbed stand] = [Dz - D0] - [Uz - U0] = [Dz - Uz] - [D0 - U0] (the second form: the disturbance effect at GDD z minus at GDD 0).
# Units: percentage points (probabilities, shares), nats (entropy). Group value / effect = median over the group's states (destination tables: as rows 6) of each state's per-draw value; destination groups and types of move: an origin's values added up per draw.
# Table columns: ref_ = GDD effect, undisturbed (as 6a, same grid as the disturbed stands); scn_ = GDD effect, disturbed; eff_ = DD (scn_ - ref_); dist0_ = disturbance effect at GDD 0 (the 6c effect); distz_ = disturbance effect at GDD z; each as point / median / lo / hi
# (point = pooled estimates = row 1 of the draws, median and 2.5 / 97.5 percentiles over draws). 2,000 joint draws, seed 20261118, alpha <= 0 redrawn (as rows 1-7).
# Also (plan row 8, items 3-5): joint effect Dz - U0 (stage joint), the gamma = 0 version and the gamma part Dz - Dg (stages calcG / tabG / checkG), counts of units whose interval excludes 0 (stage count).
# Stages (env STAGE): calc (the 32 runs, cached in $HOME/cache/8) -> tab (merged tables per scenario, cached) -> refine (point-estimate rerun at 0.01 y) -> write (CSVs and checks) -> over (overview heatmaps / forests) -> figs (env FIG_DRIVER, FIG_PART).
# Resumable (BUDGET seconds per call); env SHARD = k/n splits calc, tab and refine over parallel processes; env CORES = cores per process.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R")); source(here::here("R", "13_fig_helpers.R"))
STAGE <- Sys.getenv("STAGE", "calc"); BUDGET <- as.numeric(Sys.getenv("BUDGET", "150")); T00 <- Sys.time(); el <- function() as.numeric(difftime(Sys.time(), T00, units = "secs"))
SHARD <- as.integer(strsplit(Sys.getenv("SHARD", "1/1"), "/")[[1]]); CORES <- as.integer(Sys.getenv("CORES", "1")); mine <- function(i) ((i - 1L) %% SHARD[2]) == (SHARD[1] - 1L)
N_DRAW <- 2000L; SEED <- 20261118L; HZ <- c(10, 25, 50); HM <- Sys.getenv("HOME"); CACHE <- file.path(HM, "cache", "8"); C6A <- file.path(HM, "cache", "6a"); C6C <- file.path(HM, "cache", "6c_C")
ROW <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); OUT8 <- file.path(ROW, "3_08_scenarios"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE); dir.create(OUT8, recursive = TRUE, showWarnings = FALSE)
SCN <- CJ(driver = c("fire", "pest", "harv_light", "harv_heavy"), level = c(0, 10, 25, 40), gdd = c(-1, 1), sorted = FALSE)
SCN[, `:=`(id = sprintf("%s_d%d_g%s", driver, as.integer(level), ifelse(gdd < 0, "m1", "p1")), drv8 = paste0(driver, "_g", ifelse(gdd < 0, "m1", "p1")))]
sgn <- function(v) ifelse(v < 0, "−1 SD", "+1 SD")
done <- function() { cat("COMPLETE (", round(el()), "s )\n"); invisible() }; pending <- function(what) { cat("PENDING:", what, "- run again (", round(el()), "s )\n"); quit(save = "no") }
KB <- c("S10", "S25", "S50", "Hwin"); KD <- c("cif10", "cif25", "cif50", "wshare")
pick <- function(x) list(by = x$by[KB], dest = x$dest[KD]); dif <- function(A, B) list(by = Map(`-`, A$by[KB], B$by[KB]), dest = Map(`-`, A$dest[KD], B$dest[KD]))
ld6a <- function(z) readRDS(file.path(C6A, if (z < 0) "gdd_m1.rds" else "gdd_p1.rds")); ldU <- function(z) readRDS(file.path(CACHE, sprintf("ug_%s.rds", c(`-1` = "m1", `0` = "0", `1` = "p1")[[as.character(z)]]))); ld6c <- function(dr, d) readRDS(file.path(C6C, sprintf("%s_d%d.rds", dr, as.integer(d))))

# ==== stage calc ===============================================================================================================================================================
if (STAGE == "calc") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  for (i in seq_len(nrow(SCN))) { if (!mine(i)) next; f <- file.path(CACHE, paste0(SCN$id[i], ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(SCN$id[i])
    x <- disturbed_outcomes(m, SCN$driver[i], SCN$level[i], cores = CORES, zg = SCN$gdd[i]); saveRDS(x, f); cat(SCN$id[i], round(el()), "s\n") }
  done() }

# ==== stage calcU ==============================================================================================================================================================
# The undisturbed stands at GDD -1 / 0 / +1 SD on the SAME 0.1 y grid and the same CIF split as the disturbed stands (disturbed_outcomes with dist = "none"), so that the numerical error of the grid cancels in the differences: an exit
# without any term for the disturbance gives exactly 0 difference (found 20 Nov: against the exact integrals of 6a the grid CIF differs by up to 5e-4, which would show as a spurious interaction in unaffected exits).
if (STAGE == "calcU") { m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  for (z in c(-1, 0, 1)) { f <- file.path(CACHE, sprintf("ug_%s.rds", c(`-1` = "m1", `0` = "0", `1` = "p1")[[as.character(z)]])); if (!file.exists(f)) { saveRDS(disturbed_outcomes(m, "none", 0, cores = max(1L, CORES), zg = z), f); cat("ug", z, round(el()), "s\n") } }
  done() }
if (STAGE == "tabA") { for (z in c(-1, 1)) { f <- file.path(CACHE, sprintf("tabA_%s.rds", ifelse(z < 0, "m1", "p1"))); if (!file.exists(f)) { saveRDS(scn_tabs(pick(ldU(0)), pick(ldU(z)), HZ, FALSE), f); cat("tabA", z, round(el()), "s\n") } }; done() }

# ==== stage tab ================================================================================================================================================================
# per scenario: three table sets with the row 6 functions (scn_tabs): A = GDD effect undisturbed (Uz against U0), B = GDD effect disturbed (Dz against D0), C = disturbance effect at GDD z against at GDD 0 ((Dz - Uz) against (D0 - U0)),
# merged into one set. C's ref_ / scn_ are disturbance effects on the 0-1 scale (x 100 below); A and B give ref_ and scn_ of the final tables, C gives eff_.
mrg <- function(a, b, c, pp) { k <- grep("^(ref|scn|eff)_", names(c), invert = TRUE, value = TRUE); stopifnot(isTRUE(all.equal(a[, k, with = FALSE], c[, k, with = FALSE])), isTRUE(all.equal(b[, k, with = FALSE], c[, k, with = FALSE])))
  s <- if (pp) 100 else 1; out <- c[, k, with = FALSE]
  for (q in Q_NAMES) out[[paste0("ref_", q)]] <- a[[paste0("eff_", q)]]; for (q in Q_NAMES) out[[paste0("scn_", q)]] <- b[[paste0("eff_", q)]]; for (q in Q_NAMES) out[[paste0("eff_", q)]] <- c[[paste0("eff_", q)]]
  for (q in Q_NAMES) out[[paste0("dist0_", q)]] <- s * c[[paste0("ref_", q)]]; for (q in Q_NAMES) out[[paste0("distz_", q)]] <- s * c[[paste0("scn_", q)]]; out }
tabs_one <- function(sc) { U0 <- ldU(0); Uz <- ldU(sc$gdd); D0 <- ld6c(sc$driver, sc$level); Dz <- readRDS(file.path(CACHE, paste0(sc$id, ".rds")))
  tA <- readRDS(file.path(CACHE, sprintf("tabA_%s.rds", ifelse(sc$gdd < 0, "m1", "p1")))); tC <- scn_tabs(dif(D0, U0), dif(Dz, Uz), HZ, FALSE); old <- readRDS(file.path(CACHE, paste0("tab_", sc$id, ".rds")))   # old: first merge; its scn_ columns (GDD effect, disturbed; Dz against D0) are unchanged
  out <- list(); for (nm in names(tC)) out[[nm]] <- setNames(lapply(names(tC[[nm]]), function(p) { b <- copy(old[[nm]][[p]]); for (q in Q_NAMES) set(b, j = paste0("eff_", q), value = b[[paste0("scn_", q)]]); mrg(tA[[nm]][[p]], b, tC[[nm]][[p]], nm != "Hw") }), names(tC[[nm]])); out }
if (STAGE == "tab") {
  for (i in seq_len(nrow(SCN))) { if (!mine(i)) next; f <- file.path(CACHE, paste0("tab2_", SCN$id[i], ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("tab", SCN$id[i]))
    if (!file.exists(file.path(CACHE, paste0(SCN$id[i], ".rds")))) stop("run stage calc first: ", SCN$id[i]); saveRDS(tabs_one(SCN[i]), f); cat("tab", SCN$id[i], round(el()), "s\n") }
  done() }

# ==== stage refine =============================================================================================================================================================
# point estimate only (row 1 of the draws) rerun on a 0.01 y grid; compared with the 0.1 y results of the calc stage
if (STAGE == "refine") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  for (i in seq_len(nrow(SCN))) { if (!mine(i)) next; f <- file.path(CACHE, paste0("rf_", SCN$id[i], ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("refine", SCN$id[i]))
    x1 <- readRDS(file.path(CACHE, paste0(SCN$id[i], ".rds"))); xh <- disturbed_outcomes(m, SCN$driver[i], SCN$level[i], h = 0.01, rows = 1L, cores = 1L, zg = SCN$gdd[i])
    mx <- function(A, B) max(abs(A - B), na.rm = TRUE); q <- c(vapply(c("S10", "S25", "S50", "Hwin"), function(v) mx(xh$by[[v]][1, ], x1$by[[v]][1, ]), 0), vapply(c("cif10", "cif25", "cif50", "wshare"), function(v) mx(xh$dest[[v]][1, , ], x1$dest[[v]][1, , ]), 0))
    saveRDS(q, f); cat("refine", SCN$id[i], round(el()), "s\n") }
  done() }

# ==== stage write ==============================================================================================================================================================
if (STAGE == "write") {
  fl <- file.path(CACHE, paste0("tab2_", SCN$id, ".rds")); if (!all(file.exists(fl))) pending("tab (other scenarios)")
  if (!all(file.exists(file.path(CACHE, paste0("rf_", SCN$id, ".rds"))))) pending("refine (other scenarios)")
  tg <- lapply(fl, readRDS); names(tg) <- SCN$id; write_scn_tables(tg, SCN[, .(id, driver = drv8, level)], OUT8, "3_08", HZ, full = FALSE)
  for (f in list.files(OUT8, pattern = "^3_08_.*\\.csv$", full.names = TRUE)) { if (grepl("checks|check_", f)) next; d <- fread(f); if ("disturbance" %in% names(d)) next
    d[, `:=`(disturbance = sub("_g(m1|p1)$", "", driver), gdd = ifelse(grepl("_gm1$", driver), -1, 1))]; setcolorder(d, c("driver", "disturbance", "level", "gdd")); fwrite(d, f) }
  cat("tables written to", OUT8, "\n")
  # ---- checks ---------------------------------------------------------------------------------------------------------------------------------------------------------------
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); chk <- list()
  ckf <- function(name, val, lim) { chk[[name]] <<- c(val, lim); if (!is.finite(val) || val > lim) stop("FATAL CHECK: ", name, " value ", signif(val, 3), " limit ", lim) }
  ck <- function(name, val, lim) { chk[[name]] <<- c(val, lim); stopifnot(is.finite(val)); if (val > lim) cat("CHECK EXCEEDS LIMIT:", substr(name, 1, 110), "value", signif(val, 3), "limit", lim, "\n") }
  K <- vapply(ORDER, function(o) length(m$EX[[o]]$to), 0L); nterm <- function(o, dist) sum(vapply(m$EX[[o]]$lb, function(lb) DIST_TERMS[[dist]][1] %in% colnames(m$PAR[[lb]]), TRUE))
  U0 <- readRDS(file.path(C6A, "ref.rds")); R6 <- readRDS(file.path(C6C, "ref.rds")); Ug0 <- ldU(0)
  ck("undisturbed reference of 6a = of 6c (all outcome arrays)", max(vapply(KB, function(v) max(abs(U0$by[[v]] - R6$by[[v]])), 0), vapply(KD, function(v) max(abs(U0$dest[[v]] - R6$dest[[v]]), na.rm = TRUE), 0)), 1e-8)
  gx <- function(z) { A <- if (z == 0) U0 else ld6a(z); B <- ldU(z); c(S = max(vapply(c("S10", "S25", "S50"), function(v) max(abs(A$by[[v]] - B$by[[v]])), 0)), cif = max(vapply(c("cif10", "cif25", "cif50"), function(v) max(abs(A$dest[[v]] - B$dest[[v]]), na.rm = TRUE), 0)), wshare = max(abs(A$dest$wshare - B$dest$wshare), na.rm = TRUE), Hwin = max(abs(A$by$Hwin - B$by$Hwin))) }
  gg <- sapply(c(-1, 0, 1), gx); ck("undisturbed stands on the 0.1 y grid vs exact (6a), S(10/25/50): equal (S is exact at any grid step)", max(gg["S", ]), 1e-12)
  ck("undisturbed stands on the 0.1 y grid vs exact (6a), CIF: difference reported, no limit", max(gg["cif", ]), Inf); ck("undisturbed stands on the 0.1 y grid vs exact (6a), window shares: difference reported, no limit", max(gg["wshare", ]), Inf); ck("undisturbed stands on the 0.1 y grid vs exact (6a), window entropy (nats): difference reported, no limit", max(gg["Hwin", ]), Inf)
  # (1) the disturbance effect at GDD 0 equals the 6c tables; (2) the undisturbed GDD effect equals the 6a tables
  cmpf <- function(new, old, keys, nn, on) { a <- new[, c(keys, paste0(nn, "_", Q_NAMES)), with = FALSE]; setnames(a, paste0(nn, "_", Q_NAMES), paste0("n_", Q_NAMES)); b <- old[, c(keys, paste0(on, "_", Q_NAMES)), with = FALSE]; setnames(b, paste0(on, "_", Q_NAMES), paste0("o_", Q_NAMES))
    a <- merge(a, b, by = keys); stopifnot(nrow(a) == nrow(new)); max(vapply(Q_NAMES, function(q) max(abs(a[[paste0("n_", q)]] - a[[paste0("o_", q)]])), 0)) }
  for (tb in list(c("S_by_state", "origin"), c("entropy_window_by_state", "origin"), c("cif_by_transition", "origin", "dest"), c("share_window_by_transition", "origin", "dest"))) {
    nw <- fread(file.path(OUT8, paste0("3_08_", tb[1], ".csv"))); ky <- c(setdiff(tb[-1], NULL), if ("horizon" %in% names(nw)) "horizon")
    o6 <- fread(file.path(ROW, "3_06_scenarios", "6c", paste0("6c_", tb[1], ".csv"))); o6[, disturbance := driver]; nw1 <- copy(nw); nw1[, driver := NULL]; setnames(nw1, "disturbance", "driver")
    lm <- if (tb[1] == "S_by_state") 1e-9 else Inf
    ck(sprintf("disturbance effect at GDD 0 (dist0_) vs 6c table %s (point, median, lo, hi; pp / nats; exact vs grid reference, reported)", tb[1]), cmpf(nw1, o6, c("driver", "level", ky), "dist0", "eff"), lm)
    o6a <- fread(file.path(ROW, "3_06_scenarios", "6a", paste0("6a_", tb[1], ".csv")))[driver == "GDD"]; setnames(o6a, "level", "gdd"); nw2 <- copy(nw)[, level := NULL]; nw2 <- nw2[, .SD[1], by = c("gdd", ky)]
    ck(sprintf("undisturbed GDD effect (ref_) vs 6a table %s (point, median, lo, hi; pp / nats; grid vs exact, reported)", tb[1]), cmpf(nw2, o6a[, c("gdd", ky, paste0("eff_", Q_NAMES)), with = FALSE], c("gdd", ky), "ref", "eff"), lm)
    ck(sprintf("undisturbed GDD effect (ref_) is the same in all 32 scenarios, table %s", tb[1]), nw[, .(r = max(ref_point) - min(ref_point), r2 = max(ref_lo) - min(ref_lo)), by = c("gdd", ky)][, max(r, r2)], 1e-12) }
  # (3) the two readings of DD are the same number: per draw from the arrays, and in the tables at the point estimate
  dd_arr <- 0; for (i in seq_len(nrow(SCN))) { sc <- SCN[i]; Dz <- readRDS(file.path(CACHE, paste0(sc$id, ".rds"))); D0 <- ld6c(sc$driver, sc$level); Uz <- ldU(sc$gdd)
    f1 <- function(a, b, c, d) abs(((a - b) - (c - d)) - ((a - c) - (b - d))); dd_arr <- max(dd_arr, vapply(KB, function(v) max(f1(Dz$by[[v]], D0$by[[v]], Uz$by[[v]], Ug0$by[[v]])), 0), vapply(KD, function(v) max(f1(Dz$dest[[v]], D0$dest[[v]], Uz$dest[[v]], Ug0$dest[[v]]), na.rm = TRUE), 0)) }
  ck("GDD reading [Dz - D0] - [Uz - U0] = disturbance reading [Dz - Uz] - [D0 - U0], every draw, outcome and scenario", dd_arr, 1e-12)
  for (tb in c("S_by_state", "cif_by_transition", "share_window_by_transition", "entropy_window_by_state")) { nw <- fread(file.path(OUT8, paste0("3_08_", tb, ".csv")));
    ck(sprintf("table %s: eff_point = scn_point - ref_point", tb), max(abs(nw$eff_point - (nw$scn_point - nw$ref_point))), 1e-9)
    ck(sprintf("table %s: eff_point = distz_point - dist0_point", tb), max(abs(nw$eff_point - (nw$distz_point - nw$dist0_point))), 1e-9) }
  # (4) validity of every new scenario; (5) origins without a term for the disturbance: nothing changes; (6) single-exit origins: closed-form ratio of the cumulative hazards
  single <- ORDER[K == 1L]; cat("single-exit origins:", if (length(single)) paste(single, collapse = ", ") else "none", "\n")
  for (i in seq_len(nrow(SCN))) { sc <- SCN[i]; s <- sc$id; x <- readRDS(file.path(CACHE, paste0(s, ".rds"))); Uz <- ldU(sc$gdd); nm <- function(t) paste0(t, " [", s, "]")
    ckf(nm("S + sum CIF = 1 at 10, 25 and 50 y, every draw and state"), max(vapply(ORDER, function(o) max(abs(x$by$S10[, o] + rowSums(x$dest$cif10[, o, ], na.rm = TRUE) - 1), abs(x$by$S25[, o] + rowSums(x$dest$cif25[, o, ], na.rm = TRUE) - 1), abs(x$by$S50[, o] + rowSums(x$dest$cif50[, o, ], na.rm = TRUE) - 1)), 0)), 1e-10)
    ck(nm("window shares sum to 1"), max(vapply(ORDER, function(o) max(abs(rowSums(x$dest$wshare[, o, ], na.rm = TRUE) - 1)), 0)), 1e-5)
    ck(nm("S nonincreasing in time, CIF nondecreasing in time, values in [0, 1]"), max(0, max(x$by$S25 - x$by$S10), max(x$by$S50 - x$by$S25), -min(x$by$S50), max(x$by$S10 - 1), max(x$dest$cif10 - x$dest$cif25, na.rm = TRUE), max(x$dest$cif25 - x$dest$cif50, na.rm = TRUE), -min(x$dest$cif10, na.rm = TRUE)), 1e-12)
    ck(nm("0 <= window entropy <= log K"), max(0, -min(x$by$Hwin), max(sweep(x$by$Hwin, 2, log(K[ORDER])))), 1e-8)
    nt <- vapply(ORDER, nterm, 0L, dist = sc$driver); un <- ORDER[nt == 0L]
    if (length(un)) ck(nm(sprintf("origins without any term for the disturbance (%s) equal the undisturbed stand at the same GDD (same grid), S and CIF", paste(un, collapse = ", "))), max(sapply(un, function(o) max(abs(x$by$S10[, o] - Uz$by$S10[, o]), abs(x$by$S25[, o] - Uz$by$S25[, o]), abs(x$by$S50[, o] - Uz$by$S50[, o]), abs(x$dest$cif50[, o, ] - Uz$dest$cif50[, o, ]), na.rm = TRUE))), 1e-12)
    if (length(single)) { tm <- DIST_TERMS[[sc$driver]]; D0 <- ld6c(sc$driver, sc$level)
      rr <- sapply(single, function(o) { X <- m$PAR[[m$EX[[o]]$lb]]; b <- gcol(X, "z_gdd_3") + if (tm[1] %in% colnames(X)) gcol(X, tm[2]) else 0; e <- 0
        for (v in c("S10", "S25", "S50")) { h0 <- -log(D0$by[[v]][, o]); hz <- -log(x$by[[v]][, o]); ok <- h0 > 1e-3; e <- max(e, abs(hz[ok] / h0[ok] / exp(b[ok] * sc$gdd) - 1)) }; e })
      ck(nm(sprintf("single-exit origins (%s): cumulative hazard at GDD z / at GDD 0 = exp((GDD + GDD x disturbance coefficient) z), all draws", paste(single, collapse = ", "))), max(rr), 1e-7) } }
  # (7) independent integration of S at the point estimate (variable change w = u^alpha, stats::integrate), all origins and scenarios
  S_ind <- function(o, dist, d, zg, t) { ex <- m$EX[[o]]$lb; if (!length(ex)) return(1); tm <- DIST_TERMS[[dist]]; H <- 0
    for (lb in ex) { X <- m$PAR[[lb]][1, , drop = FALSE]; al <- X[, "alpha"]; eta <- X[, "b0y"] + gcol(X, "z_gdd_3") * zg
      if (tm[1] %in% colnames(X)) { eta <- eta + X[, tm[1]] + gcol(X, tm[2]) * zg; cc <- gcol(X, tm[3]); g <- local({ eta <- eta; cc <- cc; al <- al; function(w) exp(eta + cc * f_tsd(d + w^(1 / al))) }) } else g <- local({ eta <- eta; function(w) rep(exp(eta), length(w)) })
      H <- H + stats::integrate(g, 0, t^al, rel.tol = 1e-10, subdivisions = 500L)$value }; exp(-H) }
  ind <- 0; for (i in seq_len(nrow(SCN))) { sc <- SCN[i]; x <- readRDS(file.path(CACHE, paste0(sc$id, ".rds"))); for (o in ORDER) for (h in HZ) ind <- max(ind, abs(S_ind(o, sc$driver, sc$level, sc$gdd, h) - x$by[[paste0("S", h)]][1, o])) }
  ck("independent integration of S(10/25/50) at the point estimate (all 13 origins, 32 scenarios) vs the 0.1 y grid", ind, 1e-4)
  rf <- do.call(rbind, lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0("rf_", s, ".rds"))))); for (v in c("S10", "S25", "S50", "cif10", "cif25", "cif50", "wshare")) ck(sprintf("grid refinement 0.01 y vs 0.1 y at the point estimate, %s (all scenarios)", v), max(rf[, v]), 1e-4)
  ck("grid refinement 0.01 y vs 0.1 y at the point estimate, window entropy (nats)", max(rf[, "Hwin"]), 1e-3)
  cat("\nChecks (value, limit):\n"); options(width = 220); print(data.table(check = substr(names(chk), 1, 110), value = signif(vapply(chk, `[`, 0, 1), 3), limit = vapply(chk, `[`, 0, 2))[, pass := value <= limit], nrow = 400); fwrite(data.table(check = names(chk), value = vapply(chk, `[`, 0, 1), limit = vapply(chk, `[`, 0, 2)), file.path(OUT8, "3_08_checks.csv"))
  done() }

# ==== stage joint ==============================================================================================================================================================
# Joint effect (plan row 8, item 3): Y(GDD g, disturbance k at d) - Y(GDD 0, undisturbed), per draw; same table functions (scn_tabs) and units as row 6; ref_ = undisturbed at GDD 0, scn_ = disturbed at GDD g, eff_ = joint effect.
if (STAGE == "joint") {
  for (i in seq_len(nrow(SCN))) { if (!mine(i)) next; f <- file.path(CACHE, paste0("tabJ_", SCN$id[i], ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("joint", SCN$id[i]))
    saveRDS(scn_tabs(pick(ldU(0)), pick(readRDS(file.path(CACHE, paste0(SCN$id[i], ".rds")))), HZ, FALSE), f); cat("joint", SCN$id[i], round(el()), "s\n") }
  fl <- file.path(CACHE, paste0("tabJ_", SCN$id, ".rds")); if (!all(file.exists(fl))) pending("joint (other scenarios)")
  tg <- lapply(fl, readRDS); names(tg) <- SCN$id; write_scn_tables(tg, SCN[, .(id, driver = drv8, level)], OUT8, "3_08_joint", HZ, full = FALSE)
  for (f in list.files(OUT8, pattern = "^3_08_joint_.*\\.csv$", full.names = TRUE)) { d <- fread(f); if ("disturbance" %in% names(d)) next
    d[, `:=`(disturbance = sub("_g(m1|p1)$", "", driver), gdd = ifelse(grepl("_gm1$", driver), -1, 1))]; setcolorder(d, c("driver", "disturbance", "level", "gdd")); fwrite(d, f) }
  done() }

# ==== stages calcG / tabG / checkG: the "gamma = 0 version" (plan row 8, item 4) ==============================================================================================================
# Same model, same draws, disturbed stands at GDD +-1 SD with the GDD x disturbance coefficients set to 0 (gam = 0 in stay_curve): Dg. Interaction with gamma = 0: DD0 = [Dg - D0] - [Uz - U0] (D0 unchanged: the term is 0 at GDD 0).
# The part of the interaction that comes from gamma_k: DD - DD0 = Dz - Dg (exact, per draw); the rest of DD0 is the non-linearity of S and CIF in the hazards (and the disturbance baseline). Tables: 3_08_gamma0_* (eff_ = DD0), 3_08_gammapart_* (ref_ = Dg, scn_ = Dz, eff_ = Dz - Dg).
if (STAGE == "calcG") { m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  for (i in seq_len(nrow(SCN))) { if (!mine(i)) next; f <- file.path(CACHE, paste0("g0_", SCN$id[i], ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("g0", SCN$id[i]))
    saveRDS(disturbed_outcomes(m, SCN$driver[i], SCN$level[i], cores = CORES, zg = SCN$gdd[i], gam = 0), f); cat("g0", SCN$id[i], round(el()), "s\n") }
  done() }
if (STAGE == "tabG") {
  for (i in seq_len(nrow(SCN))) { if (!mine(i)) next; sc <- SCN[i]; f <- file.path(CACHE, paste0("tabG_", sc$id, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("tabG", sc$id))
    U0 <- ldU(0); Uz <- ldU(sc$gdd); D0 <- ld6c(sc$driver, sc$level); Dz <- readRDS(file.path(CACHE, paste0(sc$id, ".rds"))); Dg <- readRDS(file.path(CACHE, paste0("g0_", sc$id, ".rds")))
    tC0 <- scn_tabs(dif(D0, U0), dif(Dg, Uz), HZ, FALSE); tG <- scn_tabs(pick(Dg), pick(Dz), HZ, FALSE)
    strip <- function(L) lapply(L, function(P) lapply(P, function(d) d[, grep("^(ref|scn)_", names(d), invert = TRUE, value = TRUE), with = FALSE]))
    saveRDS(list(c0 = strip(tC0), g = tG), f); cat("tabG", sc$id, round(el()), "s\n") }
  fl <- file.path(CACHE, paste0("tabG_", SCN$id, ".rds")); if (!all(file.exists(fl))) pending("tabG (other scenarios)")
  L <- lapply(fl, readRDS); names(L) <- SCN$id; S8 <- SCN[, .(id, driver = drv8, level)]
  write_scn_tables(lapply(L, `[[`, "c0"), S8, OUT8, "3_08_gamma0", HZ, full = FALSE); write_scn_tables(lapply(L, `[[`, "g"), S8, OUT8, "3_08_gammapart", HZ, full = FALSE)
  for (f in list.files(OUT8, pattern = "^3_08_gamma.*\\.csv$", full.names = TRUE)) { d <- fread(f); if ("disturbance" %in% names(d)) next
    d[, `:=`(disturbance = sub("_g(m1|p1)$", "", driver), gdd = ifelse(grepl("_gm1$", driver), -1, 1))]; setcolorder(d, c("driver", "disturbance", "level", "gdd")); fwrite(d, f) }
  done() }
if (STAGE == "checkG") { m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); chk <- list()
  ck <- function(name, val, lim) { chk[[name]] <<- c(val, lim); if (!is.finite(val) || val > lim) stop("FATAL CHECK: ", name, " value ", signif(val, 3), " limit ", lim) }
  K <- vapply(ORDER, function(o) length(m$EX[[o]]$to), 0L); nterm <- function(o, dist) sum(vapply(m$EX[[o]]$lb, function(lb) DIST_TERMS[[dist]][1] %in% colnames(m$PAR[[lb]]), TRUE)); nga <- function(o, dist) sum(vapply(m$EX[[o]]$lb, function(lb) DIST_TERMS[[dist]][2] %in% colnames(m$PAR[[lb]]), TRUE))
  S_ind <- function(o, dist, d, zg, t) { ex <- m$EX[[o]]$lb; if (!length(ex)) return(1); tm <- DIST_TERMS[[dist]]; H <- 0
    for (lb in ex) { X <- m$PAR[[lb]][1, , drop = FALSE]; al <- X[, "alpha"]; eta <- X[, "b0y"] + gcol(X, "z_gdd_3") * zg
      if (tm[1] %in% colnames(X)) { eta <- eta + X[, tm[1]]; cc <- gcol(X, tm[3]); g <- local({ eta <- eta; cc <- cc; al <- al; function(w) exp(eta + cc * f_tsd(d + w^(1 / al))) }) } else g <- local({ eta <- eta; function(w) rep(exp(eta), length(w)) })
      H <- H + stats::integrate(g, 0, t^al, rel.tol = 1e-10, subdivisions = 500L)$value }; exp(-H) }
  ind <- 0; pa <- 0; for (i in seq_len(nrow(SCN))) { sc <- SCN[i]; s <- sc$id; g <- readRDS(file.path(CACHE, paste0("g0_", s, ".rds"))); x <- readRDS(file.path(CACHE, paste0(s, ".rds"))); nm <- function(t) paste0(t, " [", s, "]")
    ck(nm("gamma = 0: S + sum CIF = 1 at 10, 25 and 50 y"), max(vapply(ORDER, function(o) max(abs(g$by$S10[, o] + rowSums(g$dest$cif10[, o, ], na.rm = TRUE) - 1), abs(g$by$S25[, o] + rowSums(g$dest$cif25[, o, ], na.rm = TRUE) - 1), abs(g$by$S50[, o] + rowSums(g$dest$cif50[, o, ], na.rm = TRUE) - 1)), 0)), 1e-10)
    ck(nm("gamma = 0: window shares sum to 1; 0 <= entropy <= log K"), max(max(vapply(ORDER, function(o) max(abs(rowSums(g$dest$wshare[, o, ], na.rm = TRUE) - 1)), 0)), 0, -min(g$by$Hwin), max(sweep(g$by$Hwin, 2, log(K[ORDER])))), 1e-5)
    ng <- vapply(ORDER, nga, 0L, dist = sc$driver); un <- ORDER[ng == 0L]   # origins without a GDD x disturbance term: gamma = 0 changes nothing
    if (length(un)) ck(nm(sprintf("origins without a GDD x disturbance term (%s): gamma = 0 equals the fitted stand", paste(un, collapse = ", "))), max(sapply(un, function(o) max(abs(g$by$S50[, o] - x$by$S50[, o]), abs(g$dest$cif50[, o, ] - x$dest$cif50[, o, ]), na.rm = TRUE))), 1e-12)
    if (sc$gdd != 0) for (o in ORDER) for (h in HZ) ind <- max(ind, abs(S_ind(o, sc$driver, sc$level, sc$gdd, h) - g$by[[paste0("S", h)]][1, o])) }
  ck("gamma = 0: independent integration of S(10/25/50) at the point estimate (13 origins, 32 scenarios) vs the 0.1 y grid", ind, 1e-4)
  for (tb in c("S_by_state", "cif_by_transition", "share_window_by_transition", "entropy_window_by_state")) { a <- fread(file.path(OUT8, paste0("3_08_", tb, ".csv"))); b <- fread(file.path(OUT8, paste0("3_08_gamma0_", tb, ".csv"))); g <- fread(file.path(OUT8, paste0("3_08_gammapart_", tb, ".csv")))
    ck(sprintf("table %s: eff_point (fitted) - eff_point (gamma = 0) = eff_point (gamma part)", tb), max(abs(a$eff_point - b$eff_point - g$eff_point)), 1e-9) }
  options(width = 220); print(data.table(check = substr(names(chk), 1, 120), value = signif(vapply(chk, `[`, 0, 1), 3), limit = vapply(chk, `[`, 0, 2))[, pass := value <= limit], nrow = 200)
  fwrite(data.table(check = names(chk), value = vapply(chk, `[`, 0, 1), limit = vapply(chk, `[`, 0, 2)), file.path(OUT8, "3_08_checks_gamma0.csv")); done() }

# ==== stage count ==============================================================================================================================================================
# Plan row 8, item 5: the number of units whose interaction interval (95%, over draws) excludes 0, per disturbance, d, GDD level and outcome. State outcomes: states (of 13); destination outcomes: transitions (of the modelled ones).
if (STAGE == "count") {
  out <- list(); add <- function(d, nm, unit, ver) { d <- copy(d); d[, ex := eff_lo > 0 | eff_hi < 0]; if (!"horizon" %in% names(d)) d[, horizon := NA_integer_]; d[, .(version = ver, outcome = nm, unit = unit, n_excluding_0 = sum(ex), n_units = .N), by = .(disturbance, d = level, gdd, horizon)] }
  for (v in list(c("3_08_", "fitted model"), c("3_08_gamma0_", "gamma = 0"))) { rd <- function(f) fread(file.path(OUT8, paste0(v[1], f, ".csv")))
    out <- c(out, list(add(rd("S_by_state"), "S", "states", v[2]), add(rd("entropy_window_by_state"), "entropy of window shares", "states", v[2]), add(rd("cif_by_transition"), "CIF", "transitions", v[2]), add(rd("share_window_by_transition"), "window share", "transitions", v[2]))) }
  r <- rbindlist(out); DO <- c("fire", "pest", "harv_light", "harv_heavy"); r <- r[order(match(version, c("fitted model", "gamma = 0")), match(outcome, c("S", "entropy of window shares", "CIF", "window share")), horizon, match(disturbance, DO), gdd, d)]; fwrite(r, file.path(OUT8, "3_08_count_excluding_0.csv"))
  options(width = 220); print(dcast(r[outcome == "S" & horizon == 50], version + disturbance + gdd ~ d, value.var = "n_excluding_0")); done() }

# ==== stage over ===============================================================================================================================================================
# Overview of the interaction (DD) in the form of the row 6 overview: heatmap (states x scenarios, numbers, bold = 95% interval excludes 0) and forest (groups x scenarios, filled = interval excludes 0); columns grouped by GDD level.
if (STAGE == "over") {
  theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
  MS <- list(S10 = list(file = "S", hz = 10, lab = "Difference in the change in chance of still being in the state at 10 y (percentage points)", fmt = "%.0f"), S25 = list(file = "S", hz = 25, lab = "Difference in the change in chance of still being in the state at 25 y (percentage points)", fmt = "%.0f"),
             S50 = list(file = "S", hz = 50, lab = "Difference in the change in chance of still being in the state at 50 y (percentage points)", fmt = "%.0f"), H50 = list(file = "entropy_window", hz = NA, lab = "Difference in the change in entropy of destinations (nats)", fmt = "%.2f"))
  DO <- c("fire", "pest", "harv_light", "harv_heavy"); DC <- c(`0` = "#fdae6b", `10` = "#f16913", `25` = "#d94801", `40` = "#7f2704")
  rdm <- function(m, part) { d <- fread(file.path(OUT8, sprintf("3_08_%s_by_%s.csv", MS[[m]]$file, part))); if (!is.na(MS[[m]]$hz)) d <- d[horizon == MS[[m]]$hz]; d[, measure := m]; d }
  get <- function(part) rbindlist(lapply(names(MS), rdm, part = part), fill = TRUE); st <- get("state"); gr <- get("group")
  prep <- function(d) { d[, `:=`(scn = paste0(lab(disturbance), " d = ", level, " y"), gl = factor(sgn(gdd), c(sgn(-1), sgn(1))), excl = eff_lo > 0 | eff_hi < 0)]; d }
  st <- prep(st); gr <- prep(gr); SO <- unique(st[order(match(disturbance, DO), level), scn]); st[, scn := factor(scn, SO)]; gr[, dl := factor(paste0("d = ", level, " y"), paste0("d = ", c(0, 10, 25, 40), " y"))]
  fwrite(st[, .(measure, disturbance, d = level, gdd, origin, gdd_effect_undisturbed = ref_median, gdd_effect_disturbed = scn_median, difference_median = eff_median, lo = eff_lo, hi = eff_hi, interval_excludes_0 = excl)][order(measure, match(disturbance, DO), d, gdd, match(origin, ORDER))], file.path(ROW, "3_08_overview_by_state.csv"))
  fwrite(gr[, .(measure, disturbance, d = level, gdd, grouping, group, gdd_effect_undisturbed = ref_median, gdd_effect_disturbed = scn_median, difference_median = eff_median, lo = eff_lo, hi = eff_hi, interval_excludes_0 = excl)][order(measure, match(disturbance, DO), d, gdd, match(grouping, GKIND), match(group, GORD6))], file.path(ROW, "3_08_overview_by_group.csv"))
  for (m in names(MS)) { z <- MS[[m]]; d <- st[measure == m][, `:=`(o = factor(lab(origin), rev(lab(ORDER))), txt = sprintf(z$fmt, eff_median))]; lim <- max(abs(d$eff_median)); big <- abs(d$eff_median) > 0.6 * lim
    p <- ggplot(d, aes(scn, o, fill = eff_median)) + geom_tile(colour = "white") + geom_text(aes(label = txt, fontface = ifelse(excl, "bold", "plain"), colour = big), size = 2.3, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = z$lab) + facet_grid(. ~ gl) + labs(x = NULL, y = NULL) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8))
    w <- 1.5 + 0.62 * 32; ggsave(file.path(ROW, sprintf("3_08_overview_heatmap_%s.png", m)), p, width = w, height = 6, dpi = 200); ggsave(file.path(ROW, sprintf("3_08_overview_heatmap_%s.pdf", m)), p, width = w, height = 6, device = grDevices::cairo_pdf)
    g <- gr[measure == m][, `:=`(g = factor(group, rev(GORD6)), grouping = factor(grouping, GKIND), panel = factor(paste0(lab(disturbance), "\nGDD ", sgn(gdd)), unique(paste0(lab(rep(DO, each = 2)), "\nGDD ", sgn(rep(c(-1, 1), 4))))))]
    pf <- ggplot(g, aes(eff_median, g, colour = dl, shape = excl)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3, linetype = "dashed") + geom_pointrange(aes(xmin = eff_lo, xmax = eff_hi), position = position_dodge(0.75), size = 0.2, linewidth = 0.35) +
      scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + scale_colour_manual(values = setNames(DC, paste0("d = ", names(DC), " y")), name = NULL) + facet_grid(grouping ~ panel, scales = "free_y", space = "free_y") + labs(x = z$lab, y = NULL) + theme(legend.position = "bottom", strip.text.x = element_text(size = 7))
    ggsave(file.path(ROW, sprintf("3_08_overview_forest_%s.png", m)), pf, width = 17, height = 6, dpi = 200); ggsave(file.path(ROW, sprintf("3_08_overview_forest_%s.pdf", m)), pf, width = 17, height = 6, device = grDevices::cairo_pdf) }
  cat("COMPLETE; share of state cells with the interval excluding 0:\n"); print(st[, .(cells = .N, excluding_0 = sum(excl), share = round(mean(excl), 2)), by = .(measure, disturbance, gdd)][order(measure, match(disturbance, DO), gdd)], nrow = 60) }

# ==== stage figs ===============================================================================================================================================================
# Per-scenario figures in the form of 6c (shared code: scenario_figs.R): top = GDD effect in the undisturbed stand (6a) and in the disturbed stand at each d, bottom = their difference. One set per disturbance and GDD level (FIG_DRIVER = e.g. fire_gm1).
if (STAGE == "figs") { source(here::here("R", "analysis", "scenario_figs.R")); DRV <- Sys.getenv("FIG_DRIVER"); stopifnot(DRV %in% SCN$drv8); SL <- paste0("d = ", c(0, 10, 25, 40), " y"); GLb <- sgn(if (grepl("_gm1$", DRV)) -1 else 1)
  tl <- function(s) { u <- if (grepl("\\(nats\\)", s)) " (nats)" else " (percentage points)"; s <- sub(" \\(nats\\)$", "", s); paste0("Change in ", tolower(substr(s, 1, 1)), substring(s, 2), " with GDD ", GLb, u) }
  bl <- function(s) if (grepl("nats", s)) "Disturbed minus undisturbed (nats)" else "Disturbed minus undisturbed (percentage points)"
  scenario_figs("3_08", DRV, Sys.getenv("FIG_PART"), OUT8, slab = function(l) paste0("d = ", l, " y"), slev = SL, ser = setNames(c("grey45", "#fdae6b", "#f16913", "#d94801", "#7f2704"), c("Undisturbed stand", SL)), ref_name = "Undisturbed stand",
                T0 = T00, budget = BUDGET, pending = pending, force = nzchar(Sys.getenv("FORCE")), hz_all = HZ, ncol_hm = 4, hm_w = 24, full = FALSE, top_lab = tl, bot_lab = bl)
  done() }
