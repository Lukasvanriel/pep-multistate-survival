# Step 2, row 6, script 3_06a: effect of the climate and site drivers on one stay (GDD, CMI, soil PC1 at -1 and +1 SD from entry) against the reference stand (all drivers 0), all 13 states.
# From entry, undisturbed, constant covariates. Outcomes on one window scale for every driver: S(10/25/50), CIF per destination at 10/25/50, destination shares among stands that left
# within 50 y (CIF_ij(50) / (1 - S(50))), entropy of those shares; plus, for these three drivers, the full-stay mean time, full-stay shares p_ij and their entropy (rows 2, 4, 5 definitions, same integrals).
# Effect per draw (paired): percentage points (probabilities, shares), nats (entropy), ratio (mean time). Group value / effect = median over the group's states of each state's per-draw value / effect.
# 2,000 joint draws, seed 20261118, alpha <= 0 redrawn (as rows 1-5); point = pooled estimates, central value = median over draws, interval = 2.5-97.5 percentiles over draws.
# Stages (env STAGE): calc (outcomes per scenario, cached in $HOME/cache/6a) -> tables (paired tables per scenario, then CSVs + checks) -> figs (env FIG_DRIVER = GDD / CMI / soil, FIG_PART = state / cif / swin / sfull).
# Every stage is resumable (the shell allows 45 s per call): it prints PENDING and stops at a time budget; run it again until it prints COMPLETE.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R")); source(here::here("R", "13_fig_helpers.R"))
STAGE <- Sys.getenv("STAGE", "calc"); BUDGET <- as.numeric(Sys.getenv("BUDGET", "22")); T00 <- Sys.time(); el <- function() as.numeric(difftime(Sys.time(), T00, units = "secs"))
N_DRAW <- 2000L; SEED <- 20261118L; CACHE <- file.path(Sys.getenv("HOME"), "cache", "6a")
OUT6 <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay", "3_06_scenarios", "6a"); ROW <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE); dir.create(OUT6, recursive = TRUE, showWarnings = FALSE)
SCN <- data.table(id = c("gdd_m1", "gdd_p1", "cmi_m1", "cmi_p1", "soil_m1", "soil_p1"), driver = rep(c("GDD", "CMI", "soil"), each = 2), level = rep(c(-1, 1), 3),
                  zg = c(-1, 1, 0, 0, 0, 0), zc = c(0, 0, -1, 1, 0, 0), zs = c(0, 0, 0, 0, -1, 1))
HZ <- c(10, 25, 50)
done <- function() { cat("COMPLETE (", round(el()), "s )\n"); invisible() }; pending <- function(what) { cat("PENDING:", what, "- run again (", round(el()), "s )\n"); quit(save = "no") }

# ==== stage calc ===============================================================================================================================================================
if (STAGE == "calc") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  todo <- rbind(data.table(id = "ref", zg = 0, zc = 0, zs = 0), SCN[, .(id, zg, zc, zs)])
  for (i in seq_len(nrow(todo))) { f <- file.path(CACHE, paste0(todo$id[i], ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(todo$id[i])
    options(share_cache = file.path(CACHE, paste0("sh_", todo$id[i]))); r <- scenario_outcomes(scenario_model(m, todo$zg[i], todo$zc[i], todo$zs[i])); r$P <- r$CIF <- r$S_hor <- NULL; saveRDS(r, f)
    cat(sprintf("%s: S50 point regen %.4f, fir %.4f (%.0f s)\n", todo$id[i], r$by$S50[1, "regen"], r$by$S50[1, "fir"], el())) }
  done() }

# ==== stage tables =============================================================================================================================================================
if (STAGE == "tables") {
  ref <- readRDS(file.path(CACHE, "ref.rds"))
  tabs_of <- function(s) scn_tabs(ref, readRDS(file.path(CACHE, paste0(s, ".rds"))), HZ)
  ONLY <- Sys.getenv("ONLY"); for (s in if (nzchar(ONLY)) strsplit(ONLY, ",")[[1]] else SCN$id) { f <- file.path(CACHE, paste0("tab_", s, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("tables", s)); saveRDS(tabs_of(s), f); cat("tables", s, round(el()), "s\n") }
  if (!all(file.exists(file.path(CACHE, paste0("tab_", SCN$id, ".rds"))))) pending("tables (other scenarios)")
  tg <- lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0("tab_", s, ".rds")))); names(tg) <- SCN$id
  write_scn_tables(tg, SCN, OUT6, "6a", HZ)
  cat("tables written to", OUT6, "\n")
  # ---- checks ----------------------------------------------------------------------------------------------------------------------------------------------------------------
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); obj <- c(list(ref = ref), setNames(lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0(s, ".rds")))), SCN$id)); chk <- list(); ck <- function(name, val, lim) { chk[[name]] <<- c(val, lim); stopifnot(is.finite(val), val <= lim) }
  r1 <- fread(file.path(ROW, "3_01_stay_by_state.csv")); r2 <- fread(file.path(ROW, "3_02_mean_time_by_state.csv")); r3 <- fread(file.path(ROW, "3_03_cif_by_transition.csv")); r4 <- fread(file.path(ROW, "3_04_share_by_transition.csv")); r5 <- fread(file.path(ROW, "3_05_entropy_by_state.csv"))
  ck("reference = row 1 S(10/25/50), point and median", max(unlist(lapply(HZ, function(h) { x <- r1[horizon == h]; c(abs(x$S_point - ref$by[[paste0("S", h)]][1, x$origin]), abs(x$S_median - apply(ref$by[[paste0("S", h)]][-1, x$origin], 2, median))) }))), 1e-8)
  ck("reference = row 2 full mean time, point and median", max(abs(r2$m_point - ref$by$mfull[1, r2$origin]), abs(r2$m_median - apply(ref$by$mfull[-1, r2$origin], 2, median))), 1e-8)
  ck("reference = row 3 CIF(10/25/50), point", max(unlist(lapply(HZ, function(h) { x <- r3[horizon == h]; abs(x$point - mapply(function(o, d) ref$dest[[paste0("cif", h)]][1, o, d], x$origin, x$dest)) }))), 1e-8)
  ck("reference = row 4 shares, point and median", max(abs(r4$point - mapply(function(o, d) ref$dest$pfull[1, o, d], r4$origin, r4$dest)), abs(r4$median - mapply(function(o, d) median(ref$dest$pfull[-1, o, d]), r4$origin, r4$dest))), 1e-8)
  ck("reference = row 5 entropy, point and median", max(abs(r5$H_point - ref$by$Hfull[1, r5$origin]), abs(r5$H_median - apply(ref$by$Hfull[-1, r5$origin], 2, median))), 1e-8)
  for (s in c("ref", SCN$id)) { x <- obj[[s]]; nm <- function(t) paste0(t, " [", s, "]"); K <- vapply(ORDER, function(o) length(m$EX[[o]]$to), 0L)
    ck(nm("S(50) + sum CIF(50) = 1 (all draws)"), max(vapply(ORDER, function(o) max(abs(x$by$S50[, o] + rowSums(x$dest$cif50[, o, ], na.rm = TRUE) - 1)), 0)), 1e-8)
    ck(nm("window shares sum to 1"), max(vapply(ORDER, function(o) max(abs(rowSums(x$dest$wshare[, o, ], na.rm = TRUE) - 1)), 0)), 1e-8)
    ck(nm("sum p + S(T) = 1 (all draws)"), max(vapply(ORDER, function(o) max(abs(rowSums(x$dest$pfull[, o, ], na.rm = TRUE) + x$S_T[[o]] - 1)), 0)), 1e-8)
    ck(nm("S10 >= S25 >= S50 and CIF10 <= CIF25 <= CIF50 (all draws, 1e-12)"), max(0, max(x$by$S25 - x$by$S10), max(x$by$S50 - x$by$S25), max(x$dest$cif10 - x$dest$cif25, na.rm = TRUE), max(x$dest$cif25 - x$dest$cif50, na.rm = TRUE)), 1e-12)
    ck(nm("0 <= entropy <= log K (window and full)"), max(0, -min(x$by$Hwin, x$by$Hfull), max(sweep(x$by$Hwin, 2, log(K[ORDER])), sweep(x$by$Hfull, 2, log(K[ORDER])))), 1e-8)
    ck(nm("remainder S(T) of full-stay integrals (max over draws)"), max(vapply(x$S_T, max, 0)), 1.0001e-8)
    chk[[nm("doubling check: largest share added by one more doubling (mean time)")]] <- c(max(vapply(x$relchg, max, 0)), NA) }
  # exact closed form vs stay_curve (exact Weibull increments, 0.1 y grid, row 1 = pooled estimates) for every scenario
  sc <- rbind(data.table(id = "ref", zg = 0, zc = 0, zs = 0), SCN[, .(id, zg, zc, zs)]); dd <- 0
  for (i in seq_len(nrow(sc))) for (o in setdiff(ORDER, character(0))) { cu <- stay_curve(m, o, zg = sc$zg[i], zc = sc$zc[i], zs = sc$zs[i], rows = 1); dd <- max(dd, abs(cu$S[1, c(101, 251, 501)] - obj[[sc$id[i]]]$by[c("S10", "S25", "S50")] |> vapply(function(M) M[1, o], 0))) }
  ck("closed-form S(10/25/50) = stay_curve (point, all scenarios and states)", dd, 1e-10)
  # effects: point effect = 100 * (scenario point - reference point) (state-level, S50)
  e <- fread(file.path(OUT6, "6a_S_by_state.csv"))[horizon == 50]; ck("effect point = 100 (scenario - reference), S(50)", max(abs(e$eff_point - 100 * (e$scn_point - e$ref_point))), 1e-9)
  ck("scenario with drivers at 0 = reference (b0y identical)", max(abs(scenario_model(m, 0, 0, 0)$PAR[[1]][, "b0y"] - m$PAR[[1]][, "b0y"])), 0)
  # old B (R/16_figures_B.R): point estimates at 50 y on a 0.1 y grid; B computed GDD -1/0/+1 (scen 'none'), CMI and soil -1/+1 (zc, zs): stay50, cif50, next50 (= cif50 / (1 - stay50))
  B <- fread(file.path(RUN_OUT_DIR, "figures", "B", "B_quantities.csv")); B <- B[dist == "none" & (scen %in% c("none", "zc", "zs"))]; cmp <- list()
  for (i in seq_len(nrow(SCN))) { s <- SCN[i]; b <- B[zg == s$zg & zc == s$zc & zs == s$zs & scen %in% c("none", "zc", "zs")]; x <- obj[[s$id]]
    f1 <- b[quantity == "stay50", .(origin, B = est)][, new := x$by$S50[1, origin]]; f2 <- NULL
    f3 <- b[quantity == "cif50", .(origin, dest, B = est)][, new := mapply(function(o, d) x$dest$cif50[1, o, d], origin, dest)]; f4 <- b[quantity == "next50", .(origin, dest, B = est)][, new := mapply(function(o, d) x$dest$wshare[1, o, d], origin, dest)]
    cmp[[s$id]] <- rbindlist(list(f1[, .(quantity = "S(50)", origin, dest = NA_character_, B, new)],
                                  f3[, .(quantity = "CIF(50)", origin, dest, B, new)], f4[, .(quantity = "share among leavers (window)", origin, dest, B, new)]))[, `:=`(driver = s$driver, level = s$level)] }
  cmp <- rbindlist(cmp); cmp[, diff := new - B]; fwrite(cmp, file.path(OUT6, "6a_check_old_B.csv")); cs <- cmp[, .(n = .N, max_abs_diff = max(abs(diff)), max_abs_diff_in_pp = 100 * max(abs(diff))), by = .(driver, level, quantity)]; print(cs, nrow = 50)
  ck("new vs old B, S(50) / CIF(50) / share (0.1 y grid in B)", cmp[, max(abs(diff))], 2e-3)
  cat("\nChecks (value, limit):\n"); print(data.table(check = names(chk), value = signif(vapply(chk, `[`, 0, 1), 3), limit = vapply(chk, `[`, 0, 2)), nrow = 100); fwrite(data.table(check = names(chk), value = vapply(chk, `[`, 0, 1), limit = vapply(chk, `[`, 0, 2)), file.path(OUT6, "6a_checks.csv"))
  done() }

# ==== stage figs ===============================================================================================================================================================
# Figure code shared with 6b and 6c: R/analysis/scenario_figs.R (one figure per figure type of rows 1-5 and driver, PNG and PDF; CIF one figure per horizon). Env: FIG_DRIVER, FIG_PART, FORCE, HZ_ONLY.
if (STAGE == "figs") { source(here::here("R", "analysis", "scenario_figs.R")); DRV <- Sys.getenv("FIG_DRIVER"); stopifnot(DRV %in% SCN$driver); LV2 <- c("\u22121 SD", "+1 SD")
  scenario_figs("6a", DRV, Sys.getenv("FIG_PART"), OUT6, slab = function(l) ifelse(l < 0, LV2[1], LV2[2]), slev = LV2, ser = setNames(c("grey45", "#2166ac", "#b2182b"), c("Reference", LV2)), T0 = T00, budget = BUDGET, pending = pending,
                force = nzchar(Sys.getenv("FORCE")), hz_only = if (nzchar(Sys.getenv("HZ_ONLY"))) as.numeric(Sys.getenv("HZ_ONLY")) else NULL, hz_all = HZ)
  done() }
