# Step 2, row 6, script 3_06b: memory. A stand that has already been a = 10, 25 or 40 y in the state (undisturbed, GDD/CMI/soil 0) against the reference a = 0, all 13 states.
# Outcomes conditional on still being in the state at age a, on the same window scale as 6a (h = 10/25/50 y after a): S(a+h)/S(a); CIF per destination
# [CIF_ij(a+h) - CIF_ij(a)]/S(a); window shares CIF_c,ij(50)/(1 - S_c(50)); entropy of those shares; full stay (memory): mean residual life m(a) = int_a^Inf S / S(a), shares from a onwards
# p_ij(a) = [p_ij - CIF_ij(a)]/S(a) and their entropy. Under alpha = 1 (Markov) every one of these equals its a = 0 value (memoryless property; checked). Effects per draw as paired differences against a = 0:
# percentage points (S, CIF, shares), nats (entropy), ratio (mean time). Group value / effect = median over the group's states per draw. 2,000 joint draws, seed 20261118, alpha <= 0 redrawn (as rows 1-6a).
# Stages (env STAGE): calc (reference and memory outcomes, cached in $HOME/cache/6b) -> tables (paired tables per age, then CSVs + checks) -> figs (env FIG_DRIVER = memory, FIG_PART = state / cif / swin / sfull).
# Every stage is resumable (the shell allows 45 s per call): it prints PENDING and stops at a time budget; run it again until it prints COMPLETE.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R")); source(here::here("R", "13_fig_helpers.R"))
STAGE <- Sys.getenv("STAGE", "calc"); BUDGET <- as.numeric(Sys.getenv("BUDGET", "20")); T00 <- Sys.time(); el <- function() as.numeric(difftime(Sys.time(), T00, units = "secs"))
N_DRAW <- 2000L; SEED <- 20261118L; CACHE <- file.path(Sys.getenv("HOME"), "cache", "6b"); HZ <- c(10, 25, 50)
OUT6 <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay", "3_06_scenarios", "6b"); ROW <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE); dir.create(OUT6, recursive = TRUE, showWarnings = FALSE)
SCN <- data.table(id = paste0("mem_a", c(10, 25, 40)), driver = "memory", level = c(10, 25, 40))
done <- function() { cat("COMPLETE (", round(el()), "s )\n"); invisible() }; pending <- function(what) { cat("PENDING:", what, "- run again (", round(el()), "s )\n"); quit(save = "no") }

# ==== stage calc ===============================================================================================================================================================
if (STAGE == "calc") {
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw")
  f <- file.path(CACHE, "ref.rds"); if (!file.exists(f)) { options(share_cache = file.path(CACHE, "sh_ref")); r <- scenario_outcomes(m); r$P <- r$CIF <- r$S_hor <- NULL; saveRDS(r, f); cat("reference (a = 0):", round(el()), "s\n") }
  f <- file.path(CACHE, "mem.rds"); if (!file.exists(f)) { if (el() > BUDGET) pending("memory integrals"); options(share_cache = file.path(CACHE, "sh_mem"), share_budget = max(1, BUDGET - el()))
    r <- memory_outcomes(m, a_set = SCN$level); if (is.null(r)) pending("memory integrals"); saveRDS(r, f); cat(sprintf("memory outcomes (%s): S(10) point regen, a = 0 / 10 / 25 / 40: %s (%.0f s)\n", "conditional", paste(sprintf("%.3f", c(readRDS(file.path(CACHE, "ref.rds"))$by$S10[1, "regen"], sapply(r, function(x) x$by$S10[1, "regen"]))), collapse = " / "), el())) }
  done() }

# ==== stage tables =============================================================================================================================================================
if (STAGE == "tables") {
  ref <- readRDS(file.path(CACHE, "ref.rds")); mem <- readRDS(file.path(CACHE, "mem.rds")); obj <- c(list(ref = ref), setNames(mem, SCN$id))
  ONLY <- Sys.getenv("ONLY"); for (s in if (nzchar(ONLY)) strsplit(ONLY, ",")[[1]] else SCN$id) { f <- file.path(CACHE, paste0("tab_", s, ".rds")); if (file.exists(f)) next; if (el() > BUDGET) pending(paste("tables", s))
    saveRDS(scn_tabs(ref, mem[[as.character(SCN[id == s, level])]], HZ), f); cat("tables", s, round(el()), "s\n") }
  if (!all(file.exists(file.path(CACHE, paste0("tab_", SCN$id, ".rds"))))) pending("tables (other ages)")
  tg <- lapply(SCN$id, function(s) readRDS(file.path(CACHE, paste0("tab_", s, ".rds")))); names(tg) <- SCN$id; write_scn_tables(tg, SCN, OUT6, "6b", HZ); cat("tables written to", OUT6, "\n")
  # ---- checks ----------------------------------------------------------------------------------------------------------------------------------------------------------------
  m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); chk <- list(); ck <- function(name, val, lim) { chk[[name]] <<- c(val, lim); stopifnot(is.finite(val), val <= lim) }; K <- vapply(ORDER, function(o) length(m$EX[[o]]$to), 0L)
  r1 <- fread(file.path(ROW, "3_01_stay_by_state.csv")); r2 <- fread(file.path(ROW, "3_02_mean_time_by_state.csv")); r3 <- fread(file.path(ROW, "3_03_cif_by_transition.csv")); r4 <- fread(file.path(ROW, "3_04_share_by_transition.csv")); r5 <- fread(file.path(ROW, "3_05_entropy_by_state.csv"))
  ck("reference (a = 0) = row 1 S(10/25/50), point and median", max(unlist(lapply(HZ, function(h) { x <- r1[horizon == h]; c(abs(x$S_point - ref$by[[paste0("S", h)]][1, x$origin]), abs(x$S_median - apply(ref$by[[paste0("S", h)]][-1, x$origin], 2, median))) }))), 1e-8)
  ck("reference (a = 0) = row 2 full mean time, point and median", max(abs(r2$m_point - ref$by$mfull[1, r2$origin]), abs(r2$m_median - apply(ref$by$mfull[-1, r2$origin], 2, median))), 1e-8)
  ck("reference (a = 0) = row 3 CIF(10/25/50), point", max(unlist(lapply(HZ, function(h) { x <- r3[horizon == h]; abs(x$point - mapply(function(o, d) ref$dest[[paste0("cif", h)]][1, o, d], x$origin, x$dest)) }))), 1e-8)
  ck("reference (a = 0) = row 4 shares, point and median", max(abs(r4$point - mapply(function(o, d) ref$dest$pfull[1, o, d], r4$origin, r4$dest)), abs(r4$median - mapply(function(o, d) median(ref$dest$pfull[-1, o, d]), r4$origin, r4$dest))), 1e-8)
  ck("reference (a = 0) = row 5 entropy, point and median", max(abs(r5$H_point - ref$by$Hfull[1, r5$origin]), abs(r5$H_median - apply(ref$by$Hfull[-1, r5$origin], 2, median))), 1e-8)
  for (s in SCN$id) { x <- obj[[s]]; a <- SCN[id == s, level]; nm <- function(t) paste0(t, " [a = ", a, "]")
    ck(nm("S_c(h) + sum CIF_c(h) = 1, h = 10/25/50 (all draws)"), max(vapply(ORDER, function(o) max(abs(x$by$S10[, o] + rowSums(x$dest$cif10[, o, ], na.rm = TRUE) - 1), abs(x$by$S25[, o] + rowSums(x$dest$cif25[, o, ], na.rm = TRUE) - 1), abs(x$by$S50[, o] + rowSums(x$dest$cif50[, o, ], na.rm = TRUE) - 1)), 0)), 1e-8)
    ck(nm("window shares sum to 1"), max(vapply(ORDER, function(o) max(abs(rowSums(x$dest$wshare[, o, ], na.rm = TRUE) - 1)), 0)), 1e-8)
    ck(nm("sum p(a) + S(T)/S(a) = 1 (all draws)"), max(vapply(ORDER, function(o) max(abs(rowSums(x$dest$pfull[, o, ], na.rm = TRUE) + x$S_T[[o]] - 1)), 0)), 1e-8)
    ck(nm("S_c in [0, 1], nonincreasing in h; CIF_c nondecreasing in h (all draws, 1e-12)"), max(0, -min(x$by$S10, x$by$S25, x$by$S50), max(x$by$S50 - x$by$S25), max(x$by$S25 - x$by$S10), max(x$by$S10 - 1), max(x$dest$cif10 - x$dest$cif25, na.rm = TRUE), max(x$dest$cif25 - x$dest$cif50, na.rm = TRUE), -min(x$dest$cif10, na.rm = TRUE)), 1e-12)
    ck(nm("0 <= entropy <= log K (window and full)"), max(0, -min(x$by$Hwin, x$by$Hfull), max(sweep(x$by$Hwin, 2, log(K[ORDER])), sweep(x$by$Hfull, 2, log(K[ORDER])))), 1e-8)
    ck(nm("remainder S(T)/S(a) of the full-stay integrals (max over draws)"), max(vapply(x$S_T, max, 0)), 1e-6)
    chk[[nm("doubling check: largest share added by one more doubling (unconditional integral)")]] <- c(max(vapply(x$relchg, max, 0)), NA)
    # conditional S against stay_curve (exact Weibull increments from age a, 0.1 y grid; point estimates)
    dd <- 0; for (o in ORDER) { cu <- stay_curve(m, o, a = a, rows = 1); dd <- max(dd, abs(cu$S[1, c(101, 251, 501)] - c(x$by$S10[1, o], x$by$S25[1, o], x$by$S50[1, o]))) }; ck(nm("conditional S(10/25/50) = stay_curve(a) (point, all states)"), dd, 1e-10)
    # mean residual life against a direct trapezoid integral of the conditional survival curve (point estimates; only states with S_c(3000 y) < 1e-6 and no singularity at age a > 0)
    rel <- 0; nn <- 0L; for (o in ORDER) { cu <- stay_curve(m, o, a = a, tmax = 3000, h = 0.25, rows = 1); Sg <- cu$S[1, ]; if (tail(Sg, 1) < 1e-6) { rel <- max(rel, abs(sum((Sg[-1] + Sg[-length(Sg)]) / 2) * 0.25 - x$by$mfull[1, o]) / x$by$mfull[1, o]); nn <- nn + 1L } }
    ck(nm(sprintf("mean residual life = trapezoid integral of S_c (point, relative; %d of 13 states reach S < 1e-6 by 3000 y)", nn)), rel, 1e-4) }
  # memoryless property: with alpha = 1 for every route all conditional outcomes equal their a = 0 values (independent check of the conditional calculation; 40 draws)
  options(share_cache = NULL); ms <- load_model(n_draw = 40L, seed = SEED, alpha_nonpos = "redraw"); for (lb in ms$modelled) ms$PAR[[lb]][, "alpha"] <- 1; mo <- memory_outcomes(ms, a_set = SCN$level); rf <- scenario_outcomes(ms)
  dif <- function(f) max(unlist(lapply(mo, function(x) f(x)))); ck("alpha = 1: S_c, window entropy = a = 0 values (max |difference|)", dif(function(x) sapply(c("S10", "S25", "S50", "Hwin"), function(k) max(abs(x$by[[k]] - rf$by[[k]])))), 1e-10)
  ck("alpha = 1: CIF_c, window and full shares = a = 0 values (max |difference|)", dif(function(x) sapply(c("cif10", "cif25", "cif50", "wshare", "pfull"), function(k) max(abs(x$dest[[k]] - rf$dest[[k]]), na.rm = TRUE))), 1e-6)
  ck("alpha = 1: mean residual life = a = 0 mean time (years, max |difference|)", dif(function(x) max(abs(x$by$mfull - rf$by$mfull))), 1e-5); ck("alpha = 1: full-stay entropy = a = 0 value (max |difference|)", dif(function(x) max(abs(x$by$Hfull - rf$by$Hfull))), 1e-6)
  # effects: point effect = 100 (conditional - reference) (S50); old B has no memory scenario (its 'fixed10' mode concerns disturbance), so there is nothing to compare with
  e <- fread(file.path(OUT6, "6b_S_by_state.csv"))[horizon == 50]; ck("effect point = 100 (conditional - reference), S(50)", max(abs(e$eff_point - 100 * (e$scn_point - e$ref_point))), 1e-9)
  cat("\nChecks (value, limit):\n"); print(data.table(check = substr(names(chk), 1, 95), value = signif(vapply(chk, `[`, 0, 1), 3), limit = vapply(chk, `[`, 0, 2)), nrow = 100); fwrite(data.table(check = names(chk), value = vapply(chk, `[`, 0, 1), limit = vapply(chk, `[`, 0, 2)), file.path(OUT6, "6b_checks.csv"))
  done() }

# ==== stage figs ===============================================================================================================================================================
# Figure code shared with 6a and 6c: R/analysis/scenario_figs.R. Env: FIG_DRIVER (memory), FIG_PART, FORCE, HZ_ONLY.
if (STAGE == "figs") { source(here::here("R", "analysis", "scenario_figs.R")); SL <- paste0("a = ", SCN$level, " y")
  scenario_figs("6b", "memory", Sys.getenv("FIG_PART"), OUT6, slab = function(l) paste0("a = ", l, " y"), slev = SL, ser = setNames(c("grey45", "#9ecae1", "#4292c6", "#08306b"), c("a = 0 (reference)", SL)), ref_name = "a = 0 (reference)",
                ylab_mfull = "Mean remaining time in the state (years)", T0 = T00, budget = BUDGET, pending = pending, force = nzchar(Sys.getenv("FORCE")),
                hz_only = if (nzchar(Sys.getenv("HZ_ONLY"))) as.numeric(Sys.getenv("HZ_ONLY")) else NULL, hz_all = HZ, ncol_hm = 3, hm_w = 20)
  done() }
