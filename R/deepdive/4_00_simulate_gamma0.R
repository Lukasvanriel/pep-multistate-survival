# ==============================================================================
# 4_00_simulate_gamma0.R -- POST HOC, NOT part of the frozen Step 3 plan. Added 26 Nov during the Thread A deep-dive.
# Why: 4_02_disturbance.R / 4_04_pathways.R already compute, from the `disturbance_gdd` scenarios (4_00_simulate.R),
#   an "interaction" quantity (disturbed GDD effect minus undisturbed GDD effect) at the OUTCOME scale (occupancy /
#   pathway probability after several moves). Single-cell checks (R/deepdive/A_17-A_19) showed that part of this
#   outcome-scale interaction survives even when the fitted GDD x disturbance RATE coefficient is forced to 0 --
#   i.e. it is produced by chaining non-linear hazard-to-probability transforms across moves, not by a true
#   rate-level interaction. Those checks were on 3 hand-picked cells (chosen for large effect size) and are
#   explicitly NOT a representative sample (2 of them even reversed sign). Lukas asked (26 Nov) for the SAME check
#   done systematically, on ALL 13 start states, not scoped to any subset -- "if we really say that compounding
#   transitions might lead to non-additivity, we should check that. I think we need all."
# What this script does: the exact same 32 scenarios as the `disturbance_gdd` set of 4_00_simulate.R (4 disturbance
#   types x 4 time-since-disturbance values x GDD -1/+1 SD), same seed/block/n_stands/n_draw (common random
#   numbers), with ONE difference: gam = 0 (the GDD x disturbance term is forced to 0 in the hazard; proc_scn's
#   `gam` argument, engine.R, already exists for this -- same mechanism used for the one-stay scale, Step 2 row 8,
#   3_08_gdd_interaction.R). No refit, no change to the model. The `reference_gdd` and `disturbance` sets (zg = 0
#   or dist = "none") are mathematically identical under gam = 0 and gam = 1 (the gam term is gam * z_gdd * [a
#   coefficient that only exists for a disturbed exit]; it is exactly 0 whenever zg = 0 or dist = "none"), so they
#   are NOT regenerated here -- the existing files from the real run are reused as-is for the undisturbed / GDD-0
#   baselines in the comparison script.
# Run from the project root:   Rscript R/analysis/4_00_simulate_gamma0.R [n_draw] [n_stands] [cores] [starts]
#   n_draw / n_stands / cores / starts: same meaning and defaults as 4_00_simulate.R (2000 / 1000 / auto / all 13 starts).
# Outputs: moved 2 Dec (Thread A closing) to the deepdive output area, separate from the real pipeline's own
#   sim/ folder: data-output/<RUN_TAG>/analysis/deepdive/A/sim/sim_disturbance_gdd_gamma0_<scenario>.rds (scenario
#   ids identical to the real disturbance_gdd set, e.g. fire_d0_gm1) and sim_disturbance_gdd_gamma0_manifest.csv.
# Test runs: P4_TEST_DIR as in 4_00_simulate.R (writes to <dir>/sim instead).
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R"))
ar <- commandArgs(trailingOnly = TRUE); gi <- function(i, d) if (length(ar) >= i && nzchar(ar[i])) as.integer(ar[i]) else d
N_DRAW <- gi(1, 2000L); N_ST <- gi(2, 1000L); CORES <- gi(3, max(1L, min(parallel::detectCores() - 1L, 6L))); SEED <- 20261118L; BLOCK <- 25L
STARTS <- if (length(ar) >= 4L && nzchar(ar[4])) strsplit(ar[4], ",")[[1]] else ORDER
FIELDS <- setdiff(c("occ", "stay", "fexit", "path", "gfe", "pw", "ret", "nge1", "nge2", "nmove", "route", "occ_t", "gfe_t"), "route")
stopifnot(N_DRAW >= 1L, N_DRAW <= 2000L, N_ST >= 1L, all(STARTS %in% ORDER))
OUT <- if (nzchar(Sys.getenv("P4_TEST_DIR"))) file.path(Sys.getenv("P4_TEST_DIR"), "sim") else file.path(RUN_OUT_DIR, "analysis", "deepdive", "A", "sim"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SCN <- list(); for (g in c(-1, 1)) for (ds in c("fire", "pest", "harv_light", "harv_heavy")) for (d in c(0, 10, 25, 40))
  SCN[[sprintf("%s_d%d_g%s", ds, d, if (g < 0) "m1" else "p1")]] <- proc_scn(zg = g, dist = ds, d = d, gam = 0)
stopifnot(length(SCN) == 32L)
m <- load_model(n_draw = 2000L, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER)); rows <- seq_len(N_DRAW + 1L)
cat(sprintf("gamma0 disturbance_gdd: %d scenarios, %d draws (+ point estimate) x %d stands, %d start states, %d cores (POST HOC, gam = 0 forced)\n", length(SCN), N_DRAW, N_ST, length(STARTS), CORES))
groups <- list(groups = lapply(PROC_GROUPS, function(i) ORDER[i]), paths = PROC_PATHS, tolerance_note = "regen and other_temperate have no tolerance target")
MAN <- list(); t00 <- Sys.time()
for (id in names(SCN)) { sc <- SCN[[id]]; r <- proc_run(m, sc, n = N_ST, rows = rows, cores = CORES, seed = SEED, block = BLOCK, starts = STARTS, reduce = function(rec) reduce_process(rec, FIELDS))
  f <- sprintf("sim_disturbance_gdd_gamma0_%s.rds", id)
  saveRDS(list(res = r$res, settings = c(r$settings[c("n", "h", "seed", "block")], list(n_draw = N_DRAW, starts = STARTS, fields = FIELDS, rows = rows, scn = sc, id = id, set = "disturbance_gdd_gamma0", time = format(Sys.time()),
    note = "POST HOC (26 Nov): gam = 0 forced, GDD x disturbance rate term zeroed, no refit; not part of the frozen Step 3 plan")), groups = groups, seconds = r$seconds), file.path(OUT, f))
  cat(sprintf("%-16s %7.1f s -> %s\n", id, r$seconds, f))
  MAN[[id]] <- data.table(set = "disturbance_gdd_gamma0", scenario = id, zg = sc$zg, zc = sc$zc, zs = sc$zs, dist = sc$dist, d = sc$d, gam = sc$gam, n_draw = N_DRAW, n_stands = N_ST, starts = paste(STARTS, collapse = ","), seconds = round(r$seconds, 1), file = f) }
fwrite(rbindlist(MAN), file.path(OUT, "sim_disturbance_gdd_gamma0_manifest.csv"))
cat(sprintf("done: %d scenarios, %.1f min\n", length(SCN), as.numeric(difftime(Sys.time(), t00, units = "mins"))))
