# ==============================================================================
# 4_00_simulate.R -- Chapter 2 analysis, Step 3 (process): ONE simulation run per scenario set; rows 4_01-4_07 only read the files it writes.
# Run from the project root:   Rscript R/analysis/4_00_simulate.R <set> [n_draw] [n_stands] [cores] [starts]
#   set        reference_gdd  : reference (GDD 0), GDD -1 SD, GDD +1 SD, undisturbed, CMI and soil 0                                       (rows 1, 3, 4, 6, 7; plan Step 3 design (4))
#              disturbance    : fire, pest, light harvest, heavy harvest, each at time since disturbance d = 0 / 10 / 25 / 40 at the start (16 scenarios), GDD, CMI, soil 0   (row 2; the undisturbed comparison is `reference`)
#              disturbance_gdd: the same 16 disturbance scenarios at GDD -1 SD and GDD +1 SD (32 scenarios, ids <type>_d<d>_gm1 / _gp1), CMI and soil 0, full fitted model                    (row 2 interaction; plan Step 3 design (4), 23 Nov)
#              gdd_gradient   : undisturbed, CMI and soil 0, GDD z over the observed plot GDD range in steps of 0.25 SD                                                              (row 5)
#              Gradient: GDD 0 and +-1 are NOT run again (the same seeds make them identical to `reference_gdd`; row 5 reads them from there), no regen start (row 5 pairs are boreal / pioneer / temperate), no `route`.
#              Gradient grid (my reading of plan R5.4, change `GRID` below if wanted): the multiples of 0.25 inside the observed range of plot GDD z, the first-visit GDD of `plot_info.rds` (`fv_gdd_3`) scaled with `scaling.rds`
#              (range read at run time; -2.73 to +2.70 gives -2.5 ... +2.5, 21 values, of which 18 are run: 0 and +-1 come from `reference_gdd`).
#              `disturbance`, `disturbance_gdd` and `gdd_gradient` do not save `route` (only row 7 uses it, from `reference_gdd`).
#   n_draw     joint draws (default 2000; each scenario also contains row 1 = point estimate): the first n_draw draws of load_model(2000, seed 20261118, alpha <= 0 redrawn)
#   n_stands   stands per parameter row and start state (default 1000)       cores   parallel workers (default min(detectCores() - 1, 6))
#   starts     comma-separated start states (default: all 13; `gdd_gradient`: all but regen)
# Every scenario also saves occ_t and gfe_t (occupancy per state and first entry per group every 5 y, 5 ... 50 y; for figures only, plan Step 3 design (7)).
# Every scenario: engine.R proc_run with the extended reducer reduce_process (counts per draw and horizon 10 / 25 / 50 y: occupancy, first stay, never left / left and back / elsewhere, first entry into the thermal and tolerance groups,
# pathway counts, moves, P(N >= 1), P(N >= 2), first return, moves per route; definitions in engine.R above reduce_process), all 13 start states, end to end (no chunking, no cache, files are overwritten).
# Common random numbers: all scenarios use the same seed, block size (25 draws) and n_stands, so they share the uniforms of each draw and stand slot; keep n_draw and n_stands the same for the sets whose results are compared.
# Test runs: set the environment variable P4_TEST_DIR to a scratch folder; the files then go to <P4_TEST_DIR>/sim and the real folder is untouched.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/sim/sim_<set>_<scenario>.rds (list: res = by start state the arrays of reduce_process, settings, groups, seconds) and sim_<set>_manifest.csv.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R"))
ar <- commandArgs(trailingOnly = TRUE); if (length(ar) < 1L || !ar[1] %in% c("reference_gdd", "disturbance", "disturbance_gdd", "gdd_gradient")) stop("usage: Rscript R/analysis/4_00_simulate.R <reference_gdd|disturbance|disturbance_gdd|gdd_gradient> [n_draw] [n_stands] [cores]")
SET <- ar[1]; gi <- function(i, d) if (length(ar) >= i && nzchar(ar[i])) as.integer(ar[i]) else d
N_DRAW <- gi(2, 2000L); N_ST <- gi(3, 1000L); CORES <- gi(4, max(1L, min(parallel::detectCores() - 1L, 6L))); SEED <- 20261118L; BLOCK <- 25L
STARTS <- if (length(ar) >= 5L && nzchar(ar[5])) strsplit(ar[5], ",")[[1]] else if (SET == "gdd_gradient") setdiff(ORDER, "regen") else ORDER
FIELDS <- if (SET == "reference_gdd") NULL else setdiff(c("occ", "stay", "fexit", "path", "gfe", "pw", "ret", "nge1", "nge2", "nmove", "route", "occ_t", "gfe_t"), "route")
stopifnot(N_DRAW >= 1L, N_DRAW <= 2000L, N_ST >= 1L, all(STARTS %in% ORDER))
OUT <- if (nzchar(Sys.getenv("P4_TEST_DIR"))) file.path(Sys.getenv("P4_TEST_DIR"), "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
gname <- function(g) sprintf("gdd_%s%.2f", ifelse(g < 0, "m", ifelse(g > 0, "p", "")), abs(g))
SCN <- switch(SET,
  reference_gdd = list(reference = proc_scn(), gdd_m1 = proc_scn(zg = -1), gdd_p1 = proc_scn(zg = 1)),
  disturbance = { x <- list(); for (ds in c("fire", "pest", "harv_light", "harv_heavy")) for (d in c(0, 10, 25, 40)) x[[sprintf("%s_d%d", ds, d)]] <- proc_scn(dist = ds, d = d); x },
  disturbance_gdd = { x <- list(); for (g in c(-1, 1)) for (ds in c("fire", "pest", "harv_light", "harv_heavy")) for (d in c(0, 10, 25, 40)) x[[sprintf("%s_d%d_g%s", ds, d, if (g < 0) "m1" else "p1")]] <- proc_scn(zg = g, dist = ds, d = d); x },
  gdd_gradient = { pi <- readRDS(file.path(TABLE_DIR, "plot_info.rds")); sc <- readRDS(file.path(FIT_DIR, "scaling.rds")); z <- (pi$fv_gdd_3 - sc[var == "gdd_3", mean]) / sc[var == "gdd_3", sd]
    GRID <- round(seq(ceiling(min(z, na.rm = TRUE) / 0.25) * 0.25, floor(max(z, na.rm = TRUE) / 0.25) * 0.25, by = 0.25), 2); cat(sprintf("observed plot GDD z %.2f to %.2f: grid %s; run: all but 0, -1, +1 (reference_gdd)\n", min(z, na.rm = TRUE), max(z, na.rm = TRUE), paste(GRID, collapse = " "))); GRID <- setdiff(GRID, c(-1, 0, 1))
    setNames(lapply(GRID, function(g) proc_scn(zg = g)), vapply(GRID, gname, "")) })
m <- load_model(n_draw = 2000L, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER)); rows <- seq_len(N_DRAW + 1L)
cat(sprintf("set %s: %d scenarios, %d draws (+ point estimate) x %d stands, %d start states, %d cores, fields %s\n", SET, length(SCN), N_DRAW, N_ST, length(STARTS), CORES, if (is.null(FIELDS)) "all" else "all but route"))
groups <- list(groups = lapply(PROC_GROUPS, function(i) ORDER[i]), paths = PROC_PATHS, tolerance_note = "regen and other_temperate have no tolerance target")
MAN <- list(); t00 <- Sys.time()
for (id in names(SCN)) { sc <- SCN[[id]]; r <- proc_run(m, sc, n = N_ST, rows = rows, cores = CORES, seed = SEED, block = BLOCK, starts = STARTS, reduce = function(rec) reduce_process(rec, FIELDS))
  f <- sprintf("sim_%s_%s.rds", SET, id); saveRDS(list(res = r$res, settings = c(r$settings[c("n", "h", "seed", "block")], list(n_draw = N_DRAW, starts = STARTS, fields = if (is.null(FIELDS)) "all" else FIELDS, rows = rows, scn = sc, id = id, set = SET, time = format(Sys.time()))), groups = groups, seconds = r$seconds), file.path(OUT, f))
  cat(sprintf("%-16s %7.1f s -> %s\n", id, r$seconds, f)); MAN[[id]] <- data.table(set = SET, scenario = id, zg = sc$zg, zc = sc$zc, zs = sc$zs, dist = sc$dist, d = sc$d, n_draw = N_DRAW, n_stands = N_ST, starts = paste(STARTS, collapse = ","), seconds = round(r$seconds, 1), file = f) }
fwrite(rbindlist(MAN), file.path(OUT, sprintf("sim_%s_manifest.csv", SET))); cat(sprintf("done: %d scenarios, %.1f min\n", length(SCN), as.numeric(difftime(Sys.time(), t00, units = "mins"))))
