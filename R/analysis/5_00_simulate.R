# ==============================================================================
# 5_00_simulate.R -- Chapter 2 analysis, Step 4 (long run): ONE simulation run per set; the Step 4 rows only read the files it writes (as 4_00_simulate.R for Step 3).
# Run from the project root:   Rscript R/analysis/5_00_simulate.R <steady|convergence> [n_draw] [n_stands] [years] [cores]
#   set        steady      : 5 regimes (undisturbed, observed, fire_pest, harvest, heavy_to_light) x the GDD grid (multiples of 0.25 SD inside the observed plot GDD z range, as Step 3: 21 points); CMI and soil 0.
#                            Start at each draw's analytic undisturbed pi of the GDD point (Step 2 functions, rows of p renormalised), time in state 0, no flags. Composition per state every 20 y;
#                            over the last 200 y: completed stays per state (number, sum, sum of squares of the length), moves i -> j, stand-years at risk, events; flag counts every 20 y.
#                            The undisturbed regime also stores the analytic pi, m_i, p_ij, nu per draw (row 7; the other regimes store the start pi). Default 300 stands per draw.
#              convergence : 5 regimes x the five quintile bins of plot GDD (bins and medians as old I8: plots in quintiles of their mean z-GDD over their visit intervals; median z-GDD of the bin's intervals),
#                            at each bin's median GDD (CMI and soil 0). Start from the bin's observed mix (all visits, every plot weighted once; plan Step 4 design (12)), each stand's time in state drawn
#                            from S_i(a) / m_i of its state (undisturbed, analytic, per draw), no flags. Composition per state every 5 y; the last-200-y records as in `steady`. Default 1,000 stands per draw.
#   n_draw     joint draws (default 2000; every run also holds row 1 = the point estimate): the first n_draw draws of load_model(2000, seed 20261118, alpha <= 0 redrawn), the saved draw file
#   n_stands   stands per parameter row (default 300 steady, 1,000 convergence)       years  run length (default 1000; multiple of the snapshot spacing)       cores  parallel workers (default min(detectCores() - 1, 6))
# Model: the full fitted model, step 1 y, event rates fixed at their estimates, disturbance effect expires at 90 y (fire, heavy harvest) / 50 y (pest, light harvest) (plan Step 4 design (6)-(12)). All regimes of a
# GDD point / bin use the same seed and the same start, so they share random numbers. Runs end to end, no chunking, no cache; files are overwritten.
# Test runs: environment variable P5_TEST_DIR = a scratch folder; the files then go to <P5_TEST_DIR>/sim and the real folder is untouched.
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/sim/sim_<set>_<regime>_<gdd or bin>.rds (list: res = lr_run output, analytic (undisturbed regime, both sets: pi, m_i, p_ij, nu per draw) or pi_start (steady, other regimes), settings, seconds),
#   sim_<set>_manifest.csv; convergence also 5_00_bins.csv (bin definitions), 5_00_bin_mixes.csv (observed mixes), 5_00_bin_plots.csv (plot -> bin); the rate tables are in 5_long_run/rates/ (5_00_engine_checks.R / event_rates()).
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R"))
ar <- commandArgs(trailingOnly = TRUE); if (length(ar) < 1L || !ar[1] %in% c("steady", "convergence")) stop("usage: Rscript R/analysis/5_00_simulate.R <steady|convergence> [n_draw] [n_stands] [years] [cores]")
SET <- ar[1]; gi <- function(i, d) if (length(ar) >= i && nzchar(ar[i])) as.integer(ar[i]) else d
N_DRAW <- gi(2, 2000L); N_ST <- gi(3, if (SET == "steady") 300L else 1000L); YEARS <- gi(4, 1000L); CORES <- gi(5, max(1L, min(parallel::detectCores() - 1L, 6L))); SEED <- 20261118L
SNAP <- if (SET == "steady") 20 else 5; WIN <- c(max(0, YEARS - 200), YEARS); FULL_DRAW <- 2000L; FULL_ST <- if (SET == "steady") 300L else 1000L
stopifnot(N_DRAW >= 1L, N_DRAW <= 2000L, N_ST >= 1L, YEARS %% SNAP == 0L)
OUT <- if (nzchar(Sys.getenv("P5_TEST_DIR"))) file.path(Sys.getenv("P5_TEST_DIR"), "sim") else file.path(LR_DIR, "sim"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
m <- load_model(n_draw = 2000L, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER)); ROWS <- seq_len(N_DRAW + 1L)
ER <- event_rates(write = FALSE); RATES <- setNames(lapply(LR_REGIMES, function(g) lr_regime(ER$mat, g)), LR_REGIMES)
gname <- function(g) sprintf("gdd_%s%.2f", ifelse(g < 0, "m", ifelse(g > 0, "p", "")), abs(g))
scl <- readRDS(file.path(FIT_DIR, "scaling.rds")); zf <- function(x, v) (x - scl[var == v, mean]) / scl[var == v, sd]
cat(sprintf("set %s: %d regimes, %d draws (+ point estimate) x %d stands, %d y, snapshots every %d y, %d cores\n", SET, length(LR_REGIMES), N_DRAW, N_ST, YEARS, SNAP, CORES))
if (SET == "steady") {
  pi_ <- readRDS(file.path(TABLE_DIR, "plot_info.rds")); z <- zf(pi_$fv_gdd_3, "gdd_3")
  UNITS <- data.table(unit = vapply(seq(ceiling(min(z, na.rm = TRUE) / 0.25) * 0.25, floor(max(z, na.rm = TRUE) / 0.25) * 0.25, by = 0.25), gname, ""),
                      zg = round(seq(ceiling(min(z, na.rm = TRUE) / 0.25) * 0.25, floor(max(z, na.rm = TRUE) / 0.25) * 0.25, by = 0.25), 2))
  cat(sprintf("observed plot GDD z %.2f to %.2f: %d grid points %s\n", min(z, na.rm = TRUE), max(z, na.rm = TRUE), nrow(UNITS), paste(UNITS$zg, collapse = " ")))
} else {
  iv <- as.data.table(readRDS(file.path(TABLE_DIR, "visit_intervals.rds"))); stopifnot(all(c(iv$state_start, iv$state_end) %in% ORDER))
  v <- iv[, .(id_pe, z_g = zf(gdd_3, "gdd_3"), z_c = zf(cmi_gs, "cmi_gs"), z_s = zf(soil_pc1, "soil_pc1"))]
  pm <- v[, .(pg = mean(z_g)), by = id_pe]; pm[, bin := cut(pg, quantile(pg, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5))]; v <- merge(v, pm[, .(id_pe, bin)], by = "id_pe")
  BIN <- v[, .(zg = median(z_g), zc_median = median(z_c), zs_median = median(z_s, na.rm = TRUE), n_plots = uniqueN(id_pe), n_intervals = .N), by = bin][order(bin)]
  vis <- unique(rbind(iv[, .(id_pe, visit = visit_start, state = state_start)], iv[, .(id_pe, visit = visit_end, state = state_end)]))   # every visit of every plot: the start state of each interval and the end state of the last
  stopifnot("a visit with two states" = !anyDuplicated(vis[, .(id_pe, visit)]), "a plot without visits" = all(pm$id_pe %in% vis$id_pe))
  vis <- merge(vis, pm[, .(id_pe, bin)], by = "id_pe"); PS <- vis[, .(n = .N), by = .(id_pe, bin, state)][, share := n / sum(n), by = id_pe]   # per plot: share of its visits in each state
  npl <- pm[, .N, by = bin]; MIX <- PS[, .(share = sum(share)), by = .(bin, state)]; MIX[, share := share / npl$N[match(bin, npl$bin)]]; MIX <- merge(CJ(bin = factor(paste0("Q", 1:5)), state = ORDER), MIX, by = c("bin", "state"), all.x = TRUE); MIX[is.na(share), share := 0]
  stopifnot(all(abs(MIX[, sum(share), by = bin]$V1 - 1) < 1e-12)); BIN[, n_visits := vis[, .N, by = bin][order(bin)]$N]
  fwrite(BIN, file.path(OUT, "5_00_bins.csv")); fwrite(MIX, file.path(OUT, "5_00_bin_mixes.csv")); fwrite(pm[, .(id_pe, mean_z_gdd = pg, bin)], file.path(OUT, "5_00_bin_plots.csv"))
  print(BIN); cat("observed mixes (plot-weighted share of visits):\n"); print(dcast(MIX, state ~ bin, value.var = "share")[match(ORDER, state)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  UNITS <- BIN[, .(unit = as.character(bin), zg = zg)] }
MAN <- list(); TIMES <- list(); t00 <- Sys.time()
for (u in seq_len(nrow(UNITS))) { zg <- UNITS$zg[u]; un <- UNITS$unit[u]; t0 <- Sys.time()
  an <- lr_analytic(m, zg, rows = ROWS, cores = CORES); asec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))   # steady: start pi and row 7 values; convergence: pi at the bin median (row 6) and the tail-driven mark
  start <- if (SET == "steady") list(P = an$pi, ages = "zero") else list(P = MIX[bin == un][match(ORDER, state), share], ages = "stationary")   # shares in the state order ORDER (the table is sorted alphabetically: fixed 24 Nov after the row 5 check caught it)
  cat(sprintf("\n[%s] GDD %+.3f: analytic part %.1f s%s\n", un, zg, asec, if (an$tail_driven) "; TAIL-DRIVEN" else ""))
  for (rg in LR_REGIMES) { sc <- lr_scn(zg = zg, rates = RATES[[rg]]); r <- lr_run(m, sc, start, n = N_ST, rows = ROWS, T = YEARS, snap = SNAP, win = WIN, cores = CORES, seed = SEED)
    if (SET == "convergence") stopifnot("start composition differs from the bin mix (state order?)" = max(abs(r$comp[, , 1] - rep(N_ST * start$P, each = nrow(r$comp)))) <= 1 + 1e-9)
    f <- sprintf("sim_%s_%s_%s.rds", SET, rg, un)
    sv <- list(res = r, settings = list(set = SET, regime = rg, unit = un, zg = zg, n_draw = N_DRAW, n_stands = N_ST, years = YEARS, snap = SNAP, win = WIN, seed = SEED, h = 1, rows = ROWS, rates = RATES[[rg]], caps = LR_CAPS,
                                         start = if (SET == "steady") "analytic undisturbed pi per draw, ages 0, no flags" else "bin observed mix, ages from S(a) / m, no flags", time = format(Sys.time())), seconds = r$seconds)
    if (rg == "undisturbed") sv$analytic <- an else if (SET == "steady") sv$pi_start <- an$pi
    if (SET == "convergence") sv$mix <- start$P
    saveRDS(sv, file.path(OUT, f)); cat(sprintf("  %-15s %7.1f s, %.2f core-us per stand-step -> %s\n", rg, r$seconds, r$us_per_stand_step, f))
    MAN[[length(MAN) + 1L]] <- data.table(set = SET, regime = rg, unit = un, zg = zg, n_draw = N_DRAW, n_stands = N_ST, years = YEARS, seconds = round(r$seconds, 1), us_per_stand_step = round(r$us_per_stand_step, 3), tail_driven = an$tail_driven, file = f)
    TIMES[[length(TIMES) + 1L]] <- data.table(regime = rg, us = r$us_per_stand_step, cores = r$cores) }
  TIMES[[length(TIMES) + 1L]] <- data.table(regime = "analytic", us = asec / length(ROWS), cores = 0L) }
fwrite(rbindlist(MAN), file.path(OUT, sprintf("sim_%s_manifest.csv", SET))); tt <- rbindlist(TIMES)
cat(sprintf("\ndone: %d runs, %.1f min wall\n", length(MAN), as.numeric(difftime(Sys.time(), t00, units = "mins"))))
# estimate of the full run from the measured speed: core-microseconds per stand-step per regime x stand-steps of the full set (2,001 rows x stands x years), divided by the cores; the analytic part per row x 2,001 rows (wall, as measured)
nU <- nrow(UNITS); stp <- (FULL_DRAW + 1) * FULL_ST * 1000; us <- tt[regime != "analytic", .(us = mean(us)), by = regime]; core_h <- sum(us$us) * 1e-6 * stp * nU / 3600; an_s <- mean(tt[regime == "analytic", us]) * (FULL_DRAW + 1) * nU
cat("NOTE: the speed is measured at THIS run size; small test runs are dominated by per-block overhead (several x slower per stand-step than 2,001 rows x 300-1,000 stands), so a test-run estimate is an upper bound.\n")
cat(sprintf("full run estimate (%s, %d draws + point x %d stands x 1000 y, %d units x 5 regimes; measured here at %d draws x %d stands, %d cores):\n", SET, FULL_DRAW, FULL_ST, nU, N_DRAW, N_ST, CORES))
cat(sprintf("  simulation %.1f core-hours = %.1f h on %d cores (core-us per stand-step: %s); analytic part %.1f min (as measured on %d cores, scaled by rows); total about %.1f h\n", core_h, core_h / CORES, CORES,
            paste(sprintf("%s %.2f", us$regime, us$us), collapse = ", "), an_s / 60, CORES, core_h / CORES + an_s / 3600))
