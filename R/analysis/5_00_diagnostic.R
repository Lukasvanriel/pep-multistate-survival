# ==============================================================================
# 5_00_diagnostic.R -- Chapter 2 analysis, Step 4 (long run), quick diagnostic run (plan Step 4 design (11)): sets the run length, burn-in and reading of the long runs.
# Run from the project root:   Rscript R/analysis/5_00_diagnostic.R [n_draw] [n_stands] [T] [cores]
#   defaults: 100 draws (+ the point estimate), 1,000 stands, 2,000 y, cores = min(detectCores() - 1, 6)
# Regimes undisturbed (events off, simulated) and observed (all four kinds at their observed rates, disturbance effects expire at 90 y fire / heavy harvest, 50 y pest / light harvest);
# GDD z = -2, 0, +2 (CMI and soil 0); full fitted model; step 1 y; snapshots every 10 y; start at the analytic undisturbed pi of each draw and GDD point, time in state 0, no flags (design (11)).
# Reading (my rule, printed with the result): the mean over draws of the composition (13 states) and of the flag shares (10 counts: flag on / effect on, per kind and any) at each snapshot is compared with its mean over
# the last 500 y; "stops changing" = the last time the total variation distance (composition) or the largest absolute difference (each flag share; each slow state's share) is above the threshold (0.01 and 0.02);
# the Monte Carlo noise floor of a snapshot (expected total variation distance of pure sampling noise) is printed next to it. Slow states = states whose point-estimate mean stay at that GDD point exceeds 100 y.
# Prints per run: the times, the drift between the two halves of the last 500 y, the final flag shares, and the run time (wall, and core-microseconds per stand-step).
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/diagnostic/5_00_diag_{summary,composition_mean,flags_mean,timing}.csv
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R"))
OUT <- file.path(LR_DIR, "diagnostic"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE); options(width = 200)
ar <- commandArgs(trailingOnly = TRUE); gi <- function(i, d) if (length(ar) >= i && nzchar(ar[i])) as.integer(ar[i]) else d
N_DRAW <- gi(1, 100L); N_ST <- gi(2, 1000L); TT <- gi(3, 2000L); CORES <- gi(4, max(1L, min(parallel::detectCores() - 1L, 6L))); SEED <- 20261118L
GDDS <- c(-2, 0, 2); SNAP <- 10; READ <- min(500, TT / 2); THR <- c(0.02, 0.01); SLOW <- 100
m <- load_model(n_draw = 2000L, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER), N_DRAW <= 2000L)
ROWS <- seq_len(N_DRAW + 1L); R <- length(ROWS); cat(sprintf("diagnostic: %d rows (point + %d draws) x %d stands, %d y, snapshots every %d y, %d cores, reading window last %d y\n", R, N_DRAW, N_ST, TT, SNAP, CORES, READ))
ER <- event_rates(write = FALSE); RATES <- list(undisturbed = lr_regime(ER$mat, "undisturbed"), observed = lr_regime(ER$mat, "observed"))
settle <- function(times, dev, thr) { ab <- which(dev > thr); if (!length(ab)) times[1] else if (max(ab) == length(times)) NA_real_ else times[max(ab) + 1L] }
fmt <- function(x) if (is.na(x)) "not reached" else sprintf("%g y", x)
SUMM <- list(); COMP <- list(); FLAG <- list(); TIM <- list()
for (g in GDDS) { cat(sprintf("\n=== GDD z = %+g: analytic undisturbed pi ===\n", g)); t0 <- Sys.time(); an <- lr_analytic(m, g, rows = ROWS, cores = CORES)
  slow <- ORDER[an$M[1, ] > SLOW]; cat(sprintf("analytic part %.1f s; tail-driven (97.5%% limit of m_i > 1,000 y): %s; slow states (point m > %d y): %s\n", as.numeric(difftime(Sys.time(), t0, units = "secs")), an$tail_driven, SLOW, paste(slow, collapse = ", ")))
  for (rg in names(RATES)) { sc <- lr_scn(zg = g, rates = RATES[[rg]]); r <- lr_run(m, sc, list(P = an$pi, ages = "zero"), n = N_ST, rows = ROWS, T = TT, snap = SNAP, win = c(TT - READ, TT), cores = CORES, seed = SEED)
    tm <- r$times; cs <- apply(r$comp, c(2, 3), sum) / (R * N_ST); fl <- apply(r$flags, c(2, 3), sum) / (R * N_ST)   # 13 x snapshots; snapshots x 10 flags
    inw <- tm > TT - READ; ref <- rowMeans(cs[, inw, drop = FALSE]); tv <- 0.5 * colSums(abs(cs - ref)); floor_tv <- 0.5 * sqrt(2 / pi) * sum(sqrt(ref * (1 - ref) / (R * N_ST)))
    h1 <- tm > TT - READ & tm <= TT - READ / 2; h2 <- tm > TT - READ / 2; drift <- 0.5 * sum(abs(rowMeans(cs[, h2, drop = FALSE]) - rowMeans(cs[, h1, drop = FALSE])))
    fref <- colMeans(fl[inw, , drop = FALSE]); fdev <- apply(abs(sweep(fl, 2, fref)), 1, max); sdev <- if (length(slow)) apply(abs(cs[slow, , drop = FALSE] - ref[slow]), 2, max) else rep(0, length(tm))
    sdev_by <- sapply(slow, function(s) abs(cs[s, ] - ref[s]), simplify = FALSE)
    cat(sprintf("\n--- GDD %+g, %s regime ---\n", g, rg))
    for (thr in THR) cat(sprintf("  threshold %.2f: composition (total variation) %s | flag shares (largest of 10) %s | slow states (largest) %s\n", thr, fmt(settle(tm, tv, thr)), fmt(settle(tm, fdev, thr)), fmt(settle(tm, sdev, thr))))
    if (length(slow)) cat(sprintf("  slow states, last time above 0.01: %s\n", paste(sprintf("%s %s", slow, vapply(sdev_by, function(d) fmt(settle(tm, d, 0.01)), "")), collapse = "; ")))
    cat(sprintf("  composition at 0 y vs window mean: total variation %.4f; noise floor of one snapshot %.4f; drift between the two halves of the last %d y: %.4f (noise floor of a half-window mean about %.4f)\n", tv[1], floor_tv, READ, drift, floor_tv / sqrt(READ / SNAP / 2)))
    cat(sprintf("  window-mean shares: %s\n", paste(sprintf("%s %.3f", ORDER, ref), collapse = "  ")))
    cat(sprintf("  window-mean flag shares: %s\n", paste(sprintf("%s %.3f", LR_FLAGS, fref), collapse = "  ")))
    cat(sprintf("  run time %.1f s wall (%d cores): %.2f core-microseconds per stand-step (%.3g stand-steps)\n", r$seconds, r$cores, r$us_per_stand_step, R * N_ST * TT / r$settings$scn$h))
    SUMM[[length(SUMM) + 1L]] <- rbindlist(lapply(THR, function(thr) data.table(gdd = g, regime = rg, threshold = thr, comp_settle_y = settle(tm, tv, thr), flags_settle_y = settle(tm, fdev, thr), slow_settle_y = settle(tm, sdev, thr))))[
      , `:=`(tv_start = tv[1], noise_floor = floor_tv, drift_last_halves = drift, tail_driven = an$tail_driven, slow_states = paste(slow, collapse = ","), us_per_stand_step = r$us_per_stand_step, seconds = r$seconds)]
    COMP[[length(COMP) + 1L]] <- data.table(gdd = g, regime = rg, time = rep(tm, each = nS), state = rep(ORDER, length(tm)), share = as.vector(cs))
    FLAG[[length(FLAG) + 1L]] <- data.table(gdd = g, regime = rg, time = rep(tm, length(LR_FLAGS)), flag = rep(LR_FLAGS, each = length(tm)), share = as.vector(fl))
    TIM[[length(TIM) + 1L]] <- data.table(gdd = g, regime = rg, rows = R, stands = N_ST, years = TT, steps = TT / sc$h, cores = r$cores, seconds = r$seconds, us_per_stand_step = r$us_per_stand_step) } }
fwrite(rbindlist(SUMM), file.path(OUT, "5_00_diag_summary.csv")); fwrite(rbindlist(COMP), file.path(OUT, "5_00_diag_composition_mean.csv")); fwrite(rbindlist(FLAG), file.path(OUT, "5_00_diag_flags_mean.csv")); fwrite(rbindlist(TIM), file.path(OUT, "5_00_diag_timing.csv"))
tt <- rbindlist(TIM); cat(sprintf("\n=== time per stand-step: %.2f core-microseconds (undisturbed %.2f, observed %.2f); one GDD point x regime at 2,000 draws x 1,000 stands x 2,000 y = %.0f core-hours (observed), %.0f (undisturbed)\n",
  mean(tt$us_per_stand_step), mean(tt[regime == "undisturbed", us_per_stand_step]), mean(tt[regime == "observed", us_per_stand_step]), mean(tt[regime == "observed", us_per_stand_step]) * 2001 * 1000 * 2000 / 1e6 / 3600, mean(tt[regime == "undisturbed", us_per_stand_step]) * 2001 * 1000 * 2000 / 1e6 / 3600))
