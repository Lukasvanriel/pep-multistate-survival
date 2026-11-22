# ==============================================================================
# 4_00_engine_timing.R -- Chapter 2 analysis, Step 3 (process): time one scenario (reference, all 13 start states) of the process simulator in engine.R.
# Run from the project root:   Rscript R/analysis/4_00_engine_timing.R <n_draw> <n_stands> [cores]
#   n_draw    joint draws (each run also contains row 1 = point estimate, so n_draw + 1 parameter rows): the first n_draw draws of load_model(2000, seed 20261118, alpha <= 0 redrawn)
#   n_stands  stands per parameter row and start state          cores  parallel workers (default min(detectCores() - 1, 6))
# Prints the run time, the time per million stand-steps, the extrapolation to 2,000 draws x 1,000 stands (linear in rows x stands; same number of cores), the largest per-draw binomial Monte Carlo SE of an occupancy at 50 y over the 13 x 13 cells,
# and how much the Monte Carlo error widens the 95% interval relative to the spread over draws, sqrt(1 + (MC SE / SD over draws)^2) (largest over cells, and at the cell with the largest SE). Output: data-output/<RUN_TAG>/analysis/4_process/4_00_timing.csv (one row appended per run).
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R"))
ar <- commandArgs(trailingOnly = TRUE); if (length(ar) < 2L) stop("usage: Rscript R/analysis/4_00_engine_timing.R <n_draw> <n_stands> [cores]")
N_DRAW <- as.integer(ar[1]); N_ST <- as.integer(ar[2]); CORES <- if (length(ar) >= 3L) as.integer(ar[3]) else max(1L, min(parallel::detectCores() - 1L, 6L)); stopifnot(!is.na(N_DRAW), !is.na(N_ST), N_DRAW >= 1L, N_DRAW <= 2000L, N_ST >= 1L)
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
m <- load_model(n_draw = 2000L, seed = 20261118L, alpha_nonpos = "redraw"); rows <- seq_len(N_DRAW + 1L)
r <- proc_run(m, proc_scn(), n = N_ST, rows = rows, cores = CORES, seed = 20261118L)
ss <- length(rows) * as.numeric(N_ST) * length(ORDER) * 500; full <- 2001 * 1000 * length(ORDER) * 500; sec <- r$seconds
# Monte Carlo error of the occupancy at 50 y, per draw (the n_draw draws, not the point estimate): SE = sqrt(p (1 - p) / n_stands), p = share of the n_stands in the state in that draw. For each (start state, state) cell:
# SD over draws = SD of the draw-wise p; widening of a 95% interval = sqrt(1 + (MC SE / SD over draws)^2), MC SE = root mean square of the draw-wise SE of the cell. Cells never occupied in a draw (SD 0) are skipped.
cl <- rbindlist(lapply(ORDER, function(o) { p <- r$res[[o]]$occ[-1, , 3, drop = FALSE] / N_ST; p <- matrix(p, ncol = length(ORDER)); se <- sqrt(p * (1 - p) / N_ST)
  data.table(start = o, state = ORDER, max_se = apply(se, 2, max), rms_se = sqrt(colMeans(se^2)), sd_draws = if (nrow(p) > 1L) apply(p, 2, sd) else NA_real_) }))
cl[, widen := ifelse(sd_draws > 0, sqrt(1 + (rms_se / sd_draws)^2), NA_real_)]; i1 <- which.max(cl$max_se); i2 <- which.max(cl$widen); mx <- cl$max_se[i1]
cat(sprintf("reference scenario, 13 start states: %d draws (+ point estimate) x %d stands, %d cores: %.1f s (%.2f s per million stand-steps)\n", N_DRAW, N_ST, CORES, sec, sec / ss * 1e6))
cat(sprintf("extrapolated to 2,000 draws x 1,000 stands (one scenario): %.0f s = %.1f min\n", sec / ss * full, sec / ss * full / 60))
cat(sprintf("largest per-draw Monte Carlo SE of an occupancy at 50 y: %.4f (start %s, state %s; SD over draws %.4f, widening of the 95%% interval x%.3f)\n", mx, cl$start[i1], cl$state[i1], cl$sd_draws[i1], cl$widen[i1]))
cat(sprintf("largest widening of the 95%% interval, sqrt(1 + (MC SE / SD over draws)^2): x%.3f (start %s, state %s; MC SE %.4f, SD over draws %.4f)\n", cl$widen[i2], cl$start[i2], cl$state[i2], cl$rms_se[i2], cl$sd_draws[i2]))
fwrite(data.table(time = format(Sys.time()), n_draw = N_DRAW, n_stands = N_ST, cores = CORES, seconds = round(sec, 1), s_per_million_stand_steps = round(sec / ss * 1e6, 3), extrap_2000x1000_min = round(sec / ss * full / 60, 1), max_draw_mc_se_occ50 = round(mx, 5), widening_at_max_se = round(cl$widen[i1], 3), max_widening = round(cl$widen[i2], 3)),
       file.path(OUT, "4_00_timing.csv"), append = file.exists(file.path(OUT, "4_00_timing.csv")))
