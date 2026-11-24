# ==============================================================================
# 5_05_convergence.R -- Chapter 2 analysis, section 5 (Step 4), row 5: convergence time (reads only; needs 5_00_simulate.R convergence).
# Run from the project root:  Rscript R/analysis/5_05_convergence.R
#
# Question: how long does it take to get there (lag)? Quantity (plan Step 4 design (12) and rows 2-7 [R5.1-R5.5]): time for the distance between the composition P(t) and the run's own steady state to halve.
# Runs (5_00_simulate.R convergence): 5 regimes (undisturbed also SIMULATED here) x the five quintile bins of plot GDD (as old I8: plot mean z-GDD, bins and median GDD), CMI = soil = 0, 2,000 draws + point, 1,000 stands per draw, 1,000 y,
#   start = the bin's observed mix (all visits, every plot weighted once; each stand's time in state drawn from S_i(a) / m_i of its state, no flags), composition every 5 y.
# Distance [R5.1]: total variation distance over the 13 states, d(t) = 0.5 sum_i |P_i(t) - target_i|. Target [R5.4]: the run's own composition averaged over its last 200 y (snapshots 805, ..., 1000 y: 40 snapshots), per draw.
# Noise floor [R5.4]: expected distance of a multinomial sample of n = 1,000 stands from the target, 0.5 sum_i sqrt(2 p_i (1 - p_i) / (pi n)) (normal approximation), subtracted from d(t) for t > 0 (negative values set to 0): d*(t).
#   At t = 0 the start composition is the observed mix, sampled systematically (no sampling noise), so d*(0) = d(0) (my reading; the plan does not say). The noise of the target itself is ignored.
# Halving [R5.3 B]: the last snapshot time at which d*(t) is above half of d*(0) (the distance never comes back above it); resolution 5 y. If d*(t) is still above half at the last snapshot (1,000 y): censored, reported as "> 1,000 y"
#   [R5.5]; percentiles then use the order-statistic definition (type 1) with censored = Inf, so a percentile can be "> 1,000". Draws whose start is closer to the target than twice the floor (d*(0) < 2 floor) cannot be measured and are
#   counted (NA, left out of the percentiles).
# Reliability of the target: drift = total variation distance between the target's two halves (means of 805-900 y and 905-1000 y), next to its noise level in the undisturbed runs; where the drift is large the target is not settled.
# Uncertainty: point = row 1; median and 2.5 - 97.5 percentiles over the 2,000 draws (simulated: contain Monte Carlo noise).
# Checks (5_05_checks.csv; stop if one fails): 25 files and settings as in the manifest; composition sums to n; start composition equals the bin mix x n within 1 stand and equals the saved bin mix; times 0 ... 1,000 by 5; a second
#   implementation of the halving time agrees for the point estimate and 200 random draws.
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_05_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; REG <- LR_REGIMES; NR <- L5_ND + 1L; BIN <- fread(file.path(L5_SIM, "5_00_bins.csv")); MIXT <- fread(file.path(L5_SIM, "5_00_bin_mixes.csv")); man <- fread(file.path(L5_SIM, "sim_convergence_manifest.csv"))
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
ck("manifest: 5 regimes x 5 bins = 25 runs, 2,000 draws, 1,000 stands, 1,000 y", nrow(man) == 25L && all(man$n_draw == L5_ND) && all(man$n_stands == 1000L) && all(man$years == 1000L) && setequal(man$regime, REG) && setequal(man$unit, BIN$bin))
halve <- function(dc, times) { thr <- 0.5 * dc[1]; ab <- which(dc > thr); k <- max(ab); c(t = times[k], cens = as.numeric(k == length(times))) }
halve2 <- function(dc, times) { thr <- 0.5 * dc[1]; rv <- rev(dc > thr); k <- length(dc) - which(rv)[1] + 1L; c(t = times[k], cens = as.numeric(k == length(times))) }
lab <- function(v) ifelse(is.infinite(v), "> 1,000", sprintf("%.0f", v)); qh <- function(x) c(point = x[1], median = quantile(x[-1], .5, type = 1, names = FALSE), lo = quantile(x[-1], .025, type = 1, names = FALSE), hi = quantile(x[-1], .975, type = 1, names = FALSE))
HT <- list(); CV <- list(); ok_set <- TRUE; ok_sum <- TRUE; ok_start <- TRUE; ok_t <- TRUE; ok_h <- TRUE; set.seed(2); smp <- c(1L, sample(2:NR, 200))
for (b in BIN$bin) for (rg in REG) { x <- l5_read("convergence", rg, b); r <- x$res; s <- x$settings; n <- r$n; tm <- r$times; fr <- r$comp / n; S <- length(tm)
  mixb <- MIXT[bin == b][match(ORDER, state), share]
  ok_set <- ok_set && n == 1000L && s$n_draw == L5_ND && s$years == 1000L && s$regime == rg && s$unit == b && abs(s$zg - BIN[bin == b, zg]) < 1e-12 && identical(s$seed, 20261118L) && identical(as.integer(s$rows), 1:NR) && max(abs(x$mix - mixb)) < 1e-12
  ok_sum <- ok_sum && all(apply(r$comp, c(1, 3), sum) == n); ok_start <- ok_start && max(abs(r$comp[, , 1] - rep(n * mixb, each = NR))) <= 1 + 1e-9; ok_t <- ok_t && identical(tm, seq(0, 1000, by = 5))
  kt <- which(tm > 800); tg <- apply(fr[, , kt, drop = FALSE], c(1, 2), mean); fl <- l5_floor(tg, n)
  d <- vapply(seq_len(S), function(k) l5_tv(fr[, , k], tg), numeric(NR)); dc <- pmax(d - fl, 0); dc[, 1] <- d[, 1]   # draws x snapshots
  h <- vapply(seq_len(NR), function(i) if (dc[i, 1] >= 2 * fl[i]) halve(dc[i, ], tm) else c(t = NA_real_, cens = NA_real_), c(t = 0, cens = 0))
  ok_h <- ok_h && all(vapply(smp, function(i) { if (is.na(h["t", i])) TRUE else all(halve2(dc[i, ], tm) == h[, i]) }, TRUE))
  th <- ifelse(h["cens", ] == 1, Inf, h["t", ]); q <- qh(th[!is.na(th) | seq_along(th) == 1L][!(is.na(th[!is.na(th) | seq_along(th) == 1L]) & FALSE)])
  y <- th[-1]; y <- y[!is.na(y)]; q <- c(point = th[1], median = quantile(y, .5, type = 1, names = FALSE), lo = quantile(y, .025, type = 1, names = FALSE), hi = quantile(y, .975, type = 1, names = FALSE))
  g1 <- apply(fr[, , which(tm > 800 & tm <= 900), drop = FALSE], c(1, 2), mean); g2 <- apply(fr[, , which(tm > 900), drop = FALSE], c(1, 2), mean); dr <- l5_tv(g1, g2)
  HT[[length(HT) + 1L]] <- data.table(regime = rg, bin = b, zg = s$zg, n_draws = length(y), n_not_measurable = sum(is.na(th[-1])), n_censored = sum(is.infinite(y)), point = q["point"], median = q["median"], lo = q["lo"], hi = q["hi"],
    point_label = lab(q["point"]), median_label = lab(q["median"]), lo_label = lab(q["lo"]), hi_label = lab(q["hi"]), d0_point = d[1, 1], d0_median = median(d[-1, 1]), floor_median = median(fl[-1]), target_drift_median = median(dr[-1]), target_drift_hi = unname(quantile(dr[-1], .975)))
  for (k in seq_len(S)) CV[[length(CV) + 1L]] <- data.table(regime = rg, bin = b, zg = s$zg, t = tm[k], as.data.table(as.list(c(point = dc[1, k], median = median(dc[-1, k]), lo = unname(quantile(dc[-1, k], .025)), hi = unname(quantile(dc[-1, k], .975)),
    raw_point = d[1, k], raw_median = median(d[-1, k])))))
  cat(sprintf("%s %-15s done (median halving %s y)\n", b, rg, lab(q["median"]))) }
ck("files: n = 1,000, 2,000 draws, 1,000 y, seed, regime / bin / zg as the file name, all 2,001 rows, saved mix equals 5_00_bin_mixes.csv", ok_set); ck("composition sums to n in every draw and snapshot", ok_sum)
ck("start composition equals the bin's observed mix x n within 1 stand", ok_start); ck("snapshot times 0, 5, ..., 1,000", ok_t); ck("second implementation of the halving time agrees (point estimate and 200 random draws)", ok_h)
ck_t <- rbindlist(CK); fwrite(ck_t, file.path(OUT, "5_05_checks.csv")); print(ck_t[, .(check = substr(check, 1, 120), ok)]); if (!all(ck_t$ok)) stop("5_05: a check failed")
HT <- rbindlist(HT); fwrite(HT, file.path(OUT, "5_05_halving.csv")); fwrite(rbindlist(CV), file.path(OUT, "5_05_distance_curves.csv"))
cat("\nhalving time (years; point | median [2.5%, 97.5%] over draws), by regime and bin (bin median GDD in SD)\n"); print(HT[, .(regime, bin, zg = round(zg, 2), point = point_label, median = median_label, lo = lo_label, hi = hi_label, d0 = round(d0_median, 3), floor = round(floor_median, 3), drift = round(target_drift_median, 3), censored = n_censored, not_measurable = n_not_measurable)][order(bin, regime)])
