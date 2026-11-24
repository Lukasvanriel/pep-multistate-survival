# ==============================================================================
# 5_01_steady_state.R -- Chapter 2 analysis, section 5 (Step 4: the long run), row 1: steady state along the GDD gradient, per disturbance regime (reads only; does NOT simulate).
# Run from the project root:  Rscript R/analysis/5_01_steady_state.R      (after 5_00_simulate.R steady)
#
# Question: where do the rates lead? Quantity: composition (share of stands in each of the 13 states) at the steady state, per GDD point (21 points, 0.25 SD, -2.5 ... +2.5; CMI = soil = 0), per regime.
# Regimes (plan Step 4 design (6)): undisturbed = ANALYTIC (pi_i = nu_i m_i / sum, Step 2 functions, rows of p renormalised; saved with the undisturbed run); observed, fire_pest (fire and pest only), harvest (harvest only),
#   heavy_to_light (as observed, every heavy harvest replaced by a light one) = SIMULATED (5_00_simulate.R steady: 2,000 draws + point, 300 stands per draw, 1,000 y, 1-y step, start at each draw's analytic pi,
#   no flags). Simulated steady state of a draw = mean of the composition snapshots in the last 200 y (times 820, 840, ..., 1000 y: 10 snapshots; the snapshot at 800 y is not used).
# Uncertainty: point = row 1 (point estimate); median and 2.5 - 97.5 percentiles over the 2,000 joint draws (the interval of a simulated regime contains the Monte Carlo noise of 300 stands).
# Effects: regime minus undisturbed (analytic), paired per draw, percentage points. Note: the difference to the analytic undisturbed values also contains the Monte Carlo noise of the simulated regime (it is not zero for a regime
#   that equals the undisturbed one) and the 1-y step (row 7 checks the step).
# Groups: thermal (boreal, pioneer, temperate, regen) and shade tolerance (intolerant, intermediate, tolerant, other_temperate, regen), R/00_groups.R; group value = sum over the group's states, per draw.
# Also saved: tail-driven mark per GDD point (upper 2.5% limit of any state's mean stay above 1,000 y; undisturbed analytic part), share of stands with a flag / with the effect on (window mean), drift of the simulated
#   composition within the window (total variation distance between the means of 820-900 y and 920-1000 y), next to the same for the undisturbed run (stationary by construction: its drift is the noise level of 300 stands) and the independent-sample floor.
# Checks (5_01_checks.csv; the script stops if one fails): 105 files as in the manifest and settings; compositions sum to n at every snapshot; start composition equals the analytic pi within 1 / n; analytic pi >= 0, sums to 1.
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_01_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; G <- l5_groups(); UN <- l5_units(); REG <- LR_REGIMES; NS <- length(ORDER); NR <- L5_ND + 1L
man <- fread(file.path(L5_SIM, "sim_steady_manifest.csv"))
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
ck("manifest: 5 regimes x 21 GDD points = 105 runs, 2,000 draws, 300 stands, 1,000 y", nrow(man) == 105L && all(man$n_draw == L5_ND) && all(man$n_stands == 300L) && all(man$years == 1000L) && setequal(man$regime, REG) && nrow(UN) == 21L)
cells <- function(M, key) { r <- do.call(rbind, lapply(seq_len(ncol(M)), function(j) l5_qs(M[, j]))); data.table(key, as.data.table(r)) }
BS <- list(); BG <- list(); ES <- list(); EG <- list(); FL <- list(); TD <- list(); DR <- list(); PIA <- list()
ok_set <- TRUE; ok_sum <- TRUE; ok_start <- TRUE; ok_win <- TRUE; ok_an <- TRUE
for (u in seq_len(nrow(UN))) { un <- UN$unit[u]; zg <- UN$zg[u]; pis <- list()
  for (rg in REG) { x <- l5_read("steady", rg, un); r <- x$res; s <- x$settings
    ok_set <- ok_set && s$n_stands == 300L && s$n_draw == L5_ND && s$years == 1000L && s$regime == rg && s$unit == un && abs(s$zg - zg) < 1e-12 && identical(s$seed, 20261118L) && identical(as.integer(s$rows), 1:NR) && r$n == 300L
    ok_sum <- ok_sum && all(apply(r$comp, c(1, 3), sum) == r$n); ok_win <- ok_win && sum(r$times > 800) == 10L
    pis[[rg]] <- l5_pi(r)
    if (rg == "undisturbed") { an <- x$analytic; ok_an <- ok_an && all(an$pi >= 0) && max(abs(rowSums(an$pi) - 1)) < 1e-12; PIA[[un]] <- an$pi
      TD[[un]] <- data.table(unit = un, zg = zg, tail_driven = an$tail_driven, tail_driven_lo = an$tail_driven_lo, n_tail_draws = sum(an$tail_draws[-1]), tail_len = an$tail_len, max_m_q975 = max(an$m_quantiles["q975", ]), max_row_deficit = an$max_row_deficit) }
    else ok_start <- ok_start && max(abs(r$comp[, , 1] / r$n - x$pi_start)) <= 1 / r$n + 1e-12
    k <- which(r$times > 800); h1 <- apply(r$comp[, , k[1:5], drop = FALSE], c(1, 2), mean) / r$n; h2 <- apply(r$comp[, , k[6:10], drop = FALSE], c(1, 2), mean) / r$n; d <- l5_tv(h1, h2)
    fl2 <- sqrt(2) * l5_floor((h1 + h2) / 2, r$n)   # expected TV between two INDEPENDENT 300-stand samples (the two half-window means share their stands, so the true noise is larger)
    DR[[length(DR) + 1L]] <- data.table(regime = rg, unit = un, zg = zg, drift_point = d[1], drift_median = median(d[-1]), drift_hi = unname(quantile(d[-1], .975)), drift_max = max(d[-1]), floor_independent_median = median(fl2[-1]))
    fl <- apply(r$flags[, k, , drop = FALSE], c(1, 3), mean) / r$n; colnames(fl) <- dimnames(r$flags)[[3]]
    FL[[length(FL) + 1L]] <- cells(fl, data.table(regime = rg, unit = un, zg = zg, flag = colnames(fl))) }
  pis[["undisturbed_simulated"]] <- NULL; use <- pis; use$undisturbed <- PIA[[un]]   # undisturbed = analytic
  for (rg in REG) { M <- use[[rg]]; colnames(M) <- ORDER; key <- function(n, v) { d <- data.table(regime = rep(rg, length(v)), unit = un, zg = zg); d[, (n) := v]; d }
    BS[[length(BS) + 1L]] <- cells(M, key("state", ORDER))
    for (gg in names(G)) { GM <- l5_gsum(M, G[[gg]]); BG[[length(BG) + 1L]] <- cells(GM, data.table(regime = rg, unit = un, zg = zg, grouping = gg, group = names(G[[gg]]))) }
    if (rg != "undisturbed") { D <- 100 * (M - use$undisturbed); ES[[length(ES) + 1L]] <- cells(D, key("state", ORDER))
      for (gg in names(G)) { GD <- 100 * (l5_gsum(M, G[[gg]]) - l5_gsum(use$undisturbed, G[[gg]])); EG[[length(EG) + 1L]] <- cells(GD, data.table(regime = rg, unit = un, zg = zg, grouping = gg, group = names(G[[gg]]))) } } }
  cat(sprintf("GDD %+.2f done\n", zg)) }
ck("files: n = 300, 2,000 draws, 1,000 y, seed 20261118, regime / unit / zg as the file name, all 2,001 rows", ok_set)
ck("composition sums to n in every draw and snapshot (all 105 runs)", ok_sum); ck("10 snapshots in the last 200 y (820 ... 1000)", ok_win)
ck("simulated runs: composition at 0 y equals the analytic start pi within 1 / n (systematic sampling)", ok_start); ck("analytic pi >= 0 and sums to 1 (all points, all 2,001 rows)", ok_an)
ck("same start in all four simulated regimes (pi_start identical to the undisturbed analytic pi)", all(vapply(UN$unit, function(un) identical(l5_read("steady", "observed", un)$pi_start, PIA[[un]]), TRUE)))
ck("tables: the state column holds the 13 state names (one row per state)", identical(unique(rbindlist(BS)$state), ORDER) && identical(unique(rbindlist(ES)$state), ORDER))
ck_t <- rbindlist(CK); fwrite(ck_t, file.path(OUT, "5_01_checks.csv")); print(ck_t[, .(check = substr(check, 1, 110), ok)]); if (!all(ck_t$ok)) stop("5_01: a check failed")
fwrite(rbindlist(BS), file.path(OUT, "5_01_steady_by_state.csv")); fwrite(rbindlist(BG), file.path(OUT, "5_01_steady_by_group.csv"))
fwrite(rbindlist(ES), file.path(OUT, "5_01_effect_by_state.csv")); fwrite(rbindlist(EG), file.path(OUT, "5_01_effect_by_group.csv"))
fwrite(rbindlist(FL), file.path(OUT, "5_01_flag_shares.csv")); fwrite(rbindlist(TD), file.path(OUT, "5_01_tail_driven.csv")); fwrite(rbindlist(DR), file.path(OUT, "5_01_window_drift.csv"))
# console summary: point estimate per regime at GDD -1 / 0 / +1, thermal groups (percent of stands); drift
g <- rbindlist(BG)[grouping == "thermal" & unit %in% c("gdd_m1.00", "gdd_0.00", "gdd_p1.00")]; g[, v := round(100 * point)]
print(dcast(g, regime + zg ~ group, value.var = "v")[order(zg, match(regime, REG))])
d <- rbindlist(DR); u <- d[regime == "undisturbed", .(unit, ud = drift_median)]; d <- merge(d, u, by = "unit"); d[, excess := drift_median - ud]
cat("\nwindow drift (TV between the means of 820-900 y and 920-1000 y), median over draws: the undisturbed run is stationary by construction (analytic start), so its drift is the noise level of a 300-stand run:\n")
cat(sprintf("  undisturbed drift %.3f - %.3f over the points (independent-sample floor %.3f - %.3f; the half-windows share their stands, so the real noise is higher)\n", min(d[regime == "undisturbed", drift_median]), max(d[regime == "undisturbed", drift_median]), min(d[regime == "undisturbed", floor_independent_median]), max(d[regime == "undisturbed", floor_independent_median])))
cat(sprintf("  drift of the disturbed regimes minus the undisturbed at the same point: median %.3f, largest %.3f (%s, %s)\n", median(d[regime != "undisturbed", excess]), max(d[regime != "undisturbed", excess]), d[regime != "undisturbed"][which.max(excess), regime], d[regime != "undisturbed"][which.max(excess), unit]))
fwrite(d[, !"ud"], file.path(OUT, "5_01_window_drift.csv"))
td <- rbindlist(TD); cat("tail-driven points (upper 2.5% limit of m_i above 1,000 y):", sum(td$tail_driven), "of", nrow(td), "; points with any tail-driven draw:", sum(td$n_tail_draws > 0), "\n")
