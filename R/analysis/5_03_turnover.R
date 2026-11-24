# ==============================================================================
# 5_03_turnover.R -- Chapter 2 analysis, section 5 (Step 4), row 3: system turnover, sum_i pi_i m_i (reads only; needs 5_00_simulate.R steady).
# Run from the project root:  Rscript R/analysis/5_03_turnover.R
#
# Question: how fast are the dynamics along the gradient? Quantity (plan formula [R3.2]): turnover T = sum_i pi_i m_i, in years: the mean stay of the state a stand-year sits in (time-weighted, so long stays dominate).
# Undisturbed (regime "undisturbed", ANALYTIC): pi from row 1, m_i = full-stay mean time of Step 2 (reference stand at each GDD point). Regimes (observed, fire_pest, harvest, heavy_to_light; SIMULATED, steady runs as row 1):
#   [R3.1 both] A = sum_i pi_i m_i^sim with pi_i the simulated steady-state share and m_i^sim = mean length of the COMPLETED stays of state i recorded in the last 200 y (entry to the next move; stays still running at the end
#   of the run are not recorded, so long stays are under-represented); B = sum_i pi_i m_i^undisturbed (analytic) weighted by the regime's own pi (composition effect only); pace effect = A - B.
# Discretisation baseline (added here, not in the plan; it is labelled "undisturbed_simulated"): the 1-y step places a move at the END of its step, so a recorded stay is on average h / 2 = 0.5 y longer than the continuous-time
#   stay, and the 200-y window shortens the slowest stays; both show in A even without disturbance. The undisturbed run is therefore also read as A ("undisturbed_simulated"), and `pace_effect_net` = (A - B) of the regime minus
#   (A - B) of the undisturbed simulated run, paired per draw (same draws and random numbers). Use the net value for statements about the pace effect of a regime.
# Rule for states without completed stays in the window (rare: mean pi mass 0.0001 per draw, reported in 5_03_cells_without_stays.csv): they contribute 0 to A.
# Thermal groups [R3.3]: the contribution of each group is sum over its states of pi_i m_i (additive: the four contributions sum to the total).
# Contrasts: A of the regime minus the undisturbed analytic T (includes the discretisation baseline: "effect_total_vs_analytic") and minus A of the undisturbed simulated run (like for like: "effect_total_vs_simulated_undisturbed");
#   B minus the undisturbed T = composition effect ("effect_composition").
# Uncertainty: point = row 1; median and 2.5 - 97.5 percentiles over the 2,000 draws (simulated regimes: contain the Monte Carlo noise of 300 stands).
# Checks (5_03_checks.csv; stop if one fails): moves out of a state = completed stays (every run); mean stay >= h; group contributions sum to the total; analytic undisturbed turnover recomputed from the saved m_i and pi.
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_03_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; GT <- l5_groups()$thermal; UN <- l5_units(); NR <- L5_ND + 1L; SIMR <- LR_REGIMES
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
cells <- function(M, key) { r <- do.call(rbind, lapply(seq_len(ncol(M)), function(j) l5_qs(M[, j]))); data.table(key, as.data.table(r)) }
TT <- list(); TG <- list(); NW <- list(); ok_mv <- TRUE; ok_h <- TRUE; ok_g <- TRUE; ok_an <- TRUE
mk <- function(measure, regime, un, zg, M, grp = NULL) { if (is.null(grp)) { v <- as.matrix(M); colnames(v) <- "total"; cells(v, data.table(measure = measure, regime = regime, unit = un, zg = zg, part = "total")) } else { v <- vapply(GT, function(s) rowSums(M[, s, drop = FALSE]), numeric(nrow(M))); cells(v, data.table(measure = measure, regime = regime, unit = un, zg = zg, part = names(GT))) } }
for (u in seq_len(nrow(UN))) { un <- UN$unit[u]; zg <- UN$zg[u]; an <- l5_analytic(un); Man <- an$M; Pan <- an$pi
  C_an <- Pan * Man; ok_an <- ok_an && max(abs(rowSums(C_an) - rowSums(an$nu * Man^2) / rowSums(an$nu * Man))) < 1e-8 * max(rowSums(C_an))   # sum pi m = sum nu m^2 / sum nu m
  T_an <- rowSums(C_an); TT[[length(TT) + 1L]] <- mk("turnover", "undisturbed", un, zg, T_an); TG[[length(TG) + 1L]] <- mk("turnover", "undisturbed", un, zg, C_an, TRUE)
  ok_g <- ok_g && max(abs(vapply(GT, function(s) rowSums(C_an[, s, drop = FALSE]), numeric(NR)) %*% rep(1, 4) - T_an)) < 1e-9 * max(T_an)
  pace0 <- NULL; A0 <- NULL
  for (rg in c("undisturbed", setdiff(SIMR, "undisturbed"))) { r <- l5_read("steady", rg, un)$res; pi <- l5_pi(r); ns <- r$nstay; ms <- ifelse(ns > 0, r$sumlen / pmax(ns, 1), 0)
    ok_mv <- ok_mv && all(apply(r$moves, c(1, 2), sum) == ns); ok_h <- ok_h && all(ms[ns > 0] >= 1 - 1e-9)
    CA <- pi * ms; CB <- pi * Man; A <- rowSums(CA); B <- rowSums(CB); name <- if (rg == "undisturbed") "undisturbed_simulated" else rg
    NW[[length(NW) + 1L]] <- data.table(regime = name, unit = un, zg = zg, n_cells = sum(pi[-1, ] > 0 & ns[-1, ] == 0), pi_mass_mean_per_draw = mean(rowSums(pi[-1, ] * (ns[-1, ] == 0))), pi_mass_max_per_draw = max(rowSums(pi[-1, ] * (ns[-1, ] == 0))))
    if (rg == "undisturbed") { A0 <- A; pace0 <- A - B }
    TT[[length(TT) + 1L]] <- mk("turnover_sim", name, un, zg, A); TG[[length(TG) + 1L]] <- mk("turnover_sim", name, un, zg, CA, TRUE)
    TT[[length(TT) + 1L]] <- mk("turnover_composition", name, un, zg, B); TG[[length(TG) + 1L]] <- mk("turnover_composition", name, un, zg, CB, TRUE)
    TT[[length(TT) + 1L]] <- mk("pace_effect", name, un, zg, A - B); TG[[length(TG) + 1L]] <- mk("pace_effect", name, un, zg, CA - CB, TRUE)
    if (rg != "undisturbed") { TT[[length(TT) + 1L]] <- mk("pace_effect_net", name, un, zg, (A - B) - pace0); TT[[length(TT) + 1L]] <- mk("effect_composition", name, un, zg, B - T_an)
      TT[[length(TT) + 1L]] <- mk("effect_total_vs_analytic", name, un, zg, A - T_an); TT[[length(TT) + 1L]] <- mk("effect_total_vs_simulated_undisturbed", name, un, zg, A - A0)
      TG[[length(TG) + 1L]] <- mk("effect_composition", name, un, zg, CB - C_an, TRUE) } }
  cat(sprintf("GDD %+.2f done\n", zg)) }
ck("moves out of a state = completed stays, all draws, states, regimes, points", ok_mv); ck("mean completed stay >= h = 1 y wherever a stay was recorded", ok_h)
ck("analytic: group contributions sum to the total; sum pi m = sum nu m^2 / sum nu m", ok_g && ok_an)
ck("grid: 21 points and 2,001 rows", nrow(UN) == 21L)
ck_t <- rbindlist(CK); fwrite(ck_t, file.path(OUT, "5_03_checks.csv")); print(ck_t[, .(check = substr(check, 1, 120), ok)]); if (!all(ck_t$ok)) stop("5_03: a check failed")
TT <- rbindlist(TT); TG <- rbindlist(TG); fwrite(TT, file.path(OUT, "5_03_turnover.csv")); fwrite(TG, file.path(OUT, "5_03_turnover_by_group.csv")); fwrite(rbindlist(NW), file.path(OUT, "5_03_cells_without_stays.csv"))
nw <- rbindlist(NW); cat("\nstates without a completed stay in the window: pi mass per draw, largest over regimes and points:", sprintf("%.4f", max(nw$pi_mass_max_per_draw)), "(mean at worst point", sprintf("%.5f)", max(nw$pi_mass_mean_per_draw)), "\n")
x <- TT[unit %in% c("gdd_m1.00", "gdd_0.00", "gdd_p1.00") & part == "total" & measure %in% c("turnover", "turnover_sim", "turnover_composition", "pace_effect_net"), .(measure, regime, zg, median = round(median, 1))]
cat("\nturnover (years), median over draws, GDD -1 / 0 / +1:\n"); print(dcast(x, regime + zg ~ measure, value.var = "median")[order(zg, regime)])
