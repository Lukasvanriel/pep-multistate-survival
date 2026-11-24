# ==============================================================================
# 5_06_today_vs_steady.R -- Chapter 2 analysis, section 5 (Step 4), row 6: steady state vs today's forest (reads only; needs 5_00_simulate.R convergence for the regimes, and its analytic part for the undisturbed).
# Run from the project root:  Rscript R/analysis/5_06_today_vs_steady.R
#
# Question: is today's forest at the steady state of its rates? Quantity (plan Step 4 design (12) and rows 2-7 [R6.1-R6.4]): total variation distance between the steady state pi and the observed composition, per bin.
# Today's forest [R6.1, plan (12)]: the observed mix of all visits, every plot weighted once (its share of visits in each state), per quintile bin of plot mean z-GDD [R6.2] (5_00_bin_mixes.csv; bins and median GDD as old I8).
# pi [R6.2]: at each bin's median GDD, CMI = soil = 0 (Conventions), so site mismatch is part of the distance. Undisturbed = ANALYTIC (saved with the undisturbed convergence run); observed, fire_pest, harvest, heavy_to_light =
#   SIMULATED: the steady state of the convergence run of that regime and bin = mean composition over its last 200 y (805 ... 1000 y; 1,000 stands per draw; same definition as the target of row 5). Plan Step 4 design (11): "regimes
#   x all rows".
# Sampling noise of the observed composition [R6.3 C]: the expected distance of a multinomial sample of n plots (n = number of plots of the bin) from the observed mix, 0.5 sum_i sqrt(2 p_i (1 - p_i) / (pi n)), reported next to the distance
#   (no bootstrap; the observed mix is treated as fixed across draws, so the interval is the model's uncertainty only). A distance of the order of the floor cannot be told from sampling noise.
# Flow balance [R6.4 A]: residual_j = sum_i (x_i / m_i) p_ij - x_j / m_j for the observed composition x (m_i, p_ij: undisturbed analytic at the bin median GDD, per draw), share of stands per year, per state. For the analytic pi it is
#   zero (identity; a code check). CAVEAT (printed with the table): x_i / m_i is the move rate of state i only if the time in state is distributed as the stationary one (alpha != 1: not exactly); and the undisturbed m_i, p_ij say
#   nothing about the regimes.
# Uncertainty: point = row 1; median and 2.5 - 97.5 percentiles over the 2,000 draws (the simulated regimes' intervals also contain the Monte Carlo noise).
# Checks (5_06_checks.csv; stop if one fails): observed mixes sum to 1 and equal the mix the convergence runs started from; flow balance of the analytic pi is zero within 1e-12; the simulated undisturbed steady state is near the analytic
#   (reported TV).
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_06_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; G <- l5_groups(); REG <- LR_REGIMES; NR <- L5_ND + 1L; BIN <- fread(file.path(L5_SIM, "5_00_bins.csv")); MIXT <- fread(file.path(L5_SIM, "5_00_bin_mixes.csv"))
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
cells <- function(M, key) { r <- do.call(rbind, lapply(seq_len(ncol(M)), function(j) l5_qs(M[, j]))); data.table(key, as.data.table(r)) }
DS <- list(); SS <- list(); GS <- list(); FB <- list(); ok_mix <- TRUE; ok_fb <- TRUE; tvu <- list()
for (b in BIN$bin) { zg <- BIN[bin == b, zg]; npl <- BIN[bin == b, n_plots]; x <- MIXT[bin == b][match(ORDER, state), share]; names(x) <- ORDER; PI <- list()
  for (rg in REG) { f <- l5_read("convergence", rg, b); PI[[rg]] <- if (rg == "undisturbed") f$analytic$pi else l5_pi(f$res); ok_mix <- ok_mix && max(abs(f$mix - x)) < 1e-12
    if (rg == "undisturbed") { an <- f$analytic; tvu[[b]] <- data.table(bin = b, tv_sim_vs_analytic_point = l5_tv(l5_pi(f$res)[1, , drop = FALSE], an$pi[1, , drop = FALSE]), tv_sim_vs_analytic_median = median(l5_tv(l5_pi(f$res), an$pi)[-1])) } }
  ok_mix <- ok_mix && abs(sum(x) - 1) < 1e-12; flo <- l5_floor(x, npl)
  Man <- an$M; Pan <- an$P
  # flow balance residual of the observed composition (draws x 13): residual_j = sum_i (x_i / m_i) P_ij - x_j / m_j; for pi the same formula (zero)
  fbal <- function(v) { R <- matrix(NA_real_, NR, nS); for (d in seq_len(NR)) { a <- v / Man[d, ]; R[d, ] <- as.vector(a %*% matrix(Pan[d, , ], nS, nS)) - a }; R }
  ok_fb <- ok_fb && max(abs(vapply(seq_len(NR), function(d) { a <- an$pi[d, ] / Man[d, ]; max(abs(as.vector(a %*% matrix(Pan[d, , ], nS, nS)) - a)) }, 0))) < 1e-12
  R <- fbal(x); FB[[length(FB) + 1L]] <- cells(R, data.table(bin = b, zg = zg, state = ORDER))[, `:=`(observed = x, sum_positive_median = median(rowSums(pmax(R, 0))[-1]))]
  for (rg in REG) { M <- PI[[rg]]; tv <- l5_tv(M, matrix(x, NR, nS, byrow = TRUE)); q <- l5_qs(tv)
    DS[[length(DS) + 1L]] <- data.table(regime = rg, bin = b, zg = zg, n_plots = npl, as.data.table(as.list(q)), floor_observed_sampling = unname(flo))
    SS[[length(SS) + 1L]] <- cells(M, data.table(regime = rg, bin = b, zg = zg, state = ORDER))[, observed := x]
    for (gg in names(G)) { GM <- l5_gsum(M, G[[gg]]); GS[[length(GS) + 1L]] <- cells(GM, data.table(regime = rg, bin = b, zg = zg, grouping = gg, group = names(G[[gg]])))[, observed := vapply(G[[gg]], function(s) sum(x[s]), 0)] } } }
ck("observed mixes sum to 1 and equal the mix each convergence run started from (5 bins x 5 regimes)", ok_mix); ck("flow balance of the analytic pi is zero within 1e-12 (all bins, 2,001 rows)", ok_fb)
ck_t <- rbindlist(CK); fwrite(ck_t, file.path(OUT, "5_06_checks.csv")); print(ck_t[, .(check = substr(check, 1, 130), ok)]); if (!all(ck_t$ok)) stop("5_06: a check failed")
DS <- rbindlist(DS); fwrite(DS, file.path(OUT, "5_06_distance.csv")); fwrite(rbindlist(SS), file.path(OUT, "5_06_steady_vs_observed_by_state.csv")); fwrite(rbindlist(GS), file.path(OUT, "5_06_steady_vs_observed_by_group.csv")); fwrite(rbindlist(FB), file.path(OUT, "5_06_flow_balance.csv"))
cat("\ndistance between the steady state and today's forest (total variation; point | median [2.5%, 97.5%]), with the sampling floor of the observed mix\n")
print(DS[, .(regime, bin, zg = round(zg, 2), point = round(point, 3), median = round(median, 3), lo = round(lo, 3), hi = round(hi, 3), floor = round(floor_observed_sampling, 3))][order(bin, regime)])
tu <- rbindlist(tvu); cat("\nsimulated undisturbed steady state vs analytic (TV, 1,000 stands per draw; median over draws): ", paste(sprintf("%s %.3f", tu$bin, tu$tv_sim_vs_analytic_median), collapse = ", "), "\n")
fb <- rbindlist(FB); cat("\nflow balance residual of today's forest (undisturbed m_i, p_ij; share of stands per year x 1000, median over draws), largest |residual| per bin:\n"); print(fb[, .(state = state[which.max(abs(median))], residual_x1000 = round(1000 * median[which.max(abs(median))], 2), sum_positive_x1000 = round(1000 * sum_positive_median[1], 2)), by = bin])
cat("CAVEAT: the residual is exact only if the time in state follows the stationary distribution (alpha != 1: x_i / m_i is then not the move rate); regime effects are not in it.\n")
