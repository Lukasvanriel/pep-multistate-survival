# ==============================================================================
# 5_04_entropy.R -- Chapter 2 analysis, section 5 (Step 4), row 4: system entropy, sum_i pi_i H_i (reads only; needs 5_00_simulate.R steady).
# Run from the project root:  Rscript R/analysis/5_04_entropy.R
#
# Question: where are the dynamics most uncertain? Quantity (plan formula): S = sum_i pi_i H_i (nats), H_i = entropy of the destination shares p_ij of the moves out of state i, natural log, over the kept exits, no
#   renormalisation of the Step 2 definition (3_05); K_i = number of exits, H_i / ln K_i as extra columns of the state table.
# Undisturbed (regime "undisturbed", ANALYTIC): pi from row 1, p_ij from Step 2 row 4 as saved with the undisturbed run (rows renormalised by < 1e-8, Step 4 design (10); the raw values are not stored here).
# Regimes (SIMULATED, as row 1): [R4.1 both] A = sum_i pi_i H_i^sim, H_i^sim = plug-in entropy of the simulated moves i -> j recorded in the last 200 y (p_ij = moves_ij / moves_i.); B = sum_i pi_i H_i^undisturbed
#   (analytic) weighted by the regime's pi (composition effect only); pace-type difference A - B = "direction effect" (change in the destination mix of the states).
# Few moves [R4.2, read as masking]: H_i^sim is masked (NA) in a draw where state i has fewer than 100 recorded moves in the window; move counts are reported (5_04_moves_by_state.csv). For the system sum A the masked states are LEFT OUT
#   (partial sum over the unmasked states, not renormalised) and the pi mass of the masked states is reported next to it (`masked_pi`; masked_pi = 0 means the sum is complete). B uses the analytic H for every state, so it has no mask.
#   Plug-in entropy is biased LOW with few moves; the undisturbed run is read the same way ("undisturbed_simulated", like-for-like baseline: simulated minus analytic is the sampling bias of the plug-in at that move count), and
#   `direction_effect_net` = (A - B) of the regime minus (A - B) of the undisturbed simulated run, paired per draw.
# Groups: contribution of each thermal group (sum over its states of pi_i H_i; additive in the analytic and in A where nothing is masked).
# Uncertainty: point = row 1; median and 2.5 - 97.5 percentiles over the 2,000 draws (simulated regimes: contain the Monte Carlo noise).
# Checks (5_04_checks.csv; stop if one fails): analytic H_i at GDD 0 equals Step 2 row 5 (3_05_entropy_by_state.csv, point; the Step 2 value is from the raw p, difference < 1e-6); H_i >= 0 and <= ln K_i;
#   moves from a state sum to the number of completed stays; the undisturbed simulated plug-in entropy is not above the analytic one by more than its Monte Carlo SE (reported).
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_04_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; GT <- l5_groups()$thermal; UN <- l5_units(); NR <- L5_ND + 1L; MINMOVES <- 100L
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
cells <- function(M, key) { r <- do.call(rbind, lapply(seq_len(ncol(M)), function(j) l5_qs(M[, j]))); data.table(key, as.data.table(r)) }
ent <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
Hmat <- function(P) { H <- matrix(NA_real_, dim(P)[1], nS); for (i in seq_len(nS)) H[, i] <- apply(P[, i, , drop = FALSE], 1, function(v) ent(v)); H }   # P draws x from x to
mk <- function(measure, regime, un, zg, M, grp = FALSE) { if (!grp) { v <- matrix(M, ncol = 1); colnames(v) <- "total"; cells(v, data.table(measure = measure, regime = regime, unit = un, zg = zg, part = "total")) } else { v <- vapply(GT, function(s) rowSums(M[, s, drop = FALSE]), numeric(nrow(M))); cells(v, data.table(measure = measure, regime = regime, unit = un, zg = zg, part = names(GT))) } }
TT <- list(); TG <- list(); TS <- list(); MV <- list(); ok_rng <- TRUE; ok_mv <- TRUE; bias <- list()
for (u in seq_len(nrow(UN))) { un <- UN$unit[u]; zg <- UN$zg[u]; an <- l5_analytic(un); Pan <- an$P; Han <- Hmat(Pan); Kan <- vapply(seq_len(nS), function(i) sum(apply(Pan[, i, ], 2, max) > 0), 1L); Pi <- an$pi
  if (abs(zg) < 1e-9) { s2 <- fread(file.path(LR_DIR, "..", "3_one_stay", "3_05_entropy_by_state.csv")); ck("analytic H_i at GDD 0 (point) equals Step 2 row 5 (3_05_entropy_by_state.csv), number of exits equal", max(abs(Han[1, match(s2$origin, ORDER)] - s2$H_point)) < 1e-6 && all(Kan[match(s2$origin, ORDER)] == s2$n_exits), max(abs(Han[1, match(s2$origin, ORDER)] - s2$H_point))) }
  ok_rng <- ok_rng && all(Han >= -1e-12, na.rm = TRUE) && all(sweep(Han, 2, log(pmax(Kan, 1)), "-") <= 1e-9, na.rm = TRUE)
  C_an <- Pi * Han; S_an <- rowSums(C_an, na.rm = TRUE); TT[[length(TT) + 1L]] <- mk("entropy", "undisturbed", un, zg, S_an); TG[[length(TG) + 1L]] <- mk("entropy", "undisturbed", un, zg, C_an, TRUE)
  TS[[length(TS) + 1L]] <- cells(Han, data.table(regime = "undisturbed", unit = un, zg = zg, state = ORDER, n_exits = Kan, H_over_lnK_point = Han[1, ] / log(pmax(Kan, 1))))
  dir0 <- NULL
  for (rg in c("undisturbed", setdiff(LR_REGIMES, "undisturbed"))) { r <- l5_read("steady", rg, un)$res; pi <- l5_pi(r); mv <- r$moves; nmv <- apply(mv, c(1, 2), sum); ok_mv <- ok_mv && all(nmv == r$nstay)
    Psim <- sweep(mv, c(1, 2), pmax(nmv, 1), "/"); Hs <- Hmat(Psim); msk <- nmv < MINMOVES; Hs[msk] <- NA; name <- if (rg == "undisturbed") "undisturbed_simulated" else rg
    CA <- pi * Hs; CA[msk] <- 0; A <- rowSums(CA); masked_pi <- rowSums(pi * msk); CB <- pi * Han; B <- rowSums(CB)
    MV[[length(MV) + 1L]] <- cells(nmv, data.table(regime = name, unit = un, zg = zg, state = ORDER))[, `:=`(share_draws_masked = colMeans(msk[-1, , drop = FALSE]))]
    TS[[length(TS) + 1L]] <- cells(Hs, data.table(regime = name, unit = un, zg = zg, state = ORDER, n_exits = Kan, H_over_lnK_point = Hs[1, ] / log(pmax(Kan, 1))))
    if (rg == "undisturbed") { dir0 <- A - B; bias[[un]] <- data.table(unit = un, zg = zg, mean_diff = mean((A - S_an)[-1] + masked_pi[-1] * 0), mc_se = sd((A - S_an)[-1]) / sqrt(L5_ND), mean_masked_pi = mean(masked_pi[-1])) }
    TT[[length(TT) + 1L]] <- mk("entropy_sim", name, un, zg, A); TT[[length(TT) + 1L]] <- mk("masked_pi", name, un, zg, masked_pi); TG[[length(TG) + 1L]] <- mk("entropy_sim", name, un, zg, CA, TRUE)
    TT[[length(TT) + 1L]] <- mk("entropy_composition", name, un, zg, B); TG[[length(TG) + 1L]] <- mk("entropy_composition", name, un, zg, CB, TRUE); TT[[length(TT) + 1L]] <- mk("direction_effect", name, un, zg, A - B)
    if (rg != "undisturbed") { TT[[length(TT) + 1L]] <- mk("direction_effect_net", name, un, zg, (A - B) - dir0); TT[[length(TT) + 1L]] <- mk("effect_composition", name, un, zg, B - S_an); TG[[length(TG) + 1L]] <- mk("effect_composition", name, un, zg, CB - C_an, TRUE) } }
  cat(sprintf("GDD %+.2f done\n", zg)) }
ck("analytic H_i in [0, ln K_i] (all draws, points)", ok_rng); ck("moves out of a state = completed stays (all runs)", ok_mv)
bi <- rbindlist(bias); cat("\nundisturbed simulated plug-in entropy minus analytic (partial sum when states are masked), mean over draws:", sprintf("%.4f to %.4f", min(bi$mean_diff), max(bi$mean_diff)), "; Monte Carlo SE of that mean up to", sprintf("%.4f", max(bi$mc_se)), "; masked pi mass per draw up to", sprintf("%.3f\n", max(bi$mean_masked_pi)))
ck_t <- rbindlist(CK); fwrite(ck_t, file.path(OUT, "5_04_checks.csv")); print(ck_t[, .(check = substr(check, 1, 120), ok)]); if (!all(ck_t$ok)) stop("5_04: a check failed")
fwrite(rbindlist(TT), file.path(OUT, "5_04_entropy.csv")); fwrite(rbindlist(TG), file.path(OUT, "5_04_entropy_by_group.csv")); fwrite(rbindlist(TS), file.path(OUT, "5_04_entropy_by_state.csv")); fwrite(rbindlist(MV), file.path(OUT, "5_04_moves_by_state.csv")); fwrite(bi, file.path(OUT, "5_04_plugin_bias_undisturbed.csv"))
x <- rbindlist(TT)[unit %in% c("gdd_m1.00", "gdd_0.00", "gdd_p1.00") & measure %in% c("entropy", "entropy_sim", "entropy_composition", "masked_pi"), .(measure, regime, zg, median = round(median, 3))]
cat("\nsystem entropy (nats), median over draws, GDD -1 / 0 / +1:\n"); print(dcast(x, regime + zg ~ measure, value.var = "median")[order(zg, regime)])
