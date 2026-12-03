# ==============================================================================
# 5_07_analytic_vs_simulated.R -- Chapter 2 analysis, section 5 (Step 4), row 7: analytic vs simulated steady state (undisturbed) (reads only; needs 5_00_simulate.R steady; the old-I8 comparison also needs 5_00_bins.csv).
# Run from the project root:  Rscript R/analysis/5_07_analytic_vs_simulated.R
#
# Question: is the simulation right? Design (3): the 1-y step is accepted only if the simulated undisturbed steady state equals the analytic one within Monte Carlo error at the checked GDD points; otherwise all of Step 4 is rerun at 0.5 y.
# Points [R7.1]: all 21 GDD points; run [R7.4]: the undisturbed steady-state run of row 1 (1,000 y, 300 stands per draw, start at the analytic pi with times in state 0; simulated steady state = mean of the snapshots in 820 ... 1000 y).
# Comparison [R7.2 B]: per state and point, the mean over the 2,000 draws of (simulated pi - analytic pi), z = mean / its Monte Carlo SE (SE = sd over the draws of the paired difference / sqrt(2,000)); ALL draws included, the worst draws
#   reported [R7.3 A]. PASS RULE (Lukas 25 Nov, replaces the z rule of 24 Nov: max |z| < 4 failed, max |z| 15.75 at a bias of 0.03 pp, because with 2,000 draws the z test flags any bias; set after seeing the results): max |mean bias of pi| < 0.5 percentage points over the 273 cells (13 states x 21 points); z, the relative bias and every cell with |z| > 3 or |bias| > 0.25 pp are still reported. The rule is applied to pi only; group shares (thermal,
#   tolerance), m_i and p_ij are compared the same way and REPORTED (cells with |z| > 3 listed), because (i) m_i from completed stays in a 200-y window is biased by construction (the 1-y step places a move at the end of its step: about
#   +0.5 y; the window cuts the longest stays), (ii) p_ij is only defined for states with moves in the window.
# Also saved: total variation distance of every draw's simulated pi from the analytic pi (distribution and worst 10 draws per point), and the 1-y step artefact in m_i (median over draws of simulated - analytic, per state).
# Checks of the analytic part [R7.5 B] (5_07_analytic_checks.csv): identities at all points and 2,001 rows (pi >= 0, sum pi = 1, nu P = nu, flow balance sum_i (pi_i / m_i) p_ij = pi_j / m_j); toy models with a closed form (two states:
#   pi = m / sum m; three states with nu = (1/2, 1/4, 1/4)); old I8 (R/25_I8_equilibrium_gradient.R; figures/I/I8_equilibrium_gradient.csv: 1,000-y, 1-y propagation of the point estimates) at the five bin medians of GDD, CMI and soil
#   (point estimate; REPORTED: expected differences are the 1,000-y truncation and the 1-y step).
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_07_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; G <- l5_groups(); UN <- l5_units(); NR <- L5_ND + 1L; DR <- 2:NR; NU <- nrow(UN)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
zt <- function(D) { mu <- colMeans(D, na.rm = TRUE); se <- apply(D, 2, sd, na.rm = TRUE) / sqrt(colSums(!is.na(D))); list(mean = mu, se = se, z = ifelse(se > 0, mu / se, 0)) }
PS <- list(); GS <- list(); MS <- list(); PJ <- list(); WD <- list(); TV <- list()
for (u in seq_len(NU)) { un <- UN$unit[u]; zg <- UN$zg[u]; x <- l5_read("steady", "undisturbed", un); r <- x$res; an <- x$analytic; sim <- l5_pi(r); D <- sim - an$pi   # draws x 13
  z <- zt(D[DR, , drop = FALSE]); PS[[u]] <- data.table(unit = un, zg = zg, state = ORDER, analytic_median = apply(an$pi[DR, ], 2, median), mean_bias = z$mean, mc_se = z$se, z = z$z, bias_point_row = D[1, ])
  for (gg in names(G)) { Dg <- l5_gsum(sim, G[[gg]]) - l5_gsum(an$pi, G[[gg]]); zz <- zt(Dg[DR, , drop = FALSE]); GS[[length(GS) + 1L]] <- data.table(unit = un, zg = zg, grouping = gg, group = names(G[[gg]]), mean_bias = zz$mean, mc_se = zz$se, z = zz$z) }
  ns <- r$nstay; ms <- ifelse(ns > 0, r$sumlen / pmax(ns, 1), NA_real_); Dm <- ms - an$M; zm <- zt(Dm[DR, , drop = FALSE]); MS[[u]] <- data.table(unit = un, zg = zg, state = ORDER, analytic_m_median = apply(an$M[DR, ], 2, median), mean_diff = zm$mean, median_diff = apply(Dm[DR, , drop = FALSE], 2, median, na.rm = TRUE), mc_se = zm$se, z = zm$z, share_draws_without_stays = colMeans(ns[DR, ] == 0))
  nmv <- apply(r$moves, c(1, 2), sum); Ps <- sweep(r$moves, c(1, 2), pmax(nmv, 1), "/"); Ps[rep(nmv == 0, nS)] <- NA_real_
  for (i in seq_len(nS)) for (j in which(apply(an$P[, i, ], 2, max) > 0)) { Dp <- Ps[, i, j] - an$P[, i, j]; zp <- zt(matrix(Dp[DR], ncol = 1)); PJ[[length(PJ) + 1L]] <- data.table(unit = un, zg = zg, from = ORDER[i], to = ORDER[j], analytic_median = median(an$P[DR, i, j]), mean_diff = zp$mean, mc_se = zp$se, z = zp$z) }
  tv <- l5_tv(sim, an$pi); TV[[u]] <- data.table(unit = un, zg = zg, tv_point = tv[1], tv_median = median(tv[DR]), tv_hi = unname(quantile(tv[DR], .975)), tv_max = max(tv[DR]), floor_independent_median = median(l5_floor(an$pi[DR, ], r$n)))
  w <- order(tv[DR], decreasing = TRUE)[1:10] + 1L; WD[[u]] <- data.table(unit = un, zg = zg, draw_row = w, tv = tv[w], tail_driven = an$tail_draws[w], max_m_analytic = apply(an$M[w, ], 1, max)); cat(sprintf("GDD %+.2f done\n", zg)) }
PS <- rbindlist(PS); GS <- rbindlist(GS); MS <- rbindlist(MS); PJ <- rbindlist(PJ); TV <- rbindlist(TV); WD <- rbindlist(WD)
maxz <- max(abs(PS$z)); maxb <- 100 * max(abs(PS$mean_bias)); pass <- maxb < 0.5   # rule of 25 Nov: max |bias| < 0.5 pp (z reported only)
ck("pi: all 13 states x 21 points x 2,000 draws compared (273 cells)", nrow(PS) == 273L)
# ---- analytic-part checks (R7.5 B) ---------------------------------------------------------------------------------------------------------------------------------------------------------------
ida <- list(); for (u in seq_len(NU)) { an <- l5_analytic(UN$unit[u]); P <- an$P; M <- an$M; pi <- an$pi
  fb <- 0; for (i in seq_len(NR)) { a <- pi[i, ] / M[i, ]; lhs <- as.vector(a %*% matrix(P[i, , ], nS, nS)); fb <- max(fb, max(abs(lhs - a))) }
  ida[[u]] <- data.table(unit = UN$unit[u], pi_min = min(pi), sum_dev = max(abs(rowSums(pi) - 1)), nuP_residual = an$max_residual, flow_balance = fb, row_deficit = an$max_row_deficit) }
ida <- rbindlist(ida); ck("identities (all points, 2,001 rows): pi >= 0, sum pi = 1 within 1e-12, nu P = nu within 1e-9, flow balance within 1e-9", all(ida$pi_min >= 0) && max(ida$sum_dev) < 1e-12 && max(ida$nuP_residual) < 1e-9 && max(ida$flow_balance) < 1e-9, sprintf("flow balance max %.1e", max(ida$flow_balance)))
piof <- function(P, m) { n <- nrow(P); A <- t(P) - diag(n); A[n, ] <- 1; v <- solve(A, c(rep(0, n - 1L), 1)); list(nu = v, pi = v * m / sum(v * m)) }
t2 <- piof(matrix(c(0, 1, 1, 0), 2), c(10, 250)); ck("toy, two states (P = [[0, 1], [1, 0]], m = 10, 250): pi = m / sum m", max(abs(t2$pi - c(10, 250) / 260)) < 1e-12 && max(abs(t2$nu - c(.5, .5))) < 1e-12)
t3 <- piof(matrix(c(0, .5, .5, 1, 0, 0, 1, 0, 0), 3, byrow = TRUE), c(20, 50, 100)); ck("toy, three states (nu = (1/2, 1/4, 1/4), m = 20, 50, 100): pi = nu m / sum nu m", max(abs(t3$nu - c(.5, .25, .25))) < 1e-12 && max(abs(t3$pi - c(.5 * 20, .25 * 50, .25 * 100) / 47.5)) < 1e-12)
I8 <- NULL; bf <- file.path(L5_SIM, "5_00_bins.csv"); i8f <- file.path(FIT_DIR, "..", "figures", "I", "I8_equilibrium_gradient.csv")
if (file.exists(bf) && file.exists(i8f)) { B <- fread(bf); old <- fread(i8f); m <- load_model(n_draw = 2000L, seed = 20261118L, alpha_nonpos = "redraw")
  I8 <- rbindlist(lapply(seq_len(nrow(B)), function(k) { a <- lr_analytic(m, B$zg[k], B$zc_median[k], B$zs_median[k], rows = 1L, cores = 1L); o <- old[bin == B$bin[k]][match(ORDER, state), model]
    data.table(bin = B$bin[k], zg = B$zg[k], zc = B$zc_median[k], zs = B$zs_median[k], tv_new_vs_I8 = 0.5 * sum(abs(a$pi[1, ] - o)), max_abs_diff = max(abs(a$pi[1, ] - o)), state_max = ORDER[which.max(abs(a$pi[1, ] - o))]) })) }
fwrite(rbindlist(CK), file.path(OUT, "5_07_analytic_checks.csv")); fwrite(ida, file.path(OUT, "5_07_identities.csv")); if (!is.null(I8)) fwrite(I8, file.path(OUT, "5_07_vs_old_I8.csv"))
fwrite(PS, file.path(OUT, "5_07_pi_by_state.csv")); fwrite(GS, file.path(OUT, "5_07_pi_by_group.csv")); fwrite(MS, file.path(OUT, "5_07_m_by_state.csv")); fwrite(PJ, file.path(OUT, "5_07_pij.csv")); fwrite(TV, file.path(OUT, "5_07_tv_by_point.csv")); fwrite(WD, file.path(OUT, "5_07_worst_draws.csv"))
ck_t <- rbindlist(CK); print(ck_t[, .(check = substr(check, 1, 130), ok)]); if (!all(ck_t$ok)) stop("5_07: an analytic-part check failed")
cat(sprintf("\n=== PASS RULE (pi, 273 cells; 25 Nov): max |bias| = %.3f pp (limit 0.5) -> %s; cells with |bias| > 0.25 pp: %d; for information: max |z| = %.2f ===\n", maxb, if (pass) "PASS" else "FAIL: rerun all of Step 4 at 0.5 y (design (3))", sum(100 * abs(PS$mean_bias) > 0.25), maxz))
cat("cells with |z| > 3:", sum(abs(PS$z) > 3), "of", nrow(PS), "(expected by chance about 0.7); mean bias per state and point: median |bias|", sprintf("%.4f", median(abs(PS$mean_bias))), ", largest", sprintf("%.4f", max(abs(PS$mean_bias))), "; MC SE median", sprintf("%.4f\n", median(PS$mc_se)))
print(PS[abs(z) > 3][order(-abs(z)), .(unit, state, mean_bias = round(mean_bias, 5), mc_se = round(mc_se, 5), z = round(z, 2))][1:min(.N, 20)])
cat("\ngroups (reported): cells with |z| > 3:", sum(abs(GS$z) > 3), "of", nrow(GS), "; largest |z|", sprintf("%.2f", max(abs(GS$z))), "\n")
cat("m_i (reported): median over states and points of (simulated - analytic) stay, years:", sprintf("%.2f", median(MS$median_diff, na.rm = TRUE)), "; states with |median diff| > 5 y:", MS[abs(median_diff) > 5, .N], "cells\n")
cat("p_ij (reported): cells with |z| > 3:", sum(abs(PJ$z) > 3, na.rm = TRUE), "of", sum(!is.na(PJ$z)), "; largest |z|", sprintf("%.2f", max(abs(PJ$z), na.rm = TRUE)), "\n")
cat("TV distance of a draw's simulated pi from the analytic pi: median over points of the median", sprintf("%.3f", median(TV$tv_median)), "; worst draw", sprintf("%.3f", max(TV$tv_max)), "(expected floor for 300 stands, one snapshot, median", sprintf("%.3f)\n", median(TV$floor_independent_median)))
cat("\nanalytic identities: max flow-balance residual", sprintf("%.1e", max(ida$flow_balance)), "; max |nu P - nu|", sprintf("%.1e", max(ida$nuP_residual)), "; max row deficit (before renormalising)", sprintf("%.1e\n", max(ida$row_deficit)))
if (!is.null(I8)) { cat("\nold I8 vs analytic at the bin medians (point estimate, REPORTED):\n"); print(I8[, .(bin, zg = round(zg, 2), tv = round(tv_new_vs_I8, 4), max_abs_diff = round(max_abs_diff, 4), state = state_max)]) }
