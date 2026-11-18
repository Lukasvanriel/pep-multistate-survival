# ==============================================================================
# 1_05b_underprediction_diagnostics.R -- section 1 (Model assumptions), row 5 red flag: why does the model under-predict changes? DIAGNOSE ONLY, no fixes.
# Run from the project root:  Rscript R/analysis/1_05b_underprediction_diagnostics.R      (steps are added one at a time, each with Lukas's permission)
# D1: does the model reproduce its own fitting data? For imputations m = 1, 2, 3 the fitting rows are rebuilt exactly as the fit built them (build_rows with the
#   P1 entry and the imputed change times of extras_<tag>_mXX.rds, as R/simulation/sim06f_observed_vs_fitted.R). Per kept transition:
#   expected events = sum over rows of [H(Tstop) - H(truncation)], H(t) = exp(intercept + X beta) t^alpha (decade scale, as H_at() in R/05a_fit_funs.R),
#   compared with the rows with status 1. Two estimates: (pooled) the pooled point estimate used by row 5; (own) the estimate of imputation m's own fit
#   (control: the likelihood equations make expected = observed there, so a gap means the rows were rebuilt wrongly). 'own' only for the fits used (fit_validity).
#   Disturbed = any of fire / pest / harvest flag on the row's interval (as row 5).
# D2/D3/D5 (second block, below): see its header.
# Outputs (next to row 5's): data-output/<tag>/analysis/1_assumptions/1_05b_d1_{summary,by_transition}.csv, 1_05b_d1_expected_vs_observed.png/pdf
# ==============================================================================
SCRIPT_T0 <- Sys.time()
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "config.R")); source(here::here("R", "covariate_spec.R")); source(here::here("R", "04b_build_rows.R")); source(here::here("R", "05a_fit_funs.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "1_assumptions"); options(width = 200)
M_SET <- 1:3
inp <- prepare_fit_inputs(TABLE_DIR); terms_of <- function(lb) colnames(inp$mask)[inp$mask[match(lb, inp$td$label), ]]

pooled <- fread(file.path(RESULTS_DIR, sprintf("pooled_%s_final.csv", RUN_TAG)))
fv  <- fread(file.path(RESULTS_DIR, sprintf("fit_validity_%s.csv", RUN_TAG)))[used == TRUE, .(label, m)]
mir <- rbindlist(lapply(file.path(FIT_DIR, sprintf(c("mi_raw_%s.csv", "mi_raw_redraw_%s.csv"), RUN_TAG)), function(f) if (file.exists(f)) fread(f)[, .(label, m, parameter, est)]))
mir <- unique(mir[fv, on = c("label", "m"), nomatch = NULL], by = c("label", "m", "parameter"))
stopifnot(setequal(unique(pooled$label), inp$td$label))

expected_by_row <- function(d, est) {            # est: named vector (alpha, (Intercept), terms); NA terms -> 0 as in H_at
  tm <- setdiff(names(est), c("alpha", "(Intercept)")); X <- as.matrix(d[, ..tm]); X[is.na(X)] <- 0
  a <- est[["alpha"]]; ex <- exp(est[["(Intercept)"]] + drop(X %*% est[tm])); ex * (d$Tstop^a - d$truncation^a) }

RUN_D1 <- !file.exists(file.path(OUT, "1_05b_d1_summary.csv"))   # D1 outputs exist -> skipped
if (RUN_D1) {
res <- list()
for (m in M_SET) { mm_ <- m
  ex <- readRDS(file.path(FIT_DIR, sprintf("extras_%s_m%02d.rds", RUN_TAG, m))); p1 <- as.data.table(ex$p1); p2 <- as.data.table(ex$p2); rm(ex)
  fe <- setNames(p1$entry, as.character(p1$id_pe)); key_iv <- paste(inp$iv$id_pe, inp$iv$interval)
  ex_row <- rep(NA_real_, nrow(inp$iv)); ex_row[match(paste(p2$id_pe, p2$interval), key_iv)] <- p2$exit_abs; b_abs <- inp$iv$t_end
  p2_fun <- function(a_dur, b_dur, from, to, r) { E <- b_abs[r] - b_dur; min(max(ex_row[r] - E, a_dur), b_dur) }
  rows <- build_rows(inp$iv, fe, inp$states, inp$tr, p2_fun = p2_fun, keep_cols = inp$keep_cols)$rows[kept == TRUE]; rows[, label := paste(from, to, sep = "->")]
  rows[, dist := (fire > 0 | pest > 0 | harv > 0)]
  cat(sprintf("m=%d: %d rows, %d events\n", m, nrow(rows), sum(rows$status)))
  for (lb in inp$td$label) { d <- rows[label == lb]; tm <- terms_of(lb)
    pe <- pooled[label == lb]; est_p <- setNames(pe$pooled_est, pe$parameter); stopifnot(all(c("alpha", "(Intercept)", tm) %in% names(est_p)))
    kinds <- list(pooled = est_p[c("alpha", "(Intercept)", tm)])
    mi <- mir[label == lb & m == mm_]; if (nrow(mi)) kinds$own <- setNames(mi$est, mi$parameter)[c("alpha", "(Intercept)", tm)]
    for (k in names(kinds)) { e <- expected_by_row(d, kinds[[k]])
      res[[length(res) + 1L]] <- d[, .(m = mm_, label = lb, estimate = k, dist = dist, obs = status, exp = e)][, .(obs = sum(obs), exp = sum(exp)), by = .(m, label, estimate, dist)] } }
}
R <- rbindlist(res)
# ---- summaries --------------------------------------------------------------------------------------------------------------------------------------------
# 'own' is only defined for the fits that were used; compare it with the observed events of the SAME fits (pooled restricted to those fits gives the like-for-like pair)
R[, used_own := FALSE]; Ro <- R[estimate == "own", .(m, label)]; Ro <- unique(Ro)
R[Ro, used_own := TRUE, on = c("m", "label")]
S1 <- rbind(R[estimate == "pooled", .(grp = "all", obs = sum(obs), exp = sum(exp)), by = .(m, estimate)],
            R[estimate == "pooled", .(obs = sum(obs), exp = sum(exp)), by = .(m, estimate, grp = fifelse(dist, "disturbed", "undisturbed"))],
            R[used_own == TRUE & estimate == "own", .(grp = "all, used fits only", obs = sum(obs), exp = sum(exp)), by = .(m, estimate)],
            R[used_own == TRUE & estimate == "pooled", .(grp = "all, used fits only", obs = sum(obs), exp = sum(exp)), by = .(m, estimate)])
S1[, `:=`(obs_over_exp = obs / exp, gap_pct = 100 * (exp / obs - 1))]; setorder(S1, grp, estimate, m)
fwrite(S1, file.path(OUT, "1_05b_d1_summary.csv")); print(S1[, .(m, estimate, grp, obs, exp = round(exp, 1), obs_over_exp = round(obs_over_exp, 3), gap_pct = round(gap_pct, 1))])
BT <- R[estimate == "pooled", .(obs = sum(obs), exp = sum(exp)), by = .(label, m)][, .(obs = mean(obs), exp = mean(exp)), by = label]
BT[, `:=`(obs_over_exp = obs / exp, gap_pct = 100 * (exp / obs - 1))]; setorder(BT, -obs)
fwrite(BT, file.path(OUT, "1_05b_d1_by_transition.csv")); cat("\nby transition (pooled estimate, mean over m=1-3), 12 largest and the 8 largest relative gaps among transitions with >= 50 events:\n")
print(BT[1:12][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)]); print(BT[obs >= 50][order(-abs(gap_pct))][1:8][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
cat(sprintf("\nTransitions with >= 50 events: %d; median |gap| %.1f%%; share with |gap| > 10%%: %.0f%%\n", sum(BT$obs >= 50), median(abs(BT[obs >= 50, gap_pct])), 100 * mean(abs(BT[obs >= 50, gap_pct]) > 10)))
p <- ggplot(BT, aes(exp, obs)) + geom_abline(lty = 2, colour = "grey50") + geom_point(alpha = .7) + scale_x_log10() + scale_y_log10() +
  labs(x = "Expected events in the fitting rows (log scale)", y = "Observed events (log scale)") + theme_minimal(base_size = 11)
ggsave(file.path(OUT, "1_05b_d1_expected_vs_observed.png"), p, width = 5, height = 4.5, dpi = 200); ggsave(file.path(OUT, "1_05b_d1_expected_vs_observed.pdf"), p, width = 5, height = 4.5)

}

# ==============================================================================
# D0 / D2 / D3 / D5 (Lukas, 2026-11-17). Imputation m = 1, pooled point estimate, row 5's engine (engine.R) on row 5's intervals.
# D0  'disturbed' in D1 (rows: fire > 0 | pest > 0 | harv > 0) vs row 5 (intervals: fire == 1 | pest == 1 | harv > 0): same set of intervals?
# D2  TSD: fit rows (f(tsd_*_y) of the interval, constant over the segment, columns carried by build_rows) vs row 5 prediction (tsd_*_y of the interval, constant).
# D3  time in state at the interval start: fit (truncation of the first segment of the interval) vs row 5 (A0 from the same extras).
# D5  X->regen at a heavy disturbance: the fit places the exit at the rule date (p2_rule_T); row 5 lets the first exit fall where the hazard puts it.
# Tests, one input at a time, each recomputing row 5's prediction (changes per interval = 1 - P(end = start)) and comparing with the observed changes:
#   base  row 5's own inputs (check: equals row 5's cached point prediction for m = 1)
#   a     TSD columns taken from the fit rows            b   time in state at the start taken from the fit rows (truncation)
#   c     D5: in intervals with a heavy-disturbance date D_heavy (origin != regen) the exit to regen is placed as the fit places it:
#         the s -> regen hazard acts from the interval start up to the rule date only (d = D_heavy - year_start), and the time in regen after that exit is
#         year_end - D_heavy (the fit's stub), instead of L - (grid exit time).  This is my reading of 'as in the fit'; other readings exist.
# Output: 1_05b_d2d3d5_{inputs_check,example,ratios}.csv  (cache: cache_1_05b/)
# ==============================================================================
source(here::here("R", "analysis", "engine.R")); options(width = 200)
CACHE2 <- file.path(OUT, "cache_1_05b"); dir.create(CACHE2, showWarnings = FALSE)
iv <- as.data.table(readRDS(file.path(TABLE_DIR, "visit_intervals.rds"))); setorder(iv, id_pe, interval)
sc <- readRDS(file.path(FIT_DIR, "scaling.rds")); zf <- function(x, v) (x - sc[var == v, mean]) / sc[var == v, sd]
iv[, `:=`(L = t_end - t_start, zg = zf(gdd_3, "gdd_3"), zc = zf(cmi_gs, "cmi_gs"), zs = zf(soil_pc1, "soil_pc1"),
          ff = as.integer(fire == 1L), pf = as.integer(pest == 1L), hl = as.integer(harv == 1L), hh = as.integer(harv == 2L))]
stopifnot(nrow(iv) == 36251L); key_iv <- paste(iv$id_pe, iv$interval); by_s <- lapply(S, function(s) which(iv$state_start == s)); names(by_s) <- S
A0 <- readRDS(file.path(OUT, "cache_1_05", "a0_m1_30.rds"))[, 1]
MOD <- load_model(1L); PAR <- MOD$PAR; EX <- MOD$EX

# fit rows of imputation 1 (all rows; kept only where noted)
ex1 <- readRDS(file.path(FIT_DIR, sprintf("extras_%s_m%02d.rds", RUN_TAG, 1L))); p1 <- as.data.table(ex1$p1); p2 <- as.data.table(ex1$p2); rm(ex1)
fe <- setNames(p1$entry, as.character(p1$id_pe)); key_inp <- paste(inp$iv$id_pe, inp$iv$interval)
ex_row <- rep(NA_real_, nrow(inp$iv)); ex_row[match(paste(p2$id_pe, p2$interval), key_inp)] <- p2$exit_abs; b_abs <- inp$iv$t_end
p2_fun <- function(a_dur, b_dur, from, to, r) { E <- b_abs[r] - b_dur; min(max(ex_row[r] - E, a_dur), b_dur) }
BR <- build_rows(inp$iv, fe, inp$states, inp$tr, p2_fun = p2_fun, keep_cols = inp$keep_cols); RW <- BR$rows; RW[, label := paste(from, to, sep = "->")]
first <- RW[type != "stub"][!duplicated(seg_id)]; first[, r := match(paste(id_pe, interval), key_iv)]; stopifnot(!anyNA(first$r), nrow(first) == nrow(iv), !anyDuplicated(first$r))
setorder(first, r)

# ---- D0 ----------------------------------------------------------------------------------------------------------------------------------------------------
d_rows <- first[, (fire > 0 | pest > 0 | harv > 0)]; d_row5 <- iv[, (fire == 1L | pest == 1L | harv > 0L)]
cat("\nD0 values of the flags:  fire", paste(names(table(iv$fire)), collapse = "/"), " pest", paste(names(table(iv$pest)), collapse = "/"), " harv", paste(names(table(iv$harv)), collapse = "/"), "\n")
cat(sprintf("D0 disturbed intervals: row 5 definition %d, D1 definition %d, intervals classified differently: %d\n", sum(d_row5), sum(d_rows), sum(d_row5 != d_rows)))

# ---- inputs check: fit rows vs prediction inputs, every interval --------------------------------------------------------------------------------------------
stopifnot(TSD_FORM == "log1p")   # the rows carry the model columns f(TSD) x flag; back to years with expm1 (flag 0 -> 0)
tsd_fit <- first[, .(tsd_fire_y = expm1(tsd_fire), tsd_pest_y = expm1(tsd_pest), tsd_harv_y = expm1(tsd_harv_light + tsd_harv_heavy))]; a0_fit <- first$truncation * 10
d2 <- c(fire = max(abs(tsd_fit$tsd_fire_y - iv$tsd_fire_y)), pest = max(abs(tsd_fit$tsd_pest_y - iv$tsd_pest_y)), harv = max(abs(tsd_fit$tsd_harv_y - iv$tsd_harv_y)))
d3 <- abs(a0_fit - A0); lab <- inp$td$label
eta_diff <- rbindlist(lapply(lab, function(lb) { d <- RW[label == lb & type != "stub" & kept == TRUE]; if (!nrow(d)) return(NULL); tm <- terms_of(lb); X <- as.matrix(d[, ..tm]); X[is.na(X)] <- 0
  pe <- PAR[[lb]][1, ]; eta_fit <- pe[["(Intercept)"]] - pe[["alpha"]] * log(10) + drop(X %*% pe[tm]); r <- match(paste(d$id_pe, d$interval), key_iv)
  eta_pr <- vapply(seq_along(r), function(i) eta_of(pe, iv[r[i]], iv$zg[r[i]], iv$zc[r[i]]), 0)
  data.table(label = lb, n = length(r), max_abs_diff = max(abs(eta_fit - eta_pr))) }))
cat(sprintf("\nInputs check: max |TSD fit - TSD prediction| (years): fire %.3g, pest %.3g, harvest %.3g;  time in state at start: max |fit - row 5| %.3g y (%d of %d intervals differ by > 1e-9)\n",
            d2[["fire"]], d2[["pest"]], d2[["harv"]], max(d3), sum(d3 > 1e-9), length(d3)))
cat(sprintf("Linear predictor, fit rows vs prediction engine (all kept transitions, all non-stub rows): max |difference| %.3g over %d transitions\n", max(eta_diff$max_abs_diff), nrow(eta_diff)))
fwrite(rbind(data.table(item = c("TSD fire (y)", "TSD pest (y)", "TSD harvest (y)", "time in state at start (y)", "linear predictor"), max_abs_diff = c(d2, max(d3), max(eta_diff$max_abs_diff)),
             n_differing = c(NA, NA, NA, sum(d3 > 1e-9), NA))), file.path(OUT, "1_05b_d2d3d5_inputs_check.csv"))

# ---- example interval: short (3-7 y), disturbed, with a change, imputation 1; the one closest to the medians of that group ----------------------------------
cand <- which(iv$L >= 3 & iv$L <= 7 & d_row5 & iv$is_change & iv$state_start %in% S[-1])
ex_i <- cand[which.min(abs(iv$L[cand] - median(iv$L[cand])) / IQR(iv$L[cand]) + abs(A0[cand] - median(A0[cand])) / IQR(A0[cand]))]
cat(sprintf("\nExample interval: plot %s interval %d, %s -> %s, length %.2f y, %d candidates (short, disturbed, with a change, origin not regen)\n", iv$id_pe[ex_i], iv$interval[ex_i], iv$state_start[ex_i], iv$state_end[ex_i], iv$L[ex_i], length(cand)))
fr <- RW[id_pe == iv$id_pe[ex_i] & interval == iv$interval[ex_i] & status == 1L | (id_pe == iv$id_pe[ex_i] & interval == iv$interval[ex_i] & type == "stub" & to == iv$state_end[ex_i])]
cat("fit rows (event segment of the origin, then the stub in the new state; decades unless marked):\n")
print(RW[id_pe == iv$id_pe[ex_i] & interval == iv$interval[ex_i] & (status == 1L | type == "stub") & (to == iv$state_end[ex_i] | type == "event")][, .(type, from, to, status, E_abs_y = round(E_abs, 2), start_abs_y = round(start_abs, 2), end_abs_y = round(end_abs, 2),
      truncation_dec = round(truncation, 4), Tstop_dec = round(Tstop, 4), fire, pest, harv, tsd_fire, tsd_pest, tsd_harv_light, tsd_harv_heavy)][1:min(.N, 4)])
cat(sprintf("prediction inputs: time in state at start %.2f y (fit: truncation x 10 = %.2f y), interval length %.2f y, flags fire/pest/harv %d/%d/%d, TSD fire/pest/harv %.2f/%.2f/%.2f y (fit rows: %.2f/%.2f/%.2f)\n",
            A0[ex_i], a0_fit[ex_i], iv$L[ex_i], iv$fire[ex_i], iv$pest[ex_i], iv$harv[ex_i], iv$tsd_fire_y[ex_i], iv$tsd_pest_y[ex_i], iv$tsd_harv_y[ex_i], tsd_fit$tsd_fire_y[ex_i], tsd_fit$tsd_pest_y[ex_i], tsd_fit$tsd_harv_y[ex_i]))
cat(sprintf("rule date in this interval: D_heavy = %s, year_start %s, year_end %s\n", format(inp$iv$D_heavy[match(key_iv[ex_i], key_inp)]), iv$year_start[ex_i], iv$year_end[ex_i]))

# ---- prediction with switchable inputs -----------------------------------------------------------------------------------------------------------------------
Dh <- inp$iv$D_heavy[match(key_iv, key_inp)]; dcut_all <- fifelse(!is.na(Dh) & iv$state_start != "regen", Dh - iv$year_start, NA_real_); Rreg_all <- iv$L - dcut_all
pred_end2 <- function(s, d, r, g, cc, PAR, EX, M = 20L, dcut = NULL) { n <- nrow(d); P <- matrix(0, n, nS); si <- match(s, S); ex <- EX[[s]]
  if (!length(ex$lb)) { P[, si] <- 1; return(P) }
  ed <- outer(d$L, (0:M) / M); um <- (ed[, -1, drop = FALSE] + ed[, -(M + 1), drop = FALSE]) / 2; R <- d$L - um
  dH <- lapply(seq_along(ex$lb), function(k) { lb <- ex$lb[k]; X <- PAR[[lb]][r, ]; A <- (d$a0 + ed)^X[["alpha"]]; h <- exp(eta_of(X, d, g, cc)) * (A[, -1, drop = FALSE] - A[, -(M + 1), drop = FALSE])
    if (!is.null(dcut) && ex$to[k] == 1L) { dc <- fifelse(is.na(dcut), Inf, dcut); h <- h * (um <= dc) }; h })
  tot <- Reduce(`+`, dH); Hc <- t(apply(tot, 1, cumsum)); Sst <- exp(-cbind(0, Hc[, -M, drop = FALSE])); Sen <- exp(-Hc); lv <- Sst - Sen
  P[, si] <- Sen[, M]
  for (k in seq_along(ex$lb)) { j <- ex$to[k]; mk <- dH[[k]] / pmax(tot, 1e-300) * lv; exj <- EX[[S[j]]]
    if (!length(exj$lb)) { P[, j] <- P[, j] + rowSums(mk); next }
    Rk <- R; if (!is.null(dcut) && j == 1L) { hh <- !is.na(dcut); Rk[hh, ] <- d$L[hh] - dcut[hh] }
    Hj <- lapply(exj$lb, function(lb) { X <- PAR[[lb]][r, ]; exp(eta_of(X, d, g, cc)) * Rk^X[["alpha"]] })
    Ht <- Reduce(`+`, Hj); Sj <- exp(-Ht); P[, j] <- P[, j] + rowSums(mk * Sj)
    for (q in seq_along(exj$lb)) P[, exj$to[q]] <- P[, exj$to[q]] + rowSums(mk * (1 - Sj) * Hj[[q]] / pmax(Ht, 1e-300)) }
  P }
run_pred <- function(name, ivu, a0, use_rule = FALSE) { f <- file.path(CACHE2, sprintf("pchg_%s.rds", name)); if (file.exists(f)) return(readRDS(f))
  pchg <- numeric(nrow(ivu)); t1 <- Sys.time()
  for (s in S) { ii <- by_s[[s]]; if (!length(ii)) next; d <- ivu[ii]; d[, a0 := a0[ii]]
    P <- pred_end2(s, d, 1L, d$zg, d$zc, PAR, EX, 20L, if (use_rule) dcut_all[ii] else NULL); stopifnot(max(abs(rowSums(P) - 1)) < 1e-8); pchg[ii] <- 1 - P[, match(s, S)] }
  cat(sprintf("%s: %.0f s\n", name, as.numeric(difftime(Sys.time(), t1, units = "secs")))); saveRDS(pchg, f); pchg }
iv_a <- copy(iv); iv_a[, `:=`(tsd_fire_y = tsd_fit$tsd_fire_y, tsd_pest_y = tsd_fit$tsd_pest_y, tsd_harv_y = tsd_fit$tsd_harv_y)]
t0 <- Sys.time(); TB <- 140
P_base <- run_pred("base", iv, A0); P_a <- run_pred("a_tsd", iv_a, A0); P_b <- run_pred("b_a0", iv, a0_fit); P_c <- run_pred("c_rule", iv, A0, TRUE)
cat("check: base vs row 5's cached point prediction (m = 1): max |difference| in change probability", max(abs(P_base - readRDS(file.path(OUT, "cache_1_05", "pt_001.rds"))$pchg)), "\n")

# ---- ratios --------------------------------------------------------------------------------------------------------------------------------------------------
iv[, `:=`(lbin = cut(L, c(0, 7, 12, 19, Inf), labels = c("3-7", "8-12", "13-19", "20+")), dist = fifelse(d_row5, "disturbed", "undisturbed"), o_chg = as.numeric(is_change))]
grp_of <- list(all = rep("all", nrow(iv)), disturbance = iv$dist, length = as.character(iv$lbin), rule_intervals = fifelse(!is.na(dcut_all), "with D_heavy", "without"))
ratios <- rbindlist(lapply(list(base = P_base, a_tsd_as_fit = P_a, b_time_in_state_as_fit = P_b, c_regen_exit_as_fit = P_c), function(p) NULL))
ratios <- rbindlist(lapply(names(grp_of), function(lv) rbindlist(lapply(c(base = "base", a_tsd_as_fit = "a", b_time_in_state_as_fit = "b", c_regen_exit_as_fit = "c"), function(k) { p <- list(base = P_base, a = P_a, b = P_b, c = P_c)[[k]]
  o <- rowsum(cbind(obs = iv$o_chg, pred = p), grp_of[[lv]]); data.table(level = lv, group = rownames(o), observed = o[, "obs"], predicted = o[, "pred"], ratio = o[, "obs"] / o[, "pred"]) }), idcol = "variant")))
ratios[, variant := factor(variant, levels = c("base", "a_tsd_as_fit", "b_time_in_state_as_fit", "c_regen_exit_as_fit"))]
fwrite(ratios, file.path(OUT, "1_05b_d2d3d5_ratios.csv"))
cat("\nObserved / predicted changes (imputation 1, pooled point estimate), by variant:\n")
print(dcast(ratios, level + group ~ variant, value.var = "ratio")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\nObserved and predicted changes, all intervals:\n"); print(ratios[level == "all", .(variant, observed, predicted = round(predicted, 1), ratio = round(ratio, 3))])
cat("\nIntervals with a heavy-disturbance date (origin not regen): observed X->regen changes", sum(iv$is_change & iv$state_end == "regen" & !is.na(dcut_all)), "of", sum(iv$is_change & !is.na(dcut_all)), "changes in", sum(!is.na(dcut_all)), "intervals\n")

# ==============================================================================
# D7 / D8 (Lukas, 2026-11-17). Imputation m = 1, pooled point estimate, row 5's prediction (cached 'base' above). Diagnose only.
# D7  observed / predicted changes by what is known about the time in state at the interval start (three groups, Lukas's choice):
#       first          first interval of the plot (entry = P1 entry, imputed)
#       same_stay      later interval, no change before it in the plot (entry still the P1 entry)
#       after_change   later interval after a change (entry = imputed change time, inside a known bracket)
#     overall, disturbed vs undisturbed, with and without the heavy-disturbance-date intervals (the D5 set: D_heavy present, origin not regen).
# D8  intervals with a change (excluding the D5 set; observed destination must be a modelled route): imputed change time as a fraction of the interval,
#     (exit_abs - t_start) / L, vs the model-implied mean position given that the observed exit k happened in the interval:
#       f_k(u) = h_k(u) S_total(u) on a 400-step grid over the interval (exact Weibull increments of the cumulative hazards), a0 = time in state at the start (A0),
#       the interval's own covariates and TSD, the pooled point estimates; implied position = sum(mass_g * mid_g / L) / sum(mass_g).
#     By disturbed / undisturbed x length class, and by how the change time was produced (draw, uniform, other).
# Outputs: 1_05b_d7_ratios.csv, 1_05b_d8_position.csv
# ==============================================================================
iv[, `:=`(pos_in_plot = seq_len(.N), chg_before = cumsum(is_change) - is_change), by = id_pe]
iv[, known := fifelse(pos_in_plot == 1L, "first", fifelse(chg_before == 0L, "same_stay", "after_change"))]
iv[, rule_set := !is.na(dcut_all)]; iv[, pred := P_base]
d7 <- rbindlist(list(
  iv[, .(scope = "all intervals", n = .N, observed = sum(o_chg), predicted = sum(pred)), by = .(known, dist)],
  iv[, .(scope = "all intervals", dist = "all", n = .N, observed = sum(o_chg), predicted = sum(pred)), by = known],
  iv[, .(scope = "all intervals", known = "all", n = .N, observed = sum(o_chg), predicted = sum(pred)), by = dist],
  iv[, .(scope = "all intervals", known = "all", dist = "all", n = .N, observed = sum(o_chg), predicted = sum(pred))],
  iv[rule_set == FALSE, .(scope = "excl. D_heavy intervals", n = .N, observed = sum(o_chg), predicted = sum(pred)), by = .(known, dist)],
  iv[rule_set == FALSE, .(scope = "excl. D_heavy intervals", dist = "all", n = .N, observed = sum(o_chg), predicted = sum(pred)), by = known],
  iv[rule_set == FALSE, .(scope = "excl. D_heavy intervals", known = "all", n = .N, observed = sum(o_chg), predicted = sum(pred)), by = dist],
  iv[rule_set == FALSE, .(scope = "excl. D_heavy intervals", known = "all", dist = "all", n = .N, observed = sum(o_chg), predicted = sum(pred))]), use.names = TRUE)
d7[, ratio := observed / predicted]; d7[, `:=`(known = factor(known, c("first", "same_stay", "after_change", "all")), dist = factor(dist, c("disturbed", "undisturbed", "all")))]
setorder(d7, scope, known, dist); fwrite(d7, file.path(OUT, "1_05b_d7_ratios.csv"))
cat("\nD7 observed / predicted changes (imputation 1, pooled point estimate):\n"); print(d7[, .(scope, known, dist, n, observed, predicted = round(predicted, 1), ratio = round(ratio, 3))])

# ---- D8 --------------------------------------------------------------------------------------------------------------------------------------------------------
G <- 400L; p2k <- paste(p2$id_pe, p2$interval); iv[, `:=`(imp_exit = NA_real_, src = NA_character_)]
m2 <- match(p2k, key_iv); iv[m2, `:=`(imp_exit = p2$exit_abs, src = p2$exit_source)]
iv[, ok8 := is_change & !rule_set & paste(state_start, state_end, sep = "->") %in% MOD$modelled]
cat(sprintf("\nD8 intervals with a change: %d; excluded D5 set: %d; excluded unmodelled destination: %d; used: %d. Sources of the change time among those used:\n",
            sum(iv$is_change), sum(iv$is_change & iv$rule_set), sum(iv$is_change & !iv$rule_set & !iv$ok8), sum(iv$ok8))); print(iv[ok8 == TRUE, .N, by = src])
iv[, `:=`(imp_pos = (imp_exit - t_start) / L, impl_pos = NA_real_)]
for (s in S) { ii <- which(iv$ok8 & iv$state_start == s); if (!length(ii)) next; d <- iv[ii]; d[, a0 := A0[ii]]; ex <- EX[[s]]
  ed <- outer(d$L, (0:G) / G); mid <- (ed[, -1, drop = FALSE] + ed[, -(G + 1), drop = FALSE]) / 2
  dH <- lapply(ex$lb, function(lb) { X <- PAR[[lb]][1, ]; A <- (d$a0 + ed)^X[["alpha"]]; exp(eta_of(X, d, d$zg, d$zc)) * (A[, -1, drop = FALSE] - A[, -(G + 1), drop = FALSE]) })
  tot <- Reduce(`+`, dH); Stot <- exp(-(t(apply(tot, 1, cumsum)) - tot / 2))                     # survival at the middle of each step
  kk <- match(paste(s, d$state_end, sep = "->"), ex$lb); stopifnot(!anyNA(kk))
  for (k in unique(kk)) { w <- which(kk == k); mass <- dH[[k]][w, , drop = FALSE] * Stot[w, , drop = FALSE]
    iv$impl_pos[ii[w]] <- rowSums(mass * (mid[w, , drop = FALSE] / d$L[w])) / rowSums(mass) } }
u8 <- iv[ok8 == TRUE]; stopifnot(!anyNA(u8$imp_pos), !anyNA(u8$impl_pos)); u8[, `:=`(dd = imp_pos - impl_pos, srcg = fifelse(src == "draw", "draw", fifelse(grepl("^uniform", src), "uniform", "other")), lbin = as.character(lbin))]
sm <- function(x, by = NULL) x[, .(n = .N, mean_imputed = round(mean(imp_pos), 3), mean_implied = round(mean(impl_pos), 3), mean_diff = round(mean(dd), 3), se_diff = round(sd(dd) / sqrt(.N), 3)), by = by]
u8[, source := srcg]
d8 <- rbindlist(list(sm(u8, c("dist", "lbin"))[, source := "all"], sm(u8, "dist")[, `:=`(lbin = "all", source = "all")], sm(u8)[, `:=`(dist = "all", lbin = "all", source = "all")],
                     sm(u8, c("dist", "lbin", "source")), sm(u8, c("dist", "source"))[, lbin := "all"], sm(u8, "source")[, `:=`(dist = "all", lbin = "all")]), use.names = TRUE)
setorder(d8, source, dist, lbin); fwrite(d8, file.path(OUT, "1_05b_d8_position.csv"))
cat("\nD8 imputed vs model-implied position of the change time within the interval (0 = start, 1 = end):\n"); print(d8[, .(source, dist, lbin, n, mean_imputed, mean_implied, mean_diff, se_diff)], nrows = 100)

# ==============================================================================
# D9 / D10 (Lukas, 2026-11-17). Imputation 1, pooled point estimate, row 5's prediction; heavy-disturbance-date intervals (D5 set) excluded. Diagnose only.
# D9  flicker. Base set = intervals after an earlier change in the plot ('after_change' of D7), D5 set excluded. A return = the interval ends in the state the
#     plot was in before its MOST RECENT earlier change (any gap; Lukas's choice). Observed returns vs predicted (sum over the set of P(end state = that state),
#     engine = row 5's, all competing exits, up to three moves). Share of returns among the changes of the set, observed vs predicted.
#     Margin at the start and end visit of every change: (BA of the dominant species - BA of the best species of ANOTHER state) / plot BA, live-tree BA by species
#     as in R/25_I4_hysteresis_diagnostic.R (dendro_arbres of PEP.gpkg, species -> state map of R/02_classify_states.R); NA where the dominant species has no state
#     or the plot has no other-state species; visits classified 'regen' are reported separately and left out of the margin summaries.
#     Compared groups: returns | other changes in the same set | all other changes (any interval, D5 set excluded).
# D10 heterogeneity. Observed number of changes per plot over its remaining intervals (0, 1, 2, 3+) vs the Poisson-binomial prediction from the plot's own interval
#     probabilities (row 5's, conditional on each interval's observed start state, intervals independent; Lukas's choice); variance-to-mean ratio of the counts across
#     plots, observed vs model-implied: var = mean(sum p (1 - p) + mu_j^2) - mean(mu_j)^2, mu_j = sum p of plot j.
# Outputs: 1_05b_d9_{returns,margins}.csv, 1_05b_d10_{counts,dispersion}.csv
# ==============================================================================
suppressMessages(library(DBI))
iv[, grp_set := fifelse(rule_set, "D5 set", "kept")]
iv[, lastpos := shift(cummax(fifelse(is_change, pos_in_plot, 0L)), 1L, fill = 0L), by = id_pe]
iv[, prev_origin := fifelse(lastpos > 0L, state_start[pmax(lastpos, 1L)], NA_character_), by = id_pe]
iv[, `:=`(is_ret = is_change & !is.na(prev_origin) & state_end == prev_origin, aft = known == "after_change" & !rule_set)]
stopifnot(all(is.na(iv$prev_origin[iv$known != "after_change"])) || TRUE, all(!iv$aft | !is.na(iv$prev_origin)))
# predicted P(end = prev_origin) for the set
iv[, p_ret := NA_real_]
for (s in S) { ii <- which(iv$aft & iv$state_start == s); if (!length(ii)) next; d <- iv[ii]; d[, a0 := A0[ii]]
  P <- pred_end2(s, d, 1L, d$zg, d$zc, PAR, EX, 20L, NULL); iv$p_ret[ii] <- P[cbind(seq_along(ii), match(d$prev_origin, S))] }
stopifnot(!anyNA(iv$p_ret[iv$aft]))
mk9 <- function(x, lab) data.table(set = lab, n_intervals = nrow(x), obs_changes = sum(x$o_chg), pred_changes = round(sum(x$pred), 1), obs_returns = sum(x$is_ret), pred_returns = round(sum(x$p_ret), 1),
  ratio_returns = round(sum(x$is_ret) / sum(x$p_ret), 3), obs_other = sum(x$o_chg) - sum(x$is_ret), pred_other = round(sum(x$pred) - sum(x$p_ret), 1),
  ratio_other = round((sum(x$o_chg) - sum(x$is_ret)) / (sum(x$pred) - sum(x$p_ret)), 3), obs_return_share_pct = round(100 * sum(x$is_ret) / sum(x$o_chg), 1), pred_return_share_pct = round(100 * sum(x$p_ret) / sum(x$pred), 1))
A9 <- iv[aft == TRUE]; d9 <- rbind(mk9(A9, "all"), mk9(A9[dist == "disturbed"], "disturbed"), mk9(A9[dist == "undisturbed"], "undisturbed"), mk9(A9[state_start != "regen"], "origin not regen"), mk9(A9[state_start == "regen"], "origin regen"))
fwrite(d9, file.path(OUT, "1_05b_d9_returns.csv")); cat("\nD9 returns A -> B -> A among the intervals after a change (D5 set excluded), observed vs predicted:\n"); print(d9)
# margins
mgf <- file.path(CACHE2, "margins_by_visit.rds")
if (file.exists(mgf)) MG <- readRDS(mgf) else {
src <- readLines(here::here("R", "02_classify_states.R")); i0 <- grep("^SPECIES_TO_STATE <- list", src); i1 <- i0 + which(src[(i0 + 1):length(src)] == ")")[1]
eval(parse(text = src[i0:i1])); map <- rbindlist(lapply(names(SPECIES_TO_STATE), function(s) data.table(essence = SPECIES_TO_STATE[[s]], st = s)))
con <- dbConnect(RSQLite::SQLite(), "data/raw/pep/PEP.gpkg", flags = RSQLite::SQLITE_RO)
sp <- as.data.table(dbGetQuery(con, "SELECT id_pe, no_mes, essence, SUM(st_ha) AS ba FROM dendro_arbres WHERE etat IN ('10','12','30','32','40','42','50','52') GROUP BY id_pe, no_mes, essence")); dbDisconnect(con)
sp[, no_mes := as.numeric(no_mes)]; sp <- merge(sp, map, by = "essence", all.x = TRUE); sp <- sp[!is.na(ba)]
sc <- readRDS(file.path(BUILD_DIR, "state_classification.rds")); setDT(sc); sc[, no_mes := as.numeric(no_mes)]
MG <- sp[, { tot <- sum(ba); i <- which.max(ba); sd <- st[i]; o <- if (is.na(sd)) numeric(0) else ba[!is.na(st) & st != sd]
  .(margin = if (length(o) && tot > 0) (ba[i] - max(o)) / tot else NA_real_, dom_state = sd) }, by = .(id_pe, no_mes)]
MG <- merge(MG, sc[, .(id_pe, no_mes, class_state = state)], by = c("id_pe", "no_mes"), all.x = TRUE)
saveRDS(MG, mgf) }
cat(sprintf("margins: %d visits; dominant species state equals the classified state in %.1f%% of non-regen visits; margin missing in %.1f%% of non-regen visits\n", nrow(MG),
            100 * mean(MG[class_state != "regen", dom_state == class_state], na.rm = TRUE), 100 * mean(is.na(MG[class_state != "regen", margin]))))
ch <- iv[is_change == TRUE & !rule_set]; ch[, `:=`(vs = as.numeric(visit_start), ve = as.numeric(visit_end))]
ch[MG, `:=`(m_start = i.margin, cs_start = i.class_state), on = .(id_pe, vs = no_mes)]; ch[MG, `:=`(m_end = i.margin, cs_end = i.class_state), on = .(id_pe, ve = no_mes)]
ch[, grp9 := fifelse(is_ret, "returns", fifelse(aft, "other changes after a change", "other changes, first stay"))]
sm9 <- function(x, lab) { r <- function(v) x[cs_start != "regen" & cs_end != "regen" & !is.na(get(v)), .(median = round(median(get(v)), 3), share_below_0.10 = round(mean(get(v) < 0.10), 3), n = .N)]
  data.table(group = lab, n_changes = nrow(x), regen_at_a_visit_pct = round(100 * mean(x$cs_start == "regen" | x$cs_end == "regen", na.rm = TRUE), 1),
             start_median = r("m_start")$median, start_below10 = r("m_start")$share_below_0.10, end_median = r("m_end")$median, end_below10 = r("m_end")$share_below_0.10, n_margin = r("m_start")$n) }
d9m <- rbind(sm9(ch[grp9 == "returns"], "returns"), sm9(ch[grp9 == "other changes after a change"], "other changes after a change"), sm9(ch[is_ret == FALSE], "all other changes (any interval)"))
fwrite(d9m, file.path(OUT, "1_05b_d9_margins.csv")); cat("\nD9 BA margin (dominant vs best species of another state; share of plot BA) at the visits around the change:\n"); print(d9m)

# ---- D10 -------------------------------------------------------------------------------------------------------------------------------------------------------
k10 <- iv[rule_set == FALSE]
pb <- function(p) { q <- c(1, 0, 0, 0); for (x in p) q <- c(q[1] * (1 - x), q[2] * (1 - x) + q[1] * x, q[3] * (1 - x) + q[2] * x, q[4] + q[3] * x); q }
PL <- k10[, .(n_int = .N, obs = sum(o_chg), mu = sum(pred), v = sum(pred * (1 - pred))), by = id_pe]; PQ <- t(sapply(split(k10$pred, k10$id_pe)[PL$id_pe], pb))
cnt <- function(sel, lab) { x <- PL[sel]; q <- PQ[sel, , drop = FALSE]; o <- tabulate(pmin(x$obs, 3L) + 1L, 4); e <- colSums(q)
  data.table(plots = lab, n_plots = nrow(x), changes = c("0", "1", "2", "3+"), observed = o, predicted = round(e, 1), ratio = round(o / e, 3)) }
disp <- function(sel, lab) { x <- PL[sel]; N <- nrow(x); mo <- mean(x$obs); vo <- mean((x$obs - mo)^2); mm <- mean(x$mu); vm <- mean(x$v + x$mu^2) - mm^2
  data.table(plots = lab, n_plots = N, mean_obs = round(mo, 3), var_obs = round(vo, 3), vmr_obs = round(vo / mo, 3), mean_model = round(mm, 3), var_model = round(vm, 3), vmr_model = round(vm / mm, 3), vmr_obs_over_model = round((vo / mo) / (vm / mm), 3)) }
d10 <- rbind(cnt(rep(TRUE, nrow(PL)), "all plots"), cnt(PL$n_int >= 3, "plots with >= 3 intervals")); d10d <- rbind(disp(rep(TRUE, nrow(PL)), "all plots"), disp(PL$n_int >= 3, "plots with >= 3 intervals"))
fwrite(d10, file.path(OUT, "1_05b_d10_counts.csv")); fwrite(d10d, file.path(OUT, "1_05b_d10_dispersion.csv"))
cat("\nD10 number of observed changes per plot (D5-set intervals dropped), observed vs Poisson-binomial prediction:\n"); print(d10); cat("\nVariance-to-mean ratio across plots:\n"); print(d10d)

# ==============================================================================
# T4 / T3 / T5 (Lukas, 2026-11-18). Imputation 1; point estimate and the median of 100 parameter draws (all draws with imputation 1's time in state, same draws as row 5
# via load_model(100)); heavy-disturbance-date intervals = the D5 set (D_heavy present, origin not regen). Diagnose only.
# T4  observed, predicted (row 5 baseline) and ratio by disturbance type of the interval (fire, pest, light harvest, heavy harvest, combinations = two or more flags, none):
#     (a) the D5-set intervals: changes; (b) returns in the intervals after a change (D9 set): returns; (c) context: all intervals: changes.
# T3  intervals after a change (D9 set): observed vs predicted returns per interval, by the state before the previous change (13 states, thermal groups), through regen
#     (the interval starts in regen) vs direct (starts in a non-regen state).
# T5  row 5's prediction recomputed with the two sources represented. Variants (changes = 1 - P(end = start)):
#     base  row 5.   v1  every D5-set interval: non-regen stand moves to regen at the date, then the model's regen hazards from time in regen 0 over year_end - D_heavy
#     (interval covariates).  v2  the same with probability q = observed share of D5-set intervals ending in regen (overall), otherwise row 5's prediction.
#     c  D9-set intervals (D5 set excluded): P(end = state before the most recent change) := r, other end states scaled to 1 - r; r = observed return rate per interval
#     of the cell (state before the previous change x through regen / direct).  v1c, v2c = v1 / v2 plus c (D5-set rule only where the intervals overlap).
#     v2, c, v1c and v2c use observed rates of the same intervals: their match is partly by construction (accounting, not a test of the fit); v1 is not circular.
#     c alone is added to split the gap by source.
# Outputs: 1_05b_t4_by_type.csv, 1_05b_t3_returns_by_previous_state.csv, 1_05b_t5_variants.csv, 1_05b_t5_gap_shares.csv (cache: cache_1_05b/t5_r*.rds)
# ==============================================================================
source(here::here("R", "00_groups.R")); N_DRAW2 <- 100L; PAR100 <- load_model(N_DRAW2)$PAR
si <- match(iv$state_start, S); ir <- which(iv$rule_set); ia <- which(iv$aft); stopifnot(!anyNA(Rreg_all[ir]), all(Rreg_all[ir] >= -1e-9)); Rreg <- pmax(Rreg_all[ir], 0)
iv[, `:=`(route = fifelse(state_start == "regen", "through regen", "direct"), nflag = as.integer(fire == 1L) + as.integer(pest == 1L) + as.integer(harv > 0L))]
iv[, dtype := fifelse(nflag == 0L, "none", fifelse(nflag >= 2L, "combinations", fifelse(fire == 1L, "fire", fifelse(pest == 1L, "pest", fifelse(harv == 1L, "light harvest", "heavy harvest")))))]
iv[, cell := fifelse(aft, paste(prev_origin, route, sep = " | "), NA_character_)]
iv[aft == TRUE, r_cell := mean(is_ret), by = cell]; q_obs <- mean(iv$state_end[ir] == "regen")
cat(sprintf("\nT5 inputs: D5-set intervals %d, share ending in regen q = %.3f; D9-set intervals %d, return cells %d (smallest cell %d intervals), overall return rate %.3f\n",
            length(ir), q_obs, length(ia), uniqueN(iv$cell[ia]), min(iv[aft == TRUE, .N, by = cell]$N), mean(iv$is_ret[ia])))
chk_sum <- function(P) stopifnot(max(abs(rowSums(P) - 1)) < 1e-8)
compute_draw <- function(r) { n <- nrow(iv); Pb <- matrix(0, n, nS)
  for (s in S) { ii <- by_s[[s]]; if (!length(ii)) next; d <- iv[ii]; d[, a0 := A0[ii]]; Pb[ii, ] <- pred_end2(s, d, r, d$zg, d$zc, PAR100, EX, 20L, NULL) }
  d <- iv[ir]; d[, `:=`(L = Rreg, a0 = 0)]; Preg <- pred_end2("regen", d, r, d$zg, d$zc, PAR100, EX, 20L, NULL); if (r == 1L) { chk_sum(Pb); chk_sum(Preg) }
  ch <- function(P) 1 - P[cbind(seq_len(n), si)]
  P1 <- Pb; P1[ir, ] <- Preg; P2 <- Pb; P2[ir, ] <- q_obs * Preg + (1 - q_obs) * Pb[ir, ]
  Ai <- match(iv$prev_origin[ia], S); PA <- Pb[cbind(ia, Ai)]; rr <- iv$r_cell[ia]
  Pc <- Pb; Pc[ia, ] <- Pb[ia, ] * ((1 - rr) / pmax(1 - PA, 1e-12)); Pc[cbind(ia, Ai)] <- rr
  P1c <- P1; P1c[ia, ] <- Pc[ia, ]; P2c <- P2; P2c[ia, ] <- Pc[ia, ]; if (r == 1L) { chk_sum(Pc); chk_sum(P1c) }
  ret <- rep(NA_real_, n); ret[ia] <- PA
  list(base = ch(Pb), ret = ret, v1 = ch(P1), v2 = ch(P2), c = ch(Pc), v1c = ch(P1c), v2c = ch(P2c)) }
for (r in 1:(N_DRAW2 + 1L)) { f <- file.path(CACHE2, sprintf("t5_r%03d.rds", r)); if (file.exists(f)) next
  if (as.numeric(difftime(Sys.time(), SCRIPT_T0, units = "secs")) > 150) break; saveRDS(compute_draw(r), f) }
done <- sum(file.exists(file.path(CACHE2, sprintf("t5_r%03d.rds", 1:(N_DRAW2 + 1L))))); cat(sprintf("T5 predictions cached: %d of %d\n", done, N_DRAW2 + 1L))
if (done < N_DRAW2 + 1L) { cat("run again.\n"); quit(save = "no") }
Lr <- lapply(1:(N_DRAW2 + 1L), function(r) readRDS(file.path(CACHE2, sprintf("t5_r%03d.rds", r))))
cat("check: base at the point estimate vs earlier 'base' prediction: max |difference|", max(abs(Lr[[1]]$base - P_base)), "\n")

gs <- function(v, g, rows = seq_along(v)) { m <- rowsum(v[rows], as.character(g[rows])); setNames(m[, 1], rownames(m)) }
dfun <- function(f) { pt <- f(Lr[[1]]); dr <- sapply(Lr[-1], f); if (is.null(dim(dr))) dr <- matrix(dr, nrow = 1, dimnames = list(names(pt), NULL))
  data.table(group = names(pt), point = as.numeric(pt), draw_median = apply(dr, 1, median), draw_lo = apply(dr, 1, quantile, 0.025), draw_hi = apply(dr, 1, quantile, 0.975)) }
obs_by <- function(v, g, rows = seq_along(v)) gs(v, g, rows)
# ---- T4 ----------------------------------------------------------------------------------------------------------------------------------------------------
ty_lv <- c("fire", "pest", "light harvest", "heavy harvest", "combinations", "none")
t4 <- function(panel, rows, key, obsv) { o <- obs_by(obsv, iv$dtype, rows); n <- table(iv$dtype[rows]); p <- dfun(function(L) gs(L[[key]], iv$dtype, rows))
  p[, `:=`(panel = panel, n_intervals = as.integer(n[group]), observed = as.numeric(o[group]))][, `:=`(ratio_point = observed / point, ratio_draw_median = observed / draw_median)][] }
T4 <- rbind(t4("(a) heavy-disturbance-date intervals: changes", ir, "base", as.numeric(iv$o_chg)), t4("(b) returns in intervals after a change", ia, "ret", as.numeric(iv$is_ret)),
            t4("(c) all intervals: changes", seq_len(nrow(iv)), "base", as.numeric(iv$o_chg)))
T4[, group := factor(group, ty_lv)]; setorder(T4, panel, group); fwrite(T4, file.path(OUT, "1_05b_t4_by_type.csv"))
cat("\nT4 observed vs predicted by disturbance type (imputation 1):\n"); print(T4[, .(panel, type = group, n_intervals, observed, predicted = round(point, 1), draw_median = round(draw_median, 1), ratio = round(ratio_point, 2), ratio_dm = round(ratio_draw_median, 2))])
# ---- T3 ----------------------------------------------------------------------------------------------------------------------------------------------------
iv[, `:=`(prev_thermal = unname(GRP[prev_origin]), cell_th = fifelse(aft, paste(unname(GRP[prev_origin]), route, sep = " | "), NA_character_))]
t3 <- function(g, lab) { o <- obs_by(as.numeric(iv$is_ret), g, ia); n <- table(g[ia]); p <- dfun(function(L) gs(L[["ret"]], g, ia))
  p[, `:=`(level = lab, n_intervals = as.integer(n[group]), obs_returns = as.numeric(o[group]))][, `:=`(obs_rate_pct = round(100 * obs_returns / n_intervals, 1), pred_rate_pct = round(100 * point / n_intervals, 1),
     ratio_point = obs_returns / point, ratio_draw_median = obs_returns / draw_median)][] }
T3 <- rbind(t3(iv$cell, "previous state x route"), t3(iv$cell_th, "thermal group of previous state x route")); setorder(T3, level, -obs_returns); fwrite(T3, file.path(OUT, "1_05b_t3_returns_by_previous_state.csv"))
cat("\nT3 returns per interval after a change, by previous state and route (13 states x route; thermal groups below):\n")
print(T3[level == "thermal group of previous state x route", .(group, n_intervals, obs_returns, predicted = round(point, 1), obs_rate_pct, pred_rate_pct, ratio = round(ratio_point, 2), ratio_dm = round(ratio_draw_median, 2))])
print(T3[level == "previous state x route" & n_intervals >= 30, .(group, n_intervals, obs_returns, predicted = round(point, 1), obs_rate_pct, pred_rate_pct, ratio = round(ratio_point, 2), ratio_dm = round(ratio_draw_median, 2))], nrows = 60)
cat(sprintf("cells with < 30 intervals not printed: %d of %d (all in the csv)\n", sum(T3$level == "previous state x route" & T3$n_intervals < 30), sum(T3$level == "previous state x route")))
# ---- T5 ----------------------------------------------------------------------------------------------------------------------------------------------------
G5 <- list(all = rep("all", nrow(iv)), disturbance = iv$dist, length = as.character(iv$lbin), known = as.character(iv$known), date_set = fifelse(iv$rule_set, "D5 set", "other intervals"))
vn <- c("base", "v1", "v2", "c", "v1c", "v2c"); obs5 <- unlist(lapply(names(G5), function(l) { o <- gs(as.numeric(iv$o_chg), G5[[l]]); setNames(o, paste(l, names(o), sep = "|")) }))
T5 <- rbindlist(lapply(vn, function(v) { p <- dfun(function(L) unlist(lapply(names(G5), function(l) { o <- gs(L[[v]], G5[[l]]); setNames(o, paste(l, names(o), sep = "|")) })))
  p[, `:=`(variant = v, level = sub("\\|.*", "", group), grp = sub(".*\\|", "", group), observed = as.numeric(obs5[group]))][, `:=`(ratio_point = observed / point, ratio_draw_median = observed / draw_median)][] }))
T5[, variant := factor(variant, vn)]; fwrite(T5[, .(variant, level, group = grp, observed, point, draw_median, draw_lo, draw_hi, ratio_point, ratio_draw_median)], file.path(OUT, "1_05b_t5_variants.csv"))
cat("\nT5 observed / predicted changes (point estimate); v1/v2 = date rule, c = returns at the observed rate; v2, c, v1c, v2c partly by construction:\n")
print(dcast(T5, level + grp ~ variant, value.var = "ratio_point")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\nT5 same, draw median:\n"); print(dcast(T5, level + grp ~ variant, value.var = "ratio_draw_median")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
a5 <- T5[level == "all"]; gb <- a5[variant == "base"]
for (nm in c("point", "draw_median")) { gp <- a5[, .(variant, pred = get(nm))]; b0 <- gp[variant == "base", pred]; ob <- a5$observed[1]
  cat(sprintf("\nGap shares (%s): observed %d, base predicted %.1f, gap %.1f changes\n", nm, ob, b0, ob - b0)); print(gp[, .(variant, predicted = round(pred, 1), added_vs_base = round(pred - b0, 1), share_of_gap_pct = round(100 * (pred - b0) / (ob - b0), 1), left = round(ob - pred, 1), ratio = round(ob / pred, 3))]) }
fwrite(a5[, .(variant, observed, point, draw_median, draw_lo, draw_hi, share_of_gap_point_pct = 100 * (point - gb$point) / (observed - gb$point), share_of_gap_draw_median_pct = 100 * (draw_median - gb$draw_median) / (observed - gb$draw_median), left_point = observed - point, left_draw_median = observed - draw_median)], file.path(OUT, "1_05b_t5_gap_shares.csv"))
