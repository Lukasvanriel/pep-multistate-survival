# ==============================================================================
# 2_09_previous_state.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 9: previous-state check (semi-Markov property).
# Run from the project root (repeat until it says "all predictions done"):  Rscript R/analysis/2_09_previous_state.R
#
# Question: given the current state and the time in it, does the state before the current one matter? The model ignores it. Check, with no refit: observed vs predicted
#   outcomes of an interval split by the previous state.
# Choices (Lukas, 18 Nov 2026): (1) set = intervals that start in a state the plot entered by exactly ONE earlier observed change (so the previous state k is unique;
#   selection on history only), heavy-disturbance-date intervals (the D5 set of 1_05b) excluded as in D9; (2) units: current state x previous state k, regen as the current
#   state first (k = each other state), the other current states also grouped by (thermal group of the previous state, thermal group of the current state); every cell with
#   its number of intervals; (3) quantities per cell: observed vs predicted count, share and ratio for each destination, and for the three outcomes stay / return to k /
#   other change; the other destinations shown as shares of the non-return changes; (4) prediction = row 5's engine (pred_end, M = 20 grid), time in state of imputation 1,
#   pooled point estimate and the same 100 joint draws as row 5 (load_model(100)), 95% band over the draws; (5) no test, no thresholds, no flags; (6) tables and two figures.
# Checks (script stops otherwise): predicted returns of the whole D9 set at the point estimate = 1_05b_d9_returns.csv "all" (0.06); rows of every P sum to 1 (1e-8);
#   observed returns of the D9 set = 947.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_09_*  (cache: 2_hazard/cache_2_09/)
# ==============================================================================
T0 <- Sys.time(); TIME_BUDGET <- 140
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "config.R")); source(here::here("R", "covariate_spec.R")); source(here::here("R", "04b_build_rows.R")); source(here::here("R", "05a_fit_funs.R"))
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); CACHE <- file.path(OUT, "cache_2_09"); dir.create(CACHE, showWarnings = FALSE); options(width = 200)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

# ---- intervals (as 1_05 / 1_05b) -----------------------------------------------------------------------------------------------------------------------------------
iv <- as.data.table(readRDS(file.path(TABLE_DIR, "visit_intervals.rds"))); setorder(iv, id_pe, interval)
sc <- readRDS(file.path(FIT_DIR, "scaling.rds")); zf <- function(x, v) (x - sc[var == v, mean]) / sc[var == v, sd]
iv[, `:=`(L = t_end - t_start, zg = zf(gdd_3, "gdd_3"), zc = zf(cmi_gs, "cmi_gs"), zs = zf(soil_pc1, "soil_pc1"),
          ff = as.integer(fire == 1L), pf = as.integer(pest == 1L), hl = as.integer(harv == 1L), hh = as.integer(harv == 2L), o_chg = as.numeric(state_start != state_end))]
stopifnot(nrow(iv) == 36251L, all(iv$o_chg == iv$is_change))
iv[, a0 := readRDS(file.path(RUN_OUT_DIR, "analysis", "1_assumptions", "cache_1_05", "a0_m1_30.rds"))[, 1]]
inp <- prepare_fit_inputs(TABLE_DIR); key_iv <- paste(iv$id_pe, iv$interval); key_inp <- paste(inp$iv$id_pe, inp$iv$interval)
Dh <- inp$iv$D_heavy[match(key_iv, key_inp)]; iv[, rule_set := !is.na(Dh) & state_start != "regen"]
iv[, `:=`(pos_in_plot = seq_len(.N), chg_before = cumsum(is_change) - is_change), by = id_pe]
iv[, lastpos := shift(cummax(fifelse(is_change, pos_in_plot, 0L)), 1L, fill = 0L), by = id_pe]
iv[, prev_origin := fifelse(lastpos > 0L, state_start[pmax(lastpos, 1L)], NA_character_), by = id_pe]
iv[, `:=`(in_d9 = chg_before > 0L & !rule_set, is_ret = is_change & !is.na(prev_origin) & state_end == prev_origin)]
iv[, in_A := in_d9 & chg_before == 1L]
stopifnot(all(!iv$in_d9 | !is.na(prev_origin <- iv$prev_origin)), sum(iv$in_d9) == 8606L, sum(iv$is_ret[iv$in_d9]) == 947L)
cat(sprintf("D9 set %d intervals (%d observed returns); set A (exactly one earlier change) %d intervals (%d observed returns)\n", sum(iv$in_d9), sum(iv$is_ret[iv$in_d9]), sum(iv$in_A), sum(iv$is_ret[iv$in_A])))

# ---- predictions: P(end state) per interval, cached per draw -----------------------------------------------------------------------------------------------------------
MOD <- load_model(100L); PAR <- MOD$PAR; EX <- MOD$EX; modelled <- MOD$modelled
predP <- function(rows, r) { P <- matrix(0, length(rows), nS); for (s in S) { k <- which(iv$state_start[rows] == s); if (!length(k)) next; ii <- rows[k]
    P[k, ] <- pred_end(s, iv[ii], r, iv$zg[ii], iv$zc[ii], PAR, EX, 20L) }; P }
rowsA <- which(iv$in_A); rowsD <- which(iv$in_d9)
fD <- file.path(CACHE, "d9_point_check.rds")
if (!file.exists(fD)) { P <- predP(rowsD, 1L); stopifnot(max(abs(rowSums(P) - 1)) < 1e-8); saveRDS(sum(P[cbind(seq_along(rowsD), match(iv$prev_origin[rowsD], S))]), fD) }
d9old <- fread(file.path(RUN_OUT_DIR, "analysis", "1_assumptions", "1_05b_d9_returns.csv"))[set == "all"]
pr9 <- readRDS(fD); stopifnot(abs(pr9 - d9old$pred_returns) < 0.06); cat(sprintf("check passed: predicted returns of the D9 set %.1f = 1_05b D9 (%.1f)\n", pr9, d9old$pred_returns))
fr <- function(r) file.path(CACHE, sprintf("A_r%03d.rds", r))
for (r in 1:101) { if (file.exists(fr(r))) next; if (as.numeric(difftime(Sys.time(), T0, units = "secs")) > TIME_BUDGET) break
  P <- predP(rowsA, r); stopifnot(max(abs(rowSums(P) - 1)) < 1e-8); saveRDS(P, fr(r)) }
done <- sum(file.exists(fr(1:101))); cat(sprintf("set A predictions cached: %d of 101\n", done)); if (done < 101L) { cat("run again.\n"); quit(save = "no") }
cat("all predictions done\n")

# ---- aggregate -----------------------------------------------------------------------------------------------------------------------------------------------------------
A <- iv[rowsA, .(cur = state_start, prev = prev_origin, end = state_end)]; A[, `:=`(ci = match(cur, S), pi = match(prev, S), ei = match(end, S), cur_th = unname(GRP[cur]), prev_th = unname(GRP[prev]))]
stopifnot(!anyNA(A$ci), !anyNA(A$pi), A$cur != A$prev)
PL <- lapply(1:101, function(r) readRDS(fr(r))); n <- nrow(A); idx <- cbind(seq_len(n), 0)
cls_of <- function(P) { ps <- P[cbind(seq_len(n), A$ci)]; pr <- P[cbind(seq_len(n), A$pi)]; cbind(stay = ps, `return` = pr, `other change` = 1 - ps - pr) }
CL <- lapply(PL, cls_of); obs_cls <- cbind(stay = as.numeric(A$end == A$cur), `return` = as.numeric(A$end == A$prev), `other change` = as.numeric(A$end != A$cur & A$end != A$prev))
levels_def <- list(`all` = rep("all", n), `current x previous state` = paste(A$cur, A$prev, sep = " | "), `current thermal group x previous thermal group` = paste(A$cur_th, A$prev_th, sep = " | "))
q <- function(v) quantile(v, c(0.025, 0.975), names = FALSE)
OC <- rbindlist(lapply(names(levels_def), function(lv) { g <- levels_def[[lv]]; o <- rowsum(obs_cls, g); nn <- table(g)[rownames(o)]
  pt <- rowsum(CL[[1]], g); dr <- lapply(2:101, function(r) rowsum(CL[[r]], g)[rownames(o), , drop = FALSE])
  rbindlist(lapply(colnames(o), function(oc) { pd <- sapply(dr, function(M) M[, oc]); if (is.null(dim(pd))) pd <- matrix(pd, nrow = 1); 
    data.table(level = lv, group = rownames(o), outcome = oc, n_intervals = as.integer(nn), observed = o[, oc], predicted = pt[rownames(o), oc], pred_lo = apply(pd, 1, function(v) q(v)[1]), pred_hi = apply(pd, 1, function(v) q(v)[2]),
               pred_draw_median = apply(pd, 1, median)) })) }))
OC[, `:=`(obs_share_pct = 100 * observed / n_intervals, pred_share_pct = 100 * predicted / n_intervals, ratio = observed / predicted, ratio_lo = observed / pred_hi, ratio_hi = observed / pred_lo)]
fwrite(OC, file.path(OUT, "2_09_outcomes_by_group.csv"))
# destinations, current x previous state
cellg <- levels_def[[2]]; ob <- rowsum(do.call(rbind, lapply(seq_len(n), function(i) { v <- numeric(nS); v[A$ei[i]] <- 1; v })), cellg); cn <- table(cellg)[rownames(ob)]
pt <- rowsum(PL[[1]], cellg); dr <- lapply(2:101, function(r) rowsum(PL[[r]], cellg)[rownames(ob), , drop = FALSE])
DS <- rbindlist(lapply(seq_len(nrow(ob)), function(i) { cc <- strsplit(rownames(ob)[i], " | ", fixed = TRUE)[[1]]; pd <- sapply(dr, function(M) M[i, ])
  data.table(current = cc[1], previous = cc[2], destination = S, n_intervals = as.integer(cn[i]), observed = ob[i, ], predicted = pt[rownames(ob)[i], ], pred_lo = apply(pd, 1, function(v) q(v)[1]), pred_hi = apply(pd, 1, function(v) q(v)[2])) }))
DS[, `:=`(kind = fifelse(destination == current, "stay", fifelse(destination == previous, "return", "other change")), modelled = destination == current | paste(current, destination, sep = "->") %in% modelled)]
DS[, `:=`(ratio = fifelse(modelled & predicted > 0, observed / predicted, NA_real_), ratio_lo = fifelse(modelled & pred_hi > 0, observed / pred_hi, NA_real_), ratio_hi = fifelse(modelled & pred_lo > 0, observed / pred_lo, NA_real_))]
DS[, `:=`(obs_share_of_nonreturn_changes_pct = fifelse(kind == "other change", 100 * observed / sum(observed[kind == "other change"]), NA_real_),
          pred_share_of_nonreturn_changes_pct = fifelse(kind == "other change", 100 * predicted / sum(predicted[kind == "other change"]), NA_real_)), by = .(current, previous)]
fwrite(DS[order(match(current, S), match(previous, S), match(destination, S))], file.path(OUT, "2_09_destinations_by_current_previous.csv"))
cat(sprintf("unmodelled observed destinations in set A: %d intervals\n", DS[modelled == FALSE, sum(observed)]))

# ---- figures -----------------------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
R1 <- DS[current == "regen" & previous != "regen"]; R1[, `:=`(plabel = sprintf("%s (n=%d)", lab(previous), n_intervals), dlab = factor(destination, levels = S))]
R1[, plabel := factor(plabel, levels = rev(unique(plabel[order(match(previous, S))])))]
CAP <- log(4); R1[, `:=`(v = fifelse(!is.na(ratio), pmin(pmax(log(pmax(ratio, 1e-6)), -CAP), CAP), NA_real_), txt = fifelse(modelled | destination == current, sprintf("%d / %.1f", as.integer(observed), predicted), ""))]
R1[, kindf := fifelse(kind == "return", "return", "")]
p1 <- ggplot(R1, aes(dlab, plabel)) + geom_tile(aes(fill = v), colour = "white") + geom_tile(data = R1[kind == "return"], fill = NA, colour = "black", linewidth = 0.5) + geom_text(aes(label = txt), size = 2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-CAP, CAP), na.value = "grey92", breaks = log(c(0.25, 0.5, 1, 2, 4)), labels = c("0.25", "0.5", "1", "2", "4"), name = "observed / predicted\n(log scale)") +
  scale_x_discrete(labels = lab, drop = FALSE, position = "top") + labs(x = "destination of the interval (regen = stays in regen)", y = "state before regen",
       title = "Stands in regen: does the state before regen change where they go?", subtitle = "cells: observed / predicted intervals; black frame = return to the previous state; grey = not modelled; n = intervals; set: exactly one earlier change") +
  theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 7), panel.grid = element_blank())
save_fig(p1, "2_09_regen_current_destinations", 11, 6)
TH <- OC[level == "current thermal group x previous thermal group"][, c("cur", "prev") := tstrsplit(group, " | ", fixed = TRUE)][cur != "regen"]
TH[, `:=`(row = factor(sprintf("was %s, now %s (n=%d)", prev, cur, n_intervals), levels = rev(unique(sprintf("was %s, now %s (n=%d)", prev, cur, n_intervals)[order(match(cur, c("boreal", "pioneer", "temperate")), match(prev, c("boreal", "pioneer", "temperate", "regen")))]))),
          outcome = factor(outcome, levels = c("stay", "return", "other change")))]
p2 <- ggplot(TH, aes(ratio, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = ratio_lo, xmax = ratio_hi), size = 0.25, linewidth = 0.4) + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8)) + facet_wrap(~ outcome, nrow = 1, scales = "free_x") +
  labs(x = "observed / predicted intervals (log scale)", y = NULL, title = "Non-regen stands: observed vs predicted outcome by the state before", subtitle = "95% band over the draws; n = intervals; set: exactly one earlier change; return = back to the previous state")
save_fig(p2, "2_09_nonregen_thermal_pairs", 12, 5)

# ---- console ----------------------------------------------------------------------------------------------------------------------------------------------------------------
print(OC[level == "all", .(outcome, n_intervals, observed, predicted = round(predicted, 1), pred_lo = round(pred_lo, 1), pred_hi = round(pred_hi, 1), obs_share_pct = round(obs_share_pct, 1), pred_share_pct = round(pred_share_pct, 1), ratio = round(ratio, 2))])
print(OC[level == "current thermal group x previous thermal group", .(group, outcome, n_intervals, observed, predicted = round(predicted, 1), ratio = round(ratio, 2), ratio_lo = round(ratio_lo, 2), ratio_hi = round(ratio_hi, 2))][order(group, outcome)], nrows = 100)
print(DS[current == "regen" & kind == "return", .(previous, n_intervals, observed, predicted = round(predicted, 1), ratio = round(ratio, 2))], nrows = 30)
print(DS[current == "regen" & kind == "other change" & observed > 0, .(previous, destination, observed, predicted = round(predicted, 1), obs_share = round(obs_share_of_nonreturn_changes_pct, 1), pred_share = round(pred_share_of_nonreturn_changes_pct, 1))][order(previous)], nrows = 80)
