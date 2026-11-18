# ==============================================================================
# 1_05_observed_vs_predicted.R -- Chapter 2 analysis, section 1 (Model assumptions), row 5: observed vs predicted transitions.
# Run from the project root, repeatedly, until it prints "all predictions done" and then writes the outputs:
#   Rscript R/analysis/1_05_observed_vs_predicted.R      (each call stops after ~150 s; finished predictions are cached)
#
# Question: does the model reproduce the data? For EVERY observed visit interval the model gives the distribution of the end state over THE INTERVAL'S OWN
# LENGTH (3-39 y), from the start state, the interval's own covariates, flags and TSD, and the time in state at the start. Observed end states are compared
# with the sum of these predictions (expected counts). No P(10) / P(25): the intervals are 3-39 y long.
# Choices (Lukas, 2026-11-17): (1) per origin -> destination cell: the 90 modelled routes, the 13 stays and the 66 unmodelled pairs (predicted only through
#   two moves); (2) engine of R/22 (first exit exact, second move from time in state 0, its destination spread by shares; at most two moves per interval), extended to all 13 end states,
#   results by interval-length bin; (3) time in state at the start from the model's own imputations (30 used imputations m = 1-30: P1 entries and imputed
#   change times of extras_<tag>_mXX.rds); (4) all 36,251 intervals with their own flags and TSD, plus disturbed vs undisturbed; (5) table, figure of observed vs
#   predicted count per route, figure of observed/predicted changes by interval-length bin; (6) predicted: 95% band from the parameter draws (Rubin total
#   covariance), observed: exact Poisson interval.
# Prediction design: point = mean over the 30 imputations with the pooled point estimates; band = 100 joint parameter draws, draw r paired with imputation
#   ((r - 1) mod 30) + 1. Covariates are those stored per interval (end-visit climate and flags, TSD at the interval), constant within the interval as in R/22
#   (not verified against the TSD handling of the fit rows).
# Inputs (read-only): data/tables/<tag>/visit_intervals.rds, fits/{scaling.rds, extras_<tag>_mXX.rds}, results/*, 0_data/0_01_events_by_transition.csv, R/00_groups.R.
# Checks (script stops otherwise): 36,251 intervals; time in state >= 0 and every change interval has an imputed change time; predictions sum to 1;
#   observed modelled-route counts equal the events of row 0_01.
# Outputs: data-output/<tag>/analysis/1_assumptions/1_05_*  (cache: cache_1_05/)
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
t0 <- Sys.time(); TIME_BUDGET <- 150; N_DRAW <- 100L; M_IMP <- 30L; M_GRID <- 20L
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "1_assumptions"); CACHE <- file.path(OUT, "cache_1_05"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
options(width = 200)

# ---- intervals -------------------------------------------------------------------------------------------------------------------------------------------
iv <- as.data.table(readRDS(file.path(TABLE_DIR, "visit_intervals.rds"))); setorder(iv, id_pe, interval)
sc <- readRDS(file.path(FIT_DIR, "scaling.rds")); zf <- function(x, v) (x - sc[var == v, mean]) / sc[var == v, sd]
iv[, `:=`(L = t_end - t_start, zg = zf(gdd_3, "gdd_3"), zc = zf(cmi_gs, "cmi_gs"), zs = zf(soil_pc1, "soil_pc1"),
          ff = as.integer(fire == 1L), pf = as.integer(pest == 1L), hl = as.integer(harv == 1L), hh = as.integer(harv == 2L))]
stopifnot(nrow(iv) == 36251L, all(iv$state_start %in% S), all(iv$state_end %in% S), all(abs(iv$L - (iv$year_end - iv$year_start)) < 1e-9), all(iv$L > 0),
          !anyNA(iv[, .(zg, zc, zs, L, tsd_fire_y, tsd_pest_y, tsd_harv_y)]))
by_s <- lapply(S, function(s) which(iv$state_start == s)); names(by_s) <- S

# ---- time in state at the start of each interval, per imputation (P1 entry; after a change the imputed change time) -------------------------------------
a0f <- file.path(CACHE, "a0_m1_30.rds")
if (file.exists(a0f)) A0 <- readRDS(a0f) else {
  A0 <- matrix(NA_real_, nrow(iv), M_IMP)
  for (m in seq_len(M_IMP)) { ex <- readRDS(file.path(FIT_DIR, sprintf("extras_%s_m%02d.rds", RUN_TAG, m))); p1 <- as.data.table(ex$p1); p2 <- as.data.table(ex$p2)
    stopifnot(nrow(p2) == sum(iv$is_change), !anyDuplicated(p1$id_pe), all(unique(iv$id_pe) %in% p1$id_pe))
    d <- iv[, .(id_pe, interval, t_start, is_change)]; d[p2, ce := i.exit_abs, on = c("id_pe", "interval")]
    stopifnot("a change interval without imputed change time" = !anyNA(d[is_change == TRUE, ce]), all(is.na(d[is_change == FALSE, ce])))
    d[, e0 := shift(ce, 1L), by = id_pe]; d[p1, e0 := fifelse(d$interval == 1L, i.entry, d$e0), on = "id_pe"]   # placeholder, set properly below
    d[, e0 := shift(ce, 1L), by = id_pe]; first <- d[, .I[1L], by = id_pe]$V1; d[first, e0 := p1[match(d$id_pe[first], id_pe), entry]]
    d[, E := nafill(e0, type = "locf"), by = id_pe]; A0[, m] <- d$t_start - d$E; rm(ex) }
  stopifnot("negative time in state" = all(A0 >= -1e-9), !anyNA(A0)); A0 <- pmax(A0, 0); saveRDS(A0, a0f) }

# ---- predictions (cached, resumable) -----------------------------------------------------------------------------------------------------------------------
MOD <- load_model(N_DRAW); PAR <- MOD$PAR; EX <- MOD$EX; modelled <- MOD$modelled
one_pred <- function(r, a0) { Ptot <- matrix(0, nS, nS); pchg <- numeric(nrow(iv))
  for (s in S) { ii <- by_s[[s]]; if (!length(ii)) next; d <- iv[ii]; d[, a0 := a0[ii]]
    P <- pred_end(s, d, r, d$zg, d$zc, PAR, EX, M_GRID); if (r == 1L) stopifnot("predictions do not sum to 1" = max(abs(rowSums(P) - 1)) < 1e-8)
    Ptot[match(s, S), ] <- colSums(P); pchg[ii] <- 1 - P[, match(s, S)] }
  list(Ptot = Ptot, pchg = pchg) }
jobs <- rbind(data.table(kind = "pt", id = seq_len(M_IMP), r = 1L, m = seq_len(M_IMP)),
              data.table(kind = "dr", id = seq_len(N_DRAW), r = seq_len(N_DRAW) + 1L, m = ((seq_len(N_DRAW) - 1L) %% M_IMP) + 1L))
jobs[, f := file.path(CACHE, sprintf("%s_%03d.rds", kind, id))]
for (i in which(!file.exists(jobs$f))) { if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > TIME_BUDGET) break
  t1 <- Sys.time(); saveRDS(one_pred(jobs$r[i], A0[, jobs$m[i]]), jobs$f[i])
  cat(sprintf("%s %d done (%.1f s)\n", jobs$kind[i], jobs$id[i], as.numeric(difftime(Sys.time(), t1, units = "secs")))) }
left <- sum(!file.exists(jobs$f)); if (left > 0) { cat(left, "predictions left; run again.\n"); quit(save = "no") }
cat("all predictions done\n")

# ---- aggregate -------------------------------------------------------------------------------------------------------------------------------------------------
pt <- lapply(jobs[kind == "pt", f], readRDS); dr <- lapply(jobs[kind == "dr", f], readRDS)
Ppt <- Reduce(`+`, lapply(pt, `[[`, "Ptot")) / M_IMP; Pdr <- vapply(dr, `[[`, matrix(0, nS, nS), "Ptot")          # nS x nS x N_DRAW
Cpt <- Reduce(`+`, lapply(pt, `[[`, "pchg")) / M_IMP; Cdr <- vapply(dr, `[[`, numeric(nrow(iv)), "pchg")        # intervals x N_DRAW
pois <- function(x) list(lo = fifelse(x > 0, qchisq(0.025, 2 * x) / 2, 0), hi = qchisq(0.975, 2 * (x + 1)) / 2)
q <- function(v) quantile(v, c(0.025, 0.975), names = FALSE)

# end-state cells
cells <- CJ(from = S, to = S); cells[, `:=`(i = match(from, S), j = match(to, S))]
cells[, type := fifelse(from == to, "stay", fifelse(paste0(from, "->", to) %in% modelled, "modelled route", "unmodelled pair"))]
obs <- iv[, .(observed = .N), by = .(from = state_start, to = state_end)]; cells <- merge(cells, obs, by = c("from", "to"), all.x = TRUE); cells[is.na(observed), observed := 0L]
cells[, `:=`(predicted = Ppt[cbind(i, j)], pred_draw_median = apply(Pdr, c(1, 2), median)[cbind(i, j)], pred_lo = apply(Pdr, c(1, 2), function(v) q(v)[1])[cbind(i, j)], pred_hi = apply(Pdr, c(1, 2), function(v) q(v)[2])[cbind(i, j)])]
po <- pois(cells$observed); cells[, `:=`(obs_lo = po$lo, obs_hi = po$hi, ratio = observed / predicted, ratio_draw_median = observed / pred_draw_median)]
ev0 <- fread(file.path(RUN_OUT_DIR, "analysis", "0_data", "0_01_events_by_transition.csv"))
chk <- merge(cells[from != to, .(from, to, observed)], ev0[, .(from, to, n_events)], by = c("from", "to"), all = TRUE)
stopifnot("observed counts differ from row 0_01" = nrow(chk) == 156L && all(chk$observed == chk$n_events), sum(cells$observed) == nrow(iv))
fwrite(cells[order(match(type, c("modelled route", "stay", "unmodelled pair")), -observed), .(from, to, type, observed, obs_lo, obs_hi, predicted, pred_draw_median, pred_lo, pred_hi, ratio, ratio_draw_median)], file.path(OUT, "1_05_end_state_counts.csv"))
tp <- cells[, .(cells = .N, observed = sum(observed), predicted = sum(predicted)), by = type]
tp_ci <- t(sapply(tp$type, function(ty) { k <- which(cells$type == ty); q(apply(Pdr, 3, function(M) sum(M[cbind(cells$i[k], cells$j[k])]))) }))
tp[, `:=`(pred_lo = tp_ci[, 1], pred_hi = tp_ci[, 2])]
tp_med <- sapply(tp$type, function(ty) { k <- which(cells$type == ty); median(apply(Pdr, 3, function(M) sum(M[cbind(cells$i[k], cells$j[k])]))) }); tp[, pred_draw_median := tp_med]
cat("\nBy type of cell:\n"); print(tp, digits = 5)

# groups of intervals (changes = end state differs from start state; predicted change = 1 - P(end = start))
iv[, `:=`(lbin = cut(L, c(0, 7, 12, 19, Inf), labels = c("3-7", "8-12", "13-19", "20+")), thermal = unname(GRP[state_start]),
          dist = fifelse(fire == 1L | pest == 1L | harv > 0L, "disturbed", "undisturbed"), o_chg = as.numeric(is_change))]
stopifnot(!anyNA(iv$lbin), !anyNA(iv$thermal), all(iv$o_chg == (iv$state_start != iv$state_end)))
defs <- list(all = rep("all", nrow(iv)), origin_state = iv$state_start, thermal_group = iv$thermal, length_bin = as.character(iv$lbin), disturbance = iv$dist,
             thermal_x_length = paste(iv$thermal, as.character(iv$lbin), sep = " | "))
grp <- rbindlist(lapply(names(defs), function(lv) { g <- defs[[lv]]
  o <- rowsum(cbind(n = 1, obs = iv$o_chg), g); pp <- rowsum(Cpt, g)[, 1]; pd <- rowsum(Cdr, g)
  data.table(level = lv, group = rownames(o), n_intervals = o[, "n"], observed = o[, "obs"], predicted = pp[rownames(o)], pred_lo = apply(pd, 1, function(v) q(v)[1])[rownames(o)],
             pred_hi = apply(pd, 1, function(v) q(v)[2])[rownames(o)], pred_draw_median = apply(pd, 1, median)[rownames(o)]) }))
po <- pois(grp$observed); grp[, `:=`(obs_lo = po$lo, obs_hi = po$hi, ratio = observed / predicted, ratio_lo = po$lo / pred_hi, ratio_hi = po$hi / pred_lo, ratio_draw_median = observed / pred_draw_median)]
setcolorder(grp, c("level", "group", "n_intervals", "observed", "obs_lo", "obs_hi", "predicted", "pred_draw_median", "pred_lo", "pred_hi", "ratio", "ratio_draw_median", "ratio_lo", "ratio_hi"))
fwrite(grp, file.path(OUT, "1_05_changes_by_group.csv")); fwrite(tp, file.path(OUT, "1_05_counts_by_type.csv"))
cat("\nChanges (end state differs from start state), observed vs predicted:\n"); print(grp[level %in% c("all", "thermal_group", "length_bin", "disturbance")], digits = 3)
cat("\nBy origin state:\n"); print(grp[level == "origin_state"][order(-n_intervals)], digits = 3)
cat("\nRoutes with the largest relative gap (observed >= 20):\n"); print(cells[type == "modelled route" & observed >= 20][order(-abs(log(ratio)))][1:12, .(from, to, observed, predicted, pred_lo, pred_hi, ratio)], digits = 3)

# ---- figures -------------------------------------------------------------------------------------------------------------------------------------------------
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
rt <- cells[type == "modelled route" & observed > 0 & predicted > 0][, lab := paste(gsub("_", " ", from), "to", gsub("_", " ", to))]
rt[, flag := observed >= 20 & (ratio > 1.5 | ratio < 1 / 1.5)]
f1 <- ggplot(rt, aes(predicted, observed)) + geom_abline(slope = 1, intercept = 0, colour = "grey50") +
  geom_linerange(aes(ymin = obs_lo, ymax = obs_hi), colour = "grey75", linewidth = 0.3) + geom_point(size = 1.3, colour = "grey25") +
  scale_x_log10() + scale_y_log10() + coord_equal() + labs(x = "predicted number of changes (log scale)", y = "observed number of changes (log scale)",
  caption = "one point per modelled route; bars: 95% Poisson interval of the observed count") + th
ggsave(file.path(OUT, "1_05_routes_observed_vs_predicted.png"), f1, width = 7, height = 7, dpi = 200); ggsave(file.path(OUT, "1_05_routes_observed_vs_predicted.pdf"), f1, width = 7, height = 7)
fg <- rbind(grp[level == "length_bin", .(panel = "all intervals", lbin = group, ratio, ratio_lo, ratio_hi, n_intervals)],
            grp[level == "thermal_x_length", .(panel = sub(" \\|.*", "", group), lbin = sub(".*\\| ", "", group), ratio, ratio_lo, ratio_hi, n_intervals)])
fg[, lbin := factor(lbin, levels = c("3-7", "8-12", "13-19", "20+"))][, panel := factor(panel, levels = c("all intervals", "boreal", "pioneer", "regen", "temperate"))]
f2 <- ggplot(fg, aes(lbin, ratio)) + geom_hline(yintercept = 1, colour = "grey50") + geom_linerange(aes(ymin = ratio_lo, ymax = ratio_hi), colour = "grey60") +
  geom_point(size = 1.8, colour = "grey20") + facet_wrap(~ panel, nrow = 1) + labs(x = "interval length (years)", y = "observed / predicted changes",
  caption = "bars combine the Poisson interval of the observed count and the 95% band of the prediction") + th + theme(panel.grid.major.x = element_blank())
ggsave(file.path(OUT, "1_05_ratio_by_interval_length.png"), f2, width = 10, height = 3.6, dpi = 200); ggsave(file.path(OUT, "1_05_ratio_by_interval_length.pdf"), f2, width = 10, height = 3.6)
cat("\nWrote 1_05_* to ", OUT, "\n", sep = "")
