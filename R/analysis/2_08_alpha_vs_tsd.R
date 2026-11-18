# ==============================================================================
# 2_08_alpha_vs_tsd.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 8: alpha vs the TSD terms in regen exits.
# Run from the project root:  Rscript R/analysis/2_08_alpha_vs_tsd.R
#
# Question: in a regen exit the state starts at the disturbance, so time in state (t) and time since disturbance (TSD) run on nearly the same clock; the hazard is
#   h ~ t^(alpha - 1) * (TSD + 1)^c. Can memory (alpha) and recovery (c_d) be separated?
# Choices (Lukas, 18 Nov 2026): (1) posterior correlation r(alpha, c_d) recomputed from the pooled total covariance T (Rubin: W + (1 + 1/M) B; pooled_final_cov.rds),
#   as R/25_I11, for every route x disturbance type that has a TSD term; the 12 regen exits are the subject, the other routes the reference; (2) data-side check: in the
#   at-risk intervals of regen origin with the disturbance flag on, the correlation between log(time in state at the end of the interval + 1) and log(TSD + 1), per
#   disturbance type, over the 30 imputations of the entry / change times (the cache of 1_05), plus the median difference TSD - time in state (years); (3) the identified
#   combination: where TSD = time in state (disturbance at the start of the state), d log h / d log t = (alpha - 1) + c * t / (t + 1), i.e. a local shape
#   alpha_eff(t) = alpha + c * t / (t + 1); shown at t = 1, 10, 25, 50 y per regen-exit route x disturbance with its 95% interval over the 2,000 joint draws (alpha <= 0
#   redrawn; seed 20261118), next to alpha alone (same draws); (4) the refit without TSD terms is deferred; (5) no thresholds, no flags; (6) one table and one figure.
# Checks (script stops otherwise): r reproduces the old I11 file (alpha <-> TSD rows, 1e-6); draw point = pooled alpha and c (1e-9); 12 regen exits, 32 regen-exit pairs.
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_08_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L; TT <- c(1, 10, 25, 50)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
DT <- c(fire = "fire", pest = "pest", harv_light = "light harvest", harv_heavy = "heavy harvest")
TP <- c(fire = "tsd_fire", pest = "tsd_pest", harv_light = "tsd_harv_light", harv_heavy = "tsd_harv_heavy")
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); lbs <- m$modelled; stopifnot(length(lbs) == 90L); pooled <- m$pooled
cvl <- readRDS(file.path(RESULTS_DIR, sprintf("pooled_%s_final_cov.rds", RUN_TAG)))
cls <- function(lb) { fr <- sub("->.*", "", lb); to <- sub(".*->", "", lb); fifelse(fr == "regen", "regen exit", fifelse(to == "regen", "into regen", "between states")) }

# ---- (1) posterior correlation alpha <-> c_d, as I11 --------------------------------------------------------------------------------------------------------------------
R <- rbindlist(lapply(lbs, function(lb) { Tm <- cvl[[lb]]$T; nm <- rownames(Tm); C <- cov2cor((Tm + t(Tm)) / 2)
  rbindlist(lapply(names(DT), function(d) if (TP[[d]] %in% nm && "alpha" %in% nm) data.table(label = lb, dist = d, r = C["alpha", TP[[d]]]) else NULL)) }))
R[, `:=`(move = cls(label), disturbance = factor(DT[dist], levels = DT))]
old <- fread(file.path(FIG_DIR, "I", "I11_posterior_correlations.csv"))[type == "alpha <-> TSD", .(label, dist, r_old = r)]
j <- merge(R, old, by = c("label", "dist")); stopifnot(nrow(j) == nrow(old), nrow(R) == nrow(old), max(abs(j$r - j$r_old)) < 1e-6)
stopifnot(R[move == "regen exit", uniqueN(label)] == 12L, R[move == "regen exit", .N] == 32L); cat("check passed: r reproduces the old I11 file;", nrow(R), "pairs,", R[move == "regen exit", .N], "in regen exits\n")

# ---- (2) data-side check ----------------------------------------------------------------------------------------------------------------------------------------------------
iv <- as.data.table(readRDS(file.path(TABLE_DIR, "visit_intervals.rds"))); setorder(iv, id_pe, interval)
a0f <- file.path(RUN_OUT_DIR, "analysis", "1_assumptions", "cache_1_05", "a0_m1_30.rds"); stopifnot(file.exists(a0f)); A0 <- readRDS(a0f)
iv[, `:=`(L = t_end - t_start)]; stopifnot(nrow(iv) == nrow(A0), nrow(iv) == 36251L, all(iv$L > 0))
FL <- list(fire = quote(fire == 1), pest = quote(pest == 1), harv_light = quote(harv == 1), harv_heavy = quote(harv == 2))
TS <- c(fire = "tsd_fire_y", pest = "tsd_pest_y", harv_light = "tsd_harv_y", harv_heavy = "tsd_harv_y")
DS <- rbindlist(lapply(names(DT), function(d) { i <- which(iv$state_start == "regen" & eval(FL[[d]], iv)); tsd <- iv[[TS[[d]]]][i]; ok <- !is.na(tsd)
  cs <- vapply(seq_len(ncol(A0)), function(k) { tis <- A0[i, k] + iv$L[i]; c(cor(log(tis[ok] + 1), log(tsd[ok] + 1)), median(tsd[ok] - tis[ok]), mean(abs(tsd[ok] - tis[ok]) <= 2)) }, numeric(3))
  data.table(dist = d, disturbance = DT[[d]], n_intervals = length(i), n_events = sum(iv$is_change[i]), cor_log_median = median(cs[1, ]), cor_log_min = min(cs[1, ]), cor_log_max = max(cs[1, ]),
             median_tsd_minus_time_in_state = median(cs[2, ]), share_within_2y = median(cs[3, ])) }))
print(DS, digits = 3)

# ---- (3) alpha_eff(t) ----------------------------------------------------------------------------------------------------------------------------------------------------------
RE <- R[move == "regen exit"]
AE <- rbindlist(lapply(seq_len(nrow(RE)), function(i) { lb <- RE$label[i]; d <- RE$dist[i]; X <- m$PAR[[lb]]; a <- X[, "alpha"]; cc <- X[, TP[[d]]]
  pe <- pooled[label == lb & parameter %in% c("alpha", TP[[d]]), setNames(pooled_est, parameter)]; stopifnot(abs(a[1] - pe[["alpha"]]) < 1e-9, abs(cc[1] - pe[[TP[[d]]]]) < 1e-9)
  rbindlist(lapply(TT, function(t) { v <- a + cc * t / (t + 1); data.table(label = lb, dist = d, t = t, alpha_eff = v[1], lo = quantile(v[-1], 0.025), hi = quantile(v[-1], 0.975)) })) }))
AL <- RE[, { X <- m$PAR[[label]]; a <- X[, "alpha"]; .(alpha = a[1], alpha_lo = quantile(a[-1], 0.025), alpha_hi = quantile(a[-1], 0.975), c = X[1, TP[[dist]]], c_lo = quantile(X[-1, TP[[dist]]], 0.025), c_hi = quantile(X[-1, TP[[dist]]], 0.975)) }, by = .(label, dist)]
TB <- merge(merge(RE[, .(label, dist, disturbance, r_alpha_c = r)], AL, by = c("label", "dist")), dcast(AE, label + dist ~ t, value.var = c("alpha_eff", "lo", "hi")), by = c("label", "dist"))
TB[, `:=`(from = sub("->.*", "", label), to = sub(".*->", "", label))]
fwrite(TB[order(disturbance, match(to, ORDER))], file.path(OUT, "2_08_alpha_tsd_regen_exits.csv"))
fwrite(R[order(disturbance, move, label)][, .(disturbance, label, move, r_alpha_c = r)], file.path(OUT, "2_08_correlation_all_routes.csv")); fwrite(DS, file.path(OUT, "2_08_data_side_check.csv"))

# ---- figure -----------------------------------------------------------------------------------------------------------------------------------------------------------------------
save_fig <- function(p, name, w, h) { ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
pa <- ggplot(R, aes(r, disturbance)) + geom_vline(xintercept = 0, colour = "grey60") + geom_jitter(data = R[move != "regen exit"], height = 0.2, width = 0, colour = "grey70", size = 0.8) +
  geom_point(data = R[move == "regen exit"], colour = "#d7191c", size = 1.8, position = position_nudge(y = 0)) + scale_y_discrete(limits = unname(rev(DT))) +
  labs(x = "posterior correlation between α and the time-since-disturbance coefficient c", y = NULL, title = "Can memory (α) and recovery (c) be separated?",
       subtitle = sprintf("red = regen exits (n = %d route × disturbance pairs); grey = all other routes (n = %d)", R[move == "regen exit", .N], R[move != "regen exit", .N]))
dl <- DS[, .(disturbance = factor(disturbance, levels = DT), cor_log_median, cor_log_min, cor_log_max, n_intervals)]
pb <- ggplot(dl, aes(cor_log_median, disturbance)) + geom_pointrange(aes(xmin = cor_log_min, xmax = cor_log_max), colour = "#2c7bb6") + geom_text(aes(x = cor_log_max, label = paste0("n=", n_intervals)), hjust = -0.2, size = 2.4, colour = "grey30") +
  scale_y_discrete(limits = unname(rev(DT))) + scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = "correlation between log(time in state + 1) and log(time since disturbance + 1)", y = NULL, title = "How closely the two clocks overlap in regen origin stands",
       subtitle = "intervals at risk with the disturbance on; median and range over the 30 imputations; n = intervals")
pc <- ggplot(AE[, `:=`(route = factor(sub("regen->", "", label), levels = rev(ORDER)), disturbance = factor(DT[dist], levels = DT), t_f = factor(t, levels = TT))], aes(alpha_eff, route, colour = t_f)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.2, linewidth = 0.35, position = position_dodge(width = 0.75)) +
  scale_colour_manual(values = c(`1` = "#fdae61", `10` = "#d7191c", `25` = "#2c7bb6", `50` = "#1a1a6c"), name = "years") + guides(colour = guide_legend(reverse = TRUE)) + scale_y_discrete(labels = lab, drop = TRUE) + facet_wrap(~ disturbance, nrow = 1, scales = "free_y") +
  labs(x = "local shape α_eff = α + c·t/(t+1) (1 = constant hazard)", y = NULL, title = "Duration dependence of regen exits after a disturbance", subtitle = "assumes time since disturbance = time in state; 95% interval over the draws")
suppressPackageStartupMessages(library(patchwork))
save_fig((pa + pb) / pc + plot_layout(heights = c(1, 2.2)), "2_08_alpha_vs_tsd", 13, 11)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------------------------------
print(R[, .(pairs = .N, median_r = median(r), median_abs_r = median(abs(r)), min_r = min(r), max_r = max(r), max_abs_r = max(abs(r))), by = .(move, disturbance)][order(move, disturbance)], digits = 3)
print(TB[order(disturbance, match(to, ORDER)), .(disturbance, to, r = r_alpha_c, alpha, c, a1 = alpha_eff_1, a10 = alpha_eff_10, a10lo = lo_10, a10hi = hi_10, a50 = alpha_eff_50, a50lo = lo_50, a50hi = hi_50)], digits = 3, nrows = 60)
print(AE[, .(n_pairs = .N, n_ci_excludes_1 = sum(lo > 1 | hi < 1), median_alpha_eff = median(alpha_eff)), by = .(dist, t)][order(dist, t)], digits = 3)
