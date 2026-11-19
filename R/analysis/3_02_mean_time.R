# ==============================================================================
# 3_02_mean_time.R -- Chapter 2 analysis, section 3 (Step 2: one stay in a state), row 2: mean time in state.
# Run from the project root:  Rscript R/analysis/3_02_mean_time.R
#
# Question: how long does a stand stay in its state (pace)? Quantity: m_i = integral from 0 to infinity of S_i(t) dt, from entry (time in state 0), all exits competing, at the
#   reference stand (undisturbed, GDD, CMI, soil z = 0), the same for all 13 states (plan, Conventions "Step 2 design"). No driver is varied (row 6).
# Method (Lukas, 19 Nov: finite upper limit T with S(T) < 1e-8, doubling T changes nothing): exact S, integral in doubling pieces up to T, then one more piece [T, 2T]; engine.R
#   mean_time_draws. No time grid.
# Uncertainty: the same 2,000 joint draws as row 1 (seed 20261118, alpha <= 0 redrawn); reported: point estimate (pooled parameters), median over the draws, 95% interval over the draws.
# Grouping: per state; thermal group (GRP), shade-tolerance group (TOL_GROUP; other_temperate none); group value = median of the group's states in every draw (as Step 1).
# Checks (script stops otherwise): single-exit and equal-alpha cases against the closed form Gamma(1 + 1/alpha) rate^(-1/alpha) (1e-8); S(10/25/50) from the same formula equals row 1's
#   `3_01_stay_by_state.csv` (1e-9); the integral over the first 50 y reproduces the old B2_residence_time.csv (GDD 0, years in the state out of the first 50; R/16_figures_B.R; 0.01 y);
#   m >= the 50-y integral; the share added by the doubling piece is below 1e-6 for every draw.
# Outputs: data-output/<RUN_TAG>/analysis/3_one_stay/3_02_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER))

# ---- mean time per state and draw -------------------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); MT <- lapply(setNames(ORDER, ORDER), function(o) mean_time_draws(m, o)); cat(sprintf("integrals done (%.0f s)\n", as.numeric(Sys.time() - t0, units = "secs")))
M <- sapply(MT, `[[`, "m")                                   # (1 + N_DRAW) x 13; row 1 = point estimate
rc <- max(sapply(MT, function(x) max(x$relchg))); cat(sprintf("doubling check: max share added by [T, 2T] = %.2e (limit 1e-6)\n", rc)); stopifnot(rc < 1e-6, all(is.finite(M)), all(M > 0))

# ---- checks ---------------------------------------------------------------------------------------------------------------------------------------------------
fake <- function(al, rate) { PAR <- list(); EX <- list(x = list(lb = paste0("e", seq_along(al)), to = seq_along(al))); for (k in seq_along(al)) PAR[[paste0("e", k)]] <- cbind(alpha = al[k], b0y = log(rate[k])); list(PAR = PAR, EX = EX) }
g1 <- mean_time_draws(fake(1.5, 0.01), "x")$m; g2 <- mean_time_draws(fake(0.7, 0.05), "x")$m; g3 <- mean_time_draws(fake(c(1.3, 1.3), c(0.004, 0.006)), "x")$m
e1 <- gamma(1 + 1 / 1.5) * 0.01^(-1 / 1.5); e2 <- gamma(1 + 1 / 0.7) * 0.05^(-1 / 0.7); e3 <- gamma(1 + 1 / 1.3) * 0.01^(-1 / 1.3)
cat(sprintf("check closed form: relative differences %.1e, %.1e, %.1e\n", abs(g1 / e1 - 1), abs(g2 / e2 - 1), abs(g3 / e3 - 1))); stopifnot(max(abs(c(g1 / e1, g2 / e2, g3 / e3) - 1)) < 1e-8)
Sx <- function(o, t, row = 1L) { Hs <- 0; for (lb in m$EX[[o]]$lb) { X <- m$PAR[[lb]][row, ]; Hs <- Hs + exp(X[["b0y"]]) * t^X[["alpha"]] }; exp(-Hs) }
r1 <- fread(file.path(OUT, "3_01_stay_by_state.csv")); d1 <- max(sapply(ORDER, function(o) sapply(c(10, 25, 50), function(h) abs(Sx(o, h) - r1[origin == o & horizon == h, S_point]))))
cat(sprintf("check row 1 (S at 10/25/50, point): max |difference| %.1e\n", d1)); stopifnot(d1 < 1e-9)
old <- fread(file.path(FIG_DIR, "B", "B2_residence_time.csv"))[scenario == "GDD 0", .(origin, old = est)]
r50 <- rbindlist(lapply(ORDER, function(o) { ex <- m$EX[[o]]$lb; f <- function(t) vapply(t, function(x) Sx(o, x), 1); data.table(origin = o, new = stats::integrate(f, 0, 50, rel.tol = 1e-10, subdivisions = 500L)$value) }))
cb <- merge(old, r50, by = "origin"); cat(sprintf("check old B2 (0-50 y integral, point): %d states, max |difference| %.4f y\n", nrow(cb), max(abs(cb$old - cb$new)))); stopifnot(nrow(cb) == 13L, max(abs(cb$old - cb$new)) < 0.01)
stopifnot(all(M[1, ] > r50[match(ORDER, origin), new]))

# ---- tables ---------------------------------------------------------------------------------------------------------------------------------------------------
qf <- function(x) list(m_point = x[1], m_median = median(x[-1]), lo = unname(quantile(x[-1], 0.025)), hi = unname(quantile(x[-1], 0.975)))
nex <- vapply(ORDER, function(o) length(m$EX[[o]]$lb), 1L)
st <- rbindlist(lapply(ORDER, function(o) as.data.table(c(list(origin = o, thermal = GRP[[o]], tolerance = TOL_GROUP[[o]], n_exits = nex[[o]]), qf(M[, o]))))); fwrite(st, file.path(OUT, "3_02_mean_time_by_state.csv"))
GORD <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")  # logical order: thermal cold to warm, shade tolerance low to high
gdef <- rbindlist(list(data.table(grouping = "all states", group = "all 13 states", origin = ORDER), data.table(grouping = "thermal group", group = GRP[ORDER], origin = ORDER),
                       data.table(grouping = "shade tolerance", group = TOL_GROUP[ORDER], origin = ORDER)[!is.na(group)]))
gs <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_states = nrow(g)), qf(apply(M[, g$origin, drop = FALSE], 1, median))))))
gs <- gs[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD))]; fwrite(gs, file.path(OUT, "3_02_mean_time_by_group.csv")); print(st[, .(origin, m_point = round(m_point, 1), m_median = round(m_median, 1), lo = round(lo, 1), hi = round(hi, 1))]); print(gs[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)])

# ---- figures ------------------------------------------------------------------------------------------------------------------------------------------------
YL <- "Mean time in state (years, log scale)"
st[, o := factor(lab(origin), levels = lab(ORDER))]
pA <- ggplot(st, aes(o, m_point)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = "#08306b", size = 0.3, linewidth = 0.4) + scale_y_log10() + labs(x = NULL, y = YL) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(OUT, "3_02_by_state.png"), pA, width = 6.5, height = 3.8, dpi = 200); ggsave(file.path(OUT, "3_02_by_state.pdf"), pA, width = 6.5, height = 3.8)
dG <- copy(gs)[, `:=`(g = factor(group, levels = rev(GORD)), grouping = factor(grouping, levels = c("all states", "thermal group", "shade tolerance")))]
pG <- ggplot(dG, aes(m_point, g)) + geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#08306b", size = 0.3, linewidth = 0.4) + facet_grid(grouping ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10() + labs(x = YL, y = NULL, title = "Median of the group's states")
ggsave(file.path(OUT, "3_02_by_group.png"), pG, width = 6.5, height = 4.2, dpi = 200); ggsave(file.path(OUT, "3_02_by_group.pdf"), pG, width = 6.5, height = 4.2)
cat("outputs written to", OUT, "\n")
