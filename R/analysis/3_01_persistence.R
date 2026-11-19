# ==============================================================================
# 3_01_persistence.R -- Chapter 2 analysis, section 3 (Step 2: one stay in a state), row 1: chance of still being in the state at 10 / 25 / 50 y.
# Run from the project root:  Rscript R/analysis/3_01_persistence.R     (redone 19 Nov for the redrawn plan; the 18 Nov scenario-clock version is in R/analysis/_to_delete/)
#
# Question: how persistent is each state? Quantity: S_i(t) = exp(-sum_j H_ij(t)), all exits of the state competing, from entry (time in state 0).
# Reference stand (plan, Conventions "Step 2 design"): from entry, undisturbed, GDD, CMI, soil z = 0; the same for all 13 states, no special cases. No driver is varied (row 6).
# Uncertainty: 2,000 joint draws from Rubin's total covariance (seed as Step 1, alpha <= 0 redrawn); 95% interval over the draws. Grid 0.1 y (S is exact on any grid for
#   constant covariates; the comparison with 0.5 and 0.01 y is in the grid check). Calculation: engine.R stay_curve (a = 0).
# Grouping: per state; thermal group (GRP) and shade-tolerance group (TOL_GROUP; other_temperate none); group value = median of the group's states in every draw (as Step 1).
# Checks (script stops otherwise): S equals the closed form exp(-sum e^b0y t^alpha) for every draw (1e-9); the point estimate equals the old B1_curves_point.csv (R/16_figures_B.R, 1e-8);
#   S within [0, 1] and non-increasing in t and across the horizons; point alpha = alpha_report_final.csv.
# Outputs: data-output/<RUN_TAG>/analysis/3_one_stay/3_01_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L; HGRID <- 0.1; HOR <- c(10, 25, 50); IH <- as.integer(round(HOR / HGRID)) + 1L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

# ---- draws and S at 10 / 25 / 50 y ------------------------------------------------------------------------------------------------------------------------
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER))
ar <- fread(file.path(RESULTS_DIR, sprintf("alpha_report_%s.csv", RUN_TAG)))
stopifnot(max(abs(vapply(ar$label, function(lb) m$PAR[[lb]][1, "alpha"], numeric(1)) - ar$alpha)) < 1e-9)
A <- array(NA_real_, c(N_DRAW + 1L, length(ORDER), 3L), dimnames = list(NULL, ORDER, paste0("S", HOR)))   # draws (row 1 = point estimate) x state x horizon
for (o in ORDER) A[, o, ] <- stay_curve(m, o, a = 0, h = HGRID)$S[, IH]

# ---- checks ---------------------------------------------------------------------------------------------------------------------------------------------------
closed <- function(o, t) { Hs <- 0; for (lb in m$EX[[o]]$lb) { X <- m$PAR[[lb]]; Hs <- Hs + exp(X[, "b0y"]) * t^X[, "alpha"] }; exp(-Hs) }
dcf <- max(unlist(lapply(ORDER, function(o) lapply(1:3, function(j) max(abs(A[, o, j] - closed(o, HOR[j])))))))
cat(sprintf("check closed form (all draws, 13 states x 3 horizons): max |difference| %.2e\n", dcf)); stopifnot(dcf < 1e-9)
old <- fread(file.path(FIG_DIR, "B", "B1_curves_point.csv"))[dist == "none" & zg == 0 & t %in% HOR, .(origin, t, old = stay)]
nw <- rbindlist(lapply(ORDER, function(o) data.table(origin = o, t = HOR, new = A[1, o, ]))); ob <- merge(old, nw, by = c("origin", "t"))
cat(sprintf("check old B1 (point estimate): %d cells, max |difference| %.2e\n", nrow(ob), max(abs(ob$old - ob$new)))); stopifnot(nrow(ob) == 39L, max(abs(ob$old - ob$new)) < 1e-8)
stopifnot(all(A >= 0), all(A <= 1), all(A[, , 1] >= A[, , 2] - 1e-12), all(A[, , 2] >= A[, , 3] - 1e-12))

# ---- table per state --------------------------------------------------------------------------------------------------------------------------------------
qf <- function(x) list(S_point = x[1], S_median = median(x[-1]), lo = unname(quantile(x[-1], 0.025)), hi = unname(quantile(x[-1], 0.975)))
nex <- vapply(ORDER, function(o) length(m$EX[[o]]$lb), 1L)
st <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(1:3, function(j) as.data.table(c(list(origin = o, thermal = GRP[[o]], tolerance = TOL_GROUP[[o]], n_exits = nex[[o]], horizon = HOR[j]), qf(A[, o, j])))))))
fwrite(st, file.path(OUT, "3_01_stay_by_state.csv"))

# ---- group summaries (median of the group's states, per draw) ---------------------------------------------------------------------------------------------
GORD <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")  # logical order: thermal cold to warm, shade tolerance low to high
gdef <- rbindlist(list(data.table(grouping = "all states", group = "all 13 states", origin = ORDER), data.table(grouping = "thermal group", group = GRP[ORDER], origin = ORDER),
                       data.table(grouping = "shade tolerance", group = TOL_GROUP[ORDER], origin = ORDER)[!is.na(group)]))
gs <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) rbindlist(lapply(1:3, function(j) {
  v <- apply(A[, g$origin, j, drop = FALSE], 1, median); as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_states = nrow(g), horizon = HOR[j]), qf(v))) }))))
gs <- gs[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD), horizon)]; fwrite(gs, file.path(OUT, "3_01_stay_by_group.csv"))

# ---- grid comparison (point estimate): step 0.5 and 0.01 y against 0.1 y ----------------------------------------------------------------------------------------
gc <- rbindlist(lapply(ORDER, function(o) { g <- function(h) stay_curve(m, o, a = 0, h = h, rows = 1L)$S[1, as.integer(round(HOR / h)) + 1L]; s1 <- g(0.1)
  data.table(origin = o, horizon = HOR, S_0.1 = s1, d_0.5 = g(0.5) - s1, d_0.01 = g(0.01) - s1) }))
fwrite(gc, file.path(OUT, "3_01_grid_check.csv")); cat(sprintf("grid: max |S(0.5) - S(0.1)| %.2e; max |S(0.01) - S(0.1)| %.2e\n", max(abs(gc$d_0.5)), max(abs(gc$d_0.01))))

# ---- figures --------------------------------------------------------------------------------------------------------------------------------------------
HC <- c("10 y" = "#9ecae1", "25 y" = "#4292c6", "50 y" = "#08306b"); YL <- "Chance of still being in the state"
st[, hz := factor(sprintf("%g y", horizon), levels = names(HC))]; gs[, hz := factor(sprintf("%g y", horizon), levels = names(HC))]
pA <- ggplot(st[, o := factor(lab(origin), levels = lab(ORDER))], aes(o, S_point, colour = hz)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.6), size = 0.25, linewidth = 0.4) +
  scale_colour_manual(values = HC, name = "Years from entry") + scale_y_continuous(limits = c(0, 1)) + labs(x = NULL, y = YL) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(OUT, "3_01_by_state.png"), pA, width = 7.5, height = 4, dpi = 200); ggsave(file.path(OUT, "3_01_by_state.pdf"), pA, width = 7.5, height = 4)
dG <- copy(gs)[, `:=`(g = factor(group, levels = rev(GORD)), grouping = factor(grouping, levels = c("all states", "thermal group", "shade tolerance")))]
pG <- ggplot(dG, aes(S_point, g, colour = hz)) + geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.6), size = 0.25, linewidth = 0.4) +
  facet_grid(grouping ~ ., scales = "free_y", space = "free_y") + scale_colour_manual(values = HC, name = "Years from entry") + scale_x_continuous(limits = c(0, 1)) +
  labs(x = YL, y = NULL, title = "Median of the group's states")
ggsave(file.path(OUT, "3_01_by_group.png"), pG, width = 6.5, height = 4.5, dpi = 200); ggsave(file.path(OUT, "3_01_by_group.pdf"), pG, width = 6.5, height = 4.5)
cat("outputs written to", OUT, "\n")
