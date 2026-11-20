# ==============================================================================
# 3_05_entropy.R -- Chapter 2 analysis, section 3 (Step 2: one stay in a state), row 5: entropy of destinations.
# Run from the project root:  Rscript R/analysis/3_05_entropy.R
#
# Question: how predictable is the next state? Quantity: H_i = -sum_j p_ij log p_ij (natural log), p_ij = destination shares of row 4 (CIF_ij(Inf), from entry, all exits competing, reference stand:
#   undisturbed, GDD, CMI, soil z = 0), the same for all 13 states (plan, Conventions "Step 2 design"). j runs over the origin's kept (modelled) exits only; unmodelled destinations have no hazard and p = 0
#   (as in rows 1-4); p is used as computed (sum_j p_ij = 1 - S(T), S(T) < 1e-8), no renormalisation. H = 0 if one destination takes everything, log K if K destinations share equally;
#   K (number of kept exits) limits H, so H / log K is given beside H in the state table (Lukas, 19 Nov: raw H is the quantity).
# Calculation of p: share_one / share_draws in R/analysis/engine.R (same as row 4, same 2,000 joint draws: seed 20261118, alpha <= 0 redrawn). H is computed in every draw from that draw's p_ij;
#   reported: point estimate (pooled parameters), median over the draws, 95% interval over the draws.
# Grouping (rows about the state, as rows 1-2): per state, thermal group, shade-tolerance group (other_temperate none); group value = median of the group's states per draw.
# Checks (script stops otherwise): H of known shares (1e-12); sum_j p_ij + S(T) = 1 in every draw (1e-7); 0 <= H <= log K in every draw; H = log K * sum_j p_ij - sum_j p_ij log(K p_ij) in every draw (independent exact form; with sum_j p_ij = 1 - S(T) the plain form log K - sum p log(K p) differs by at most log K * S(T) = 2.5e-8, diagnosed 19 Nov), 1e-12;
#   point shares and point H equal row 4's `3_04_share_by_transition.csv` (1e-9); group medians re-computed independently (long table, by draw) equal the reported ones.
# Outputs: data-output/<RUN_TAG>/analysis/3_one_stay/3_05_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER))

# ---- shares and entropy per state and draw ------------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); SH <- share_draws(m); P <- SH$P; ST <- SH$S_T; cat(sprintf("integrals done (%.0f s)\n", as.numeric(Sys.time() - t0, units = "secs")))
ent <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
H <- sapply(ORDER, function(o) apply(P[[o]], 1, ent))                      # (1 + N_DRAW) x 13; row 1 = point estimate
K <- vapply(ORDER, function(o) length(m$EX[[o]]$lb), 1L); names(K) <- ORDER

# ---- checks ---------------------------------------------------------------------------------------------------------------------------------------------------
e1 <- c(abs(ent(c(0.5, 0.5)) - log(2)), abs(ent(c(0.25, 0.25, 0.5)) - (-(2 * 0.25 * log(0.25) + 0.5 * log(0.5)))), abs(ent(1)), abs(ent(rep(0.1, 10)) - log(10)))
cat(sprintf("check H of known shares: max |difference| %.1e\n", max(e1))); stopifnot(max(e1) < 1e-12)
dsum <- max(sapply(ORDER, function(o) max(abs(rowSums(P[[o]]) + ST[[o]] - 1)))); cat(sprintf("check sum_j p_ij + S(T) = 1 (all draws): max |difference| %.2e (limit 1e-7)\n", dsum)); stopifnot(dsum < 1e-7)
rng <- all(sapply(ORDER, function(o) all(H[, o] >= -1e-12 & H[, o] <= log(K[[o]]) + 1e-12))); cat("check 0 <= H <= log K in every draw:", rng, "\n"); stopifnot(rng)
alt <- max(sapply(ORDER, function(o) max(abs(H[, o] - (log(K[[o]]) * rowSums(P[[o]]) - rowSums(P[[o]] * log(K[[o]] * P[[o]]))))))) 
cat(sprintf("check H = log K sum p - sum p log(K p) (independent exact form, all draws): max |difference| %.1e (limit 1e-12)\n", alt)); stopifnot(alt < 1e-12)
r4 <- fread(file.path(OUT, "3_04_share_by_transition.csv")); dp <- 0; dh <- 0
for (o in ORDER) { x <- r4[origin == o]; ps <- P[[o]][1, ][match(x$dest, S[m$EX[[o]]$to])]; dp <- max(dp, max(abs(ps - x$point))); dh <- max(dh, abs(ent(x$point) - H[1, o])) }
cat(sprintf("check against row 4 (3_04_share_by_transition.csv): max |difference| shares %.1e, H %.1e (limit 1e-9)\n", dp, dh)); stopifnot(dp < 1e-9, dh < 1e-9)

# ---- tables ---------------------------------------------------------------------------------------------------------------------------------------------------
qf <- function(x) list(point = x[1], median = median(x[-1]), lo = unname(quantile(x[-1], 0.025)), hi = unname(quantile(x[-1], 0.975)))
st <- rbindlist(lapply(ORDER, function(o) { h <- qf(H[, o]); n <- qf(H[, o] / log(K[[o]]))
  data.table(origin = o, thermal = GRP[[o]], tolerance = TOL_GROUP[[o]], n_exits = K[[o]], H_point = h$point, H_median = h$median, lo = h$lo, hi = h$hi, H_max = log(K[[o]]),
             Hn_point = n$point, Hn_median = n$median, Hn_lo = n$lo, Hn_hi = n$hi) }))
fwrite(st, file.path(OUT, "3_05_entropy_by_state.csv"))
GORD <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")  # logical order: thermal cold to warm, shade tolerance low to high
gdef <- rbindlist(list(data.table(grouping = "all states", group = "all 13 states", origin = ORDER), data.table(grouping = "thermal group", group = GRP[ORDER], origin = ORDER),
                       data.table(grouping = "shade tolerance", group = TOL_GROUP[ORDER], origin = ORDER)[!is.na(group)]))
gs <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_states = nrow(g)), setNames(qf(apply(H[, g$origin, drop = FALSE], 1, median)), c("H_point", "H_median", "lo", "hi"))))))
gs <- gs[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD))]; fwrite(gs, file.path(OUT, "3_05_entropy_by_group.csv"))
# independent re-computation of the group medians (long table, by draw)
HL <- melt(as.data.table(H)[, draw := .I], id.vars = "draw", variable.name = "origin", value.name = "H", variable.factor = FALSE)
chk <- merge(gdef, HL, by = "origin", allow.cartesian = TRUE)[, .(v = median(H)), by = .(grouping, group, draw)]
chk <- chk[, .(point = v[draw == 1], median = median(v[draw > 1]), lo = quantile(v[draw > 1], 0.025), hi = quantile(v[draw > 1], 0.975)), by = .(grouping, group)]
cc <- merge(gs, chk, by = c("grouping", "group"), suffixes = c("", ".chk")); dg <- cc[, max(abs(H_point - point), abs(H_median - median), abs(lo - lo.chk), abs(hi - hi.chk))]
cat(sprintf("check group medians re-computed independently (%d groups): max |difference| %.1e\n", nrow(cc), dg)); stopifnot(nrow(cc) == nrow(gs), dg < 1e-12)
print(st[, .(origin, K = n_exits, H = round(H_point, 2), median = round(H_median, 2), lo = round(lo, 2), hi = round(hi, 2), max = round(H_max, 2), Hn = round(Hn_point, 2), Hn_lo = round(Hn_lo, 2), Hn_hi = round(Hn_hi, 2))])
print(gs[, .(grouping, group, n_states, H = round(H_point, 2), median = round(H_median, 2), lo = round(lo, 2), hi = round(hi, 2))])

# ---- figures --------------------------------------------------------------------------------------------------------------------------------------------
YL <- "Entropy of destinations"
st[, o := factor(lab(origin), levels = lab(ORDER))]
pA <- ggplot(st, aes(o, H_point)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = "#08306b", size = 0.3, linewidth = 0.4) + scale_y_continuous(limits = c(0, NA)) + labs(x = NULL, y = YL) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(OUT, "3_05_by_state.png"), pA, width = 6.5, height = 3.8, dpi = 200); ggsave(file.path(OUT, "3_05_by_state.pdf"), pA, width = 6.5, height = 3.8)
dG <- copy(gs)[, `:=`(g = factor(group, levels = rev(GORD)), grouping = factor(grouping, levels = c("all states", "thermal group", "shade tolerance")))]
pG <- ggplot(dG, aes(H_point, g)) + geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#08306b", size = 0.3, linewidth = 0.4) + facet_grid(grouping ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(0, NA)) + labs(x = YL, y = NULL, title = "Median of the group's states")
ggsave(file.path(OUT, "3_05_by_group.png"), pG, width = 6.5, height = 4.2, dpi = 200); ggsave(file.path(OUT, "3_05_by_group.pdf"), pG, width = 6.5, height = 4.2)
cat("outputs written to", OUT, "\n")
