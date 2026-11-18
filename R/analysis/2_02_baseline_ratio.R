# ==============================================================================
# 2_02_baseline_ratio.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 2: ratio of reciprocal baseline rates.
# Run from the project root:  Rscript R/analysis/2_02_baseline_ratio.R
#
# Question: which direction dominates between two states by itself? Quantity: for a pair of states (a, b) with BOTH routes modelled, the ratio
#   h_ab(10) / h_ba(10) at the reference covariates (z = 0, undisturbed), h(10) as in row 2_01 (engine baseline_draws). > 1: a -> b dominates.
# Choices (Lukas, 18 Nov 2026): (1) h(10 y) in the ratio, with the difference of the two alphas per pair in the table (the ratio at time t is
#   ratio(10) * (t / 10)^(alpha_ab - alpha_ba)); (2) the 14 routes without a reverse route are left out of the ratio and listed; (3) heatmap cell (i, j) =
#   log2 of h_ij(10) / h_ji(10) (antisymmetric), text = the plain ratio, bold = 95% interval excludes 1; group summaries oriented by the group order
#   boreal, pioneer, temperate, regen; (4) all 38 pairs in the heatmap; forest by origin thermal-group pair, origin shade-tolerance group pair, type of pair;
#   within-group pairs INCLUDED, summarised as the median of |log2 ratio| (size of the asymmetry, no direction), as are the pairs between non-regen states
#   (a pooled direction is arbitrary there); summary = median over the group's pairs, computed in every draw; (5) same draws as row 2_01 (seed, 2,000 joint
#   draws from Rubin's total covariance, alpha <= 0 redrawn), 95% interval over the draws.
# Orientation of the directional rows: group pair "A vs B" = (A -> B) / (B -> A) with A before B in boreal, pioneer, temperate, regen; shade tolerance:
#   intolerant, intermediate, tolerant, regen; pairs with regen: numerator = move INTO regen (the thermal and tolerance orders put regen last).
# Checks (script stops otherwise): 38 pairs (12 with regen, 26 between other states) and 14 one-way routes; the point ratio equals h(10) of 2_01_h10_by_transition.csv
#   (1e-9); every pair is in exactly one thermal group pair (cross or within).
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_02_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
GORD <- c("boreal", "pioneer", "temperate", "regen"); TORD <- c("intolerant", "intermediate", "tolerant", "regen")

m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); bd <- baseline_draws(m, t = 10); H <- bd$H; AL <- bd$AL
lbs <- m$modelled; stopifnot(length(lbs) == 90L)
r1 <- fread(file.path(OUT, "2_01_h10_by_transition.csv")); stopifnot(max(abs(H[r1$label, 1] / r1$h10 - 1)) < 1e-9)

# ---- pairs ---------------------------------------------------------------------------------------------------------------------------------------------
rt <- data.table(label = lbs)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
pr <- unique(rt[, .(a = ORDER[pmin(match(from, ORDER), match(to, ORDER))], b = ORDER[pmax(match(from, ORDER), match(to, ORDER))])])[
  paste0(b, "->", a) %in% lbs & paste0(a, "->", b) %in% lbs]
setorder(pr, a, b); pr[, `:=`(ab = paste0(a, "->", b), ba = paste0(b, "->", a))]; pr <- pr[order(match(a, ORDER), match(b, ORDER))]
stopifnot(nrow(pr) == 38L, pr[a == "regen", .N] == 12L, pr[a != "regen", .N] == 26L)
one <- rt[!(label %in% c(pr$ab, pr$ba))]; stopifnot(nrow(one) == 14L)
L <- log2(H[pr$ab, ] / H[pr$ba, ]); rownames(L) <- paste0(pr$a, "<->", pr$b)          # log2 ratio, pairs x (1 + draws)
DA <- AL[pr$ab, ] - AL[pr$ba, ]
q <- function(x) quantile(x, c(0.025, 0.975))
pt <- cbind(pr, ratio = 2^L[, 1], ratio_median = 2^apply(L[, -1], 1, median), lo = 2^apply(L[, -1], 1, quantile, 0.025), hi = 2^apply(L[, -1], 1, quantile, 0.975))
pt[, excludes_1 := lo > 1 | hi < 1]
ar <- fread(file.path(RESULTS_DIR, sprintf("alpha_report_%s.csv", RUN_TAG))); EV <- setNames(ar$events, ar$label)
pt[, `:=`(class_ab = CLSMAP[ab], class_ba = CLSMAP[ba], pair_class = fifelse(CLSMAP[ab] == "B" | CLSMAP[ba] == "B", "B", fifelse(CLSMAP[ab] == "C" | CLSMAP[ba] == "C", "C", "A")), h10_ab = H[ab, 1], h10_ba = H[ba, 1], alpha_ab = AL[ab, 1], alpha_ba = AL[ba, 1], delta_alpha = DA[, 1], delta_alpha_lo = apply(DA[, -1], 1, quantile, 0.025),
          delta_alpha_hi = apply(DA[, -1], 1, quantile, 0.975), events_ab = EV[ab], events_ba = EV[ba],
          thermal_a = GRP[a], thermal_b = GRP[b], tolerance_a = TOL_GROUP[a], tolerance_b = TOL_GROUP[b], pair_type = ifelse(a == "regen", "with regen", "between other states"))]
fwrite(pt, file.path(OUT, "2_02_ratio_by_pair.csv"))
fwrite(one[, .(label, class = CLSMAP[label], from, to, events = EV[label], h10 = H[label, 1], reverse = paste0(to, "->", from), reverse_modelled = FALSE)], file.path(OUT, "2_02_routes_without_reverse.csv"))

# ---- groups: sign = +1 if the stored ratio (a->b over b->a) already has the numerator of the group's orientation ------------------------------------
gd <- function(ga, gb, ord) { cross <- ga != gb & !is.na(ga) & !is.na(gb); ia <- match(ga, ord); ib <- match(gb, ord)
  data.table(group = fifelse(is.na(ga) | is.na(gb), NA_character_, fifelse(ia <= ib, paste(ga, "vs", gb), paste(gb, "vs", ga))), sign = fifelse(ia <= ib, 1, -1), within = !cross) }
tg <- gd(pt$thermal_a, pt$thermal_b, GORD); tl <- gd(pt$tolerance_a, pt$tolerance_b, TORD)
G <- rbindlist(list(
  data.table(grouping = "all pairs", group = "all pairs", pair = seq_len(nrow(pt)), sign = 1, stat = "size"),
  data.table(grouping = "type of pair", group = "with regen (into / out of regen)", pair = which(pt$a == "regen"), sign = -1, stat = "direction"),   # numerator = move into regen
  data.table(grouping = "type of pair", group = "between other states", pair = which(pt$a != "regen"), sign = 1, stat = "size"),
  data.table(grouping = "origin thermal group pair", group = tg$group, pair = seq_len(nrow(pt)), sign = tg$sign, stat = fifelse(tg$within, "size", "direction")),
  data.table(grouping = "origin shade tolerance pair", group = tl$group, pair = seq_len(nrow(pt)), sign = tl$sign, stat = fifelse(tl$within, "size", "direction"))))
G <- G[!is.na(group)]; G[grouping %in% c("origin thermal group pair", "origin shade tolerance pair") & stat == "size", group := paste0(sub(" vs .*", "", group), " (within group)")]
stopifnot(G[grouping == "origin thermal group pair", uniqueN(pair)] == 38L)
gs <- G[, { v <- if (stat[1] == "direction") apply(L[pair, , drop = FALSE] * sign, 2, median) else apply(abs(L[pair, , drop = FALSE]), 2, median)
  .(statistic = stat[1], n_pairs = .N, n_pairs_B = sum(pt$pair_class[pair] == "B"), n_pairs_C = sum(pt$pair_class[pair] == "C"), value = 2^v[1], lo = 2^quantile(v[-1], 0.025), hi = 2^quantile(v[-1], 0.975), median_of_draws = 2^median(v[-1]))}, by = .(grouping, group)]
gs[, grouping := factor(grouping, levels = c("all pairs", "type of pair", "origin thermal group pair", "origin shade tolerance pair"))]
setorder(gs, grouping, statistic, -value); gs[, class_composition := sprintf("%d of %d pairs contain a class B route, %d a class C route (and none B)", n_pairs_B, n_pairs, n_pairs_C)]; fwrite(gs, file.path(OUT, "2_02_ratio_by_group.csv"))
fwrite(G[, .(grouping, group, pair = rownames(L)[pair], sign, statistic = stat)], file.path(OUT, "2_02_group_membership.csv"))

# ---- heatmap ---------------------------------------------------------------------------------------------------------------------------------------------
cells <- rbindlist(list(
  pt[, .(from = a, to = b, v = log2(ratio), lo = log2(lo), hi = log2(hi))],
  pt[, .(from = b, to = a, v = -log2(ratio), lo = -log2(hi), hi = -log2(lo))]))
cells[, `:=`(status = "value", bold = lo > 0 | hi < 0)]
grid <- merge(CJ(from = ORDER, to = ORDER)[from != to], cells, by = c("from", "to"), all.x = TRUE)
grid[is.na(status), status := fifelse(paste0(from, "->", to) %in% one$label | paste0(to, "->", from) %in% one$label, "oneway", "notmod")]
fmt <- function(x) ifelse(x >= 100, sprintf("%.0f", x), ifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x)))
grid[, `:=`(txt = fifelse(status == "value", fmt(2^v), NA_character_), from = factor(from, levels = rev(ORDER)), to = factor(to, levels = ORDER))]
cap <- max(quantile(abs(cells$v), 0.98), log2(1.5)); br <- (-4:4)[abs(-4:4) <= cap + 1e-9]
grid[, txtcol := fifelse(status == "value" & abs(v) / cap > 0.65, "white", "black")]
p <- ggplot(grid, aes(to, from)) + geom_tile(data = grid[status == "notmod"], fill = "grey92", colour = "white") + geom_tile(data = grid[status == "oneway"], fill = "grey70", colour = "white") +
  geom_tile(data = grid[status == "value"], aes(fill = v), colour = "white") +
  geom_text(data = grid[status == "value"], aes(label = txt, colour = txtcol, fontface = ifelse(bold, "bold", "plain")), size = 2.1) + scale_colour_identity() + corner_cls(grid[status == "value"], pair = TRUE) +
  geom_text(data = grid[status == "oneway"], label = "-", size = 2.5, colour = "grey30") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-cap, cap), oob = scales::squish, breaks = br,
                       labels = function(x) ifelse(x >= 0, as.character(2^x), paste0("1/", 2^(-x))), name = "ratio\n(log scale)") +
  scale_x_discrete(labels = lab, drop = FALSE, position = "top") + scale_y_discrete(labels = lab, drop = FALSE) + coord_equal() +
  labs(x = "destination j", y = "origin i", title = "Ratio of reciprocal baseline rates, h(10) i→j ÷ h(10) j→i",
       subtitle = "red: i→j dominates, blue: j→i dominates; bold = 95% interval excludes 1; dark grey - = reverse route not modelled; light grey = neither modelled") +
  theme(axis.text.x = element_text(angle = 45, hjust = 0), panel.grid = element_blank(), plot.subtitle = element_text(size = 7))
save_fig <- function(p, name, w, h) { p <- p + labs(caption = CLASS_CAPTION) + theme(plot.caption = element_text(hjust = 0, size = 6.5), plot.caption.position = "plot");  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf) }
save_fig(p, "2_02_ratio_heatmap", 7.5, 7); fwrite(cells, file.path(OUT, "2_02_ratio_heatmap_cells.csv"))

# ---- forest of the groups -------------------------------------------------------------------------------------------------------------------------------
fd <- copy(gs)[, ylab := sprintf("%s (%s)", group, cc_lab(n_pairs, n_pairs_B, n_pairs_C))][, key := paste(grouping, ylab, sep = "|")]
fd[, key := factor(key, levels = rev(key))]
pf <- ggplot(fd, aes(value, key, shape = statistic)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.35, linewidth = 0.5) +
  scale_shape_manual(values = c(direction = 16, size = 1), labels = c(direction = "direction: median ratio", size = "size only: median fold asymmetry, no direction"), name = NULL) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8, 16), labels = c("1/4", "1/2", "1", "2", "4", "8", "16")) + scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) +
  facet_grid(grouping ~ ., scales = "free_y", space = "free_y") +
  labs(x = "median ratio of h(10) over the group's pairs (log scale)", y = NULL, title = "Ratio of reciprocal baseline rates by group",
       subtitle = "direction rows: (A\u2192B) \u00f7 (B\u2192A), A before B in boreal, pioneer, temperate, regen (tolerance: intolerant, intermediate, tolerant, regen);
with regen: into \u00f7 out of regen. 95% interval over the draws; pairs per group in brackets") +
  theme(strip.text.y = element_text(angle = 0, hjust = 0), legend.position = "bottom", plot.subtitle = element_text(size = 7))
save_fig(pf, "2_02_ratio_forest_groups", 8, 6.5)

# ---- console ---------------------------------------------------------------------------------------------------------------------------------------------
cat(sprintf("\n%d pairs (12 with regen), %d one-way routes left out; alpha <= 0 draws redrawn: %d\n", nrow(pt), nrow(one), sum(m$n_redrawn)))
cat(sprintf("ratio a->b / b->a (a before b in ORDER): median |log2| %.2f; largest %.1f-fold (%s); interval excludes 1: %d of 38\n",
            median(abs(L[, 1])), max(2^abs(L[, 1])), rownames(L)[which.max(abs(L[, 1]))], pt[, sum(excludes_1)]))
cat(sprintf("|delta alpha| median %.2f; pairs with 95%% interval of delta alpha excluding 0: %d\n", median(abs(pt$delta_alpha)), pt[, sum(delta_alpha_lo > 0 | delta_alpha_hi < 0)]))
print(gs, digits = 3)
