# ==============================================================================
# 3_04_destination_shares.R -- Chapter 2 analysis, section 3 (Step 2: one stay in a state), row 4: destination shares.
# Run from the project root:  Rscript R/analysis/3_04_destination_shares.R 
#
# Question: where do stands go? Quantity: p_ij = CIF_ij(Inf) = integral from 0 to Inf of S_i(u) h_ij(u) du (jump probability of the embedded chain), from entry (time in state 0),
#   all exits of the state competing, at the reference stand (undisturbed, GDD, CMI, soil z = 0), the same for all 13 states (plan, Conventions "Step 2 design"). No driver is varied (row 6).
# Method (Lukas, 19 Nov): the integral of row 3 (stats::integrate(), exact change of variable w = u^alpha_k per exit, dH_k = r_k dw, which removes the singularity at u = 0) over the
#   pieces [0,10], [10,25], [25,50] of row 3, then pieces [50,100], [100,200], ... (doubling, as row 2) until S(T) < 1e-8 (T is set in t and mapped to w = T^alpha_k for each exit). The error
#   of p_ij from stopping at T is at most S(T) < 1e-8. CIF at 10/25/50 y comes out of the same run (checked against row 3).
# Uncertainty: the same 2,000 joint draws as rows 1-3 (seed 20261118, alpha <= 0 redrawn); reported: point estimate (pooled parameters), median over the draws, 95% interval over the draws.
# Grouping (as row 3): per transition; origin groups (all, thermal GRP, shade tolerance TOL_GROUP; other_temperate none) for each destination state, the group value = median over the group's
#   origin states that HAVE that transition, per draw (n_origins given); destination groups (thermal, shade tolerance), an origin's p added up per draw, for each origin and for each origin group
#   (same grouping type on both sides; "all states" with both); type of move (into regen, out of regen, between states) per origin, added up per draw.
# Checks (script stops otherwise): closed form for one exit and for two exits with equal alpha (1e-7); independent t-space integral (no change of variable) for draws with all alpha >= 1;
#   sum_j p_ij + S(T) = 1 in every draw (1e-7); S(T) < 1e-8 and p in [0,1]; p >= CIF(50) in every draw; CIF(10/25/50) point and draw median equal to row 3 (3_03_cif_by_transition.csv).
# Calculation: share_one and share_draws in R/analysis/engine.R (shared with row 5).
# Test mode: P4_NDRAW=<n> runs n draws and writes to tempdir() (nothing in the project).
# Outputs: data-output/<RUN_TAG>/analysis/3_one_stay/3_04_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here); library(parallel) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TEST <- nzchar(Sys.getenv("P4_NDRAW"))
N_DRAW <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; SEED <- 20261118L; HOR <- SHARE_HOR; S_TOL <- SHARE_S_TOL
OUT <- if (TEST) file.path(tempdir(), "3_one_stay") else file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER)); nd <- 1L + N_DRAW
qf <- function(x) list(point = x[1], median = median(x[-1]), lo = unname(quantile(x[-1], 0.025)), hi = unname(quantile(x[-1], 0.975)))

# ---- checks that need no model draws ----------------------------------------------------------------------------------------------------------------------------
sp <- function(al, rt) share_one(al, rt)
c1 <- sp(1.5, 0.01); c2 <- sp(0.7, 0.05); c3 <- sp(c(1.3, 1.3), c(0.004, 0.006))
dc <- c(abs(c1$p - 1), abs(c2$p - 1), max(abs(c3$p - c(0.4, 0.6)))); cat(sprintf("check closed form (single exit alpha 1.5, single exit alpha 0.7, two exits equal alpha): max |difference| %.1e, %.1e, %.1e (limit 1e-7)\n", dc[1], dc[2], dc[3])); stopifnot(max(dc) < 1e-7)
dev_cif <- max(abs(c1$cif[1, ] - (1 - exp(-0.01 * HOR^1.5)))); cat(sprintf("check CIF(10/25/50) of the single exit alpha 1.5: max |difference| %.1e\n", dev_cif)); stopifnot(dev_cif < 1e-8)

# ---- run (calculation: share_one, share_draws in engine.R) --------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); SH <- share_draws(m); cat(sprintf("integrals done (%.0f s)\n", as.numeric(Sys.time() - t0, units = "secs")))
P <- SH$P; CIF <- SH$CIF; TT <- SH$T; ST <- SH$S_T
DEST <- lapply(ORDER, function(o) S[m$EX[[o]]$to]); names(DEST) <- ORDER
stopifnot(all(vapply(ORDER, function(o) !(o %in% DEST[[o]]), TRUE)), all(is.finite(unlist(P))))

# ---- checks with the draws --------------------------------------------------------------------------------------------------------------------------------------
dsum <- max(sapply(ORDER, function(o) max(abs(rowSums(P[[o]]) + ST[[o]] - 1)))); cat(sprintf("check sum_j p_ij + S(T) = 1 (all draws, 13 states): max |difference| %.2e (limit 1e-7)\n", dsum)); stopifnot(dsum < 1e-7)
sT <- max(sapply(ST, max)); cat(sprintf("check S(T) < %.0e in every draw: max S(T) %.2e\n", S_TOL, sT)); stopifnot(sT < S_TOL)
pr01 <- all(sapply(P, function(x) all(x >= 0 & x <= 1 + 1e-12))); cat("check p in [0, 1]:", pr01, "\n"); stopifnot(pr01)
pge <- all(sapply(ORDER, function(o) all(P[[o]] >= CIF[[o]][, , 3] - 1e-12))); cat("check p >= CIF(50) in every draw:", pge, "\n"); stopifnot(pge)
cmono <- all(sapply(ORDER, function(o) all(CIF[[o]][, , 2] >= CIF[[o]][, , 1] - 1e-12 & CIF[[o]][, , 3] >= CIF[[o]][, , 2] - 1e-12))); cat("check CIF non-decreasing in t:", cmono, "\n"); stopifnot(cmono)
# independent integral in t (no change of variable), draws with all alpha >= 1 (no singularity at 0), same pieces
tsp <- function(a, r, Tm) { ed <- c(0, HOR); n2 <- round(log2(Tm / 50)); if (n2 > 0) ed <- c(ed, 50 * 2^seq_len(n2)); K <- length(a)
  vapply(seq_len(K), function(k) { f <- function(t) a[k] * r[k] * t^(a[k] - 1) * exp(-as.vector(outer(t, a, "^") %*% r)); sum(vapply(seq_len(length(ed) - 1L), function(j) stats::integrate(f, ed[j], ed[j + 1L], rel.tol = 1e-10, abs.tol = 1e-14, subdivisions = 500L)$value, 0)) }, 0) }
dt <- 0; nt <- 0L
for (o in ORDER) { pr <- pars_of(m, o, seq_len(nd)); ok <- which(apply(pr$A, 1, min) >= 1); ok <- head(ok, 8L); for (i in ok) { dt <- max(dt, max(abs(tsp(pr$A[i, ], pr$R[i, ], TT[[o]][i]) - P[[o]][i, ]))); nt <- nt + 1L } }
cat(sprintf("check independent t-space integral (draws with all alpha >= 1; %d draws): max |difference| %.2e (limit 1e-7)\n", nt, dt)); stopifnot(nt > 20L, dt < 1e-7)
tr3 <- fread(file.path(RUN_OUT_DIR, "analysis", "3_one_stay", "3_03_cif_by_transition.csv"))
tr <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(seq_along(DEST[[o]]), function(k) as.data.table(c(list(origin = o, dest = DEST[[o]][k], n_exits = length(DEST[[o]])), qf(P[[o]][, k])))))))
fwrite(tr, file.path(OUT, "3_04_share_by_transition.csv"))
cf <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(seq_along(DEST[[o]]), function(k) rbindlist(lapply(seq_along(HOR), function(j) as.data.table(c(list(origin = o, dest = DEST[[o]][k], horizon = HOR[j]), setNames(qf(CIF[[o]][, k, j]), c("new_point", "new_median", "new_lo", "new_hi"))))))))))
cf <- merge(cf, tr3[, .(origin, dest, horizon, old_point = point, old_median = median, old_lo = lo, old_hi = hi)], by = c("origin", "dest", "horizon"), all = TRUE)
stopifnot(!anyNA(cf)); cf[, `:=`(diff_point = new_point - old_point, diff_median = new_median - old_median)]; fwrite(cf, file.path(OUT, "3_04_check_row3.csv"))
cat(sprintf("check CIF(10/25/50) against row 3 (%d cells): max |difference| point %.2e, draw median %.2e%s\n", nrow(cf), cf[, max(abs(diff_point))], cf[, max(abs(diff_median))], if (TEST) " (test mode: draws differ, median not compared)" else ""))
stopifnot(cf[, max(abs(diff_point))] < 1e-8); if (!TEST) stopifnot(cf[, max(abs(diff_median))] < 1e-8)
lim <- rbindlist(lapply(ORDER, function(o) data.table(origin = o, T_point = TT[[o]][1], T_median = median(TT[[o]][-1]), T_max = max(TT[[o]]), S_T_max = max(ST[[o]]), max_abs_sum_dev = max(abs(rowSums(P[[o]]) + ST[[o]] - 1)))))
fwrite(lim, file.path(OUT, "3_04_integration_limits.csv"))

# ---- tables ---------------------------------------------------------------------------------------------------------------------------------------------------
CF <- array(NA_real_, c(nd, 13, 13), dimnames = list(NULL, ORDER, ORDER))                       # draws x origin x destination; NA = no such transition
for (o in ORDER) for (k in seq_along(DEST[[o]])) CF[, o, DEST[[o]][k]] <- P[[o]][, k]
gdef <- rbindlist(list(data.table(grouping = "all states", group = "all 13 states", origin = ORDER), data.table(grouping = "thermal group", group = GRP[ORDER], origin = ORDER),
                       data.table(grouping = "shade tolerance", group = TOL_GROUP[ORDER], origin = ORDER)[!is.na(group)]))
GORD <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")
gs <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) rbindlist(lapply(ORDER, function(d) { has <- g$origin[!is.na(CF[1, g$origin, d])]
  if (!length(has)) return(NULL); v <- if (length(has) == 1L) CF[, has, d] else apply(CF[, has, d, drop = FALSE], 1, median)
  as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_group = nrow(g), dest = d, n_origins = length(has)), qf(v))) }))))
gs <- gs[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD), match(dest, ORDER))]; fwrite(gs, file.path(OUT, "3_04_share_origin_group_to_state.csv"))
mt <- rbindlist(lapply(ORDER, function(o) { d <- DEST[[o]]; ty <- if (o == "regen") rep("out of regen", length(d)) else ifelse(d == "regen", "into regen", "between states")
  rbindlist(lapply(unique(ty), function(tp) { v <- if (sum(ty == tp) == 1L) P[[o]][, ty == tp] else rowSums(P[[o]][, ty == tp, drop = FALSE]); as.data.table(c(list(origin = o, type = tp, n_transitions = sum(ty == tp)), qf(v))) })) }))
mt[, type := factor(type, levels = c("into regen", "out of regen", "between states"))]; setorder(mt, type, origin); fwrite(mt, file.path(OUT, "3_04_share_by_move_type.csv"))
DGORD <- c("regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")
DG <- rbindlist(list(data.table(dgrouping = "thermal group", dgroup = GRP[ORDER], dest = ORDER), data.table(dgrouping = "shade tolerance", dgroup = TOL_GROUP[ORDER], dest = ORDER)[!is.na(dgroup)]))
DG[, key := paste(dgrouping, dgroup, sep = ": ")]; DGK <- unique(DG[, .(dgrouping, dgroup, key)])
CD <- array(NA_real_, c(nd, 13, nrow(DGK)), dimnames = list(NULL, ORDER, DGK$key))             # draws x origin x destination group; NA = no transition into the group
for (o in ORDER) for (q in seq_len(nrow(DGK))) { k <- which(DEST[[o]] %in% DG[key == DGK$key[q], dest]); if (length(k)) CD[, o, q] <- if (length(k) == 1L) P[[o]][, k] else rowSums(P[[o]][, k, drop = FALSE]) }
qt <- which(startsWith(DGK$key, "thermal group")); dev2 <- max(sapply(ORDER, function(o) max(abs(rowSums(CD[, o, qt], na.rm = TRUE) + ST[[o]] - 1))))
cat(sprintf("check sum over the thermal destination groups + S(T) = 1 (all draws): max |difference| %.2e\n", dev2)); stopifnot(dev2 < 1e-7)
od <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(seq_len(nrow(DGK)), function(q) { if (is.na(CD[1, o, q])) return(NULL)
  as.data.table(c(list(origin = o, dgrouping = DGK$dgrouping[q], dgroup = DGK$dgroup[q], n_dest_in_group = sum(DEST[[o]] %in% DG[key == DGK$key[q], dest])), qf(CD[, o, q]))) }))))
od <- od[order(match(dgrouping, c("thermal group", "shade tolerance")), match(dgroup, DGORD), match(origin, ORDER))]; fwrite(od, file.path(OUT, "3_04_share_origin_to_dest_group.csv"))
gg <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) rbindlist(lapply(seq_len(nrow(DGK)), function(q) {
  if (g$grouping[1] != "all states" && g$grouping[1] != DGK$dgrouping[q]) return(NULL); has <- g$origin[!is.na(CD[1, g$origin, q])]; if (!length(has)) return(NULL)
  v <- if (length(has) == 1L) CD[, has, q] else apply(CD[, has, q, drop = FALSE], 1, median)
  as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_group = nrow(g), dgrouping = DGK$dgrouping[q], dgroup = DGK$dgroup[q], n_origins = length(has)), qf(v))) }))))
gg <- gg[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD), match(dgrouping, c("thermal group", "shade tolerance")), match(dgroup, DGORD))]
fwrite(gg, file.path(OUT, "3_04_share_origin_group_to_dest_group.csv"))
cat("\nIntegration limits (T in years):\n"); print(lim[, .(origin, T_point, T_median, T_max, S_T_max = signif(S_T_max, 2), max_abs_sum_dev = signif(max_abs_sum_dev, 2))])
cat("\nThree largest destinations per origin (point / median / 95% interval):\n"); print(tr[order(origin, -point), head(.SD, 3), by = origin][, .(origin, dest, point = round(point, 3), median = round(median, 3), lo = round(lo, 3), hi = round(hi, 3))], nrow = 50)
cat("\nType of move (point / median / interval):\n"); print(mt[, .(origin, type, n_transitions, point = round(point, 3), median = round(median, 3), lo = round(lo, 3), hi = round(hi, 3))])

# ---- figures --------------------------------------------------------------------------------------------------------------------------------------------
YL <- "Share of exits to this state"; COL <- "#08306b"
tr[, `:=`(o = factor(lab(origin), levels = rev(lab(ORDER))), d = factor(lab(dest), levels = lab(ORDER)))]
hm <- CJ(origin = ORDER, dest = ORDER); hm <- merge(hm, tr[, .(origin, dest, median)], by = c("origin", "dest"), all.x = TRUE)
hm[, `:=`(o = factor(lab(origin), levels = rev(lab(ORDER))), d = factor(lab(dest), levels = lab(ORDER)), txt = ifelse(is.na(median), "", ifelse(median < 0.005, "<0.01", sprintf("%.2f", median))))]
pH <- ggplot(hm, aes(d, o, fill = median)) + geom_tile(colour = "white") + geom_text(aes(label = txt, colour = !is.na(median) & median > 0.5), size = 2.4, show.legend = FALSE) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_gradient(low = "white", high = COL, limits = c(0, 1), na.value = "grey93", name = YL) + labs(x = "To", y = "From") + theme(axis.text.x = element_text(angle = 50, hjust = 1), panel.grid = element_blank(), legend.position = "right")
ggsave(file.path(OUT, "3_04_heatmap.png"), pH, width = 8.5, height = 6, dpi = 200); ggsave(file.path(OUT, "3_04_heatmap.pdf"), pH, width = 8.5, height = 6)
gs[, `:=`(d = factor(lab(dest), levels = lab(ORDER)), panel = factor(ifelse(grouping == "all states", "From all states", paste0("From ", group)), levels = unique(ifelse(grouping == "all states", "From all states", paste0("From ", group)))))]
pG <- ggplot(gs[!(grouping == "shade tolerance" & group == "regen")], aes(d, point)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = COL, size = 0.25, linewidth = 0.4) + facet_wrap(~panel, ncol = 3) +
  labs(x = "To", y = YL, title = "Median over the group's origin states that have the transition") + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 6.5))
ggsave(file.path(OUT, "3_04_by_origin_group_to_state.png"), pG, width = 10, height = 8, dpi = 200); ggsave(file.path(OUT, "3_04_by_origin_group_to_state.pdf"), pG, width = 10, height = 8)
mt[, panel := factor(paste("From:", lab(origin)), levels = paste("From:", lab(ORDER)))]
pM <- ggplot(mt, aes(type, point)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = COL, size = 0.3, linewidth = 0.45) + facet_wrap(~panel, ncol = 4, scales = "free_x") +
  labs(x = "To (type of move)", y = "Share of exits by this type of move") + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(OUT, "3_04_by_move_type.png"), pM, width = 10, height = 9, dpi = 200); ggsave(file.path(OUT, "3_04_by_move_type.pdf"), pM, width = 10, height = 9)
YD <- "Share of exits to this group of states"; od[, panel := factor(paste("From:", lab(origin)), levels = paste("From:", lab(ORDER)))]
for (ty in c("thermal group", "shade tolerance")) { nm <- if (ty == "thermal group") "thermal" else "tolerance"; dd <- od[dgrouping == ty][, d := factor(dgroup, levels = DGORD)]
  p <- ggplot(dd, aes(d, point)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = COL, size = 0.25, linewidth = 0.4) + facet_wrap(~panel, ncol = 4, scales = "free_x") +
    labs(x = sprintf("To (destination %s)", ty), y = YD) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7))
  ggsave(file.path(OUT, sprintf("3_04_by_dest_group_%s.png", nm)), p, width = 10, height = 9, dpi = 200); ggsave(file.path(OUT, sprintf("3_04_by_dest_group_%s.pdf", nm)), p, width = 10, height = 9)
  gd <- gg[dgrouping == ty][, `:=`(d = factor(dgroup, levels = DGORD), panel = factor(ifelse(grouping == "all states", "From all states", paste0("From ", group)), levels = unique(ifelse(grouping == "all states", "From all states", paste0("From ", group)))))]
  p2 <- ggplot(gd, aes(d, point)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = COL, size = 0.25, linewidth = 0.4) + facet_wrap(~panel, ncol = 3) +
    labs(x = "To", y = YD, title = paste("Origin groups to destination groups:", ty))
  ggsave(file.path(OUT, sprintf("3_04_by_origin_group_to_dest_group_%s.png", nm)), p2, width = 9, height = 6, dpi = 200); ggsave(file.path(OUT, sprintf("3_04_by_origin_group_to_dest_group_%s.pdf", nm)), p2, width = 9, height = 6) }
cat("outputs written to", OUT, "\n")
