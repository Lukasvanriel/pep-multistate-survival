# ==============================================================================
# 3_03_leaving.R -- Chapter 2 analysis, section 3 (Step 2: one stay in a state), row 3: chance of leaving to each destination by 10/25/50 y.
# Run from the project root:  Rscript R/analysis/3_03_leaving.R
#
# Question: where do stands go, and when? Quantity: cumulative incidence CIF_ij(t) = integral from 0 to t of S_i(u) h_ij(u) du, from entry (time in state 0), all exits of the state competing,
#   at the reference stand (undisturbed, GDD, CMI, soil z = 0), the same for all 13 states (plan, Conventions "Step 2 design"). No driver is varied (row 6). t = 10, 25, 50 y.
# Method (Lukas, 19 Nov: integrate(), no step size): S_i(u) exact; CIF by stats::integrate() in the pieces [0,10], [10,25], [25,50] (rel.tol 1e-10), per exit and per draw. No time grid.
#   Exact change of variable per exit, w = u^alpha_k (dH_k = r_k dw): the integrand u^(alpha-1) is singular at 0 and integrate() fails for draws with alpha < 0.1 (4 of 2,000 draws, diagnosed 19 Nov).
# Uncertainty: the same 2,000 joint draws as rows 1-2 (seed 20261118, alpha <= 0 redrawn); reported: point estimate (pooled parameters), median over the draws, 95% interval over the draws.
# Grouping (Lukas, 19 Nov): per transition (origin -> destination) as the base; origin groups (thermal GRP, shade tolerance TOL_GROUP; other_temperate none) for each destination state: the
#   group value is the median over the group's origin states that HAVE that transition (option a; no structural zeros), taken in every draw; n_origins is given. Type of move (into regen,
#   out of regen, between states) per origin: the CIFs of the origin's transitions of that type added up (brief section 5).
# Checks (script stops otherwise): closed form for one exit and for two exits with equal alpha (1e-8); S_i(t) + sum_j CIF_ij(t) = 1 in every draw (1e-7); CIF non-decreasing in t; point
#   estimates against the old B1b_probability_at_50y.csv and B1_curves_point.csv (GDD 0, undisturbed; old: 500 draws, 0.1-y midpoint rule; difference reported).
# Outputs: data-output/<RUN_TAG>/analysis/3_one_stay/3_03_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here); library(parallel) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE); options(width = 200)
N_DRAW <- 2000L; SEED <- 20261118L; HOR <- c(10, 25, 50)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
m <- load_model(n_draw = N_DRAW, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER))
qf <- function(x) list(point = x[1], median = median(x[-1]), lo = unname(quantile(x[-1], 0.025)), hi = unname(quantile(x[-1], 0.975)))

# ---- CIF per origin: array draws x exits x horizons --------------------------------------------------------------------------------------------------------------
cif_origin <- function(m, o, hor = HOR) {
  lbs <- m$EX[[o]]$lb; stopifnot(length(lbs) > 0); X <- lapply(lbs, function(lb) m$PAR[[lb]])
  A <- do.call(cbind, lapply(X, function(x) x[, "alpha"])); R <- do.call(cbind, lapply(X, function(x) exp(x[, "b0y"]))); n <- nrow(A); K <- length(lbs); br <- c(0, hor)
  out <- array(0, c(n, K, length(hor)))
  for (i in seq_len(n)) { a <- A[i, ]; r <- R[i, ]
    for (k in seq_len(K)) { rk <- r[k]; ex <- a / a[k]; Wb <- br^a[k]; cum <- 0                    # exact change of variable w = u^alpha_k: dH_k = r_k dw (removes the u^(alpha-1) singularity at 0)
      f <- function(w) rk * exp(-as.vector(outer(w, ex, "^") %*% r))
      for (p in seq_along(hor)) { cum <- cum + stats::integrate(f, Wb[p], Wb[p + 1], rel.tol = 1e-10, abs.tol = 1e-14, subdivisions = 500L)$value; out[i, k, p] <- cum } } }
  out }
cores <- max(1L, min(parallel::detectCores() - 1L, 6L)); t0 <- Sys.time()
CL <- mclapply(setNames(ORDER, ORDER), function(o) cif_origin(m, o), mc.cores = cores)
bad <- vapply(CL, function(x) inherits(x, "try-error") || !is.array(x), TRUE); if (any(bad)) stop("integration failed for: ", paste(names(CL)[bad], collapse = ", "), "\n", CL[bad][[1]])
cat(sprintf("integrals done (%.0f s, %d cores)\n", as.numeric(Sys.time() - t0, units = "secs"), cores))
nd <- 1L + N_DRAW; DEST <- lapply(ORDER, function(o) S[m$EX[[o]]$to]); names(DEST) <- ORDER
stopifnot(all(vapply(ORDER, function(o) !(o %in% DEST[[o]]), TRUE)), all(is.finite(unlist(CL))), all(unlist(CL) >= 0))

# ---- checks -----------------------------------------------------------------------------------------------------------------------------------------------
Sdraw <- function(o) { Hs <- 0; for (lb in m$EX[[o]]$lb) { X <- m$PAR[[lb]]; Hs <- Hs + exp(X[, "b0y"]) %o% (HOR^0) * outer(rep(1, nrow(X)), HOR)^X[, "alpha"] }; exp(-Hs) }  # draws x 3
dev <- max(sapply(ORDER, function(o) max(abs(Sdraw(o) + apply(CL[[o]], c(1, 3), sum) - 1))))
cat(sprintf("check S + sum CIF = 1 (all draws, 13 states x 3 horizons): max |difference| %.2e (limit 1e-7)\n", dev)); stopifnot(dev < 1e-7)
mono <- all(sapply(ORDER, function(o) all(CL[[o]][, , 2] >= CL[[o]][, , 1] - 1e-12 & CL[[o]][, , 3] >= CL[[o]][, , 2] - 1e-12))); cat("check CIF non-decreasing in t:", mono, "\n"); stopifnot(mono)
fake <- function(al, rate) { PAR <- list(); EX <- list(x = list(lb = paste0("e", seq_along(al)), to = seq_along(al))); for (k in seq_along(al)) PAR[[paste0("e", k)]] <- cbind(alpha = al[k], b0y = log(rate[k])); list(PAR = PAR, EX = EX) }
f1 <- cif_origin(fake(1.5, 0.01), "x")[1, 1, ]; f2 <- cif_origin(fake(0.7, 0.05), "x")[1, 1, ]; f3 <- cif_origin(fake(c(1.3, 1.3), c(0.004, 0.006)), "x")[1, , ]
e1 <- 1 - exp(-0.01 * HOR^1.5); e2 <- 1 - exp(-0.05 * HOR^0.7); e3 <- rbind(0.4, 0.6) %*% t(1 - exp(-0.01 * HOR^1.3)); e3 <- rbind(0.4 * (1 - exp(-0.01 * HOR^1.3)), 0.6 * (1 - exp(-0.01 * HOR^1.3)))
dc <- c(max(abs(f1 - e1)), max(abs(f2 - e2)), max(abs(f3 - e3))); cat(sprintf("check closed form (single exit alpha 1.5, single exit alpha 0.7, two exits equal alpha): max |difference| %.1e, %.1e, %.1e\n", dc[1], dc[2], dc[3])); stopifnot(max(dc) < 1e-8)

# ---- tables ---------------------------------------------------------------------------------------------------------------------------------------------------
tr <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(seq_along(DEST[[o]]), function(k) rbindlist(lapply(seq_along(HOR), function(j)
  as.data.table(c(list(origin = o, dest = DEST[[o]][k], horizon = HOR[j]), qf(CL[[o]][, k, j])))))))))
fwrite(tr, file.path(OUT, "3_03_cif_by_transition.csv"))
CF <- array(NA_real_, c(nd, 13, 13, 3), dimnames = list(NULL, ORDER, ORDER, HOR))                 # draws x origin x destination x horizon; NA = no such transition
for (o in ORDER) for (k in seq_along(DEST[[o]])) CF[, o, DEST[[o]][k], ] <- CL[[o]][, k, ]
# old work
ob <- fread(file.path(FIG_DIR, "B", "B1b_probability_at_50y.csv")); mb <- merge(ob, tr[horizon == 50, .(origin, dest, new = point)], by = c("origin", "dest"), all = TRUE)
cat(sprintf("check old B1b at 50 y: %d transitions in old, %d in new, %d matched; max |difference| %.2e\n", nrow(ob), nrow(tr[horizon == 50]), mb[!is.na(est) & !is.na(new), .N], mb[, max(abs(est - new), na.rm = TRUE)]))
oc <- fread(file.path(FIG_DIR, "B", "B1_curves_point.csv"))[dist == "none" & zg == 0 & t %in% HOR]
oc <- melt(oc, id.vars = c("t", "origin"), measure.vars = ORDER, variable.name = "dest", value.name = "old", variable.factor = FALSE)[!is.na(old)]
mc <- merge(oc, tr[, .(origin, dest, t = horizon, new = point)], by = c("origin", "dest", "t"), all = TRUE); cat(sprintf("check old B1_curves_point at 10/25/50 y: %d cells matched; max |difference| %.2e; cells only in one: %d\n", mc[!is.na(old) & !is.na(new), .N], mc[, max(abs(old - new), na.rm = TRUE)], mc[is.na(old) | is.na(new), .N]))
fwrite(mc[, .(origin, dest, horizon = t, old, new, diff = new - old)], file.path(OUT, "3_03_check_old_B1.csv"))

# groups of origin states, per destination (option a)
gdef <- rbindlist(list(data.table(grouping = "all states", group = "all 13 states", origin = ORDER), data.table(grouping = "thermal group", group = GRP[ORDER], origin = ORDER),
                       data.table(grouping = "shade tolerance", group = TOL_GROUP[ORDER], origin = ORDER)[!is.na(group)]))
GORD <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")
gs <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) rbindlist(lapply(ORDER, function(d) { has <- g$origin[!is.na(CF[1, g$origin, d, 1])]
  if (!length(has)) return(NULL); rbindlist(lapply(seq_along(HOR), function(j) { v <- if (length(has) == 1L) CF[, has, d, j] else apply(CF[, has, d, j, drop = FALSE], 1, median)
    as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_group = nrow(g), dest = d, n_origins = length(has), horizon = HOR[j]), qf(v))) })) }))))
gs <- gs[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD), match(dest, ORDER), horizon)]; fwrite(gs, file.path(OUT, "3_03_cif_origin_group_to_state.csv"))
# type of move per origin
mt <- rbindlist(lapply(ORDER, function(o) { d <- DEST[[o]]; ty <- if (o == "regen") rep("out of regen", length(d)) else ifelse(d == "regen", "into regen", "between states")
  rbindlist(lapply(unique(ty), function(tp) rbindlist(lapply(seq_along(HOR), function(j) { v <- if (sum(ty == tp) == 1L) CL[[o]][, ty == tp, j] else rowSums(CL[[o]][, ty == tp, j, drop = FALSE])
    as.data.table(c(list(origin = o, type = tp, n_transitions = sum(ty == tp), horizon = HOR[j]), qf(v))) })))) }))
mt[, type := factor(type, levels = c("into regen", "out of regen", "between states"))]; setorder(mt, type, origin); fwrite(mt, file.path(OUT, "3_03_cif_by_move_type.csv"))
# destination groups: an origin's CIFs into the destination group added up (per draw); origin groups: median over the group's origin states that have a transition into the destination group (option a).
# Same grouping type on both sides (thermal -> thermal, shade tolerance -> shade tolerance); "all states" with both.
DGORD <- c("regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant")
DG <- rbindlist(list(data.table(dgrouping = "thermal group", dgroup = GRP[ORDER], dest = ORDER), data.table(dgrouping = "shade tolerance", dgroup = TOL_GROUP[ORDER], dest = ORDER)[!is.na(dgroup)]))
DG[, key := paste(dgrouping, dgroup, sep = ": ")]; DGK <- unique(DG[, .(dgrouping, dgroup, key)])
CD <- array(NA_real_, c(nd, 13, nrow(DGK), 3), dimnames = list(NULL, ORDER, DGK$key, HOR))      # draws x origin x destination group x horizon; NA = no transition into the group
for (o in ORDER) for (q in seq_len(nrow(DGK))) { k <- which(DEST[[o]] %in% DG[key == DGK$key[q], dest]); if (length(k)) for (j in seq_along(HOR)) CD[, o, q, j] <- if (length(k) == 1L) CL[[o]][, k, j] else rowSums(CL[[o]][, k, j, drop = FALSE]) }
qt <- which(startsWith(DGK$key, "thermal group"))
dev2 <- max(sapply(ORDER, function(o) max(abs(Sdraw(o) + sapply(1:3, function(j) rowSums(CD[, o, qt, j], na.rm = TRUE)) - 1))))
cat(sprintf("check S + sum over thermal destination groups = 1 (all draws): max |difference| %.2e\n", dev2)); stopifnot(dev2 < 1e-7)
od <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(seq_len(nrow(DGK)), function(q) { if (is.na(CD[1, o, q, 1])) return(NULL)
  rbindlist(lapply(seq_along(HOR), function(j) as.data.table(c(list(origin = o, dgrouping = DGK$dgrouping[q], dgroup = DGK$dgroup[q], n_dest_in_group = sum(DEST[[o]] %in% DG[key == DGK$key[q], dest]), horizon = HOR[j]), qf(CD[, o, q, j]))))) }))))
od <- od[order(match(dgrouping, c("thermal group", "shade tolerance")), match(dgroup, DGORD), match(origin, ORDER), horizon)]; fwrite(od, file.path(OUT, "3_03_cif_origin_to_dest_group.csv"))
gg <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) rbindlist(lapply(seq_len(nrow(DGK)), function(q) {
  if (g$grouping[1] != "all states" && g$grouping[1] != DGK$dgrouping[q]) return(NULL); has <- g$origin[!is.na(CD[1, g$origin, q, 1])]; if (!length(has)) return(NULL)
  rbindlist(lapply(seq_along(HOR), function(j) { v <- if (length(has) == 1L) CD[, has, q, j] else apply(CD[, has, q, j, drop = FALSE], 1, median)
    as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_group = nrow(g), dgrouping = DGK$dgrouping[q], dgroup = DGK$dgroup[q], n_origins = length(has), horizon = HOR[j]), qf(v))) })) }))))
gg <- gg[order(match(grouping, c("all states", "thermal group", "shade tolerance")), match(group, GORD), match(dgrouping, c("thermal group", "shade tolerance")), match(dgroup, DGORD), horizon)]
fwrite(gg, file.path(OUT, "3_03_cif_origin_group_to_dest_group.csv"))
cat("\nCIF at 50 y, point / median / 95% interval, largest destination per origin:\n"); print(tr[horizon == 50][order(origin, -point), head(.SD, 1), by = origin][, .(origin, dest, point = round(point, 3), median = round(median, 3), lo = round(lo, 3), hi = round(hi, 3))])
cat("\nType of move at 50 y:\n"); print(mt[horizon == 50, .(origin, type, n_transitions, point = round(point, 3), median = round(median, 3), lo = round(lo, 3), hi = round(hi, 3))][order(type, origin)])

# ---- figures --------------------------------------------------------------------------------------------------------------------------------------------
HC <- c("10 y" = "#9ecae1", "25 y" = "#4292c6", "50 y" = "#08306b"); YL <- "Chance of leaving to this state"; hz <- function(x) factor(sprintf("%g y", x), levels = names(HC))
tr[, `:=`(hz = hz(horizon), o = factor(paste("From:", lab(origin)), levels = paste("From:", lab(ORDER))), d = factor(lab(dest), levels = lab(ORDER)))]
pA <- ggplot(tr, aes(d, point, colour = hz)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7), size = 0.2, linewidth = 0.35) + facet_wrap(~o, ncol = 4, scales = "free_x") +
  scale_colour_manual(values = HC, name = "Years from entry") + labs(x = "To", y = YL) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 6.5), legend.position = "bottom")
ggsave(file.path(OUT, "3_03_by_transition.png"), pA, width = 10, height = 9, dpi = 200); ggsave(file.path(OUT, "3_03_by_transition.pdf"), pA, width = 10, height = 9)
gs[, `:=`(hz = hz(horizon), d = factor(lab(dest), levels = lab(ORDER)), panel = factor(ifelse(grouping == "all states", "From all states", paste0("From ", group)), levels = unique(ifelse(grouping == "all states", "From all states", paste0("From ", group)))))]
pG <- ggplot(gs[!(grouping == "shade tolerance" & group == "regen")], aes(d, point, colour = hz)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7), size = 0.2, linewidth = 0.35) + facet_wrap(~panel, ncol = 3) +
  scale_colour_manual(values = HC, name = "Years from entry") + labs(x = "To", y = YL, title = "Median over the group's origin states that have the transition") + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 6.5), legend.position = "bottom")
ggsave(file.path(OUT, "3_03_by_origin_group_to_state.png"), pG, width = 10, height = 8, dpi = 200); ggsave(file.path(OUT, "3_03_by_origin_group_to_state.pdf"), pG, width = 10, height = 8)
mt[, `:=`(hz = hz(horizon), panel = factor(paste("From:", lab(origin)), levels = paste("From:", lab(ORDER))))]
pM <- ggplot(mt, aes(type, point, colour = hz)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7), size = 0.25, linewidth = 0.4) + facet_wrap(~panel, ncol = 4, scales = "free_x") +
  scale_colour_manual(values = HC, name = "Years from entry") + labs(x = "To (type of move)", y = "Chance of leaving by this type of move") + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom")
ggsave(file.path(OUT, "3_03_by_move_type.png"), pM, width = 10, height = 9, dpi = 200); ggsave(file.path(OUT, "3_03_by_move_type.pdf"), pM, width = 10, height = 9)
YD <- "Chance of leaving to this group of states"; od[, `:=`(hz = hz(horizon), panel = factor(paste("From:", lab(origin)), levels = paste("From:", lab(ORDER))))]
for (ty in c("thermal group", "shade tolerance")) { nm <- if (ty == "thermal group") "thermal" else "tolerance"; dd <- od[dgrouping == ty][, d := factor(dgroup, levels = DGORD)]
  p <- ggplot(dd, aes(d, point, colour = hz)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7), size = 0.2, linewidth = 0.35) + facet_wrap(~panel, ncol = 4, scales = "free_x") +
    scale_colour_manual(values = HC, name = "Years from entry") + labs(x = sprintf("To (destination %s)", ty), y = YD) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7), legend.position = "bottom")
  ggsave(file.path(OUT, sprintf("3_03_by_dest_group_%s.png", nm)), p, width = 10, height = 9, dpi = 200); ggsave(file.path(OUT, sprintf("3_03_by_dest_group_%s.pdf", nm)), p, width = 10, height = 9)
  gd <- gg[dgrouping == ty][, `:=`(hz = hz(horizon), d = factor(dgroup, levels = DGORD), panel = factor(ifelse(grouping == "all states", "From all states", paste0("From ", group)), levels = unique(ifelse(grouping == "all states", "From all states", paste0("From ", group)))))]
  p2 <- ggplot(gd, aes(d, point, colour = hz)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7), size = 0.25, linewidth = 0.4) + facet_wrap(~panel, ncol = 3) +
    scale_colour_manual(values = HC, name = "Years from entry") + labs(x = "To", y = YD, title = paste("Origin groups to destination groups:", ty)) + theme(legend.position = "bottom")
  ggsave(file.path(OUT, sprintf("3_03_by_origin_group_to_dest_group_%s.png", nm)), p2, width = 9, height = 6, dpi = 200); ggsave(file.path(OUT, sprintf("3_03_by_origin_group_to_dest_group_%s.pdf", nm)), p2, width = 9, height = 6) }
cat("outputs written to", OUT, "\n")
