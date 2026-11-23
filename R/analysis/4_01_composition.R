# ==============================================================================
# 4_01_composition.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 1: composition at 10 / 25 / 50 y.
# Run from the project root:  Rscript R/analysis/4_01_composition.R      (reads only; does NOT simulate)
#
# Question: where is a stand after several moves? Quantity: occupancy P_ij(t), probability of being in state j at t = 10 / 25 / 50 y for a stand that starts in state i
# (time in state 0), all moves followed (simulation of the semi-Markov process with time since disturbance, plan Step 3 design (5)).
# Scenarios (plan Step 3 design (1), (4)): reference (undisturbed, GDD, CMI, soil z = 0) and GDD -1 / +1 SD; set `reference_gdd` of 4_00_simulate.R.
# Input: data-output/<RUN_TAG>/analysis/4_process/sim/sim_reference_gdd_{reference,gdd_m1,gdd_p1}.rds (+ manifest); field `occ` (draws x 13 destination states x 3 horizons, counts of
#   stands out of n = 1,000; row 1 = point estimate, rows 2-2001 = the 2,000 joint draws of Steps 1-2) and field `stay`, `fexit` (first stay, used in checks only).
# Uncertainty (design (6)): point = row 1; median and 2.5-97.5 percentiles over the 2,000 draws (the interval contains the Monte Carlo noise of the stands; no deconvolution).
# Effects (R1.8): GDD -1 / +1 minus reference as paired differences per draw (the runs share random numbers and the draw rows), percentage points.
# Groups (R1.9; R/00_groups.R via the saved group lists): start groups thermal (boreal, pioneer, temperate, regen) and tolerance (intolerant, intermediate, tolerant; regen and
#   other_temperate have no start group); start-group value = median over the group's start states, per draw. Destination = sum over the destination group's states, per draw:
#   thermal boreal / pioneer / temperate / regen; tolerance intolerant / intermediate / tolerant / other_temperate / regen (regen column added, Lukas 23 Nov, so rows sum to 1).
#   A median over start states does not give columns that sum to exactly 1: the row sums are reported (4_01_group_rowsums.csv).
# Monte Carlo error (Lukas 23 Nov): per draw, binomial SE = sqrt(P (1 - P) / n) of every cell; reported per cell: SE of the point row, median and max over draws, and mc_var_share =
#   mean over draws of the binomial variance / variance of P over draws (the share of the spread across draws that is Monte Carlo noise). Start-group cells: the SE of the state(s)
#   that give the median in that draw (odd number of states: that state's SE; even: sqrt(SE_a^2 + SE_b^2) / 2; selection noise ignored, so approximate). Differences: unpaired bound
#   sqrt(SE_a^2 + SE_b^2); it overstates the true error (common random numbers); stand-level data are not saved, so the exact value cannot be computed.
# Checks (written to 4_01_checks.csv; script stops if one fails): files and manifest as expected (n, draws, seed, scenario values, states); occupancy sums to n in every draw, start
#   state, horizon and scenario; stay + first moves = n; never-left <= occupancy of the start state; P within [0, 1] and SE <= 0.5 / sqrt(n); first stay against Step 2
#   (`3_01_stay_by_state.csv` reference, `3_06_scenarios/6a/6a_S_by_state.csv` GDD -1 / +1: point row |z| < 5; draw median within 4 SE of the difference of two independent medians, SE from both spreads and the count resolution, since the draws are not row-aligned with Steps 1-2); start-group medians recomputed by a second code path.
# Comparison with the old set C (R/17_figures_C.R; figures/C/C1_occupancy_none_z{-1,+0,+1}.csv: same quantity, undisturbed, GDD -1 / 0 / +1, 1-y steps, probability mass propagated, point estimate `est`, 100 draws):
#   point occupancy at 10 / 25 / 50 y against C1, REPORTED not tested (4_01_compare_C1*.csv): differences contain the Monte Carlo noise of the point row (1,000 stands; z = difference / binomial SE at the C1 value) and the step size (0.1 y here, 1 y in C).
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_01_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
SIM <- file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); STEP2 <- file.path(RUN_OUT_DIR, "analysis", "3_one_stay")
options(width = 200)
HOR <- c("10", "25", "50"); SCN <- c(reference = "reference", gdd_m1 = "gdd_m1", gdd_p1 = "gdd_p1"); ZG <- c(reference = 0, gdd_m1 = -1, gdd_p1 = 1)
ND <- 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }

# ---- read -----------------------------------------------------------------------------------------------------------------------------------------------------
rd <- lapply(SCN, function(id) readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", id))))
man <- fread(file.path(SIM, "sim_reference_gdd_manifest.csv"))
N <- rd$reference$settings$n
ck("manifest: 3 scenarios, 2,000 draws x 1,000 stands, zg = 0 / -1 / 1, zc = zs = 0, undisturbed", nrow(man) == 3L && all(man$n_draw == ND) && all(man$n_stands == N) && identical(as.numeric(man[match(SCN, scenario), zg]), as.numeric(ZG)) &&
   all(man$zc == 0) && all(man$zs == 0) && all(man$dist == "none"), paste(man$scenario, collapse = ","))
ck("files: n, n_draw, seed, block, rows, starts, zg equal the manifest in all three files", all(vapply(names(SCN), function(s) { x <- rd[[s]]$settings
   x$n == 1000L && x$n_draw == ND && identical(x$seed, 20261118L) && x$block == 25L && identical(as.integer(x$rows), 1:NR) && identical(x$starts, ORDER) && x$scn$zg == ZG[[s]] && x$scn$zc == 0 && x$scn$zs == 0 && x$scn$dist == "none" && identical(x$fields, "all") }, logical(1))))
ck("files: same seed and block in all three (common random numbers)", length(unique(vapply(rd, function(x) paste(x$settings$seed, x$settings$block), ""))) == 1L)
GRPS <- rd$reference$groups$groups
ck("groups: saved lists (state names) equal R/00_groups.R", all(vapply(names(GRPS), function(g) { k <- sub("^[a-z]+: ", "", g); v <- if (startsWith(g, "thermal")) GRP else TOL_GROUP
   is.character(GRPS[[g]]) && setequal(GRPS[[g]], names(v)[!is.na(v) & v == k]) }, logical(1))))

P <- array(NA_real_, c(NR, NS, NS, 3L, 3L), dimnames = list(NULL, start = ORDER, dest = ORDER, hor = HOR, scn = names(SCN)))   # draws (row 1 = point) x start x destination x horizon x scenario
STAY <- array(NA_real_, c(NR, NS, 3L, 3L), dimnames = list(NULL, start = ORDER, hor = HOR, scn = names(SCN))); FEX <- numeric(0); okfe <- TRUE; okdim <- TRUE; okle <- TRUE
for (s in names(SCN)) for (st in ORDER) { r <- rd[[s]]$res[[st]]; o <- r$occ
  okdim <- okdim && identical(dim(o), c(NR, NS, 3L)) && identical(dimnames(o)[[2]], ORDER) && identical(dimnames(o)[[3]], HOR) && identical(dim(r$stay), c(NR, 3L))
  P[, st, , , s] <- o / N; STAY[, st, , s] <- r$stay / N
  okfe <- okfe && all(apply(r$fexit, c(1, 3), sum) + r$stay == N)
  okle <- okle && all(o[, st, ] >= r$stay) }
ck("dimensions and dimnames of occ / stay (2001 x 13 x 3; states in ORDER; horizons 10 / 25 / 50)", okdim)
ck("occupancy sums to n in every draw, start state, horizon and scenario (counts)", all(abs(apply(P, c(1, 2, 4, 5), sum) - 1) < 1e-12), max(abs(apply(P, c(1, 2, 4, 5), sum) - 1)))
ck("stay + first moves = n (all draws, starts, horizons, scenarios)", okfe)
ck("never left <= occupancy of the start state", okle)
ck("P in [0, 1], counts are integers", all(P >= 0 & P <= 1) && all(abs(P * N - round(P * N)) < 1e-9))

# ---- summaries ------------------------------------------------------------------------------------------------------------------------------------------------
cellsum <- function(v, se) { x <- v[DR]; s <- se[DR]
  c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_se_point = se[1], mc_se_median = median(s), mc_se_max = max(s),
    mc_var_share = if (var(x) > 0) mean(s^2) / var(x) else NA_real_) }
diffsum <- function(v, se) { x <- v[DR]; s <- se[DR]
  c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_bound_point = se[1], mc_bound_median = median(s), mc_bound_max = max(s)) }
bse <- function(p) sqrt(p * (1 - p) / N)
ck("binomial SE <= 0.5 / sqrt(n) everywhere", max(bse(P)) <= 0.5 / sqrt(N) + 1e-12, max(bse(P)))

# state level
LS <- list(); LD <- list()
for (s in names(SCN)) for (st in ORDER) for (ds in ORDER) for (h in HOR) { p <- P[, st, ds, h, s]
  LS[[length(LS) + 1L]] <- c(list(scenario = s, start = st, dest = ds, horizon = as.integer(h)), as.list(cellsum(p, bse(p)))) }
for (s in c("gdd_m1", "gdd_p1")) for (st in ORDER) for (ds in ORDER) for (h in HOR) { a <- P[, st, ds, h, s]; b <- P[, st, ds, h, "reference"]
  LD[[length(LD) + 1L]] <- c(list(scenario = s, start = st, dest = ds, horizon = as.integer(h)), as.list(diffsum(100 * (a - b), 100 * sqrt(bse(a)^2 + bse(b)^2)))) }
T_state <- rbindlist(LS); D_state <- rbindlist(LD)

# groups: start-group value = median over start states, destination = sum over the destination group's states, per draw
SG <- list(thermal = list(boreal = GRPS[["thermal: boreal"]], pioneer = GRPS[["thermal: pioneer"]], temperate = GRPS[["thermal: temperate"]], regen = "regen"),
           tolerance = list(intolerant = GRPS[["tolerance: intolerant"]], intermediate = GRPS[["tolerance: intermediate"]], tolerant = GRPS[["tolerance: tolerant"]]))
DG <- list(thermal = SG$thermal, tolerance = c(SG$tolerance, list(other_temperate = "other_temperate", regen = "regen")))
for (g in names(DG)) ck(sprintf("%s destination groups partition the 13 states", g), setequal(unlist(DG[[g]]), ORDER) && !anyDuplicated(unlist(DG[[g]])))
ck("start groups agree with R/00_groups.R", all(vapply(SG$thermal, function(m) all(GRP[m] == GRP[m[1]]), logical(1))) && all(vapply(SG$tolerance, function(m) all(TOL_GROUP[m] == TOL_GROUP[m[1]]), logical(1))))
medse <- function(V, SE) { k <- ncol(V); if (k == 1L) return(list(v = V[, 1], se = SE[, 1])); O <- t(apply(V, 1, order)); r <- seq_len(nrow(V))
  if (k %% 2L == 1L) { i <- cbind(r, O[, (k + 1L) / 2L]); list(v = V[i], se = SE[i]) } else { a <- cbind(r, O[, k / 2L]); b <- cbind(r, O[, k / 2L + 1L]); list(v = (V[a] + V[b]) / 2, se = sqrt(SE[a]^2 + SE[b]^2) / 2) } }
GV <- list(); medok <- TRUE
for (gt in names(SG)) for (sg in names(SG[[gt]])) for (dg in names(DG[[gt]])) for (h in HOR) for (s in names(SCN)) {
  ms <- SG[[gt]][[sg]]; md <- DG[[gt]][[dg]]
  V <- matrix(vapply(ms, function(i) rowSums(matrix(P[, i, md, h, s], nrow = NR)), numeric(NR)), nrow = NR)
  r <- medse(V, bse(V)); medok <- medok && max(abs(r$v - apply(V, 1, median))) < 1e-12
  GV[[paste(gt, sg, dg, h, s, sep = "|")]] <- r }
ck("start-group medians equal a second code path (apply(median)), every cell", medok)
LG <- list(); LGD <- list(); LRS <- list()
for (gt in names(SG)) for (sg in names(SG[[gt]])) for (h in HOR) {
  for (dg in names(DG[[gt]])) {
    for (s in names(SCN)) { r <- GV[[paste(gt, sg, dg, h, s, sep = "|")]]
      LG[[length(LG) + 1L]] <- c(list(grouping = gt, start_group = sg, n_start_states = length(SG[[gt]][[sg]]), dest_group = dg, scenario = s, horizon = as.integer(h)), as.list(cellsum(r$v, r$se))) }
    for (s in c("gdd_m1", "gdd_p1")) { a <- GV[[paste(gt, sg, dg, h, s, sep = "|")]]; b <- GV[[paste(gt, sg, dg, h, "reference", sep = "|")]]
      LGD[[length(LGD) + 1L]] <- c(list(grouping = gt, start_group = sg, n_start_states = length(SG[[gt]][[sg]]), dest_group = dg, scenario = s, horizon = as.integer(h)), as.list(diffsum(100 * (a$v - b$v), 100 * sqrt(a$se^2 + b$se^2)))) } }
  for (s in names(SCN)) { rs <- Reduce(`+`, lapply(names(DG[[gt]]), function(dg) GV[[paste(gt, sg, dg, h, s, sep = "|")]]$v))
    LRS[[length(LRS) + 1L]] <- data.table(grouping = gt, start_group = sg, scenario = s, horizon = as.integer(h), n_start_states = length(SG[[gt]][[sg]]), sum_point = rs[1], sum_median = median(rs[DR]), sum_min = min(rs[DR]), sum_max = max(rs[DR])) } }
T_group <- rbindlist(LG); D_group <- rbindlist(LGD); T_rs <- rbindlist(LRS)
ck("regen start (one state): thermal group value equals the state occupancy summed over the destination group", max(abs(GV[["thermal|regen|boreal|50|reference"]]$v - rowSums(P[, "regen", GRPS[["thermal: boreal"]], "50", "reference"]))) < 1e-12)

# ---- checks against Step 2 (first stay) -----------------------------------------------------------------------------------------------------------------------
s2 <- fread(file.path(STEP2, "3_01_stay_by_state.csv")); a6 <- fread(file.path(STEP2, "3_06_scenarios", "6a", "6a_S_by_state.csv"))[driver == "GDD" & as.numeric(level) %in% c(-1, 1)]
zz <- list()
for (s in names(SCN)) for (st in ORDER) for (h in HOR) {
  ref <- if (s == "reference") s2[origin == st & horizon == as.integer(h), .(pt = S_point, md = S_median)] else a6[origin == st & horizon == as.integer(h) & as.numeric(level) == ZG[[s]], .(pt = scn_point, md = scn_median)]
  stopifnot(nrow(ref) == 1L); x <- STAY[, st, h, s]
  zz[[length(zz) + 1L]] <- data.table(scenario = s, start = st, horizon = as.integer(h), step2_point = ref$pt, sim_point = x[1], z_point = (x[1] - ref$pt) / sqrt(ref$pt * (1 - ref$pt) / N), step2_median = ref$md, sim_median = median(x[DR]), diff_median = median(x[DR]) - ref$md, sd_sim = sd(x[DR])) }
ZZ <- rbindlist(zz)
ck("first stay vs Step 2 (reference: 3_01; GDD -1 / +1: 6a): point row |z| < 5 in all 117 cells", ZZ[, max(abs(z_point)) < 5], ZZ[, sprintf("max |z| %.2f", max(abs(z_point)))])
s2i <- rbind(s2[, .(scenario = "reference", start = origin, horizon, lo2 = lo, hi2 = hi)], a6[, .(scenario = c("-1" = "gdd_m1", "1" = "gdd_p1")[as.character(as.numeric(level))], start = origin, horizon, lo2 = scn_lo, hi2 = scn_hi)])
ZZ <- merge(ZZ, s2i, by = c("scenario", "start", "horizon")); ZZ[, sd2 := (hi2 - lo2) / 3.92][, se_median := 1.2533 * sqrt((sd2^2 + sd_sim^2) / ND + (0.001^2 / 12))][, z_median := diff_median / se_median]
ck("first stay vs Step 2 at the level of the draw distribution (the draws are NOT row-aligned with Steps 1-2, see log): draw median within 4 SE of the difference of two independent medians (SE = 1.2533 sqrt((sd_step2^2 + sd_sim^2) / 2000 + 0.001^2 / 12); sd_step2 from the Step 2 interval, sd_sim over the simulated draws, which includes the Monte Carlo noise; last term = count resolution) in all 117 cells", ZZ[, all(abs(z_median) < 4)], ZZ[, sprintf("max |z_median| %.2f", max(abs(z_median)))])

# ---- comparison with the old set C (reported, not tested) ---------------------------------------------------------------------------------------------------
C1F <- c(reference = "C1_occupancy_none_z+0.csv", gdd_m1 = "C1_occupancy_none_z-1.csv", gdd_p1 = "C1_occupancy_none_z+1.csv")
c1 <- rbindlist(lapply(names(C1F), function(s) { x <- fread(file.path(FIG_DIR, "C", C1F[[s]])); stopifnot(all(abs(x[, sum(est), by = .(start, t)]$V1 - 1) < 1e-6), all(c(10, 25, 50) %in% x$t))
  x[t %in% c(10, 25, 50), .(scenario = s, start, dest = state, horizon = as.integer(t), c1 = est)] }))
CMP <- merge(c1, T_state[, .(scenario, start, dest, horizon, sim = point, se_mc = mc_se_point)], by = c("scenario", "start", "dest", "horizon")); stopifnot(nrow(CMP) == 3L * 13L * 13L * 3L)
CMP[, `:=`(diff = sim - c1, se_c1 = sqrt(c1 * (1 - c1) / N))][, z := ifelse(se_c1 > 0, diff / se_c1, ifelse(diff == 0, 0, NA_real_))]   # z: simulated count against Binomial(n, C1 value); C1 is a deterministic mass propagation, so its binomial SE is the reference (a zero in the simulation has se_mc = 0)
CMPS <- CMP[, { i <- which.max(abs(diff)); .(max_abs_diff = abs(diff[i]), at_dest = dest[i], at_horizon = horizon[i], sim = sim[i], c1 = c1[i], z = z[i],
  max_d10 = max(abs(diff[horizon == 10])), max_d25 = max(abs(diff[horizon == 25])), max_d50 = max(abs(diff[horizon == 50])), diff_stay_50 = diff[dest == start & horizon == 50]) }, by = .(scenario, start)][order(match(scenario, names(SCN)), match(start, ORDER))]
CMPH <- CMP[, .(max_abs_diff = max(abs(diff)), median_abs_diff = median(abs(diff)), mean_diff_stay = mean(diff[dest == start]), max_abs_z = max(abs(z), na.rm = TRUE), n_cells_abs_z_gt_4 = sum(abs(z) > 4, na.rm = TRUE), n_cells = .N), by = .(scenario, horizon)]

# ---- Monte Carlo summary --------------------------------------------------------------------------------------------------------------------------------------
mcs <- function(D, lev) D[, .(level = lev, n_cells = .N, max_mc_se = max(mc_se_max), median_mc_se = median(mc_se_median), n_cells_P_ge_0.05 = sum(median >= .05),
  median_mc_var_share_main = median(mc_var_share[median >= .05], na.rm = TRUE), max_mc_var_share_main = max(mc_var_share[median >= .05], na.rm = TRUE)), by = .(scenario, horizon)]
MC <- rbind(mcs(T_state, "state"), mcs(T_group[grouping == "thermal"], "thermal group"), mcs(T_group[grouping == "tolerance"], "tolerance group"))
MCD <- rbind(D_state[, .(level = "state", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(scenario, horizon)],
             D_group[, .(level = "group", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(scenario, horizon)])

# ---- write ----------------------------------------------------------------------------------------------------------------------------------------------------
CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_01_checks.csv")); fwrite(ZZ, file.path(OUT, "4_01_checks_first_stay_vs_step2.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_01: a check failed (see 4_01_checks.csv); no result files written") }
fwrite(T_state, file.path(OUT, "4_01_occupancy_by_state.csv")); fwrite(D_state, file.path(OUT, "4_01_diff_by_state.csv"))
fwrite(T_group, file.path(OUT, "4_01_occupancy_by_group.csv")); fwrite(D_group, file.path(OUT, "4_01_diff_by_group.csv")); fwrite(T_rs, file.path(OUT, "4_01_group_rowsums.csv"))
fwrite(CMP, file.path(OUT, "4_01_compare_C1.csv")); fwrite(CMPS, file.path(OUT, "4_01_compare_C1_by_start.csv")); fwrite(CMPH, file.path(OUT, "4_01_compare_C1_by_horizon.csv"))
fwrite(MC, file.path(OUT, "4_01_mc_summary.csv")); fwrite(MCD, file.path(OUT, "4_01_mc_summary_diff.csv"))
cat(sprintf("checks: %d, failed %d\n", nrow(CKD), sum(!CKD$ok))); print(CKD[, .(check = substr(check, 1, 110), ok, detail)])
cat("\nComparison with C1 (point occupancy, sim minus C1), by scenario and horizon:\n"); print(CMPH); cat("\nby start state (max over destinations and horizons):\n"); print(CMPS)
cat("\nMonte Carlo summary (occupancy):\n"); print(MC); cat("\nMonte Carlo bound (differences, pp):\n"); print(MCD)
cat("\nP_ii (stay or return) by start state, reference, point / median [lo-hi]:\n")
print(dcast(T_state[scenario == "reference" & start == dest, .(start, horizon, v = sprintf("%.3f [%.3f-%.3f]", point, lo, hi))], start ~ horizon, value.var = "v")[match(ORDER, start)])
