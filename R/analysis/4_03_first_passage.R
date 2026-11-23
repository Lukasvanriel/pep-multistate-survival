# ==============================================================================
# 4_03_first_passage.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 3: first passage into a group (reads only; does NOT simulate).
# Run from the project root:  Rscript R/analysis/4_03_first_passage.R
#
# Question: whether and when is a group reached, e.g. temperate? Quantity: F_ig(t) = probability that a stand starting in state i (time in state 0, undisturbed) has entered group g at least once by
# t = 10 / 25 / 50 y, after any number of moves (first entry into any state of g). Targets (plan Step 3 row 3, R3.1, R3.2): thermal groups boreal / pioneer / temperate / regen and tolerance groups intolerant /
# intermediate / tolerant; a passage into other_temperate (or regen) is not a passage into any tolerance group; a start state inside the target group is NOT DEFINED (rows omitted from the tables; Lukas 22 Nov);
# F only, no timing summary (Lukas 23 Nov, R3.2 option A; the 5-y curves are in the figures).
# Scenarios (design (4)): reference and GDD -1 / +1 SD (set `reference_gdd` of 4_00_simulate.R).
# Input: data-output/<RUN_TAG>/analysis/4_process/sim/sim_reference_gdd_{reference,gdd_m1,gdd_p1}.rds (+ manifest); field `gfe` (draws x 7 groups x 3 horizons, counts of stands out of n = 1,000; row 1 = point
#   estimate, rows 2-2001 = the 2,000 joint draws; a start inside the group is counted as entered at 0); fields `occ`, `fexit` for checks only. The stand is not stopped at entry in the simulation; the first
#   entry time is the same as for an absorbing target, so F is the same.
# Uncertainty, effects, groups, Monte Carlo error: as row 1 (4_01_composition.R). Effects = GDD -1 / +1 minus reference, paired per draw, percentage points; Monte Carlo bound sqrt(SE_a^2 + SE_b^2) (overstates,
#   common random numbers). Start groups (thermal: boreal / pioneer / temperate / regen; tolerance: intolerant / intermediate / tolerant) = median over the group's start states per draw, for the targets of the same
#   grouping other than the start group itself (the start group's own target is undefined). Start-group Monte Carlo SE: of the state(s) giving the median, as row 1. F of different targets is not exclusive (a stand can
#   enter several groups): rows do not sum to 1.
# Checks (4_03_checks.csv; the script stops if one fails): files and manifest as expected (n, draws, seed, block, rows, scenario values, states, group lists equal R/00_groups.R); F in [0, 1]; a start inside the group
#   has F = 1 in every draw; F non-decreasing in the horizon; F >= the share of stands whose FIRST move goes into the group (`fexit`, independent field); F >= occupancy of the group's states at the horizon (`occ`, independent
#   field); start-group medians equal a second code path.
# Comparison with the old set C (R/17_figures_C.R, C3: first passage into single states, absorbing, 50 y only, undisturbed, GDD -1 / 0 / +1, 1-y steps, 100 draws; figures/C/C3_first_passage_50y_gdd{-1,+0,+1}.csv):
#   the only group that is one state is regen (thermal group regen = state regen): point F at 50 y, 12 start states x 3 scenarios, REPORTED not tested (4_03_compare_C3*.csv; z = difference / binomial SE at the C3 value).
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_03_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
SIM <- file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process")
options(width = 200)
HOR <- c("10", "25", "50"); SCN <- c(reference = "reference", gdd_m1 = "gdd_m1", gdd_p1 = "gdd_p1"); ZG <- c(reference = 0, gdd_m1 = -1, gdd_p1 = 1)
ND <- 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }

# ---- read -----------------------------------------------------------------------------------------------------------------------------------------------------
rd <- lapply(SCN, function(id) readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", id))))
man <- fread(file.path(SIM, "sim_reference_gdd_manifest.csv")); N <- rd$reference$settings$n
ck("manifest: 3 scenarios, 2,000 draws x 1,000 stands, zg = 0 / -1 / 1, zc = zs = 0, undisturbed", nrow(man) == 3L && all(man$n_draw == ND) && all(man$n_stands == N) && identical(as.numeric(man[match(SCN, scenario), zg]), as.numeric(ZG)) &&
   all(man$zc == 0) && all(man$zs == 0) && all(man$dist == "none"), paste(man$scenario, collapse = ","))
ck("files: n, n_draw, seed, block, rows, starts, zg equal the manifest in all three files; same seed and block (common random numbers)", all(vapply(names(SCN), function(s) { x <- rd[[s]]$settings
   x$n == 1000L && x$n_draw == ND && identical(x$seed, 20261118L) && x$block == 25L && identical(as.integer(x$rows), 1:NR) && identical(x$starts, ORDER) && x$scn$zg == ZG[[s]] && x$scn$zc == 0 && x$scn$zs == 0 && x$scn$dist == "none" && identical(x$fields, "all") }, logical(1))))
GRPS <- rd$reference$groups$groups; GN <- names(GRPS)
ck("groups: the 7 saved lists (thermal boreal / pioneer / temperate / regen, tolerance intolerant / intermediate / tolerant) equal R/00_groups.R", identical(GN, c("thermal: boreal", "thermal: pioneer", "thermal: temperate", "thermal: regen", "tolerance: intolerant", "tolerance: intermediate", "tolerance: tolerant")) &&
   all(vapply(GN, function(g) { k <- sub("^[a-z]+: ", "", g); v <- if (startsWith(g, "thermal")) GRP else TOL_GROUP; setequal(GRPS[[g]], names(v)[!is.na(v) & v == k]) }, logical(1))))
GT <- ifelse(startsWith(GN, "thermal"), "thermal", "tolerance"); GL <- sub("^[a-z]+: ", "", GN)
INS <- outer(ORDER, GN, Vectorize(function(o, g) o %in% GRPS[[g]])); dimnames(INS) <- list(ORDER, GN)   # start state inside the target group

F <- array(NA_real_, c(NR, NS, 7L, 3L, 3L), dimnames = list(NULL, start = ORDER, grp = GN, hor = HOR, scn = names(SCN)))   # draws (row 1 = point) x start x target group x horizon x scenario
okdim <- TRUE; okins <- TRUE; okmono <- TRUE; okfex <- TRUE; okocc <- TRUE; okt <- TRUE; worst_fex <- 0; worst_occ <- 0
for (s in names(SCN)) for (st in ORDER) { r <- rd[[s]]$res[[st]]; g <- r$gfe
  okdim <- okdim && identical(dim(g), c(NR, 7L, 3L)) && identical(dimnames(g)[[2]], GN) && identical(dimnames(g)[[3]], HOR) && identical(dim(r$gfe_t), c(NR, 7L, 10L))
  F[, st, , , s] <- g / N
  okins <- okins && all(g[, INS[st, ], ] == N); okmono <- okmono && all(g[, , 2] >= g[, , 1]) && all(g[, , 3] >= g[, , 2])
  okt <- okt && all(r$gfe_t[, , c("10", "25", "50")] == g) && all(r$gfe_t[, , -1] >= r$gfe_t[, , -10])
  for (q in GN[!INS[st, ]]) { mem <- GRPS[[q]]; fx <- apply(r$fexit[, mem, , drop = FALSE], c(1, 3), sum); oc <- apply(r$occ[, mem, , drop = FALSE], c(1, 3), sum)
    okfex <- okfex && all(g[, q, ] >= fx); okocc <- okocc && all(g[, q, ] >= oc); worst_fex <- max(worst_fex, max(fx - g[, q, ])); worst_occ <- max(worst_occ, max(oc - g[, q, ])) } }
ck("dimensions and dimnames of gfe (2001 x 7 x 3, groups as saved, horizons 10 / 25 / 50) and gfe_t (2001 x 7 x 10)", okdim)
ck("F in [0, 1], counts are integers", all(F >= 0 & F <= 1) && all(abs(F * N - round(F * N)) < 1e-9))
ck("a start state inside the target group has F = 1 in every draw (it is counted as entered at 0; these cells are not reported)", okins)
ck("F non-decreasing in the horizon (10 -> 25 -> 50 y), every draw", okmono)
ck("gfe_t at 10 / 25 / 50 y equals gfe and is non-decreasing over the 5-y steps", okt)
ck("F >= share of stands whose first move goes into the group (field fexit), every draw, start outside the group", okfex, sprintf("max excess %.0f", worst_fex))
ck("F >= occupancy of the group's states at the horizon (field occ), every draw, start outside the group", okocc, sprintf("max excess %.0f", worst_occ))

# ---- summaries ------------------------------------------------------------------------------------------------------------------------------------------------
cellsum <- function(v, se) { x <- v[DR]; s <- se[DR]
  c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_se_point = se[1], mc_se_median = median(s), mc_se_max = max(s),
    mc_var_share = if (var(x) > 0) mean(s^2) / var(x) else NA_real_) }
diffsum <- function(v, se) { x <- v[DR]; s <- se[DR]
  c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_bound_point = se[1], mc_bound_median = median(s), mc_bound_max = max(s)) }
bse <- function(p) sqrt(p * (1 - p) / N)
ck("binomial SE <= 0.5 / sqrt(n) everywhere", max(bse(F)) <= 0.5 / sqrt(N) + 1e-12)
LS <- list(); LD <- list()
for (s in names(SCN)) for (st in ORDER) for (q in GN[!INS[st, ]]) for (h in HOR) { p <- F[, st, q, h, s]
  LS[[length(LS) + 1L]] <- c(list(scenario = s, start = st, grouping = GT[match(q, GN)], target = GL[match(q, GN)], horizon = as.integer(h)), as.list(cellsum(p, bse(p)))) }
for (s in c("gdd_m1", "gdd_p1")) for (st in ORDER) for (q in GN[!INS[st, ]]) for (h in HOR) { a <- F[, st, q, h, s]; b <- F[, st, q, h, "reference"]
  LD[[length(LD) + 1L]] <- c(list(scenario = s, start = st, grouping = GT[match(q, GN)], target = GL[match(q, GN)], horizon = as.integer(h)), as.list(diffsum(100 * (a - b), 100 * sqrt(bse(a)^2 + bse(b)^2)))) }
T_state <- rbindlist(LS); D_state <- rbindlist(LD)
ck("state tables: 13 start states x 7 targets minus the start-inside cells, 3 horizons, 3 scenarios (diff: 2 scenarios)", nrow(T_state) == 3L * sum(!INS) * 3L && nrow(D_state) == 2L * sum(!INS) * 3L, sprintf("%d / %d rows", nrow(T_state), nrow(D_state)))

# start groups: median over the group's start states, per draw; targets of the same grouping other than the start group
medse <- function(V, SE) { k <- ncol(V); if (k == 1L) return(list(v = V[, 1], se = SE[, 1])); O <- t(apply(V, 1, order)); r <- seq_len(nrow(V))
  if (k %% 2L == 1L) { i <- cbind(r, O[, (k + 1L) / 2L]); list(v = V[i], se = SE[i]) } else { a <- cbind(r, O[, k / 2L]); b <- cbind(r, O[, k / 2L + 1L]); list(v = (V[a] + V[b]) / 2, se = sqrt(SE[a]^2 + SE[b]^2) / 2) } }
SG <- list(thermal = list(boreal = GRPS[["thermal: boreal"]], pioneer = GRPS[["thermal: pioneer"]], temperate = GRPS[["thermal: temperate"]], regen = GRPS[["thermal: regen"]]),
           tolerance = list(intolerant = GRPS[["tolerance: intolerant"]], intermediate = GRPS[["tolerance: intermediate"]], tolerant = GRPS[["tolerance: tolerant"]]))
ck("start groups agree with R/00_groups.R", all(vapply(SG$thermal, function(m) all(GRP[m] == GRP[m[1]]), logical(1))) && all(vapply(SG$tolerance, function(m) all(TOL_GROUP[m] == TOL_GROUP[m[1]]), logical(1))))
GV <- list(); medok <- TRUE
for (gt in names(SG)) for (sg in names(SG[[gt]])) for (tg in setdiff(names(SG[[gt]]), sg)) for (h in HOR) for (s in names(SCN)) {
  ms <- SG[[gt]][[sg]]; q <- paste0(gt, ": ", tg); V <- matrix(F[, ms, q, h, s], nrow = NR); r <- medse(V, bse(V)); medok <- medok && max(abs(r$v - apply(V, 1, median))) < 1e-12
  GV[[paste(gt, sg, tg, h, s, sep = "|")]] <- r }
ck("start-group medians equal a second code path (apply(median)), every cell", medok)
LG <- list(); LGD <- list()
for (gt in names(SG)) for (sg in names(SG[[gt]])) for (tg in setdiff(names(SG[[gt]]), sg)) for (h in HOR) {
  for (s in names(SCN)) { r <- GV[[paste(gt, sg, tg, h, s, sep = "|")]]
    LG[[length(LG) + 1L]] <- c(list(grouping = gt, start_group = sg, n_start_states = length(SG[[gt]][[sg]]), target = tg, scenario = s, horizon = as.integer(h)), as.list(cellsum(r$v, r$se))) }
  for (s in c("gdd_m1", "gdd_p1")) { a <- GV[[paste(gt, sg, tg, h, s, sep = "|")]]; b <- GV[[paste(gt, sg, tg, h, "reference", sep = "|")]]
    LGD[[length(LGD) + 1L]] <- c(list(grouping = gt, start_group = sg, n_start_states = length(SG[[gt]][[sg]]), target = tg, scenario = s, horizon = as.integer(h)), as.list(diffsum(100 * (a$v - b$v), 100 * sqrt(a$se^2 + b$se^2)))) } }
T_group <- rbindlist(LG); D_group <- rbindlist(LGD)
ck("group tables: thermal 4 x 3 + tolerance 3 x 2 cells x 3 horizons x 3 scenarios", nrow(T_group) == (4L * 3L + 3L * 2L) * 3L * 3L, nrow(T_group))
ck("single-state start group (regen): thermal start-group value equals the state value", max(abs(GV[["thermal|regen|boreal|50|reference"]]$v - F[, "regen", "thermal: boreal", "50", "reference"])) < 1e-12)

# ---- comparison with the old set C (reported, not tested): target regen, 50 y ---------------------------------------------------------------------------------
C3F <- c(reference = "C3_first_passage_50y_gdd+0.csv", gdd_m1 = "C3_first_passage_50y_gdd-1.csv", gdd_p1 = "C3_first_passage_50y_gdd+1.csv")
c3 <- rbindlist(lapply(names(C3F), function(s) { x <- fread(file.path(FIG_DIR, "C", C3F[[s]])); stopifnot(all(x$t == 50), all(x$zg == ZG[[s]])); x[target == "regen", .(scenario = s, start, c3 = est)] }))
CMP <- merge(c3, T_state[grouping == "thermal" & target == "regen" & horizon == 50, .(scenario, start, sim = point)], by = c("scenario", "start")); stopifnot(nrow(CMP) == 3L * 12L, setequal(CMP$start, setdiff(ORDER, "regen")))
CMP[, `:=`(diff = sim - c3, se_c3 = sqrt(c3 * (1 - c3) / N))][, z := ifelse(se_c3 > 0, diff / se_c3, ifelse(diff == 0, 0, NA_real_))]
CMPS <- CMP[, .(max_abs_diff = max(abs(diff)), median_abs_diff = median(abs(diff)), mean_diff = mean(diff), max_abs_z = max(abs(z), na.rm = TRUE), n_abs_z_gt_3 = sum(abs(z) > 3, na.rm = TRUE), n_cells = .N), by = scenario]

# ---- Monte Carlo summary --------------------------------------------------------------------------------------------------------------------------------------
mcs <- function(D, lev) D[, .(level = lev, n_cells = .N, max_mc_se = max(mc_se_max), median_mc_se = median(mc_se_median), n_cells_F_ge_0.05 = sum(median >= .05),
  median_mc_var_share_main = median(mc_var_share[median >= .05], na.rm = TRUE), max_mc_var_share_main = max(mc_var_share[median >= .05], na.rm = TRUE)), by = .(scenario, horizon)]
MC <- rbind(mcs(T_state, "state"), mcs(T_group, "start group"))
MCD <- rbind(D_state[, .(level = "state", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(scenario, horizon)],
             D_group[, .(level = "start group", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(scenario, horizon)])

# ---- write ----------------------------------------------------------------------------------------------------------------------------------------------------
CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_03_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_03: a check failed (see 4_03_checks.csv); no result files written") }
fwrite(T_state, file.path(OUT, "4_03_first_passage_by_state.csv")); fwrite(D_state, file.path(OUT, "4_03_diff_by_state.csv"))
fwrite(T_group, file.path(OUT, "4_03_first_passage_by_group.csv")); fwrite(D_group, file.path(OUT, "4_03_diff_by_group.csv"))
fwrite(CMP, file.path(OUT, "4_03_compare_C3.csv")); fwrite(CMPS, file.path(OUT, "4_03_compare_C3_by_scenario.csv")); fwrite(MC, file.path(OUT, "4_03_mc_summary.csv")); fwrite(MCD, file.path(OUT, "4_03_mc_summary_diff.csv"))
cat("4_03 written:", nrow(CKD), "checks all ok\n"); print(CMPS)
