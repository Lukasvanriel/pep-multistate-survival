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
# Timing (Lukas 23 Nov, R3.2 option B): median time of first entry among the stands that entered within 50 y = the time at which F reaches F(50) / 2, read from the 5-y curve `gfe_t` (0, 5, ..., 50 y) by linear
#   interpolation (resolution 5 y; per-stand times are not saved), per draw; cells with F(50) below 0.05 (median over draws) are flagged `reportable = 0` and not shown in figures; stands entering after 50 y are not counted.
#   Start group = median over the group's start states per draw (members with F(50) = 0 left out). Differences GDD -1 / +1 minus reference in years, paired per draw. Outputs 4_03_timing_{by_state,by_group,diff_by_state,diff_by_group}.csv.
#   The Monte Carlo error of the time is not quantified (the interval over draws contains it).
# Disturbance (Lukas 23 Nov; plan Step 3 design (4) extended for row 3): F after one disturbance event at the start (fire / pest / harv_light / harv_heavy, d = 0 / 10 / 25 / 40) from set `disturbance` (GDD 0), and with the GDD
#   interaction from set `disturbance_gdd` (GDD -1 / +1), exactly as in row 2 (4_02_disturbance.R): disturbed minus undisturbed F (pp), undisturbed / disturbed GDD effect, interaction, joint effect; state and start-group tables;
#   no timing for the disturbance scenarios. Outputs 4_03_dist_{by_state,by_group,diff_by_state,diff_by_group}.csv, 4_03_gddx_{by_state,by_group}.csv, 4_03_gddx_mc_summary.csv. Checks as for the reference files, plus the pairing
#   identities of row 2 (joint = disturbance effect at GDD 0 + disturbed GDD effect; at GDD 0 the disturbed GDD effect and the interaction are 0).
# Test runs: environment variables P4_TEST_DIR (reads <dir>/sim, writes <dir>/out) and P4_NDRAW (draws in the test files); the real folders are untouched.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_03_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TESTD <- Sys.getenv("P4_TEST_DIR"); TEST <- nzchar(TESTD)
SIM <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
HOR <- c("10", "25", "50"); SCN <- c(reference = "reference", gdd_m1 = "gdd_m1", gdd_p1 = "gdd_p1"); ZG <- c(reference = 0, gdd_m1 = -1, gdd_p1 = 1)
ND <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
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


# ---- timing: median time of first entry among the stands that entered within 50 y, from the 5-y curve ---------------------------------------------------------------------
T0 <- c(0, seq(5, 50, 5))
tmed <- function(cnt) { p <- cbind(0, cnt) / N; h <- p[, 11] / 2; out <- rep(NA_real_, nrow(p)); ok <- h > 0
  if (any(ok)) { k <- max.col(p >= h, ties.method = "first"); r <- seq_len(nrow(p)); k0 <- pmax(k - 1L, 1L); out[ok] <- (T0[k0] + (h - p[cbind(r, k0)]) / (p[cbind(r, k)] - p[cbind(r, k0)]) * (T0[k] - T0[k0]))[ok] }
  out }
c1 <- matrix(seq(40, 400, by = 40), 1); c2 <- matrix(c(0, rep(100, 9)), 1)
ck("timing function: linear curve F = 0.4 t / 50 gives 25 y; a curve jumping to 0.1 between 5 and 10 y gives 7.5 y; no entry gives NA", isTRUE(all.equal(tmed(c1), 25)) && isTRUE(all.equal(tmed(c2), 7.5)) && is.na(tmed(matrix(0, 1, 10))))
TM <- array(NA_real_, c(NR, NS, 7L, 3L), dimnames = list(NULL, ORDER, GN, names(SCN))); okap <- TRUE
for (s in names(SCN)) for (st in ORDER) for (q in GN[!INS[st, ]]) { g <- rd[[s]]$res[[st]]$gfe_t[, q, ]; TM[, st, q, s] <- tmed(g)
  p <- c(0, g[1, ] / N); if (p[11] > 0) { tt <- seq(0, 50, by = 0.005); v <- approx(T0, p, xout = tt)$y; okap <- okap && abs(tt[which(v >= p[11] / 2 - 1e-12)[1]] - TM[1, st, q, s]) <= 0.005 + 1e-9 } }
ck("timing: point row equals a second code path (first time the linear 5-y point curve reaches half of F(50), fine grid of 0.005 y; tolerance one grid step), every cell", okap)
MASK <- array(rep(as.vector(!INS), each = NR), c(NR, NS, 7L))
ck("timing: times within (0, 50] y, and defined exactly where F(50) > 0 (every draw, cell outside the start group, three scenarios)", all(vapply(names(SCN), function(s) { v <- TM[, , , s]; all(v[MASK & !is.na(v)] > 0 & v[MASK & !is.na(v)] <= 50) && all(((F[, , , "50", s] > 0) == !is.na(v))[MASK]) }, logical(1))))
tsum <- function(v, f50) { x <- v[DR]; f <- f50[DR]; if (all(is.na(x))) return(c(point = v[1], median = NA, lo = NA, hi = NA, n_draws_defined = 0, F50_median = median(f), reportable = 0))
  c(point = v[1], median = median(x, na.rm = TRUE), lo = unname(quantile(x, .025, na.rm = TRUE)), hi = unname(quantile(x, .975, na.rm = TRUE)), n_draws_defined = sum(!is.na(x)), F50_median = median(f), reportable = as.numeric(median(f) >= 0.05)) }
LT <- list(); LTD <- list()
for (s in names(SCN)) for (st in ORDER) for (q in GN[!INS[st, ]]) LT[[length(LT) + 1L]] <- c(list(scenario = s, start = st, grouping = GT[match(q, GN)], target = GL[match(q, GN)]), as.list(tsum(TM[, st, q, s], F[, st, q, "50", s])))
for (s in c("gdd_m1", "gdd_p1")) for (st in ORDER) for (q in GN[!INS[st, ]]) { a <- TM[, st, q, s]; b <- TM[, st, q, "reference"]; d <- a - b; fa <- median(F[DR, st, q, "50", s]); fb <- median(F[DR, st, q, "50", "reference"])
  r <- tsum(d, pmin(F[, st, q, "50", s], F[, st, q, "50", "reference"])); r[["reportable"]] <- as.numeric(fa >= 0.05 && fb >= 0.05); LTD[[length(LTD) + 1L]] <- c(list(scenario = s, start = st, grouping = GT[match(q, GN)], target = GL[match(q, GN)]), as.list(r)) }
TT_state <- rbindlist(LT); TD_state <- rbindlist(LTD)
LTG <- list(); LTGD <- list(); gtm <- function(M) { v <- apply(M, 1, function(z) if (all(is.na(z))) NA_real_ else median(z, na.rm = TRUE)); v }
for (gt in names(SG)) for (sg in names(SG[[gt]])) for (tg in setdiff(names(SG[[gt]]), sg)) { q <- paste0(gt, ": ", tg); ms <- SG[[gt]][[sg]]
  vs <- lapply(names(SCN), function(s) gtm(matrix(TM[, ms, q, s], nrow = NR))); names(vs) <- names(SCN); fs <- lapply(names(SCN), function(s) GV[[paste(gt, sg, tg, "50", s, sep = "|")]]$v); names(fs) <- names(SCN)
  for (s in names(SCN)) LTG[[length(LTG) + 1L]] <- c(list(scenario = s, grouping = gt, start_group = sg, n_start_states = length(ms), target = tg), as.list(tsum(vs[[s]], fs[[s]])))
  for (s in c("gdd_m1", "gdd_p1")) { r <- tsum(vs[[s]] - vs$reference, pmin(fs[[s]], fs$reference)); r[["reportable"]] <- as.numeric(median(fs[[s]][DR]) >= 0.05 && median(fs$reference[DR]) >= 0.05)
    LTGD[[length(LTGD) + 1L]] <- c(list(scenario = s, grouping = gt, start_group = sg, n_start_states = length(ms), target = tg), as.list(r)) } }
TT_group <- rbindlist(LTG); TD_group <- rbindlist(LTGD)
ck("timing tables: 3 scenarios x cells (state), x 18 cells (group); differences 2 scenarios", nrow(TT_state) == 3L * sum(!INS) && nrow(TD_state) == 2L * sum(!INS) && nrow(TT_group) == 3L * 18L && nrow(TD_group) == 2L * 18L)

# ---- comparison with the old set C (reported, not tested): target regen, 50 y ---------------------------------------------------------------------------------
C3F <- c(reference = "C3_first_passage_50y_gdd+0.csv", gdd_m1 = "C3_first_passage_50y_gdd-1.csv", gdd_p1 = "C3_first_passage_50y_gdd+1.csv")
c3 <- rbindlist(lapply(names(C3F), function(s) { x <- fread(file.path(FIG_DIR, "C", C3F[[s]])); stopifnot(all(x$t == 50), all(x$zg == ZG[[s]])); x[target == "regen", .(scenario = s, start, c3 = est)] }))
CMP <- merge(c3, T_state[grouping == "thermal" & target == "regen" & horizon == 50, .(scenario, start, sim = point)], by = c("scenario", "start")); stopifnot(nrow(CMP) == 3L * 12L, setequal(CMP$start, setdiff(ORDER, "regen")))
CMP[, `:=`(diff = sim - c3, se_c3 = sqrt(c3 * (1 - c3) / N))][, z := ifelse(se_c3 > 0, diff / se_c3, ifelse(diff == 0, 0, NA_real_))]
CMPS <- CMP[, .(max_abs_diff = max(abs(diff)), median_abs_diff = median(abs(diff)), mean_diff = mean(diff), max_abs_z = max(abs(z), na.rm = TRUE), n_abs_z_gt_3 = sum(abs(z) > 3, na.rm = TRUE), n_cells = .N), by = scenario]


# ---- disturbance scenarios (row 2 design applied to F): set `disturbance` (GDD 0) and `disturbance_gdd` (GDD -1 / +1) ------------------------------------------------------------
DT4 <- c("fire", "pest", "harv_light", "harv_heavy"); DV <- c(0, 10, 25, 40); GS <- c(m1 = -1, p1 = 1)
DIDS <- as.vector(t(outer(DT4, DV, function(a, b) sprintf("%s_d%d", a, b)))); XIDS <- as.vector(outer(DIDS, names(GS), function(a, b) sprintf("%s_g%s", a, b)))
manD <- fread(file.path(SIM, "sim_disturbance_manifest.csv")); manX <- fread(file.path(SIM, "sim_disturbance_gdd_manifest.csv"))
ck("manifests: disturbance 16 scenarios and disturbance_gdd 32 scenarios (GDD -1 / +1), n_draw, n_stands as the reference, CMI = soil = 0", nrow(manD) == 16L && setequal(manD$scenario, DIDS) && all(manD$n_draw == ND & manD$n_stands == N & manD$zg == 0 & manD$zc == 0 & manD$zs == 0) &&
   nrow(manX) == 32L && setequal(manX$scenario, XIDS) && all(manX$n_draw == ND & manX$n_stands == N & manX$zc == 0 & manX$zs == 0) && all(manX$zg == GS[sub("^.*_g", "", manX$scenario)]))
Fget <- function(x) { Fa <- array(NA_real_, c(NR, NS, 7L, 3L), dimnames = list(NULL, ORDER, GN, HOR)); ok <- c(dim = TRUE, ins = TRUE, mono = TRUE, tcons = TRUE, fex = TRUE, occ = TRUE)
  for (st in ORDER) { r <- x$res[[st]]; g <- r$gfe
    ok[["dim"]] <- ok[["dim"]] && identical(dim(g), c(NR, 7L, 3L)) && identical(dimnames(g)[[2]], GN) && identical(dimnames(g)[[3]], HOR); Fa[, st, , ] <- g / N
    ok[["ins"]] <- ok[["ins"]] && all(g[, INS[st, ], ] == N); ok[["mono"]] <- ok[["mono"]] && all(g[, , 2] >= g[, , 1]) && all(g[, , 3] >= g[, , 2])
    ok[["tcons"]] <- ok[["tcons"]] && all(r$gfe_t[, , c("10", "25", "50")] == g) && all(r$gfe_t[, , -1] >= r$gfe_t[, , -10])
    for (q in GN[!INS[st, ]]) { mem <- GRPS[[q]]; fx <- apply(r$fexit[, mem, , drop = FALSE], c(1, 3), sum); oc <- apply(r$occ[, mem, , drop = FALSE], c(1, 3), sum); ok[["fex"]] <- ok[["fex"]] && all(g[, q, ] >= fx); ok[["occ"]] <- ok[["occ"]] && all(g[, q, ] >= oc) } }
  list(F = Fa, ok = ok) }
KEYS <- rbindlist(lapply(names(SG), function(gt) rbindlist(lapply(names(SG[[gt]]), function(sg) rbindlist(lapply(setdiff(names(SG[[gt]]), sg), function(tg) data.table(gt = gt, sg = sg, tg = tg, h = HOR)))))))[, key := paste(gt, sg, tg, h, sep = "|")]
grpF <- function(Fa) { L <- lapply(seq_len(nrow(KEYS)), function(i) { V <- matrix(Fa[, SG[[KEYS$gt[i]]][[KEYS$sg[i]]], paste0(KEYS$gt[i], ": ", KEYS$tg[i]), KEYS$h[i]], nrow = NR); r <- medse(V, bse(V)); medok <<- medok && max(abs(r$v - apply(V, 1, median))) < 1e-12; r }); names(L) <- KEYS$key; L }
FR <- F[, , , , "reference"]; GR <- grpF(FR); UGF <- lapply(c(m1 = "gdd_m1", p1 = "gdd_p1"), function(sn) list(Fa = F[, , , , sn], G = grpF(F[, , , , sn])))
ID1 <- 0; ID2 <- 0; Z0 <- 0
e4 <- function(ya, yb, yc, yr, chk = TRUE) { f <- function(v, ...) { sq <- sqrt(Reduce(`+`, lapply(list(...), function(z) z^2))); diffsum(100 * v, 100 * sq) }
  und <- yc$v - yr$v; dis <- ya$v - yb$v; int <- dis - und; jnt <- ya$v - yr$v
  if (chk) { ID1 <<- max(ID1, max(abs(100 * (jnt - (yb$v - yr$v) - dis)))); ID2 <<- max(ID2, max(abs(100 * (und + int - dis)))); z0 <- e4(yb, yb, yr, yr, chk = FALSE)$raw; Z0 <<- max(Z0, max(abs(100 * unlist(z0)))) }
  list(undisturbed_gdd_effect = f(und, yc$se, yr$se), disturbed_gdd_effect = f(dis, ya$se, yb$se), interaction = f(int, ya$se, yb$se, yc$se, yr$se), joint_effect = f(jnt, ya$se, yr$se), raw = list(und = und, dis = dis, int = int)) }
QN <- c("undisturbed_gdd_effect", "disturbed_gdd_effect", "interaction", "joint_effect"); push <- function(L, e, ...) { for (q in QN) L[[length(L) + 1L]] <- c(list(...), list(quantity = q), as.list(e[[q]])); L }
Y <- function(v) list(v = v, se = bse(v)); FOK <- list()
DVs <- list(); DDs <- list(); DVg <- list(); DDg <- list(); XS <- list(); XG <- list()
for (id in DIDS) { x <- readRDS(file.path(SIM, sprintf("sim_disturbance_%s.rds", id))); mi <- manD[scenario == id]; typ <- mi$dist; dd <- mi$d
  ck(sprintf("%s: file settings (n, draws, seed, block, rows, starts, type, d, zg = zc = zs = 0) as the manifest and the reference", id), x$settings$n == N && x$settings$n_draw == ND && identical(x$settings$seed, rd$reference$settings$seed) && x$settings$block == rd$reference$settings$block &&
     identical(as.integer(x$settings$rows), 1:NR) && identical(x$settings$starts, ORDER) && x$settings$scn$dist == typ && x$settings$scn$d == dd && x$settings$scn$zg == 0 && x$settings$scn$zc == 0 && x$settings$scn$zs == 0 && all(c("gfe", "gfe_t", "fexit", "occ") %in% names(x$res$regen)))
  fo <- Fget(x); FOK[[id]] <- fo$ok; gD <- grpF(fo$F)
  for (st in ORDER) for (q in GN[!INS[st, ]]) for (h in HOR) { p <- fo$F[, st, q, h]; b <- FR[, st, q, h]; cn <- list(type = typ, d = dd, start = st, grouping = GT[match(q, GN)], target = GL[match(q, GN)], horizon = as.integer(h))
    DVs[[length(DVs) + 1L]] <- c(cn, as.list(cellsum(p, bse(p)))); DDs[[length(DDs) + 1L]] <- c(cn, as.list(diffsum(100 * (p - b), 100 * sqrt(bse(p)^2 + bse(b)^2)))) }
  for (i in seq_len(nrow(KEYS))) { u <- gD[[KEYS$key[i]]]; v <- GR[[KEYS$key[i]]]; cn <- list(grouping = KEYS$gt[i], type = typ, d = dd, start_group = KEYS$sg[i], n_start_states = length(SG[[KEYS$gt[i]]][[KEYS$sg[i]]]), target = KEYS$tg[i], horizon = as.integer(KEYS$h[i]))
    DVg[[length(DVg) + 1L]] <- c(cn, as.list(cellsum(u$v, u$se))); DDg[[length(DDg) + 1L]] <- c(cn, as.list(diffsum(100 * (u$v - v$v), 100 * sqrt(u$se^2 + v$se^2)))) }
  for (gk in names(GS)) { idg <- sprintf("%s_g%s", id, gk); x2 <- readRDS(file.path(SIM, sprintf("sim_disturbance_gdd_%s.rds", idg))); gg <- GS[[gk]]
    ck(sprintf("%s: file settings (n, draws, seed, block, rows, starts, type, d, zg = %g, zc = zs = 0) as the manifest and the reference", idg, gg), x2$settings$n == N && x2$settings$n_draw == ND && identical(x2$settings$seed, rd$reference$settings$seed) && x2$settings$block == rd$reference$settings$block &&
       identical(as.integer(x2$settings$rows), 1:NR) && identical(x2$settings$starts, ORDER) && x2$settings$scn$dist == typ && x2$settings$scn$d == dd && x2$settings$scn$zg == gg && x2$settings$scn$zc == 0 && x2$settings$scn$zs == 0 && all(c("gfe", "gfe_t", "fexit", "occ") %in% names(x2$res$regen)))
    fo2 <- Fget(x2); FOK[[idg]] <- fo2$ok; g2 <- grpF(fo2$F)
    for (st in ORDER) for (q in GN[!INS[st, ]]) for (h in HOR) { e <- e4(Y(fo2$F[, st, q, h]), Y(fo$F[, st, q, h]), Y(UGF[[gk]]$Fa[, st, q, h]), Y(FR[, st, q, h])); XS <- push(XS, e, type = typ, d = dd, gdd = gg, start = st, grouping = GT[match(q, GN)], target = GL[match(q, GN)], horizon = as.integer(h)) }
    for (i in seq_len(nrow(KEYS))) XG <- push(XG, e4(g2[[KEYS$key[i]]], gD[[KEYS$key[i]]], UGF[[gk]]$G[[KEYS$key[i]]], GR[[KEYS$key[i]]]), grouping = KEYS$gt[i], type = typ, d = dd, gdd = gg, start_group = KEYS$sg[i], n_start_states = length(SG[[KEYS$gt[i]]][[KEYS$sg[i]]]), target = KEYS$tg[i], horizon = as.integer(KEYS$h[i]))
    rm(x2, fo2, g2) }
  cat(id, "done\n"); rm(x, fo, gD) }
FKM <- do.call(rbind, FOK); for (j in colnames(FKM)) ck(sprintf("all 48 disturbance files: %s", c(dim = "dimensions and dimnames of gfe", ins = "a start inside the group has F = 1 in every draw", mono = "F non-decreasing in the horizon", tcons = "gfe_t at 10 / 25 / 50 y equals gfe and is non-decreasing",
  fex = "F >= share whose first move goes into the group (fexit)", occ = "F >= occupancy of the group's states (occ)")[[j]]), all(FKM[, j]))
ck("start-group medians (all scenarios, including disturbance) equal a second code path (apply(median))", medok)
ck("interaction: joint effect = disturbance effect at GDD 0 + disturbed GDD effect, and interaction = disturbed - undisturbed GDD effect, every draw and cell (state and group; max |difference| in pp)", max(ID1, ID2) < 1e-9, sprintf("max %.1e / %.1e pp", ID1, ID2))
ck("interaction: at GDD 0 (the same scenario twice) the disturbed GDD effect and the interaction are exactly 0 (pairing sanity)", Z0 == 0, sprintf("max |value| %.1e pp", Z0))
DV_state <- rbindlist(DVs); DD_state <- rbindlist(DDs); DV_group <- rbindlist(DVg); DD_group <- rbindlist(DDg); X_state <- rbindlist(XS); X_group <- rbindlist(XG)
xj <- merge(X_state[quantity == "joint_effect", .(type, d, gdd, start, target, horizon, jp = point)], X_state[quantity == "disturbed_gdd_effect", .(type, d, gdd, start, target, horizon, dp = point)], by = c("type", "d", "gdd", "start", "target", "horizon"))
xj <- merge(xj, DD_state[, .(type, d, start, target, horizon, ep = point)], by = c("type", "d", "start", "target", "horizon"), allow.cartesian = TRUE)
ck("interaction: point row, joint - disturbed GDD effect equals the disturbance effect at GDD 0 of the table 4_03_dist_diff_by_state (independent code path; every cell, pp)", nrow(xj) == 32L * (sum(!INS) * 3L) && xj[, max(abs(jp - dp - ep))] < 1e-9, xj[, sprintf("max %.1e", max(abs(jp - dp - ep)))])
ck("disturbance tables: sizes (state 16 x cells x 3 horizons; interaction 4 x 32 x cells x 3 horizons)", nrow(DV_state) == 16L * sum(!INS) * 3L && nrow(X_state) == 4L * 32L * sum(!INS) * 3L && nrow(DV_group) == 16L * nrow(KEYS) && nrow(X_group) == 4L * 32L * nrow(KEYS))
XM <- rbind(X_state[, .(level = "state", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(quantity, horizon)], X_group[, .(level = "start group", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(quantity, horizon)])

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
fwrite(TT_state, file.path(OUT, "4_03_timing_by_state.csv")); fwrite(TD_state, file.path(OUT, "4_03_timing_diff_by_state.csv")); fwrite(TT_group, file.path(OUT, "4_03_timing_by_group.csv")); fwrite(TD_group, file.path(OUT, "4_03_timing_diff_by_group.csv"))
fwrite(DV_state, file.path(OUT, "4_03_dist_by_state.csv")); fwrite(DD_state, file.path(OUT, "4_03_dist_diff_by_state.csv")); fwrite(DV_group, file.path(OUT, "4_03_dist_by_group.csv")); fwrite(DD_group, file.path(OUT, "4_03_dist_diff_by_group.csv"))
fwrite(X_state, file.path(OUT, "4_03_gddx_by_state.csv")); fwrite(X_group, file.path(OUT, "4_03_gddx_by_group.csv")); fwrite(XM, file.path(OUT, "4_03_gddx_mc_summary.csv"))
cat("4_03 written:", nrow(CKD), "checks all ok\n"); print(CMPS)
