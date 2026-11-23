# ==============================================================================
# 4_07_tolerance_shift.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 7: tolerance shift of moves (reads only; does NOT simulate).
# Run from the project root:  Rscript R/analysis/4_07_tolerance_shift.R      (after the simulation chain: set `reference_gdd` of 4_00_simulate.R, field `route`)
#
# Question: which way does succession run? Plan Step 3 row 7 (decided 22 Nov, R7.1, R7.2): for stands that start in state i (time in state 0, undisturbed), at t = 10 / 25 / 50 y,
#   jump sum J_i(t) = sum over routes r = (a -> b) of E[N_r(t)] x (s_b - s_a),   E[N_r(t)] = (moves along route r by t, summed over the n stands) / n,   s = shade-tolerance score `TOL_SCORE` (R/00_groups.R; Niinemets & Valladares 2006).
#   Positive = moves go towards more shade-tolerant states. Moves that involve regen or other_temperate (no score) are excluded; their share of the expected moves per start state is reported (`excluded_share`) [R7.1 option A].
#   The route table (4_07_route_by_state.csv) lists E[N_r(t)] and the contribution E[N_r(t)] (s_b - s_a) of every route, per start state. Everything is a moves-by-route count of the whole process (later moves of the stand included).
# Scenarios (design (4)): reference and GDD -1 / +1 SD (set `reference_gdd`); effects = GDD -1 / +1 minus reference, paired per draw, in score units (J) and percentage points (excluded share).
# Scores are fixed constants (intervals reflect the model draws only). Start groups: thermal and tolerance = median over the group's start states per draw (as rows 1, 3, 6).
# Monte Carlo error: NOT AVAILABLE (the simulation saves counts of moves per route, not their per-stand variance); the interval over draws contains it. Caveat: returns are under-predicted about 2x (as row 2), which affects back-and-forth moves.
# Checks (4_07_checks.csv; the script stops if one fails): files and manifest as expected; route labels = the 90 modelled routes of load_model (from -> to, both in the 13 states, no duplicates); for each start state the count of a route that leaves the
#   start state >= the first moves along it (field fexit) in every draw (this also tests the order of the route array); moves summed over all routes = total moves; scored + excluded = total; J equals a second code path (matrix product);
#   start-group medians equal a second code path.
# Test runs: environment variables P4_TEST_DIR (reads <dir>/sim, writes <dir>/out) and P4_NDRAW.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_07_{shift,diff}_by_{state,group}.csv, 4_07_route_by_state.csv, 4_07_checks.csv
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TESTD <- Sys.getenv("P4_TEST_DIR"); TEST <- nzchar(TESTD)
SIM <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
HOR <- c("10", "25", "50"); SCN <- c(reference = "reference", gdd_m1 = "gdd_m1", gdd_p1 = "gdd_p1"); ZG <- c(reference = 0, gdd_m1 = -1, gdd_p1 = 1)
ND <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
rd <- lapply(SCN, function(id) readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", id))))
man <- fread(file.path(SIM, "sim_reference_gdd_manifest.csv")); N <- rd$reference$settings$n
ck("manifest: 3 scenarios, 2,000 draws x 1,000 stands, zg = 0 / -1 / 1, zc = zs = 0, undisturbed", nrow(man) == 3L && all(man$n_draw == ND) && all(man$n_stands == N) && identical(as.numeric(man[match(SCN, scenario), zg]), as.numeric(ZG)) &&
   all(man$zc == 0) && all(man$zs == 0) && all(man$dist == "none"), paste(man$scenario, collapse = ","))
ck("files: n, n_draw, seed, block, rows, starts, zg equal the manifest in all three files; same seed and block; all fields saved", all(vapply(names(SCN), function(s) { x <- rd[[s]]$settings
   x$n == 1000L && x$n_draw == ND && identical(x$seed, 20261118L) && x$block == 25L && identical(as.integer(x$rows), 1:NR) && identical(x$starts, ORDER) && x$scn$zg == ZG[[s]] && x$scn$zc == 0 && x$scn$zs == 0 && x$scn$dist == "none" && identical(x$fields, "all") }, logical(1))))
GRPS <- rd$reference$groups$groups
LAB <- load_model(n_draw = 2000L, seed = DRAW_SEED, alpha_nonpos = "redraw")$modelled; NRT <- length(LAB); rt <- tstrsplit(LAB, "->", fixed = TRUE); FROM <- rt[[1]]; TO <- rt[[2]]
ck("route labels: 90 modelled routes 'from->to', states in the 13, no duplicates, no self-moves", NRT == 90L && all(FROM %in% ORDER) && all(TO %in% ORDER) && !anyDuplicated(LAB) && all(FROM != TO))
DS <- unname(TOL_SCORE[TO] - TOL_SCORE[FROM]); SCORED <- !is.na(DS); DS0 <- ifelse(SCORED, DS, 0)
ck("scores: 11 scored states; scored routes = routes with both ends scored (regen and other_temperate excluded)", sum(!is.na(TOL_SCORE[ORDER])) == 11L && identical(SCORED, !(FROM %in% c("regen", "other_temperate") | TO %in% c("regen", "other_temperate"))), sprintf("%d of 90 routes scored", sum(SCORED)))
MSR <- c("jump_sum", "expected_moves", "expected_moves_scored", "excluded_share")
V <- array(NA_real_, c(NR, NS, 3L, 4L, 3L), dimnames = list(NULL, ORDER, HOR, MSR, names(SCN))); RT <- array(NA_real_, c(NR, NS, NRT, 3L, 3L), dimnames = list(NULL, ORDER, LAB, HOR, names(SCN)))
okc <- c(dim = TRUE, sum = TRUE, fex = TRUE, split = TRUE, mm = TRUE); xmm <- 0
for (s in names(SCN)) for (st in ORDER) { r <- rd[[s]]$res[[st]]; R <- r$route; nm <- r$nmove
  okc[["dim"]] <- okc[["dim"]] && identical(dim(R), c(NR, NRT, 3L)) && identical(dim(nm), c(NR, 3L)); okc[["sum"]] <- okc[["sum"]] && all(apply(R, c(1, 3), sum) == nm)
  io <- which(FROM == st); for (q in io) okc[["fex"]] <- okc[["fex"]] && all(R[, q, ] >= r$fexit[, TO[q], ])
  for (h in 1:3) { Rh <- R[, , h] / N; J <- numeric(NR); for (q in which(SCORED)) J <- J + Rh[, q] * DS[q]; sc <- rowSums(Rh[, SCORED, drop = FALSE]); tot <- nm[, h] / N
    okc[["split"]] <- okc[["split"]] && all(abs(sc + rowSums(Rh[, !SCORED, drop = FALSE]) - tot) < 1e-12); J2 <- as.vector(Rh %*% DS0); xmm <- max(xmm, max(abs(J - J2)))
    V[, st, h, "jump_sum", s] <- J; V[, st, h, "expected_moves", s] <- tot; V[, st, h, "expected_moves_scored", s] <- sc; V[, st, h, "excluded_share", s] <- ifelse(tot > 0, 1 - sc / tot, NA_real_); RT[, st, , h, s] <- Rh } }
for (j in names(okc[1:4])) ck(sprintf("all 39 start x scenario files: %s", c(dim = "dimensions of route (draws x 90 x 3) and nmove", sum = "moves summed over the 90 routes equal the total number of moves", fex = "a route leaving the start state has at least as many moves as the first moves along it (fexit), every draw and horizon (tests the route order)", split = "scored + excluded moves = total moves")[[j]]), okc[[j]])
ck("jump sum equals a second code path (matrix product of route moves and score differences), every draw, state, horizon, scenario", xmm < 1e-12, sprintf("max %.1e", xmm)); rm(rd)
mds <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
cs <- function(v) { x <- v[DR]; if (all(is.na(x))) return(c(point = v[1], median = NA, lo = NA, hi = NA, n_draws_defined = 0)); c(point = v[1], median = median(x, na.rm = TRUE), lo = unname(quantile(x, .025, na.rm = TRUE)), hi = unname(quantile(x, .975, na.rm = TRUE)), n_draws_defined = sum(!is.na(x))) }
SCL <- function(m) if (m == "excluded_share") 100 else 1; UN <- function(m) if (m == "excluded_share") "pp" else if (m == "jump_sum") "score units" else "moves"
LS <- list(); LD <- list()
for (s in names(SCN)) for (st in ORDER) for (h in HOR) for (m in MSR) LS[[length(LS) + 1L]] <- c(list(scenario = s, start = st, horizon = as.integer(h), measure = m), as.list(cs(V[, st, h, m, s])))
for (s in c("gdd_m1", "gdd_p1")) for (st in ORDER) for (h in HOR) for (m in MSR) LD[[length(LD) + 1L]] <- c(list(scenario = s, start = st, horizon = as.integer(h), measure = m, unit = UN(m)), as.list(cs(SCL(m) * (V[, st, h, m, s] - V[, st, h, m, "reference"]))))
T_state <- rbindlist(LS); D_state <- rbindlist(LD)
LR <- list(); for (s in names(SCN)) for (st in ORDER) for (h in HOR) for (q in seq_len(NRT)) { v <- RT[, st, q, h, s]; LR[[length(LR) + 1L]] <- c(list(scenario = s, start = st, horizon = as.integer(h), route = LAB[q], from = FROM[q], to = TO[q], score_difference = DS[q]), as.list(setNames(cs(v), paste0("moves_", c("point", "median", "lo", "hi", "n_draws_defined")))), as.list(setNames(cs(v * DS[q])[1:4], paste0("contribution_", c("point", "median", "lo", "hi"))))) }
R_state <- rbindlist(LR)
ck("state tables: 3 scenarios x 13 starts x 3 horizons x 4 measures (differences 2 scenarios); route table 3 x 13 x 3 x 90", nrow(T_state) == 3L * 13L * 3L * 4L && nrow(D_state) == 2L * 13L * 3L * 4L && nrow(R_state) == 3L * 13L * 3L * 90L)
ck("route table: contributions of the scored routes add to the jump sum (point row, every start, horizon, scenario)", { w <- R_state[!is.na(contribution_point), .(s = sum(contribution_point)), by = .(scenario, start, horizon)]; z <- merge(w, T_state[measure == "jump_sum", .(scenario, start, horizon, point)], by = c("scenario", "start", "horizon")); nrow(z) == 117L && max(abs(z$s - z$point)) < 1e-12 })
medna <- function(Vm) { k <- rowSums(!is.na(Vm)); Vo <- Vm; Vo[is.na(Vo)] <- Inf; if (ncol(Vm) == 1L) return(Vm[, 1]); O <- t(apply(Vo, 1, order)); r <- seq_len(nrow(Vm)); lo <- (k + 1L) %/% 2L; hi <- k %/% 2L + 1L; no <- k == 0L; lo[no] <- 1L; hi[no] <- 1L
  v <- (Vm[cbind(r, O[cbind(r, lo)])] + Vm[cbind(r, O[cbind(r, hi)])]) / 2; v[no] <- NA_real_; v }
SGL <- list(thermal = setNames(lapply(c("boreal", "pioneer", "temperate", "regen"), function(g) GRPS[[paste0("thermal: ", g)]]), c("boreal", "pioneer", "temperate", "regen")), tolerance = setNames(lapply(c("intolerant", "intermediate", "tolerant"), function(g) GRPS[[paste0("tolerance: ", g)]]), c("intolerant", "intermediate", "tolerant")))
ck("start groups agree with R/00_groups.R", all(vapply(SGL$thermal, function(m) all(GRP[m] == GRP[m[1]]), logical(1))) && all(vapply(SGL$tolerance, function(m) all(TOL_GROUP[m] == TOL_GROUP[m[1]]), logical(1))))
GVv <- list(); medok <- TRUE; LG <- list(); LGD <- list()
for (gt in names(SGL)) for (sg in names(SGL[[gt]])) for (h in HOR) for (m in MSR) { ms <- SGL[[gt]][[sg]]
  for (s in names(SCN)) { M <- matrix(V[, ms, h, m, s], nrow = NR); v <- medna(M); medok <- medok && max(abs(v - apply(M, 1, mds)), na.rm = TRUE) < 1e-12; GVv[[paste(gt, sg, h, m, s)]] <- v
    LG[[length(LG) + 1L]] <- c(list(scenario = s, grouping = gt, start_group = sg, n_start_states = length(ms), horizon = as.integer(h), measure = m), as.list(cs(v))) }
  for (s in c("gdd_m1", "gdd_p1")) LGD[[length(LGD) + 1L]] <- c(list(scenario = s, grouping = gt, start_group = sg, n_start_states = length(ms), horizon = as.integer(h), measure = m, unit = UN(m)), as.list(cs(SCL(m) * (GVv[[paste(gt, sg, h, m, s)]] - GVv[[paste(gt, sg, h, m, "reference")]])))) }
T_group <- rbindlist(LG); D_group <- rbindlist(LGD)
ck("start-group medians equal a second code path (apply(median)), every cell", medok)
ck("group tables: 7 groups x 3 horizons x 4 measures x 3 scenarios (differences 2)", nrow(T_group) == 7L * 3L * 4L * 3L && nrow(D_group) == 7L * 3L * 4L * 2L)
ck("expected moves in the point row equal row 6 (4_06 table, E_N) where 4_06 has been run", { f <- file.path(OUT, "4_06_moves_by_state.csv"); if (TEST || !file.exists(f)) TRUE else { a <- fread(f)[measure == "E_N", .(scenario, start, horizon, e6 = point)]; z <- merge(a, T_state[measure == "expected_moves", .(scenario, start, horizon, point)], by = c("scenario", "start", "horizon")); nrow(z) == 117L && max(abs(z$point - z$e6)) < 1e-12 } })
CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_07_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_07: a check failed (see 4_07_checks.csv); no result files written") }
fwrite(T_state, file.path(OUT, "4_07_shift_by_state.csv")); fwrite(D_state, file.path(OUT, "4_07_diff_by_state.csv")); fwrite(T_group, file.path(OUT, "4_07_shift_by_group.csv")); fwrite(D_group, file.path(OUT, "4_07_diff_by_group.csv")); fwrite(R_state, file.path(OUT, "4_07_route_by_state.csv"))
cat("4_07 written:", nrow(CKD), "checks all ok\n"); print(dcast(T_state[scenario == "reference" & horizon == 50 & measure %in% c("jump_sum", "excluded_share")], start ~ measure, value.var = "point")[match(ORDER, start)])
