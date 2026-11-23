# ==============================================================================
# 4_06_moves.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 6: number of moves and returns (reads only; does NOT simulate).
# Run from the project root:  Rscript R/analysis/4_06_moves.R      (after the simulation chain: set `reference_gdd` of 4_00_simulate.R)
#
# Question: how dynamic and how cyclic are stands? Plan Step 3 row 6 (decided 22 Nov, R6.1-R6.3), from stands that start in state i (time in state 0, undisturbed):
#   E_N     expected number of moves by t = 10 / 25 / 50 y, E[N(t)] = (total moves of the n stands) / n; every change of the 13-state classification is a move (kept exits only); no split by type of move
#   P_ge1   P(N(t) >= 1), at least one move by t          P_ge2   P(N(t) >= 2), at least two moves by t
#   P_return  P(return by t): the first return to the start state, after any cycle (A -> B -> A and A -> B -> C -> A both count; only the first return is counted)
# Scenarios (design (4)): reference and GDD -1 / +1 SD (set `reference_gdd`); effects = GDD -1 / +1 minus reference, paired per draw (E_N in moves, probabilities in percentage points).
# Input: sim_reference_gdd_{reference,gdd_m1,gdd_p1}.rds: fields `nmove`, `nge1`, `nge2`, `ret` (draws x 3 horizons, counts over n = 1,000 stands; row 1 = point estimate, rows 2-2001 = the 2,000 joint draws),
#   `stay`, `fexit`, `route` (checks only). Start groups: thermal (boreal, pioneer, temperate, regen) and tolerance (intolerant, intermediate, tolerant) = median over the group's start states per draw (as rows 1 and 3).
# Monte Carlo error: for P_ge1, P_ge2, P_return the binomial SE sqrt(P (1 - P) / n), reported as in rows 1-4 (start group: the state(s) giving the median; differences: the upper bound sqrt(SE_a^2 + SE_b^2)).
#   NOT AVAILABLE for E_N: the simulation saves the total number of moves, not its square per stand, so the variance of the number of moves cannot be computed (columns mc_* are NA); the interval over draws contains it.
# Caveat (as row 2): returns are under-predicted about 2x (observed 806 vs predicted 403, Step 1 row 9), so P_return is a lower bound.
# Checks (4_06_checks.csv; the script stops if one fails): files and manifest as expected; for every start state, horizon, draw and scenario: P_ge1 = 1 - stay / n (independent field), P_ge1 = sum of first moves (fexit) / n,
#   P_ge2 <= P_ge1 <= E_N, E_N >= P_ge1 + P_ge2, P_return <= P_ge2, all non-decreasing in the horizon, sum of moves over the 90 routes (field route) = total moves; start-group medians equal a second code path.
# Test runs: environment variables P4_TEST_DIR (reads <dir>/sim, writes <dir>/out) and P4_NDRAW.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_06_{moves,diff}_by_{state,group}.csv, 4_06_mc_summary*.csv, 4_06_checks.csv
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
ck("files: n, n_draw, seed, block, rows, starts, zg equal the manifest in all three files; same seed and block (common random numbers); all fields saved", all(vapply(names(SCN), function(s) { x <- rd[[s]]$settings
   x$n == 1000L && x$n_draw == ND && identical(x$seed, 20261118L) && x$block == 25L && identical(as.integer(x$rows), 1:NR) && identical(x$starts, ORDER) && x$scn$zg == ZG[[s]] && x$scn$zc == 0 && x$scn$zs == 0 && x$scn$dist == "none" && identical(x$fields, "all") }, logical(1))))
GRPS <- rd$reference$groups$groups; GN <- names(GRPS)
ck("groups: the 7 saved lists equal R/00_groups.R", identical(GN, c("thermal: boreal", "thermal: pioneer", "thermal: temperate", "thermal: regen", "tolerance: intolerant", "tolerance: intermediate", "tolerance: tolerant")) &&
   all(vapply(GN, function(g) { k <- sub("^[a-z]+: ", "", g); v <- if (startsWith(g, "thermal")) GRP else TOL_GROUP; setequal(GRPS[[g]], names(v)[!is.na(v) & v == k]) }, logical(1))))
MSR <- c("E_N", "P_ge1", "P_ge2", "P_return"); V <- array(NA_real_, c(NR, NS, 3L, 4L, 3L), dimnames = list(NULL, ORDER, HOR, MSR, names(SCN)))
okc <- c(dim = TRUE, cnt = TRUE, g1stay = TRUE, g1fex = TRUE, ord = TRUE, ret = TRUE, mono = TRUE, route = TRUE)
for (s in names(SCN)) for (st in ORDER) { r <- rd[[s]]$res[[st]]; nm <- r$nmove; g1 <- r$nge1; g2 <- r$nge2; rt <- r$ret
  okc[["dim"]] <- okc[["dim"]] && all(vapply(list(nm, g1, g2, rt, r$stay), function(z) identical(dim(z), c(NR, 3L)), logical(1))) && identical(dim(r$route), c(NR, 90L, 3L))
  okc[["cnt"]] <- okc[["cnt"]] && all(g1 >= 0 & g1 <= N) && all(g2 >= 0 & g2 <= N) && all(rt >= 0 & rt <= N) && all(nm >= 0) && all(abs(nm - round(nm)) < 1e-9)
  okc[["g1stay"]] <- okc[["g1stay"]] && all(g1 == N - r$stay); okc[["g1fex"]] <- okc[["g1fex"]] && all(g1 == apply(r$fexit, c(1, 3), sum))
  okc[["ord"]] <- okc[["ord"]] && all(g2 <= g1) && all(g1 <= nm) && all(nm >= g1 + g2); okc[["ret"]] <- okc[["ret"]] && all(rt <= g2)
  okc[["mono"]] <- okc[["mono"]] && all(vapply(list(nm, g1, g2, rt), function(z) all(z[, 2] >= z[, 1]) && all(z[, 3] >= z[, 2]), logical(1)))
  okc[["route"]] <- okc[["route"]] && all(apply(r$route, c(1, 3), sum) == nm)
  V[, st, , "E_N", s] <- nm / N; V[, st, , "P_ge1", s] <- g1 / N; V[, st, , "P_ge2", s] <- g2 / N; V[, st, , "P_return", s] <- rt / N }
for (j in names(okc)) ck(sprintf("all 39 start x scenario files: %s", c(dim = "dimensions of nmove, nge1, nge2, ret, stay (draws x 3), route (draws x 90 x 3)", cnt = "counts in range (integers, 0 <= count <= n)", g1stay = "P_ge1 = 1 - stay / n (field stay)", g1fex = "P_ge1 = sum of first moves / n (field fexit)",
  ord = "P_ge2 <= P_ge1 <= E_N and E_N >= P_ge1 + P_ge2", ret = "P_return <= P_ge2", mono = "all four non-decreasing in the horizon", route = "moves summed over the 90 routes equal the total number of moves")[[j]]), okc[[j]])
rm(rd)
bse <- function(p) sqrt(p * (1 - p) / N); SEA <- function(a) { z <- a; z[] <- NA_real_; z }
SEv <- V; SEv[, , , "E_N", ] <- NA_real_; for (m in MSR[-1]) SEv[, , , m, ] <- bse(V[, , , m, ])
ck("binomial SE <= 0.5 / sqrt(n) for the three probabilities", max(SEv[, , , MSR[-1], ]) <= 0.5 / sqrt(N) + 1e-12)
mxs <- function(s) if (all(is.na(s))) NA_real_ else max(s, na.rm = TRUE); mds <- function(s) if (all(is.na(s))) NA_real_ else median(s, na.rm = TRUE)
cs <- function(v, se) { x <- v[DR]; s <- se[DR]; c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_se_point = se[1], mc_se_median = mds(s), mc_se_max = mxs(s), mc_var_share = if (all(is.na(s)) || var(x) == 0) NA_real_ else mean(s^2) / var(x)) }
dsm <- function(v, se, k) { x <- k * v[DR]; s <- k * se[DR]; c(point = k * v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_bound_point = k * se[1], mc_bound_median = mds(s), mc_bound_max = mxs(s)) }
SC <- function(m) if (m == "E_N") 1 else 100; UN <- function(m) if (m == "E_N") "moves" else "pp"
LS <- list(); LD <- list()
for (s in names(SCN)) for (st in ORDER) for (h in HOR) for (m in MSR) LS[[length(LS) + 1L]] <- c(list(scenario = s, start = st, horizon = as.integer(h), measure = m), as.list(cs(V[, st, h, m, s], SEv[, st, h, m, s])))
for (s in c("gdd_m1", "gdd_p1")) for (st in ORDER) for (h in HOR) for (m in MSR) LD[[length(LD) + 1L]] <- c(list(scenario = s, start = st, horizon = as.integer(h), measure = m, unit = UN(m)), as.list(dsm(V[, st, h, m, s] - V[, st, h, m, "reference"], sqrt(SEv[, st, h, m, s]^2 + SEv[, st, h, m, "reference"]^2), SC(m))))
T_state <- rbindlist(LS); D_state <- rbindlist(LD)
ck("state tables: 3 scenarios x 13 starts x 3 horizons x 4 measures (differences 2 scenarios)", nrow(T_state) == 3L * 13L * 3L * 4L && nrow(D_state) == 2L * 13L * 3L * 4L)

medse <- function(Vm, SE) { k <- ncol(Vm); if (k == 1L) return(list(v = Vm[, 1], se = SE[, 1])); O <- t(apply(Vm, 1, order)); r <- seq_len(nrow(Vm))
  if (k %% 2L == 1L) { i <- cbind(r, O[, (k + 1L) / 2L]); list(v = Vm[i], se = SE[i]) } else { a <- cbind(r, O[, k / 2L]); b <- cbind(r, O[, k / 2L + 1L]); list(v = (Vm[a] + Vm[b]) / 2, se = sqrt(SE[a]^2 + SE[b]^2) / 2) } }
SGL <- list(thermal = lapply(c("boreal", "pioneer", "temperate", "regen"), function(g) GRPS[[paste0("thermal: ", g)]]), tolerance = lapply(c("intolerant", "intermediate", "tolerant"), function(g) GRPS[[paste0("tolerance: ", g)]]))
names(SGL$thermal) <- c("boreal", "pioneer", "temperate", "regen"); names(SGL$tolerance) <- c("intolerant", "intermediate", "tolerant")
ck("start groups agree with R/00_groups.R", all(vapply(SGL$thermal, function(m) all(GRP[m] == GRP[m[1]]), logical(1))) && all(vapply(SGL$tolerance, function(m) all(TOL_GROUP[m] == TOL_GROUP[m[1]]), logical(1))))
GVv <- list(); medok <- TRUE; LG <- list(); LGD <- list()
for (gt in names(SGL)) for (sg in names(SGL[[gt]])) for (h in HOR) for (m in MSR) { ms <- SGL[[gt]][[sg]]
  for (s in names(SCN)) { M <- matrix(V[, ms, h, m, s], nrow = NR); r <- medse(M, matrix(SEv[, ms, h, m, s], nrow = NR)); medok <- medok && max(abs(r$v - apply(M, 1, median))) < 1e-12; GVv[[paste(gt, sg, h, m, s)]] <- r
    LG[[length(LG) + 1L]] <- c(list(scenario = s, grouping = gt, start_group = sg, n_start_states = length(ms), horizon = as.integer(h), measure = m), as.list(cs(r$v, r$se))) }
  for (s in c("gdd_m1", "gdd_p1")) { a <- GVv[[paste(gt, sg, h, m, s)]]; b <- GVv[[paste(gt, sg, h, m, "reference")]]
    LGD[[length(LGD) + 1L]] <- c(list(scenario = s, grouping = gt, start_group = sg, n_start_states = length(ms), horizon = as.integer(h), measure = m, unit = UN(m)), as.list(dsm(a$v - b$v, sqrt(a$se^2 + b$se^2), SC(m)))) } }
T_group <- rbindlist(LG); D_group <- rbindlist(LGD)
ck("start-group medians equal a second code path (apply(median)), every cell", medok)
ck("group tables: (4 + 3) groups x 3 horizons x 4 measures x 3 scenarios (differences 2)", nrow(T_group) == 7L * 3L * 4L * 3L && nrow(D_group) == 7L * 3L * 4L * 2L)
ck("single-state start group (regen, thermal): the group value equals the state value", max(abs(GVv[["thermal regen 50 E_N reference"]]$v - V[, "regen", "50", "E_N", "reference"])) < 1e-12)
mcs <- function(D, lev) D[measure != "E_N", .(level = lev, n_cells = .N, max_mc_se = max(mc_se_max), median_mc_se = median(mc_se_median), median_mc_var_share = median(mc_var_share[median >= .05], na.rm = TRUE)), by = .(scenario, horizon, measure)]
MC <- rbind(mcs(T_state, "state"), mcs(T_group, "start group"))
mcb <- function(D, lev) D[measure != "E_N", .(level = lev, n_cells = .N, max_mc_bound_pp = max(mc_bound_max), median_mc_bound_pp = median(mc_bound_median)), by = .(scenario, horizon, measure)]; MCD <- rbind(mcb(D_state, "state"), mcb(D_group, "start group"))
CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_06_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_06: a check failed (see 4_06_checks.csv); no result files written") }
fwrite(T_state, file.path(OUT, "4_06_moves_by_state.csv")); fwrite(D_state, file.path(OUT, "4_06_diff_by_state.csv")); fwrite(T_group, file.path(OUT, "4_06_moves_by_group.csv")); fwrite(D_group, file.path(OUT, "4_06_diff_by_group.csv")); fwrite(MC, file.path(OUT, "4_06_mc_summary.csv")); fwrite(MCD, file.path(OUT, "4_06_mc_summary_diff.csv"))
cat("4_06 written:", nrow(CKD), "checks all ok\n"); print(dcast(T_state[scenario == "reference" & horizon == 50], start ~ measure, value.var = "point")[match(ORDER, start)])
