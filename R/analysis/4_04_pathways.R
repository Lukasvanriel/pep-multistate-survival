# ==============================================================================
# 4_04_pathways.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 4: pathway probabilities (reads only; does NOT simulate).
# Run from the project root:  Rscript R/analysis/4_04_pathways.R      (after the simulation chain of 4_00_simulate.R)
#
# Question: which route do stands take, e.g. through regen or pioneer before temperate? Plan Step 3 row 4 (decided 22 Nov, R4.1-R4.3):
#   joint probability P(i; k before j, t) that a stand from start state i (time in state 0) enters thermal group k at some time before its first entry into thermal group j AND enters j by t = 10 / 25 / 50 y;
#   j = temperate, boreal, pioneer; k = the two other thermal groups and regen (9 pairs "k before j"); the start state is never a k state (the engine excludes it from k's entry; field `pw` of reduce_process).
#   F_j(t) (row 3) is shown next to it as measure `F_target`.
# Added (Lukas 23 Nov): measure `share` = P(i; k before j, t) / F_j(t), the share of the stands that reach j by t that came through k (R4.1 option B; per draw; undefined in draws with F_j = 0; cells with median F_j(t) < 0.05 are flagged
#   `reportable = 0` and left grey in the figures). Routes are not exclusive (a stand can pass through several k), so the shares of different k do not add to 1.
# Undefined cells (Lukas 23 Nov, grey): a start state (or start group) inside j or inside k; no rows in the tables.
# Scenarios (design (4)): reference and GDD -1 / +1 SD (set `reference_gdd`); the disturbance scenarios of row 2 (set `disturbance`, GDD 0: disturbed minus undisturbed, pp) and the GDD interaction (set `disturbance_gdd`, as rows 2 and 3:
#   undisturbed GDD effect, disturbed GDD effect, interaction, joint effect, pp), for the measures joint and share (Lukas 23 Nov).
# Input: data-output/<RUN_TAG>/analysis/4_process/sim/sim_{reference_gdd,disturbance,disturbance_gdd}_*.rds (+ manifests); fields `pw` (draws x 9 pairs x 3 horizons, counts out of n = 1,000; row 1 = point estimate, rows 2-2001 = the
#   2,000 joint draws), `gfe` (F_j), `gfe_t`, `fexit`, `occ` (checks only). Uncertainty, effects, Monte Carlo error: as rows 1-3. Monte Carlo SE: joint and F: binomial sqrt(p(1-p)/n); share: sqrt(s(1-s)/(n F_j)) (conditional on the stands
#   that reached j; approximate); differences: sqrt(SE_a^2 + SE_b^2) (overstates, common random numbers).
# Start groups (thermal only, as the targets): boreal / pioneer / temperate / regen = median over the group's start states per draw (joint, F_target); for `share` the median over the members' shares, members with F_j = 0 left out
#   (as the timing in row 3); the Monte Carlo SE of a start-group value is that of the state(s) giving the median.
# Checks (4_04_checks.csv; the script stops if one fails): files and manifests as expected; for every file: pw dimensions; 0 <= pw <= n; pw <= entered j (gfe) and <= entered k (gfe, independent field); pw non-decreasing in the horizon;
#   pw = 0 for a start inside j; start-group medians equal a second code path; interaction identities as row 2; F_target equals the row-3 table where 4_03 has been run.
# Test runs: environment variables P4_TEST_DIR (reads <dir>/sim, writes <dir>/out) and P4_NDRAW.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_04_{pathway,diff,dist,dist_diff,gddx}_by_{state,group}.csv, 4_04_gddx_mc_summary.csv, 4_04_mc_summary*.csv, 4_04_checks.csv
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TESTD <- Sys.getenv("P4_TEST_DIR"); TEST <- nzchar(TESTD)
SIM <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
HOR <- c("10", "25", "50"); SCN <- c(reference = "reference", gdd_m1 = "gdd_m1", gdd_p1 = "gdd_p1"); ZG <- c(reference = 0, gdd_m1 = -1, gdd_p1 = 1)
ND <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
PP <- PROC_PATHS; NP <- nrow(PP); PN <- PP$name; TG4 <- PROC_TGRP; MS <- c("joint", "share", "F_target"); MS2 <- c("joint", "share")
thg <- unname(GRP[ORDER])
INJ <- outer(seq_len(NS), seq_len(NP), function(i, q) thg[i] == PP$j[q]); MASK <- INJ | outer(seq_len(NS), seq_len(NP), function(i, q) thg[i] == PP$k[q])   # start inside j; start inside j or k (undefined)

# ---- read the reference set -------------------------------------------------------------------------------------------------------------------------------------
rd <- lapply(SCN, function(id) readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", id))))
man <- fread(file.path(SIM, "sim_reference_gdd_manifest.csv")); N <- rd$reference$settings$n
ck("manifest: 3 scenarios, 2,000 draws x 1,000 stands, zg = 0 / -1 / 1, zc = zs = 0, undisturbed", nrow(man) == 3L && all(man$n_draw == ND) && all(man$n_stands == N) && identical(as.numeric(man[match(SCN, scenario), zg]), as.numeric(ZG)) &&
   all(man$zc == 0) && all(man$zs == 0) && all(man$dist == "none"), paste(man$scenario, collapse = ","))
ck("files: n, n_draw, seed, block, rows, starts, zg equal the manifest in all three files; same seed and block (common random numbers)", all(vapply(names(SCN), function(s) { x <- rd[[s]]$settings
   x$n == 1000L && x$n_draw == ND && identical(x$seed, 20261118L) && x$block == 25L && identical(as.integer(x$rows), 1:NR) && identical(x$starts, ORDER) && x$scn$zg == ZG[[s]] && x$scn$zc == 0 && x$scn$zs == 0 && x$scn$dist == "none" && identical(x$fields, "all") }, logical(1))))
GRPS <- rd$reference$groups$groups; GN <- names(GRPS)
ck("groups: the 7 saved lists equal R/00_groups.R (thermal lists used here)", identical(GN, c("thermal: boreal", "thermal: pioneer", "thermal: temperate", "thermal: regen", "tolerance: intolerant", "tolerance: intermediate", "tolerance: tolerant")) &&
   all(vapply(TG4, function(g) setequal(GRPS[[paste0("thermal: ", g)]], names(GRP)[!is.na(GRP) & GRP == g]), logical(1))))
SG <- lapply(setNames(TG4, TG4), function(g) GRPS[[paste0("thermal: ", g)]])

# Pget: one simulation file -> joint probability P and F_j (both draws x start x pair x horizon, proportions) and the file checks
Pget <- function(x) { P <- Fj <- array(NA_real_, c(NR, NS, NP, 3L), dimnames = list(NULL, ORDER, PN, HOR)); ok <- c(dim = TRUE, cnt = TRUE, le_F = TRUE, le_k = TRUE, mono = TRUE, inj = TRUE, tcons = TRUE)
  for (i in seq_len(NS)) { r <- x$res[[ORDER[i]]]; w <- r$pw; g <- r$gfe
    ok[["dim"]] <- ok[["dim"]] && identical(dim(w), c(NR, NP, 3L)) && identical(dimnames(w)[[2]], PN) && identical(dimnames(w)[[3]], HOR) && identical(dimnames(g)[[2]], GN) && identical(dim(g), c(NR, 7L, 3L))
    gj <- g[, paste0("thermal: ", PP$j), , drop = FALSE]; gk <- g[, paste0("thermal: ", PP$k), , drop = FALSE]
    ok[["cnt"]] <- ok[["cnt"]] && all(w >= 0 & w <= N) && all(abs(w - round(w)) < 1e-9); ok[["le_F"]] <- ok[["le_F"]] && all(w <= gj); ok[["le_k"]] <- ok[["le_k"]] && all(w <= gk)
    ok[["mono"]] <- ok[["mono"]] && all(w[, , 2] >= w[, , 1]) && all(w[, , 3] >= w[, , 2]); ok[["inj"]] <- ok[["inj"]] && all(w[, INJ[i, ], ] == 0)
    ok[["tcons"]] <- ok[["tcons"]] && all(r$gfe_t[, , c("10", "25", "50")] == g)
    P[, i, , ] <- w / N; Fj[, i, , ] <- gj / N }
  list(P = P, Fj = Fj, ok = ok) }
RS <- lapply(rd, Pget); rm(rd)
FOK <- lapply(RS, function(s) s$ok)

# ---- values: state and start group ---------------------------------------------------------------------------------------------------------------------------------
bse <- function(p) sqrt(p * (1 - p) / N)
SV <- function(S, ms, st, qn, h) { p <- S$P[, st, qn, h]; f <- S$Fj[, st, qn, h]
  if (ms == "joint") return(list(v = p, se = bse(p))); if (ms == "F_target") return(list(v = f, se = bse(f)))
  s <- ifelse(f > 0, p / f, NA_real_); list(v = s, se = sqrt(s * (1 - s) / (f * N))) }
medse <- function(V, SE) { k <- ncol(V); if (k == 1L) return(list(v = V[, 1], se = SE[, 1])); O <- t(apply(V, 1, order)); r <- seq_len(nrow(V))
  if (k %% 2L == 1L) { i <- cbind(r, O[, (k + 1L) / 2L]); list(v = V[i], se = SE[i]) } else { a <- cbind(r, O[, k / 2L]); b <- cbind(r, O[, k / 2L + 1L]); list(v = (V[a] + V[b]) / 2, se = sqrt(SE[a]^2 + SE[b]^2) / 2) } }
medna <- function(V, SE) { if (ncol(V) == 1L) return(list(v = V[, 1], se = SE[, 1])); n <- nrow(V); k <- rowSums(!is.na(V)); Vo <- V; Vo[is.na(Vo)] <- Inf; O <- t(apply(Vo, 1, order)); r <- seq_len(n)
  lo <- (k + 1L) %/% 2L; hi <- k %/% 2L + 1L; no <- k == 0L; lo[no] <- 1L; hi[no] <- 1L; ia <- cbind(r, O[cbind(r, lo)]); ib <- cbind(r, O[cbind(r, hi)])
  v <- (V[ia] + V[ib]) / 2; se <- ifelse(lo == hi, SE[ia], sqrt(SE[ia]^2 + SE[ib]^2) / 2); v[no] <- NA_real_; se[no] <- NA_real_; list(v = v, se = se) }
GC <- new.env(); medok <- TRUE; REFCHK <- FALSE
GVF <- function(S, ms, sg, qn, h, tag) { key <- paste(tag, ms, sg, qn, h, sep = "|"); if (!is.null(GC[[key]])) return(GC[[key]]); mem <- SG[[sg]]
  p <- matrix(S$P[, mem, qn, h], nrow = NR); f <- matrix(S$Fj[, mem, qn, h], nrow = NR)
  r <- if (ms == "joint") medse(p, bse(p)) else if (ms == "F_target") medse(f, bse(f)) else { s <- ifelse(f > 0, p / f, NA_real_); medna(s, sqrt(s * (1 - s) / (f * N))) }
  if (REFCHK) medok <<- medok && max(abs(r$v - apply(if (ms == "joint") p else if (ms == "F_target") f else ifelse(f > 0, p / f, NA_real_), 1, median, na.rm = TRUE)), na.rm = TRUE) < 1e-12
  GC[[key]] <- r; r }
SK <- CJ(st = ORDER, q = seq_len(NP), h = HOR)[!MASK[cbind(match(st, ORDER), q)]]; GK <- CJ(sg = TG4, q = seq_len(NP), h = HOR)[PP$j[q] != sg & PP$k[q] != sg]
ck("cells: 13 start states x 9 pairs minus the start-inside-j-or-k cells, 3 horizons; start groups likewise", nrow(SK) == sum(!MASK) * 3L && nrow(GK) == (4L * NP - sum(outer(TG4, seq_len(NP), function(g, q) PP$j[q] == g | PP$k[q] == g))) * 3L, sprintf("%d state cells, %d start-group cells", nrow(SK), nrow(GK)))

cs <- function(a) { x <- a$v[DR]; s <- a$se[DR]; d <- sum(!is.na(x)); if (d == 0L) return(c(point = a$v[1], median = NA, lo = NA, hi = NA, n_draws_defined = 0, mc_se_point = NA, mc_se_median = NA, mc_se_max = NA, mc_var_share = NA))
  c(point = a$v[1], median = median(x, na.rm = TRUE), lo = unname(quantile(x, .025, na.rm = TRUE)), hi = unname(quantile(x, .975, na.rm = TRUE)), n_draws_defined = d, mc_se_point = a$se[1], mc_se_median = median(s, na.rm = TRUE), mc_se_max = max(s, na.rm = TRUE),
    mc_var_share = if (d > 2L && var(x, na.rm = TRUE) > 0) mean(s^2, na.rm = TRUE) / var(x, na.rm = TRUE) else NA_real_) }
ds <- function(v, se) { x <- v[DR]; s <- se[DR]; d <- sum(!is.na(x)); if (d == 0L) return(c(point = v[1], median = NA, lo = NA, hi = NA, n_draws_defined = 0, mc_bound_point = NA, mc_bound_median = NA, mc_bound_max = NA))
  c(point = v[1], median = median(x, na.rm = TRUE), lo = unname(quantile(x, .025, na.rm = TRUE)), hi = unname(quantile(x, .975, na.rm = TRUE)), n_draws_defined = d, mc_bound_point = se[1], mc_bound_median = median(s, na.rm = TRUE), mc_bound_max = max(s, na.rm = TRUE)) }
dif <- function(a, b) ds(100 * (a$v - b$v), 100 * sqrt(a$se^2 + b$se^2)); fmed <- function(f) median(f$v[DR]); rp <- function(ms, fm) if (ms == "share") as.numeric(fm >= 0.05) else 1

LS <- list(); LD <- list(); LG <- list(); LGD <- list()
for (i in seq_len(nrow(SK))) { st <- SK$st[i]; qn <- PN[SK$q[i]]; h <- SK$h[i]; kk <- list(start = st, route = PP$k[SK$q[i]], target = PP$j[SK$q[i]], horizon = as.integer(h))
  FM <- vapply(names(SCN), function(s) fmed(SV(RS[[s]], "F_target", st, qn, h)), 0)
  for (ms in MS) { A <- lapply(RS, function(S) SV(S, ms, st, qn, h))
    for (s in names(SCN)) LS[[length(LS) + 1L]] <- c(list(scenario = s), kk, list(measure = ms, F_target_median = FM[[s]], reportable = rp(ms, FM[[s]])), as.list(cs(A[[s]])))
    for (s in c("gdd_m1", "gdd_p1")) LD[[length(LD) + 1L]] <- c(list(scenario = s), kk, list(measure = ms, reportable = rp(ms, min(FM[[s]], FM[["reference"]]))), as.list(dif(A[[s]], A$reference))) } }
for (i in seq_len(nrow(GK))) { sg <- GK$sg[i]; qn <- PN[GK$q[i]]; h <- GK$h[i]; kk <- list(start_group = sg, n_start_states = length(SG[[sg]]), route = PP$k[GK$q[i]], target = PP$j[GK$q[i]], horizon = as.integer(h)); REFCHK <- TRUE
  FM <- vapply(names(SCN), function(s) fmed(GVF(RS[[s]], "F_target", sg, qn, h, s)), 0)
  for (ms in MS) { A <- lapply(setNames(names(SCN), names(SCN)), function(s) GVF(RS[[s]], ms, sg, qn, h, s))
    for (s in names(SCN)) LG[[length(LG) + 1L]] <- c(list(scenario = s), kk, list(measure = ms, F_target_median = FM[[s]], reportable = rp(ms, FM[[s]])), as.list(cs(A[[s]])))
    for (s in c("gdd_m1", "gdd_p1")) LGD[[length(LGD) + 1L]] <- c(list(scenario = s), kk, list(measure = ms, reportable = rp(ms, min(FM[[s]], FM[["reference"]]))), as.list(dif(A[[s]], A$reference))) } }
REFCHK <- FALSE
T_state <- rbindlist(LS); D_state <- rbindlist(LD); T_group <- rbindlist(LG); D_group <- rbindlist(LGD)
ck("tables: state = 3 scenarios x cells x 3 measures (differences 2 scenarios); start group likewise", nrow(T_state) == 3L * nrow(SK) * 3L && nrow(D_state) == 2L * nrow(SK) * 3L && nrow(T_group) == 3L * nrow(GK) * 3L && nrow(D_group) == 2L * nrow(GK) * 3L)
ck("no table row for a start state or start group inside j or k", !any(T_state[, thg[match(start, ORDER)] == target | thg[match(start, ORDER)] == route]) && !any(T_group[, start_group == target | start_group == route]))
ck("joint and F_target in [0, 1]; share in [0, 1]; share = joint / F_target in the point row (reportable cells)", all(T_state[measure != "share", point] >= 0 & T_state[measure != "share", point] <= 1) && all(T_state[measure == "share", point] >= 0 & T_state[measure == "share", point] <= 1, na.rm = TRUE) && {
  w <- dcast(T_state[scenario == "reference"], start + route + target + horizon ~ measure, value.var = "point"); max(abs(w$share - w$joint / w$F_target), na.rm = TRUE) < 1e-12 })
ck("joint <= F_target in the median, every cell", all(dcast(T_state, scenario + start + route + target + horizon ~ measure, value.var = "median")[, joint <= F_target + 1e-12]))
ck("start-group medians equal a second code path (apply(median, na.rm)), reference and GDD sets, every cell and measure", medok)
ck("single-state start group (regen): start-group value equals the state value (joint, point, all draws)", max(abs(GVF(RS$reference, "joint", "regen", "boreal before temperate", "50", "reference")$v - RS$reference$P[, "regen", "boreal before temperate", "50"])) < 1e-12)
if (!TEST && file.exists(file.path(OUT, "4_03_first_passage_by_state.csv"))) { r3 <- fread(file.path(OUT, "4_03_first_passage_by_state.csv"))[grouping == "thermal", .(scenario, start, target, horizon, f3 = point)]
  m3 <- merge(unique(T_state[measure == "F_target", .(scenario, start, target, horizon, point)]), r3, by = c("scenario", "start", "target", "horizon")); ck("F_target equals the row-3 table 4_03_first_passage_by_state (point, thermal targets, every common cell)", nrow(m3) > 0 && max(abs(m3$point - m3$f3)) < 1e-12, nrow(m3)) }

# ---- disturbance scenarios and the GDD interaction (as row 2 / row 3) -------------------------------------------------------------------------------------------------
DT4 <- c("fire", "pest", "harv_light", "harv_heavy"); DV <- c(0, 10, 25, 40); GS <- c(m1 = -1, p1 = 1)
DIDS <- as.vector(t(outer(DT4, DV, function(a, b) sprintf("%s_d%d", a, b)))); XIDS <- as.vector(outer(DIDS, names(GS), function(a, b) sprintf("%s_g%s", a, b)))
manD <- fread(file.path(SIM, "sim_disturbance_manifest.csv")); manX <- fread(file.path(SIM, "sim_disturbance_gdd_manifest.csv"))
ck("manifests: disturbance 16 scenarios and disturbance_gdd 32 scenarios (GDD -1 / +1), n_draw, n_stands as the reference, CMI = soil = 0", nrow(manD) == 16L && setequal(manD$scenario, DIDS) && all(manD$n_draw == ND & manD$n_stands == N & manD$zg == 0 & manD$zc == 0 & manD$zs == 0) &&
   nrow(manX) == 32L && setequal(manX$scenario, XIDS) && all(manX$n_draw == ND & manX$n_stands == N & manX$zc == 0 & manX$zs == 0) && all(manX$zg == GS[sub("^.*_g", "", manX$scenario)]))
ID1 <- 0; ID2 <- 0; Z0 <- 0; mx <- function(z) { z <- z[!is.na(z)]; if (length(z)) max(abs(z)) else 0 }
e4 <- function(ya, yb, yc, yr, chk = TRUE) { f <- function(v, ...) ds(100 * v, 100 * sqrt(Reduce(`+`, lapply(list(...), function(z) z^2))))
  und <- yc$v - yr$v; dis <- ya$v - yb$v; int <- dis - und; jnt <- ya$v - yr$v
  if (chk) { ID1 <<- max(ID1, mx(100 * (jnt - (yb$v - yr$v) - dis))); ID2 <<- max(ID2, mx(100 * (und + int - dis))); z0 <- e4(yb, yb, yr, yr, chk = FALSE)$raw; Z0 <<- max(Z0, mx(100 * unlist(z0))) }
  list(undisturbed_gdd_effect = f(und, yc$se, yr$se), disturbed_gdd_effect = f(dis, ya$se, yb$se), interaction = f(int, ya$se, yb$se, yc$se, yr$se), joint_effect = f(jnt, ya$se, yr$se), raw = list(und = und, dis = dis, int = int)) }
QN <- c("undisturbed_gdd_effect", "disturbed_gdd_effect", "interaction", "joint_effect"); push <- function(L, e, ...) { for (q in QN) L[[length(L) + 1L]] <- c(list(...), list(quantity = q), as.list(e[[q]])); L }
rmtag <- function(tg) { ks <- ls(GC, all.names = TRUE); rm(list = ks[startsWith(ks, paste0(tg, "|"))], envir = GC) }
DVs <- list(); DDs <- list(); DVg <- list(); DDg <- list(); XS <- list(); XG <- list(); POK <- list()
for (id in DIDS) { x <- readRDS(file.path(SIM, sprintf("sim_disturbance_%s.rds", id))); mi <- manD[scenario == id]; typ <- mi$dist; dd <- mi$d
  ck(sprintf("%s: file settings (n, draws, seed, block, rows, starts, type, d, zg = zc = zs = 0) as the manifest and the reference", id), x$settings$n == N && x$settings$n_draw == ND && identical(x$settings$seed, 20261118L) && x$settings$block == 25L &&
     identical(as.integer(x$settings$rows), 1:NR) && identical(x$settings$starts, ORDER) && x$settings$scn$dist == typ && x$settings$scn$d == dd && x$settings$scn$zg == 0 && x$settings$scn$zc == 0 && x$settings$scn$zs == 0 && all(c("pw", "gfe", "gfe_t") %in% names(x$res$regen)))
  S <- Pget(x); POK[[id]] <- S$ok; rm(x)
  for (i in seq_len(nrow(SK))) { st <- SK$st[i]; qn <- PN[SK$q[i]]; h <- SK$h[i]; kk <- list(type = typ, d = dd, start = st, route = PP$k[SK$q[i]], target = PP$j[SK$q[i]], horizon = as.integer(h))
    fa <- fmed(SV(S, "F_target", st, qn, h)); fr <- fmed(SV(RS$reference, "F_target", st, qn, h))
    for (ms in MS2) { a <- SV(S, ms, st, qn, h); b <- SV(RS$reference, ms, st, qn, h)
      DVs[[length(DVs) + 1L]] <- c(kk, list(measure = ms, F_target_median = fa, reportable = rp(ms, fa)), as.list(cs(a))); DDs[[length(DDs) + 1L]] <- c(kk, list(measure = ms, reportable = rp(ms, min(fa, fr))), as.list(dif(a, b))) } }
  for (i in seq_len(nrow(GK))) { sg <- GK$sg[i]; qn <- PN[GK$q[i]]; h <- GK$h[i]; kk <- list(type = typ, d = dd, start_group = sg, n_start_states = length(SG[[sg]]), route = PP$k[GK$q[i]], target = PP$j[GK$q[i]], horizon = as.integer(h))
    fa <- fmed(GVF(S, "F_target", sg, qn, h, id)); fr <- fmed(GVF(RS$reference, "F_target", sg, qn, h, "reference"))
    for (ms in MS2) { a <- GVF(S, ms, sg, qn, h, id); b <- GVF(RS$reference, ms, sg, qn, h, "reference")
      DVg[[length(DVg) + 1L]] <- c(kk, list(measure = ms, F_target_median = fa, reportable = rp(ms, fa)), as.list(cs(a))); DDg[[length(DDg) + 1L]] <- c(kk, list(measure = ms, reportable = rp(ms, min(fa, fr))), as.list(dif(a, b))) } }
  for (gk in names(GS)) { idg <- sprintf("%s_g%s", id, gk); x2 <- readRDS(file.path(SIM, sprintf("sim_disturbance_gdd_%s.rds", idg))); gg <- GS[[gk]]
    ck(sprintf("%s: file settings (n, draws, seed, block, rows, starts, type, d, zg = %g, zc = zs = 0) as the manifest and the reference", idg, gg), x2$settings$n == N && x2$settings$n_draw == ND && identical(x2$settings$seed, 20261118L) && x2$settings$block == 25L &&
       identical(as.integer(x2$settings$rows), 1:NR) && identical(x2$settings$starts, ORDER) && x2$settings$scn$dist == typ && x2$settings$scn$d == dd && x2$settings$scn$zg == gg && x2$settings$scn$zc == 0 && x2$settings$scn$zs == 0 && all(c("pw", "gfe", "gfe_t") %in% names(x2$res$regen)))
    S2 <- Pget(x2); POK[[idg]] <- S2$ok; rm(x2); U <- RS[[paste0("gdd_", gk)]]; R0 <- RS$reference
    for (i in seq_len(nrow(SK))) { st <- SK$st[i]; qn <- PN[SK$q[i]]; h <- SK$h[i]; fm4 <- min(fmed(SV(S2, "F_target", st, qn, h)), fmed(SV(S, "F_target", st, qn, h)), fmed(SV(U, "F_target", st, qn, h)), fmed(SV(R0, "F_target", st, qn, h)))
      for (ms in MS2) XS <- push(XS, e4(SV(S2, ms, st, qn, h), SV(S, ms, st, qn, h), SV(U, ms, st, qn, h), SV(R0, ms, st, qn, h)), type = typ, d = dd, gdd = gg, start = st, route = PP$k[SK$q[i]], target = PP$j[SK$q[i]], horizon = as.integer(h), measure = ms, reportable = rp(ms, fm4)) }
    for (i in seq_len(nrow(GK))) { sg <- GK$sg[i]; qn <- PN[GK$q[i]]; h <- GK$h[i]; tU <- paste0("gdd_", gk)
      fm4 <- min(fmed(GVF(S2, "F_target", sg, qn, h, idg)), fmed(GVF(S, "F_target", sg, qn, h, id)), fmed(GVF(U, "F_target", sg, qn, h, tU)), fmed(GVF(R0, "F_target", sg, qn, h, "reference")))
      for (ms in MS2) XG <- push(XG, e4(GVF(S2, ms, sg, qn, h, idg), GVF(S, ms, sg, qn, h, id), GVF(U, ms, sg, qn, h, tU), GVF(R0, ms, sg, qn, h, "reference")), type = typ, d = dd, gdd = gg, start_group = sg, n_start_states = length(SG[[sg]]), route = PP$k[GK$q[i]], target = PP$j[GK$q[i]], horizon = as.integer(h), measure = ms, reportable = rp(ms, fm4)) }
    rmtag(idg); rm(S2) }
  rmtag(id); cat(id, "done\n"); rm(S) }
FKM <- do.call(rbind, c(FOK, POK)); for (j in colnames(FKM)) ck(sprintf("all 51 files (3 reference, 16 disturbance, 32 disturbance_gdd): %s", c(dim = "pw and gfe dimensions and dimnames", cnt = "pw are integer counts in [0, n]", le_F = "pw <= stands that entered j (gfe)", le_k = "pw <= stands that entered k (gfe)",
  mono = "pw non-decreasing in the horizon", inj = "pw = 0 for a start inside j", tcons = "gfe_t at 10 / 25 / 50 y equals gfe")[[j]]), all(FKM[, j]))
ck("interaction: joint effect = disturbance effect at GDD 0 + disturbed GDD effect, and interaction = disturbed - undisturbed GDD effect, every draw and cell (state and group, both measures; max |difference| in pp)", max(ID1, ID2) < 1e-9, sprintf("max %.1e / %.1e pp", ID1, ID2))
ck("interaction: at GDD 0 (the same scenario twice) the disturbed GDD effect and the interaction are exactly 0 (pairing sanity)", Z0 == 0, sprintf("max |value| %.1e pp", Z0))
DV_state <- rbindlist(DVs); DD_state <- rbindlist(DDs); DV_group <- rbindlist(DVg); DD_group <- rbindlist(DDg); X_state <- rbindlist(XS); X_group <- rbindlist(XG)
for (ms in MS2) { xj <- merge(X_state[quantity == "joint_effect" & measure == ms, .(type, d, gdd, start, route, target, horizon, jp = point)], X_state[quantity == "disturbed_gdd_effect" & measure == ms, .(type, d, gdd, start, route, target, horizon, dp = point)], by = c("type", "d", "gdd", "start", "route", "target", "horizon"))
  xj <- merge(xj, DD_state[measure == ms, .(type, d, start, route, target, horizon, ep = point)], by = c("type", "d", "start", "route", "target", "horizon"), allow.cartesian = TRUE); xj <- xj[!is.na(jp) & !is.na(dp) & !is.na(ep)]
  ck(sprintf("interaction (%s): point row, joint - disturbed GDD effect equals the disturbance effect at GDD 0 of the table 4_04_dist_diff_by_state (independent code path; every defined cell, pp)", ms), nrow(xj) > 0 && xj[, max(abs(jp - dp - ep))] < 1e-9, xj[, sprintf("%d cells, max %.1e", .N, max(abs(jp - dp - ep)))]) }
ck("disturbance tables: sizes (state 16 x cells x 2 measures; interaction 4 x 32 x cells x 2 measures; start groups likewise)", nrow(DV_state) == 16L * nrow(SK) * 2L && nrow(X_state) == 4L * 32L * nrow(SK) * 2L && nrow(DV_group) == 16L * nrow(GK) * 2L && nrow(X_group) == 4L * 32L * nrow(GK) * 2L)

# ---- write ----------------------------------------------------------------------------------------------------------------------------------------------------------
CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_04_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_04: a check failed (see 4_04_checks.csv); no result files written") }
fwrite(T_state, file.path(OUT, "4_04_pathway_by_state.csv")); fwrite(D_state, file.path(OUT, "4_04_diff_by_state.csv")); fwrite(T_group, file.path(OUT, "4_04_pathway_by_group.csv")); fwrite(D_group, file.path(OUT, "4_04_diff_by_group.csv"))
fwrite(DV_state, file.path(OUT, "4_04_dist_by_state.csv")); fwrite(DD_state, file.path(OUT, "4_04_dist_diff_by_state.csv")); fwrite(DV_group, file.path(OUT, "4_04_dist_by_group.csv")); fwrite(DD_group, file.path(OUT, "4_04_dist_diff_by_group.csv"))
fwrite(X_state, file.path(OUT, "4_04_gddx_by_state.csv")); fwrite(X_group, file.path(OUT, "4_04_gddx_by_group.csv"))
# ---- Monte Carlo summaries ------------------------------------------------------------------------------------------------------------------------------------------
mcs <- function(D, lev) D[, .(level = lev, n_cells = .N, max_mc_se = max(mc_se_max, na.rm = TRUE), median_mc_se = median(mc_se_median, na.rm = TRUE), n_cells_main = sum(reportable == 1 & median >= .05, na.rm = TRUE),
  median_mc_var_share_main = median(mc_var_share[reportable == 1 & median >= .05], na.rm = TRUE), max_mc_var_share_main = suppressWarnings(max(mc_var_share[reportable == 1 & median >= .05], na.rm = TRUE))), by = .(scenario, horizon, measure)]
MC <- rbind(mcs(T_state, "state"), mcs(T_group, "start group"))
mcb <- function(D, lev, by) D[, .(level = lev, n_cells = .N, max_mc_bound = max(mc_bound_max, na.rm = TRUE), median_mc_bound = median(mc_bound_median, na.rm = TRUE)), by = by]
MCD <- rbind(mcb(D_state, "state", c("scenario", "horizon", "measure")), mcb(D_group, "start group", c("scenario", "horizon", "measure")))
XM <- rbind(mcb(X_state, "state", c("quantity", "horizon", "measure")), mcb(X_group, "start group", c("quantity", "horizon", "measure")))
fwrite(XM, file.path(OUT, "4_04_gddx_mc_summary.csv")); fwrite(MC, file.path(OUT, "4_04_mc_summary.csv")); fwrite(MCD, file.path(OUT, "4_04_mc_summary_diff.csv"))
cat("4_04 written:", nrow(CKD), "checks all ok\n"); print(MC[level == "state" & measure == "joint"])
