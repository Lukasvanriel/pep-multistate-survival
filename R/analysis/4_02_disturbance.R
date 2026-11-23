# ==============================================================================
# 4_02_disturbance.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 2: composition after a disturbance event.
# Run from the project root:  Rscript R/analysis/4_02_disturbance.R      (reads only; does NOT simulate)
#
# Question: where is a stand after several moves when it starts with a disturbance event? Quantities (plan Step 3 row 2): occupancy P_ij(t) at t = 10 / 25 / 50 y, disturbed minus
# undisturbed (percentage points), and the path split of P_ii(t): never left state i (resistance, = first stay), left and came back (recovery), in another state (reorganisation) [R2.4].
# Scenarios (design (1), (4)): fire / pest / harv_light / harv_heavy, disturbance at the start with time since disturbance d = 0 / 10 / 25 / 40 y; GDD, CMI, soil = 0; set `disturbance` of
# 4_00_simulate.R. Undisturbed comparison = scenario `reference` of set `reference_gdd` (same seed, block and draw rows: common random numbers).
# Input: data-output/<RUN_TAG>/analysis/4_process/sim/sim_disturbance_<type>_d<d>.rds and sim_reference_gdd_reference.rds (+ manifests); fields `occ`, `path`, `stay`
#   (counts of stands out of n = 1,000; row 1 = point estimate, rows 2-2001 = the 2,000 joint draws).
# Uncertainty, effects, groups and Monte Carlo error: as row 1 (4_01_composition.R). Differences = disturbed minus reference, paired per draw, percentage points; Monte Carlo bound
#   sqrt(SE_a^2 + SE_b^2) (overstates, common random numbers). Groups: start-group value = median over the group's start states per draw; destination = sum over the group's states.
#   The path components in start groups are medians per component and need not sum to 1 (row sums in 4_02_path_group_rowsums.csv, as row 1).
# Checks (4_02_checks.csv; the script stops if one fails): manifest and files as expected (n, draws, seed, block, rows, scenario values; same seed and block as the reference);
#   occupancy sums to n; path categories sum to n; never left = first stay; never left + left and back = occupancy of the start state; elsewhere = n - occupancy of the start state;
#   P in [0, 1]; groups partition the 13 states; start-group medians against a second code path.
# Comparison with the old set C (R/17_figures_C.R; figures/C/C1_occupancy_{fire,pest,harv_light,harv_heavy}_z0.csv: d = 0 only, GDD 0, 1-y steps, 100 draws): point occupancy at
#   10 / 25 / 50 y against C1, REPORTED not tested (4_02_compare_C1*.csv; z = difference / binomial SE at the C1 value).
# Interaction GDD x disturbance (23 Nov, plan row 2; as Step 2 row 8): set `disturbance_gdd` (the 16 disturbance scenarios at GDD -1 and +1 SD, full fitted model, same seed, block, n and draw rows). Per draw,
#   on the occupancy (state and group) and on the path split, with g = GDD -1 or +1, k = type, d = time since disturbance (percentage points):
#   undisturbed GDD effect = Y(g, none) - Y(0, none);  disturbed GDD effect = Y(g, k at d) - Y(0, k at d);  interaction = disturbed - undisturbed GDD effect;  joint effect = Y(g, k at d) - Y(0, none).
#   Y(g, none) and Y(0, none) come from `reference_gdd`, Y(0, k at d) from `disturbance`. Outputs 4_02_gddx_{by_state,path_by_state,by_group,path_by_group}.csv (long, column `quantity`), 4_02_gddx_mc_summary.csv;
#   the existing 4_02_* outputs are unchanged. Monte Carlo bound of a difference = sqrt of the summed binomial variances of the cells it contains (unpaired, overstates). Extra checks: files as the manifest;
#   at GDD 0 (the same scenario twice) the disturbed GDD effect and the interaction are exactly 0; joint = disturbance effect at GDD 0 + disturbed GDD effect, and interaction = disturbed - undisturbed effect, in every draw and cell.
# Test runs: environment variables P4_TEST_DIR (reads <dir>/sim, writes <dir>/out) and P4_NDRAW (draws in the test files); the real folders are untouched.
# Caveats carried by the results: undisturbed scenarios are class B (brief sentence in the log); d + t can exceed the observed range of time since disturbance (as Step 2); returns are
#   under-predicted about 2x, so left-and-back is a lower bound and elsewhere an upper bound.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_02_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TESTD <- Sys.getenv("P4_TEST_DIR"); TEST <- nzchar(TESTD)
SIM <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
HOR <- c("10", "25", "50"); CAT <- c("never_left", "left_and_back", "elsewhere"); DT <- c("fire", "pest", "harv_light", "harv_heavy"); DV <- c(0, 10, 25, 40)
SCN <- as.vector(t(outer(DT, DV, function(a, b) sprintf("%s_d%d", a, b)))); GS <- c(m1 = -1, p1 = 1); ND <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }

# ---- read manifest and reference ------------------------------------------------------------------------------------------------------------------------------
man <- fread(file.path(SIM, "sim_disturbance_manifest.csv"))
ref <- readRDS(file.path(SIM, "sim_reference_gdd_reference.rds")); N <- ref$settings$n
ck("manifest: 16 scenarios (4 types x d = 0 / 10 / 25 / 40), 2,000 draws x 1,000 stands, GDD = CMI = soil = 0", nrow(man) == 16L && setequal(man$scenario, SCN) && all(man$n_draw == ND) && all(man$n_stands == N) && all(man$zg == 0 & man$zc == 0 & man$zs == 0) &&
   all(man$dist == sub("_d[0-9]+$", "", man$scenario)) && all(man$d == as.numeric(sub("^.*_d", "", man$scenario))))
ck("reference file: undisturbed, GDD = CMI = soil = 0, all fields", ref$settings$scn$dist == "none" && ref$settings$scn$zg == 0 && ref$settings$scn$zc == 0 && ref$settings$scn$zs == 0 && identical(ref$settings$fields, "all"))
GRPS <- ref$groups$groups
ck("groups: saved lists equal R/00_groups.R", all(vapply(names(GRPS), function(g) { k <- sub("^[a-z]+: ", "", g); v <- if (startsWith(g, "thermal")) GRP else TOL_GROUP; setequal(GRPS[[g]], names(v)[!is.na(v) & v == k]) }, logical(1))))
SG <- list(thermal = list(boreal = GRPS[["thermal: boreal"]], pioneer = GRPS[["thermal: pioneer"]], temperate = GRPS[["thermal: temperate"]], regen = "regen"),
           tolerance = list(intolerant = GRPS[["tolerance: intolerant"]], intermediate = GRPS[["tolerance: intermediate"]], tolerant = GRPS[["tolerance: tolerant"]]))
DG <- list(thermal = SG$thermal, tolerance = c(SG$tolerance, list(other_temperate = "other_temperate", regen = "regen")))
for (g in names(DG)) ck(sprintf("%s destination groups partition the 13 states", g), setequal(unlist(DG[[g]]), ORDER) && !anyDuplicated(unlist(DG[[g]])))

# ---- helpers --------------------------------------------------------------------------------------------------------------------------------------------------
bse <- function(p) sqrt(p * (1 - p) / N)
cellsum <- function(v, se) { x <- v[DR]; s <- se[DR]
  c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_se_point = se[1], mc_se_median = median(s), mc_se_max = max(s),
    mc_var_share = if (var(x) > 0) mean(s^2) / var(x) else NA_real_) }
diffsum <- function(v, se) { x <- v[DR]; s <- se[DR]
  c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_bound_point = se[1], mc_bound_median = median(s), mc_bound_max = max(s)) }
medse <- function(V, SE) { k <- ncol(V); if (k == 1L) return(list(v = V[, 1], se = SE[, 1])); O <- t(apply(V, 1, order)); r <- seq_len(nrow(V))
  if (k %% 2L == 1L) { i <- cbind(r, O[, (k + 1L) / 2L]); list(v = V[i], se = SE[i]) } else { a <- cbind(r, O[, k / 2L]); b <- cbind(r, O[, k / 2L + 1L]); list(v = (V[a] + V[b]) / 2, se = sqrt(SE[a]^2 + SE[b]^2) / 2) } }
medok <- TRUE
# start-group value of a (draws x start x K) array of proportions: median over the group's start states, per draw; returns list per start group and K index
grpstart <- function(A, members) { lapply(members, function(ms) lapply(seq_len(dim(A)[3]), function(k) { V <- matrix(A[, ms, k], nrow = NR); r <- medse(V, bse(V))
  medok <<- medok && max(abs(r$v - apply(V, 1, median))) < 1e-12; r })) }
# arrays of one scenario from a loaded file: occupancy (draws x start x dest x hor), path (draws x start x cat x hor), stay
arrs <- function(x) { P <- array(NA_real_, c(NR, NS, NS, 3L), dimnames = list(NULL, ORDER, ORDER, HOR)); Q <- array(NA_real_, c(NR, NS, 3L, 3L), dimnames = list(NULL, ORDER, CAT, HOR)); S <- array(NA_real_, c(NR, NS, 3L), dimnames = list(NULL, ORDER, HOR))
  ok <- TRUE
  for (st in ORDER) { r <- x$res[[st]]; o <- r$occ; pa <- r$path
    ok <- ok && identical(dim(o), c(NR, NS, 3L)) && identical(dimnames(o)[[2]], ORDER) && identical(dimnames(o)[[3]], HOR) && identical(dim(pa), c(NR, 3L, 3L)) && identical(dimnames(pa)[[2]], CAT) && identical(dimnames(pa)[[3]], HOR)
    P[, st, , ] <- o / N; Q[, st, , ] <- pa / N; S[, st, ] <- r$stay / N }
  list(P = P, Q = Q, S = S, ok = ok) }
chk_one <- function(a, id) { P <- a$P; Q <- a$Q; S <- a$S; d <- cbind(1:NS, 1:NS)
  own <- array(NA_real_, c(NR, NS, 3L)); for (i in 1:NS) own[, i, ] <- P[, i, i, ]
  c(dim = a$ok, occ_sum = all(abs(apply(P, c(1, 2, 4), sum) - 1) < 1e-12), path_sum = all(abs(apply(Q, c(1, 2, 4), sum) - 1) < 1e-12), never_stay = all(Q[, , "never_left", ] == S),
    own = all(abs(Q[, , "never_left", ] + Q[, , "left_and_back", ] - own) < 1e-12), elsewhere = all(abs(Q[, , "elsewhere", ] - (1 - own)) < 1e-12), range = all(P >= 0 & P <= 1) && all(Q >= 0 & Q <= 1) && all(S >= 0 & S <= 1)) }

# ---- reference -----------------------------------------------------------------------------------------------------------------------------------------------
AR <- arrs(ref); rc <- chk_one(AR, "reference")
dgA <- function(P, gt, h) { A <- array(NA_real_, c(NR, NS, length(DG[[gt]])), dimnames = list(NULL, ORDER, NULL)); for (k in seq_along(DG[[gt]])) A[, , k] <- apply(P[, , DG[[gt]][[k]], h, drop = FALSE], c(1, 2), sum); A }   # draws x start x destination group
RGO <- list(); RGQ <- list()
for (gt in names(SG)) for (h in HOR) { RGO[[paste(gt, h)]] <- grpstart(dgA(AR$P, gt, h), SG[[gt]]); RGQ[[paste(gt, h)]] <- grpstart(AR$Q[, , , h], SG[[gt]]) }

# ---- interaction: undisturbed GDD -1 / +1 (reference_gdd) and the manifest of disturbance_gdd ----------------------------------------------------------------------------------
man2 <- fread(file.path(SIM, "sim_disturbance_gdd_manifest.csv")); SCN2 <- as.vector(outer(SCN, names(GS), function(a, b) sprintf("%s_g%s", a, b)))
ck("manifest disturbance_gdd: 32 scenarios (16 disturbance scenarios x GDD -1 / +1), n_draw, n_stands as the reference, CMI = soil = 0, GDD, type and d as the scenario name", nrow(man2) == 32L && setequal(man2$scenario, SCN2) && all(man2$n_draw == ND) && all(man2$n_stands == N) &&
   all(man2$zc == 0 & man2$zs == 0) && all(man2$zg == GS[sub("^.*_g", "", man2$scenario)]) && all(man2$dist == sub("_d[0-9]+_g.*$", "", man2$scenario)) && all(man2$d == as.numeric(sub("^.*_d([0-9]+)_g.*$", "\\1", man2$scenario))))
UG <- lapply(c(m1 = "gdd_m1", p1 = "gdd_p1"), function(sn) { x <- readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", sn)))
  ck(sprintf("undisturbed %s (reference_gdd): settings as the reference (n, draws, seed, block, rows), zg = %s, CMI = soil = 0, undisturbed", sn, if (sn == "gdd_m1") "-1" else "+1"), x$settings$n == N && x$settings$n_draw == ND && identical(x$settings$seed, ref$settings$seed) &&
     x$settings$block == ref$settings$block && identical(as.integer(x$settings$rows), 1:NR) && x$settings$scn$zg == (if (sn == "gdd_m1") -1 else 1) && x$settings$scn$zc == 0 && x$settings$scn$zs == 0 && x$settings$scn$dist == "none")
  a <- arrs(x); cc <- chk_one(a, sn); ck(sprintf("undisturbed %s: occupancy and path sums, never left = first stay, P_ii split, range", sn), all(cc), paste(names(cc)[!cc], collapse = ",")); a })
UGO <- list(); UGQ <- list()
for (gk in names(GS)) for (gt in names(SG)) for (h in HOR) { UGO[[paste(gt, h, gk)]] <- grpstart(dgA(UG[[gk]]$P, gt, h), SG[[gt]]); UGQ[[paste(gt, h, gk)]] <- grpstart(UG[[gk]]$Q[, , , h], SG[[gt]]) }
# four effects of one cell: ya = Y(g, k at d), yb = Y(0, k at d), yc = Y(g, none), yr = Y(0, none), each list(v = per-draw proportions, se = binomial SE); returns the table rows and updates the identity checks
ID1 <- 0; ID2 <- 0; Z0 <- 0
e4 <- function(ya, yb, yc, yr, chk = TRUE) { f <- function(v, ...) { sq <- sqrt(Reduce(`+`, lapply(list(...), function(z) z^2))); diffsum(100 * v, 100 * sq) }
  und <- yc$v - yr$v; dis <- ya$v - yb$v; int <- dis - und; jnt <- ya$v - yr$v
  if (chk) { ID1 <<- max(ID1, max(abs(100 * (jnt - (yb$v - yr$v) - dis)))); ID2 <<- max(ID2, max(abs(100 * (und + int - dis))))
    z0 <- e4(yb, yb, yr, yr, chk = FALSE)$raw; Z0 <<- max(Z0, max(abs(100 * unlist(z0)))) }   # GDD 0: 'GDD g' = GDD 0 (disturbed: the same scenario twice; undisturbed: reference twice)
  list(undisturbed_gdd_effect = f(und, yc$se, yr$se), disturbed_gdd_effect = f(dis, ya$se, yb$se), interaction = f(int, ya$se, yb$se, yc$se, yr$se), joint_effect = f(jnt, ya$se, yr$se), raw = list(und = und, dis = dis, int = int)) }
XS <- list(); XQ <- list(); XG <- list(); XQG <- list(); CHK2 <- list(); QN <- c("undisturbed_gdd_effect", "disturbed_gdd_effect", "interaction", "joint_effect")
push <- function(L, e, ...) { for (q in QN) L[[length(L) + 1L]] <- c(list(...), list(quantity = q), as.list(e[[q]])); L }
# ---- scenarios ------------------------------------------------------------------------------------------------------------------------------------------------
TS <- list(); DS <- list(); TQ <- list(); DQ <- list(); TG <- list(); DG_ <- list(); TQG <- list(); DQG <- list(); RS <- list(); CHK <- list(); P0 <- list()
cs <- function(h, ...) c(list(...), as.list(h))
for (id in SCN) {
  f <- file.path(SIM, sprintf("sim_disturbance_%s.rds", id)); stopifnot(file.exists(f)); x <- readRDS(f); mi <- man[scenario == id]
  ck(sprintf("%s: file settings (n, draws, seed, block, rows, starts, scenario values) as the manifest and the reference", id), x$settings$n == N && x$settings$n_draw == ND && identical(x$settings$seed, ref$settings$seed) && x$settings$block == ref$settings$block &&
     identical(as.integer(x$settings$rows), 1:NR) && identical(x$settings$starts, ORDER) && x$settings$scn$dist == mi$dist && x$settings$scn$d == mi$d && x$settings$scn$zg == 0 && x$settings$scn$zc == 0 && x$settings$scn$zs == 0 &&
     all(c("occ", "path", "stay") %in% names(x$res$regen)))
  a <- arrs(x); cc <- chk_one(a, id); CHK[[id]] <- cc; typ <- mi$dist; dd <- mi$d
  # state level: occupancy
  for (st in ORDER) for (ds in ORDER) for (h in HOR) { p <- a$P[, st, ds, h]; b <- AR$P[, st, ds, h]
    TS[[length(TS) + 1L]] <- c(list(type = typ, d = dd, start = st, dest = ds, horizon = as.integer(h)), as.list(cellsum(p, bse(p))))
    DS[[length(DS) + 1L]] <- c(list(type = typ, d = dd, start = st, dest = ds, horizon = as.integer(h)), as.list(diffsum(100 * (p - b), 100 * sqrt(bse(p)^2 + bse(b)^2)))) }
  # state level: path split (values of the disturbed scenario, differences to the reference)
  for (st in ORDER) for (cg in CAT) for (h in HOR) { p <- a$Q[, st, cg, h]; b <- AR$Q[, st, cg, h]
    TQ[[length(TQ) + 1L]] <- c(list(type = typ, d = dd, start = st, component = cg, horizon = as.integer(h)), as.list(cellsum(p, bse(p))), list(ref_point = b[1], ref_median = median(b[DR])))
    DQ[[length(DQ) + 1L]] <- c(list(type = typ, d = dd, start = st, component = cg, horizon = as.integer(h)), as.list(diffsum(100 * (p - b), 100 * sqrt(bse(p)^2 + bse(b)^2)))) }
  # groups
  GQ <- list()
  for (gt in names(SG)) for (h in HOR) { go <- grpstart(dgA(a$P, gt, h), SG[[gt]]); gq <- grpstart(a$Q[, , , h], SG[[gt]]); GQ[[paste(gt, h)]] <- list(o = go, q = gq); ro <- RGO[[paste(gt, h)]]; rq <- RGQ[[paste(gt, h)]]
    for (sg in names(SG[[gt]])) { nsg <- length(SG[[gt]][[sg]])
      for (k in seq_along(DG[[gt]])) { u <- go[[sg]][[k]]; v <- ro[[sg]][[k]]
        TG[[length(TG) + 1L]] <- c(list(grouping = gt, type = typ, d = dd, start_group = sg, n_start_states = nsg, dest_group = names(DG[[gt]])[k], horizon = as.integer(h)), as.list(cellsum(u$v, u$se)))
        DG_[[length(DG_) + 1L]] <- c(list(grouping = gt, type = typ, d = dd, start_group = sg, n_start_states = nsg, dest_group = names(DG[[gt]])[k], horizon = as.integer(h)), as.list(diffsum(100 * (u$v - v$v), 100 * sqrt(u$se^2 + v$se^2)))) }
      for (k in seq_along(CAT)) { u <- gq[[sg]][[k]]; v <- rq[[sg]][[k]]
        TQG[[length(TQG) + 1L]] <- c(list(grouping = gt, type = typ, d = dd, start_group = sg, n_start_states = nsg, component = CAT[k], horizon = as.integer(h)), as.list(cellsum(u$v, u$se)), list(ref_point = v$v[1], ref_median = median(v$v[DR])))
        DQG[[length(DQG) + 1L]] <- c(list(grouping = gt, type = typ, d = dd, start_group = sg, n_start_states = nsg, component = CAT[k], horizon = as.integer(h)), as.list(diffsum(100 * (u$v - v$v), 100 * sqrt(u$se^2 + v$se^2)))) }
      rs <- Reduce(`+`, lapply(seq_along(CAT), function(k) gq[[sg]][[k]]$v)); ro_ <- Reduce(`+`, lapply(seq_along(DG[[gt]]), function(k) go[[sg]][[k]]$v))
      RS[[length(RS) + 1L]] <- data.table(grouping = gt, type = typ, d = dd, start_group = sg, horizon = as.integer(h), n_start_states = nsg, path_sum_point = rs[1], path_sum_min = min(rs[DR]), path_sum_max = max(rs[DR]),
        occ_sum_point = ro_[1], occ_sum_min = min(ro_[DR]), occ_sum_max = max(ro_[DR])) } }
  # interaction: the same scenario at GDD -1 / +1 (disturbance_gdd) against the disturbed GDD 0 (this file) and the undisturbed scenarios (reference, reference_gdd)
  for (gk in names(GS)) { idg <- sprintf("%s_g%s", id, gk); f2 <- file.path(SIM, sprintf("sim_disturbance_gdd_%s.rds", idg)); stopifnot(file.exists(f2)); x2 <- readRDS(f2); m2 <- man2[scenario == idg]; gg <- GS[[gk]]
    ck(sprintf("%s: file settings (n, draws, seed, block, rows, starts, zg = %g, type, d, CMI = soil = 0) as the manifest and the reference", idg, gg), x2$settings$n == N && x2$settings$n_draw == ND && identical(x2$settings$seed, ref$settings$seed) && x2$settings$block == ref$settings$block &&
       identical(as.integer(x2$settings$rows), 1:NR) && identical(x2$settings$starts, ORDER) && x2$settings$scn$dist == typ && x2$settings$scn$d == dd && x2$settings$scn$zg == gg && x2$settings$scn$zc == 0 && x2$settings$scn$zs == 0 && m2$zg == gg && all(c("occ", "path", "stay") %in% names(x2$res$regen)))
    a2 <- arrs(x2); CHK2[[idg]] <- chk_one(a2, idg); Y <- function(A, ...) { v <- A[...]; list(v = v, se = bse(v)) }
    for (st in ORDER) for (ds in ORDER) for (h in HOR) { e <- e4(Y(a2$P, , st, ds, h), Y(a$P, , st, ds, h), Y(UG[[gk]]$P, , st, ds, h), Y(AR$P, , st, ds, h)); XS <- push(XS, e, type = typ, d = dd, gdd = gg, start = st, dest = ds, horizon = as.integer(h)) }
    for (st in ORDER) for (cg in CAT) for (h in HOR) { e <- e4(Y(a2$Q, , st, cg, h), Y(a$Q, , st, cg, h), Y(UG[[gk]]$Q, , st, cg, h), Y(AR$Q, , st, cg, h)); XQ <- push(XQ, e, type = typ, d = dd, gdd = gg, start = st, component = cg, horizon = as.integer(h)) }
    for (gt in names(SG)) for (h in HOR) { g2o <- grpstart(dgA(a2$P, gt, h), SG[[gt]]); g2q <- grpstart(a2$Q[, , , h], SG[[gt]]); gb <- GQ[[paste(gt, h)]]; uo <- UGO[[paste(gt, h, gk)]]; uq <- UGQ[[paste(gt, h, gk)]]; ro <- RGO[[paste(gt, h)]]; rq <- RGQ[[paste(gt, h)]]
      for (sg in names(SG[[gt]])) { nsg <- length(SG[[gt]][[sg]])
        for (k in seq_along(DG[[gt]])) XG <- push(XG, e4(g2o[[sg]][[k]], gb$o[[sg]][[k]], uo[[sg]][[k]], ro[[sg]][[k]]), grouping = gt, type = typ, d = dd, gdd = gg, start_group = sg, n_start_states = nsg, dest_group = names(DG[[gt]])[k], horizon = as.integer(h))
        for (k in seq_along(CAT)) XQG <- push(XQG, e4(g2q[[sg]][[k]], gb$q[[sg]][[k]], uq[[sg]][[k]], rq[[sg]][[k]]), grouping = gt, type = typ, d = dd, gdd = gg, start_group = sg, n_start_states = nsg, component = CAT[k], horizon = as.integer(h)) } }
    rm(x2, a2) }
  P0[[id]] <- a$P[1, , , ]   # point row, for the C1 comparison
  cat(id, "done\n"); rm(x, a) }
ck("reference file: dimensions, occupancy and path sums, first stay, P_ii split, elsewhere, range", all(rc), paste(names(rc)[!rc], collapse = ","))
CHKM <- do.call(rbind, CHK); for (j in colnames(CHKM)) ck(sprintf("all 16 disturbance files: %s", c(dim = "dimensions and dimnames of occ / path / stay", occ_sum = "occupancy sums to n (all draws, starts, horizons)", path_sum = "path categories sum to n",
  never_stay = "never left = first stay", own = "never left + left and back = occupancy of the start state", elsewhere = "elsewhere = n - occupancy of the start state", range = "P in [0, 1]")[[j]]), all(CHKM[, j]))
CK2 <- do.call(rbind, CHK2); for (j in colnames(CK2)) ck(sprintf("all 32 disturbance_gdd files: %s", c(dim = "dimensions and dimnames of occ / path / stay", occ_sum = "occupancy sums to n (all draws, starts, horizons)", path_sum = "path categories sum to n",
  never_stay = "never left = first stay", own = "never left + left and back = occupancy of the start state", elsewhere = "elsewhere = n - occupancy of the start state", range = "P in [0, 1]")[[j]]), all(CK2[, j]))
ck("interaction: joint effect = disturbance effect at GDD 0 + disturbed GDD effect, and interaction = disturbed - undisturbed GDD effect, in every draw and cell (state and group level; max |difference| in pp)", max(ID1, ID2) < 1e-9, sprintf("max %.1e / %.1e pp", ID1, ID2))
ck("interaction: at GDD 0 (the same scenario twice) the disturbed GDD effect and the interaction are exactly 0 (pairing sanity)", Z0 == 0, sprintf("max |value| %.1e pp", Z0))
ck("start-group medians equal a second code path (apply(median)), every cell", medok)
X_state <- rbindlist(XS); X_path <- rbindlist(XQ); X_group <- rbindlist(XG); X_pathg <- rbindlist(XQG)
ck("interaction tables: sizes (state 4 x 32 x 13 x 13 x 3; path 4 x 32 x 13 x 3 x 3)", nrow(X_state) == 4L * 32 * 13 * 13 * 3 && nrow(X_path) == 4L * 32 * 13 * 3 * 3)
T_state <- rbindlist(TS); D_state <- rbindlist(DS); T_path <- rbindlist(TQ); D_path <- rbindlist(DQ)
T_group <- rbindlist(TG); D_group <- rbindlist(DG_); T_pathg <- rbindlist(TQG); D_pathg <- rbindlist(DQG); T_rs <- rbindlist(RS)
xj <- merge(X_state[quantity == "joint_effect", .(type, d, gdd, start, dest, horizon, jp = point)], X_state[quantity == "disturbed_gdd_effect", .(type, d, gdd, start, dest, horizon, dp = point)], by = c("type", "d", "gdd", "start", "dest", "horizon"))
xj <- merge(xj, D_state[, .(type, d, start, dest, horizon, ep = point)], by = c("type", "d", "start", "dest", "horizon"), allow.cartesian = TRUE)
ck("interaction: point row, joint - disturbed GDD effect equals the disturbance effect at GDD 0 of the existing table 4_02_diff_by_state (independent code path; every cell, pp)", nrow(xj) == 32L * 13 * 13 * 3 && xj[, max(abs(jp - dp - ep))] < 1e-9, xj[, sprintf("max %.1e", max(abs(jp - dp - ep)))])
ck("binomial SE <= 0.5 / sqrt(n) everywhere", max(T_state$mc_se_max, T_path$mc_se_max) <= 0.5 / sqrt(N) + 1e-12)
ck("table sizes (state 16 x 13 x 13 x 3; path 16 x 13 x 3 x 3)", nrow(T_state) == 16L * 13 * 13 * 3 && nrow(T_path) == 16L * 13 * 3 * 3)

# ---- comparison with the old set C (d = 0, reported, not tested) ---------------------------------------------------------------------------------------------------
c1 <- rbindlist(lapply(DT, function(tp) { x <- fread(file.path(file.path(FIG_DIR, "C"), sprintf("C1_occupancy_%s_z0.csv", tp)))
  stopifnot(all(abs(x[, sum(est), by = .(start, t)]$V1 - 1) < 1e-6), all(c(10, 25, 50) %in% x$t)); x[t %in% c(10, 25, 50), .(type = tp, start, dest = state, horizon = as.integer(t), c1 = est)] }))
sim0 <- rbindlist(lapply(DT, function(tp) { m <- P0[[sprintf("%s_d0", tp)]]; rbindlist(lapply(HOR, function(h) data.table(type = tp, start = rep(ORDER, NS), dest = rep(ORDER, each = NS), horizon = as.integer(h), sim = as.vector(m[, , h])))) }))
CMP <- merge(c1, sim0, by = c("type", "start", "dest", "horizon")); stopifnot(nrow(CMP) == 4L * 13 * 13 * 3)
CMP[, `:=`(diff = sim - c1, se_c1 = sqrt(c1 * (1 - c1) / N))][, z := ifelse(se_c1 > 0, diff / se_c1, ifelse(diff == 0, 0, NA_real_))]
CMPS <- CMP[, { i <- which.max(abs(diff)); .(max_abs_diff = abs(diff[i]), at_dest = dest[i], at_horizon = horizon[i], sim = sim[i], c1 = c1[i], z = z[i],
  max_d10 = max(abs(diff[horizon == 10])), max_d25 = max(abs(diff[horizon == 25])), max_d50 = max(abs(diff[horizon == 50]))) }, by = .(type, start)][order(match(type, DT), match(start, ORDER))]
CMPH <- CMP[, .(max_abs_diff = max(abs(diff)), median_abs_diff = median(abs(diff)), max_abs_z = max(abs(z), na.rm = TRUE), n_cells_abs_z_gt_4 = sum(abs(z) > 4, na.rm = TRUE), n_cells = .N), by = .(type, horizon)]

# ---- Monte Carlo summary ---------------------------------------------------------------------------------------------------------------------------------------
mcs <- function(D, lev) D[, .(level = lev, n_cells = .N, max_mc_se = max(mc_se_max), median_mc_se = median(mc_se_median), n_cells_P_ge_0.05 = sum(median >= .05),
  median_mc_var_share_main = median(mc_var_share[median >= .05], na.rm = TRUE), max_mc_var_share_main = max(mc_var_share[median >= .05], na.rm = TRUE)), by = .(type, d, horizon)]
MC <- rbind(mcs(T_state, "state"), mcs(T_group[grouping == "thermal"], "thermal group"), mcs(T_group[grouping == "tolerance"], "tolerance group"))
mcp <- function(D, lev) D[, .(level = lev, n_cells = .N, max_mc_se = max(mc_se_max), median_mc_se = median(mc_se_median)), by = .(type, d, horizon, component)]
MCP <- rbind(mcp(T_path, "state"), mcp(T_pathg, "group"))
MCD <- rbind(D_state[, .(level = "state occupancy", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(type, d, horizon)],
             D_path[, .(level = "state path", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(type, d, horizon)])

# ---- write ----------------------------------------------------------------------------------------------------------------------------------------------------
CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_02_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_02: a check failed (see 4_02_checks.csv); no result files written") }
fwrite(T_state, file.path(OUT, "4_02_occupancy_by_state.csv")); fwrite(D_state, file.path(OUT, "4_02_diff_by_state.csv"))
fwrite(T_group, file.path(OUT, "4_02_occupancy_by_group.csv")); fwrite(D_group, file.path(OUT, "4_02_diff_by_group.csv"))
fwrite(T_path, file.path(OUT, "4_02_path_by_state.csv")); fwrite(D_path, file.path(OUT, "4_02_path_diff_by_state.csv"))
fwrite(T_pathg, file.path(OUT, "4_02_path_by_group.csv")); fwrite(D_pathg, file.path(OUT, "4_02_path_diff_by_group.csv")); fwrite(T_rs, file.path(OUT, "4_02_path_group_rowsums.csv"))
fwrite(CMP, file.path(OUT, "4_02_compare_C1.csv")); fwrite(CMPS, file.path(OUT, "4_02_compare_C1_by_start.csv")); fwrite(CMPH, file.path(OUT, "4_02_compare_C1_by_horizon.csv"))
fwrite(MC, file.path(OUT, "4_02_mc_summary.csv")); fwrite(MCP, file.path(OUT, "4_02_mc_summary_path.csv")); fwrite(MCD, file.path(OUT, "4_02_mc_summary_diff.csv"))
XM <- rbind(X_state[, .(level = "state occupancy", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(quantity, horizon)], X_path[, .(level = "state path", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(quantity, horizon)],
            X_group[, .(level = "group occupancy", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(quantity, horizon)], X_pathg[, .(level = "group path", n_cells = .N, max_mc_bound = max(mc_bound_max), median_mc_bound = median(mc_bound_median)), by = .(quantity, horizon)])
fwrite(X_state, file.path(OUT, "4_02_gddx_by_state.csv")); fwrite(X_path, file.path(OUT, "4_02_gddx_path_by_state.csv")); fwrite(X_group, file.path(OUT, "4_02_gddx_by_group.csv")); fwrite(X_pathg, file.path(OUT, "4_02_gddx_path_by_group.csv")); fwrite(XM, file.path(OUT, "4_02_gddx_mc_summary.csv"))
cat("4_02 written:", nrow(CKD), "checks all ok\n")
