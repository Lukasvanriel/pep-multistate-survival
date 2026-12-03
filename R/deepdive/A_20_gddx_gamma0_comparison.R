# ==============================================================================
# A_20_gddx_gamma0_comparison.R -- POST HOC, NOT part of the frozen Step 3 plan. Thread A deep-dive, added 26 Nov.
#
# Why this exists: 4_02_disturbance.R (composition, Step 3 row 2) and 4_04_pathways.R (pathway, row 4) compute an
#   outcome-scale "interaction" quantity (disturbed GDD effect minus undisturbed GDD effect, from the fitted model,
#   gam = 1). Single hand-picked cells (R/deepdive/A_17-A_19) showed this outcome-scale interaction is partly
#   produced even when the fitted GDD x disturbance RATE coefficient is forced to 0 (gam = 0, chaining of
#   non-linear hazard-to-probability transforms across moves, not a true rate-level interaction) -- but those 3
#   cells were chosen for large effect size and are explicitly not representative (2 of them even reversed sign).
#   Lukas (26 Nov): "I think we need all" -- the same decomposition, systematically, for every state/route/target
#   cell, not a hand-picked subset, before any claim about compounding-transitions-causing-non-additivity is made.
#
# What this script does: reads the real `disturbance_gdd` GDD-interaction scenarios already decomposed by 4_02/
#   4_04, but substitutes the gam = 0 twin (sim_disturbance_gdd_gamma0_*, from 4_00_simulate_gamma0.R) for the
#   "Y(g, k at d)" term of their `e4()` formula. The `disturbance` (GDD 0) and `reference_gdd` (undisturbed) scenarios
#   are reused UNCHANGED from the real run: the GDD x disturbance rate term is multiplied by zg, so it is
#   mathematically 0 whenever zg = 0 or dist = "none", regardless of gam -- these files do not need regenerating.
#   Formula and helper functions (bse, cs/ds, e4, medse, SV/Pget/arrs) are copied from 4_02_disturbance.R /
#   4_04_pathways.R verbatim where possible, so the gamma = 0 table is computed exactly the same way as the real
#   one and the two are directly comparable cell for cell. State level only (all 13 start states, as asked --
#   no start-group aggregation, which was not requested and would roughly double the code for a question already
#   answered at the state level).
#
# Measures: composition = occupancy (3.2, as 4_02's X_state, occupancy only -- not the resistance/recovery/
#   reorganisation path split, which was not part of the request); pathway = joint probability and share (3.3, as
#   4_04's X_state, both measures MS2 = joint, share).
#
# Run from the project root:  Rscript R/deepdive/A_20_gddx_gamma0_comparison.R
#   (reads only; requires 4_00_simulate_gamma0.R to have been run first, full scale, by Lukas)
# Outputs (SAME folder as the real tables, data-output/<RUN_TAG>/analysis/4_process/, clearly marked _gamma0 /
#   _vs_gamma0): 4_02_gddx_by_state_gamma0.csv, 4_04_gddx_by_state_gamma0.csv (same cell structure as the real
#   4_02_gddx_by_state.csv / 4_04_gddx_by_state.csv, just computed with gam = 0), and
#   A_20_gammacomparison_composition.csv / A_20_gammacomparison_pathway.csv (point-estimate comparison: real vs
#   gamma0 interaction, pct_remaining, sign_match, shrink/amplify/reverse classification -- every cell, all 13 starts).
# Test runs: P4_TEST_DIR as the other scripts (reads <dir>/sim, writes <dir>/out).
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TESTD <- Sys.getenv("P4_TEST_DIR"); TEST <- nzchar(TESTD)
# moved 2 Dec (Thread A closing): the real pipeline's files stay read-only in 4_process/{sim}; everything this
# script writes, and the new gamma0 sim files (4_00_simulate_gamma0.R, also moved), live under deepdive/A instead.
SIM <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim")           # real reference_gdd / disturbance / disturbance_gdd files (unchanged location)
SIM_G0 <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "deepdive", "A", "sim")    # new gamma0 files
IN_REAL <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "4_process")              # to read the real 4_02/4_04_gddx_by_state.csv for the comparison
OUT <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "deepdive", "A"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
HOR <- c("10", "25", "50"); DT4 <- c("fire", "pest", "harv_light", "harv_heavy"); DV <- c(0, 10, 25, 40); GS <- c(m1 = -1, p1 = 1)
ND <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER); N <- NA_integer_
DIDS <- as.vector(t(outer(DT4, DV, function(a, b) sprintf("%s_d%d", a, b)))); XIDS <- as.vector(outer(DIDS, names(GS), function(a, b) sprintf("%s_g%s", a, b)))
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }

# ---- checks: gamma0 files exist and match the manifest ---------------------------------------------------------------------------------------------------------
manG <- fread(file.path(SIM_G0, "sim_disturbance_gdd_gamma0_manifest.csv"))
ck("manifest disturbance_gdd_gamma0: 32 scenarios, n_draw/n_stands as the real disturbance_gdd set, gam = 0, same type/d/zg values",
   nrow(manG) == 32L && setequal(manG$scenario, XIDS) && all(manG$gam == 0) && all(manG$n_draw == ND) && all(manG$zc == 0 & manG$zs == 0) && all(manG$zg == GS[sub("^.*_g", "", manG$scenario)]))
manD <- fread(file.path(SIM, "sim_disturbance_manifest.csv")); manX <- fread(file.path(SIM, "sim_disturbance_gdd_manifest.csv"))
ck("real manifests present and consistent with gamma0 (n_draw, n_stands)", nrow(manD) == 16L && nrow(manX) == 32L && all(manX$n_draw == manG$n_draw[1]) && all(manD$n_stands == manG$n_stands[1]))
N <- manG$n_stands[1]

# ---- reference_gdd (undisturbed; gam-invariant, reused unchanged) ------------------------------------------------------------------------------------------------
rd <- lapply(c(reference = "reference", gdd_m1 = "gdd_m1", gdd_p1 = "gdd_p1"), function(id) readRDS(file.path(SIM, sprintf("sim_reference_gdd_%s.rds", id))))

# ---- composition (occupancy) arrays, as 4_02_disturbance.R's arrs(), occupancy only --------------------------------------------------------------------------------
occ_arr <- function(x) { P <- array(NA_real_, c(NR, NS, NS, 3L), dimnames = list(NULL, ORDER, ORDER, HOR)); ok <- TRUE
  for (st in ORDER) { o <- x$res[[st]]$occ; ok <- ok && identical(dim(o), c(NR, NS, 3L)) && identical(dimnames(o)[[2]], ORDER); P[, st, , ] <- o / N }
  list(P = P, ok = ok) }
AR <- occ_arr(rd$reference); UG <- lapply(c(m1 = "gdd_m1", p1 = "gdd_p1"), function(sn) occ_arr(rd[[sn]]))
ck("reference_gdd occupancy arrays: dims ok", AR$ok && all(vapply(UG, `[[`, TRUE, "ok")))

# ---- pathway (joint / share) arrays, as 4_04_pathways.R's Pget() --------------------------------------------------------------------------------------------------
PP <- PROC_PATHS; NP <- nrow(PP); PN <- PP$name; thg <- unname(GRP[ORDER])
INJ <- outer(seq_len(NS), seq_len(NP), function(i, q) thg[i] == PP$j[q]); MASK <- INJ | outer(seq_len(NS), seq_len(NP), function(i, q) thg[i] == PP$k[q])
Pget <- function(x) { P <- Fj <- array(NA_real_, c(NR, NS, NP, 3L), dimnames = list(NULL, ORDER, PN, HOR)); ok <- TRUE
  for (i in seq_len(NS)) { r <- x$res[[ORDER[i]]]; w <- r$pw; g <- r$gfe; ok <- ok && identical(dim(w), c(NR, NP, 3L))
    gj <- g[, paste0("thermal: ", PP$j), , drop = FALSE]; P[, i, , ] <- w / N; Fj[, i, , ] <- gj / N }
  list(P = P, Fj = Fj, ok = ok) }
RSp <- lapply(rd, Pget); rm(rd)
ck("reference_gdd pathway arrays: dims ok", all(vapply(RSp, function(s) s$ok, TRUE)))
bse <- function(p) sqrt(p * (1 - p) / N)
SV <- function(S, ms, st, qn, h) { p <- S$P[, st, qn, h]; f <- S$Fj[, st, qn, h]
  if (ms == "joint") return(list(v = p, se = bse(p)))
  s <- ifelse(f > 0, p / f, NA_real_); list(v = s, se = sqrt(s * (1 - s) / (f * N))) }
SK <- CJ(st = ORDER, q = seq_len(NP), h = HOR)[!MASK[cbind(match(st, ORDER), q)]]
MS2 <- c("joint", "share")

# ---- shared e4 / ds (copied from 4_02 / 4_04, unchanged formula) ----------------------------------------------------------------------------------------------
ds <- function(v, se) { x <- v[DR]; s <- se[DR]; d <- sum(!is.na(x)); if (d == 0L) return(c(point = v[1], median = NA, lo = NA, hi = NA, n_draws_defined = 0, mc_bound_point = NA, mc_bound_median = NA, mc_bound_max = NA))
  c(point = v[1], median = median(x, na.rm = TRUE), lo = unname(quantile(x, .025, na.rm = TRUE)), hi = unname(quantile(x, .975, na.rm = TRUE)), n_draws_defined = d, mc_bound_point = se[1], mc_bound_median = median(s, na.rm = TRUE), mc_bound_max = max(s, na.rm = TRUE)) }
e4 <- function(ya, yb, yc, yr) { f <- function(v, ...) ds(100 * v, 100 * sqrt(Reduce(`+`, lapply(list(...), function(z) z^2))))
  und <- yc$v - yr$v; dis <- ya$v - yb$v; int <- dis - und; jnt <- ya$v - yr$v
  list(undisturbed_gdd_effect = f(und, yc$se, yr$se), disturbed_gdd_effect = f(dis, ya$se, yb$se), interaction = f(int, ya$se, yb$se, yc$se, yr$se), joint_effect = f(jnt, ya$se, yr$se)) }
QN <- c("undisturbed_gdd_effect", "disturbed_gdd_effect", "interaction", "joint_effect"); push <- function(L, e, ...) { for (q in QN) L[[length(L) + 1L]] <- c(list(...), list(quantity = q), as.list(e[[q]])); L }

XS_comp <- list(); XS_path <- list()
for (id in DIDS) {
  mi <- manD[scenario == id]; typ <- mi$dist; dd <- mi$d
  xD <- readRDS(file.path(SIM, sprintf("sim_disturbance_%s.rds", id)))              # Y(0, k at d) -- real, gam-invariant (zg = 0)
  aD <- occ_arr(xD); SD <- Pget(xD); rm(xD)
  for (gk in names(GS)) {
    idg <- sprintf("%s_g%s", id, gk); gg <- GS[[gk]]
    g0 <- readRDS(file.path(SIM_G0, sprintf("sim_disturbance_gdd_gamma0_%s.rds", idg)))   # Y(g, k at d; gam = 0) -- the new file
    stopifnot(g0$settings$scn$gam == 0, g0$settings$scn$zg == gg, g0$settings$scn$dist == typ, g0$settings$scn$d == dd, identical(g0$settings$starts, ORDER))
    a0 <- occ_arr(g0); S0 <- Pget(g0)
    Uc <- UG[[gk]]; Up <- RSp[[paste0("gdd_", gk)]]  # Y(g, none) -- real, gam-invariant (dist = none); occupancy and pathway versions of the same file
    # composition: occupancy, all 13 starts x 13 destinations x 3 horizons
    for (st in ORDER) for (dest in ORDER) for (h in HOR) {
      ya <- list(v = a0$P[, st, dest, h], se = bse(a0$P[, st, dest, h])); yb <- list(v = aD$P[, st, dest, h], se = bse(aD$P[, st, dest, h]))
      yc <- list(v = Uc$P[, st, dest, h], se = bse(Uc$P[, st, dest, h])); yr <- list(v = AR$P[, st, dest, h], se = bse(AR$P[, st, dest, h]))
      XS_comp <- push(XS_comp, e4(ya, yb, yc, yr), type = typ, d = dd, gdd = gg, start = st, dest = dest, horizon = as.integer(h)) }
    # pathway: joint / share, all 13 starts x 9 route-target pairs (masked cells excluded) x 3 horizons
    for (i in seq_len(nrow(SK))) { st <- SK$st[i]; qn <- PN[SK$q[i]]; h <- SK$h[i]
      for (ms in MS2) XS_path <- push(XS_path, e4(SV(S0, ms, st, qn, h), SV(SD, ms, st, qn, h), SV(Up, ms, st, qn, h), SV(RSp$reference, ms, st, qn, h)),
        type = typ, d = dd, gdd = gg, start = st, route = PP$k[SK$q[i]], target = PP$j[SK$q[i]], horizon = as.integer(h), measure = ms) }
  }
  cat(id, "done\n"); rm(aD, SD)
}
X_comp <- rbindlist(XS_comp); X_path <- rbindlist(XS_path)
ck("composition gamma0 table size: 4 types x 32 scenarios-worth x 13 starts x 13 dests x 3 hor x 4 quantities", nrow(X_comp) == 4L * 32L * 13L * 13L * 3L)
ck("pathway gamma0 table size: 32 scenarios-worth x cells x 2 measures x 4 quantities", nrow(X_path) == 32L * nrow(SK) * 2L * 4L)

CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "A_20_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("A_20: a check failed (see A_20_checks.csv); no result files written") }
fwrite(X_comp, file.path(OUT, "4_02_gddx_by_state_gamma0.csv")); fwrite(X_path, file.path(OUT, "4_04_gddx_by_state_gamma0.csv"))

# ---- comparison vs the real (gam = 1) tables: interaction quantity only, point estimate -------------------------------------------------------------------------------
real_comp <- fread(file.path(IN_REAL, "4_02_gddx_by_state.csv"))[quantity == "interaction"]
real_path <- fread(file.path(IN_REAL, "4_04_gddx_by_state.csv"))[quantity == "interaction"]
g0_comp <- X_comp[quantity == "interaction"]; g0_path <- X_path[quantity == "interaction"]
classify <- function(real, g0) { r <- sign(real); g <- sign(g0); same <- r == g
  fifelse(abs(real) < 1e-6, "real_near_zero", fifelse(same, fifelse(abs(g0) < abs(real), "shrinks_toward_0", fifelse(abs(g0) > abs(real), "amplifies", "unchanged")), "sign_reverses")) }
cmp_comp <- merge(real_comp[, .(type, d, gdd, start, dest, horizon, point_real = point, median_real = median)], g0_comp[, .(type, d, gdd, start, dest, horizon, point_gamma0 = point, median_gamma0 = median)], by = c("type", "d", "gdd", "start", "dest", "horizon"))
cmp_comp[, `:=`(pct_remaining = 100 * point_gamma0 / point_real, pattern = classify(point_real, point_gamma0))]
cmp_path <- merge(real_path[, .(type, d, gdd, start, route, target, horizon, measure, point_real = point, median_real = median)], g0_path[, .(type, d, gdd, start, route, target, horizon, measure, point_gamma0 = point, median_gamma0 = median)], by = c("type", "d", "gdd", "start", "route", "target", "horizon", "measure"))
cmp_path[, `:=`(pct_remaining = 100 * point_gamma0 / point_real, pattern = classify(point_real, point_gamma0))]
fwrite(cmp_comp, file.path(OUT, "A_20_gammacomparison_composition.csv")); fwrite(cmp_path, file.path(OUT, "A_20_gammacomparison_pathway.csv"))
cat("composition pattern counts:\n"); print(cmp_comp[, .N, by = pattern])
cat("pathway pattern counts:\n"); print(cmp_path[, .N, by = pattern])
cat(sprintf("A_20 written: composition %d cells, pathway %d cells\n", nrow(cmp_comp), nrow(cmp_path)))
