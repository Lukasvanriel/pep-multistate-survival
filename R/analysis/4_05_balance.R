# ==============================================================================
# 4_05_balance.R -- Chapter 2 analysis, section 4 (Step 3: several changes), row 5: balance point along GDD (reads only; does NOT simulate).
# Run from the project root:  Rscript R/analysis/4_05_balance.R      (after the simulation chain: sets `reference_gdd` and `gdd_gradient` of 4_00_simulate.R)
#
# Question: where along the GDD gradient does replacement between two groups balance? Plan Step 3 row 5 (decided 22 Nov, R5.1-R5.5):
#   pairs boreal-temperate, boreal-pioneer, temperate-pioneer [R5.1]; F_A->B(t) = first passage of a stand from the start group A into the group B by t = 10 / 25 / 50 y, start group = median over its states per draw [R5.2]
#   (row 3 quantity, undisturbed, CMI and soil 0, GDD constant over the process); balance where F_A->B(t) = F_B->A(t) [R5.3]; GDD along the grid of 4_00_simulate.R `gdd_gradient` (multiples of 0.25 SD inside the observed
#   range of plot GDD, from the set `gdd_gradient`; GDD 0, -1, +1 from `reference_gdd`, which the same seeds make identical to what a gradient run would give) [R5.4];
#   reported as the curve D(z) = F_A->B - F_B->A (percentage points) with its interval over draws; the balance point is where D crosses 0; where the 95% interval includes 0 it is a balance zone [R5.5].
# Per curve (4_05_balance.csv): crossings of the point curve and of the median curve (linear interpolation between grid points; several or none possible), the sign of D at both ends of the grid, the zone(s) where the interval
#   includes 0 (grid values), and the largest change of the point curve between adjacent grid points (a smoothness check, reported). No balance number is given where D does not change sign in the observed range.
# Start groups of the gradient set contain no regen start (not needed for these pairs). Monte Carlo error: as rows 3-4 (binomial SE of every F; start-group SE = that of the state(s) giving the median;
#   difference of the two directions: sqrt(SE_a^2 + SE_b^2), an upper bound).
# Checks (4_05_checks.csv; the script stops if one fails): manifests and files as expected (n, draws, seed, block, zg, zc = zs = 0, undisturbed, starts); grid = consecutive multiples of 0.25; F in [0, 1], non-decreasing in
#   the horizon, = 1 for a start inside the target, >= share of first moves into the group (fexit) and >= occupancy of the group's states (occ) in every draw; start-group medians equal a second code path.
# Test runs: environment variables P4_TEST_DIR (reads <dir>/sim, writes <dir>/out) and P4_NDRAW.
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_05_{F_by_state,F_by_group,curve,balance,checks}.csv
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
TESTD <- Sys.getenv("P4_TEST_DIR"); TEST <- nzchar(TESTD)
SIM <- if (TEST) file.path(TESTD, "sim") else file.path(RUN_OUT_DIR, "analysis", "4_process", "sim"); OUT <- if (TEST) file.path(TESTD, "out") else file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
HOR <- c("10", "25", "50"); ND <- if (TEST) as.integer(Sys.getenv("P4_NDRAW")) else 2000L; NR <- ND + 1L; DR <- 2:NR; NS <- length(ORDER)
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
TT <- c("boreal", "pioneer", "temperate"); PAIRS <- list(c("boreal", "temperate"), c("boreal", "pioneer"), c("temperate", "pioneer"))
mg <- fread(file.path(SIM, "sim_gdd_gradient_manifest.csv")); mr <- fread(file.path(SIM, "sim_reference_gdd_manifest.csv"))
ZS <- c(mg$zg, setNames(c(0, -1, 1), NULL)); FILES <- c(file.path(SIM, mg$file), file.path(SIM, mr[match(c("reference", "gdd_m1", "gdd_p1"), scenario), file])); o <- order(ZS); ZS <- ZS[o]; FILES <- FILES[o]; NZ <- length(ZS)
ck("grid: consecutive multiples of 0.25 over the observed range, no duplicates (gradient set + GDD 0, -1, +1 from reference_gdd)", all(abs(ZS * 4 - round(ZS * 4)) < 1e-9) && all(abs(diff(ZS) - 0.25) < 1e-9), sprintf("%g to %g, %d values", min(ZS), max(ZS), NZ))
ck("gradient manifest: n_draw, n_stands, zc = zs = 0, undisturbed, starts = all but regen", nrow(mg) == NZ - 3L && all(mg$n_draw == ND) && all(mg$zc == 0 & mg$zs == 0 & mg$dist == "none") && all(mg$starts == paste(setdiff(ORDER, "regen"), collapse = ",")) && length(unique(mg$n_stands)) == 1L)
ck("reference manifest: 3 scenarios, same draws and stands", nrow(mr) == 3L && all(mr$n_draw == ND) && all(mr$n_stands == mg$n_stands[1]))
N <- mg$n_stands[1]; bse <- function(p) sqrt(p * (1 - p) / N)
x0 <- readRDS(FILES[1]); GRPS <- x0$groups$groups; GN <- names(GRPS); rm(x0)
ck("groups: the 7 saved lists equal R/00_groups.R (thermal lists used)", identical(GN, c("thermal: boreal", "thermal: pioneer", "thermal: temperate", "thermal: regen", "tolerance: intolerant", "tolerance: intermediate", "tolerance: tolerant")) &&
   all(vapply(c(TT, "regen"), function(g) setequal(GRPS[[paste0("thermal: ", g)]], names(GRP)[!is.na(GRP) & GRP == g]), logical(1))))
SG <- lapply(setNames(TT, TT), function(g) GRPS[[paste0("thermal: ", g)]]); STN <- setdiff(ORDER, "regen")
FF <- array(NA_real_, c(NR, NS, 3L, 3L, NZ), dimnames = list(NULL, ORDER, TT, HOR, as.character(ZS))); okc <- c(file = TRUE, dim = TRUE, ins = TRUE, mono = TRUE, fex = TRUE, occ = TRUE); gset <- ZS %in% c(-1, 0, 1)
for (k in seq_len(NZ)) { x <- readRDS(FILES[k]); s <- x$settings
  okc[["file"]] <- okc[["file"]] && s$n == N && s$n_draw == ND && identical(s$seed, 20261118L) && s$block == 25L && identical(as.integer(s$rows), 1:NR) && abs(s$scn$zg - ZS[k]) < 1e-9 && s$scn$zc == 0 && s$scn$zs == 0 && s$scn$dist == "none" && all(STN %in% s$starts)
  for (st in STN) { r <- x$res[[st]]; g <- r$gfe; okc[["dim"]] <- okc[["dim"]] && identical(dim(g), c(NR, 7L, 3L)) && identical(dimnames(g)[[2]], GN)
    FF[, st, , , k] <- g[, paste0("thermal: ", TT), ] / N
    for (q in TT) { mem <- GRPS[[paste0("thermal: ", q)]]; gq <- g[, paste0("thermal: ", q), ]; okc[["mono"]] <- okc[["mono"]] && all(gq[, 2] >= gq[, 1]) && all(gq[, 3] >= gq[, 2])
      if (st %in% mem) okc[["ins"]] <- okc[["ins"]] && all(gq == N) else { fx <- apply(r$fexit[, mem, , drop = FALSE], c(1, 3), sum); oc <- apply(r$occ[, mem, , drop = FALSE], c(1, 3), sum); okc[["fex"]] <- okc[["fex"]] && all(gq >= fx); okc[["occ"]] <- okc[["occ"]] && all(gq >= oc) } } }
  rm(x); cat("read z =", ZS[k], "\n") }
for (j in names(okc)) ck(sprintf("all %d files: %s", NZ, c(file = "settings (n, draws, seed, block, rows, zg as the grid, zc = zs = 0, undisturbed, starts)", dim = "dimensions and dimnames of gfe", ins = "F = 1 for a start inside the target", mono = "F non-decreasing in the horizon",
  fex = "F >= share whose first move goes into the group (fexit)", occ = "F >= occupancy of the group's states (occ)")[[j]]), okc[[j]])
ck("F in [0, 1] and integer counts (start states without regen)", all(FF[, STN, , , ] >= 0 & FF[, STN, , , ] <= 1) && all(abs(FF[, STN, , , ] * N - round(FF[, STN, , , ] * N)) < 1e-9))

medse <- function(V, SE) { k <- ncol(V); O <- t(apply(V, 1, order)); r <- seq_len(nrow(V))
  if (k %% 2L == 1L) { i <- cbind(r, O[, (k + 1L) / 2L]); list(v = V[i], se = SE[i]) } else { a <- cbind(r, O[, k / 2L]); b <- cbind(r, O[, k / 2L + 1L]); list(v = (V[a] + V[b]) / 2, se = sqrt(SE[a]^2 + SE[b]^2) / 2) } }
cs <- function(v, se) { x <- v[DR]; s <- se[DR]; c(point = v[1], median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)), mc_se_point = se[1], mc_se_median = median(s), mc_se_max = max(s)) }
LSt <- list(); LGr <- list(); LCu <- list(); medok <- TRUE; GV <- list()
for (k in seq_len(NZ)) for (h in HOR) { for (st in STN) for (q in TT) if (!(st %in% SG[[q]])) { p <- FF[, st, q, h, k]; LSt[[length(LSt) + 1L]] <- c(list(start = st, target = q, horizon = as.integer(h), gdd = ZS[k]), as.list(cs(p, bse(p)))) }
  for (A in TT) for (B in setdiff(TT, A)) { V <- matrix(FF[, SG[[A]], B, h, k], nrow = NR); r <- medse(V, bse(V)); medok <- medok && max(abs(r$v - apply(V, 1, median))) < 1e-12; GV[[paste(A, B, h, k)]] <- r
    LGr[[length(LGr) + 1L]] <- c(list(start_group = A, target = B, horizon = as.integer(h), gdd = ZS[k], n_start_states = length(SG[[A]])), as.list(cs(r$v, r$se))) } }
ck("start-group medians equal a second code path (apply(median)), every cell", medok)
F_state <- rbindlist(LSt); F_group <- rbindlist(LGr)

# ---- difference curve D(z) = F_A->B - F_B->A (pp), crossings and zones ---------------------------------------------------------------------------------------------------------
xings <- function(z, d) { ok <- which(!is.na(d) & d != 0); if (length(ok) < 2L) return(numeric(0)); s <- sign(d[ok]); k <- which(s[-1] != s[-length(s)]); a <- ok[k]; b <- ok[k + 1L]; z[a] - d[a] * (z[b] - z[a]) / (d[b] - d[a]) }
fs <- function(v) if (length(v)) paste(sprintf("%.2f", v), collapse = "; ") else "none"
zones <- function(z, inz) { if (!any(inz)) return("none"); r <- rle(inz); e <- cumsum(r$lengths); b <- e - r$lengths + 1L; paste(sprintf("%.2f to %.2f", z[b[r$values]], z[e[r$values]]), collapse = "; ") }
LC <- list(); LB <- list()
for (pr in PAIRS) { A <- pr[1]; B <- pr[2]; nm <- paste(A, B, sep = "-")
  for (h in HOR) { Dm <- matrix(NA_real_, NR, NZ); Se <- matrix(NA_real_, NR, NZ)
    for (k in seq_len(NZ)) { a <- GV[[paste(A, B, h, k)]]; b <- GV[[paste(B, A, h, k)]]; Dm[, k] <- 100 * (a$v - b$v); Se[, k] <- 100 * sqrt(a$se^2 + b$se^2) }
    pt <- Dm[1, ]; md <- apply(Dm[DR, , drop = FALSE], 2, median); lo <- apply(Dm[DR, , drop = FALSE], 2, quantile, .025); hi <- apply(Dm[DR, , drop = FALSE], 2, quantile, .975); ppos <- colMeans(Dm[DR, , drop = FALSE] > 0)
    for (k in seq_len(NZ)) LC[[length(LC) + 1L]] <- list(pair = nm, group_A = A, group_B = B, horizon = as.integer(h), gdd = ZS[k], point = pt[k], median = md[k], lo = lo[k], hi = hi[k], share_draws_A_to_B_higher = ppos[k], mc_bound_point = Se[1, k], mc_bound_median = median(Se[DR, k]), mc_bound_max = max(Se[DR, k]))
    LB[[length(LB) + 1L]] <- list(pair = nm, group_A = A, group_B = B, horizon = as.integer(h), n_crossings_point = length(xings(ZS, pt)), crossings_point = fs(xings(ZS, pt)), n_crossings_median = length(xings(ZS, md)), crossings_median = fs(xings(ZS, md)),
      sign_median_lowest_gdd = sign(md[1]), sign_median_highest_gdd = sign(md[NZ]), zone_interval_includes_0 = zones(ZS, lo <= 0 & hi >= 0), n_grid_points_zone = sum(lo <= 0 & hi >= 0), max_step_point_pp = max(abs(diff(pt))), gdd_min = min(ZS), gdd_max = max(ZS)) } }
Curve <- rbindlist(LC); Bal <- rbindlist(LB)
ck("curve table: 3 pairs x 3 horizons x grid; D(A, B) = -D(B, A) is built in, so only the 3 listed pairs are written", nrow(Curve) == 9L * NZ && nrow(Bal) == 9L)
ck("curve at GDD 0 equals F_A->B - F_B->A of the group table (independent read of the group values, point row, pp)", { w <- merge(F_group[gdd == 0, .(A = start_group, B = target, horizon, p = point)], Curve[gdd == 0, .(A = group_A, B = group_B, horizon, d = point)], by = c("A", "B", "horizon"))
  w2 <- merge(w, F_group[gdd == 0, .(A = target, B = start_group, horizon, q = point)], by = c("A", "B", "horizon")); nrow(w2) == 9L && max(abs(100 * (w2$p - w2$q) - w2$d)) < 1e-9 })

CKD <- rbindlist(CK); fwrite(CKD, file.path(OUT, "4_05_checks.csv"))
if (!all(CKD$ok)) { print(CKD[ok == FALSE]); stop("4_05: a check failed (see 4_05_checks.csv); no result files written") }
fwrite(F_state, file.path(OUT, "4_05_F_by_state.csv")); fwrite(F_group, file.path(OUT, "4_05_F_by_group.csv")); fwrite(Curve, file.path(OUT, "4_05_curve.csv")); fwrite(Bal, file.path(OUT, "4_05_balance.csv"))
cat("4_05 written:", nrow(CKD), "checks all ok\n"); print(Bal[, .(pair, horizon, crossings_point, crossings_median, zone_interval_includes_0, max_step_point_pp)])
