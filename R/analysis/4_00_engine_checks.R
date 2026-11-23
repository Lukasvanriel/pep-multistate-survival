# ==============================================================================
# 4_00_engine_checks.R -- Chapter 2 analysis, Step 3 (process), engine checks (plan, "Step 3 design" (9)). Not a plan row: it tests the process simulator in engine.R (proc_run).
# Run from the project root:   Rscript R/analysis/4_00_engine_checks.R [n_draw] [n_stands] [cores] [n_renewal] [n_ref]
#   n_draw     joint draws used (default 2000; each run also contains row 1 = point estimate), the first n_draw draws of load_model(2000, seed 20261118, alpha <= 0 redrawn)
#   n_stands   stands per parameter row (default 500)          cores      parallel workers (default min(detectCores() - 1, 6))
#   n_renewal  parameter rows for the renewal equation (default 100; includes the point estimate)       n_ref   stands for the 0.01 y refinement of the point estimate (default 20000)
# Checks (script writes the tables, then stops with an error if any check fails):
#   1  first stay of the process = Step 2: S(t) and CIF_ij(t) at 10 / 25 / 50 y of the simulated first stay against stay_curve (the Step 2 calculation, 0.1 y grid, exact split), per draw, five scenarios
#      (reference; GDD +1; fire d = 0; heavy harvest d = 10; GDD -1 / CMI +1 / soil -1 with light harvest d = 25); pooled z over the draws; and S + sum CIF = 1 (exact calculation and simulation).
#   2  occupancy sums to 1 in every draw (state counts = n stands), route counts = move counts, never-left <= in start state <= ..., monotone in the horizon (all scenario runs and the alpha = 1 run).
#   3  alpha = 1 (all alphas set to 1, rates e^b0y) against the Markov chain: the step chain (exact for the grid) per draw, z test; and its distance to the matrix exponential exp(Q t) (step error, deterministic).
#   4  undisturbed (reference): occupancy from the renewal equation P_ij(t) = d_ij S_i(t) + sum_k int dQ_ik(u) P_kj(t - u), Q = the CIFs of stay_curve, on the same grid, against the simulation (z test).
#   5  refinement at 0.01 y on the point estimate: renewal equation 0.1 vs 0.01 y (deterministic); simulation at 0.01 y against the renewal equation; disturbed scenario (heavy harvest d = 10): simulation 0.1 vs 0.01 y (two-sample z).
#   7  extended reducer (reduce_process, used by 4_00_simulate.R) reproduces reduce_counts where they overlap (occ, stay, fexit, ret, nge1, nge2, nmove, route: identical counts); its new fields (path split, group entry, pathway counts)
#      equal an independent per-stand recomputation from the per-stand records; identities (path adds to n; pathway <= entered j; start group entered at 0); occ_t and gfe_t (every 5 y) equal occ and gfe at 10 / 25 / 50 y,
#      occ_t sums to n at every time, gfe_t is non-decreasing in time; two scenarios (reference, heavy harvest d = 10), 13 start states.
#   6  two-state toys with closed forms: absorbing Weibull (alpha 1.6 and 0.7: occupancy, E[N]) and a two-state Markov chain (occupancy and E[N_AB], E[N_BA], closed form of the continuous chain and of the step chain).
# z tests: z = (observed total - expected total) / sqrt(sum over draws n p (1 - p)), p = exact probability of the draw; a check fails if |z| > ZCRIT (5) in any cell; small cells use exact Poisson tails (cells with zero variance must match exactly).
# Outputs: data-output/<RUN_TAG>/analysis/4_process/4_00_engine_checks_{summary,cells}.csv
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "4_process"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE); options(width = 200)
ar <- commandArgs(trailingOnly = TRUE); gi <- function(i, d) if (length(ar) >= i && nzchar(ar[i])) as.integer(ar[i]) else d
N_DRAW <- gi(1, 2000L); N_ST <- gi(2, 500L); CORES <- gi(3, max(1L, min(parallel::detectCores() - 1L, 6L))); N_REN <- gi(4, 100L); N_REF <- gi(5, 20000L)
ZCRIT <- 5; TOL_STEP <- 5e-3; H <- 0.1; IH <- as.integer(round(PROC_HOR / H)); SEED <- 20261118L
m <- load_model(n_draw = 2000L, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER), N_DRAW <= 2000L)
ROWS <- seq_len(N_DRAW + 1L); NR <- length(ROWS); stopifnot(N_REN <= NR)
cat(sprintf("checks: %d rows (point + %d draws) x %d stands, %d cores\n", NR, N_DRAW, N_ST, CORES))
CELLS <- list(); SUMM <- list()
# z test cells: X = draws x cells (counts), P = draws x cells (exact probabilities), n = stands per draw. Large cells (variance >= 25): normal z. Small cells (a count of a few stands, where the normal approximation is poor): the exact
# Poisson tail on the smaller side (the sum over draws of n p, the Poisson-binomial variance is smaller, so this is conservative), two-sided, turned into a z value. Zero-variance cells must match exactly.
zone <- function(ob, ex, v, N) { if (v <= 1e-9) return(if (abs(ob - ex) < 1e-6) 0 else sign(ob - ex) * Inf); if (v >= 25) return((ob - ex) / sqrt(v))
  sg <- sign(ob - ex); if (ex > N / 2) { ob <- N - ob; ex <- N - ex }; p <- min(1, 2 * min(ppois(ob, ex), 1 - ppois(ob - 1, ex))); if (p >= 1) 0 else sg * qnorm(1 - p / 2) }
z2one <- function(x1, x2, v) { if (x1 + x2 == 0) return(0); if (v >= 25) return((x1 - x2) / sqrt(v)); p <- stats::binom.test(x1, x1 + x2, 0.5)$p.value; if (p >= 1) 0 else sign(x1 - x2) * qnorm(1 - p / 2) }
zcells <- function(chk, scen, X, P, n, lab, tag = NULL) { stopifnot(dim(X) == dim(P)); ex <- n * colSums(P); ob <- colSums(X); v <- n * colSums(P * (1 - P)); R <- nrow(X)
  z <- vapply(seq_along(ex), function(i) zone(ob[i], ex[i], v[i], n * R), 0)
  d <- data.table(check = chk, scenario = scen, cell = lab, observed = ob / (n * R), expected = ex / (n * R), mc_se = sqrt(v) / (n * R), z = z); if (!is.null(tag)) d[, tag := tag]; CELLS[[length(CELLS) + 1L]] <<- d; d }
summ <- function(chk, scen, d, note = "") { zz <- d$z; SUMM[[length(SUMM) + 1L]] <<- data.table(check = chk, scenario = scen, n_cells = nrow(d), max_abs_z = max(abs(zz)), worst_cell = d$cell[which.max(abs(zz))],
  max_abs_diff = max(abs(d$observed - d$expected)), pass = all(abs(zz) <= ZCRIT), note = note) }
ident <- function(chk, scen, dev, tol, note = "") SUMM[[length(SUMM) + 1L]] <<- data.table(check = chk, scenario = scen, n_cells = NA_integer_, max_abs_z = NA_real_, worst_cell = NA_character_, max_abs_diff = dev, pass = is.finite(dev) && dev <= tol, note = note)

# ---- scenario runs ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
SCN <- list(reference = proc_scn(), gdd_p1 = proc_scn(zg = 1), fire_d0 = proc_scn(dist = "fire", d = 0), harv_heavy_d10 = proc_scn(dist = "harv_heavy", d = 10),
            combo_light_d25 = proc_scn(zg = -1, zc = 1, zs = -1, dist = "harv_light", d = 25)); RUNS <- list()
for (sn in names(SCN)) { RUNS[[sn]] <- proc_run(m, SCN[[sn]], n = N_ST, rows = ROWS, cores = CORES, seed = SEED); cat(sprintf("run %-16s %6.1f s\n", sn, RUNS[[sn]]$seconds)) }

# ---- check 1: first stay = Step 2 -----------------------------------------------------------------------------------------------------------------------------------------------------------
for (sn in names(SCN)) { sc <- SCN[[sn]]; D <- list(); dev_exact <- 0; dev_sim <- 0
  for (o in ORDER) { cu <- stay_curve(m, o, zg = sc$zg, zc = sc$zc, zs = sc$zs, dist = sc$dist, d = sc$d, h = H, rows = ROWS, cif = TRUE, gam = sc$gam); K <- length(cu$cif); rs <- RUNS[[sn]]$res[[o]]
    dev_exact <- max(dev_exact, abs(cu$S[, IH + 1L] + Reduce(`+`, lapply(cu$cif, function(x) x[, IH + 1L])) - 1)); dev_sim <- max(dev_sim, abs(rs$stay + apply(rs$fexit, c(1, 3), sum) - N_ST))
    for (i in 1:3) { D[[length(D) + 1L]] <- zcells("1 first stay = Step 2", sn, matrix(rs$stay[, i], ncol = 1), matrix(cu$S[, IH[i] + 1L], ncol = 1), N_ST, sprintf("%s S(%g)", o, PROC_HOR[i]))
      for (k in seq_len(K)) { j <- m$EX[[o]]$to[k]; D[[length(D) + 1L]] <- zcells("1 first stay = Step 2", sn, matrix(rs$fexit[, j, i], ncol = 1), matrix(cu$cif[[k]][, IH[i] + 1L], ncol = 1), N_ST, sprintf("%s -> %s CIF(%g)", o, ORDER[j], PROC_HOR[i])) } } }
  d <- rbindlist(D); summ("1 first stay = Step 2", sn, d, "S and CIF at 10/25/50 y, all 13 start states"); ident("1 S + sum CIF = 1 (exact calculation)", sn, dev_exact, 1e-12); ident("1 stay + first moves = n (simulation)", sn, dev_sim, 0) }

# ---- check 2: occupancy sums to 1 and consistency of the records --------------------------------------------------------------------------------------------------------------------------
chk2 <- function(R, sn) { d1 <- d2 <- d3 <- d4 <- d5 <- 0
  for (o in ORDER) { x <- R$res[[o]]; i0 <- match(o, ORDER); d1 <- max(d1, abs(apply(x$occ, c(1, 3), sum) - N_ST)); d2 <- max(d2, abs(apply(x$route, c(1, 3), sum) - x$nmove))
    d3 <- max(d3, max(pmax(0, x$stay - x$occ[, i0, ])), max(pmax(0, x$occ[, i0, ] - x$stay - x$ret)))   # never left <= in the start state <= never left + returned
    d4 <- max(d4, max(pmax(0, x$ret - x$nge1)), max(pmax(0, x$nge2 - x$nge1)), max(pmax(0, x$nge1 - N_ST)), max(pmax(0, x$occ - x$fe)))
    mono <- function(a) max(0, pmax(0, a[, 1] - a[, 2]), pmax(0, a[, 2] - a[, 3])); d5 <- max(d5, mono(N_ST - x$stay), mono(x$ret), mono(x$nge1), mono(x$nge2), mono(x$nmove), mono(apply(x$fexit, c(1, 3), sum)))
    for (j in seq_len(nS)) d5 <- max(d5, mono(x$fe[, j, ])); d5 <- max(d5, max(abs(x$fe[, i0, ] - N_ST))) }
  ident("2 occupancy sums to 1 (counts = n, every draw)", sn, d1, 0); ident("2 route counts = move counts", sn, d2, 0); ident("2 never left <= in start state <= never left + returned", sn, d3, 0)
  ident("2 returned <= >= 1 move; >= 2 <= >= 1; occupancy <= entered", sn, d4, 0); ident("2 monotone in the horizon; start state entered at 0", sn, d5, 0) }
for (sn in names(SCN)) chk2(RUNS[[sn]], sn)

# ---- check 3: alpha = 1 against the Markov chain -----------------------------------------------------------------------------------------------------------------------------------------------
mpow <- function(A, k) { R <- diag(nrow(A)); while (k > 0) { if (k %% 2 == 1) R <- R %*% A; A <- A %*% A; k <- k %/% 2 }; R }
mexp <- function(A) { s <- max(0, ceiling(log2(max(1e-300, max(rowSums(abs(A))))))) + 1L; B <- A / 2^s; R <- diag(nrow(A)); T <- R; for (k in 1:25) { T <- T %*% B / k; R <- R + T }; for (i in seq_len(s)) R <- R %*% R; R }
m1 <- m; for (lb in m$modelled) { X <- m$PAR[[lb]]; X[, "alpha"] <- 1; m1$PAR[[lb]] <- X }
R1 <- proc_run(m1, proc_scn(), n = N_ST, rows = ROWS, cores = CORES, seed = SEED); cat(sprintf("run alpha1           %6.1f s\n", R1$seconds)); chk2(R1, "alpha1")
EXP3 <- array(NA_real_, c(NR, nS, nS, 3)); gap <- 0   # row, start, state, horizon
for (r in seq_len(NR)) { Q <- matrix(0, nS, nS); for (o in ORDER) { ex <- m$EX[[o]]; for (k in seq_along(ex$lb)) Q[match(o, S), ex$to[k]] <- exp(m1$PAR[[ex$lb[k]]][ROWS[r], "b0y"]) }
  qt <- rowSums(Q); Pd <- matrix(0, nS, nS); for (i in seq_len(nS)) { Pd[i, ] <- (-expm1(-qt[i] * H)) * Q[i, ] / qt[i]; Pd[i, i] <- exp(-qt[i] * H) }
  G <- Q - diag(qt); for (q in 1:3) { P <- mpow(Pd, IH[q]); EXP3[r, , , q] <- P; gap <- max(gap, max(abs(P - mexp(G * PROC_HOR[q])))) } }
D <- list(); for (o in ORDER) for (i in 1:3) for (j in seq_len(nS)) D[[length(D) + 1L]] <- zcells("3 alpha = 1 = Markov step chain", "alpha1", matrix(R1$res[[o]]$occ[, j, i], ncol = 1), matrix(EXP3[, match(o, S), j, i], ncol = 1), N_ST, sprintf("%s in %s at %g", o, ORDER[j], PROC_HOR[i]))
summ("3 alpha = 1 = Markov step chain", "alpha1", rbindlist(D), "occupancy, 13 start states x 13 states x 3 horizons; expected = step chain P_dt^k (exact for the grid)")
ident("3 step chain vs matrix exponential exp(Q t) (deterministic step error)", "alpha1", gap, TOL_STEP, sprintf("tolerance %g; max over draws, start states, states, horizons", TOL_STEP))

# ---- check 4: undisturbed renewal equation from the stay_curve CIFs ------------------------------------------------------------------------------------------------------------------------------
renewal_P <- function(Sm, dQ, ih) { M <- ncol(Sm) - 1L; DQ <- matrix(0, nS, nS * M); for (q in 0:(M - 1L)) DQ[, q * nS + seq_len(nS)] <- dQ[, , M - q]
  Pa <- matrix(0, nS * M, nS); Pa[seq_len(nS), ] <- diag(nS); out <- array(0, c(nS, nS, length(ih)))
  for (n in seq_len(M)) { Pn <- diag(Sm[, n + 1L]) + DQ[, (nS * (M - n) + 1L):(nS * M), drop = FALSE] %*% Pa[seq_len(nS * n), , drop = FALSE]
    if (n < M) Pa[nS * n + seq_len(nS), ] <- Pn; q <- match(n, ih); if (!is.na(q)) out[, , q] <- Pn }
  out }
renewal_rows <- function(rows, h) { ih <- as.integer(round(PROC_HOR / h)); CU <- lapply(setNames(ORDER, ORDER), function(o) stay_curve(m, o, h = h, rows = rows, cif = TRUE)); M <- as.integer(round(50 / h))
  array(unlist(lapply(seq_along(rows), function(r) { Sm <- t(vapply(ORDER, function(o) CU[[o]]$S[r, ], numeric(M + 1L))); dQ <- array(0, c(nS, nS, M))
    for (o in ORDER) for (k in seq_along(m$EX[[o]]$lb)) dQ[match(o, S), m$EX[[o]]$to[k], ] <- diff(CU[[o]]$cif[[k]][r, ]); renewal_P(Sm, dQ, ih) })), c(nS, nS, 3L, length(rows))) }   # start x state x horizon x row
t0 <- Sys.time(); REN <- renewal_rows(ROWS[seq_len(N_REN)], H); cat(sprintf("renewal equation, %d rows: %.0f s\n", N_REN, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
ident("4 renewal equation: occupancy sums to 1", "reference", max(abs(apply(REN, c(1, 3, 4), sum) - 1)), 1e-9)
D <- list(); for (o in ORDER) for (i in 1:3) for (j in seq_len(nS)) D[[length(D) + 1L]] <- zcells("4 renewal equation = simulation", "reference", matrix(RUNS$reference$res[[o]]$occ[seq_len(N_REN), j, i], ncol = 1), matrix(REN[match(o, S), j, i, ], ncol = 1), N_ST, sprintf("%s in %s at %g", o, ORDER[j], PROC_HOR[i]))
summ("4 renewal equation = simulation", "reference", rbindlist(D), sprintf("%d parameter rows, occupancy of 13 start states", N_REN))

# ---- check 5: refinement at 0.01 y on the point estimate -----------------------------------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); R01 <- renewal_rows(1L, 0.1); R001 <- renewal_rows(1L, 0.01); cat(sprintf("renewal equation 0.01 y: %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
ident("5 renewal equation 0.1 y vs 0.01 y, point estimate (max |difference| of occupancy)", "reference", max(abs(R01 - R001)), TOL_STEP, sprintf("tolerance %g", TOL_STEP))
NB <- 4L; NS5 <- as.integer(ceiling(N_REF / NB)); rr <- rep(1L, NB)   # the point estimate as 4 identical blocks (parallel)
S001 <- proc_run(m, proc_scn(), n = NS5, rows = rr, h = 0.01, block = 1L, cores = CORES, seed = SEED + 1L)
D <- list(); for (o in ORDER) for (i in 1:3) for (j in seq_len(nS)) D[[length(D) + 1L]] <- zcells("5 simulation 0.01 y = renewal equation 0.01 y", "reference", matrix(S001$res[[o]]$occ[, j, i], ncol = 1), matrix(R001[match(o, S), j, i, 1], NB, 1), NS5, sprintf("%s in %s at %g", o, ORDER[j], PROC_HOR[i]))
summ("5 simulation 0.01 y = renewal equation 0.01 y", "reference", rbindlist(D), sprintf("point estimate, %d stands per start state", NB * NS5))
sc <- SCN$harv_heavy_d10; A1 <- proc_run(m, sc, n = NS5, rows = rr, h = 0.1, block = 1L, cores = CORES, seed = SEED + 2L); A2 <- proc_run(m, sc, n = NS5, rows = rr, h = 0.01, block = 1L, cores = CORES, seed = SEED + 3L)
D <- list(); for (o in ORDER) for (i in 1:3) for (j in seq_len(nS)) { x1 <- sum(A1$res[[o]]$occ[, j, i]); x2 <- sum(A2$res[[o]]$occ[, j, i]); nn <- NB * NS5; pb <- (x1 + x2) / (2 * nn); v <- 2 * nn * pb * (1 - pb)
  D[[length(D) + 1L]] <- data.table(check = "5 simulation 0.1 y = 0.01 y (two-sample)", scenario = "harv_heavy_d10", cell = sprintf("%s in %s at %g", o, ORDER[j], PROC_HOR[i]), observed = x1 / nn, expected = x2 / nn, mc_se = sqrt(v) / nn, z = z2one(x1, x2, v)) }
d <- rbindlist(D); CELLS[[length(CELLS) + 1L]] <- d; summ("5 simulation 0.1 y = 0.01 y (two-sample)", "harv_heavy_d10", d, sprintf("point estimate, %d stands per start state and step; 'expected' = the 0.01 y run", NB * NS5))

# ---- check 6: two-state toys with closed forms --------------------------------------------------------------------------------------------------------------------------------------------------
toy_model <- function(nrow_, al_a, r_a, al_b = NA, r_b = NA) { mk <- function(al, r) cbind(alpha = rep(al, nrow_), b0y = rep(log(r), nrow_)); lbs <- "regen->jack_pine"; PAR <- list(mk(al_a, r_a))
  if (!is.na(al_b)) { lbs <- c(lbs, "jack_pine->regen"); PAR[[2]] <- mk(al_b, r_b) }; names(PAR) <- lbs; EX <- setNames(lapply(S, function(o) list(lb = character(0), to = integer(0))), S)
  EX$regen <- list(lb = lbs[1], to = match("jack_pine", S)); if (length(lbs) > 1L) EX$jack_pine <- list(lb = lbs[2], to = match("regen", S)); list(PAR = PAR, EX = EX, modelled = lbs) }
tR <- 40L; tN <- 5000L; tt <- function(x) { se <- sd(x) / sqrt(length(x)); c(mean = mean(x), se = se) }
for (cfg in list(c(1.6, 0.003), c(0.7, 0.05))) { al <- cfg[1]; r <- cfg[2]; mt <- toy_model(tR, al, r); X <- proc_run(mt, n = tN, rows = seq_len(tR), block = 10L, cores = CORES, starts = "regen", seed = SEED)$res$regen; sn <- sprintf("absorbing Weibull alpha %g", al)
  Sx <- exp(-r * PROC_HOR^al); D <- list(); for (i in 1:3) { D[[length(D) + 1L]] <- zcells("6 toy absorbing Weibull", sn, matrix(X$occ[, match("regen", S), i], ncol = 1), matrix(Sx[i], tR, 1), tN, sprintf("P(still in A) at %g", PROC_HOR[i]))
    D[[length(D) + 1L]] <- zcells("6 toy absorbing Weibull", sn, matrix(X$occ[, match("jack_pine", S), i], ncol = 1), matrix(1 - Sx[i], tR, 1), tN, sprintf("P(in B) at %g", PROC_HOR[i]))
    D[[length(D) + 1L]] <- zcells("6 toy absorbing Weibull", sn, matrix(X$nge1[, i], ncol = 1), matrix(1 - Sx[i], tR, 1), tN, sprintf("P(N >= 1) at %g", PROC_HOR[i]))
    e <- tt(X$nmove[, i] / tN); D[[length(D) + 1L]] <- data.table(check = "6 toy absorbing Weibull", scenario = sn, cell = sprintf("E[N] at %g (t statistic over the %d rows)", PROC_HOR[i], tR), observed = e[["mean"]], expected = 1 - Sx[i], mc_se = e[["se"]], z = (e[["mean"]] - (1 - Sx[i])) / e[["se"]]) }
  d <- rbindlist(D); CELLS[[length(CELLS) + 1L]] <- d[grepl("^E\\[N\\]", cell)]; summ("6 toy absorbing Weibull", sn, d, sprintf("S(t) = exp(-r t^alpha), r = %g; no step error on the grid", r)) }
lam <- 0.04; mu <- 0.07; s2 <- lam + mu; mt <- toy_model(tR, 1, lam, 1, mu)
chain <- function(start) { p <- if (start == "A") c(1, 0) else c(0, 1); out <- matrix(0, 3, 4); EN <- c(0, 0); k <- 0L   # P_A, P_B, E[N_AB], E[N_BA] at the horizons
  for (st in seq_len(IH[3])) { EN <- EN + p * c(-expm1(-lam * H), -expm1(-mu * H)); pa <- p[1] * exp(-lam * H) + p[2] * (-expm1(-mu * H)); pb <- p[2] * exp(-mu * H) + p[1] * (-expm1(-lam * H)); p <- c(pa, pb)
    q <- match(st, IH); if (!is.na(q)) out[q, ] <- c(p, EN) }; out }
cont <- function(start, t) { eA <- exp(-s2 * t); if (start == "A") { PA <- mu / s2 + lam / s2 * eA; iA <- mu * t / s2 + lam * (1 - eA) / s2^2; cbind(PA, 1 - PA, lam * iA, mu * (t - iA)) } else { PB <- lam / s2 + mu / s2 * eA; iB <- lam * t / s2 + mu * (1 - eA) / s2^2; cbind(1 - PB, PB, lam * (t - iB), mu * iB) } }
Xm <- proc_run(mt, n = tN, rows = seq_len(tR), block = 10L, cores = CORES, starts = c("regen", "jack_pine"), seed = SEED)$res; gap6 <- 0; D <- list(); ia <- match("regen", S); ib <- match("jack_pine", S)
for (st in c("A", "B")) { X <- Xm[[if (st == "A") "regen" else "jack_pine"]]; ch <- chain(st); cf <- cont(st, PROC_HOR); gap6 <- max(gap6, max(abs(ch - cf)))
  for (i in 1:3) { D[[length(D) + 1L]] <- zcells("6 toy two-state Markov", paste("start", st), matrix(X$occ[, ia, i], ncol = 1), matrix(ch[i, 1], tR, 1), tN, sprintf("P(in A) at %g (step chain)", PROC_HOR[i]))
    for (q in 1:2) { v <- X$route[, q, i] / tN; e <- tt(v); D[[length(D) + 1L]] <- data.table(check = "6 toy two-state Markov", scenario = paste("start", st), cell = sprintf("E[N_%s] at %g (step chain; t statistic over the %d rows)", c("AB", "BA")[q], PROC_HOR[i], tR), observed = e[["mean"]], expected = ch[i, 2 + q], mc_se = e[["se"]], z = (e[["mean"]] - ch[i, 2 + q]) / e[["se"]]) } } }
CELLS[[length(CELLS) + 1L]] <- rbindlist(D)[grepl("^E\\[N", cell)]
for (st in c("A", "B")) summ("6 toy two-state Markov", paste("start", st), rbindlist(D)[scenario == paste("start", st)], sprintf("lambda %g, mu %g; expected = step chain; the continuous closed form is within the step error below", lam, mu))
ident("6 toy two-state Markov: step chain vs closed form of the continuous chain (max |difference|, P and E[N])", "both starts", gap6, TOL_STEP, sprintf("tolerance %g", TOL_STEP))

# ---- check 7: extended reducer = reduce_counts where they overlap; new fields against a per-stand recomputation ----------------------------------------------------------------------------------
NC <- min(NR, 41L); N7 <- 200L
D_T <- list(reference = 0, harv_heavy_d10 = 0)
for (sn in c("reference", "harv_heavy_d10")) { rr <- proc_run(m, SCN[[sn]], n = N7, rows = seq_len(NC), block = NC, cores = CORES, seed = SEED, reduce = identity)$res; d_ov <- 0; d_new <- 0; d_id <- 0
  for (o in ORDER) { rec <- rr[[o]]; a <- reduce_counts(rec); e <- reduce_process(rec); si <- match(o, S); stopifnot(rec$B == NC)
    ht <- match(c(10, 25, 50), PROC_TGRID); nT <- length(PROC_TGRID); up <- e$gfe_t[, , -1, drop = FALSE] - e$gfe_t[, , -nT, drop = FALSE]
    d_t <- max(max(abs(e$occ_t[, , ht] - e$occ)), max(abs(e$gfe_t[, , ht] - e$gfe)), max(abs(apply(e$occ_t, c(1, 3), sum) - N7)), max(0, -up))   # 0 = all agree, sums to n, non-decreasing
    D_T[[sn]] <- max(D_T[[sn]], d_t)
    ef <- reduce_process(rec, setdiff(names(e), "route")); stopifnot(identical(names(ef), setdiff(names(e), "route")), identical(ef$pw, e$pw))   # fields = all but route
    for (nm in c("occ", "stay", "fexit", "ret", "nge1", "nge2", "nmove", "route")) d_ov <- max(d_ov, abs(as.numeric(a[[nm]]) - as.numeric(e[[nm]])))
    for (i in 1:3) for (r in seq_len(NC)) { p <- (r - 1L) * N7 + seq_len(N7); FE <- rec$FE[p, , drop = FALSE]; fx <- rec$fx[p]; sti <- rec$st_at[p, i]; ihh <- rec$ih[i]
      d_new <- max(d_new, abs(sum(sti == si & fx <= ihh) - e$path[r, 2, i]), abs(sum(sti != si) - e$path[r, 3, i]), abs(sum(fx > ihh) - e$path[r, 1, i]))
      for (q in seq_along(PROC_GROUPS)) d_new <- max(d_new, abs(sum(apply(FE[, PROC_GROUPS[[q]], drop = FALSE], 1, function(x) any(x <= ihh))) - e$gfe[r, q, i]))
      for (q in seq_len(nrow(PROC_PATHS))) { kk <- setdiff(PROC_GROUPS[[paste0("thermal: ", PROC_PATHS$k[q])]], si); jj <- PROC_GROUPS[[paste0("thermal: ", PROC_PATHS$j[q])]]
        cnt <- sum(vapply(seq_len(N7), function(u) { tj <- min(FE[u, jj]); length(kk) > 0L && tj <= ihh && min(FE[u, kk]) < tj }, TRUE)); d_new <- max(d_new, abs(cnt - e$pw[r, q, i])) } }
    d_id <- max(d_id, max(abs(apply(e$path, c(1, 3), sum) - N7)), max(pmax(0, e$pw[, , 1] - e$gfe[, paste0("thermal: ", PROC_PATHS$j), 1])), max(pmax(0, e$pw[, , 3] - e$gfe[, paste0("thermal: ", PROC_PATHS$j), 3])),
      max(abs(e$gfe[, paste0("thermal: ", GRP[[o]]), ] - N7)))
    if (isTRUE(TOL_GROUP[[o]] %in% PROC_OGRP)) d_id <- max(d_id, max(abs(e$gfe[, paste0("tolerance: ", TOL_GROUP[[o]]), ] - N7))) }
  ident("7 extended reducer = reduce_counts (overlapping fields, identical counts)", sn, d_ov, 0); ident("7 path split, group entry, pathway counts = per-stand recomputation", sn, d_new, 0); ident("7 identities (path adds to n; pathway <= entered j; start group entered at 0)", sn, d_id, 0)
  ident("7 occ_t / gfe_t = occ / gfe at 10, 25, 50 y; occ_t sums to n; gfe_t non-decreasing", sn, D_T[[sn]], 0) }

# ---- write and report ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
cells <- rbindlist(CELLS, fill = TRUE); sm <- rbindlist(SUMM); fwrite(cells, file.path(OUT, "4_00_engine_checks_cells.csv")); fwrite(sm, file.path(OUT, "4_00_engine_checks_summary.csv"))
sm[, max_abs_z := round(max_abs_z, 2)]; sm[, max_abs_diff := signif(max_abs_diff, 3)]; print(sm[, .(check, scenario, n_cells, max_abs_z, max_abs_diff, pass)], nrows = 200)
cat(sprintf("\n%d checks, %d failed (z limit %.1f, step tolerance %g); settings: %d rows x %d stands, %d renewal rows, %d stands for the 0.01 y refinement\n", nrow(sm), sum(!sm$pass), ZCRIT, TOL_STEP, NR, N_ST, N_REN, N_REF))
if (any(!sm$pass)) { print(sm[pass == FALSE]); stop("engine checks failed") }
