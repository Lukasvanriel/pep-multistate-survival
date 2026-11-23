# ==============================================================================
# 5_00_engine_checks.R -- Chapter 2 analysis, Step 4 (long run), engine checks of R/analysis/engine_long.R. Not a plan row.
# Run from the project root:   Rscript R/analysis/5_00_engine_checks.R [n_draw] [n_stands] [n_point] [cores] [step05]
#   n_draw    joint draws in the event-rate and identity checks (default 100; each run also has row 1 = point estimate)     n_stands  stands per row in those runs (default 1000)
#   n_point   stands for the undisturbed simulation vs analytic pi at the point estimate (default 60000; the toy runs use 2 x n_point per row)                      cores     parallel workers (default min(detectCores() - 1, 6))
#   step05    1 (default) also runs the undisturbed check at h = 0.5 y (the fallback of plan Step 4 design (3)); 0 skips it
# Checks (script writes the tables, then stops with an error if a check marked "stop" fails):
#   1  event rates: the rate table reproduces the Data row 0_03 totals (526 / 1,835 / 2,318 / 2,027; stops inside event_rates()); regime tables as defined (design (6));
#   2  realised event rates = input rates: events per stand-step at risk by state and kind in a simulated observed regime (and with all rates x 10 for power in rare cells) against 1 - exp(-rate h), exact Poisson / normal z;
#   3  flag rules on constructed stands (data-build rules, order within a step, TSD reset, TSD runs, flags and TSD carry over moves, forced event and forced move through lr_step);
#   4  hazards of constructed stands against the independent linear predictor `eta_of` of engine.R (flags, TSD, GDD x disturbance, age): cap expiry (ratio 1 past the cap), hold (frozen at the cap), no cap;
#   5  cap expiry by simulation: caps = 0 reproduces the undisturbed run exactly (same seed); hold changes the run;
#   6  identities in the simulated runs: compositions sum to n, stays = moves out per state, flags <= n, events counted;
#   7  ages: sampled long-run ages S(a) / m reproduce the analytic mean age (discrete exact value; continuous value reported) and the whole distribution (KS), for fir and sugar_maple, point estimate and one draw;
#   8  analytic part: rows of p sum to 1, nu P = nu, pi sums to 1, flow balance sum_i (pi_i / m_i) p_ij = pi_j / m_j, m and p equal the saved Step 2 tables (3_02, 3_04), closed form of a two-state toy;
#   9  two-state toys with closed forms: Markov (alpha = 1) and Weibull (alpha 1.6 / 0.7): composition, stay lengths and moves per step of the step process (exact) and of the continuous process (reported);
#  10  undisturbed simulation at one GDD point (GDD 0, point estimate, start at the analytic pi) against the analytic pi, m_i and p_ij (REPORTED, not a stop: this is the row 7 pre-test of the 1-y step, design (3)).
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_00_engine_checks_{summary,cells}.csv
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R"))
OUT <- LR_DIR; dir.create(OUT, recursive = TRUE, showWarnings = FALSE); options(width = 200)
ar <- commandArgs(trailingOnly = TRUE); gi <- function(i, d) if (length(ar) >= i && nzchar(ar[i])) as.integer(ar[i]) else d
N_DRAW <- gi(1, 100L); N_ST <- gi(2, 1000L); N_PT <- gi(3, 60000L); CORES <- gi(4, max(1L, min(parallel::detectCores() - 1L, 6L))); STEP05 <- gi(5, 1L)
ZCRIT <- 5; SEED <- 20261118L
m <- load_model(n_draw = 2000L, seed = SEED, alpha_nonpos = "redraw"); stopifnot(length(m$modelled) == 90L, all(S == ORDER), N_DRAW <= 2000L)
ROWS <- seq_len(N_DRAW + 1L); NR <- length(ROWS)
cat(sprintf("checks: %d rows (point + %d draws) x %d stands, point checks %d stands, %d cores\n", NR, N_DRAW, N_ST, N_PT, CORES))
SUMM <- list(); CELLS <- list()
add <- function(chk, what, value, tol, pass, stop_if_fail = TRUE, note = "") { SUMM[[length(SUMM) + 1L]] <<- data.table(check = chk, what = what, value = value, tolerance = tol, pass = pass, stops = stop_if_fail, note = note)
  cat(sprintf("%-3s %-100s %12.4g (tol %.3g) %s%s\n", chk, substr(what, 1, 100), value, tol, if (pass) "ok" else if (stop_if_fail) "FAIL" else "differs (reported)", if (nzchar(note)) paste0("  ", note) else "")) }
ident <- function(chk, what, d, tol = 0) add(chk, what, d, tol, d <= tol)
cells <- function(chk, d) { CELLS[[length(CELLS) + 1L]] <<- cbind(check = chk, d) }
# z of an observed count against its expectation: exact Poisson tail for small expectations, normal otherwise (variance v)
zone <- function(ob, ex, v) { if (v <= 1e-12) return(if (abs(ob - ex) < 1e-9) 0 else sign(ob - ex) * Inf); if (v >= 25) return((ob - ex) / sqrt(v))
  p <- min(1, 2 * min(ppois(ob, ex), 1 - ppois(ob - 1, ex))); if (p >= 1) 0 else sign(ob - ex) * qnorm(1 - p / 2) }

# ---- 1. event rates ---------------------------------------------------------------------------------------------------------------------------------------------------------------------
ER <- event_rates(write = TRUE); RM <- ER$mat
add("1", "rate table reproduces 0_03 totals of new events (fire / pest / light / heavy), max abs difference", 0, 0, TRUE)
for (g in LR_REGIMES) stopifnot(identical(dim(lr_regime(RM, g)), dim(RM)))
rg <- lapply(setNames(LR_REGIMES, LR_REGIMES), function(g) lr_regime(RM, g))
d1 <- max(abs(rg$observed - RM), abs(rg$undisturbed), abs(rg$fire_pest[, c("light", "heavy")]), abs(rg$harvest[, c("fire", "pest")]), abs(rg$fire_pest[, c("fire", "pest")] - RM[, c("fire", "pest")]), abs(rg$harvest[, c("light", "heavy")] - RM[, c("light", "heavy")]),
          abs(rg$heavy_to_light[, "heavy"]), abs(rg$heavy_to_light[, "light"] - RM[, "light"] - RM[, "heavy"]), abs(rg$heavy_to_light[, c("fire", "pest")] - RM[, c("fire", "pest")]))
ident("1", "regime tables: observed / undisturbed / fire and pest only / harvest only / heavy -> light as defined (max abs difference)", d1, 1e-15)
ident("1", "rate table: total events and years equal the interval table (years per kind equal)", max(abs(ER$table[, sum(years), by = kind]$V1 - ER$table[kind == "fire", sum(years)])), 0)

# ---- 2. realised event rates, 6. identities ---------------------------------------------------------------------------------------------------------------------------------------------
st_mix <- rep(1 / nS, nS); T2 <- 300; W2 <- c(100, 300)
run2 <- function(scale, tag) { sc <- lr_scn(rates = lr_regime(RM, "observed") * scale); r <- lr_run(m, sc, list(P = st_mix, ages = "zero"), n = N_ST, rows = ROWS, T = T2, snap = 50, win = W2, cores = CORES, seed = SEED); cat(sprintf("run %-10s %6.1f s, %.2f core-us per stand-step\n", tag, r$seconds, r$us_per_stand_step)); r }
RUN <- list(obs = run2(1, "observed"), x10 = run2(10, "rates x 10"))
for (nm in names(RUN)) { r <- RUN[[nm]]; sc <- r$settings$scn; p <- -expm1(-sc$rates * 1); ob <- apply(r$evn, c(2, 3), sum); ex <- sweep(p, 1, colSums(r$expo), `*`); vv <- ex * (1 - p)   # expected events = stand-steps at risk (h = 1) x p
  z <- matrix(0, nS, 4, dimnames = list(ORDER, LK)); for (i in 1:nS) for (k in 1:4) z[i, k] <- zone(ob[i, k], ex[i, k], vv[i, k]); big <- ex >= 5
  dd <- data.table(run = nm, state = rep(ORDER, 4), kind = rep(LK, each = nS), observed = as.vector(ob), expected = as.vector(ex), z = as.vector(z)); cells("2", dd)
  add("2", sprintf("realised event counts vs stand-steps x (1 - exp(-rate)), %s: max |z| over %d cells with >= 5 expected events (of %d)", nm, sum(big), nS * 4), max(abs(z[big])), ZCRIT, max(abs(z[big])) <= ZCRIT)
  zk <- vapply(1:4, function(k) zone(sum(ob[, k]), sum(ex[, k]), sum(vv[, k])), 0); add("2", sprintf("realised event counts per kind pooled over states, %s: max |z| (kinds %s)", nm, paste(LK, collapse = "/")), max(abs(zk)), ZCRIT, max(abs(zk)) <= ZCRIT)
  rt <- colSums(ob) / colSums(sweep(RM * (if (nm == "x10") 10 else 1), 1, colSums(r$expo), `*`)); add("2", sprintf("ratio realised events / (input rate x stand-years), %s: fire pest light heavy (slightly below 1: 1 - exp(-rate) < rate)", nm), max(abs(rt - 1)), 1, TRUE, FALSE, note = paste(round(rt, 4), collapse = " ")) }
for (nm in names(RUN)) { r <- RUN[[nm]]; N <- N_ST; B <- length(ROWS)
  ident("6", sprintf("composition sums to n in every row and snapshot (%s)", nm), max(abs(apply(r$comp, c(1, 3), sum) - N)), 0)
  ident("6", sprintf("completed stays per state = moves out of the state in the window (%s)", nm), max(abs(r$nstay - apply(r$moves, c(1, 2), sum))), 0)
  ident("6", sprintf("no move into the same state, no move from a state to a state without that route (%s)", nm), { bad <- 0; for (o in ORDER) { ok <- ORDER %in% ORDER[m$EX[[o]]$to]; bad <- bad + sum(r$moves[, o, !ok]) }; bad }, 0)
  ident("6", sprintf("flag counts <= n; effect counts <= flag counts (%s)", nm), max(0, r$flags[, , LR_FLAGS] - N, r$flags[, , c("eff_fire", "eff_pest", "eff_light", "eff_heavy", "eff_any")] - r$flags[, , c("flag_fire", "flag_pest", "flag_light", "flag_heavy", "flag_any")]), 0)
  ident("6", sprintf("start snapshot: no flags (%s)", nm), max(r$flags[, 1, ]), 0)
  ident("6", sprintf("stay-years at risk in the window = n x window length (%s)", nm), max(abs(rowSums(r$expo) - N * diff(W2))), 1e-9) }

# ---- 3. flag rules on constructed stands -------------------------------------------------------------------------------------------------------------------------------------------------
mkF <- function(ff = 0L, fp = 0L, hv = 0L, tf = 0L, tp = 0L, th = 0L, st = 5L, age = 0L) { n <- max(length(ff), length(fp), length(hv)); rp <- function(x) rep_len(as.integer(x), n)
  list(st = rp(st), age = rp(age), ff = rp(ff), fp = rp(fp), hv = rp(hv), tf = rp(tf), tp = rp(tp), th = rp(th), dr = rep.int(1L, n)) }
H0 <- list(fire = integer(0), pest = integer(0), light = integer(0), heavy = integer(0)); hit <- function(...) { x <- H0; a <- list(...); for (k in names(a)) x[[k]] <- a[[k]]; x }
cmp <- function(F, ...) { e <- list(...); all(vapply(names(e), function(k) identical(as.integer(F[[k]]), as.integer(e[[k]])), TRUE)) }
tests <- list(
  "pest on a clean stand: pest flag on, TSD 0" = cmp(lr_events(mkF(), hit(pest = 1L)), fp = 1, tp = 0, ff = 0, hv = 0),
  "pest again restarts the pest TSD (7 -> 0), nothing else changes" = cmp(lr_events(mkF(fp = 1, tp = 7, ff = 1, tf = 30, hv = 2, th = 12), hit(pest = 1L)), fp = 1, tp = 0, ff = 1, tf = 30, hv = 2, th = 12),
  "light harvest on a clean stand: harvest level 1, TSD 0" = cmp(lr_events(mkF(), hit(light = 1L)), hv = 1, th = 0),
  "light harvest is added to fire and pest (nothing cleared)" = cmp(lr_events(mkF(ff = 1, tf = 20, fp = 1, tp = 9), hit(light = 1L)), hv = 1, th = 0, ff = 1, tf = 20, fp = 1, tp = 9),
  "light harvest after heavy harvest: level 1, harvest TSD restarts" = cmp(lr_events(mkF(hv = 2, th = 40), hit(light = 1L)), hv = 1, th = 0),
  "heavy harvest after light harvest: level 2, harvest TSD restarts" = cmp(lr_events(mkF(hv = 1, th = 40), hit(heavy = 1L)), hv = 2, th = 0),
  "fire clears pest and harvest (older events), fire on with TSD 0" = cmp(lr_events(mkF(fp = 1, tp = 9, hv = 1, th = 3, ff = 1, tf = 50), hit(fire = 1L)), ff = 1, tf = 0, fp = 0, tp = 0, hv = 0, th = 0),
  "heavy harvest clears fire and pest, level 2 with TSD 0" = cmp(lr_events(mkF(ff = 1, tf = 50, fp = 1, tp = 9, hv = 1, th = 3), hit(heavy = 1L)), hv = 2, th = 0, ff = 0, tf = 0, fp = 0, tp = 0),
  "pest and fire in the same step: fire (later) clears the new pest" = cmp(lr_events(mkF(), hit(pest = 1L, fire = 1L)), ff = 1, tf = 0, fp = 0, tp = 0),
  "light harvest and fire in the same step: fire clears the harvest" = cmp(lr_events(mkF(), hit(light = 1L, fire = 1L)), ff = 1, hv = 0, th = 0),
  "fire and heavy harvest in the same step: heavy (last) clears the fire" = cmp(lr_events(mkF(), hit(fire = 1L, heavy = 1L)), hv = 2, ff = 0, tf = 0),
  "light and heavy harvest in the same step: heavy remains (level 2)" = cmp(lr_events(mkF(), hit(light = 1L, heavy = 1L)), hv = 2, th = 0),
  "pest, light, fire, heavy in the same step: only heavy harvest remains" = cmp(lr_events(mkF(), hit(pest = 1L, light = 1L, fire = 1L, heavy = 1L)), hv = 2, ff = 0, fp = 0),
  "an event on stand 2 does not touch stand 1 or 3 (vectors)" = cmp(lr_events(mkF(ff = c(1, 0, 1), tf = c(5, 0, 9), hv = c(0, 0, 1), th = c(0, 0, 2)), hit(heavy = 2L)), ff = c(1, 0, 1), hv = c(0, 2, 1), tf = c(5, 0, 9), th = c(0, 0, 2)))
for (nm in names(tests)) add("3", nm, as.numeric(!tests[[nm]]), 0, tests[[nm]])
# a step through lr_step with forced uniforms (rates 50: event probability 1 for Uev = 0, none for Uev = 1): no event (Uev = 1), forced move (U = 0, hazard > 0): flags and TSD carry over the move, TSD runs by 1, age resets; forced fire event
tabS <- lr_tables(m, 1L, lr_scn(rates = lr_zero_rates() + 50), 50); fir <- match("fir", S); stp <- function(F, Uev, U) lr_step(F, tabS, m, Uev, U, 1, LR_CAPS, FALSE)
F0 <- mkF(ff = c(1, 0, 0), tf = c(7, 0, 0), fp = c(0, 1, 0), tp = c(0, 4, 0), hv = c(0, 0, 2), th = c(0, 0, 33), st = fir, age = c(3, 10, 0))
r0 <- stp(F0, matrix(1, 3, 4), rep(0, 3))
add("3", "forced move (no event): all three stands move out of fir, age reset to 0, flags unchanged", as.numeric(!(all(r0$F$st != fir) && all(r0$F$age == 0L) && cmp(r0$F, ff = F0$ff, fp = F0$fp, hv = F0$hv))), 0, all(r0$F$st != fir) && all(r0$F$age == 0L) && cmp(r0$F, ff = F0$ff, fp = F0$fp, hv = F0$hv))
add("3", "TSD runs through the move: +1 step for each flagged kind, 0 where no flag", as.numeric(!cmp(r0$F, tf = c(8, 0, 0), tp = c(0, 5, 0), th = c(0, 0, 34))), 0, cmp(r0$F, tf = c(8, 0, 0), tp = c(0, 5, 0), th = c(0, 0, 34)))
add("3", "recorded stay length of the movers = age at the step + 1", as.numeric(!identical(as.integer(r0$len), c(4L, 11L, 1L))), 0, identical(as.integer(r0$len), c(4L, 11L, 1L)))
r1 <- stp(F0, cbind(fire = c(0, 1, 1), pest = 1, light = 1, heavy = c(0, 1, 0)), rep(1, 3))
add("3", "forced step without move: stand 1 (fire + heavy in the step): heavy harvest on, TSD 1 after the step; stand 3 heavy again: restarts (TSD 1)", as.numeric(!cmp(r1$F, st = rep(fir, 3), hv = c(2, 0, 2), ff = c(0, 0, 0), th = c(1, 0, 1), tf = c(0, 0, 0))), 0, cmp(r1$F, st = rep(fir, 3), hv = c(2, 0, 2), ff = c(0, 0, 0), th = c(1, 0, 1), tf = c(0, 0, 0)))
add("3", "forced step without move: age + 1 for every stand", as.numeric(!cmp(r1$F, age = c(4, 11, 1))), 0, cmp(r1$F, age = c(4, 11, 1)))

# ---- 4. hazards vs eta_of, cap expiry and hold ----------------------------------------------------------------------------------------------------------------------------------------------
set.seed(4); n4 <- 400; Fz <- mkF(ff = rbinom(n4, 1, .4), fp = rbinom(n4, 1, .4), hv = sample(0:2, n4, TRUE), tf = sample(0:150, n4, TRUE), tp = sample(0:120, n4, TRUE), th = sample(0:150, n4, TRUE), st = fir, age = sample(0:140, n4, TRUE))
Fz$tf[Fz$ff == 0] <- 0L; Fz$tp[Fz$fp == 0] <- 0L; Fz$th[Fz$hv == 0] <- 0L; Fz$tf[1:4] <- c(89, 90, 89, 90); Fz$ff[1:4] <- 1L; Fz$tp[5:8] <- c(49, 50, 49, 50); Fz$fp[5:8] <- 1L; Fz$hv[9:12] <- c(1, 1, 2, 2); Fz$th[9:12] <- c(49, 50, 89, 90)
for (zg in c(-1, 0, 1.5)) for (mode in c("expire", "hold", "nocap")) { caps <- if (mode == "nocap") c(fire = Inf, pest = Inf, light = Inf, heavy = Inf) else LR_CAPS; hold <- mode == "hold"; sc <- lr_scn(zg = zg, caps = caps, hold = hold)
  tb <- lr_tables(m, 1L, sc, 150); EF <- lr_effects(Fz, 1, caps, hold); dH <- lr_dH(tb, m, fir, Fz, EF, seq_len(n4), 1); worst <- 0
  tm <- function(t) (t + 0.5); cap_eff <- function(flag, t, cap) { x <- tm(t); if (hold) list(on = flag == 1, y = pmin(x, cap)) else list(on = flag == 1 & x <= cap, y = x) }
  cf <- cap_eff(Fz$ff, Fz$tf, caps[["fire"]]); cp <- cap_eff(Fz$fp, Fz$tp, caps[["pest"]]); ch <- cap_eff(as.integer(Fz$hv > 0), Fz$th, ifelse(Fz$hv == 2, caps[["heavy"]], caps[["light"]]))
  d <- data.frame(ff = as.numeric(cf$on), pf = as.numeric(cp$on), hl = as.numeric(ch$on & Fz$hv == 1), hh = as.numeric(ch$on & Fz$hv == 2), zs = 0, tsd_fire_y = cf$y, tsd_pest_y = cp$y, tsd_harv_y = ch$y)
  for (j in seq_along(m$EX$fir$lb)) { X <- m$PAR[[m$EX$fir$lb[j]]][1, ]; eta <- eta_of(X, d, zg, 0); al <- X[["alpha"]]; ref <- exp(eta) * (((Fz$age + 1)^al) - Fz$age^al); worst <- max(worst, max(abs(dH[[j]] / ref - 1))) }
  ident("4", sprintf("hazards of 400 constructed fir stands vs eta_of, GDD %.1f, %s (all %d exits; max relative difference)", zg, mode, length(dH)), worst, 1e-10) }
tbz <- lr_tables(m, 1L, lr_scn(), 150); F1 <- mkF(ff = 1, tf = 120, st = fir, age = 5); F0u <- mkF(st = fir, age = 5)
d_exp <- lr_dH(tbz, m, fir, F1, lr_effects(F1, 1, LR_CAPS, FALSE), 1L, 1); d_und <- lr_dH(tbz, m, fir, F0u, lr_effects(F0u, 1, LR_CAPS, FALSE), 1L, 1)
ident("4", "expired effect = undisturbed hazard: fire 120 y ago (cap 90), all exits equal the stand without flags", max(abs(unlist(d_exp) / unlist(d_und) - 1)), 1e-12)
F2 <- mkF(ff = 1, tf = 89, st = fir, age = 5); F3 <- mkF(ff = 1, tf = 90, st = fir, age = 5); a2 <- unlist(lr_dH(tbz, m, fir, F2, lr_effects(F2, 1, LR_CAPS, FALSE), 1L, 1)); a3 <- unlist(lr_dH(tbz, m, fir, F3, lr_effects(F3, 1, LR_CAPS, FALSE), 1L, 1))
add("4", "cap boundary: fire TSD 89.5 y at the step midpoint is still on (differs from undisturbed), 90.5 y is off (equals undisturbed)", as.numeric(!(max(abs(a2 / unlist(d_und) - 1)) > 1e-6 && max(abs(a3 / unlist(d_und) - 1)) < 1e-12)), 0, max(abs(a2 / unlist(d_und) - 1)) > 1e-6 && max(abs(a3 / unlist(d_und) - 1)) < 1e-12)

# ---- 5. cap expiry by simulation ----------------------------------------------------------------------------------------------------------------------------------------------------------------
r5 <- function(caps, hold, rates) lr_run(m, lr_scn(rates = rates, caps = caps, hold = hold), list(P = st_mix, ages = "zero"), n = 300, rows = 1:6, T = 100, snap = 10, win = c(0, 100), cores = CORES, block = 3, seed = SEED)
u0 <- r5(LR_CAPS, FALSE, lr_zero_rates()); ex0 <- r5(c(fire = 0, pest = 0, light = 0, heavy = 0), FALSE, lr_regime(RM, "observed") * 10); ho <- r5(c(fire = 0, pest = 0, light = 0, heavy = 0), TRUE, lr_regime(RM, "observed") * 10); un <- r5(LR_CAPS, FALSE, lr_regime(RM, "observed") * 10)
ident("5", "caps = 0 with events (rates x 10): composition, moves and stays identical to the undisturbed run with the same seed (effects expired at once)", max(abs(ex0$comp - u0$comp), abs(ex0$moves - u0$moves), abs(ex0$sumlen - u0$sumlen)), 0)
add("5", "same run: flags are on (flag_any > 0 at 100 y) although the effects are expired (eff_any = 0)", as.numeric(!(mean(ex0$flags[, 11, "flag_any"]) > 0 && max(ex0$flags[, , "eff_any"]) == 0)), 0, mean(ex0$flags[, 11, "flag_any"]) > 0 && max(ex0$flags[, , "eff_any"]) == 0)
add("5", "hold with caps = 0 changes the run (effects frozen at f(0) = 0, beta stays on); expiring does not: number of differing composition cells", sum(ho$comp != u0$comp), 0, sum(ho$comp != u0$comp) > 0 && sum(un$comp != u0$comp) > 0, note = "must be > 0")
add("5", "hold: effect counts equal flag counts (effect never expires)", max(abs(ho$flags[, , c("eff_fire", "eff_pest", "eff_light", "eff_heavy", "eff_any")] - ho$flags[, , c("flag_fire", "flag_pest", "flag_light", "flag_heavy", "flag_any")])), 0, all(ho$flags[, , c("eff_fire", "eff_pest", "eff_light", "eff_heavy", "eff_any")] == ho$flags[, , c("flag_fire", "flag_pest", "flag_light", "flag_heavy", "flag_any")]))

# ---- 7. ages ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
NA_ <- 2000000L; tb7 <- lr_tables(m, c(1L, 2L), lr_scn(), 10); set.seed(7)
for (o in c("fir", "sugar_maple")) { P1 <- rep(0, nS); P1[match(o, S)] <- 1; ini <- lr_init(tb7, m, NA_, P1, "stationary", 1); lb <- m$EX[[o]]$lb
  for (rw in 1:2) { ag <- ini$age[(rw - 1L) * NA_ + seq_len(NA_)]; al <- vapply(lb, function(x) tb7$P[[x]]$al[rw], 0); rr <- exp(vapply(lb, function(x) tb7$P[[x]]$a0[rw], 0)); am <- lr_age_mean(al, rr, 1)
    z <- (mean(ag) - am$mean_discrete) / (am$sd_discrete / sqrt(NA_)); tt <- tabulate(ag + 1L, length(am$cdf)); ks <- max(abs(cumsum(tt) / NA_ - am$cdf)); lab <- sprintf("%s, %s", o, if (rw == 1) "point estimate" else "draw 1")
    cells("7", data.table(state = o, row = rw, mean_sampled = mean(ag), mean_discrete = am$mean_discrete, mean_continuous = am$mean_continuous_steps, sd_discrete = am$sd_discrete, z = z, ks = ks))
    add("7", sprintf("sampled ages vs S(a) / m, %s: mean age %.2f (exact discrete %.2f, continuous %.2f y), |z|", lab, mean(ag), am$mean_discrete, am$mean_continuous_steps), abs(z), ZCRIT, abs(z) <= ZCRIT)
    add("7", sprintf("sampled ages vs S(a) / m, %s: max |empirical CDF - exact CDF| against 1.95 / sqrt(n)", lab), ks, 1.95 / sqrt(NA_), ks <= 1.95 / sqrt(NA_)) }
  ident("7", sprintf("initial states: all stands start in %s", o), max(abs(tabulate(ini$st, nS) / length(ini$st) - P1)), 0) }
Pm <- c(.1, .2, 0, .3, 0, 0, 0, .05, 0, 0, .25, .1, 0); ini <- lr_init(lr_tables(m, 1L, lr_scn(), 10), m, 1000L, Pm, "zero", 1); ident("7", "initial states: systematic sampling reproduces a mix to 1 / n", max(abs(tabulate(ini$st, nS) / 1000 - Pm)), 1e-3)

# ---- 8. analytic part ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------
an <- lr_analytic(m, 0, rows = 1:21, cores = CORES); Pa <- an$P; pa <- an$pi
ident("8", "rows of p sum to 1 after renormalisation (max abs difference)", max(abs(apply(Pa, c(1, 2), sum) - 1)), 1e-12)
add("8", "largest row deficit of p before renormalisation (1 - S(T), expected < 1e-8)", an$max_row_deficit, 1e-8, an$max_row_deficit < 1e-8)
ident("8", "nu P = nu (max abs residual over 21 rows)", an$max_residual, 1e-9); ident("8", "pi sums to 1", max(abs(rowSums(pa) - 1)), 1e-12)
fb <- max(vapply(1:21, function(r) max(abs(colSums((pa[r, ] / an$M[r, ]) * Pa[r, , ]) - pa[r, ] / an$M[r, ])), 0)); ident("8", "flow balance sum_i (pi_i / m_i) p_ij = pi_j / m_j (max abs difference)", fb, 1e-12)
mt <- fread(file.path(RUN_OUT_DIR, "analysis", "3_one_stay", "3_02_mean_time_by_state.csv")); ident("8", "m_i (point) equals the saved Step 2 table 3_02 (max abs difference, years)", max(abs(an$M[1, mt$origin] - mt$m_point)), 1e-6)
sh <- fread(file.path(RUN_OUT_DIR, "analysis", "3_one_stay", "3_04_share_by_transition.csv")); ident("8", "p_ij (point, before renormalisation up to 1e-8) equals the saved Step 2 table 3_04 (max abs difference)", max(abs(mapply(function(o, d, v) Pa[1, o, d] - v, sh$origin, sh$dest, sh$point))), 2e-8)
add("8", "tail-driven marking at GDD 0: any state's 97.5% limit of m_i above 1,000 y (rows 1-21 only; indicative)", as.numeric(an$tail_driven), 0, TRUE, FALSE, note = paste(round(an$m_quantiles["q975", ]), collapse = " "))
# two-state toy
toy <- function(al, r, rows = 3L) { lb <- c("regen->jack_pine", "jack_pine->regen"); PAR <- lapply(1:2, function(i) { X <- cbind(alpha = rep(al[i], rows), b0y = rep(log(r[i]), rows)); X }); names(PAR) <- lb
  EX <- setNames(lapply(ORDER, function(o) list(lb = character(0), to = integer(0))), ORDER); EX$regen <- list(lb = lb[1], to = 2L); EX$jack_pine <- list(lb = lb[2], to = 1L); list(PAR = PAR, EX = EX, modelled = lb, pooled = NULL, n_redrawn = NULL) }
et <- function(al, r) { k <- 0:1e6; sum(exp(-r * (k * 1)^al)) }; gam_m <- function(al, r) gamma(1 + 1 / al) * r^(-1 / al)
TOYS <- list(markov = list(al = c(1, 1), r = c(0.02, 0.05)), weibull = list(al = c(1.6, 0.7), r = c(0.0009, 0.04)))
for (tn in names(TOYS)) { tp <- TOYS[[tn]]; mt2 <- toy(tp$al, tp$r); EA <- et(tp$al[1], tp$r[1]); EB <- et(tp$al[2], tp$r[2]); pA <- EA / (EA + EB); pAc <- gam_m(tp$al[1], tp$r[1]) / (gam_m(tp$al[1], tp$r[1]) + gam_m(tp$al[2], tp$r[2]))
  ana <- lr_analytic(mt2, 0, cores = 1); ident("9", sprintf("toy %s: analytic pi (Step 2 functions) vs closed form Gamma(1 + 1 / alpha) r^(-1 / alpha) ratio (max abs difference)", tn), abs(ana$pi[1, "regen"] - pAc), 1e-8)
  Pst <- rep(0, nS); Pst[1:2] <- c(pA, 1 - pA); n9 <- as.integer(2 * N_PT); T9 <- 300; r9 <- lr_run(mt2, lr_scn(), list(P = Pst, ages = "stationary"), n = n9, rows = 1:3, T = T9, snap = 20, win = c(100, 300), cores = CORES, block = 1, seed = SEED)
  cA <- r9$comp[, "regen", ]; nA <- n9; zz <- vapply(seq_len(ncol(cA)), function(q) zone(sum(cA[, q]), 3 * n9 * pA, 3 * n9 * pA * (1 - pA)), 0)
  add("9", sprintf("toy %s, stationary start: share in A at every snapshot vs exact step-process value %.5f (continuous %.5f): max |z| over %d snapshots", tn, pA, pAc, length(zz)), max(abs(zz)), ZCRIT, max(abs(zz)) <= ZCRIT)
  nmv <- sum(r9$moves[, "regen", "jack_pine"]); exm <- 3 * n9 * 200 / (EA + EB); add("9", sprintf("toy %s: moves A -> B in the window vs stands x steps / (E[T_A] + E[T_B]) = %.0f", tn, exm), abs(zone(nmv, exm, exm)), ZCRIT, abs(zone(nmv, exm, exm)) <= ZCRIT)
  for (s in 1:2) { o <- c("regen", "jack_pine")[s]; ns <- sum(r9$nstay[, o]); ml <- sum(r9$sumlen[, o]) / ns; v <- (sum(r9$sumsq[, o]) / ns - ml^2) * ns / (ns - 1); Ex <- c(EA, EB)[s]
    add("9", sprintf("toy %s: mean completed stay in %s vs exact step-process mean %.4f y (continuous %.4f)", tn, o, Ex, gam_m(tp$al[s], tp$r[s])), abs((ml - Ex) / sqrt(v / ns)), ZCRIT, abs((ml - Ex) / sqrt(v / ns)) <= ZCRIT) }
  Pa0 <- rep(0, nS); Pa0[1] <- 1; n9b <- as.integer(ceiling(N_PT / 3)); r9b <- lr_run(mt2, lr_scn(), list(P = Pa0, ages = "zero"), n = n9b, rows = 1:3, T = 1500, snap = 500, win = c(1000, 1500), cores = CORES, block = 1, seed = SEED); zb <- zone(sum(r9b$comp[, "regen", 4]), 3 * n9b * pA, 3 * n9b * pA * (1 - pA))
  add("9", sprintf("toy %s: start all in A with age 0, share in A at 1,500 y vs exact %.5f: |z|", tn, pA), abs(zb), ZCRIT, abs(zb) <= ZCRIT)
  cells("9", data.table(toy = tn, pA_step_exact = pA, pA_continuous = pAc, ET_A = EA, ET_B = EB, mean_A_cont = gam_m(tp$al[1], tp$r[1]), mean_B_cont = gam_m(tp$al[2], tp$r[2]))) }

# ---- 10. undisturbed simulation at one GDD point vs analytic pi (point estimate) --------------------------------------------------------------------------------------------------------
a1 <- lr_analytic(m, 0, rows = 1L, cores = CORES); rep6 <- rep(1L, CORES); n6 <- ceiling(N_PT / CORES)
for (hh in c(1, if (STEP05 == 1L) 0.5)) { sc <- lr_scn(h = hh); r <- lr_run(m, sc, list(P = a1$pi[1, ], ages = "zero"), n = n6, rows = rep6, T = 2000, snap = 100, win = c(1000, 2000), cores = CORES, block = 1, seed = SEED)
  cat(sprintf("run h = %.1f: %.1f s, %.2f core-us per stand-step\n", hh, r$seconds, r$us_per_stand_step)); NN <- n6 * CORES; fin <- colSums(matrix(r$comp[, , dim(r$comp)[3]], nrow = length(rep6))); piA <- a1$pi[1, ]
  zc <- vapply(1:nS, function(i) zone(fin[i], NN * piA[i], NN * piA[i] * (1 - piA[i])), 0); ns <- colSums(r$nstay); ml <- colSums(r$sumlen) / ns; v <- (colSums(r$sumsq) / ns - ml^2) * ns / (ns - 1); zm <- (ml - a1$M[1, ]) / sqrt(v / ns)
  mv <- apply(r$moves, c(2, 3), sum); zp <- matrix(NA_real_, nS, nS); for (i in 1:nS) for (j in 1:nS) if (a1$P[1, i, j] > 0 && rowSums(mv)[i] > 0) zp[i, j] <- zone(mv[i, j], sum(mv[i, ]) * a1$P[1, i, j], sum(mv[i, ]) * a1$P[1, i, j] * (1 - a1$P[1, i, j]))
  d10 <- data.table(h = hh, state = ORDER, pi_analytic = piA, pi_sim = fin / NN, se = sqrt(piA * (1 - piA) / NN), z_pi = zc, m_analytic = a1$M[1, ], m_sim = ml, se_m = sqrt(v / ns), z_m = zm, n_stays = ns); cells("10", d10)
  cells("10", data.table(h = hh, from = rep(ORDER, nS), to = rep(ORDER, each = nS), p_analytic = as.vector(a1$P[1, , ]), p_sim = as.vector(mv / pmax(rowSums(mv), 1)), z_p = as.vector(zp)))
  print(d10[, .(state, pi_analytic = round(pi_analytic, 4), pi_sim = round(pi_sim, 4), z_pi = round(z_pi, 1), m_analytic = round(m_analytic, 1), m_sim = round(m_sim, 1), z_m = round(z_m, 1))])
  add("10", sprintf("undisturbed h = %.1f y, GDD 0, point estimate, %d stands, 1,000 y burn-in: max |z| of pi over the 13 states (REPORTED; row 7 pre-test)", hh, NN), max(abs(zc)), ZCRIT, max(abs(zc)) <= ZCRIT, FALSE, note = sprintf("max |diff| %.4f", max(abs(fin / NN - piA))))
  add("10", sprintf("undisturbed h = %.1f y: max |z| of mean completed stay m_i over the 13 states (REPORTED)", hh), max(abs(zm)), ZCRIT, max(abs(zm)) <= ZCRIT, FALSE, note = sprintf("max |diff| %.2f y", max(abs(ml - a1$M[1, ]))))
  add("10", sprintf("undisturbed h = %.1f y: max |z| of move shares p_ij over the cells (REPORTED)", hh), max(abs(zp), na.rm = TRUE), ZCRIT, max(abs(zp), na.rm = TRUE) <= ZCRIT, FALSE) }

SM <- rbindlist(SUMM); fwrite(SM, file.path(OUT, "5_00_engine_checks_summary.csv")); fwrite(rbindlist(CELLS, fill = TRUE), file.path(OUT, "5_00_engine_checks_cells.csv"))
cat(sprintf("\n%d checks, %d pass, %d differ (reported only: %d), %d FAIL\n", nrow(SM), sum(SM$pass), sum(!SM$pass), sum(!SM$pass & !SM$stops), sum(!SM$pass & SM$stops)))
if (any(!SM$pass & SM$stops)) { print(SM[!pass & stops]); stop("engine checks failed") }
