# ==============================================================================
# engine_long.R -- Chapter 2 analysis, Step 4 (the long run) engine. Sourced, not run. Sources engine.R (Lukas, 23 Nov: written in a separate file while the
# Step 3 simulations run; merged into engine.R later). Plan: "Step 4 design" (1)-(12).
#   1. event rates (design (7)) and regime rate tables (design (6)):      event_rates(), lr_regime()
#   2. analytic undisturbed steady state (design (1), (10)):              lr_analytic()
#   3. regime simulator (design (2)-(4), (8), (9), (11), (12)):           lr_scn(), lr_run() (core: lr_tables, lr_init, lr_step, lr_events, lr_effects)
# Simulator, in short: individual stands, step h (1 y), at most one move per stand per step. Each step: (a) an event draw per stand and kind from the rate of the stand's current state,
# probability 1 - exp(-rate h), applied in the order pest, light harvest, fire, heavy harvest with the data-build rules (fire and heavy harvest end all older events; pest and light harvest
# are added; a new event of the same kind restarts its TSD; light and heavy harvest share one harvest flag holding the level of the latest; flags and TSD run through moves);
# (b) the exit draw as Step 3 (leave with probability 1 - exp(-dH), exit j with probability dH_j / dH; exact Weibull increments with time in state in years; the disturbance part of the
# linear predictor at the step midpoint, TSD = (steps since the event + 0.5) h). Time in state resets at a move; the move is placed at the end of its step (as Step 3).
# The disturbance effect of a kind (beta + GDD x disturbance term + TSD term, i.e. all three) expires (hazard ratio 1) once TSD passes its cap (fire and heavy harvest 90 y, pest and light
# harvest 50 y; for harvest the cap of the level of the latest harvest); hold = TRUE keeps the effect at its value at the cap instead. The flag itself stays on (it only matters for the
# clearing rules and the flag counts). Event uniforms are always drawn (4 per stand and step) so that runs with different rates / caps with the same seed share the exit uniforms.
# Records (nothing per stand that grows with run length): composition per state at snapshot times; flag counts per snapshot; over a window: completed stays per state (number, sum and sum of
# squares of length), moves i -> j, stand-years at risk per state, events per state and kind.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R"))
LK <- c("fire", "pest", "light", "heavy")                       # columns of the rate matrices
LK_ORDER <- c("pest", "light", "fire", "heavy")                 # order of events within one step (R1.8 A)
LR_TERMS <- list(fire = DIST_TERMS$fire, pest = DIST_TERMS$pest, light = DIST_TERMS$harv_light, heavy = DIST_TERMS$harv_heavy)
LR_CAPS <- c(fire = 90, pest = 50, light = 50, heavy = 90)      # design (9), provisional
LR_REGIMES <- c("undisturbed", "observed", "fire_pest", "harvest", "heavy_to_light")
LR_FLAGS <- c("flag_fire", "flag_pest", "flag_light", "flag_heavy", "flag_any", "eff_fire", "eff_pest", "eff_light", "eff_heavy", "eff_any")
LR_DIR <- file.path(RUN_OUT_DIR, "analysis", "5_long_run")

# ---- 1. event rates -------------------------------------------------------------------------------------------------------------------------------------------------------------
# New events as in Data row 0_03 (R/analysis/0_03_disturbance_regime.R, logic copied): an event of the event table (not dropped) that starts at the end visit of an interval after the plot's first visit,
# whose flag is active at that end visit (a new event superseded in the same interval has no flag and is not counted). Per kind: fire, pest, light harvest (level 1), heavy harvest (level 2);
# at most one per kind and interval. Rate = new events / years at risk (interval length year_end - year_start) by state at interval start. Stops unless the totals equal 0_03_flag_shares.csv.
event_rates <- function(write = TRUE, out = file.path(LR_DIR, "rates")) {
  iv <- as.data.table(readRDS(file.path(TABLE_DIR, "visit_intervals.rds")))
  ev <- as.data.table(readRDS(file.path(BUILD_DIR, "disturbance_events.rds"))$events)[dropped == FALSE & id_pe %in% iv$id_pe]
  ev[, kind := fcase(type == "harv" & level == 1, "light", type == "harv" & level == 2, "heavy", type == "fire", "fire", type == "pest", "pest")]; stopifnot(!anyNA(ev$kind))
  fv <- iv[, .(first_visit = min(visit_start)), by = id_pe]; ev <- fv[ev, on = "id_pe"]
  ev[, matched := paste(id_pe, start_no_mes) %in% paste(iv$id_pe, iv$visit_end)]
  EVN <- ev[start_no_mes > first_visit & matched]                 # 0_03: not before / at the first visit, an interval ends at that visit
  flag <- list(fire = iv$fire == 1L, pest = iv$pest == 1L, light = iv$harv == 1L, heavy = iv$harv == 2L)
  iv[, len := year_end - year_start]; stopifnot(all(iv$len > 0))
  tot <- list(); R <- rbindlist(lapply(LK, function(k) {
    nn <- EVN[kind == k, .N, by = .(id_pe, visit_end = start_no_mes)]; x <- nn[iv[, .(id_pe, visit_end)], on = c("id_pe", "visit_end")]$N; x[is.na(x)] <- 0L
    iv[, .new := flag[[k]] & x > 0L]; tot[[k]] <<- iv[, sum(.new)]
    iv[, .(kind = k, n_new = sum(.new), years = sum(len), n_intervals = .N), by = .(state = state_start)] }))
  R[, rate := n_new / years]; R <- R[order(match(kind, LK), match(state, ORDER))]
  fs <- fread(file.path(RUN_OUT_DIR, "analysis", "0_data", "0_03_flag_shares.csv"))[group_type == "all" & split_type == "total"]
  chk <- vapply(LK, function(k) { kk <- c(fire = "fire", pest = "pest", light = "light harvest", heavy = "heavy harvest")[[k]]; fs[kind == kk, n_new] }, 0L)
  if (!all(unlist(tot) == chk)) stop(sprintf("event_rates: new-event totals %s differ from 0_03_flag_shares.csv (%s)", paste(unlist(tot), collapse = "/"), paste(chk, collapse = "/")))
  mat <- matrix(0, nS, 4, dimnames = list(ORDER, LK)); for (k in LK) mat[R[kind == k, state], k] <- R[kind == k, rate]
  stopifnot(all(is.finite(mat)), sum(R[kind == "fire", years]) == sum(iv$len))
  if (write) { dir.create(out, recursive = TRUE, showWarnings = FALSE); fwrite(R, file.path(out, "5_00_event_rates.csv"))
    fwrite(rbindlist(lapply(LR_REGIMES, function(g) data.table(regime = g, state = ORDER, as.data.table(lr_regime(mat, g))))), file.path(out, "5_00_regime_rates.csv")) }
  list(table = R, mat = mat, totals = unlist(tot)) }
# regime rate tables (design (6)): 13 x 4 matrices from the observed table. heavy_to_light: every heavy harvest replaced by a light one.
lr_regime <- function(mat, regime = LR_REGIMES) { regime <- match.arg(regime); r <- mat
  switch(regime, undisturbed = { r[] <- 0 }, observed = NULL, fire_pest = { r[, c("light", "heavy")] <- 0 }, harvest = { r[, c("fire", "pest")] <- 0 },
         heavy_to_light = { r[, "light"] <- mat[, "light"] + mat[, "heavy"]; r[, "heavy"] <- 0 }); r }

# ---- 2. analytic undisturbed steady state ------------------------------------------------------------------------------------------------------------------------------------------
lr_submodel <- function(m, rows) { m$PAR <- lapply(m$PAR, function(X) X[rows, , drop = FALSE]); m }
# per parameter row (row 1 = point estimate) at GDD / CMI / soil z: p_ij (embedded chain, Step 2 `share_one`, from entry, covariates constant, undisturbed) with the rows renormalised (R1.7), m_i (Step 2
# `mean_time_draws`), nu from nu P = nu (unique: all 13 states communicate), pi_i = nu_i m_i / sum nu m. Marked tail-driven: any state's 97.5% limit of m_i over the draws (rows 2..) above tail_len (1,000 y);
# per-draw values and the 2.5 / 50 / 97.5% quantiles are returned so that the row can apply another rule. States without exits (only in toy models) get p = 0, m = 0, pi = 0.
lr_analytic <- function(m, zg = 0, zc = 0, zs = 0, rows = NULL, cores = max(1L, min(parallel::detectCores() - 1L, 6L)), tail_len = 1000) {
  if (!is.null(rows)) m <- lr_submodel(m, rows); ms <- scenario_model(m, zg, zc, zs); nd <- nrow(ms$PAR[[1]])
  act <- ORDER[vapply(ORDER, function(o) length(ms$EX[[o]]$lb) > 0L, TRUE)]; P <- array(0, c(nd, nS, nS), dimnames = list(NULL, ORDER, ORDER)); M <- matrix(0, nd, nS, dimnames = list(NULL, ORDER))
  if (length(act) == nS) SH <- share_draws(ms, cores = cores) else {
    SH <- list(P = lapply(setNames(act, act), function(o) { pr <- pars_of(ms, o, seq_len(nd)); do.call(rbind, lapply(seq_len(nd), function(i) share_one(pr$A[i, ], pr$R[i, ])$p)) })) }
  mf <- parallel::mclapply(setNames(act, act), function(o) mean_time_draws(ms, o), mc.cores = max(1L, min(cores, length(act))))
  for (o in act) { to <- ms$EX[[o]]$to; P[, o, to] <- SH$P[[o]]; M[, o] <- mf[[o]]$m }
  deficit <- 1 - apply(P, c(1, 2), sum)[, act, drop = FALSE]; for (o in act) P[, o, ] <- P[, o, ] / rowSums(P[, o, , drop = FALSE])
  nu <- pi <- matrix(0, nd, nS, dimnames = list(NULL, ORDER)); ia <- match(act, ORDER); na <- length(ia); res <- numeric(nd)
  for (r in seq_len(nd)) { Pa <- matrix(P[r, ia, ia], na, na); A <- t(Pa) - diag(na); A[na, ] <- 1; v <- solve(A, c(rep(0, na - 1L), 1)); res[r] <- max(abs(v %*% Pa - v)); nu[r, ia] <- v
    w <- v * M[r, ia]; pi[r, ia] <- w / sum(w) }
  stopifnot(all(nu[, ia] > 0), max(res) < 1e-9)
  mq <- apply(if (nd > 1L) M[-1, , drop = FALSE] else M, 2, quantile, c(0.025, 0.5, 0.975)); dimnames(mq) <- list(c("q025", "q50", "q975"), ORDER)
  list(P = P, M = M, nu = nu, pi = pi, zg = zg, tail_driven = any(mq["q975", act] > tail_len), tail_driven_lo = any(mq["q025", act] > tail_len), tail_draws = rowSums(M[, act, drop = FALSE] > tail_len) > 0,
       m_quantiles = mq, tail_len = tail_len, max_row_deficit = max(abs(deficit)), max_residual = max(res), T_share = if (!is.null(SH$T)) SH$T else NULL) }

# ---- 3. regime simulator ---------------------------------------------------------------------------------------------------------------------------------------------------------------
lr_zero_rates <- function() matrix(0, nS, 4, dimnames = list(ORDER, LK))
lr_scn <- function(zg = 0, zc = 0, zs = 0, rates = lr_zero_rates(), caps = LR_CAPS, hold = FALSE, h = 1, gam = 1) {
  stopifnot(is.matrix(rates), identical(dim(rates), c(nS, 4L)), identical(colnames(rates), LK), all(rates >= 0), identical(names(caps), LK), is.logical(hold), h > 0)
  list(zg = zg, zc = zc, zs = zs, rates = rates[ORDER, LK], caps = caps, hold = hold, h = h, gam = gam) }

# parameter tables of one block of parameter rows: per exit (route label) a0 = b0y + climate part (constant), al = alpha, W = Weibull increment ((a + 1) h)^alpha - (a h)^alpha for time in state a = 0 .. TS - 1 steps (B x TS),
# bt / ct per kind = beta + gam x GDD-term x zg and TSD coefficient (NULL where the route has no term for that kind: it keeps its undisturbed rate, as Steps 2-3). pev = event probability per step (13 x 4).
lr_tables <- function(m, rows, scn, T) {
  h <- scn$h; nst <- as.integer(round(T / h)); stopifnot(abs(nst * h - T) < 1e-9); TS <- nst + 1L; B <- length(rows); kk <- 0:(TS - 1L); P <- list()
  smax <- vapply(LK, function(k) as.integer(min(nst, floor(scn$caps[[k]] / h - 0.5 + 1e-9))), 1L); stopifnot(all(smax >= -1L))   # largest TSD (steps) whose midpoint is within the cap; the table is capped at the run length
  for (lb in unlist(lapply(ORDER, function(o) m$EX[[o]]$lb))) { X <- m$PAR[[lb]][rows, , drop = FALSE]
    a0 <- X[, "b0y"] + gcol(X, "z_gdd_3") * scn$zg + gcol(X, "z_cmi_gs") * scn$zc + gcol(X, "z_soil_pc1") * scn$zs; al <- X[, "alpha"]
    W <- outer(al, (kk + 1) * h, function(a, t) t^a) - outer(al, kk * h, function(a, t) t^a)
    bt <- ct <- eff <- list(); for (k in LK) { tm <- LR_TERMS[[k]]; if (tm[1] %in% colnames(X)) { bt[[k]] <- X[, tm[1]] + scn$gam * gcol(X, tm[2]) * scn$zg; ct[[k]] <- gcol(X, tm[3])
        # lookup of the kind's whole effect (beta + GDD x disturbance + TSD term) by TSD in steps s = 0 .. smax (taken at the step midpoint (s + 0.5) h) plus a zero column smax + 1 (flag off / expired)
        # columns: 0 .. smax = midpoint effect; smax + 1 = frozen effect (hold: f at the cap); smax + 2 = zero (flag off / expired)
        sk <- smax[[k]]; eff[[k]] <- cbind(outer(bt[[k]], rep(1, sk + 1L)) + outer(ct[[k]], f_tsd((seq_len(sk + 1L) - 0.5) * h)), bt[[k]] + ct[[k]] * f_tsd(min(scn$caps[[k]], (sk + 1) * h)), 0) } }
    P[[lb]] <- list(a0 = a0, al = al, W = W, bt = bt, ct = ct, eff = eff) }
  list(P = P, B = B, TS = TS, nst = nst, pev = -expm1(-scn$rates * h), smax = smax) }
lr_w <- function(Pl, dk, ak, B, TS, h) { w <- Pl$W[dk + B * pmin(ak, TS - 1L)]; o <- which(ak >= TS); if (length(o)) w[o] <- ((ak[o] + 1) * h)^Pl$al[dk[o]] - (ak[o] * h)^Pl$al[dk[o]]; w }

# long-run age distribution of the time in state (undisturbed, the scenario's climate): P(age = k steps) proportional to S(k h) (the discrete process: the stand is in the state at grid times s, ..., s + T - 1
# with P(T > k) = S(k h)). Sampled by inverse CDF on a grid doubled until S < 1e-12. exact = the discrete mean age sum k S(k) / sum S(k) and the continuous one int a S(a) da / m (analytic values for the check).
lr_age_grid <- function(al, r, h, cap = 5e6) { K <- 1024L; repeat { Sv <- exp(-as.vector(outer((0:(K - 1L)) * h, al, "^") %*% r)); if (Sv[K] < 1e-12) break; if (K >= cap) stop("lr_age_grid: S still above 1e-12 at ", K, " steps"); K <- K * 2L }; Sv }
lr_age_sample <- function(Sv, c) { cum <- cumsum(Sv); findInterval(runif(c) * cum[length(cum)], c(0, cum[-length(cum)])) - 1L }
lr_age_mean <- function(al, r, h) { Sv <- lr_age_grid(al, r, h); k <- seq_along(Sv) - 1L
  list(mean_discrete = sum(k * Sv) / sum(Sv), sd_discrete = sqrt(sum(k^2 * Sv) / sum(Sv) - (sum(k * Sv) / sum(Sv))^2), cdf = cumsum(Sv) / sum(Sv),
       mean_continuous_steps = { m0 <- stats::integrate(function(t) exp(-as.vector(outer(t, al, "^") %*% r)), 0, Inf, rel.tol = 1e-10, subdivisions = 2000L)$value
         stats::integrate(function(t) t * exp(-as.vector(outer(t, al, "^") %*% r)), 0, Inf, rel.tol = 1e-10, subdivisions = 2000L)$value / m0 / h }) }

# initial states and ages of the n stands of each of the B rows. P: B x 13 mix (or a vector for all rows). Systematic sampling of the states (random offset). ages = "zero": time in state 0 (design (11));
# "stationary": each stand's age drawn from its state's long-run age distribution S(a) / m (design (12), convergence runs).
lr_init <- function(tab, m, n, P, ages = c("zero", "stationary"), h) { ages <- match.arg(ages); B <- tab$B; N <- B * n; if (is.vector(P)) P <- matrix(P, B, nS, byrow = TRUE); stopifnot(dim(P) == c(B, nS), all(P >= 0))
  st <- integer(N); age <- integer(N)
  for (r in seq_len(B)) { cm <- cumsum(P[r, ]) / sum(P[r, ]); idx <- (r - 1L) * n + seq_len(n); st[idx] <- 1L + findInterval((runif(1) + 0:(n - 1L)) / n, cm[-nS])
    if (ages == "stationary") for (k in which(tabulate(st[idx], nS) > 0L)) { lbs <- m$EX[[S[k]]]$lb; if (!length(lbs)) next; ids <- idx[st[idx] == k]
      Sv <- lr_age_grid(vapply(lbs, function(lb) tab$P[[lb]]$al[r], 0), exp(vapply(lbs, function(lb) tab$P[[lb]]$a0[r], 0)), h); age[ids] <- lr_age_sample(Sv, length(ids)) } }
  list(st = st, age = age) }

# state of the stands: list st, age (steps), ff, fp (flags 0/1), hv (harvest flag 0 / 1 light / 2 heavy), tf, tp, th (steps since the latest event of fire / pest / harvest; 0 where the flag is off), dr (row of each stand).
# lr_events: data-build rules for event indices hit$pest / $light / $fire / $heavy (stand indices), applied in this order.
lr_events <- function(F, hit) {
  F$fp[hit$pest] <- 1L; F$tp[hit$pest] <- 0L
  F$hv[hit$light] <- 1L; F$th[hit$light] <- 0L
  i <- hit$fire; F$ff[i] <- 1L; F$tf[i] <- 0L; F$fp[i] <- 0L; F$tp[i] <- 0L; F$hv[i] <- 0L; F$th[i] <- 0L
  i <- hit$heavy; F$hv[i] <- 2L; F$th[i] <- 0L; F$ff[i] <- 0L; F$tf[i] <- 0L; F$fp[i] <- 0L; F$tp[i] <- 0L
  F }
# column of the effect lookup of each kind for every stand (NULL if no stand has the flag): the stand's TSD in steps (flag on and TSD <= smax), beyond smax the frozen column smax + 1 (hold) or the zero column smax + 2
# (flag off or effect expired). The kind's effect on an exit is then one lookup, eff[[kind]][row + B x column], beta + GDD x disturbance + TSD term at the step midpoint.
lr_effects <- function(F, tab, hold) {
  one <- function(flag, t, sm) { if (!any(flag)) return(NULL); ifelse(flag, if (hold) ifelse(t <= sm, t, sm + 1L) else ifelse(t <= sm, t, sm + 2L), sm + 2L) }
  sm <- tab$smax; list(fire = one(F$ff == 1L, F$tf, sm[["fire"]]), pest = one(F$fp == 1L, F$tp, sm[["pest"]]), light = one(F$hv == 1L, F$th, sm[["light"]]), heavy = one(F$hv == 2L, F$th, sm[["heavy"]])) }
# exit hazards (cumulative-hazard increments of the step) of the stands idx, all in state k
lr_dH <- function(tab, m, k, F, EF, idx, h) { dk <- F$dr[idx]; ak <- F$age[idx]
  lapply(m$EX[[S[k]]]$lb, function(lb) { Pl <- tab$P[[lb]]; eta <- Pl$a0[dk]
    for (kd in LK) { e <- EF[[kd]]; if (!is.null(e) && !is.null(Pl$eff[[kd]])) eta <- eta + Pl$eff[[kd]][dk + tab$B * e[idx]] }
    exp(eta) * lr_w(Pl, dk, ak, tab$B, tab$TS, h) }) }
# one step. Uev: N x 4 uniforms (columns LK), U: N uniforms for the exit draw. Returns F (after the step), the event hits, the moved stands (mi, from, to, len = stay length in steps) and the states / ages at the step start.
lr_step <- function(F, tab, m, Uev, U, h, hold) {
  N <- length(F$st); st0 <- F$st; age0 <- F$age
  hit <- lapply(setNames(LK, LK), function(k) which(Uev[, match(k, LK)] < tab$pev[st0, k]))
  F <- lr_events(F, hit); EF <- lr_effects(F, tab, hold)
  st_new <- F$st; mi <- integer(0); mto <- integer(0)
  for (k in which(tabulate(st0, nS) > 0L)) { ex <- m$EX[[S[k]]]; K <- length(ex$lb); if (!K) next
    idx <- which(st0 == k); dH <- lr_dH(tab, m, k, F, EF, idx, h); tot <- Reduce(`+`, dH); pl <- -expm1(-tot); u <- U[idx]; lv <- which(u < pl); if (!length(lv)) next
    ids <- idx[lv]; v <- u[lv] / pl[lv] * tot[lv]; slot <- rep.int(1L, length(lv))
    if (K > 1L) { cum <- dH[[1]][lv]; for (e in 2:K) { slot <- slot + (v >= cum); if (e < K) cum <- cum + dH[[e]][lv] } }
    slot <- pmin(slot, K); st_new[ids] <- ex$to[slot]; mi <- c(mi, ids); mto <- c(mto, ex$to[slot]) }
  F$age <- F$age + 1L; F$age[mi] <- 0L; F$st <- st_new
  F$tf <- F$tf + F$ff; F$tp <- F$tp + F$fp; F$th <- F$th + as.integer(F$hv > 0L)
  list(F = F, hit = hit, mi = mi, from = st0[mi], to = mto, len = age0[mi] + 1L, st0 = st0) }
lr_flagcounts <- function(F, B, h, caps, hold) {
  on <- list(fire = F$ff == 1L, pest = F$fp == 1L, light = F$hv == 1L, heavy = F$hv == 2L); tsd <- list(fire = F$tf, pest = F$tp, light = F$th, heavy = F$th)
  ac <- lapply(setNames(LK, LK), function(k) on[[k]] & (hold | (tsd[[k]] + 0.5) * h <= caps[[k]] + 1e-9)); tb <- function(x) tabulate(F$dr[which(x)], B)
  cbind(flag_fire = tb(on$fire), flag_pest = tb(on$pest), flag_light = tb(on$light), flag_heavy = tb(on$heavy), flag_any = tb(on$fire | on$pest | on$light | on$heavy),
        eff_fire = tb(ac$fire), eff_pest = tb(ac$pest), eff_light = tb(ac$light), eff_heavy = tb(ac$heavy), eff_any = tb(ac$fire | ac$pest | ac$light | ac$heavy)) }

# one block of B parameter rows, n stands each. win = c(from, to) years: records over steps ending in (from, to]. Returns counts (integers) per row; divide by n for shares.
lr_block <- function(m, rows, scn, n, T, snap, win, start, seed, keep_final = FALSE) {
  h <- scn$h; tab <- lr_tables(m, rows, scn, T); B <- tab$B; nst <- tab$nst; N <- B * n; set.seed(seed)
  ini <- lr_init(tab, m, n, start$P, start$ages, h); dr <- rep.int(seq_len(B), rep.int(n, B))
  F <- list(st = ini$st, age = ini$age, ff = integer(N), fp = integer(N), hv = integer(N), tf = integer(N), tp = integer(N), th = integer(N), dr = dr)
  ss <- as.integer(round(snap / h)); stopifnot(abs(ss * h - snap) < 1e-9, nst %% ss == 0L); nsn <- nst %/% ss + 1L
  comp <- array(0L, c(B, nS, nsn)); flags <- array(0L, c(B, nsn, length(LR_FLAGS)))
  comp[, , 1] <- matrix(tabulate(dr + B * (F$st - 1L), B * nS), B, nS); flags[, 1, ] <- lr_flagcounts(F, B, h, scn$caps, scn$hold)
  moves <- array(0L, c(B, nS, nS)); nstay <- matrix(0L, B, nS); sumlen <- sumsq <- expo <- matrix(0, B, nS); evn <- array(0L, c(B, nS, 4))
  for (t in seq_len(nst)) {
    Uev <- matrix(runif(4L * N), N, 4L); U <- runif(N); inw <- t * h > win[1] + 1e-9 && t * h <= win[2] + 1e-9
    if (inw) expo <- expo + matrix(tabulate(dr + B * (F$st - 1L), B * nS), B, nS) * h
    r <- lr_step(F, tab, m, Uev, U, h, scn$hold); F <- r$F
    if (inw) {
      for (kd in seq_along(LK)) { i <- r$hit[[LK[kd]]]; if (length(i)) evn[, , kd] <- evn[, , kd] + matrix(tabulate(dr[i] + B * (r$st0[i] - 1L), B * nS), B, nS) }
      if (length(r$mi)) { d <- dr[r$mi]; moves <- moves + array(tabulate(d + B * (r$from - 1L) + B * nS * (r$to - 1L), B * nS * nS), c(B, nS, nS)); key <- d + B * (r$from - 1L); L <- r$len * h
        nstay <- nstay + matrix(tabulate(key, B * nS), B, nS); a <- rowsum(L, key, reorder = FALSE); ks <- as.integer(rownames(a)); sumlen[ks] <- sumlen[ks] + a[, 1]
        a <- rowsum(L^2, key, reorder = FALSE); sumsq[ks] <- sumsq[ks] + a[, 1] } }
    if (t %% ss == 0L) { q <- t %/% ss + 1L; comp[, , q] <- matrix(tabulate(dr + B * (F$st - 1L), B * nS), B, nS); flags[, q, ] <- lr_flagcounts(F, B, h, scn$caps, scn$hold) } }
  out <- list(comp = comp, flags = flags, moves = moves, nstay = nstay, sumlen = sumlen, sumsq = sumsq, expo = expo, evn = evn)
  if (keep_final) out$final <- F; out }
lr_cat <- function(x) { if (is.null(dim(x[[1]]))) return(unlist(x)); d <- dim(x[[1]]); Bt <- sum(vapply(x, function(a) dim(a)[1], 0L))
  array(do.call(rbind, lapply(x, function(a) matrix(a, nrow = dim(a)[1]))), c(Bt, d[-1])) }

# Run: m = load_model() output; scn = lr_scn(); n stands per parameter row; rows = parameter rows (1 = point estimate); T run length (y); snap snapshot spacing (y, snapshots at 0, snap, ..., T);
# win = c(from, to) window in years (default the last 500 y or the last half of the run); start = list(P = mix (vector of 13, or matrix rows x 13, in the order of `rows`), ages = "zero" | "stationary").
lr_run <- function(m, scn, start, n = 1000L, rows = NULL, T = 2000, snap = 10, win = NULL, seed = 20261118L, block = 25L, cores = max(1L, min(parallel::detectCores() - 1L, 6L)), keep_final = FALSE) {
  t0 <- Sys.time(); if (is.null(rows)) rows <- seq_len(nrow(m$PAR[[1]])); if (is.null(win)) win <- c(max(0, T - 500), T); ch <- split(seq_along(rows), ceiling(seq_along(rows) / block))
  Pm <- start$P; if (is.matrix(Pm)) stopifnot(nrow(Pm) == length(rows))
  task <- function(b) try({ ii <- ch[[b]]; st <- list(P = if (is.matrix(Pm)) Pm[ii, , drop = FALSE] else Pm, ages = if (is.null(start$ages)) "zero" else start$ages)
    lr_block(m, rows[ii], scn, n, T, snap, win, st, as.integer((seed + 7919 * b) %% 2147483647), keep_final) }, silent = TRUE)
  R1 <- parallel::mclapply(seq_along(ch), task, mc.cores = max(1L, min(cores, length(ch))), mc.preschedule = FALSE)
  bad <- vapply(R1, function(x) inherits(x, "try-error") || !is.list(x), TRUE); if (any(bad)) stop("lr_run: block failed: ", R1[bad][[1]])
  res <- setNames(lapply(setdiff(names(R1[[1]]), "final"), function(f) lr_cat(lapply(R1, `[[`, f))), setdiff(names(R1[[1]]), "final"))
  dimnames(res$comp) <- list(NULL, ORDER, NULL); dimnames(res$flags) <- list(NULL, NULL, LR_FLAGS); dimnames(res$moves) <- list(NULL, ORDER, ORDER); dimnames(res$evn) <- list(NULL, ORDER, LK)
  for (f in c("nstay", "sumlen", "sumsq", "expo")) colnames(res[[f]]) <- ORDER
  if (keep_final) res$final <- lapply(R1, `[[`, "final")
  nst <- as.integer(round(T / scn$h)); secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  c(res, list(times = seq(0, T, by = snap), n = n, rows = rows, settings = list(T = T, snap = snap, win = win, h = scn$h, seed = seed, block = block, ages = start$ages, scn = scn),
       seconds = secs, cores = min(cores, length(ch)), us_per_stand_step = secs * min(cores, length(ch)) / (length(rows) * n * nst) * 1e6)) }

# ---- 6. Step 4 rows: reading the saved runs (5_00_simulate.R) ---------------------------------------------------------------------------------------------------------------------------------------
# Used by the row scripts 5_01 - 5_07 (they only read; no simulation).
L5_SIM <- file.path(LR_DIR, "sim"); L5_WIN <- 200; L5_ND <- 2000L
l5_file <- function(set, regime, unit) file.path(L5_SIM, sprintf("sim_%s_%s_%s.rds", set, regime, unit))
l5_read <- function(set, regime, unit) readRDS(l5_file(set, regime, unit))
# composition (draws x 13, row 1 = point estimate): mean of the snapshots in the last `w` y (times > T - w), as shares of the n stands
l5_pi <- function(res, w = L5_WIN) { k <- which(res$times > max(res$times) - w); apply(res$comp[, , k, drop = FALSE], c(1, 2), mean) / res$n }
# point, median and 2.5 / 97.5 percentiles over the 2,000 draws (rows 2 ...) of a vector with the point estimate first
l5_qs <- function(x) { y <- x[-1]; c(point = x[1], median = unname(median(y, na.rm = TRUE)), lo = unname(quantile(y, .025, na.rm = TRUE, names = FALSE)), hi = unname(quantile(y, .975, na.rm = TRUE, names = FALSE))) }
# groups: lists of states from R/00_groups.R (thermal; tolerance with regen and other_temperate as their own columns, as Step 3)
l5_groups <- function() { e <- new.env(); sys.source(file.path(here::here("R", "00_groups.R")), e)
  th <- split(names(e$GRP), e$GRP)[c("boreal", "pioneer", "temperate", "regen")]
  tl <- c(split(names(e$TOL_GROUP)[!is.na(e$TOL_GROUP)], e$TOL_GROUP[!is.na(e$TOL_GROUP)])[c("intolerant", "intermediate", "tolerant", "regen")], list(other_temperate = "other_temperate"))
  list(thermal = th, tolerance = tl) }
# draws x 13 matrix -> draws x groups (sum over the group's states)
l5_gsum <- function(M, G) vapply(G, function(s) rowSums(M[, s, drop = FALSE]), numeric(nrow(M)))
# total variation distance between two composition vectors (or matrices, rows = draws)
l5_tv <- function(a, b) 0.5 * rowSums(abs(a - b))
# expected total variation distance of a multinomial sample of n draws from p to p (normal approximation of E|x|): 0.5 sum_i sqrt(2 p_i (1 - p_i) / (pi n)); p: vector or draws x 13 matrix
l5_floor <- function(p, n) { p <- if (is.matrix(p)) p else matrix(p, 1); 0.5 * rowSums(sqrt(2 * p * (1 - p) / (pi * n))) }
l5_units <- function() { u <- fread(file.path(L5_SIM, "sim_steady_manifest.csv")); unique(u[, .(unit, zg)])[order(zg)] }
# analytic undisturbed values of the steady set (saved in the undisturbed files): pi, M (m_i), P (p_ij), nu per draw
l5_analytic <- function(unit) l5_read("steady", "undisturbed", unit)$analytic
# steady-state composition of every regime at every GDD point: array [draw (row 1 = point), state, unit, regime]; undisturbed = analytic pi (as row 1), the other regimes = simulated (mean of the last 200 y)
l5_steady_pi <- function(units = l5_units(), regimes = LR_REGIMES) { A <- array(NA_real_, c(L5_ND + 1L, nS, nrow(units), length(regimes)), dimnames = list(NULL, ORDER, units$unit, regimes))
  for (u in seq_len(nrow(units))) for (rg in regimes) { x <- l5_read("steady", rg, units$unit[u]); A[, , u, rg] <- if (rg == "undisturbed") x$analytic$pi else l5_pi(x$res) }
  A }
# figure helpers of the Step 4 figure scripts 5_0Xb (style as Step 2-3: theme_bw 9, PNG + cairo PDF)
l5_fig_setup <- function() { suppressPackageStartupMessages(library(ggplot2)); theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))); invisible(TRUE) }
L5_PAL <- c(regen = "#777777", jack_pine = "#9E9A2B", white_spruce = "#6BAED6", black_spruce = "#08306B", fir = "#238B45", white_birch = "#A6761D", trembling_aspen = "#FD8D3C", other_pioneer = "#E6B800",
            yellow_birch = "#E7298A", red_maple = "#CB181D", sugar_maple = "#7A0177", cedar = "#66C2A4", other_temperate = "#9E9AC8")   # state colours of R/13_fig_helpers.R (copied)
L5_GCOL <- c(boreal = "#08306B", pioneer = "#E6B800", regen = "#777777", temperate = "#B2182B")
L5_RCOL <- c(undisturbed = "#000000", observed = "#D95F02", fire_pest = "#7570B3", harvest = "#1B9E77", heavy_to_light = "#E7298A")
L5_RLAB <- c(undisturbed = "Undisturbed", observed = "Observed rates", fire_pest = "Fire and pest only", harvest = "Harvest only", heavy_to_light = "Heavy harvest as light")
l5_save <- function(p, dir, name, w, h) { dir.create(dir, showWarnings = FALSE, recursive = TRUE); cat("figure", name, "\n"); ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 150); ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf) }
l5_lab <- function(x) gsub("_", " ", x)
