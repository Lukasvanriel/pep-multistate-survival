# ==============================================================================
# engine.R -- shared code for the R/analysis scripts (parameter draws, hazard, end-state prediction over one interval). Sourced, not run.
# Grown as rows need it. Code borrowed from R/17_figures_C.R (parameter draws, PAR) and R/22_hindcast_space_for_time.R (eta_of, pred_end), checked
# against them and copied in (no line-number evaluation of old scripts).
# Model: Weibull variant 0, S(t) = exp(-e^eta t^alpha), time in years (b0y = intercept - alpha * log(10)); competing exits per origin state;
#   transitions dropped by the event rule have hazard 0.
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "config.R")); source(here::here("R", "covariate_spec.R"))
ORDER <- c("regen", "jack_pine", "white_spruce", "black_spruce", "fir", "white_birch", "trembling_aspen", "other_pioneer",
           "yellow_birch", "red_maple", "sugar_maple", "cedar", "other_temperate")   # as R/13_fig_helpers.R
S <- ORDER; nS <- length(S)
f_tsd <- tsd_fun(TSD_FORM)
gcol <- function(X, v) if (v %in% colnames(X)) X[, v] else rep(0, nrow(X))

# ---- parameter draws: row 1 = pooled point estimate, rows 2..(n_draw + 1) = joint draws from Rubin's total covariance T = W + (1 + 1/M) B -----------
# (as R/17_figures_C.R; the transitions are drawn in the order of `modelled`, so a seed reproduces the draws)
# alpha_nonpos: what to do with a drawn alpha <= 0 (a normal draw on the natural scale can fall below 0 where alpha's SD is large; alpha > 0 in the model):
#   "stop" (default, as before) or "redraw" (Lukas, 18 Nov, row 2_01: the draws with alpha <= 0 are dropped and redrawn from the same normal; the stream of the
#   other draws is unchanged; the number redrawn per transition is returned in n_redrawn).
load_model <- function(n_draw = 100L, seed = 20261117L, alpha_nonpos = c("stop", "redraw")) {
  alpha_nonpos <- match.arg(alpha_nonpos); n_redrawn <- integer(0)
  pooled <- fread(file.path(RESULTS_DIR, sprintf("pooled_%s_final.csv", RUN_TAG)))
  modelled <- unique(pooled$label); stopifnot(length(modelled) == 90L)
  trow <- data.table(label = modelled)[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)][]
  cvl <- readRDS(file.path(RESULTS_DIR, sprintf("pooled_%s_final_cov.rds", RUN_TAG)))
  fv  <- fread(file.path(RESULTS_DIR, sprintf("fit_validity_%s.csv", RUN_TAG)))[used == TRUE, .(label, m)]
  mir <- rbindlist(lapply(file.path(FIT_DIR, sprintf(c("mi_raw_%s.csv", "mi_raw_redraw_%s.csv"), RUN_TAG)), function(f) if (file.exists(f)) fread(f)[, .(label, m, parameter, est)]))
  mir <- unique(mir[fv, on = c("label", "m"), nomatch = NULL], by = c("label", "m", "parameter"))
  set.seed(seed); PAR <- list()
  for (lb in modelled) {
    nm <- names(cvl[[lb]]$mean); pe <- setNames(pooled[label == lb, pooled_est], pooled[label == lb, parameter])[nm]
    Q <- as.matrix(dcast(mir[label == lb], m ~ parameter, value.var = "est")[, ..nm]); stopifnot(nrow(Q) == 30L)
    Tm <- cvl[[lb]]$W[nm, nm] + (1 + 1 / nrow(Q)) * stats::cov(Q); Tm <- (Tm + t(Tm)) / 2
    ev <- eigen(Tm, symmetric = TRUE); L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)))
    dr <- function(n) sweep(matrix(rnorm(n * length(nm)), n) %*% t(L), 2, pe, "+")
    X <- rbind(pe, dr(n_draw)); colnames(X) <- nm; nr <- 0L
    if (alpha_nonpos == "redraw") { bad <- which(X[, "alpha"] <= 0)
      while (length(bad)) { nr <- nr + length(bad); X[bad, ] <- dr(length(bad)); bad <- which(X[, "alpha"] <= 0) } }
    n_redrawn[lb] <- nr; stopifnot(all(X[, "alpha"] > 0))
    PAR[[lb]] <- cbind(X, b0y = X[, "(Intercept)"] - X[, "alpha"] * log(10)) }
  EX <- lapply(S, function(o) { lb <- trow[from == o][order(match(to, ORDER)), label]; list(lb = lb, to = match(sub(".*->", "", lb), S)) }); names(EX) <- S
  list(PAR = PAR, EX = EX, modelled = modelled, pooled = pooled, n_redrawn = n_redrawn)
}

# ---- baseline hazard at time in state t (default 10 y), undisturbed, z = 0: h(t) = alpha t^(alpha - 1) exp(b0y), for every transition and every parameter row of load_model()
# (column 1 = pooled point estimate, columns 2.. = draws). Returns matrices H, B0 (b0y), AL (alpha), transitions x (1 + n_draw), rows named by label. Used by rows 2_01, 2_02.
baseline_draws <- function(m, t = 10) { n <- nrow(m$PAR[[1]]); lbs <- m$modelled
  mat <- function(v) { x <- t(vapply(lbs, function(lb) m$PAR[[lb]][, v], numeric(n))); rownames(x) <- lbs; x }
  AL <- mat("alpha"); B0 <- mat("b0y"); list(H = AL * t^(AL - 1) * exp(B0), B0 = B0, AL = AL) }

# ---- linear predictor of one exit (X = one parameter row) for intervals d with climate g (z GDD), cc (z CMI) -----------------------------------------------
eta_of <- function(X, d, g, cc) { x <- function(v) if (v %in% names(X)) X[[v]] else 0; ft <- function(y) f_tsd(y)
  x("b0y") + x("z_gdd_3") * g + x("z_cmi_gs") * cc + x("z_soil_pc1") * d$zs +
    d$ff * (x("fire_f") + x("gdd_x_fire") * g + x("tsd_fire") * ft(d$tsd_fire_y)) +
    d$pf * (x("pest_f") + x("gdd_x_pest") * g + x("tsd_pest") * ft(d$tsd_pest_y)) +
    d$hl * (x("harv_light") + x("gdd_x_harv_light") * g + x("tsd_harv_light") * ft(d$tsd_harv_y)) +
    d$hh * (x("harv_heavy") + x("gdd_x_harv_heavy") * g + x("tsd_harv_heavy") * ft(d$tsd_harv_y)) }

# ---- distribution of the end state of each interval of origin s over its own length d$L, starting at time in state d$a0 -----------------------------------
# First exit on an M-step grid with exact Weibull increments; after a move, the new state's exits from time in state 0 over the rest of the interval with
# the same interval covariates; the end state after that second move is spread by the cumulative-hazard shares of the second state. At most TWO moves per interval:
# a third move is not represented (it would add slightly to the under-prediction, see the row 5 log). Returns n x nS (rows sum to 1).
pred_end <- function(s, d, r, g, cc, PAR, EX, M = 20L) { n <- nrow(d); P <- matrix(0, n, nS); si <- match(s, S); ex <- EX[[s]]
  if (!length(ex$lb)) { P[, si] <- 1; return(P) }
  ed <- outer(d$L, (0:M) / M); um <- (ed[, -1, drop = FALSE] + ed[, -(M + 1), drop = FALSE]) / 2; R <- d$L - um
  dH <- lapply(ex$lb, function(lb) { X <- PAR[[lb]][r, ]; A <- (d$a0 + ed)^X[["alpha"]]; exp(eta_of(X, d, g, cc)) * (A[, -1, drop = FALSE] - A[, -(M + 1), drop = FALSE]) })
  tot <- Reduce(`+`, dH); Hc <- t(apply(tot, 1, cumsum)); Sst <- exp(-cbind(0, Hc[, -M, drop = FALSE])); Sen <- exp(-Hc); lv <- Sst - Sen
  P[, si] <- Sen[, M]
  for (k in seq_along(ex$lb)) { j <- ex$to[k]; mk <- dH[[k]] / pmax(tot, 1e-300) * lv; exj <- EX[[S[j]]]
    if (!length(exj$lb)) { P[, j] <- P[, j] + rowSums(mk); next }
    Hj <- lapply(exj$lb, function(lb) { X <- PAR[[lb]][r, ]; exp(eta_of(X, d, g, cc)) * R^X[["alpha"]] })
    Ht <- Reduce(`+`, Hj); Sj <- exp(-Ht); P[, j] <- P[, j] + rowSums(mk * Sj)
    for (q in seq_along(exj$lb)) P[, exj$to[q]] <- P[, exj$to[q]] + rowSums(mk * (1 - Sj) * Hj[[q]] / pmax(Ht, 1e-300)) }
  P }

# ---- species -> state map, copied from R/02_classify_states.R (SPECIES_TO_STATE; copied in, not evaluated from that script; used for the BA margins of D9) ----------
SPECIES_TO_STATE <- list(
  fir             = "SAB",
  black_spruce    = "EPN",
  sugar_maple     = "ERS",
  red_maple       = "ERR",
  yellow_birch    = "BOJ",
  white_birch     = "BOP",
  trembling_aspen = "PET",
  jack_pine       = "PIG",
  cedar           = "THO",
  white_spruce    = "EPB",
  other_temperate = c("HEG", "TIL", "FRA", "FRN", "CHR", "OSV", "ORA",
                      "ERA", "PRU", "ERE", "ERN", "CET", "CHB", "CHG",
                      "CHE", "SAL", "BOG", "PIB", "PIR", "SOA", "SOD",
                      "EPR", "PID", "FRP", "ERP", "NOC", "ORT"),
  other_pioneer   = c("PEG", "PEB", "PED", "PEH", "PRP", "MEL")
)

# ---- cross-transition meta-regression (row 2_05): one estimate per transition (yi = log HR, vi = SE^2) with crossed random effects for origin, destination and the transition itself
# (as R/12 fit_mv: metafor::rma.mv, REML, t tests; the transitions sharing a state are not independent replicates). d needs columns yi, vi, from, to, label. mods = NULL: no moderator.
fit_meta <- function(d, mods = NULL) { d <- copy(as.data.table(d))[!is.na(yi) & !is.na(vi) & vi > 0]; rnd <- list(~ 1 | from, ~ 1 | to, ~ 1 | label)
  if (anyDuplicated(d$label)) { d[, obs := .I]; rnd <- c(rnd, list(~ 1 | obs)) }   # a route contributing several estimates (e.g. one per disturbance type): estimate-level term, as R/12 fit_mv
  if (is.null(mods)) metafor::rma.mv(yi, vi, random = rnd, data = d, method = "REML", test = "t") else metafor::rma.mv(yi, vi, mods = mods, random = rnd, data = d, method = "REML", test = "t") }

# ---- transition classes (checker fix, 18 Nov): by the number of events without harvest (n_harv0 of transition_set.csv) --------------------------------------------------
#   A = at least 15 events without harvest; B = fewer than 15 and a harvest term in the model; C = fewer than 15 and no harvest term (harvest not modelled).
#   All routes stay in every table and summary; the class is a column / mark. CLSMAP: named vector label -> class (90 modelled routes: 43 A, 31 B, 16 C).
.ts <- fread(file.path(TABLE_DIR, "transition_set.csv"))[kept == TRUE]
CLSMAP <- setNames(.ts[, fifelse(n_harv0 >= 15L, "A", fifelse(harv_term != "none", "B", "C"))], .ts[, paste(from, to, sep = "->")]); rm(.ts)
stopifnot(length(CLSMAP) == 90L, identical(as.integer(table(CLSMAP)[c("A", "B", "C")]), c(43L, 31L, 16L)))
CLASS_CAPTION <- "Class B = almost no events without harvest (rate without harvest weakly identified); class C = harvest not modelled (baseline includes harvest-driven events).\nLetters in cells and counts in brackets mark class B / C routes (ratios: pairs containing one)."
# counts of class B / C routes -> text: cc_sfx = " (6 B, 2 C)" or ""; cc_lab(n, nB, nC) = "12; 6 B" or "12"; cc_text = "6 of 12 class B, 2 class C"
cc_tag <- function(nB, nC) { x <- ifelse(nB > 0, paste0(nB, " B"), ""); y <- ifelse(nC > 0, paste0(nC, " C"), ""); ifelse(nzchar(x) & nzchar(y), paste0(x, ", ", y), paste0(x, y)) }
cc_sfx <- function(nB, nC) { t <- cc_tag(nB, nC); ifelse(nzchar(t), paste0(" (", t, ")"), "") }
cc_lab <- function(n, nB, nC) { t <- cc_tag(nB, nC); ifelse(nzchar(t), paste0(n, "; ", t), as.character(n)) }
cc_text <- function(nB, nC, n) sprintf("%d of %d class B%s", as.integer(nB), as.integer(n), ifelse(nC > 0, sprintf(", %d class C", as.integer(nC)), ""))
# small corner letter (B / C) on the heatmap cells of class B / C routes; d = cell data with from, to (character or factor); pair = TRUE for ratio cells (worst class of the two routes)
corner_cls <- function(d, pair = FALSE) { d <- as.data.table(d); f <- as.character(d$from); t <- as.character(d$to)
  cl <- if (pair) { a <- CLSMAP[paste(f, t, sep = "->")]; b <- CLSMAP[paste(t, f, sep = "->")]; fifelse(a == "B" | b == "B", "B", fifelse(a == "C" | b == "C", "C", "A")) } else unname(CLSMAP[paste(f, t, sep = "->")])
  d <- d[which(cl %in% c("B", "C"))][, cls := cl[cl %in% c("B", "C")]]
  ggplot2::geom_label(data = d, ggplot2::aes(label = cls), nudge_x = 0.33, nudge_y = 0.3, size = 1.4, fill = "white", colour = "black", label.size = 0, label.padding = grid::unit(0.06, "lines"), alpha = 0.8, inherit.aes = TRUE) }

# ---- one stay of a scenario stand, all exits competing (Step 2, row 3_01; Lukas, 18 Nov) -----------------------------------------------------------------------
# S(t | a) = exp(-sum_j [H_ij(a + t) - H_ij(a)]): chance of still being in state o t years from now, given the stand has already been a years in it (alpha's clock at a).
# The scenario starts now: covariates are constant over the stay (z GDD zg, CMI zc, soil zs); a disturbance (fire, pest, harv_light, harv_heavy; "none") happens now, so
# time since disturbance TSD = t (log(TSD + 1) via f_tsd); exits WITHOUT a term for that disturbance keep their undisturbed rate. Only the exits kept in the model compete
# (dropped transitions have hazard 0). Grid: step h, exact Weibull increments (a + t)^alpha, TSD term at the step midpoint; for constant covariates S is exact at any h.
# m = load_model() output; rows = optional subset of the parameter rows (1 = point estimate). Returns list(t = grid, S = draws x (n_steps + 1)).
# d (6c, Lukas 19 Nov) = time since disturbance at the start of the stay: TSD(t) = d + t, the disturbance terms are on from t = 0 (d = 0: the stay begins with the disturbance). cif = TRUE also returns $cif, a list (one element per exit) of draws x (n_steps + 1): per step, the leavers S(start) x (1 - exp(-dH)) are split across exits in proportion to their share of dH (exact; S + sum of CIF = 1 to machine precision at every step).
DIST_TERMS <- list(fire = c("fire_f", "gdd_x_fire", "tsd_fire"), pest = c("pest_f", "gdd_x_pest", "tsd_pest"),
                   harv_light = c("harv_light", "gdd_x_harv_light", "tsd_harv_light"), harv_heavy = c("harv_heavy", "gdd_x_harv_heavy", "tsd_harv_heavy"))
stay_curve <- function(m, o, a = 0, zg = 0, zc = 0, zs = 0, dist = "none", h = 0.1, tmax = 50, rows = NULL, d = 0, cif = FALSE) {
  nst <- as.integer(round(tmax / h)); TG <- (0:nst) * h; UM <- (TG[-1] + TG[-(nst + 1)]) / 2
  ex <- m$EX[[o]]$lb; nr <- if (is.null(rows)) nrow(m$PAR[[1]]) else length(rows)
  if (!length(ex)) return(list(t = TG, S = matrix(1, nr, nst + 1)))
  Hs <- 0; DH <- list()
  for (lb in ex) { X <- m$PAR[[lb]]; if (!is.null(rows)) X <- X[rows, , drop = FALSE]
    eta <- X[, "b0y"] + gcol(X, "z_gdd_3") * zg + gcol(X, "z_cmi_gs") * zc + gcol(X, "z_soil_pc1") * zs
    pw <- outer(X[, "alpha"], a + TG, function(al, tt) tt^al); inc <- pw[, -1, drop = FALSE] - pw[, -(nst + 1), drop = FALSE]
    tm <- DIST_TERMS[[dist]]
    if (dist != "none" && tm[1] %in% colnames(X)) { eta <- eta + X[, tm[1]] + gcol(X, tm[2]) * zg
      dh <- exp(outer(eta, rep(1, nst)) + outer(gcol(X, tm[3]), f_tsd(d + UM))) * inc } else dh <- exp(eta) * inc
    Hs <- Hs + dh; if (cif) DH[[lb]] <- dh }
  Hc <- t(matrix(apply(Hs, 1, cumsum), ncol = nr)); S <- cbind(1, exp(-Hc))
  stopifnot(all(is.finite(S)), max(S[, -1] - S[, -ncol(S)]) <= 1e-12, min(S) >= 0, max(S) <= 1 + 1e-12)
  out <- list(t = TG, S = S)
  if (cif) { Sp <- cbind(1, exp(-Hc[, -ncol(Hc), drop = FALSE])); lost <- Sp * (-expm1(-Hs)); Hs0 <- pmax(Hs, .Machine$double.xmin)   # exact within-step split (brief, 19 Nov): leavers = S(start of step) x (1 - exp(-dH)), dH = the step's total from the exact Weibull increments, divided across exits in proportion to their dH_j
    out$cif <- lapply(DH, function(x) cbind(0, t(matrix(apply(lost * x / Hs0, 1, cumsum), ncol = nr)))) }
  out }

# ---- mean time in state at the reference stand, from entry (Step 2, row 3_02; Lukas, 19 Nov) -------------------------------------------------------------------
# m_i = integral_0^Inf S_i(t) dt with S_i(t) = exp(-sum_j exp(b0y_j) t^alpha_j) (exact, no time grid; covariates z = 0, undisturbed). Computed per parameter row as a finite integral:
# pieces [0, T0], [T0, 2 T0], [2 T0, 4 T0], ... (R integrate() on each piece, so a curve that is flat near 1 for a long time and then falls cannot be missed) until S at the
# end of a piece is below s_tol (1e-8) = T; then one more doubling piece [T, 2T] is integrated and its share of the total is returned (relchg): the doubling check.
# Returns list(m = mean time per row, T = upper limit, relchg = share added by the extra piece). rows = optional subset of the parameter rows (1 = point estimate).
mean_time_draws <- function(m, o, rows = NULL, T0 = 50, s_tol = 1e-8, max_pieces = 80L) {
  ex <- m$EX[[o]]$lb; stopifnot(length(ex) > 0); X <- lapply(ex, function(lb) { x <- m$PAR[[lb]]; if (is.null(rows)) x else x[rows, , drop = FALSE] })
  A <- do.call(cbind, lapply(X, function(x) x[, "alpha"])); R <- do.call(cbind, lapply(X, function(x) exp(x[, "b0y"]))); n <- nrow(A)
  out <- numeric(n); Tm <- numeric(n); rc <- numeric(n)
  for (i in seq_len(n)) { a <- A[i, ]; r <- R[i, ]; f <- function(t) as.vector(exp(-(outer(t, a, "^") %*% r)))
    ig <- function(lo, hi) stats::integrate(f, lo, hi, rel.tol = 1e-10, abs.tol = 1e-12, subdivisions = 500L)$value
    lo <- 0; hi <- T0; tot <- 0; k <- 0L
    repeat { tot <- tot + ig(lo, hi); k <- k + 1L; if (f(hi) < s_tol) break; if (k >= max_pieces) stop("mean_time_draws: S(T) still above s_tol after ", k, " doublings (state ", o, ", row ", i, ")")
      lo <- hi; hi <- 2 * hi }
    extra <- ig(hi, 2 * hi); out[i] <- tot; Tm[i] <- hi; rc[i] <- extra / tot }
  list(m = out, T = Tm, relchg = rc) }

# ---- destination shares p_ij = CIF_ij(Inf) of one stay (Step 2, rows 3_04 and 3_05; Lukas, 19 Nov) --------------------------------------------------------------------------------
# From entry, reference stand (z = 0, undisturbed), all exits of the origin competing. p_ij = integral_0^Inf S_i(u) h_ij(u) du, by stats::integrate() per exit in w = u^alpha_k (exact change of
# variable, dH_k = r_k dw: removes the singularity at u = 0 for alpha < 1, as row 3_03), over the pieces [0,10], [10,25], [25,50] (the horizons of row 3_03) and then [50,100], [100,200], ... (doubling,
# as row 3_02) until S(T) < s_tol; T is set in t and mapped to w = T^alpha_k. Stopping at T changes p_ij by at most S(T) < 1e-8; no renormalisation. CIF at the horizons comes out of the same run.
SHARE_HOR <- c(10, 25, 50); SHARE_S_TOL <- 1e-8; SHARE_MAX_DOUBLINGS <- 80L
# one draw: a = alphas, r = exp(b0y) of the origin's exits. Returns p (per exit), cif (exits x horizons), T (upper limit, years), S_T.
share_one <- function(a, r, hor = SHARE_HOR, s_tol = SHARE_S_TOL, max_doublings = SHARE_MAX_DOUBLINGS) {
  K <- length(a); edges <- c(0, hor); cum <- numeric(K); cif <- matrix(0, K, length(hor)); j <- 1L
  fk <- lapply(seq_len(K), function(k) { ex <- a / a[k]; rk <- r[k]; function(w) rk * exp(-as.vector(outer(w, ex, "^") %*% r)) })   # integrand in w = u^alpha_k
  repeat {
    lo <- edges[j]; hi <- edges[j + 1L]
    for (k in seq_len(K)) cum[k] <- cum[k] + stats::integrate(fk[[k]], lo^a[k], hi^a[k], rel.tol = 1e-10, abs.tol = 1e-14, subdivisions = 500L)$value
    if (j <= length(hor)) cif[, j] <- cum
    ST <- exp(-sum(r * hi^a))
    if (j >= length(hor) && ST < s_tol) break
    if (j >= length(hor) + max_doublings) stop(sprintf("share_one: S(T) = %.3g still above %.0e after %d doublings (alpha %s)", ST, s_tol, max_doublings, paste(round(a, 3), collapse = " ")))
    if (j == length(edges) - 1L) edges <- c(edges, 2 * hi)
    j <- j + 1L }
  list(p = cum, cif = cif, T = hi, S_T = ST, S_hor = exp(-vapply(hor, function(h) sum(r * h^a), 0))) }
# alphas (A) and rates (R) of the origin's exits for the parameter rows `rows` of load_model() (draws x exits)
pars_of <- function(m, o, rows) { X <- lapply(m$EX[[o]]$lb, function(lb) m$PAR[[lb]][rows, , drop = FALSE])
  list(A = do.call(cbind, lapply(X, function(x) x[, "alpha"])), R = do.call(cbind, lapply(X, function(x) exp(x[, "b0y"])))) }
# all 13 origins, all parameter rows (row 1 = point estimate), in tasks origin x chunk of rows (parallel). Returns lists named by origin: P (draws x exits), CIF (draws x exits x horizons), T, S_T (per draw).
share_draws <- function(m, chunk = 250L, cores = max(1L, min(parallel::detectCores() - 1L, 6L)), cache = getOption("share_cache"), budget = getOption("share_budget", Inf), hor = SHARE_HOR) {
  nd <- nrow(m$PAR[[1]]); ch <- split(seq_len(nd), ceiling(seq_len(nd) / chunk)); TK <- data.table::CJ(o = ORDER, c = seq_along(ch), sorted = FALSE)
  task <- function(i) try({ rows <- ch[[TK$c[i]]]; pr <- pars_of(m, TK$o[i], rows); res <- lapply(seq_along(rows), function(k) share_one(pr$A[k, ], pr$R[k, ], hor = hor))
    list(p = do.call(rbind, lapply(res, `[[`, "p")), cif = aperm(simplify2array(lapply(res, `[[`, "cif")), c(3, 1, 2)), T = vapply(res, `[[`, 0, "T"), S_T = vapply(res, `[[`, 0, "S_T"), s_hor = do.call(rbind, lapply(res, `[[`, "S_hor"))) }, silent = TRUE)
  # cache (optional): one .rds per (origin, chunk) task in `cache`; stops after `budget` seconds and returns NULL while tasks are pending (call again to resume). Without cache: all tasks in one parallel run (as before).
  if (is.null(cache)) R1 <- parallel::mclapply(seq_len(nrow(TK)), task, mc.cores = cores, mc.preschedule = FALSE) else {
    dir.create(cache, recursive = TRUE, showWarnings = FALSE); fl <- file.path(cache, sprintf("%s_%02d.rds", TK$o, TK$c)); t0 <- Sys.time()
    repeat { todo <- which(!file.exists(fl)); if (!length(todo)) break; if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) return(NULL)
      bt <- head(todo, cores); rr <- parallel::mclapply(bt, task, mc.cores = cores, mc.preschedule = FALSE)
      for (k in seq_along(bt)) { if (inherits(rr[[k]], "try-error") || !is.list(rr[[k]])) stop("share_draws: task failed (", TK$o[bt[k]], "): ", rr[[k]]); saveRDS(rr[[k]], paste0(fl[bt[k]], ".tmp")); file.rename(paste0(fl[bt[k]], ".tmp"), fl[bt[k]]) } }
    R1 <- lapply(fl, readRDS) }
  bad <- vapply(R1, function(x) inherits(x, "try-error") || !is.list(x), TRUE); if (any(bad)) stop("share_draws: integration failed for: ", paste(unique(TK$o[bad]), collapse = ", "), "\n", R1[bad][[1]])
  P <- CIF <- TT <- ST <- SHR <- list()
  for (o in ORDER) { z <- R1[which(TK$o == o)]; P[[o]] <- do.call(rbind, lapply(z, `[[`, "p")); TT[[o]] <- unlist(lapply(z, `[[`, "T")); ST[[o]] <- unlist(lapply(z, `[[`, "S_T")); SHR[[o]] <- do.call(rbind, lapply(z, `[[`, "s_hor"))
    K <- dim(z[[1]]$cif)[2]; CIF[[o]] <- array(NA_real_, c(nd, K, length(hor))); r0 <- 0L
    for (x in z) { n <- dim(x$cif)[1]; CIF[[o]][r0 + seq_len(n), , ] <- x$cif; r0 <- r0 + n }; stopifnot(!anyNA(CIF[[o]]), nrow(P[[o]]) == nd) }
  list(P = P, CIF = CIF, T = TT, S_T = ST, S_hor = SHR) }   # S_hor: draws x horizons, S(10), S(25), S(50) (closed form)

# ==== Step 2, row 6 (drivers): scenario stands with constant covariates, outcomes, paired-difference tables (Lukas, 19 Nov) =======================================================================
# scenario_model: the model object with the climate / site terms of a scenario added to b0y (GDD, CMI, soil PC1 at z = zg, zc, zs; an exit without a term for a covariate keeps its rate). All
#   functions that read m$PAR[[lb]][, "b0y"] (share_draws, mean_time_draws, mean_time_window) then run unchanged on the scenario.
scenario_model <- function(m, zg = 0, zc = 0, zs = 0) {
  for (lb in m$modelled) { X <- m$PAR[[lb]]; X[, "b0y"] <- X[, "b0y"] + gcol(X, "z_gdd_3") * zg + gcol(X, "z_cmi_gs") * zc + gcol(X, "z_soil_pc1") * zs; m$PAR[[lb]] <- X }
  m }
# mean time within the first `hor` years, integral_0^hor S(t) dt (S exact for constant covariates), stats::integrate() on [0,10], [10,25], [25,50] (hor = 50); one value per parameter row.
mean_time_window <- function(m, o, hor = 50, rows = NULL, pieces = c(0, 10, 25, 50)) {
  ex <- m$EX[[o]]$lb; X <- lapply(ex, function(lb) { x <- m$PAR[[lb]]; if (is.null(rows)) x else x[rows, , drop = FALSE] })
  A <- do.call(cbind, lapply(X, function(x) x[, "alpha"])); R <- do.call(cbind, lapply(X, function(x) exp(x[, "b0y"]))); pc <- pieces[pieces <= hor]; stopifnot(tail(pc, 1) == hor)
  vapply(seq_len(nrow(A)), function(i) { a <- A[i, ]; r <- R[i, ]; f <- function(t) as.vector(exp(-(outer(t, a, "^") %*% r)))
    sum(vapply(seq_len(length(pc) - 1L), function(j) stats::integrate(f, pc[j], pc[j + 1L], rel.tol = 1e-10, abs.tol = 1e-12, subdivisions = 500L)$value, 0)) }, 0) }
# all outcomes of one scenario from entry. by: matrices draws x 13 (S10, S25, S50, m50 = mean time within 50 y, mfull = full-stay mean time, Hwin = entropy of the window shares, Hfull = entropy of p);
#   dest: arrays draws x 13 x 13 (origin, destination; NA = no such transition): cif10, cif25, cif50, wshare = CIF(50) / (1 - S(50)), pfull = p_ij (row 4).
scenario_outcomes <- function(m, cores = max(1L, min(parallel::detectCores() - 1L, 6L))) {
  nd <- nrow(m$PAR[[1]]); SH <- share_draws(m, cores = cores); ent <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
  mk <- function() matrix(NA_real_, nd, 13, dimnames = list(NULL, ORDER)); ar <- function() array(NA_real_, c(nd, 13, 13), dimnames = list(NULL, ORDER, ORDER))
  by <- list(S10 = mk(), S25 = mk(), S50 = mk(), m50 = mk(), mfull = mk(), Hwin = mk(), Hfull = mk()); de <- list(cif10 = ar(), cif25 = ar(), cif50 = ar(), wshare = ar(), pfull = ar())
  ok <- function(x, what) { bad <- vapply(x, function(y) inherits(y, "try-error"), TRUE); if (any(bad)) stop(what, " failed: ", x[bad][[1]]); x }
  m50 <- ok(parallel::mclapply(ORDER, function(o) try(mean_time_window(m, o)), mc.cores = cores), "mean_time_window"); mf <- ok(parallel::mclapply(ORDER, function(o) try(mean_time_draws(m, o)), mc.cores = cores), "mean_time_draws")
  names(m50) <- ORDER; names(mf) <- ORDER
  for (o in ORDER) { to <- m$EX[[o]]$to; Sh <- SH$S_hor[[o]]; by$S10[, o] <- Sh[, 1]; by$S25[, o] <- Sh[, 2]; by$S50[, o] <- Sh[, 3]; by$m50[, o] <- m50[[o]]; by$mfull[, o] <- mf[[o]]$m
    W <- SH$CIF[[o]][, , 3] / (1 - Sh[, 3]); if (!is.matrix(W)) W <- matrix(W, nrow = nd); by$Hwin[, o] <- apply(W, 1, ent); by$Hfull[, o] <- apply(SH$P[[o]], 1, ent)
    for (k in seq_along(to)) { de$cif10[, o, to[k]] <- SH$CIF[[o]][, k, 1]; de$cif25[, o, to[k]] <- SH$CIF[[o]][, k, 2]; de$cif50[, o, to[k]] <- SH$CIF[[o]][, k, 3]; de$wshare[, o, to[k]] <- W[, k]; de$pfull[, o, to[k]] <- SH$P[[o]][, k] } }
  list(by = by, dest = de, T = SH$T, S_T = SH$S_T, relchg = lapply(mf, `[[`, "relchg"), P = SH$P, CIF = SH$CIF, S_hor = SH$S_hor) }

# ---- paired-difference tables (row 6) --------------------------------------------------------------------------------------------------------------------------------------------------
# Per unit (state, group, route): reference value, scenario value and paired effect, each as point (pooled estimates = row 1 of the draws), median over draws and 2.5 / 97.5 percentiles.
# Effects per draw (Lukas, 19 Nov): "pp" = 100 (scenario - reference) (probabilities, shares), "nats" = scenario - reference (entropy), "ratio" = scenario / reference (mean time).
# A group's value and effect = median over the group's states of each state's per-draw value / effect (not the effect of group medians); destination groups: an origin's values added up per draw first.
EFF <- list(pp = function(s, r) 100 * (s - r), nats = function(s, r) s - r, ratio = function(s, r) s / r); Q_NAMES <- c("point", "median", "lo", "hi")
q4 <- function(x) { v <- c(x[1], median(x[-1]), unname(quantile(x[-1], 0.025)), unname(quantile(x[-1], 0.975))); names(v) <- Q_NAMES; v }
cols3 <- function(r, s, e) as.list(c(setNames(q4(r), paste0("ref_", Q_NAMES)), setNames(q4(s), paste0("scn_", Q_NAMES)), setNames(q4(e), paste0("eff_", Q_NAMES))))
GORD6 <- c("all 13 states", "regen", "boreal", "pioneer", "temperate", "intolerant", "intermediate", "tolerant"); GKIND <- c("all states", "thermal group", "shade tolerance")
group_defs <- function() { stopifnot(exists("GRP"), exists("TOL_GROUP"))   # source R/00_groups.R first
  rbindlist(list(data.table(grouping = "all states", group = "all 13 states", origin = ORDER), data.table(grouping = "thermal group", group = unname(GRP[ORDER]), origin = ORDER),
                 data.table(grouping = "shade tolerance", group = unname(TOL_GROUP[ORDER]), origin = ORDER)[!is.na(group)])) }
dmed <- function(M, idx) if (length(idx) == 1L) M[, idx] else apply(M[, idx, drop = FALSE], 1, median)
# by-state quantity: Mr, Ms = matrices draws x 13 (reference, scenario); kind = "pp" / "nats" / "ratio". Returns list(state, group).
tab_state <- function(Mr, Ms, kind) { E <- EFF[[kind]](Ms, Mr); gdef <- group_defs()
  st <- rbindlist(lapply(ORDER, function(o) as.data.table(c(list(origin = o, thermal = GRP[[o]], tolerance = TOL_GROUP[[o]]), cols3(Mr[, o], Ms[, o], E[, o])))))
  gs <- rbindlist(lapply(split(gdef, by = c("grouping", "group"), drop = TRUE), function(g) as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_states = nrow(g)), cols3(dmed(Mr, g$origin), dmed(Ms, g$origin), dmed(E, g$origin))))))
  list(state = st, group = gs[order(match(grouping, GKIND), match(group, GORD6))]) }
# destination quantity: Ar, As = arrays draws x 13 x 13 (NA = no such transition). Returns list(trans, og_state, o_dg, og_dg, mt) as rows 3-4: per route; origin group -> destination state (median over the group's
#   origin states that have the transition, n_origins); origin -> destination group (thermal, shade tolerance; added up per draw); origin group -> destination group; type of move per origin.
tab_dest <- function(Ar, As, kind = "pp") { E <- EFF[[kind]](As, Ar); gdef <- group_defs(); SP <- split(gdef, by = c("grouping", "group"), drop = TRUE)
  tr <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(ORDER, function(d) if (is.na(Ar[1, o, d])) NULL else as.data.table(c(list(origin = o, dest = d), cols3(Ar[, o, d], As[, o, d], E[, o, d])))))))
  ogs <- rbindlist(lapply(SP, function(g) rbindlist(lapply(ORDER, function(d) { has <- g$origin[!is.na(Ar[1, g$origin, d])]; if (!length(has)) return(NULL)
    f <- function(X) if (length(has) == 1L) X[, has, d] else apply(X[, has, d, drop = FALSE], 1, median)
    as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_group = nrow(g), dest = d, n_origins = length(has)), cols3(f(Ar), f(As), f(E)))) }))))
  ogs <- ogs[order(match(grouping, GKIND), match(group, GORD6), match(dest, ORDER))]
  DG <- rbindlist(list(data.table(dgrouping = "thermal group", dgroup = unname(GRP[ORDER]), dest = ORDER), data.table(dgrouping = "shade tolerance", dgroup = unname(TOL_GROUP[ORDER]), dest = ORDER)[!is.na(dgroup)]))
  DG[, key := paste(dgrouping, dgroup, sep = ": ")]; DGK <- unique(DG[, .(dgrouping, dgroup, key)]); nq <- nrow(DGK)
  dgsum <- function(X) { A <- array(NA_real_, c(dim(X)[1], 13, nq), dimnames = list(NULL, ORDER, DGK$key)); for (o in ORDER) for (q in seq_len(nq)) { ds <- DG[key == DGK$key[q], dest]; ds <- ds[!is.na(X[1, o, ds])]
      if (length(ds)) A[, o, q] <- rowSums(X[, o, ds, drop = FALSE]) }; A }
  Dr <- dgsum(Ar); Ds <- dgsum(As); ED <- EFF[[kind]](Ds, Dr)
  odg <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(seq_len(nq), function(q) { if (is.na(Dr[1, o, q])) return(NULL)
    as.data.table(c(list(origin = o, dgrouping = DGK$dgrouping[q], dgroup = DGK$dgroup[q], n_dest_in_group = sum(!is.na(Ar[1, o, DG[key == DGK$key[q], dest]]))), cols3(Dr[, o, q], Ds[, o, q], ED[, o, q]))) }))))
  odg <- odg[order(match(dgrouping, GKIND[2:3]), match(dgroup, GORD6), match(origin, ORDER))]
  ogdg <- rbindlist(lapply(SP, function(g) rbindlist(lapply(seq_len(nq), function(q) {
    if (g$grouping[1] != "all states" && g$grouping[1] != DGK$dgrouping[q]) return(NULL); has <- g$origin[!is.na(Dr[1, g$origin, q])]; if (!length(has)) return(NULL)
    f <- function(X) if (length(has) == 1L) X[, has, q] else apply(X[, has, q, drop = FALSE], 1, median)
    as.data.table(c(list(grouping = g$grouping[1], group = g$group[1], n_group = nrow(g), dgrouping = DGK$dgrouping[q], dgroup = DGK$dgroup[q], n_origins = length(has)), cols3(f(Dr), f(Ds), f(ED)))) }))))
  ogdg <- ogdg[order(match(grouping, GKIND), match(group, GORD6), match(dgrouping, GKIND[2:3]), match(dgroup, GORD6))]
  MT <- c("into regen", "out of regen", "between states"); tyof <- function(o, d) if (o == "regen") "out of regen" else if (d == "regen") "into regen" else "between states"
  msum <- function(X) { A <- array(NA_real_, c(dim(X)[1], 13, 3), dimnames = list(NULL, ORDER, MT)); for (o in ORDER) for (ty in MT) { ds <- ORDER[!is.na(X[1, o, ]) & vapply(ORDER, function(d) tyof(o, d) == ty, TRUE)]
      if (length(ds)) A[, o, ty] <- rowSums(X[, o, ds, drop = FALSE]) }; A }
  Mr <- msum(Ar); Ms <- msum(As); EM <- EFF[[kind]](Ms, Mr)
  mt <- rbindlist(lapply(ORDER, function(o) rbindlist(lapply(MT, function(ty) { if (is.na(Mr[1, o, ty])) return(NULL)
    as.data.table(c(list(origin = o, type = ty, n_transitions = sum(!is.na(Ar[1, o, ]) & vapply(ORDER, function(d) tyof(o, d) == ty, TRUE))), cols3(Mr[, o, ty], Ms[, o, ty], EM[, o, ty]))) }))))
  list(trans = tr, og_state = ogs, o_dg = odg, og_dg = ogdg, mt = mt) }


# ==== Step 2, row 6b (memory): a stand already `a` years in the state, undisturbed, constant covariates, vs a = 0 (Lukas, 19 Nov) =====================================================================
# Conditional on still being in the state at age a (hazards from the Weibull at age a + u): S_c(h) = S(a+h) / S(a); conditional cumulative incidence CIF_c,ij(h) = [CIF_ij(a+h) - CIF_ij(a)] / S(a);
# window shares among stands that left within h after a: CIF_c,ij(h) / (1 - S_c(h)); full shares from a onwards p_ij(a) = [p_ij - CIF_ij(a)] / S(a); mean time within the next 50 y = [int_0^{a+50} S - int_0^a S] / S(a);
# mean residual life m(a) = [int_0^Inf S - int_0^a S] / S(a). a = 0 is the reference stand (scenario_outcomes of the unchanged model; the identity is checked in 3_06b). Returns, per a, the same list structure as scenario_outcomes (by, dest) so the
# paired tables (tab_state, tab_dest) and figures can be reused; S_T = remainder of the full-stay integrals for the conditional stand (S(T) / S(a)); NULL while the resumable integrals are pending.
memory_outcomes <- function(m, a_set = c(10, 25, 40), h_set = SHARE_HOR, cores = max(1L, min(parallel::detectCores() - 1L, 6L))) {
  stopifnot(all(a_set > 0), identical(as.numeric(h_set), c(10, 25, 50))); hor <- sort(unique(c(a_set, outer(a_set, h_set, "+")))); nd <- nrow(m$PAR[[1]]); SH <- share_draws(m, hor = hor, cores = cores); if (is.null(SH)) return(NULL)
  ent <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }; Tm <- unique(c(a_set, a_set + max(h_set))); ix <- function(t) match(t, hor)
  ok <- function(x, what) { bad <- vapply(x, function(y) inherits(y, "try-error"), TRUE); if (any(bad)) stop(what, " failed: ", x[bad][[1]]); x }
  Ia <- ok(parallel::mclapply(ORDER, function(o) try(vapply(Tm, function(t) mean_time_window(m, o, hor = t, pieces = c(0, t)), numeric(nd))), mc.cores = cores), "mean_time_window"); names(Ia) <- ORDER   # int_0^t S, draws x Tm
  mf <- ok(parallel::mclapply(ORDER, function(o) try(mean_time_draws(m, o)), mc.cores = cores), "mean_time_draws"); names(mf) <- ORDER
  mk <- function() matrix(NA_real_, nd, 13, dimnames = list(NULL, ORDER)); ar <- function() array(NA_real_, c(nd, 13, 13), dimnames = list(NULL, ORDER, ORDER)); out <- list()
  for (a in a_set) { by <- list(S10 = mk(), S25 = mk(), S50 = mk(), m50 = mk(), mfull = mk(), Hwin = mk(), Hfull = mk()); de <- list(cif10 = ar(), cif25 = ar(), cif50 = ar(), wshare = ar(), pfull = ar()); S_T <- list(); relchg <- list()
    for (o in ORDER) { to <- m$EX[[o]]$to; K <- length(to); Sh <- SH$S_hor[[o]]; CF <- SH$CIF[[o]]; Sa <- Sh[, ix(a)]; CFa <- CF[, , ix(a)]; Ia_a <- Ia[[o]][, match(a, Tm)]; Ia_b <- Ia[[o]][, match(a + max(h_set), Tm)]
      if (K == 1L) CFa <- matrix(CFa, nd, 1)
      Sc <- sapply(h_set, function(h) Sh[, ix(a + h)] / Sa); by$S10[, o] <- Sc[, 1]; by$S25[, o] <- Sc[, 2]; by$S50[, o] <- Sc[, 3]
      Cc <- lapply(seq_along(h_set), function(i) { x <- CF[, , ix(a + h_set[i])]; if (K == 1L) x <- matrix(x, nd, 1); (x - CFa) / Sa }); W <- Cc[[3]] / (1 - Sc[, 3]); Pc <- (SH$P[[o]] - CFa) / Sa
      for (k in seq_len(K)) { de$cif10[, o, to[k]] <- Cc[[1]][, k]; de$cif25[, o, to[k]] <- Cc[[2]][, k]; de$cif50[, o, to[k]] <- Cc[[3]][, k]; de$wshare[, o, to[k]] <- W[, k]; de$pfull[, o, to[k]] <- Pc[, k] }
      by$m50[, o] <- (Ia_b - Ia_a) / Sa; by$mfull[, o] <- (mf[[o]]$m - Ia_a) / Sa; by$Hwin[, o] <- apply(W, 1, ent); by$Hfull[, o] <- apply(Pc, 1, ent); S_T[[o]] <- SH$S_T[[o]] / Sa; relchg[[o]] <- mf[[o]]$relchg }
    out[[as.character(a)]] <- list(by = by, dest = de, S_T = S_T, relchg = relchg) }
  out }

# ---- table sets of one scenario against the reference, and writing them (shared by 6a, 6b, 6c) ---------------------------------------------------------------------------------------------
# scn_tabs(ref, x): all paired tables of scenario outcome x against reference ref (objects with $by and $dest as returned by scenario_outcomes / memory_outcomes).
scn_tabs <- function(ref, x, hz = c(10, 25, 50), full = TRUE) { L <- list()
  for (h in hz) L[[paste0("S", h)]] <- tab_state(ref$by[[paste0("S", h)]], x$by[[paste0("S", h)]], "pp")
  L$mtw <- tab_state(ref$by$m50, x$by$m50, "ratio"); L$Hw <- tab_state(ref$by$Hwin, x$by$Hwin, "nats"); if (full) { L$mtf <- tab_state(ref$by$mfull, x$by$mfull, "ratio"); L$Hf <- tab_state(ref$by$Hfull, x$by$Hfull, "nats") }
  for (h in hz) L[[paste0("cif", h)]] <- tab_dest(ref$dest[[paste0("cif", h)]], x$dest[[paste0("cif", h)]], "pp")
  L$sw <- tab_dest(ref$dest$wshare, x$dest$wshare, "pp"); if (full) L$sf <- tab_dest(ref$dest$pfull, x$dest$pfull, "pp"); L }
# write_scn_tables(tg, SCN, out, prefix): tg = list (named by scenario id) of scn_tabs results; SCN = data.table with columns id, driver, level. Writes <prefix>_*.csv into out (one row set per scenario, columns driver, level).
write_scn_tables <- function(tg, SCN, out, prefix, hz = c(10, 25, 50), full = TRUE) {
  bind <- function(get) rbindlist(lapply(SCN$id, function(s) { d <- get(tg[[s]]); cbind(SCN[id == s, .(driver, level)], d) })); w <- function(d, nm) fwrite(d, file.path(out, paste0(prefix, "_", nm, ".csv")))
  addh <- function(d, h) { d[, horizon := h]; setcolorder(d, c("driver", "level", "horizon")); d }
  w(rbindlist(lapply(hz, function(h) addh(bind(function(L) L[[paste0("S", h)]]$state), h))), "S_by_state"); w(rbindlist(lapply(hz, function(h) addh(bind(function(L) L[[paste0("S", h)]]$group), h))), "S_by_group")
  KM <- c(mtw = "meantime_window", mtf = "meantime_full", Hw = "entropy_window", Hf = "entropy_full"); if (!full) KM <- KM[c("mtw", "Hw")]; for (key in names(KM)) { nm <- KM[[key]]; w(bind(function(L) L[[key]]$state), paste0(nm, "_by_state")); w(bind(function(L) L[[key]]$group), paste0(nm, "_by_group")) }
  dest_out <- function(key, nm, hzs = NULL) { f <- function(part) if (is.null(hzs)) bind(function(L) L[[key]][[part]]) else rbindlist(lapply(hzs, function(h) addh(bind(function(L) L[[paste0(key, h)]][[part]]), h)))
    w(f("trans"), paste0(nm, "_by_transition")); w(f("og_state"), paste0(nm, "_origin_group_to_state")); w(f("o_dg"), paste0(nm, "_origin_to_dest_group")); w(f("og_dg"), paste0(nm, "_origin_group_to_dest_group")); w(f("mt"), paste0(nm, "_by_move_type")) }
  dest_out("cif", "cif", hz); dest_out("sw", "share_window"); if (full) dest_out("sf", "share_full"); invisible(TRUE) }


# ==== Step 2, row 6c (disturbance): window outcomes of a stay that begins d years after a disturbance (Lukas, 19 Nov) ======================================================================================
# disturbed_outcomes(m, dist, d, h): dist in fire / pest / harv_light / harv_heavy, d = time since disturbance at the start of the stay (TSD(t) = d + t, terms on from t = 0, time in state starts at 0), GDD / CMI / soil 0.
# stay_curve's grid (step h, exact Weibull increments, TSD term at the step midpoint); window only (S and CIF at 10/25/50 y from entry; mean time within 50 y = sum of S at the step midpoint (in H) x h; window shares; window entropy):
# disturbed stands are not integrated beyond 50 y (the log(TSD + 1) term keeps growing outside the observed range). Same list structure as scenario_outcomes ($by, $dest); the full-stay entries are NA.
disturbed_outcomes <- function(m, dist, d, h = 0.1, rows = NULL, cores = max(1L, min(parallel::detectCores() - 1L, 6L))) {
  nd <- if (is.null(rows)) nrow(m$PAR[[1]]) else length(rows); ix <- round(c(10, 25, 50) / h) + 1L; ent <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
  one <- function(o) { cu <- stay_curve(m, o, dist = dist, d = d, h = h, rows = rows, cif = TRUE); Sg <- cu$S; Sm <- sqrt(Sg[, -1, drop = FALSE] * Sg[, -ncol(Sg), drop = FALSE])
    list(S = Sg[, ix, drop = FALSE], C = lapply(cu$cif, function(x) x[, ix, drop = FALSE]), m50 = rowSums(Sm) * h) }
  res <- parallel::mclapply(ORDER, function(o) try(one(o)), mc.cores = cores); bad <- vapply(res, function(y) inherits(y, "try-error"), TRUE); if (any(bad)) stop("disturbed_outcomes failed: ", res[bad][[1]]); names(res) <- ORDER
  mk <- function() matrix(NA_real_, nd, 13, dimnames = list(NULL, ORDER)); ar <- function() array(NA_real_, c(nd, 13, 13), dimnames = list(NULL, ORDER, ORDER))
  by <- list(S10 = mk(), S25 = mk(), S50 = mk(), m50 = mk(), mfull = mk(), Hwin = mk(), Hfull = mk()); de <- list(cif10 = ar(), cif25 = ar(), cif50 = ar(), wshare = ar(), pfull = ar())
  for (o in ORDER) { r <- res[[o]]; to <- m$EX[[o]]$to; by$S10[, o] <- r$S[, 1]; by$S25[, o] <- r$S[, 2]; by$S50[, o] <- r$S[, 3]; by$m50[, o] <- r$m50
    W <- vapply(seq_along(to), function(k) r$C[[k]][, 3] / (1 - r$S[, 3]), numeric(nd)); if (!is.matrix(W)) W <- matrix(W, nrow = nd); by$Hwin[, o] <- apply(W, 1, ent)
    for (k in seq_along(to)) { de$cif10[, o, to[k]] <- r$C[[k]][, 1]; de$cif25[, o, to[k]] <- r$C[[k]][, 2]; de$cif50[, o, to[k]] <- r$C[[k]][, 3]; de$wshare[, o, to[k]] <- W[, k] } }
  list(by = by, dest = de) }
