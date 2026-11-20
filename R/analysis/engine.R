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
DIST_TERMS <- list(fire = c("fire_f", "gdd_x_fire", "tsd_fire"), pest = c("pest_f", "gdd_x_pest", "tsd_pest"),
                   harv_light = c("harv_light", "gdd_x_harv_light", "tsd_harv_light"), harv_heavy = c("harv_heavy", "gdd_x_harv_heavy", "tsd_harv_heavy"))
stay_curve <- function(m, o, a = 0, zg = 0, zc = 0, zs = 0, dist = "none", h = 0.1, tmax = 50, rows = NULL) {
  nst <- as.integer(round(tmax / h)); TG <- (0:nst) * h; UM <- (TG[-1] + TG[-(nst + 1)]) / 2
  ex <- m$EX[[o]]$lb; nr <- if (is.null(rows)) nrow(m$PAR[[1]]) else length(rows)
  if (!length(ex)) return(list(t = TG, S = matrix(1, nr, nst + 1)))
  Hs <- 0
  for (lb in ex) { X <- m$PAR[[lb]]; if (!is.null(rows)) X <- X[rows, , drop = FALSE]
    eta <- X[, "b0y"] + gcol(X, "z_gdd_3") * zg + gcol(X, "z_cmi_gs") * zc + gcol(X, "z_soil_pc1") * zs
    pw <- outer(X[, "alpha"], a + TG, function(al, tt) tt^al); inc <- pw[, -1, drop = FALSE] - pw[, -(nst + 1), drop = FALSE]
    tm <- DIST_TERMS[[dist]]
    if (dist != "none" && tm[1] %in% colnames(X)) { eta <- eta + X[, tm[1]] + gcol(X, tm[2]) * zg
      Hs <- Hs + exp(outer(eta, rep(1, nst)) + outer(gcol(X, tm[3]), f_tsd(UM))) * inc } else Hs <- Hs + exp(eta) * inc }
  Hc <- t(matrix(apply(Hs, 1, cumsum), ncol = nr)); S <- cbind(1, exp(-Hc))
  stopifnot(all(is.finite(S)), max(S[, -1] - S[, -ncol(S)]) <= 1e-12, min(S) >= 0, max(S) <= 1 + 1e-12)
  list(t = TG, S = S) }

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
  list(p = cum, cif = cif, T = hi, S_T = ST) }
# alphas (A) and rates (R) of the origin's exits for the parameter rows `rows` of load_model() (draws x exits)
pars_of <- function(m, o, rows) { X <- lapply(m$EX[[o]]$lb, function(lb) m$PAR[[lb]][rows, , drop = FALSE])
  list(A = do.call(cbind, lapply(X, function(x) x[, "alpha"])), R = do.call(cbind, lapply(X, function(x) exp(x[, "b0y"])))) }
# all 13 origins, all parameter rows (row 1 = point estimate), in tasks origin x chunk of rows (parallel). Returns lists named by origin: P (draws x exits), CIF (draws x exits x horizons), T, S_T (per draw).
share_draws <- function(m, chunk = 250L, cores = max(1L, min(parallel::detectCores() - 1L, 6L))) {
  nd <- nrow(m$PAR[[1]]); ch <- split(seq_len(nd), ceiling(seq_len(nd) / chunk)); TK <- data.table::CJ(o = ORDER, c = seq_along(ch), sorted = FALSE)
  R1 <- parallel::mclapply(seq_len(nrow(TK)), function(i) try({ rows <- ch[[TK$c[i]]]; pr <- pars_of(m, TK$o[i], rows); res <- lapply(seq_along(rows), function(k) share_one(pr$A[k, ], pr$R[k, ]))
    list(p = do.call(rbind, lapply(res, `[[`, "p")), cif = aperm(simplify2array(lapply(res, `[[`, "cif")), c(3, 1, 2)), T = vapply(res, `[[`, 0, "T"), S_T = vapply(res, `[[`, 0, "S_T")) }, silent = TRUE),
    mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(R1, function(x) inherits(x, "try-error") || !is.list(x), TRUE); if (any(bad)) stop("share_draws: integration failed for: ", paste(unique(TK$o[bad]), collapse = ", "), "\n", R1[bad][[1]])
  P <- CIF <- TT <- ST <- list()
  for (o in ORDER) { z <- R1[which(TK$o == o)]; P[[o]] <- do.call(rbind, lapply(z, `[[`, "p")); TT[[o]] <- unlist(lapply(z, `[[`, "T")); ST[[o]] <- unlist(lapply(z, `[[`, "S_T"))
    K <- dim(z[[1]]$cif)[2]; CIF[[o]] <- array(NA_real_, c(nd, K, length(SHARE_HOR))); r0 <- 0L
    for (x in z) { n <- dim(x$cif)[1]; CIF[[o]][r0 + seq_len(n), , ] <- x$cif; r0 <- r0 + n }; stopifnot(!anyNA(CIF[[o]]), nrow(P[[o]]) == nd) }
  list(P = P, CIF = CIF, T = TT, S_T = ST) }
