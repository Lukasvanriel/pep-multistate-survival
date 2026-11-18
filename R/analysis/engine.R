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
load_model <- function(n_draw = 100L, seed = 20261117L) {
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
    X <- rbind(pe, sweep(matrix(rnorm(n_draw * length(nm)), n_draw) %*% t(L), 2, pe, "+")); colnames(X) <- nm; stopifnot(all(X[, "alpha"] > 0))
    PAR[[lb]] <- cbind(X, b0y = X[, "(Intercept)"] - X[, "alpha"] * log(10)) }
  EX <- lapply(S, function(o) { lb <- trow[from == o][order(match(to, ORDER)), label]; list(lb = lb, to = match(sub(".*->", "", lb), S)) }); names(EX) <- S
  list(PAR = PAR, EX = EX, modelled = modelled, pooled = pooled)
}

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
