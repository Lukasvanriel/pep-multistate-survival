# ==============================================================================
# 5_02_boundary.R -- Chapter 2 analysis, section 5 (Step 4), row 2: boreal-temperate boundary and its shift under disturbance (reads only; needs 5_00_simulate.R steady).
# Run from the project root:  Rscript R/analysis/5_02_boundary.R
#
# Question: where is the front, and does disturbance move it? Quantity (plan Step 4 design, rows 2-7 [R2.1-R2.4]): per regime and draw, the GDD where the steady-state share of the thermal group boreal equals that of temperate
#   (pi_boreal = pi_temperate; shares of ALL stands, so regen and pioneers stay in the denominator) [R2.1]. Group share = sum over the group's states, per draw (R/00_groups.R). Steady states as row 1 (undisturbed analytic, the other
#   regimes simulated; GDD grid of 21 points, 0.25 SD, -2.5 ... +2.5; CMI = soil = 0).
# Crossing (my reading of "boundary", stated here): d(z) = pi_boreal - pi_temperate on the grid; the boundary is the FIRST point from the cold end where d goes from > 0 to <= 0, located by linear interpolation between the two grid
#   points. A draw with d <= 0 already at -2.5 is "beyond -2.5"; a draw with d > 0 everywhere is "beyond +2.5"; both are kept (censored) in the percentiles [R2.2]: the boundary is coded -Inf / +Inf and percentiles use the
#   order-statistic definition (type 1, no interpolation), so a percentile can be "beyond -2.5" / "beyond +2.5". Draws with more than one crossing (d changes sign more than twice, counted over all grid intervals) are counted.
# Shift = boundary of the regime minus boundary of the undisturbed process, paired per draw, in SD of GDD and in degree-days (SD x the scaling SD of gdd_3) [R2.3]; defined only for draws where both boundaries are inside the range;
#   the number of draws with a censored boundary in either is reported next to it. Contrasts [R2.4]: each regime minus undisturbed; harvest only minus fire and pest only.
# Uncertainty: point = row 1; median and 2.5 - 97.5 percentiles over the 2,000 draws; for the simulated regimes the spread contains the Monte Carlo noise of 300 stands per draw (interval of the shift: also the noise of the undisturbed
#   analytic is zero, so it is the regime's alone).
# Also: the difference curve pi_boreal - pi_temperate along GDD per regime with its interval (the zone where the interval includes 0 is the balance zone), `zone` = TRUE where it does.
# Checks (5_02_checks.csv; stop if one fails): group sums = sum of the states; second implementation of the crossing agrees for the point estimate and for 200 random draws; draws and points as expected.
# Outputs: data-output/<RUN_TAG>/analysis/5_long_run/5_02_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine_long.R")); options(width = 200)
OUT <- LR_DIR; G <- l5_groups()$thermal; UN <- l5_units(); REG <- LR_REGIMES; Z <- UN$zg; NU <- length(Z); NR <- L5_ND + 1L
sdg <- readRDS(file.path(FIT_DIR, "scaling.rds"))[var == "gdd_3", sd]
CK <- list(); ck <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.table(check = name, ok = isTRUE(ok), detail = as.character(detail)); invisible(ok) }
A <- l5_steady_pi(UN, REG)
ck("array: 2,001 rows x 13 states x 21 points x 5 regimes, all finite, each composition sums to 1", identical(dim(A), c(NR, nS, NU, 5L)) && !anyNA(A) && max(abs(apply(A, c(1, 3, 4), sum) - 1)) < 1e-12, max(abs(apply(A, c(1, 3, 4), sum) - 1)))
D <- array(NA_real_, c(NR, NU, 5L), dimnames = list(NULL, UN$unit, REG)); for (rg in REG) D[, , rg] <- apply(A[, G$boreal, , rg, drop = FALSE], c(1, 3), sum) - apply(A[, G$temperate, , rg, drop = FALSE], c(1, 3), sum)
ck("group difference equals the state sums (boreal minus temperate), undisturbed point estimate", max(abs(D[1, , "undisturbed"] - (A[1, "black_spruce", , "undisturbed"] + A[1, "white_spruce", , "undisturbed"] + A[1, "fir", , "undisturbed"] + A[1, "jack_pine", , "undisturbed"] -
   rowSums(sapply(G$temperate, function(s) A[1, s, , "undisturbed"]))))) < 1e-12)
cross <- function(d) { n <- length(d); if (d[1] <= 0) return(c(b = -Inf, nc = sum(diff(sign(d) > 0) != 0))); nc <- sum(diff(d > 0) != 0); k <- which(d[-n] > 0 & d[-1] <= 0)
  if (!length(k)) return(c(b = Inf, nc = nc)); k <- k[1]; c(b = Z[k] + (Z[k + 1] - Z[k]) * d[k] / (d[k] - d[k + 1]), nc = nc) }
cross2 <- function(d) { s <- which(d <= 0); if (!length(s)) return(Inf); k <- s[1]; if (k == 1L) return(-Inf); Z[k - 1L] + (Z[k] - Z[k - 1L]) * d[k - 1L] / (d[k - 1L] - d[k]) }   # first grid point at or below 0, interpolated with the one before
BD <- array(NA_real_, c(NR, 5L), dimnames = list(NULL, REG)); NC <- BD
for (rg in REG) { r <- vapply(seq_len(NR), function(i) cross(D[i, , rg]), c(b = 0, nc = 0)); BD[, rg] <- r["b", ]; NC[, rg] <- r["nc", ] }
set.seed(1); smp <- c(1L, sample(2:NR, 200)); ck("second implementation of the crossing agrees (point estimate and 200 random draws, all regimes)", all(vapply(REG, function(rg) all(vapply(smp, function(i) { a <- BD[i, rg]; b <- cross2(D[i, , rg]); (is.infinite(a) && is.infinite(b) && a == b) || (is.finite(a) && is.finite(b) && abs(a - b) < 1e-9) || NC[i, rg] > 1 }, TRUE)), TRUE)))
qb <- function(x) c(point = x[1], median = quantile(x[-1], .5, type = 1, names = FALSE), lo = quantile(x[-1], .025, type = 1, names = FALSE), hi = quantile(x[-1], .975, type = 1, names = FALSE))
lab <- function(v) ifelse(is.infinite(v), ifelse(v < 0, "beyond -2.5", "beyond +2.5"), sprintf("%.3f", v))
BR <- rbindlist(lapply(REG, function(rg) { x <- BD[, rg]; q <- qb(x); y <- x[-1]
  data.table(regime = rg, n_draws = length(y), n_crossing_in_range = sum(is.finite(y)), n_beyond_cold_end = sum(y == -Inf), n_beyond_warm_end = sum(y == Inf), n_more_than_one_crossing = sum(NC[-1, rg] > 1),
             point_sd = q["point"], median_sd = q["median"], lo_sd = q["lo"], hi_sd = q["hi"], point_label = lab(q["point"]), median_label = lab(q["median"]), lo_label = lab(q["lo"]), hi_label = lab(q["hi"]),
             median_in_range_only_sd = if (any(is.finite(y))) median(y[is.finite(y)]) else NA_real_) }))
BR[, c("point_dd", "median_dd", "lo_dd", "hi_dd") := lapply(.SD, function(v) v * sdg), .SDcols = c("point_sd", "median_sd", "lo_sd", "hi_sd")]
sh <- function(a, b, nm) { x <- BD[, a] - BD[, b]; ok <- is.finite(BD[, a]) & is.finite(BD[, b]); y <- x[-1][ok[-1]]; n_cens <- sum(!ok[-1])
  data.table(contrast = nm, n_draws_both_in_range = length(y), n_censored_either = n_cens, point_sd = if (ok[1]) x[1] else NA_real_, median_sd = if (length(y)) median(y) else NA_real_, lo_sd = if (length(y) > 1) quantile(y, .025, names = FALSE) else NA_real_,
             hi_sd = if (length(y) > 1) quantile(y, .975, names = FALSE) else NA_real_, share_draws_shift_negative = if (length(y)) mean(y < 0) else NA_real_) }
SH <- rbindlist(c(lapply(setdiff(REG, "undisturbed"), function(rg) sh(rg, "undisturbed", paste(rg, "minus undisturbed"))), list(sh("harvest", "fire_pest", "harvest minus fire_pest"))))
SH[, c("point_dd", "median_dd", "lo_dd", "hi_dd") := lapply(.SD, function(v) v * sdg), .SDcols = c("point_sd", "median_sd", "lo_sd", "hi_sd")]
CV <- rbindlist(lapply(REG, function(rg) { r <- do.call(rbind, lapply(seq_len(NU), function(u) l5_qs(D[, u, rg]))); data.table(regime = rg, unit = UN$unit, zg = Z, as.data.table(r), zone = r[, "lo"] <= 0 & r[, "hi"] >= 0) }))
ck_t <- rbindlist(CK); fwrite(ck_t, file.path(OUT, "5_02_checks.csv")); print(ck_t[, .(check = substr(check, 1, 120), ok)]); if (!all(ck_t$ok)) stop("5_02: a check failed")
fwrite(BR, file.path(OUT, "5_02_boundary_by_regime.csv")); fwrite(SH, file.path(OUT, "5_02_shift.csv")); fwrite(CV, file.path(OUT, "5_02_difference_curve.csv"))
cat("\nboundary (SD of GDD; point estimate | median [2.5%, 97.5%] over draws; draws with a crossing in range of 2,000)\n")
print(BR[, .(regime, point = point_label, median = median_label, lo = lo_label, hi = hi_label, in_range = n_crossing_in_range, cold = n_beyond_cold_end, warm = n_beyond_warm_end, multi = n_more_than_one_crossing)])
cat("\nshift of the boundary (SD of GDD and degree-days), draws with both boundaries in range\n"); print(SH[, .(contrast, n = n_draws_both_in_range, censored = n_censored_either, point = round(point_sd, 3), median = round(median_sd, 3), lo = round(lo_sd, 3), hi = round(hi_sd, 3), median_dd = round(median_dd, 0))])
