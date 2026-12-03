# ==============================================================================
# A_22_gamma0_flagged_cells.R -- Thread A deep-dive, open item 3 (2 Dec).
# Filters the full real-vs-gamma0 comparison (A_20_gddx_gamma0_comparison.R output) down to cells flagged as a
#   real effect, not noise: |median interaction| / mc_bound_median >= 3 (the threshold already used informally
#   for black_spruce/fire in section 2.4). Summarizes the shrink / sign-reverse / amplify pattern distribution,
#   by disturbance type, for composition (occupancy) and pathway (joint probability, reportable cells only).
# Result: no single mechanism -- all three patterns occur at double-digit-percent frequency in every disturbance
#   type. See docs/deepdive/A_additivity.md section 2.6 for the full table.
# Run from the project root (reads only, after A_20_gddx_gamma0_comparison.R): Rscript R/deepdive/A_22_gamma0_flagged_cells.R
# Outputs: data-output/final/analysis/4_process/A_22_flagged_{composition,pathway}.csv
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
# moved 2 Dec (Thread A closing): real tables stay in 4_process (read-only); gamma0 tables and this script's
# own output now live under deepdive/A, alongside 4_00_simulate_gamma0.R's sim files and A_20's other outputs.
IN_REAL <- "data-output/final/analysis/4_process"
OUT <- "data-output/final/analysis/deepdive/A"
THRESH <- 3  # |median| / mc_bound_median >= 3: "real" convention already used in this thread (fire 3-10x = real; pest 2-4x = negligible)

# ---- composition (occupancy), all 13 starts x 13 destinations x 3 horizons ----
rc <- fread(file.path(IN_REAL, "4_02_gddx_by_state.csv"))[quantity=="interaction"]
gc <- fread(file.path(OUT, "4_02_gddx_by_state_gamma0.csv"))[quantity=="interaction"]
rc[, flag_ratio := abs(median) / mc_bound_median]
rc_f <- rc[flag_ratio >= THRESH]
cmp_c <- merge(rc_f[, .(type,d,gdd,start,dest,horizon, median_real=median, flag_ratio)],
               gc[, .(type,d,gdd,start,dest,horizon, median_gamma0=median)], by=c("type","d","gdd","start","dest","horizon"))
cmp_c[, pct_remaining := 100*median_gamma0/median_real]
cmp_c[, pattern := fifelse(sign(median_real)!=sign(median_gamma0), "sign_reverses",
                    fifelse(abs(median_gamma0) < abs(median_real), "shrinks_toward_0", "amplifies"))]
cat("=== COMPOSITION: flagged cells (|median|/mc_bound_median >=", THRESH, ") ===\n")
cat("total flagged:", nrow(cmp_c), "of", nrow(rc), "cells\n")
print(cmp_c[, .N, by=.(type,pattern)][order(type,pattern)])
cat("\noverall pattern %:\n"); print(cmp_c[, .(N=.N, pct=100*.N/nrow(cmp_c)), by=pattern][order(-N)])
cat("\nmedian pct_remaining by type (sign-reversal cells excluded from this summary):\n")
print(cmp_c[pattern!="sign_reverses", .(median_pct_remaining=median(pct_remaining), n=.N), by=type])

# ---- pathway (joint probability), all 13 starts x cells x 3 horizons, reportable only ----
rp <- fread(file.path(IN_REAL, "4_04_gddx_by_state.csv"))[quantity=="interaction" & measure=="joint" & reportable==1]
gp <- fread(file.path(OUT, "4_04_gddx_by_state_gamma0.csv"))[quantity=="interaction" & measure=="joint"]
rp[, flag_ratio := abs(median) / mc_bound_median]
rp_f <- rp[flag_ratio >= THRESH]
cmp_p <- merge(rp_f[, .(type,d,gdd,start,route,target,horizon, median_real=median, flag_ratio)],
               gp[, .(type,d,gdd,start,route,target,horizon, median_gamma0=median)], by=c("type","d","gdd","start","route","target","horizon"))
cmp_p[, pct_remaining := 100*median_gamma0/median_real]
cmp_p[, pattern := fifelse(sign(median_real)!=sign(median_gamma0), "sign_reverses",
                    fifelse(abs(median_gamma0) < abs(median_real), "shrinks_toward_0", "amplifies"))]
cat("\n\n=== PATHWAY (joint): flagged, reportable cells (|median|/mc_bound_median >=", THRESH, ") ===\n")
cat("total flagged:", nrow(cmp_p), "of", nrow(rp), "reportable cells\n")
print(cmp_p[, .N, by=.(type,pattern)][order(type,pattern)])
cat("\noverall pattern %:\n"); print(cmp_p[, .(N=.N, pct=100*.N/nrow(cmp_p)), by=pattern][order(-N)])
cat("\nmedian pct_remaining by type (sign-reversal cells excluded):\n")
print(cmp_p[pattern!="sign_reverses", .(median_pct_remaining=median(pct_remaining), n=.N), by=type])

cat("\n\n=== which starts dominate the flagged, non-shrinking (amplify+reverse) cells? ===\n")
print(rbind(cmp_c[pattern!="shrinks_toward_0", .(scale="composition", .N), by=start], cmp_p[pattern!="shrinks_toward_0", .(scale="pathway", .N), by=start])[order(-N)][1:15])

fwrite(cmp_c, file.path(OUT, "A_22_flagged_composition.csv")); fwrite(cmp_p, file.path(OUT, "A_22_flagged_pathway.csv"))
