# ==============================================================================
# 4_00_draws_compare.R -- Chapter 2 analysis: do the draws generated on THIS machine equal the saved draw file? (diagnostic only; nothing is written into any step)
# Run from the project root:  Rscript R/analysis/4_00_draws_compare.R
# Background (plan Step 3 design (6)): all steps read the 2,000 joint draws from data-output/<RUN_TAG>/analysis/draws/draws_2000_seed20261118.rds, written once in the VM with
# load_model(n_draw = 2000, seed = 20261118, alpha_nonpos = "redraw"). The simulations of Step 3 run on Lukas's computer; in the first run their draws did not match Steps 1-2 for part of
# the routes. Suspected cause: eigenvectors from eigen() have an arbitrary sign that depends on the linear-algebra build (BLAS / LAPACK), so the generated draws differ between machines.
# This script generates the draws here exactly as before (load_model(..., .generate = TRUE), the original generating code) and compares them with the file, per route:
#   max |difference| over all rows (point estimate and 2,000 draws) and parameters, max |difference| in the point-estimate row, identical or not; it also prints R version, platform, BLAS and
#   LAPACK, and the md5 of the file. Reading: point row 0 and draws different = the generated draws differ from the file (the file is used in every step, so nothing is wrong);
#   all routes identical = this machine generates the same draws, and the earlier mismatch had another cause.
# Output: data-output/<RUN_TAG>/analysis/draws/4_00_draws_compare.csv (one row per route)
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R"))
cat(R.version.string, "|", R.version$platform, "\nBLAS:", extSoftVersion()[["BLAS"]], "\nLAPACK:", La_library(), "\n")
stopifnot(file.exists(DRAW_FILE)); cat("draw file:", DRAW_FILE, "\nmd5:", tools::md5sum(DRAW_FILE), "\n")
f <- readRDS(DRAW_FILE); g <- load_model(n_draw = DRAW_NMAX, seed = DRAW_SEED, alpha_nonpos = "redraw", .generate = TRUE)
stopifnot(identical(names(g$PAR), names(f$PAR)), all(vapply(names(f$PAR), function(l) identical(dim(g$PAR[[l]]), dim(f$PAR[[l]])) && identical(colnames(g$PAR[[l]]), colnames(f$PAR[[l]])), logical(1))))
R <- rbindlist(lapply(names(f$PAR), function(l) { a <- g$PAR[[l]]; b <- f$PAR[[l]]
  data.table(route = l, n_draws_differing = sum(rowSums(abs(a - b)) > 0), max_abs_diff = max(abs(a - b)), max_abs_diff_point = max(abs(a[1, ] - b[1, ])), identical = identical(a, b),
             n_redrawn_generated = g$n_redrawn[[l]], n_redrawn_file = f$n_redrawn[[l]]) }))
fwrite(R, file.path(dirname(DRAW_FILE), "4_00_draws_compare.csv"))
cat(sprintf("\nroutes: %d; identical to the file: %d; differing: %d\nmax |difference| over all routes: %.3g; in the point-estimate row: %.3g\n", nrow(R), sum(R$identical), sum(!R$identical), max(R$max_abs_diff), max(R$max_abs_diff_point)))
if (any(!R$identical)) { cat("\nworst routes:\n"); print(R[order(-max_abs_diff)][1:min(10L, .N), .(route, n_draws_differing, max_abs_diff, max_abs_diff_point)]) }
