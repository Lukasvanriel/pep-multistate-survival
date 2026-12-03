suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
t0 <- Sys.time()
N_DRAW <- 50L; N_STANDS <- 1000L
m <- load_model(n_draw = N_DRAW, seed = 20261117L, alpha_nonpos = "redraw")
cat("model loaded\n")

pn <- "regen before temperate"
run1 <- function(zg, dist, gam) {
  scn <- proc_scn(zg = zg, dist = dist, d = 0, gam = gam)
  r <- proc_run(m, scn = scn, n = N_STANDS, starts = "black_spruce", reduce = reduce_process)
  w <- r$res[["black_spruce"]]$pw   # (n_draw+1) x npairs x 3 horizons
  p <- w[, pn, "50"] / N_STANDS
  list(point = p[1], draws = p[-1])
}

cat("running disturbed fire, gam=1, zg=0 ...\n"); d1_g0_g1 <- run1(0, "fire", 1)
cat("running disturbed fire, gam=1, zg=1 ...\n"); d1_g1_g1 <- run1(1, "fire", 1)
cat("running disturbed fire, gam=0, zg=1 ...\n"); d1_g1_g0 <- run1(1, "fire", 0)
cat("running undisturbed, zg=0 ...\n");            u_g0     <- run1(0, "none", 1)
cat("running undisturbed, zg=1 ...\n");            u_g1     <- run1(1, "none", 1)

# interaction (pp) = [disturbed(zg=1) - disturbed(zg=0)] - [undisturbed(zg=1) - undisturbed(zg=0)]
DD <- function(d_g0, d_g1, u_g0, u_g1) {
  pt <- 100 * ((d_g1$point - d_g0$point) - (u_g1$point - u_g0$point))
  dr <- 100 * ((d_g1$draws - d_g0$draws) - (u_g1$draws - u_g0$draws))
  c(point = pt, median = median(dr), lo = quantile(dr, .025, names=FALSE), hi = quantile(dr, .975, names=FALSE))
}

cat("\n=== gamma=1 (fitted model): interaction for black_spruce; regen before temperate; fire; h=50 ===\n")
r1 <- DD(d1_g0_g1, d1_g1_g1, u_g0, u_g1); print(round(r1, 2))

cat("\n=== gamma=0 (GDDxfire terms zeroed): same quantity ===\n")
r0 <- DD(d1_g0_g1, d1_g1_g0, u_g0, u_g1); print(round(r0, 2))

cat(sprintf("\nFraction of gamma=1 interaction remaining under gamma=0: %.1f%%\n", 100 * r0["point"] / r1["point"]))
cat(sprintf("elapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units="mins"))))
