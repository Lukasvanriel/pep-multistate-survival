suppressPackageStartupMessages({ library(data.table); library(here) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
N_DRAW <- 50L; N_STANDS <- 1000L
m <- load_model(n_draw = N_DRAW, seed = 20261117L, alpha_nonpos = "redraw")
cat("model loaded\n")

run1 <- function(start, zg, dist, gam, pn) {
  scn <- proc_scn(zg = zg, dist = dist, d = 0, gam = gam)
  r <- proc_run(m, scn = scn, n = N_STANDS, starts = start, reduce = reduce_process)
  w <- r$res[[start]]$pw
  p <- w[, pn, "50"] / N_STANDS
  list(point = p[1], draws = p[-1])
}
DD <- function(d_g0, d_g1, u_g0, u_g1) {
  pt <- 100 * ((d_g1$point - d_g0$point) - (u_g1$point - u_g0$point))
  dr <- 100 * ((d_g1$draws - d_g0$draws) - (u_g1$draws - u_g0$draws))
  c(point = pt, median = median(dr), lo = quantile(dr,.025,names=FALSE), hi = quantile(dr,.975,names=FALSE))
}

cat("\n### CELL 1: regen start, 'boreal before temperate', heavy harvest, GDD+1 (largest regen cell, point=-8.4 in table) ###\n")
start <- "regen"; pn <- "boreal before temperate"; dist <- "harv_heavy"
d_g0_g1 <- run1(start, 0, dist, 1, pn); d_g1_g1 <- run1(start, 1, dist, 1, pn); d_g1_g0 <- run1(start, 1, dist, 0, pn)
u_g0 <- run1(start, 0, "none", 1, pn); u_g1 <- run1(start, 1, "none", 1, pn)
r1 <- DD(d_g0_g1, d_g1_g1, u_g0, u_g1); cat("gamma=1:\n"); print(round(r1,2))
r0 <- DD(d_g0_g1, d_g1_g0, u_g0, u_g1); cat("gamma=0:\n"); print(round(r0,2))
cat(sprintf("fraction remaining: %.1f%%\n", 100*r0["point"]/r1["point"]))

cat("\n### CELL 2: fir start, 'regen before temperate', heavy harvest, GDD+1 (point=5.6 in table) ###\n")
start <- "fir"; pn <- "regen before temperate"; dist <- "harv_heavy"
d_g0_g1b <- run1(start, 0, dist, 1, pn); d_g1_g1b <- run1(start, 1, dist, 1, pn); d_g1_g0b <- run1(start, 1, dist, 0, pn)
u_g0b <- run1(start, 0, "none", 1, pn); u_g1b <- run1(start, 1, "none", 1, pn)
r1b <- DD(d_g0_g1b, d_g1_g1b, u_g0b, u_g1b); cat("gamma=1:\n"); print(round(r1b,2))
r0b <- DD(d_g0_g1b, d_g1_g0b, u_g0b, u_g1b); cat("gamma=0:\n"); print(round(r0b,2))
cat(sprintf("fraction remaining: %.1f%%\n", 100*r0b["point"]/r1b["point"]))
