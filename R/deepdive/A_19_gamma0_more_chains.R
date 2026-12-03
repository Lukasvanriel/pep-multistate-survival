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
test_cell <- function(label, start, zg, dist, pn) {
  cat(sprintf("\n### %s ###\n", label))
  d_g0_g1 <- run1(start, 0, dist, 1, pn); d_g1_g1 <- run1(start, zg, dist, 1, pn); d_g1_g0 <- run1(start, zg, dist, 0, pn)
  u_g0 <- run1(start, 0, "none", 1, pn); u_g1 <- run1(start, zg, "none", 1, pn)
  r1 <- DD(d_g0_g1, d_g1_g1, u_g0, u_g1); cat("gamma=1:\n"); print(round(r1,2))
  r0 <- DD(d_g0_g1, d_g1_g0, u_g0, u_g1); cat("gamma=0:\n"); print(round(r0,2))
  cat(sprintf("fraction remaining: %.1f%%\n", 100*r0["point"]/r1["point"]))
}

test_cell("regen, LIGHT harvest, 'boreal before temperate', GDD+1 (table point=-8.4)", "regen", 1, "harv_light", "boreal before temperate")
test_cell("fir, LIGHT harvest, 'pioneer before temperate', GDD+1 (table point=-2.8, d=40 in table but using d=0 here for consistency)", "fir", 1, "harv_light", "pioneer before temperate")
test_cell("fir, HEAVY harvest, 'regen before temperate', GDD-1 (table point=-1.3, opposite sign of earlier GDD+1 test)", "fir", -1, "harv_heavy", "regen before temperate")
