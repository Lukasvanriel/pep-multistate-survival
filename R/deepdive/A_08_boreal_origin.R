suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub), move = factor(class, levels = c("between", "to_regen", "regen_exit")))]
inp[, th_from := GRP[from]]
inp[, boreal_origin := factor(fifelse(th_from == "boreal", "boreal_origin", "other_origin"), levels = c("other_origin", "boreal_origin"))]

het <- function(mm, dat) { sg <- setNames(mm$sigma2, c("origin","destination","route","estimate")[seq_along(mm$sigma2)]); tau2 <- sum(sg)
  w <- 1/dat$vi; s2 <- (length(dat$vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)); list(tau2 = tau2, I2 = tau2 / (tau2 + s2)) }

run <- function(d, label) {
  cat("\n===", label, "(k=", nrow(d), ") ===\n")
  print(d[, .N, by = boreal_origin])
  m1 <- fit_meta(d, mods = ~ boreal_origin - 1); m2 <- fit_meta(d, mods = ~ boreal_origin)
  g <- data.table(term = rownames(m1$b), est=m1$b[,1], ratio = exp(m1$b[,1]), ratio_lo = exp(m1$ci.lb), ratio_hi = exp(m1$ci.ub), p = m1$pval)
  print(g)
  cat(sprintf("difference test: QM=%.3f df=%d p=%.4f\n", m2$QM, m2$m, m2$QMp))
}

run(inp[move == "between" & dist == "harv_light"], "between-states, light harvest only")
run(inp[dist == "harv_light"], "ALL move types, light harvest only")
run(inp[move == "between" & dist == "harv_heavy"], "between-states, heavy harvest (for comparison)")

cat("\n--- fir specifically: origin=fir vs destination=fir, between-states, light harvest ---\n")
bl <- inp[move == "between" & dist == "harv_light"]
print(bl[from == "fir", .(label, ratio = round(exp(yi),2))])
print(bl[to == "fir", .(label, ratio = round(exp(yi),2))])
