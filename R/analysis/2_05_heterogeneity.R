# ==============================================================================
# 2_05_heterogeneity.R -- Chapter 2 analysis, section 2 (Step 1: the hazard), row 5: do the GDD, CMI and soil effects differ between transitions?
# Run from the project root:  Rscript R/analysis/2_05_heterogeneity.R
#
# Question: is the effect (log HR per SD) the same for all routes, or does it differ? Unit: one pooled log HR with its Rubin SE per route (hazard_ratios_final.csv).
# Choices (Lukas, 18 Nov 2026): (1) test of a common effect = multilevel random-effects model without moderator (as R/12: metafor::rma.mv, REML, t tests, crossed random
#   effects origin, destination, route), reporting Q (df = k - 1, p), tau^2 (total and per random effect) and I^2 per covariate; (2) moderators, each tested for
#   "any difference between the groups" (QM, intercept model) with tau^2 and I^2 remaining: type of move, origin thermal group, origin shade-tolerance group
#   (other_temperate none), thermal group pair, tolerance group pair; each with the no-moderator model on the same routes for comparison; (3) variance partition of tau^2
#   into origin, destination and route; (4) all routes (89 / 90 / 90), no "robust" subset (the Rubin SE already down-weights sparse routes); (5) the fit function is in
#   the engine (fit_meta); (6) table plus variance-partition chart.
# I^2 = share of the total variance (typical sampling variance + tau^2) that is between-route (Higgins-Thompson typical variance, weights 1/vi).
# Checks (script stops otherwise): 89 / 90 / 90 routes; the class-means model reproduces R/12 A1 (synthesis_final.csv) estimates (1e-6).
# Outputs: data-output/<RUN_TAG>/analysis/2_hazard/2_05_*
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
OUT <- file.path(RUN_OUT_DIR, "analysis", "2_hazard"); options(width = 200)
lab <- function(x) gsub("_", " ", x)
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))
COV <- c(per_sd_gdd_3 = "GDD", per_sd_cmi_gs = "CMI", per_sd_soil_pc1 = "soil PC1")

hr <- fread(file.path(RESULTS_DIR, sprintf("hazard_ratios_%s.csv", RUN_TAG)))[contrast %in% names(COV)]
stopifnot(hr[contrast == "per_sd_gdd_3", .N] == 89L, hr[contrast == "per_sd_cmi_gs", .N] == 90L, hr[contrast == "per_sd_soil_pc1", .N] == 90L)
hr[, c("from", "to") := tstrsplit(label, "->", fixed = TRUE)]
hr[, `:=`(yi = log_hr, vi = se^2, move = fcase(from == "regen", "regen_exit", to == "regen", "to_regen", default = "between"),
          thermal = GRP[from], tolerance = TOL_GROUP[from], thermal_pair = paste(GRP[from], GRP[to], sep = ">"), tolerance_pair = paste(TOL_GROUP[from], TOL_GROUP[to], sep = ">"))]
hr[is.na(TOL_GROUP[from]) | is.na(TOL_GROUP[to]), tolerance_pair := NA_character_]
MODS <- list(`type of move` = "move", `origin thermal group` = "thermal", `origin shade tolerance` = "tolerance", `thermal group pair` = "thermal_pair", `tolerance group pair` = "tolerance_pair")

s2typ <- function(vi) { w <- 1 / vi; (length(vi) - 1) * sum(w) / (sum(w)^2 - sum(w^2)) }   # Higgins-Thompson typical sampling variance
summ <- function(m, d, covn, modn, same = NA_character_) { s2 <- s2typ(d$vi); sg <- setNames(m$sigma2, c("origin", "destination", "route")); tau2 <- sum(sg)
  data.table(covariate = covn, moderator = modn, k = m$k, df_mod = if (is.null(m$QMdf)) NA_real_ else m$QMdf[1], QM_F = if (modn == "none") NA_real_ else m$QM, QM_p = if (modn == "none") NA_real_ else m$QMp,
             Q = m$QE, Q_df = m$k - m$p, Q_p = m$QEp, tau2 = tau2, tau2_origin = sg[["origin"]], tau2_destination = sg[["destination"]], tau2_route = sg[["route"]],
             sampling_var = s2, I2 = tau2 / (tau2 + s2), I2_origin = sg[["origin"]] / (tau2 + s2), I2_destination = sg[["destination"]] / (tau2 + s2), I2_route = sg[["route"]] / (tau2 + s2),
             sd_true = sqrt(tau2), range_lo = NA_real_, range_hi = NA_real_) }
res <- list(); fits0 <- list()
for (cv in names(COV)) {
  d <- hr[contrast == cv]; m0 <- fit_meta(d); fits0[[cv]] <- m0
  r0 <- summ(m0, d, COV[[cv]], "none"); r0[, `:=`(mean_loghr = as.numeric(m0$b), range_lo = exp(as.numeric(m0$b) - 1.96 * sqrt(tau2)), range_hi = exp(as.numeric(m0$b) + 1.96 * sqrt(tau2)),
                                                    same_routes_tau2_none = tau2, subset_note = "all routes")]; res[[length(res) + 1]] <- r0
  for (mn in names(MODS)) { v <- MODS[[mn]]; dd <- d[!is.na(get(v))]; dd[, g := factor(get(v))]
    mm <- tryCatch(fit_meta(dd, mods = ~ g), error = function(e) e)
    if (inherits(mm, "error")) { cat("FAILED", COV[[cv]], mn, ":", conditionMessage(mm), "\n"); next }
    mz <- if (nrow(dd) == nrow(d)) m0 else fit_meta(dd)
    r <- summ(mm, dd, COV[[cv]], mn); r[, `:=`(same_routes_tau2_none = sum(mz$sigma2), subset_note = sprintf("%d routes, %d groups", nrow(dd), nlevels(dd$g)))]; res[[length(res) + 1]] <- r } }
tb <- rbindlist(res, fill = TRUE); tb[, covariate := factor(covariate, levels = COV)]
tb[, moderator := factor(moderator, levels = c("none", names(MODS)))]; setorder(tb, covariate, moderator)

# ---- check: the class-means model reproduces R/12 A1 (all routes) -----------------------------------------------------------------------------------------------
sy <- fread(file.path(RESULTS_DIR, sprintf("synthesis_%s.csv", RUN_TAG)))
for (cv in names(COV)) { d <- hr[contrast == cv]; d[, g := factor(move)]; mm <- fit_meta(d, mods = ~ g - 1)
  o <- sy[model == sprintf("A1_%s_class_means", c(per_sd_gdd_3 = "gdd", per_sd_cmi_gs = "cmi", per_sd_soil_pc1 = "soil")[[cv]]) & subset == "all"]
  stopifnot(nrow(o) == 3L, max(abs(as.numeric(mm$b) - o$est[match(sub("^g", "", rownames(mm$b)), sub("^class", "", o$term))])) < 1e-6) }
cat("check passed: class-means model reproduces R/12 A1 (all three covariates)\n")
fwrite(tb, file.path(OUT, "2_05_heterogeneity.csv"))

# ---- variance partition ---------------------------------------------------------------------------------------------------------------------------------------
vp <- tb[moderator == "none", .(covariate, `sampling error` = sampling_var, origin = tau2_origin, destination = tau2_destination, `route-specific` = tau2_route)]
vl <- melt(vp, id.vars = "covariate", variable.name = "part", value.name = "var"); vl[, share := var / sum(var), by = covariate]
vl[, part := factor(part, levels = rev(c("sampling error", "origin", "destination", "route-specific")))]; setorder(vl, covariate, part)
fwrite(vl, file.path(OUT, "2_05_variance_partition.csv"))
pc <- ggplot(vl, aes(share, covariate, fill = part)) + geom_col(width = 0.6, colour = "white") +
  geom_text(aes(label = ifelse(share >= 0.04, sprintf("%.0f%%", 100 * share), "")), position = position_stack(vjust = 0.5), size = 2.8, colour = "white") +
  scale_fill_manual(values = c(`sampling error` = "grey65", origin = "#1B9E77", destination = "#D95F02", `route-specific` = "#7570B3"), breaks = c("origin", "destination", "route-specific", "sampling error"), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) + scale_y_discrete(limits = unname(rev(COV))) +
  labs(x = "share of the total variance of the estimates", y = NULL, title = "Where the differences between routes come from",
       subtitle = "sampling error = uncertainty of each route's estimate; the other parts are real differences between routes") + theme(legend.position = "bottom")
ggsave(file.path(OUT, "2_05_variance_partition.png"), pc, width = 7, height = 3, dpi = 300); ggsave(file.path(OUT, "2_05_variance_partition.pdf"), pc, width = 7, height = 3, device = cairo_pdf)

# ---- console --------------------------------------------------------------------------------------------------------------------------------------------------
print(tb[moderator == "none", .(covariate, k, mean_HR = exp(mean_loghr), Q, Q_df, Q_p, tau2, sd_true, I2, range_lo, range_hi)], digits = 3)
print(tb[, .(covariate, moderator, k, QM_F, QM_p, tau2, tau2_same_routes_none = same_routes_tau2_none, I2, Q_p)], digits = 3, nrows = 100)
print(vl, digits = 3)
