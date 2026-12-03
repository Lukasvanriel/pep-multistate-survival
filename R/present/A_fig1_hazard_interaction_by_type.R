# A_fig1_hazard_interaction_by_type.R -- Thread A main-result figure (closing, 2 Dec).
# Headline hazard-scale finding: pooled GDD x disturbance interaction ratio per disturbance type, from the
# "C2 mean per disturbance type" meta-regression (177 routes; R/analysis/2_07a..., fit_meta()). Light harvest is
# the one type whose 95% interval excludes 1 (the null of no interaction); fire, pest and heavy harvest do not.
# House forest-plot style follows R/analysis/3_06_overview.R (theme_bw base 9, vline at null, pointrange,
# filled/open shape for interval excludes/includes the null).
# Run from the project root: Rscript R/present/A_fig1_hazard_interaction_by_type.R
# Outputs: data-output/final/analysis/present/A_fig1_hazard_interaction_by_type.{png,pdf}
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(here) })
source(here::here("R", "config.R"))
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))

OUT <- file.path(RUN_OUT_DIR, "analysis", "present"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

m <- fread(file.path(RUN_OUT_DIR, "analysis", "2_hazard", "2_07a_meta.csv"))
d <- m[model == "C2 mean per disturbance type"]
stopifnot(nrow(d) == 4L)

LAB <- c(distfire = "Fire", distpest = "Pest", distharv_light = "Light harvest", distharv_heavy = "Heavy harvest")
ORD <- c("Fire", "Pest", "Light harvest", "Heavy harvest")
d[, `:=`(type = factor(LAB[term], ORD), excl_null = ratio_lo > 1 | ratio_hi < 1)]

p <- ggplot(d, aes(ratio, type)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = ratio_lo, xmax = ratio_hi, shape = excl_null), size = 0.45, linewidth = 0.5, colour = "#08306b") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_x_log10() +
  labs(x = "GDD x disturbance interaction, pooled ratio (log scale)", y = NULL)

ggsave(file.path(OUT, "A_fig1_hazard_interaction_by_type.png"), p, width = 5, height = 2.6, dpi = 200)
ggsave(file.path(OUT, "A_fig1_hazard_interaction_by_type.pdf"), p, width = 5, height = 2.6, device = grDevices::cairo_pdf)
cat("done:", nrow(d), "types ->", OUT, "\n")
print(d[, .(type, ratio = round(ratio, 3), ratio_lo = round(ratio_lo, 3), ratio_hi = round(ratio_hi, 3), p = round(p, 4), excl_null)])
