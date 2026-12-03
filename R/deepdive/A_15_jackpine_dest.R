suppressPackageStartupMessages({ library(data.table); library(here); library(metafor) })
source(here::here("R", "analysis", "engine.R")); source(here::here("R", "00_groups.R"))
inp <- fread(file.path(RESULTS_DIR, sprintf("synthesis_inputs_%s.csv", RUN_TAG)))[block == "C_interaction"]
inp[, `:=`(yi = log_hr, vi = se^2, dist = factor(sub))]
jp <- inp[from == "jack_pine"]
cat("all jack_pine-origin routes in the interaction dataset:\n")
print(jp[, .(label, to, dist, ratio=round(exp(yi),2), se=round(sqrt(vi),2))][order(to,dist)])
cat("\nunique destinations from jack_pine:", paste(unique(jp$to), collapse=", "), "\n")
