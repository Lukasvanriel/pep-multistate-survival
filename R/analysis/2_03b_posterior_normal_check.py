# 2_03b_posterior_normal_check.py   (Python, no R; run from the project root; ~1 min)
# Step 1, row 3 addendum (Lukas, 18 Nov 2026): is the multivariate normal used for the posterior draws (Rubin's pooled mean and total
# covariance T, pooled_final_final_cov.rds) an adequate approximation of the actual pooled posterior?
# Actual pooled posterior per parameter = equal-weight mixture of the exact INLA marginals of the transition's 30 used fits
# (extras_final_m*.rds: marg_alpha, marg_fixed; used fits from fit_validity_final.csv). Compared with N(mean_T, sd_T) per parameter:
# differences in the 2.5% / 50% / 97.5% quantiles in units of sd_T, ratio of SDs, skewness of the mixture.
# Limits: marginals only (the joint shape cannot be checked: per-fit samples were not saved); INLA marginals have ~43 grid points.
# Needs the Python package 'rdata' (pip install rdata) and numpy/pandas.
import os, warnings
import numpy as np, pandas as pd, rdata
warnings.filterwarnings("ignore")
D = "data-output/final/"; OUT = D + "analysis/2_hazard/"
fv = pd.read_csv(D + "results/fit_validity_final.csv"); fv = fv[fv.used]
M = {}
for m, g in fv.groupby("m"):
    fn = D + (f"fits/extras_final_m{m:02d}.rds" if os.path.exists(D + f"fits/extras_final_m{m:02d}.rds") else f"fits/extras_final_m{m}.rds")
    x = rdata.read_rds(fn)["fits"]
    for lb in g.label:
        v = x[lb]; r = {"alpha": np.asarray(v["marg_alpha"], dtype=float)}
        for k, a in v["marg_fixed"].items(): r[str(k)] = np.asarray(a, dtype=float)
        M.setdefault(lb, []).append(r)
cv = rdata.read_rds(D + "results/pooled_final_final_cov.rds")
rows = []
for lb, fits in M.items():
    c = cv[lb]; T = np.asarray(c["T"], float)
    names = [str(n) for n in np.asarray(c["T"].coords[c["T"].dims[0]].values)]
    mean = pd.Series(np.asarray(c["mean"], float), index=names)
    for p in fits[0].keys():
        if p not in names: continue
        i = names.index(p); mu = mean[p]; sd = np.sqrt(T[i, i])
        lo = min(a[p][:, 0].min() for a in fits); hi = max(a[p][:, 0].max() for a in fits)
        grid = np.linspace(lo, hi, 4000); dens = np.zeros_like(grid)
        for a in fits:
            o = np.argsort(a[p][:, 0]); xx, yy = a[p][o, 0], np.clip(a[p][o, 1], 0, None)
            yi = np.interp(grid, xx, yy, left=0, right=0); z = np.trapz(yi, grid)
            if z > 0: dens += yi / z
        dens /= len(fits)
        cdf = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(grid))]); cdf /= cdf[-1]
        q = lambda pr: np.interp(pr, cdf, grid)
        mm = np.trapz(grid * dens, grid); msd = np.sqrt(np.trapz((grid - mm) ** 2 * dens, grid)); sk = np.trapz(((grid - mm) / msd) ** 3 * dens, grid)
        rows.append(dict(label=lb, param=p, n_fits=len(fits), mean_T=mu, sd_T=sd, mean_mix=mm, sd_mix=msd, skew_mix=sk,
                         d_q025=(q(.025) - (mu - 1.96 * sd)) / sd, d_q50=(q(.5) - mu) / sd, d_q975=(q(.975) - (mu + 1.96 * sd)) / sd, sd_ratio=msd / sd))
R = pd.DataFrame(rows)
R["type"] = np.where(R.param == "alpha", "alpha", np.where(R.param == "(Intercept)", "intercept", "coefficient"))
R["max_tail_diff_sd"] = R[["d_q025", "d_q975"]].abs().max(axis=1)
assert R.label.nunique() == 90 and (R.n_fits == 30).all()
R.sort_values(["label", "param"]).to_csv(OUT + "2_03b_posterior_normal_check.csv", index=False)
S = R.groupby("type").agg(n=("max_tail_diff_sd", "size"), median=("max_tail_diff_sd", "median"), p90=("max_tail_diff_sd", lambda s: s.quantile(.9)),
                          max=("max_tail_diff_sd", "max"), n_over_0_25=("max_tail_diff_sd", lambda s: (s > 0.25).sum()),
                          median_sd_ratio=("sd_ratio", "median"), max_abs_skew=("skew_mix", lambda s: s.abs().max())).round(3)
S.to_csv(OUT + "2_03b_posterior_normal_summary.csv")
print(S.to_string()); print(R.sort_values("max_tail_diff_sd", ascending=False).head(10)[["label", "param", "max_tail_diff_sd", "sd_ratio", "skew_mix"]].round(3).to_string(index=False))
