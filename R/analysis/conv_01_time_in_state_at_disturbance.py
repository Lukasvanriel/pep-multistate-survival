# conv_01_time_in_state_at_disturbance.py   (Python, no R; run from the project root; ~1-2 min)
# Derives the disturbance-timing convention (Lukas, 18 Nov 2026): time in state at which disturbances hit, for scenario stands.
# Events: all disturbances that start inside an observed interval (start visit = the end visit of an interval; data/build/disturbance_events.rds,
# not dropped); event time = the dated year if it lies inside the interval, else the interval midpoint, on the stand-age scale of visit_intervals (t_start).
# Time in state = event time minus the entry of the stay the stand was in at that moment: the imputed first-stay entry (P1, extras p1$entry) or the
# imputed change time of the last earlier change (P2, extras p2$exit_abs), from imputations 1-3.
# Result used (rounded, all types pooled, stands not in regen): early 10 y (25th pct), typical 25 y (median, main scenario), late 40 y (75th pct);
# regen: 0 (entering regen is the disturbance).
# Needs the Python package 'rdata' (pip install rdata) and numpy/pandas.
import numpy as np, pandas as pd, rdata, warnings
warnings.filterwarnings("ignore")
OUT = "data-output/final/analysis/0_data/"
vi = rdata.read_rds("data/tables/final/visit_intervals.rds")[["id_pe", "interval", "visit_end", "year_start", "year_end", "t_start", "state_start"]]
ev = rdata.read_rds("data/build/disturbance_events.rds")["events"]; ev = ev[(ev.dropped == False) & (ev.id_pe.isin(vi.id_pe))].copy()
ev["kind"] = np.select([(ev.type == "harv") & (ev.level == 1), (ev.type == "harv") & (ev.level == 2), ev.type == "fire", ev.type == "pest"],
                       ["light harvest", "heavy harvest", "fire", "pest"], "?")
vi["visit_end"] = vi.visit_end.astype(float); ev["start_no_mes"] = ev.start_no_mes.astype(float)
e = ev.merge(vi, left_on=["id_pe", "start_no_mes"], right_on=["id_pe", "visit_end"], how="inner")
yr = pd.to_numeric(e.yr, errors="coerce"); yr = yr.where((yr > e.year_start) & (yr <= e.year_end))
e["tau"] = e.t_start + np.where(yr.notna(), yr - e.year_start, (e.year_end - e.year_start) / 2); e["dated"] = yr.notna()
for m in [1, 2, 3]:
    x = rdata.read_rds(f"data-output/final/fits/extras_final_m{m:02d}.rds")
    ent = pd.concat([x["p1"][["id_pe", "entry"]].rename(columns={"entry": "t"}), x["p2"][["id_pe", "exit_abs"]].rename(columns={"exit_abs": "t"})])
    E = {k: np.sort(g.values) for k, g in ent.groupby("id_pe")["t"]}
    def tis(r):
        v = E.get(r.id_pe)
        if v is None: return np.nan
        v = v[v < r.tau - 1e-6]
        return r.tau - v.max() if len(v) else np.nan
    e[f"tis_m{m}"] = e.apply(tis, axis=1)
e["origin_regen"] = e.state_start == "regen"
assert len(e) == 6716
rows = []
for grp, d in [("all types", e[~e.origin_regen])] + [(k, g) for k, g in e[~e.origin_regen].groupby("kind")] + [("all types, dated only", e[(~e.origin_regen) & e.dated])]:
    for m in [1, 2, 3]:
        q = d[f"tis_m{m}"].quantile([.25, .5, .75])
        rows.append(dict(group=grp, imputation=m, n=int(d[f"tis_m{m}"].notna().sum()), q25=round(q[.25], 1), median=round(q[.5], 1), q75=round(q[.75], 1)))
R = pd.DataFrame(rows); R.to_csv(OUT + "conv_01_time_in_state_at_disturbance.csv", index=False); print(R.to_string(index=False))
