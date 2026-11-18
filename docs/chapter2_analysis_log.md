# Chapter 2 -- analysis log

One entry per plan row, appended in order. Written by the agent working on the row, checked by Lukas. Keep each entry very concise but complete; numbers in tables.

## Entry format

```
### <section> / <row quantity>   (<date>)
- Question: <the row's question>
- Old work: <script/output> -- correct / partly / wrong / absent; why
- Choices (Lukas): <grouping, climate values, real plots vs scenario stand, other>
- Done: <script in R/analysis/>, output <path>
- Result: <one to three sentences; key numbers in a table if needed>
- Red flag (a real issue or chapter-breaking; omit the line if none): <...>
- Caveat (something Lukas should know; omit the line if none): <...>
```

## Entries

### Data / Plots, intervals, events per transition   (2026-11-17)
- Question: What does the record contain?
- Old work: `data/tables/final/{exclusion_flow,transition_set}.csv`, `figures/A/A1a_observed_events` -- partly: counts correct and consistent (8,770 events; 8,405 in 90 modelled transitions); absent: interval length, visits per plot, years; nothing in `analysis/`.
- Choices (Lukas): all 156 origin-destination pairs with a modelled flag; counts only (no at-risk denominator; time at risk is row 4); record description included; exclusion flow included; heatmap included.
- Done: `R/analysis/0_01_record_contents.R`, outputs `data-output/final/analysis/0_data/0_01_{exclusion_flow,events_by_transition,record_summary,visits_per_plot,interval_length,events_heatmap}`; the script stops unless exclusion-flow final row, plot_info and all 156 pairs match `visit_intervals.rds` / `transition_set.csv`.
- Result:

| Plots | Visits | Intervals | Events | Modelled (90 transitions) | Unmodelled (66 pairs) |
|---|---|---|---|---|---|
| 11,286 | 47,537 | 36,251 | 8,770 (6,025 plots) | 8,405 | 365 |

  Interval length 3-39 y (median 11); visits per plot 2-7 (median 4); first visits 1970-2016, last visits 1978-2025; follow-up per plot 5-54 y (median 39).
- Caveat (what can be claimed): an event is a start/end state difference, so paths hidden inside an interval (A->B->A, A->B->C) are not counted; events are lower bounds on real changes.

### Data / Observed change between visits (thermal index, shade tolerance)   (2026-11-17)
- Question: What did the forest actually do?
- Old work: `R/25_I1_raw_thermophilization.R`, `figures/I/I1_*`, `I1b_*` -- partly: index change per decade (stays = 0, plot-bootstrap CI, groups from `00_groups.R`) correct; absent: observed start -> end occupancy, per-state and tolerance-group resolution; period split overlaps row 4.
- Choices (Lukas): mean of per-interval change per decade; groups = thermal group, 13 origin states, shade-tolerance group; splits = all intervals, period of end visit, latitude tertile; each interval once; 13 x 13 occupancy matrix, all intervals (n and median length per origin); `TOL_SCORE` added to `R/00_groups.R` (vector from `25_I_common.R`, verified identical).
- Done: `R/analysis/0_02_observed_change.R`, outputs `data-output/final/analysis/0_data/0_02_{observed_change,occupancy_matrix,state_index}.csv`, `0_02_change_*` and `0_02_occupancy_heatmap` (png/pdf). Script stops unless its point estimates equal old I1 (25 cells) and I1b (15 cells) and the matrix equals row 1's event counts; CIs: plot bootstrap, 200 draws, seed 25.
- Result: change per decade, all intervals (95% CI):

| Origin | n intervals | Thermal index | n with tolerance | Shade tolerance |
|---|---|---|---|---|
| all | 36,251 | +0.008 (0.005, 0.011) | 26,167 | +0.047 (0.039, 0.055) |
| boreal | 15,183 | +0.054 | 13,532 | -0.158 |
| pioneer | 5,469 | -0.055 | 5,070 | +0.605 |
| temperate | 10,229 | -0.086 | 7,565 | +0.041 |
| regen | 5,370 | +0.121 | 0 | NA |

  Stays: 56% (white spruce) to 90% (sugar maple) of intervals; median interval 10-12 y.
- Caveat (what can be claimed): the thermal index of a state is the mean climate of the plots in it (the same plots), so thermal change measures moves between states' climate positions, not warming within plots; tolerance change exists for 72% of intervals (regen and other temperate unscored).

### Data / Disturbance frequency, co-occurrence, climate position   (2026-11-17)
- Question: What disturbance regime is behind the data?
- Old work: `figures/A/A1f_*`, `R/25_I6_disturbance_regime.R` (`figures/I/I6_*`) -- partly: co-occurrence (I6a), climate position of new events (I6b) and return intervals (I6c) correct; A1f (flags by start state, end-visit flags) correct; absent: new vs legacy split, time since disturbance (TSD) overall, thermal and tolerance groups, period and latitude splits.
- Choices (Lukas): frequency = share of intervals flagged, split new / legacy; new = an event of that type starts at the interval's end visit (event table, as I6b) and its flag is active, legacy = every other flag (incl. events active at a plot's first visit); groups = network, origin thermal group, origin tolerance group, 13 origin states; splits = all intervals, period of end visit, latitude tertile; co-occurrence = flag combinations (new/legacy per flag) and new events starting together; climate position = new events only; return intervals as I6c; TSD as median and percentiles, new vs legacy. Climate position and return intervals are network-wide.
- Done: `R/analysis/0_03_disturbance_regime.R`, outputs `data-output/final/analysis/0_data/0_03_{flag_shares,cooccurrence_flags,cooccurrence_new_events,tsd_flagged,climate_position_new_events,return_intervals,event_accounting,superseded_new_events}.csv` and `0_03_{flag_shares_by_group,flag_shares_by_split,climate_position,tsd_flagged}` (png/pdf). Script stops unless it reproduces old A1f (52 cells), I6a (11 combinations), I6b (15 cells) and I6c (590 gaps); CIs for climate position: plot bootstrap, 200 draws, seed 26; the figure shows the occurrences themselves (median and 5th-95th percentile of the z-score at each new event, and across all intervals); the CSV keeps the mean with its bootstrap interval (`est`, `lo`, `hi`, as old I6b) and adds the occurrence quantiles (`p05`, `p25`, `median`, `p75`, `p95`, `n_obs`). TSD figure and CSV split legacy flags into dated (real event year) and imputed (stand age, typical first-visit age or the midpoint of the bounds).
- Result: share of the 36,251 intervals flagged at the end visit:

| Type | Flagged | New | Legacy | Legacy fraction of flags |
|---|---|---|---|---|
| fire | 13.5% | 1.5% | 12.0% | 89% |
| pest | 18.7% | 5.1% | 13.7% | 73% |
| light harvest | 23.5% | 6.4% | 17.1% | 73% |
| heavy harvest | 21.5% | 5.6% | 15.9% | 74% |

  30% of intervals have no flag; 7.5% have two or more flags active together; new events of two or more types start in the same interval in 134 of 6,581 intervals with a new event. TSD median: new 5-6 y; legacy fire 64 y, pest 31 y, light harvest 22 y, heavy harvest 31 y. Climate position of new events (z-GDD): fire -0.94, pest -0.34, light harvest +0.62, heavy harvest +0.05. Return interval between dated events: median 20 y (n = 590).
- Caveat (what can be claimed): legacy TSD is partly imputed; dated share of legacy flags: fire 72%, pest 33%, light harvest 27%, heavy harvest 58% (`n_dated` in `0_03_tsd_flagged.csv`). Of 12,033 events in retained plots, 5,177 start at the first visit (all legacy), 138 start at a visit where no retained interval ends (134 after the plot's last retained interval, 3 at a visit skipped inside a longer interval, 1 dated after the plot's last visit): the 135 outside any interval never appear in any flag; the 3 inside an interval stay legacy (Lukas: probably back-dated) and 9 new events are superseded by a later stand-replacing event in the same interval (new events, no active flag).
- Events before the first visit: 2 events are dated before the plot's first visit (row "before the first visit" in `0_03_event_accounting.csv`); they start at no interval's end visit, so they are not new events, and where their flag is active it is legacy.

### Data / Raw transition rates over calendar time   (2026-11-17)
- Question: Is the process time-homogeneous over the record?
- Old work: `R/25_I2_rates_by_period.R` (`figures/I/I2_*`) -- partly: estimator correct (observed changes / plot-years at risk in the origin, per 1000), but two periods only, assigned by end-visit year; Poisson Wald CI treats the intervals of a plot as independent; absent: thermal and tolerance groups, overall exit rate per period, a reference for "time-homogeneous".
- Choices (Lukas): four periods (<= 1990, 1991-2000, 2001-2010, > 2010) by interval midpoint year; CI = plot bootstrap (200 draws, seed 26, 2.5-97.5%); resolution = 13 states, 4 thermal groups, 4 tolerance groups, exit rate per origin and for the network; no p-value; heatmap per period (states: the 90 modelled routes; thermal: all 12 routes) and forest plot of the 20 busiest state routes and all thermal routes. Forest reference (my reading of "time-homogeneous", not a separate question): period rate / the route's rate over the whole record (1 = constant rate).
- Done: `R/analysis/0_04_transition_rates.R`, outputs `data-output/final/analysis/0_data/0_04_{rates,period_summary}.csv` (rates: level state / thermal / tolerance / network, route and exit rates, bootstrap CI, ratio to pooled) and `0_04_{rates_state_heatmap,rates_thermal_heatmap,rates_state_forest,rates_thermal_forest,exit_rates_state,exit_rates_thermal}` (png/pdf). Script stops unless events and plot-years reproduce old I2 under the old two-period rule (312 event cells, 26 plot-year cells), route events equal `transition_set.csv` n_events, and 90 routes are modelled.
- Result: network exit rate per 1000 plot-years is almost constant: 22.4 (<= 1990), 23.0, 20.9, 21.0 (> 2010); pooled 21.8. Below the network level it is not constant: thermal exit rates (<= 1990, 1991-2000, 2001-2010, > 2010) boreal 22.8, 13.6, 11.0, 13.5; pioneer 13.7, 26.7, 33.9, 26.9; regen 31.6, 39.7, 33.0, 34.0; temperate 8.0, 9.0, 7.5, 7.2. Largest state shifts: fir 46.1, 22.2, 14.2, 20.1 (pooled 26.0); white birch 14.7, 31.0, 36.8, 34.9 (pooled 28.4). Of the 90 modelled routes, the period rate differs from the route's pooled rate (CI excludes 1) in 39 (<= 1990), 6 (1991-2000), 30 (2001-2010) and 19 (> 2010) routes (descriptive count, no multiplicity adjustment).
- Caveat (what can be claimed): crude rates ignore paths hidden inside an interval, and mean interval length rises from 10.2 y (<= 1990, 1991-2000) to 12.4 and 11.9 y (later periods), which alone lowers observed rates; the plots measured differ between periods (6,587 / 8,386 / 9,722 / 6,396) and so do disturbance mix and climate, so a change in rate is not by itself a change in the process; the bootstrap CI is degenerate for routes with 0-3 events in a period (see `n`).

### Data / Climate trend in the plots over the record   (2026-11-17)
- Question: How much did climate change during the record?
- Old work: absent (row marked new). Only a sentence in the header of `R/22_hindcast_space_for_time.R`: GDD rose by a median of +0.49 SD within plots from first to last visit; no table or figure.
- Choices (Lukas): series = yearly raw climate per plot-year 1960-2022 (GDD = gdd_3; CMI = cmi_gs rebuilt with the 03c step-4b weighting rule, copied unchanged); soil PC1 is constant within plots, so no trend; slope per plot = (last year - first year value) / years between first and last VISIT year x 10 (last visit after 2022 clipped to 2022); main estimate = mean of plot slopes over plots with a span >= 10 y; checks: least-squares slope over the same years, mean over all plots with a span > 0; units raw and z (model scaling); splits all plots, period (of the span midpoint, cuts as rows 3-4), latitude tertile; plot bootstrap (200 draws, seed 26); figures: yearly series with plot sample, slopes by split, network mean with linear trend.
- Done: `R/analysis/0_05_climate_trend.R`, outputs `data-output/final/analysis/0_data/0_05_{plot_slopes,slopes_summary,network_series,network_trend,series_check}.csv` and `0_05_{series_network,slopes_by_split_raw,slopes_by_split_z}` (png/pdf; the network figure draws 1,000 random plots, seed 26). Script stops unless the rebuilt yearly series averaged over each interval's window reproduces gdd_3 and cmi_gs (max abs diff 1.4e-14, 36,251 intervals).
- Result: within-plot change per decade, plots with span >= 10 y (11,000 of 11,286 plots; 2,171 plots clipped to 2022): GDD +53.9 (+0.178 SD; CI 53.2 to 54.7), CMI -0.40 (-0.056 SD; CI -0.45 to -0.35). Checks: least-squares slope GDD +57.4, CMI -0.32; all plots GDD +52.1, CMI -0.49. By period (z per decade) GDD: <= 1990 0.013 (n 277), 1991-2000 0.145, 2001-2010 0.247, > 2010 0.100 (n 122); CMI: 0.151, -0.045, -0.084, -0.162. By latitude GDD: south 0.163, middle 0.194, north 0.178; CMI: -0.070, -0.144, +0.046. Network yearly mean 1960-2022: GDD +44.6 per decade (+0.148 SD), CMI +0.107 (+0.015 SD). Old statement reproduced: median +0.49 SD between a plot's first and last interval covariate (plots with >= 2 intervals).
- Caveat (what can be claimed): GDD rose in every split except the first period, by about 0.15-0.25 SD per decade. The CMI trend is not established: its sign depends on the span (plots' own years -0.40 per decade, 1960-2022 network +0.11), and the north band has the opposite sign to the middle band. The bootstrap CIs cover plot sampling only; plots share the same weather years, so the weather of the endpoint years is not in the CI (the violins show modes set by shared visit years), and the network trend CI (GDD 44.5 to 44.7) is far too narrow as a statement about the trend itself. The first (n = 277) and last (n = 122) periods are small.
- Dropped plot: 1 plot with a span >= 10 y has no yearly value at one endpoint year and is excluded from the slope (11,001 plots with a span >= 10 y -> 11,000).

### Model assumptions / Convergence, failed fits   (2026-11-17)
- Question: Are the fits valid?
- Old work: `R/07_redraw.R`, `R/08_final_pool.R` (screen), `results/{fit_validity,cap_check,cov_check}_final.csv` -- partly: screen applied to every fit and per-fit results stored; absent: failure rates, per-transition table, replacement counts, nothing in `analysis/`.
- Choices (Lukas): failure rate (a) over m = 1-30 and (b) over all candidates, both also for the transitions with at least one failed fit; table includes INLA cap diagnostic and sampled/INLA SD ratio; black_spruce->regen: estimates of valid vs rejected fits side by side; 90-row table plus summary tables, no figure. black_spruce->regen selection, replacement fits and the INLA cap are known and accepted (Lukas).
- Done: `R/analysis/1_01_convergence.R`, outputs `data-output/final/analysis/1_assumptions/1_01_{fits_by_transition,summary_failure_rates,summary_other,black_spruce_regen_valid_vs_rejected}.csv`; the script stops unless the screen re-derived from `mi_raw` / `mi_raw_redraw` equals `fit_validity_final.csv` (reason, valid, used for all 3,018 fits).
- Result: invalid fits (screen: error/NA, alpha-SD ratio < 0.1, |z_MAP| > 3):

| Set | Transitions | Fits | Invalid | Rate |
|---|---|---|---|---|
| All, m = 1-30 | 90 | 2,700 | 63 | 2.3% |
| All, all candidates | 90 | 3,018 | 292 | 9.7% |
| >= 1 failed fit, m = 1-30 | 9 | 270 | 63 | 23.3% |
| >= 1 failed fit, all candidates | 9 | 588 | 292 | 49.7% |
| >= 1 failed fit, all candidates, without black_spruce->regen | 8 | 312 | 46 | 14.7% |

  The 9 transitions are black_spruce, jack_pine, fir, trembling_aspen, sugar_maple, other_temperate, red_maple, yellow_birch and other_pioneer -> regen; 63 used fits are replacements (m > 30). black_spruce->regen: 246 of 276 candidates invalid; used fits alpha 1.38 (IQR 1.36-1.40), rejected alpha_sd_ratio fits 0.82, rejected z_map fits 0.88; GDD effect used -0.08, rejected 0.38-0.39. Among the 2,700 used fits: 3 with INLA mode.status != 0, 5 with a "Failed to factorize Q" warning, 19 with alpha sampled/INLA SD ratio outside 0.8-1.25, 36 above the INLA cap (5 transitions).

### Model assumptions / Fitted vs observed time in state   (2026-11-17)
- Question: Does the Weibull shape fit?
- Old work: absent. `figures/A` A3a-c show alpha and fitted hazard curves only; `figures/B` B0 (`R/16_figures_B.R`) compares observed and predicted share changing per interval (belongs to row 5 and the previous-state check); `R/simulation/sim06f_observed_vs_fitted.R` is by time since disturbance.
- Choices (Lukas): quantity = state survival S_i(t) per origin state; sojourns with an observed entry; undisturbed intervals only; Turnbull benchmark; 13 states, 0-50 y; predicted from per-sojourn covariates (draws with Rubin total covariance); disturbed part of a sojourn censored. After the data check: keep the undisturbed design (6a), no custom EM (out of scope); drop the row if it does not work with standard tools.
- Done: nothing run in `R/analysis/`; skipped (Lukas, 17 Nov). Read-only check only.
- Result: not done. Reasons: (1) data: of 8,981 intervals after an observed entry only 872 are undisturbed; 608 sojourns, 184 exits (11 to unmodelled destinations); exits per origin state: white_birch 30, other_temperate 28, fir 26, red_maple 18, black_spruce 17, regen 12, trembling_aspen 11, other_pioneer 9, cedar 6, white_spruce 7, yellow_birch 8, sugar_maple 10, jack_pine 2; median follow-up about 19 y, most sojourns censored. (2) method: sojourns are observed from their first visit after entry (truncation 2.5-15.5 y, median 5.5 y), so the observed curve needs an interval-censored AND left-truncated estimator; no standard package used here provides it (icenReg could not be installed in the VM from conda-forge; whether it supports truncation was not verified), and a hand-coded Turnbull EM is out of scope. Binning with midpoints was rejected (blurs time in state by up to the interval length, median 11 y).
- Caveat (what can be claimed): the Weibull shape is not checked against observed time in state. What stands in for it: alpha with its CI per transition and the test of alpha = 1 (step 1), the Markov refit (robustness), and observed vs predicted transitions per interval (row 5). Do not claim the data confirm the Weibull shape.

### Model assumptions / Covariate effects over time in state (proportional hazards)   (2026-11-17)
- Question: Do effects stay constant over time in state?
- Old work: absent. `R/09_hazard_ratios.R` states proportional hazards in a header comment (model statement, not a test); disturbance effects are already allowed to change with time since disturbance (TSD terms; `sim06f`, TSD scripts), on the TSD clock, not the time-in-state clock.
- Choices (Lukas): skip unless a straightforward immediate test exists; none does, so skipped (17 Nov). Not run: nothing in `R/analysis/`.
- Result: not done. Reasons: a test needs a covariate x log(time in state) term (Putter 4.4), which the INLA fits do not contain. Refitting is out of reach; the only route with existing code is extending `fit_map_v0` (MAP fit of the same Weibull likelihood) and fitting 90 transitions x 30 imputations on the imputed row data. The imputed exit times inside intervals were drawn under the fitted proportional-hazards Weibull, so such a test is biased towards "proportional" and has low power: only a rejection would be informative.
- Caveat (what can be claimed): proportional hazards in time in state is an assumption for GDD, CMI and soil (and for the GDD x disturbance terms), not checked against the data. State it in the methods with row 7 (stated, not testable). What is allowed to vary: disturbance effects with TSD; the baseline hazard with time in state through alpha per transition.

### Model assumptions / Imputation diagnostics   (2026-11-17)
- Question: Is imputing change times valid? (This row: the imputation itself; whether it recovers the truth waits for the re-run simulations.)
- Old work: `pooled_final_final.csv` (fmi, B, W), `fits/{mi_diag,p2_source,p1_fallback_by_state}_*`, `R/sensitivity/10_sensitivity_posthoc.R` S2/S3 -- partly: fmi and source counts stored, never summarised; S3 is labelled a Monte Carlo check of M = 30 but compares the first 30 valid fits with all valid fits (per transition min 30, median 30, max 35), so it does not answer it (wrong for that question); S2 (screen sensitivity) correct.
- Choices (Lukas): Monte Carlo error of the pooled estimates as a share of the SE, sqrt(B/M)/sqrt(T), and the rule M >= 100 x fmi; fmi by parameter type (table + figure); source counts overall and per origin state; pooled vs stage-1 midpoint fits in SE units. Old simulation findings (coverage, interaction attenuation) not reported here: after the simulations are re-run.
- Done: `R/analysis/1_04_imputation_diagnostics.R`, outputs `data-output/final/analysis/1_assumptions/1_04_{mc_error_by_parameter,fmi_mc_error_by_type,imputed_sources_overall,imputed_sources_by_origin,midpoint_vs_pooled,midpoint_shift_by_type}.csv` and `1_04_{fmi_by_type,midpoint_shift_by_type}` (png/pdf); the script stops unless T = W + (1 + 1/M) B for all 987 pooled rows, the P2 sources add up to 8,770 events in all 276 imputations, rule + draw = events of the modelled transitions (8,405), and stage-1 rows match the pooled rows.
- Result: fraction of missing information and Monte Carlo error (M = 30):

| Parameter type | n | fmi median (max) | MC error, median (max), share of SE | M < 100 x fmi |
|---|---|---|---|---|
| alpha | 90 | 0.33 (0.52) | 0.09 (0.12) | 57 |
| intercept | 90 | 0.18 (0.42) | 0.06 (0.11) | 8 |
| climate and soil | 269 | 0.08 (0.51) | 0.02 (0.13) | 2 |
| disturbance | 180 | 0.05 (0.68) | 0.02 (0.15) | 1 |
| GDD x disturbance | 179 | 0.05 (0.76) | 0.02 (0.16) | 4 |
| TSD | 179 | 0.05 (0.65) | 0.02 (0.14) | 3 |
| all | 987 | 0.08 (0.76) | 0.02 (0.16) | 75 |

  Largest values: black_spruce->regen (fmi 0.46-0.76 for GDD x fire, GDD x heavy harvest, fire, TSD fire, GDD, alpha). Per imputation: 8,770 change times imputed (1,537 by the heavy-harvest rule, 6,868 drawn, 365 uniform = unmodelled destinations, 31 rule times at the interval end); P1 fallback entry (W/2) in 364 of 11,286 plots on average (273-488; 3.2%), highest in cedar (16%), white_spruce (15%), other_pioneer (11%), sugar_maple (11%). Pooled vs stage-1 midpoint fit (shift in SE units): median |shift| 0.08; 121 of 987 parameters differ by more than 0.5 SE and 54 by more than 1 SE, 34 of the 54 in the 12 X->regen transitions; the largest are black_spruce->regen and fir->regen (intercept 15 SE, harv_heavy 14 SE, alpha 0.76 vs 1.38 and 0.77 vs 1.70).
- Caveat (what can be claimed): M = 30 is enough: no estimate would move by more than 0.16 SE with another set of imputations; only the rule-of-thumb limit is exceeded (57 of 90 alphas). For the X->regen exits (above all black_spruce, fir, jack_pine->regen: alpha, intercept, disturbance and TSD terms) the pooled estimates depend strongly on the imputation (heavy-harvest rule and P1 entries vs midpoint); this comparison says nothing about which is closer to the truth, so these terms stay conditional on the imputation until the simulations are re-run. The midpoint fit also differs in P1 (entry W/2), not only in P2.

### Model assumptions / Observed vs predicted transitions   (2026-11-17)
- Question: Does the model reproduce the data? Each observed interval is predicted over its own length (3-39 y), not P(10) / P(25).
- Old work: `R/22_hindcast_space_for_time.R` + `22b` (`figures/H`), B0 in `R/16_figures_B.R` -- partly: R/22 predicts the end state of every interval over its own length with its own covariates, flags and TSD, but stores only four summaries (change, thermal index shift, share temperate, share boreal), by warming dose / years since first visit / period, time in state from the stage-1 rule; B0 covers 872 undisturbed intervals after an observed entry.
- Choices (Lukas): (1) per origin -> destination cell (90 modelled routes, 13 stays, 66 unmodelled pairs); (2) engine of R/22 extended to all 13 end states (up to three moves, third approximated), results by interval-length bin; (3) time in state at the start from the model's own imputations (30 used imputations); (4) all 36,251 intervals plus disturbed vs undisturbed; (5) table plus two figures; (6) predicted: 95% band from 100 parameter draws (Rubin total covariance), observed: exact Poisson interval.
- Done: `R/analysis/engine.R` (draws, eta, end-state prediction; copied from `R/17_figures_C.R` and `R/22_*`), `R/analysis/1_05_observed_vs_predicted.R`; outputs `data-output/final/analysis/1_assumptions/1_05_{end_state_counts,changes_by_group,counts_by_type}.csv`, `1_05_routes_observed_vs_predicted` and `1_05_ratio_by_interval_length` (png/pdf); cache `cache_1_05/` (41 MB, predictions per imputation and draw). The script stops unless the interval count, time in state >= 0, imputed change times for every change interval, rows of the predictions summing to 1 and observed route counts equal to row 0_01 hold. Point = mean over the 30 imputations with pooled estimates; band = 100 draws, draw r paired with imputation ((r - 1) mod 30) + 1.
- Result: changes = end state differs from start state (observed; predicted point / draw median / 95% band):

| Set | Intervals | Observed | Predicted (point) | Draw median (band) | Observed / point |
|---|---|---|---|---|---|
| all | 36,251 | 8,770 | 7,372 | 7,647 (7,517-7,782) | 1.19 |
| 3-7 y | 6,465 | 1,209 | 842 | 881 | 1.44 |
| 8-12 y | 18,020 | 4,093 | 3,398 | 3,531 | 1.20 |
| 13-19 y | 11,216 | 3,273 | 2,940 | 3,035 | 1.11 |
| 20+ y | 550 | 195 | 192 | 196 | 1.01 |
| disturbed | 25,238 | 7,630 | 6,252 | 6,463 | 1.22 |
| undisturbed | 11,013 | 1,140 | 1,120 | 1,177 | 1.02 |

  Thermal groups of the origin 1.16-1.21; origin states 1.13-1.49 (cedar 1.49, white_spruce 1.40, other_pioneer 1.35, others <= 1.23). By type of cell (observed / predicted point): modelled routes 8,405 / 7,323, stays 27,481 / 28,879, unmodelled pairs 365 / 49. Routes: all 90 lie close to the 1:1 line, most above it; with >= 20 observed none is off by more than 1.5-fold (largest ratios red_maple->regen 54 / 41, sugar_maple->regen 78 / 60, regen->sugar_maple 67 / 52).
- Caveat (what can be claimed): the model reproduces which routes are common but predicts 13-16% fewer changes than observed (point estimate 19% fewer), with the gap concentrated in disturbed intervals (ratio 1.22; undisturbed 1.02) and short intervals (3-7 y: 1.44; 20+ y: 1.01), in every thermal group. Unmodelled destinations explain 316 of the 1,398 missing changes (point). Not tested as causes: TSD held at its stored interval value in the prediction (not verified against the fit rows), hidden paths inside intervals, imputed time in state. The point estimate lies outside the band of its own draws (all 100 draws predict more changes than the point, by 3.7% on average); the draw median is given next to the point in all tables; which to use as headline is open.

