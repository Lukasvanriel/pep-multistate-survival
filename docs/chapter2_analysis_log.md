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
- Caveat (what can be claimed): M = 30 remains adequate: a new set of imputations could move an estimate by about +/-0.3 SE (95%); only the rule-of-thumb limit is exceeded (57 of 90 alphas). For the X->regen exits (above all black_spruce, fir, jack_pine->regen: alpha, intercept, disturbance and TSD terms) the pooled estimates depend strongly on the imputation (heavy-harvest rule and P1 entries vs midpoint); this comparison says nothing about which is closer to the truth, so these terms stay conditional on the imputation until the simulations are re-run. The midpoint fit also differs in P1 (entry W/2), not only in P2.

### Model assumptions / Observed vs predicted transitions   (2026-11-17)
- Question: Does the model reproduce the data? Each observed interval is predicted over its own length (3-39 y), not P(10) / P(25).
- Old work: `R/22_hindcast_space_for_time.R` + `22b` (`figures/H`), B0 in `R/16_figures_B.R` -- partly: R/22 predicts the end state of every interval over its own length with its own covariates, flags and TSD, but stores only four summaries (change, thermal index shift, share temperate, share boreal), by warming dose / years since first visit / period, time in state from the stage-1 rule; B0 covers 872 undisturbed intervals after an observed entry.
- Choices (Lukas): (1) per origin -> destination cell (90 modelled routes, 13 stays, 66 unmodelled pairs); (2) engine of R/22 extended to all 13 end states (at most two moves per interval; the destination of the second move is spread by the cumulative-hazard shares of the second state), results by interval-length bin; (3) time in state at the start from the model's own imputations (30 used imputations); (4) all 36,251 intervals plus disturbed vs undisturbed; (5) table plus two figures; (6) predicted: 95% band from 100 parameter draws (Rubin total covariance), observed: exact Poisson interval.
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
- **Caveat (finding)**: the model reproduces which routes are common but predicts fewer changes than observed: 8,770 observed vs 7,372 (point, 30 imputations) or 7,647 (draw median), i.e. 13-16% fewer (draw median 13%, point 16%); 7,364 at imputation 1. Gap concentrated in disturbed intervals (1.22; undisturbed 1.02) and short intervals (3-7 y: 1.44; 20+ y: 1.01), in every thermal group. Not explained. **Headline (Lukas's decision, 18 Nov): the draw median, 7,647 predicted vs 8,770 observed (95% band of the draws 7,517-7,782), with the point value (7,372) reported alongside.** Unmodelled destinations account for 316 of the 1,398 missing changes (point).
- Diagnostics of this caveat (`R/analysis/1_05b_underprediction_diagnostics.R`, outputs `1_05b_*` next to row 5's; imputation 1 (D1: 1-3), pooled point estimate, diagnose only, nothing fixed, row 5 outputs unchanged):
  - D1 (does the model reproduce its own fitting rows? rows rebuilt as the fit built them, expected events = sum of H(exit) - H(entry)): observed 8,405 events vs expected 8,296-8,342 (-0.8 to -1.3%), at each imputation's own estimate within 1% (control); per transition median |gap| 0.9%, largest black_spruce->regen -5%. This only shows the fit reproduces its own (imputed) rows, which holds almost by construction; it does not show the model is fine. Caveat: by disturbance the fit over-predicts undisturbed events by 12% (1,069 observed vs 1,193-1,207) and under-predicts disturbed by 3%.
  - D0: "disturbed" is defined identically in D1 and row 5 (25,238 intervals, 0 differ).
  - D2 / D3: no setup mismatch. TSD in the fit rows (f(TSD) of the interval, constant over the segment) and in the prediction are identical (max difference 6e-14 y), the linear predictor of all 90 transitions agrees (5e-13), and time in state at the interval start is identical in all 36,251 intervals. Recomputing with the fit's TSD or the fit's time in state leaves every ratio unchanged (all 1.191; disturbed 1.222; undisturbed 1.018; 3-7 y 1.431).
  - D5 (exit to regen at a heavy disturbance placed at the rule date; the implementation, s -> regen hazard only up to the rule date and time in regen = year_end - D_heavy, was my choice without asking, one of several readings): worsens the ratio (all 1.191 -> 1.251; the 2,213 intervals with a date 1.50 -> 2.14). Caveat: these intervals (6% of intervals; 1,767 observed changes, 1,537 of them to regen) hold about 586 of the 1,407 missing changes (ratio 1.50), the rest of the intervals still fall short (1.133).
  - D7 (observed / predicted changes by what is known of the time in state at the start; excluding the heavy-disturbance-date intervals in brackets): first interval of the plot (entry imputed) 1.29 (1.23); later interval, still the first stay 1.02 (0.93); later interval after a change (entry imputed inside a known bracket) 1.40 (1.36). Undisturbed after a change 1.88 (184 observed vs 98 predicted, 872 intervals); disturbed same stay 1.06 (0.96); undisturbed same stay 0.82. Excluding the date intervals the gap of 821 changes is made of +365 (first), +645 (after a change) and -189 (same stay). So the gap sits in intervals that start at an imputed entry or right after a change and is not larger where time in state is more uncertain; the intervals with the best-known entry (after a change) are the worst.
  - D8 (6,663 intervals with a change, date intervals and unmodelled destinations excluded; imputed change time as a fraction of the interval vs the model-implied mean position given that the observed exit happened in the interval): imputed 0.519 vs implied 0.486, difference +0.033 (SE 0.003): disturbed +0.036, undisturbed +0.017 (SE 0.009); by length 3-7 y +0.032, 8-12 y +0.033, 13-19 y +0.039. Caveat: all 6,663 change times are draws from the earlier-stage hazard, so agreement is largely by construction; the imputed times are about 3 points of the interval later than the pooled hazard implies, which is small. The 365 uniform draws are not in this set.
  - D9 (flicker; intervals after an earlier change, heavy-disturbance-date intervals excluded; a return = the interval ends in the state the plot was in before its most recent earlier change, any gap; predicted = sum of P(end state = that state), row 5's engine): observed 947 returns vs 462 predicted (ratio 2.05), i.e. 38.8% of the 2,442 observed changes in these intervals vs 25.7% predicted; other changes 1,495 vs 1,334 (1.12). Returns account for about 485 of the 646 missing changes after a change. Disturbed 858 vs 442 (1.94), undisturbed 89 vs 21 (4.3, 872 intervals), origin regen 396 vs 183 (2.17), origin not regen 551 vs 280 (1.97). BA margin (dominant species minus best species of another state, share of plot BA, visits not classified regen; returns 521 of 947 have a margin): returns start median 0.069 (62% below 0.10) and end 0.084 (55%); other changes after a change 0.086 (55%) and 0.088 (54%); all other changes 0.113 (46%) and 0.100 (50%). 42% of the returns touch a regen visit (35% of other changes after a change, 35% of all other changes). `25_I4_hysteresis_diagnostic.R` only counts reversals under hysteresis rules on the raw visit sequence (e.g. 761 at a 5% margin, 556 at 15% with the 4/6 regen band); it saves no margins and predicts nothing, so it was not reused.
  - D10 (heterogeneity; changes per plot over its remaining intervals, 11,251 plots; predicted = Poisson-binomial of row 5's interval probabilities, conditional on each interval's observed start state, intervals independent): 0 changes 6,056 observed vs 6,521 predicted (0.93), 1: 3,692 vs 3,489 (1.06), 2: 1,227 vs 1,047 (1.17), 3+: 276 vs 195 (1.42); plots with >= 3 intervals (7,362) 0.90 / 1.05 / 1.20 / 1.42. Variance-to-mean ratio across plots 0.99 observed vs 0.99 model (all plots), 0.94 vs 0.96 (>= 3 intervals): no excess dispersion by this measure. The excess at 2 and 3+ changes is not separated from the overall level gap (1.13 in these intervals); a level-matched prediction was not run.
  - T4 (by disturbance type; imputation 1, observed / predicted point, draw median in brackets): (a) heavy-disturbance-date intervals, changes: fire 315 / 200 (1.57; 1.57), heavy harvest 1,409 / 934 (1.51; 1.49), combinations 43 / 47 (0.91; 0.90). (b) returns in intervals after a change: fire 30 / 22 (1.35), pest 173 / 76 (2.28), light harvest 248 / 83 (2.98), heavy harvest 292 / 185 (1.58), combinations 115 / 75 (1.54), no disturbance 89 / 21 (4.30; 872 intervals). Context, all intervals, changes: fire 1.13, pest 1.28, light harvest 1.26, heavy harvest 1.28, combinations 1.01, none 1.02 (draw medians 1.10 / 1.24 / 1.19 / 1.25 / 0.96 / 0.97). So the under-prediction is not specific to one disturbance type: it is present for every single type, absent for combinations and for no disturbance overall, and returns are under-predicted for every type (worst for light harvest and pest; none rests on 872 intervals).
  - T3 (returns per interval after a change, by the state before the previous change; D9 set, 8,606 intervals; observed / predicted returns, rate in %): by thermal group and route: boreal through regen 279 / 155 (19.1% vs 10.6%), boreal direct 247 / 134 (12.4% vs 6.7%), temperate direct 207 / 42 (15.8% vs 3.2%), temperate through regen 62 / 15 (20.1% vs 4.9%), pioneer direct 68 / 18 (6.0% vs 1.6%), pioneer through regen 55 / 12 (20.3% vs 4.4%); regen direct (return to regen via a non-regen state) 29 / 86 (1.4% vs 4.0%, over-predicted). By state (cells >= 30 intervals): largest excess fir direct 203 / 127 (1.6) and through regen 153 / 94 (1.6), black_spruce through regen 103 / 57 (1.8); largest ratios yellow_birch direct 50 / 6.6 (7.6), sugar_maple direct 45 / 9 (5.1) and through regen 27 / 5 (5.5), trembling_aspen direct 28 / 2.5 (11) and through regen 39 / 6 (6.7), other_temperate direct 58 / 17 (3.5), cedar direct 25 / 0.9 (28; 106 intervals), red_maple direct 29 / 9 (3.4). Temperate and pioneer states come back 4-5 times as often as predicted, boreal states about 1.8 times, fir 1.6 times; only returns to regen are over-predicted. One cell (< 30 intervals) is in the csv only.
  - T5 (accounting; the row 5 prediction recomputed with the two sources represented; imputation 1, gap = 8,770 observed - 7,364 predicted = 1,406 changes (point), 1,136 (draw median, 7,634 predicted); v1 = every non-regen stand of the 2,213 date intervals moves to regen at the date and then follows the model's regen hazards over year_end - date; v2 = the same with the observed share q = 0.695 of such intervals ending in regen, otherwise row 5's prediction; c = in intervals after a change P(return) is replaced by the observed return rate of its cell (state before the previous change x through regen / direct, 25 cells, smallest 24 intervals), other end states scaled; v1c, v2c = with c; overlap: date rule only). **Caveat:** v2, c, v1c and v2c use observed rates from the same intervals, so their match is partly by construction; they account for the gap rather than test the fit. v1 is not circular.

| Variant | Predicted (point) | Observed / predicted | Share of gap (point) | Left (point) | Observed / predicted, draw median | Share of gap, draw median |
|---|---|---|---|---|---|---|
| base (row 5) | 7,364 | 1.191 | 0 | 1,406 | 1.149 | 0 |
| v1 | 8,372 | 1.048 | 72% | 398 | 1.017 | 87% |
| v2 | 8,064 | 1.088 | 50% | 706 | 1.054 | 60% |
| c (returns only) | 7,771 | 1.129 | 29% | 999 | 1.092 | 35% |
| v1c | 8,779 | 0.999 | 101% | -9 | 0.973 | 122% |
| v2c | 8,471 | 1.035 | 79% | 299 | 1.006 | 95% |

  Ratios under v2c (point): disturbed 1.047, undisturbed 0.964, 3-7 y 1.208, 8-12 y 1.039, 13-19 y 0.988, 20+ y 0.898; D7 groups first 1.148, same stay 0.934, after a change 1.092. **Caveat:** v1 overshoots the date intervals themselves (2,189 predicted vs 1,767 observed, 0.81; base 1,181, 1.50; v2 1,881, 0.94), so its 72% is a net figure: the date intervals' own gap is 586 changes (42% of the gap), the other intervals are short by 821 (7,003 vs 6,182, 1.133; with c 6,590, 1.063), and v1c reaches 0.999 only because an overshoot of 422 in the date intervals cancels a shortfall of 413 elsewhere. Returns at the observed rate account for 408 changes (29% of the gap; half of the shortfall outside the date intervals). Left after v2c: 299 changes (3.4%; 51 or 0.6% at the draw median), mostly in first intervals (1.15), short intervals (3-7 y: 1.21) and still partly in intervals after a change (1.09); not explained.
  - D4 (point vs draws as a Jensen effect): not run; not needed, the draw-based expected count (draw median) is the headline.
- **Caveat (finding)**: the model predicts 13-16% fewer changes than observed. At imputation 1 (point estimate) the gap of 1,406 changes splits into the 2,213 heavy-disturbance-date intervals 586 (42%), intervals after an earlier change 645 (mostly returns to the previous state: 947 observed vs 462 predicted, D9), first intervals 365 and same-stay intervals -189 (over-predicted); the last three are the D7 groups outside the date intervals (together 821). Representing the two sources accounts for most of the gap (T5): the date rule (v1 / v2) 50-72%, returns at the observed rate 29%, the two together 79-101%; only v1 is not circular, and it overshoots the date intervals (0.81). Setup mismatches (D2, D3) and the placement of the imputed change time (D8) do not explain the gap; D5's hazard-cut implementation was the only one that failed (it made the ratio worse, 1.19 to 1.25). D1 does not show the model is fine (it holds almost by construction). Long-run caveat: the result that harvest pulls the warm half towards boreal depends on the legacy robustness test planned for later.
- Caveat: why returns are twice as frequent as predicted is not established. The margins are only modestly narrower for returns (start 0.069 vs 0.086 and 0.113), 42% of the returns involve a regen visit, and the model has no mechanism for classification flicker or for hysteresis. Untested candidates: classification noise near narrow margins and the 5 m2/ha regen threshold, true reversals after disturbance, hazard shape at short times in state.
- Caveat: alpha and intercept bias under the real imputation scheme has never been tested. The docs (PIPELINE_NOTES, sim02/sim03) test alpha bias only in simulations; SIM2 (real-design bootstrap) and SIM4 (drawn vs point exits) have not been run.
- Caveat: the prediction represents at most two moves per interval (the first exit, then one move out of the new state); a third move is not represented (the first description of the engine said three). A third move, if allowed, would add slightly to the under-prediction.
- Caveat: the draw bands and draw medians of the D / T diagnostics (T3-T5, D-tables) use imputation 1's time in state for all 100 draws and therefore exclude imputation uncertainty; row 5's own band pairs draw r with imputation ((r - 1) mod 30) + 1.
- Caveat for step 1: if the returns are partly classification flicker, the transitions used in the fits are inflated too (the flicker changes are counted as events), which bears on the step-1 hazards.

### Model assumptions / Choice of clock   (2026-11-17)
- Question: Why is time in state the right clock?
- Old work: not applicable; no analysis and no code (Lukas, 17 Nov).
- Result: Time in state is the clock because the questions concern how long a dominance state persists. Stand age measures time since stand origin, not since the current state began, and is known only as a coarse class at the first visit (where it is used to impute the pre-history, P1). The forward clock that matters for disturbance, time since the last disturbance, is in the model as TSD. A model on stand age would be a different model and is not used here.

### Model assumptions / Stated, not testable   (2026-11-18)
- Question: Which assumptions does the model make that these data cannot test?
- Old work: not applicable; no analysis and no code (Lukas, 18 Nov).
- Statement: (1) Competing exits are independent given the covariates: the exits of a state (the cause-specific hazards) are modelled separately and combined as if no unobserved factor links them. Each stand is seen leaving by one exit only, so the joint distribution of the competing times is not observable and the independence cannot be tested from the data (non-identifiability of competing risks: Tsiatis, A. (1975). A nonidentifiability aspect of the problem of competing risks. Proceedings of the National Academy of Sciences, 72(1), 20-22; see also Putter 2, 3.2). It is reasonable here because the covariates carry the shared drivers (climate, soil, disturbance flags and time since disturbance); beyond that it is assumed, not shown. (2) Censoring is non-informative: a plot that is not seen again after its last visit would, had it been followed, have had the same hazards as the plots still followed. This cannot be tested because what happens after the last visit is not observed. Abandonment is recorded (`statut_fin`: 362 plots AB, 86 SR; the cause is not recorded), and the last retained intervals of the abandoned plots look like those of the other plots (heavy harvest 25% vs 25%, ending in regen 15% vs 15%; check of 18 Nov), so there is no sign of informative censoring in what is observed; that plots leave for reasons unrelated to their forest state is otherwise assumed. The project's own handling: a plot with no change is right-censored at its last visit.


### Step 1: the hazard / Baseline rate   (2026-11-18)
- Question: How fast does each transition run by itself?
- Old work: `intercept_years_final.csv` (`R/08_final_pool.R`) correct (years scale b0y = intercept - alpha log 10, Rubin-pooled); A2 / A2b (`R/13_figures_A.R`) correct formulas, point estimates only, linear colour scale capped at 8e-3, no grouping, no draws -- partly.
- Choices (Lukas): rate = h(10 y) = alpha 10^(alpha-1) exp(b0y), per year, undisturbed, GDD / CMI / soil z = 0; groupings = all routes, origin thermal group, origin shade-tolerance group (other_temperate none, 10 routes out), type of move; group summary = median of the group's routes, per draw; uncertainty = 2,000 joint draws from Rubin's total covariance, draws with alpha <= 0 redrawn (engine option `alpha_nonpos = "redraw"`, default "stop" unchanged); every fitted transition included, no flags; output = heatmap of the 90 routes in two versions (log and linear colour scale), forest of the groups, tables. Afterwards Lukas preferred the linear heatmap (`2_01_h10_heatmap_linear`).
- Done: `R/analysis/2_01_baseline_rates.R` (+ `alpha_nonpos` option in `R/analysis/engine.R`), outputs `data-output/final/analysis/2_hazard/2_01_{h10_by_transition,h10_by_group,alpha_redraws}.csv` and `2_01_{h10_heatmap_log,h10_heatmap_linear,h10_forest_groups}` (png/pdf). The script stops unless the point row gives b0y = `intercept_years_final.csv`, alpha = `alpha_report_final.csv` and h(10) = A2 (all 90, max difference 5e-14), type of move = alpha_report class, and every route is in one group per grouping. Seed 20261118; 0 draws had alpha <= 0 (the option does act: engine default seed, 2,000 draws, cedar->other_temperate 1 draw; 100 draws identical with and without the option).
- Result: h(10) per year, median of the group's routes (95% interval over draws):

| Grouping | Group | Routes | Median h(10) | 95% interval |
|---|---|---|---|---|
| all | all | 90 | 8.1e-4 | 6.8e-4 to 9.7e-4 |
| origin thermal | temperate | 32 | 1.1e-3 | 8.1e-4 to 1.4e-3 |
| origin thermal | boreal | 21 | 8.9e-4 | 7.1e-4 to 1.3e-3 |
| origin thermal | pioneer | 25 | 6.0e-4 | 4.4e-4 to 8.3e-4 |
| origin thermal | regen | 12 | 2.5e-4 | 1.7e-4 to 4.5e-4 |
| origin tolerance | intermediate | 17 | 1.1e-3 | 7.0e-4 to 1.6e-3 |
| origin tolerance | tolerant | 24 | 8.3e-4 | 6.7e-4 to 1.1e-3 |
| origin tolerance | intolerant | 27 | 6.5e-4 | 4.6e-4 to 8.7e-4 |
| type of move | between states | 66 | 1.0e-3 | 7.7e-4 to 1.1e-3 |
| type of move | into regen | 12 | 5.0e-4 | 2.9e-4 to 1.0e-3 |
| type of move | out of regen | 12 | 2.5e-4 | 1.7e-4 to 4.5e-4 |

  Routes: min 5.1e-6 (regen->sugar_maple), median 8.1e-4, max 8.1e-3 (cedar->fir). Interval width (upper / lower of h(10)): median 4.9, max 1,468 (other_pioneer->sugar_maple, 20 events). Regen exits are the slowest group; origin thermal "regen" and tolerance "regen" and type "out of regen" are the same 12 routes. Six of these 12 are class B, so this partly reflects class B transitions; the slowest route, regen->sugar_maple, is class B.
- Classes (checker fix, 18 Nov; `class` column in `2_01_h10_by_transition.csv`, `class_composition` in `2_01_h10_by_group.csv`, letter on the heatmap cells and counts in the forest labels; all routes kept): by events without harvest (`n_harv0`, `transition_set.csv`): A = at least 15 (43 routes); B = fewer than 15, harvest term in the model (31); C = fewer than 15, no harvest term (16). Class B / C routes per group: all 31 B + 16 C of 90; regen exits 6 of 12 B; into regen 8 of 12 B; between states 17 B + 16 C of 66; origin thermal temperate 14 B + 9 C of 32, boreal 3 B + 1 C of 21, pioneer 8 B + 6 C of 25.
- Groups: group intervals (median over the posterior draws) describe the fitted routes in each group; they do not include the variation between routes. Statements that groups differ, or that a kind of move generally has an effect, rely on the random-effects tests of row 5 (and row 7a for interactions).
- Caveat (class B / C): For class B transitions (almost no events without harvest), the rate without harvest is weakly identified, so their baseline rates, ratios, undisturbed covariate effects and harvest hazard ratios are uncertain and indicate harvest dependence rather than a precise size. For class C (harvest not modelled), the baseline includes harvest-driven events.
- Caveat (carried from Model assumptions): alpha and intercept bias under the real imputation scheme has never been tested (SIM2 / SIM4 not run); possible classification flicker (changes between states that are not real) may inflate event counts, and with them rates.

### Step 1: the hazard / Ratio of reciprocal baseline rates   (2026-11-18)
- Question: Which direction dominates between two states by itself?
- Old work: absent. The nearest, `R/19_figures_D2_direction.R` (pairwise asymmetry of the 50-y reach probabilities from simulation, along GDD), is a step-3 quantity (first passage, balance point), not this row.
- Choices (Lukas): rate = h(10 y) (row 2_01), ratio of a pair = h_ab(10) / h_ba(10) with a before b in the order of the 13 states, difference of the two alphas per pair in the table (ratio at time t = ratio(10) (t / 10)^(alpha_ab - alpha_ba)); the 14 routes without a reverse route left out and listed; heatmap cell (i, j) = log2 of h_ij(10) / h_ji(10), text = plain ratio, bold = 95% interval excludes 1; groups = origin thermal-group pair, origin shade-tolerance group pair, type of pair, within-group pairs included; direction rows oriented (A -> B) / (B -> A) with A before B in boreal, pioneer, temperate, regen (tolerance: intolerant, intermediate, tolerant, regen), pairs with regen = into regen / out of regen; within-group pairs summarised as the median of |log2 ratio| (size of the asymmetry, no direction; Lukas), and, by the same argument, the pairs between non-regen states and all 38 pairs (no common direction); summary = median over the group's pairs in every draw; same 2,000 draws as row 2_01 (seed 20261118, alpha <= 0 redrawn), 95% interval over the draws.
- Done: `R/analysis/2_02_baseline_ratio.R`, shared function `baseline_draws` added to `R/analysis/engine.R` (row 2_01 refactored to use it; outputs byte-identical; dated copy of the old 2_01 script in `R/analysis/_to_delete/`; events lookup in 2_01 changed to a named vector), outputs `data-output/final/analysis/2_hazard/2_02_{ratio_by_pair,ratio_by_group,group_membership,routes_without_reverse,ratio_heatmap_cells}.csv` and `2_02_{ratio_heatmap,ratio_forest_groups}` (png/pdf). The script stops unless there are 38 pairs (12 with regen, 26 between other states), 14 routes without a reverse, and the point ratio equals h(10) of `2_01_h10_by_transition.csv` (1e-9); group medians re-computed independently from the pair table (21 groups, no difference).
- Result: 38 pairs; ratio at 10 y, median |log2| 1.75 (3.4-fold); 95% interval excludes 1 in 19 of 38 pairs; largest sugar_maple->regen / regen->sugar_maple = 48.8 (a class B pair, both routes class B, so it indicates harvest dependence rather than a precise size). Difference of the two alphas within a pair: median |delta alpha| 0.33; 95% interval excludes 0 in 10 of 38 pairs. Group medians, ratio (95% interval over draws), direction rows:

| Grouping | Pair | Pairs | Ratio |
|---|---|---|---|
| thermal | boreal vs temperate | 6 | 0.16 (0.10-0.26) |
| thermal | pioneer vs temperate | 5 | 0.19 (0.11-0.58) |
| thermal | boreal vs pioneer | 4 | 0.28 (0.20-0.44) |
| thermal | pioneer vs regen | 3 | 0.30 (0.17-0.71) |
| thermal | boreal vs regen | 4 | 1.49 (0.70-2.77) |
| thermal | temperate vs regen | 5 | 3.43 (0.68-14.5) |
| tolerance | intolerant vs intermediate | 2 | 0.31 (0.15-0.71) |
| tolerance | intolerant vs regen | 4 | 0.83 (0.33-1.5) |
| tolerance | intermediate vs regen | 3 | 1.19 (0.30-6.6) |
| tolerance | tolerant vs regen | 4 | 2.5 (0.89-4.6) |
| tolerance | intolerant vs tolerant | 4 | 3.6 (2.3-5.1) |
| tolerance | intermediate vs tolerant | 5 | 6.7 (2.9-10.2) |
| type | into regen / out of regen | 12 | 1.63 (0.64-3.35) |

  Size of the asymmetry (median fold, no direction): all 38 pairs 3.4 (2.8-4.7); between other states (26) 3.7 (2.8-5.1); within boreal (2) 5.0 (3.2-8.0); within pioneer (1) 3.1 (1.5-6.7); within temperate (8) 1.8 (1.4-3.3); within tolerant (3) 4.6 (1.4-21); within intolerant (1) 3.1 (1.5-6.7); within intermediate (2) 1.2 (1.1-4.2).
- Classes (checker fix, 18 Nov): the 38 pairs are class A 16, B 17, C 5 (pair class = worst of the two routes; `pair_class` in `2_02_ratio_by_pair.csv`, `class_composition` in `2_02_ratio_by_group.csv`, letter on the heatmap cells and counts in the forest labels). Pairs with regen: 8 of 12 class B (temperate vs regen 5 of 5, boreal vs regen 1 of 4, pioneer vs regen 2 of 3), so the into-regen / out-of-regen and temperate-vs-regen ratios partly reflect class B transitions. regen->sugar_maple is included (pair regen / sugar_maple) and flagged class B; the largest asymmetry (48.8) is that pair. All pairs kept.
- Caveat (class B / C): For class B transitions (almost no events without harvest), the rate without harvest is weakly identified, so their baseline rates, ratios, undisturbed covariate effects and harvest hazard ratios are uncertain and indicate harvest dependence rather than a precise size. For class C (harvest not modelled), the baseline includes harvest-driven events.
- Caveat (carried from Model assumptions): alpha and intercept bias under the real imputation scheme has never been tested (SIM2 / SIM4 not run); possible classification flicker (changes between states that are not real) may inflate event counts, and with them rates.

### Step 1: the hazard / alpha, test of alpha = 1   (2026-11-18)
- Question: Do rates depend on time in state (memory)?
- Old work: `alpha_report_final.csv` (`R/09_hazard_ratios.R`) correct (pooled alpha, CI on the log-alpha scale with Barnard-Rubin df); A3a / A3b / A3c (`R/13_figures_A.R`) correct display, no p-values, no grouping, point estimates -- partly; test of alpha = 1 only as "CI excludes 1", no p-values, no multiplicity -- partly; `R/12` block E1 (`synthesis_final.csv`) correct, uses `00_groups.R`, tolerance groups only, other_temperate origins excluded; thermal group and type of move absent.
- Choices (Lukas): per route pooled alpha, 95% CI as in alpha_report, test = t test of log alpha = 0 with the Barnard-Rubin df (two-sided p; CI excludes 1 = p < 0.05); multiplicity: raw p, count of CIs excluding 1, Benjamini-Hochberg (q < 0.05) beside it; groups = all routes, origin thermal group, origin shade-tolerance group (other_temperate none, 10 routes out), type of move; summary = median alpha over the group's routes in every one of the 2,000 joint draws (same seed and draws as 2_01 / 2_02, alpha <= 0 redrawn), 95% interval over the draws; E1 tolerance-group results read from `synthesis_final.csv` (not recomputed); figures = heatmap of the 90 alphas, per-route CI forest, group forest, tables; the 5 INLA-cap-flagged routes marked with a triangle and listed.
- Done: `R/analysis/2_03_alpha.R`, outputs `data-output/final/analysis/2_hazard/2_03_{alpha_by_transition,alpha_by_group,E1_tolerance_groups}.csv` and `2_03_{alpha_heatmap,alpha_forest_routes,alpha_forest_groups}` (png/pdf). The script stops unless point alpha of the draws = pooled alpha = alpha_report (1e-9), the old CI is reproduced from log_est, log_se and df_br (1e-9), "CI excludes 1" equals p < 0.05 for all 90, type of move = alpha_report class, 5 routes are cap-flagged and the E1 rows exist; BH q-values re-computed independently (no difference).
- Result: alpha per route: min 0.78, median 1.45, max 2.16; above 1 in 85 routes, below 1 in 5; the 95% CI excludes 1 in 48 routes (all above 1, none below); BH q < 0.05 in 41; df (Barnard-Rubin) 4.8 to 263. Group medians (95% interval over draws; routes with CI excluding 1 / routes):

| Grouping | Group | Median alpha | 95% interval | CI excl. 1 |
|---|---|---|---|---|
| all | all routes | 1.45 | 1.35-1.48 | 48 / 90 |
| thermal | regen | 1.73 | 1.62-1.90 | 11 / 12 |
| thermal | boreal | 1.51 | 1.39-1.61 | 15 / 21 |
| thermal | pioneer | 1.46 | 1.32-1.56 | 11 / 25 |
| thermal | temperate | 1.19 | 1.11-1.31 | 11 / 32 |
| tolerance | intolerant | 1.47 | 1.35-1.57 | 13 / 27 |
| tolerance | tolerant | 1.39 | 1.28-1.50 | 13 / 24 |
| tolerance | intermediate | 1.32 | 1.15-1.45 | 8 / 17 |
| type of move | out of regen | 1.73 | 1.62-1.90 | 11 / 12 |
| type of move | into regen | 1.53 | 1.37-1.63 | 10 / 12 |
| type of move | between states | 1.37 | 1.26-1.41 | 27 / 66 |

  E1 (random-effects meta-regression, all 80 routes; robust subset of 40 in brackets): group means of alpha intolerant 1.47 (1.53), intermediate 1.28 (1.27), tolerant 1.29 (1.34), regen 1.83 (1.86); test of any difference between the groups p = 0.082 (0.093). Cap-flagged routes (all into regen): black_spruce->regen 1.38 (p 2e-12), fir->regen 1.70, trembling_aspen->regen 2.16, other_temperate->regen 1.33 (p 0.004), sugar_maple->regen 1.20 (p 0.18).
- Caveat (carried from Model assumptions): alpha and intercept bias under the real imputation scheme has never been tested (SIM2 / SIM4 not run); alpha has the highest imputation uncertainty (fmi median 0.33).
- Caveat (checker fix, 18 Nov): memory in moves into regen depends on the imputation: black_spruce->regen and fir->regen have alpha 0.76 / 0.77 under midpoint imputation vs 1.38 / 1.70 pooled (row 1_04), and 87-90% of black_spruce->regen fits hit the INLA cap.
- Caveat (checker fix, 18 Nov): regen-exit alpha cannot be fully separated from the TSD terms (see row 8).

### Step 1: the hazard / alpha: check of the normal approximation used for the posterior draws   (2026-11-18, addendum to row 3)
- Question: is the multivariate normal from Rubin's pooled mean and total covariance, used for all posterior draws, an adequate approximation of the actual pooled posterior?
- Old work: absent. Per fit, only the exact INLA marginals and the joint covariance were saved (`fits/extras_final_m*.rds`), not the posterior samples, so the joint shape cannot be checked; the marginals can.
- Choices (Lukas): run the check (18 Nov); save it with row 3.
- Done: `R/analysis/2_03b_posterior_normal_check.py` (Python, package `rdata`; run from the project root), outputs `2_03b_posterior_normal_check.csv` (987 parameters) and `2_03b_posterior_normal_summary.csv` in `data-output/final/analysis/2_hazard/`. Actual pooled posterior per parameter = equal-weight mixture of the exact marginals of the transition's 30 used fits; compared with N(mean_T, sd_T).
- Result: the normal holds well. Largest difference of the 2.5% or 97.5% quantile, in posterior SDs:

| Parameter | n | Median | 90% below | Max | Over 0.25 SD | SD ratio (mixture / normal) |
|---|---|---|---|---|---|---|
| alpha | 90 | 0.12 | 0.20 | 0.34 | 6 | 1.00 |
| intercept | 90 | 0.07 | 0.15 | 0.26 | 1 | 1.01 |
| coefficients | 807 | 0.06 | 0.07 | 0.49 | 3 | 1.02 |

  Worst: black_spruce->regen fire terms (0.49, 0.40 SD) and interactions (0.24-0.26), the transition where most candidate fits failed the screen; alpha in a few sparse transitions (trembling_aspen->regen, other_pioneer->sugar_maple, cedar->other_temperate, white_birch->sugar_maple: 0.25-0.34 SD; skewness up to 0.64).
- Caveat: posterior draws rest on a normal approximation of the joint posterior; it shifts no interval endpoint by more than half an SD, and only about ten of 987 parameters by more than a quarter SD. If a headline result rests on one of those parameters (most likely black_spruce->regen's fire effect), use the exact mixture there. The joint shape of the dependence between parameters cannot be checked (only marginals saved); INLA marginals have ~43 grid points, so part of the small differences is numerical.

### Step 1: the hazard / GDD, CMI, soil effects   (2026-11-18)
- Question: How do climate and site change the rates? (HR per +1 SD, undisturbed plots, other covariates at the mean; no time conversion involved.)
- Old work: `hazard_ratios_final.csv` rows `per_sd_*` (`R/09`) correct (log HR = pooled beta, checked in `R/09`); A4a / A4b (`R/13_figures_A.R`) partly (no p-values, no multiplicity, no groups); `R/12` block A (A1 class means, A2 thermophilization, A3 regen exits; `synthesis_final.csv`) partly (class = type of move only, no thermal / tolerance group, regressions on state-affinity indices that come from the same data); group summaries by draw absent.
- Choices (Lukas): per route HR with the old CI, t test of log HR = 0 (Barnard-Rubin df), raw p, count of CIs excluding 1, Benjamini-Hochberg within each covariate; groupings = all routes, origin thermal group, origin tolerance group (other_temperate none), type of move, plus group pairs (origin -> destination thermal group; origin -> destination tolerance group, routes with both groups known); summary = median log HR of the group's routes in every one of the 2,000 joint draws (same seed and draws as rows 2_01-2_03), shown as HR, 95% interval over the draws; direction counts (CI above 1 / below 1 / unclear, BH counts); A2 / A3 read from `synthesis_final.csv`; figures = heatmap (90 routes x 3 covariates, log colour scale, capped 0.25-4), group forests, group-pair forests, tables.
- Done: `R/analysis/2_04_climate_soil.R`, outputs `2_04_{hr_by_transition,hr_by_group,A_thermophilization}.csv`, `2_04_hr_heatmap`, `2_04_hr_forest_groups`, `2_04_hr_forest_group_pairs` (png/pdf). Stop checks: 90 / 90 / 89 routes, only regen->sugar_maple without GDD, draw point = pooled beta = log_hr (1e-9), old CI and p reproduced (1e-6), CI excludes 1 = p < 0.05.
- Result (per route; BH within covariate):

| Covariate | Routes | HR min / median / max | CI above 1 | CI below 1 | unclear | BH q<0.05 (up / down) |
|---|---|---|---|---|---|---|
| GDD | 89 | 0.09 / 1.42 / 28.3 | 32 | 14 | 43 | 34 (24 / 10) |
| CMI | 90 | 0.28 / 0.95 / 2.40 | 14 | 16 | 60 | 21 (10 / 11) |
| soil PC1 | 90 | 0.32 / 0.95 / 1.87 | 6 | 18 | 66 | 17 (6 / 11) |

  Group medians (HR, 95% interval over draws): GDD all routes 1.42 (1.16-1.58); origin boreal 1.34, pioneer 1.57, temperate 0.52 (0.45-0.95), regen 4.89 (3.30-6.49); into regen 0.61 (0.40-0.99). CMI: boreal origins 0.81 (0.68-0.86), tolerant origins 0.83 (0.71-0.87), regen origins 1.14 (1.01-1.34). Soil: regen origins 0.80 (0.74-0.87), into regen 1.16 (1.05-1.26), tolerant origins 0.90 (0.82-0.99). A2 (R/12, between-state routes): GDD slope on the change in state GDD index ratio 3.14 (2.56-3.85), soil 1.48 (1.25-1.74), CMI 1.18 (0.89-1.57, p 0.26); A3 (regen exits vs destination index): GDD 3.54 (1.50-8.36), soil 2.75 (2.06-3.66), CMI 1.72 (0.93-3.21).
- Caveat: A2 / A3 use affinity indices computed from the same data (partly expected). Only for GDD one route fewer in groups with regen->sugar_maple (no term, A11).
- Fix (checker, 18 Nov): one source for the standard errors, `pooled_final` (Rubin total variance, as in the draws and rows 6-7): HR = exp(pooled beta), SE and Barnard-Rubin df from there (the 09 rows' SE differ by up to 1.2%). Counts in the table above are the recomputed ones: CI below 1 for GDD 14 (was 13), CI above 1 for CMI 14 (was 15), CI below 1 for soil 18 (was 17); the BH counts and HR ranges are unchanged; "CI excludes 1" changed for one route per covariate.
- Classes (checker fix): class B / C routes per group: all routes 30 B + 16 C of 89 (GDD), 31 B + 16 C of 90 (CMI, soil); regen origins 5 of 11 B (GDD; 6 of 12 for CMI and soil); into regen 8 of 12 B. The regen-origin GDD effect (4.89) and the into-regen effects partly reflect class B transitions (undisturbed covariate effects of class B routes are weakly identified).
- Caveat (class B / C): For class B transitions (almost no events without harvest), the rate without harvest is weakly identified, so their baseline rates, ratios, undisturbed covariate effects and harvest hazard ratios are uncertain and indicate harvest dependence rather than a precise size. For class C (harvest not modelled), the baseline includes harvest-driven events.

### Step 1: the hazard / Do effects differ between transitions   (2026-11-18)
- Question: Is the GDD / CMI / soil effect (log HR per SD) the same for all routes, or does it differ (heterogeneity across transitions)?
- Old work: `R/12` block A (`synthesis_final.csv`, metafor `rma.mv`, REML, crossed random effects origin / destination / route) -- partly: the fit is correct and reused, but A1 (`~ class - 1`) has QM = test that ALL class means are 0 (no climate effect), NOT a test of differences between classes; no heterogeneity statistics (Q, tau^2, I^2) were reported; no thermal / tolerance group; variance components stored (`sigma2`) but not reported.
- Choices (Lukas): common-effect test = no-moderator multilevel model, Q (df = k - 1), tau^2 and I^2 per covariate; moderators tested for any difference between groups (intercept model, QM): type of move, origin thermal group, origin tolerance group (other_temperate none), thermal group pair, tolerance group pair, each beside the no-moderator model on the same routes; variance partition (origin / destination / route-specific / sampling); all routes only (89 / 90 / 90), no robust subset; fit function `fit_meta` moved into `engine.R`; table plus variance-partition chart.
- Done: `R/analysis/2_05_heterogeneity.R` (+ `fit_meta` in `engine.R`), outputs `2_05_heterogeneity.csv`, `2_05_variance_partition.csv`, `2_05_variance_partition` (png/pdf). Check (script stops otherwise): the class-means model reproduces R/12 A1 estimates (1e-6) for all three covariates; 89 / 90 / 90 routes.
- Result (no moderator): Q test of a common effect p < 1e-47 for all three; tau^2 (log scale) GDD 1.46, CMI 0.13, soil 0.11; I^2 94%, 86%, 89%; true route effects (HR, central 95%): GDD 0.10-11.1, CMI 0.46-1.85, soil 0.47-1.75. Variance partition (origin / destination / route-specific / sampling): GDD 35 / 52 / 8 / 6%; CMI 17 / 39 / 30 / 14%; soil 9 / 63 / 16 / 11%.

| Moderator (any difference between groups) | GDD QM p (tau^2) | CMI QM p (tau^2) | soil QM p (tau^2) |
|---|---|---|---|
| none | (1.46) | (0.13) | (0.11) |
| type of move | 0.012 (1.29) | 0.27 (0.14) | 0.36 (0.11) |
| origin thermal group | 3e-12 (0.98) | 0.12 (0.12) | 0.38 (0.11) |
| origin shade tolerance (79-80 routes) | 4e-4 (1.05; 1.39 without) | 0.096 (0.14) | 0.38 (0.12) |
| thermal group pair | 5e-10 (0.53) | 0.068 (0.13) | 0.93 (0.13) |
| tolerance group pair (68-69 routes) | 6e-6 (0.69; 1.25 without) | 0.010 (0.10; 0.15 without) | 0.23 (0.15) |

- Red flag: none. The Q test is passed trivially (all p < 1e-47); the informative numbers are tau^2, I^2 and which moderator removes variance. Correction: my row-5 opening message quoted A1 QM p = 0.030 as "means differ by type of move"; that p tests all means = 0. The test of differences by type of move is p = 0.012 (GDD), 0.27 (CMI), 0.36 (soil).
- Reading (final, after discussion with Lukas): the route effects are ecological quantities (a state is a species group), so differences between routes are ecological, not noise. (1) GDD: organised by the user-defined thermal group pair (tau^2 1.46 -> 0.53), a grouping independent of these data. (2) A2 / A3 of R/12 use affinity indices (mean z of the covariate over the visits in a state) built from the same data. Same-data indices cannot count as independent confirmation, but the pattern is not mechanical: the same construction gives a large slope for GDD (3.14), a smaller one for soil (1.48; regen exits 2.75) and none for CMI (1.18, 0.89-1.57, p 0.26). So soil effects follow the soil affinity of the destination state (consistent with, not proof of, a soil gradient), whereas thermal, tolerance and type-of-move groups explain nothing for soil. (3) CMI: no grouping and no index explains the differences between routes; the one p = 0.010 (tolerance pair) is 1 of 15 moderator tests (Bonferroni 0.0033) and is not counted. What organises CMI (e.g. a drought-tolerance grouping) is untested.
- Note: the multilevel mean HR (GDD 1.04, CMI 0.92, soil 0.91) is a mean of log HR with origin / destination effects, not the group medians of row 4 (GDD 1.42).

### Step 1: the hazard / Disturbance effects and decay with TSD, 6a: raw beta_d and c_d   (2026-11-18)
- Question: What are the fitted disturbance parameters? Per disturbance d: beta_d (columns fire_f, pest_f, harv_light, harv_heavy) = effect at TSD = 0 and mean GDD (log HR against undisturbed); c_d (tsd_<d>) = change of that log effect per unit of log(TSD in years + 1). exp(beta_d) is the starting point of the curve, not "the disturbance effect"; the effect at observed times is 6b (open).
- Old work: `hazard_ratios_final.csv` (`R/09`) has `<d>_tsd_coef` (= exp(c), no reading noted) but no beta_d row (only the main-term-only route); `R/14_figures_A5.R` A5 and `R/13_figures_A.R` A4e show per-route coefficients / combinations without p-values or groups -- partly; `R/12` B1 / D1 summarise combinations and c by type of move only, no thermal / tolerance group -- partly.
- Choices (Lukas): split the row into 6a (raw parameters) and 6b (combined effect and decay, choices to be asked after 6a); exp(beta_d) and exp(c_d) per route and disturbance type with pooled 95% CI; t test with Barnard-Rubin df, raw p, BH within parameter x disturbance type; groups per disturbance type and parameter = all routes, origin thermal group, origin tolerance group, type of move, thermal group pair, tolerance group pair, every cell shown with its n (no minimum, no flags for low-event routes: filtered in the fits); group summary = median log parameter over the group's routes in every one of the 2,000 joint draws (same draws as rows 2_01-2_05), shown as a multiplier, 95% interval over the draws; figures = 4-panel heatmaps, group forests, group-pair forests, tables.
- Done: `R/analysis/2_06a_disturbance_raw.R`, outputs `2_06a_raw_by_transition.csv`, `2_06a_raw_by_group.csv`, `2_06a_{beta,c}_heatmap`, `2_06a_{beta,c}_forest_groups`, `2_06a_{beta,c}_forest_group_pairs` (png/pdf). Checks (script stops otherwise): 14 / 28 / 69 / 69 routes with beta and 14 / 28 / 69 / 68 with c (the one heavy-harvest route without c has main term only, A6); draw point = pooled estimate (1e-9); old `_tsd_coef` rows have the same estimate (1e-9). SE and df are taken from `pooled_final` (same source as the draws and as beta, which has no old rows); the old 09 rows have 0.7-1.4% different SE (Rubin variance recomputed in 09); no route's "CI excludes 1" differs for c. Row 4 used the 09 rows' SE (same size of difference, not re-checked).
- Result (per route; BH within parameter x disturbance type):

| Parameter | Disturbance | Routes | Multiplier min / median / max | CI above 1 | CI below 1 | unclear | BH (up / down) |
|---|---|---|---|---|---|---|---|
| exp(beta) | fire | 14 | 0.04 / 1.5 / 253 | 4 | 2 | 8 | 4 / 2 |
| exp(beta) | pest | 28 | 0.006 / 2.8 / 33 | 10 | 2 | 16 | 10 / 2 |
| exp(beta) | light harvest | 69 | 0.10 / 5.6 / 558 | 29 | 0 | 40 | 23 / 0 |
| exp(beta) | heavy harvest | 69 | 0.04 / 1.8 / 1835 | 17 | 2 | 50 | 14 / 2 |
| exp(c) | fire | 14 | 0.27 / 1.13 / 1.96 | 2 | 4 | 8 | 2 / 4 |
| exp(c) | pest | 28 | 0.39 / 0.88 / 3.7 | 7 | 11 | 10 | 5 / 10 |
| exp(c) | light harvest | 69 | 0.18 / 0.67 / 2.1 | 3 | 24 | 42 | 0 / 12 |
| exp(c) | heavy harvest | 68 | 0.18 / 0.90 / 2.4 | 8 | 15 | 45 | 3 / 14 |

  Group medians (multiplier, 95% interval over draws): exp(beta) all routes: fire 1.15 (0.48-5.1), pest 2.8 (1.6-4.9), light harvest 5.6 (4.0-8.9), heavy harvest 1.8 (1.4-3.3). By type of move, into regen: fire 168 (85-312, n 4), light harvest 50 (26-141, n 12), heavy harvest 428 (213-688, n 12), pest 2.3 (0.9-10, n 3); out of regen: fire 1.1, pest 1.4, light 3.6, heavy 0.85; between states: fire 0.19 (n 6), pest 3.6, light 4.4, heavy 1.6. exp(c) into regen: fire 0.30 (0.26-0.36), pest 0.51, light harvest 0.24 (0.18-0.32), heavy harvest 0.34 (0.31-0.40); out of regen: fire 1.16, pest 1.43 (1.12-1.82), light 1.05, heavy 1.33 (1.10-1.63); between states: light harvest 0.75, pest 0.76, heavy 0.91, fire 1.33. Boreal origins, pest: exp(beta) 12.7 (7.4-16), exp(c) 0.52 (0.45-0.59).
- Reading: beta and c are to be read together (6b); a large beta with a small c (into regen) is a strong effect right after the disturbance that fades fast. n per group is small for fire (14 routes; several pair cells n = 1-3).
- Caveat (carried to 6b, from Model assumptions): the model predicts too few changes in disturbed intervals (observed / predicted 1.22 against 1.02 undisturbed), so disturbance effects may be understated; legacy TSD is partly imputed (dated share of legacy flags: fire 72%, pest 33%, light harvest 27%, heavy harvest 58%).
- Classes (checker fix, 18 Nov): regen->sugar_maple (class B) is included in the light and heavy harvest rows (69 routes each). Class B routes per group, light and heavy harvest: into regen 8 of 12, regen exits 6 of 12, between states 17 of 45 (16 of 44 for c, heavy); fire and pest groups contain none. The large harvest multipliers into regen (light 50, heavy 428) and the regen-exit values partly reflect class B transitions.
- Caveat (class B / C): For class B transitions (almost no events without harvest), the rate without harvest is weakly identified, so their baseline rates, ratios, undisturbed covariate effects and harvest hazard ratios are uncertain and indicate harvest dependence rather than a precise size. For class C (harvest not modelled), the baseline includes harvest-driven events.


## Row 6b: combined disturbance effect HR(tau), 18 Nov
- Question: size of the disturbed-vs-undisturbed hazard ratio at observed times since disturbance (HR(tau) = exp(beta_d + c_d log(tau+1)) at mean GDD) and whether HR(tau) differs from 1.
- Old work: R/09 (grid 1/10/30/60) and A5 `lincomb`; partly (grid not chosen by Lukas, bound rows).
- Choices (Lukas): horizon 1, 10, 25, 50 y; heatmaps at each tau; "+" marks tau outside the route's event TSD range (p05-p95); t test per route and tau, BH within disturbance x tau; fades/strengthens/no clear change label taken from the 6a test of c; groups as in 6a with n on every cell; group-pair forests; continuous decay plot (type of move, origin thermal group; solid inside observed range, dashed outside). No tau*, no per-route decay test.
- Done: `lincomb` reproduces the 09 `<d>_vs_none` rows (708 contrasts, max diff 2e-14) and the draw-based point at tau 1/10/25/50. Excluded: other_temperate->yellow_birch heavy harvest (no c term). regen->sugar_maple (class B, no events without harvest, so the old 09 rows give only a bound) is included from the pooled model terms (checker fix, 18 Nov), as in 6a: light harvest 69, heavy harvest 68 routes.
- Result (routes with CI above 1 / below 1 / unclear; routes outside observed range; recomputed with regen->sugar_maple): fire (14) tau1 4/2/8, 13 outside; tau10 5/2/7, 10; tau25 5/3/6, 5; tau50 2/2/10, 0. Pest (28) 12/2/14, 28; 14/2/12, 5; 12/1/15, 1; 11/4/13, 11. Light harvest (69) 32/0/37, 68; 26/0/43, 5; 17/1/51, 10; 12/1/56, 67. Heavy harvest (68) 18/2/48, 61; 24/2/42, 21; 24/0/44, 11; 21/1/46, 37. Median HR at tau 1/10/25/50: fire 1.44/1.27/1.21/1.02; pest 2.69/1.79/1.40/1.37; light 4.79/2.28/1.51/1.32; heavy 1.80/1.56/1.56/1.62. Change labels (from 6a c test): fire fades 6, none 8; pest fades 17, strengthens 1, none 10; light harvest fades 27, none 42; heavy harvest fades 22, strengthens 1, none 45.
- Red flag: none.
- Caveat: at tau=1 almost all routes, and light harvest at tau=50, lie outside their observed event TSD range (fire 13/14, pest 28/28, light 68/69, heavy 61/68 at tau=1; light 67/69 at tau=50). These cells are marked "+" / dashed; they are model extrapolation (log(TSD+1) form), size of any error not tested.
- Caveat (carried): legacy TSD partly imputed; model predicts 13-16% fewer changes than observed (mostly in disturbed intervals).
- Classes (checker fix): class B routes in the harvest groups as in 6a (into regen 8 of 12, regen exits 6 of 12); the harvest hazard ratios of class B routes, and so the heavy-harvest effect on moves into regen, indicate harvest dependence rather than a precise size.
- Caveat (class B / C): as in row 1 (class column in the route table, class composition of every group in the group table; all routes kept).


## Row 7a: raw GDD x disturbance interaction, 18 Nov
- Question: does the GDD effect differ between disturbed and undisturbed stands? Quantity: exp(beta_GDDxd) = ratio of the hazard ratio per +1 SD GDD, disturbed / undisturbed (1 = same).
- Old work: partly (09 rows, R/12 block C, A5c/d; C tests are "mean = 0" tests; no per-route multiplicity-corrected test, no groups with n, no matrices).
- Choices (Lukas): split 7a (raw) / 7b (combined effect at GDD z = -1/0/+1); per-route t test of beta_GDDxd = 0 (pooled_final SE/df), BH within disturbance type; label per route (no clear change / weakens / strengthens, from p < 0.05 and sign of beta_GDDxd vs beta_GDD); six groupings with n, matrices, forests, pair forests; cross-route tests C1, C2 (mean per type, types differ), Q/tau2/I2, and old C4 (kept). Engine: `fit_meta` adds an estimate-level random term when a route has several estimates (as R/12 fit_mv; row 5 unaffected).
- Done: 177 route x type pairs (fire 14, pest 28, light harvest 68, heavy harvest 67); regen->sugar_maple excluded (no GDD main term, A11). Checks: estimate = 09 row (1e-9); SE pooled_final vs 09 within 0.9% (0 routes change "CI excludes 1"); C1, C2, C4 reproduce synthesis_final.csv.
- Result (routes with CI above 1 / below 1 / unclear; BH up/down): fire 1/1/12, 0/0; pest 2/1/25, 0/0; light harvest 0/11/57, 0/4; heavy harvest 2/8/57, 2/4. Median exp(interaction): fire 0.81, pest 0.96, light 0.75, heavy 1.10. Labels: fire weakens 2; pest weakens 1, strengthens 2; light weakens 11; heavy weakens 9, strengthens 1; the rest no clear change. In 11 of the 23 "weakens" routes the interaction is larger than beta_GDD, so the GDD slope in disturbed stands has the opposite sign of beta_GDD.
- Groups: regen exits (out of regen) are the lowest: light harvest 0.41 [0.25, 0.54], heavy harvest 0.39 [0.32, 0.58] (n = 11 each; 5 of 11 class B, so partly reflects class B transitions); all other group medians have intervals including 1 except boreal light harvest (0.70 [0.48, 0.93]) and pest regen origin (0.73 [0.53, 0.99]).
- Meta (all means = 0 tests, not difference tests): C1 overall 0.946 [0.80, 1.12], p = 0.52; C2 fire 1.13 (p = 0.43), pest 1.21 (p = 0.12), light harvest 0.74 (p = 0.006), heavy harvest 1.07 (p = 0.56); joint test of all four means = 0: p = 1e-4; types differ: p = 4e-5; Q = 371 (df 173), tau2 = 0.17, I2 = 0.54; C4 dSTI slope 0.98 [0.82, 1.17], p = 0.84 (k = 116).
- Red flag: none.
- Caveat: SE for the per-route tests from pooled_final, for the meta-regression from the 09 rows (as R/12); difference <= 0.9%. Carried: legacy TSD partly imputed; model predicts 13-16% fewer changes than observed (mostly in disturbed intervals).
- Classes (checker fix, 18 Nov): class B routes in the harvest groups: into regen 8 of 12, regen exits 5 of 11, between states 17 of 45 (light) / 16 of 44 (heavy); fire and pest groups none.
- Caveat (class B / C): For class B transitions (almost no events without harvest), the rate without harvest is weakly identified, so their baseline rates, ratios, undisturbed covariate effects and harvest hazard ratios are uncertain and indicate harvest dependence rather than a precise size. For class C (harvest not modelled), the baseline includes harvest-driven events.


## Row 7b: disturbance effect at GDD z = -1 / 0 / +1, 18 Nov
- Question: size of the disturbed-vs-undisturbed hazard ratio at three GDD values, HR(z, tau) = exp(beta_d + beta_GDDxd z + c_d log(tau + 1)); z = 0 is the 6b value.
- Choices (Lukas, as proposed): quantity above; matrices at tau = 10 y only (one figure per disturbance, 3 panels z); group forests, pair forests and tables at tau = 1, 10, 25, 50 for each z; "+" when tau is outside the route's event TSD range (p05-p95) or z outside the 5th-95th percentile of GDD in the route's disturbed at-risk intervals (both flags in the table); t test per route, z and tau, BH within disturbance x z x tau; groups as 6b (n on every cell). Routes as 6b (14 / 28 / 68 / 67).
- Checks: lincomb reproduces the 09 rows `<d>_vs_none z=-1/0/1 tau=1/10/30/60y` (2124 contrasts, max diff 2e-14); draw point = lincomb at all z and tau; z = 0 equals the 6b table.
- Result (all-routes group median HR, 95% interval in the table), z = -1 / 0 / +1: tau 10: fire 1.24/1.13/1.18; pest 1.74/1.79/1.72; light harvest 2.78/2.21/1.80; heavy harvest 1.68/1.54/1.62. tau 50: fire 1.37/1.02/0.69; pest 1.27/1.37/1.40; light harvest 1.70/1.31/0.95; heavy harvest 1.65/1.61/1.83. tau 1: light harvest 5.47/4.64/3.11. Light harvest falls with GDD at every tau (as the interaction mean 0.74 in 7a); the other three show no consistent pattern.
- Red flag: none.
- Caveat: z outside the observed GDD range of the route's disturbed stands: light harvest z = -1 in 68/68 routes, heavy harvest z = -1 in 40/67, fire z = +1 in 12/14, pest z = +1 in 25/28 (pest z = -1: 10/28); z = 0 is outside in 0-13 routes. These cells are marked "+". Carried: legacy TSD partly imputed; model predicts 13-16% fewer changes than observed (mostly in disturbed intervals).
- Classes (checker fix): as 7a (harvest groups: into regen 8 of 12 class B, regen exits 5 of 11). Class B / C caveat as in 7a.


## Row 8: alpha vs the TSD terms in regen exits, 18 Nov
- Question: in a regen exit time in state and time since disturbance (TSD) run on nearly the same clock (h ~ t^(alpha-1) (TSD+1)^c); can memory (alpha) and recovery (c) be separated?
- Answer: memory and recovery can be separated only partly, least for heavy harvest and fire, where time in state and time since disturbance coincide in 57-68% of intervals.
- Old work: partly (R/25_I11: posterior correlation alpha <-> TSD term per route, summaries only; no data-side check, no identified combination, no figure).
- Choices (Lukas): (1) recompute r(alpha, c_d) from the pooled total covariance for all route x disturbance pairs (179; 32 in the 12 regen exits); (2) data-side check: correlation of log(time in state at interval end + 1) with log(TSD + 1) in regen-origin at-risk intervals with the disturbance on, median and range over the 30 imputations (a0 cache of 1_05), plus median TSD - time in state and share within 2 y; (3) identified combination alpha_eff(t) = alpha + c t/(t+1) (local shape where TSD = time in state) at t = 1, 10, 25, 50 y, 95% interval over the 2,000 draws; (5) no thresholds, no flags; refit without TSD terms deferred by Lukas.
- Checks: r reproduces the old I11 file (1e-6; 179 pairs, 32 in regen exits); draw point = pooled alpha and c (1e-9).
- Result: r(alpha, c) in regen exits, median [range]: heavy harvest -0.41 [-0.63, -0.14] (12 routes); light harvest -0.16 [-0.31, -0.03] (12); fire -0.22 [-0.26, -0.21] (4); pest -0.03 [-0.07, +0.03] (4). Other routes: max |r| 0.25. Data side (log-log correlation of the two clocks, median [range over imputations]; median TSD minus time in state; share within 2 y): fire 0.44 [0.40, 0.48]; 0 y; 57%. Pest 0.08 [0.03, 0.12]; -1.9 y; 22%. Light harvest 0.23 [0.18, 0.27]; -11 y; 14%. Heavy harvest 0.52 [0.49, 0.55]; 0 y; 68%. alpha_eff 95% interval excludes 1 (pairs): t = 1: fire 4/4, pest 4/4, light harvest 9/12, heavy harvest 11/12; t = 50: 3/4, 4/4, 8/12, 10/12. Median alpha_eff t = 1 -> 50: fire 1.94 -> 2.02, pest 1.93 -> 2.15, light harvest 1.83 -> 1.89, heavy harvest 1.83 -> 1.89.
- Red flag: none.
- Caveat: alpha_eff(t) reads TSD as time in state, which holds in about 57% (fire) and 68% (heavy harvest) of the intervals (within 2 y) but only 22% (pest) and 14% (light harvest), where the disturbance usually comes later in the state (median 11 y for light harvest). Carried: legacy TSD partly imputed; model predicts 13-16% fewer changes than observed.


## Row 9: previous-state check (semi-Markov), 18 Nov
- Question: given the current state and time in it, does the state before the current one change where the stand goes? No refit.
- Old work: partly (1_05b D9/T3: returns to the previous state 947 observed vs 462 predicted; split by previous-state thermal group, returns only).
- Choices (Lukas): (1) set = intervals starting in a state entered by exactly one earlier observed change (previous state unique, selected on history only), heavy-disturbance-date intervals excluded as in D9; (2) units: current x previous state (regen first, all previous states), other current states by thermal group pair, n in every cell; (3) per cell observed vs predicted count, share, ratio for stay / return / other change, other destinations as shares of non-return changes; (4) row 5 engine, imputation-1 time in state, point estimate + 100 draws, 95% band over draws; (5) no test, no thresholds; (6) tables + two figures.
- Checks: D9 set reproduces 1_05b (8,606 intervals, 947 observed, 462.3 predicted); all probability rows sum to 1 (1e-8).
- Result (set, 7,012 intervals): stay 5050 obs vs 5539 pred (0.91); return 806 vs 403 (2.00; band 1.89-2.03); other change 1156 vs 1070 (1.08). Returns exceed prediction in 10 of 12 current-by-previous thermal pairs (1.2-8.7x; largest where previous and current are in the same group: pioneer/pioneer 8.6, temperate/pioneer 8.7, temperate/temperate 4.8). Exceptions: stands now boreal or pioneer coming from regen (0.35, 0.28; over-predicted), temperate from regen 1.15. In regen, return ratio by previous state: jack pine 4.5, trembling aspen 6.5, sugar maple 5.4, yellow birch 9.0, black spruce 1.8, fir 1.6. Non-return destinations in regen follow the prediction less clearly (small cells).
- Caveat (finding): the semi-Markov check fails. History matters for returns: stands go back to the previous state about twice as often as predicted (806 observed vs 403), in 10 of 12 thermal pairs; this is either a violation of the semi-Markov property or classification flicker (D9 margin result: returns start nearer the classification threshold), not decided here. The long-run result that harvest pulls the warm half towards boreal depends on the legacy robustness test planned for later.
- Caveat: time in state from imputation 1 only; band = parameter draws only; cells with few intervals (n < 40) are noisy. Two point values lie outside their draw band (stay 5539 vs band 5453-5517; other change 1070 vs band 1091-1143): the draws average a non-linear function, so their median need not equal the point value.


### Step 2: one stay / 1. Chance of still being in the state at 10/25/50 y   (2026-11-19)
- Question: How persistent is each state? Quantity: S_i(t) = exp(-sum_j H_ij(t)), t = 10 / 25 / 50 y from entry (time in state 0), all exits of the state competing.
- Superseded: the 18 Nov version (scenario clock: a = 10 / 25 / 40 y in the state, disturbance now, 17 scenarios per state, regen entry set) was replaced by the redrawn plan of 19 Nov (rows 1-5 at the reference stand, drivers in row 6). Its outputs are in `data-output/final/analysis/3_one_stay/_to_delete/2026-11-18_scenario_clock/`, its script in `R/analysis/_to_delete/3_01_persistence_2026-11-18_scenario_clock.R`. The calculation `stay_curve` (engine) is reused; an outer() argument-order bug of its first version (alpha^(a + t) instead of (a + t)^alpha) had been caught by the monotonicity check, diagnosed on the actual increments and fixed on 18 Nov.
- Old work: `R/16_figures_B.R` (`run_origin`, `B1_curves_point.csv`) -- partly: same S and grid, but its own draws, draws only at 50 y, 100-y curves, no step check; used as a check (below). `R/20_figures_D3_real_plots.R` not used (real plots are Steps 3-4; it evaluates part of `17_figures_C.R` by line number, brief section 6).
- Choices (Lukas; plan, Conventions "Step 2 design"): reference stand = from entry, undisturbed, GDD, CMI, soil z = 0, the same for all 13 states (regen included, no special cases); no driver varied (row 6); 2,000 joint draws (seed 20261118 as Step 1, alpha <= 0 redrawn), 95% interval over the draws, point = pooled estimates; grid 0.1 y; groups per state, thermal group, shade-tolerance group (other_temperate none), group value = median of the group's states per draw; type of move not defined for S (row 3).
- Done: `R/analysis/3_01_persistence.R` (calculation `stay_curve` in `R/analysis/engine.R`); outputs `data-output/final/analysis/3_one_stay/3_01_{stay_by_state,stay_by_group,grid_check}.csv` and `3_01_{by_state,by_group}` (png/pdf). Script stops unless S equals the closed form exp(-sum e^b0y t^alpha) for every draw (13 states x 3 horizons, max difference 2e-16), the point estimate reproduces the old `B1_curves_point.csv` (39 cells, max difference 6e-16), S is in [0, 1] and non-increasing in t and across the horizons, and the point alpha equals `alpha_report_final.csv`. Grid: S at constant covariates is exact on any step; 0.5 and 0.01 y give the same values as 0.1 y (max difference 0).
- Result: S_i(t) from entry (point; 95% interval over draws for S(50)):

| State | Exits kept | S(10) | S(25) | S(50) | S(50) 95% |
|---|---|---|---|---|---|
| regen | 12 | 0.93 | 0.68 | 0.24 | 0.18-0.30 |
| jack_pine | 2 | 0.96 | 0.81 | 0.53 | 0.36-0.66 |
| white_spruce | 5 | 0.90 | 0.70 | 0.40 | 0.28-0.49 |
| black_spruce | 4 | 0.97 | 0.91 | 0.81 | 0.77-0.84 |
| fir | 10 | 0.94 | 0.76 | 0.43 | 0.38-0.47 |
| white_birch | 10 | 0.91 | 0.72 | 0.42 | 0.36-0.47 |
| trembling_aspen | 9 | 0.94 | 0.78 | 0.49 | 0.41-0.54 |
| other_pioneer | 6 | 0.93 | 0.79 | 0.54 | 0.33-0.63 |
| yellow_birch | 7 | 0.92 | 0.79 | 0.59 | 0.46-0.66 |
| red_maple | 6 | 0.91 | 0.71 | 0.43 | 0.26-0.53 |
| sugar_maple | 5 | 0.97 | 0.91 | 0.83 | 0.70-0.88 |
| cedar | 4 | 0.92 | 0.79 | 0.61 | 0.41-0.74 |
| other_temperate | 10 | 0.89 | 0.69 | 0.40 | 0.27-0.46 |

  Groups (median of the group's states; S(10) / S(25) / S(50), 95% interval of S(50)): all 13 states 0.93 / 0.78 / 0.49 (0.42-0.52); regen 0.93 / 0.68 / 0.24 (0.18-0.30); boreal 0.95 / 0.79 / 0.48 (0.40-0.55); pioneer 0.93 / 0.78 / 0.49 (0.39-0.53); temperate 0.92 / 0.79 / 0.59 (0.43-0.64); intolerant 0.94 / 0.79 / 0.51 (0.41-0.54); tolerant 0.95 / 0.84 / 0.62 (0.56-0.65); intermediate 0.92 / 0.79 / 0.59 (0.43-0.64). Group intervals describe the fitted states; they are not tests of group differences (brief section 5). Regen is the least persistent state (S(50) 0.24); black spruce and sugar maple are the most persistent (0.81, 0.83); intervals are widest for jack pine, other pioneer, cedar and red maple.
- Red flag: none.
- Caveat (class, sentence from brief section 5): Undisturbed scenarios partly rest on transitions that practically only occur after harvest (Step 1, class B), so undisturbed results are less certain for states with many such exits, mainly regen and several temperate states.
- Caveat (finding, Model assumptions): the model predicts 13-16% fewer changes than observed (1.22 in disturbed intervals, 1.02 undisturbed), so persistence is likely overstated.
- Caveat (finding, Model assumptions / brief section 5): instantaneous moves into regen at a heavy disturbance are under-predicted and returns to the previous state occur about twice as often as predicted. S counts the first exit only: a stand that leaves and returns counts as having left (returns are Step 3).


### Step 2: one stay / 2. Mean time in state   (2026-11-19)
- Question: How long does a stand stay in its state (pace)? Quantity: m_i = integral from 0 to infinity of S_i(t) dt, from entry, all exits competing, at the reference stand (undisturbed, GDD, CMI, soil z = 0), the same for all 13 states.
- Old work: `R/16_figures_B.R` (`rmst`, output `B2_residence_time.csv`) -- partly: same S, from entry, GDD 0 undisturbed among its scenarios, but the integral stops at 50 y ("years spent in the state, out of the first 50"), own 500 draws; no old script integrates S to infinity. Used as a check (below). `R/23b` E5, `R/13_figures_A.R` t_c and `R/26c` "turnover" are other quantities.
- Choices (Lukas): integral to infinity, computed as a finite integral to T with S(T) < 1e-8, doubling T changes nothing (option 2, 19 Nov); no time grid (S is exact at the reference stand); 2,000 joint draws as row 1; point estimate, median over the draws, 95% interval over the draws; groups per state, thermal group, shade-tolerance group (other_temperate none), median of the group's states per draw; no scenarios (row 6).
- Done: `R/analysis/3_02_mean_time.R` and `mean_time_draws` in `R/analysis/engine.R` (integral in doubling pieces so a curve that stays near 1 for long cannot be missed; then one extra piece [T, 2T] as the doubling check). Outputs `data-output/final/analysis/3_one_stay/3_02_{mean_time_by_state,mean_time_by_group}.csv` and `3_02_{by_state,by_group}` (png/pdf). Script stops unless: the closed form Gamma(1 + 1/alpha) rate^(-1/alpha) is reproduced for a single exit (alpha 1.5 and 0.7) and for two exits with equal alpha (relative difference <= 4e-10); S(10/25/50) from the same formula equals row 1 (6.7e-16); the 0-50 y integral reproduces the old `B2_residence_time.csv` at GDD 0 for all 13 states (difference < 5e-5 y); m is larger than the 0-50 y integral; and the share added by the doubling piece is below 1e-6 for every draw (max 1.5e-8).
- Result: mean time in state from entry (years; point estimate, median over draws, 95% interval over draws):

| State | Point | Median | 95% interval |
|---|---|---|---|
| regen | 36.9 | 36.5 | 33.3-39.8 |
| jack_pine | 58.3 | 57.8 | 44.4-78.1 |
| white_spruce | 48.2 | 46.7 | 38.2-58.7 |
| black_spruce | 167.2 | 165.0 | 136.5-199.0 |
| fir | 49.3 | 48.8 | 45.2-52.6 |
| white_birch | 50.7 | 49.9 | 44.9-55.7 |
| trembling_aspen | 55.8 | 54.4 | 47.7-61.9 |
| other_pioneer | 64.6 | 59.4 | 42.4-87.9 |
| yellow_birch | 78.5 | 74.1 | 57.2-97.1 |
| red_maple | 51.4 | 48.5 | 36.7-64.4 |
| sugar_maple | 253.1 | 226.0 | 126.3-426.2 |
| cedar | 92.2 | 87.3 | 54.3-146.6 |
| other_temperate | 48.3 | 45.5 | 37.0-56.4 |

  Groups (median of the group's states; point, 95% interval): all 13 states 55.8 (49.0-60.2); regen 36.9 (33.3-39.8); boreal 53.8 (47.6-64.3); pioneer 55.8 (47.6-60.4); temperate 78.5 (54.8-91.3); intolerant 57.1 (48.9-62.4); tolerant 108.3 (87.4-123.7); intermediate 78.5 (54.8-91.4). Group intervals describe the fitted states; they are not tests of group differences (brief section 5). Regen is the fastest state (37 y); black spruce (167 y) and sugar maple (253 y) are by far the slowest, with the widest intervals in years (sugar maple 126-426).
- Red flag: none.
- Caveat (finding, Model assumptions): the model predicts 13-16% fewer changes than observed, so mean times are likely overstated.
- Caveat (extrapolation): for black spruce and sugar maple most of the mean lies beyond the 55-y record (S(50) 0.81 and 0.83, row 1); their mean times describe the fitted Weibull tail, not observed durations. Property of the fitted process, not a forecast.

### Step 2: one stay / 3. Chance of leaving to each destination by 10/25/50 y   (2026-11-19)
CIF_ij(t) = integral from 0 to t of S_i(u) h_ij(u) du, from entry, all exits competing, at the reference stand (undisturbed, GDD, CMI, soil z = 0), the same for all 13 states; t = 10, 25, 50 y.
- Old work: `R/16_figures_B.R` (`cif`, `B1b_probability_at_50y.csv`, `B1_curves_point.csv`) -- partly: correct formula, 0.1-y midpoint rule, GDD 0 undisturbed from entry among its scenarios; 50-y horizon only with intervals (curves without intervals), own 500 draws, no group or type-of-move summaries. Used as a check (below).
- Choices (Lukas): `integrate()`, no time grid; 2,000 joint draws as rows 1-2; point estimate, median over the draws, 95% interval over the draws; per transition as the base; origin groups (thermal, shade tolerance, all states) for each destination state, group value = median over the group's origin states that have the transition, per draw (option a, no structural zeros), `n_origins` given; destination groups (thermal, shade tolerance; other_temperate none): an origin's CIFs into the group added up per draw, for each origin state and for each origin group (same grouping type on both sides, "all states" with both; same median rule, only origin states with a transition into the group); type of move (into regen, out of regen, between states) per origin, CIFs of the origin's transitions of that type added up.
- Done: `R/analysis/3_03_leaving.R`. Outputs `data-output/final/analysis/3_one_stay/3_03_{cif_by_transition,cif_origin_group_to_state,cif_origin_to_dest_group,cif_origin_group_to_dest_group,cif_by_move_type,check_old_B1}.csv` and figures `3_03_{by_transition,by_origin_group_to_state,by_dest_group_thermal,by_dest_group_tolerance,by_origin_group_to_dest_group_thermal,by_origin_group_to_dest_group_tolerance,by_move_type}` (png/pdf; in every figure the panels are the origin, state or group, and the x-axis is the destination, state, group or type of move). Method detail: `integrate()` reported "integral probably divergent" for 4 of 2,000 draws (alpha 0.03-0.09, so the hazard is almost 1/u at 0; diagnosed before fixing, only the first piece [0, 10] failed). Fix: exact change of variable per exit, w = u^alpha_k (dH_k = r_k dw), same integral without the singularity. Script stops unless: closed form for one exit (alpha 1.5 and 0.7) and for two exits with equal alpha (1e-16); S_i(t) + sum_j CIF_ij(t) = 1 in every draw for all 13 states and 3 horizons (max difference 3.5e-11); CIF non-decreasing in t; S + sum over the thermal destination groups = 1 in every draw (3.5e-11); the point estimates equal the old `B1b_probability_at_50y.csv` and `B1_curves_point.csv` (GDD 0, undisturbed, 10/25/50 y; 270 cells; max difference 1.1e-7; the old file's 13 extra rows are its "stay" rows).
- Result: three largest destinations of each origin at 50 y from entry (point estimate, 95% interval over draws); all 90 transitions at 10/25/50 y are in `3_03_cif_by_transition.csv`:

| Origin | Largest destinations at 50 y |
|---|---|
| regen | black_spruce 0.35 (0.27-0.43); fir 0.15 (0.12-0.19); white_birch 0.13 (0.09-0.19) |
| jack_pine | black_spruce 0.44 (0.30-0.60); regen 0.04 (0.01-0.11) |
| white_spruce | fir 0.35 (0.24-0.47); regen 0.09 (0.05-0.17); white_birch 0.08 (0.04-0.16) |
| black_spruce | regen 0.10 (0.07-0.13); fir 0.05 (0.03-0.07); white_birch 0.02 (0.01-0.04) |
| fir | regen 0.13 (0.10-0.17); white_birch 0.10 (0.08-0.13); black_spruce 0.09 (0.07-0.13) |
| white_birch | fir 0.34 (0.29-0.39); black_spruce 0.07 (0.05-0.11); trembling_aspen 0.04 (0.03-0.06) |
| trembling_aspen | white_birch 0.17 (0.12-0.24); fir 0.16 (0.11-0.23); black_spruce 0.06 (0.03-0.10) |
| other_pioneer | white_birch 0.27 (0.17-0.39); fir 0.07 (0.02-0.24); red_maple 0.04 (0.02-0.12) |
| yellow_birch | fir 0.18 (0.11-0.29); sugar_maple 0.08 (0.04-0.15); red_maple 0.05 (0.02-0.12) |
| red_maple | fir 0.26 (0.15-0.40); white_birch 0.10 (0.05-0.19); sugar_maple 0.10 (0.04-0.21) |
| sugar_maple | yellow_birch 0.07 (0.03-0.16); other_temperate 0.05 (0.02-0.09); red_maple 0.03 (0.02-0.06) |
| cedar | fir 0.32 (0.19-0.51); yellow_birch 0.04 (0.01-0.11); other_temperate 0.01 (0.00-0.04) |
| other_temperate | white_birch 0.11 (0.06-0.17); black_spruce 0.11 (0.07-0.17); fir 0.11 (0.05-0.20) |

  Type of move at 50 y (point): regen out of regen 0.76 (0.71-0.82; equals 1 - S(50) of row 1); into regen 0.01 (yellow birch) to 0.14 (fir); between states 0.09 (black spruce) to 0.59 (other temperate). Fir is the main destination of white spruce, white birch, red maple and cedar (0.26-0.35); black spruce is the main destination of regen and jack pine (0.35-0.44). Group summaries are in `3_03_cif_origin_group_to_state.csv`, `3_03_cif_origin_to_dest_group.csv` and `3_03_cif_origin_group_to_dest_group.csv` (group intervals describe the fitted states; they are not tests of group differences, brief section 5).
- Red flag: none.
- Caveat (finding, Model assumptions): the model predicts 13-16% fewer changes than observed, so the chances of leaving are likely under-stated.
- Caveat (group summaries): for a destination, a group's value uses only the origin states that have the transition; `n_origins` is smaller than the group size in many cells (for example boreal origins to fir: 2 of 4).
- Housekeeping (Lukas, 19 Nov): in the group outputs of rows 1 and 2 the shade-tolerance groups are now ordered intolerant, intermediate, tolerant (csv and figures; values unchanged).
