---
title: "Chapter 2 -- analysis plan (frozen list)"
date: "17 November 2026"
---

# Purpose and rules

This is the reference list of analyses for Chapter 2 (multistate Weibull survival model, 13 states, PEP network). It was built from the model's theory, then checked against Brice et al. (2020, *Global Change Biology*) and Putter, Fiocco & Geskus (2007, *Statistics in Medicine*). Work from this file; do not rebuild the list in a new conversation.

- **Completeness** = (a) every quantity the two sources report, plus (b) every new feature of our model (α ≠ 1, time since disturbance, GDD × disturbance, 13 states) followed through every step. Items from either source that we do not do are listed under "Excluded", with the reason.
- **Frozen**: new ideas go to "Later", not into the plan, unless the list is formally reopened.
- **The chain**: hazards (step 1) → one stay with competing exits (step 2) → several changes, i.e. the process (step 3) → the limit (step 4). Each step is a function of the previous one.
- **Status column**: to be filled row by row (exists: output code; missing; partly). Grouping, climate values and use of real plots are decided per row when we reach it.

Notation: h_ij(t | x) = hazard from state i to j at time in state t with covariates x; H_ij(t) = cumulative hazard.

# Conventions (all settled)

| Convention | Decision |
|---|---|
| Starting state | each of the 13 states; the observed mix of states at first visit for whole-forest statements |
| Step 2 design (19 Nov, Lukas; replaces the "Scenario clock") | The same scenarios for all 13 states, no special cases; results are selected when writing, not when computing. Reference stand (Step 2 rows 1-5): from entry (time in state 0), undisturbed, GDD, CMI and soil at 0. Drivers (Step 2 row 6), each changed one at a time from the reference: GDD, CMI and soil at -1 and +1 SD (from entry); memory: a stand already 10, 25 or 40 years in its state, compared with the reference (10/25/40 from the observed time in state at disturbance, `conv_01`); each disturbance type at time since disturbance at the start of the stay d = 0, 10, 25, 40 (see "Disturbance"). Time in state (memory) and time since disturbance are the model's two clocks; each is varied on its own. Outcomes, on one common scale for every driver (window, 19 Nov): survival at 10/25/50 y, cumulative incidence per destination at 10/25/50 y, and the destination shares among stands that left within 50 y, CIF_ij(50)/(1 - S(50)), with their entropy. Climate, site and memory (no TSD term) additionally get the full-stay mean time and destination shares, as rows 2 and 4. Disturbance scenarios are not integrated beyond 50 y: the fitted log(TSD + 1) term keeps growing outside the observed range and makes the disturbance effect overshoot below 1 (Step 1, row 6). Step 2 row 7 splits each driver's effect into pace and direction; row 8 compares the GDD effect in disturbed vs undisturbed stands |
| Climate (GDD) | −1 / 0 / +1 SD for comparisons; full gradient where we look for where something changes (decided per row) |
| CMI, soil | 0 (network mean) in the reference stand; -1 and +1 SD as drivers in Step 2 (row 6); whether GDD conclusions hold at other site values is a Robustness check |
| Disturbance | 10–50 y results (19 Nov, Lukas): each disturbance type (fire, pest, light harvest, heavy harvest) is varied through time since disturbance at the start of the stay, d = 0, 10, 25 or 40 years. Implementation: the stand is followed from entry (time in state t starts at 0, as for every scenario); the disturbance has already happened, so its terms are on from t = 0 and time since disturbance is TSD(t) = d + t. The hazard of each exit with a term for disturbance k is alpha t^(alpha-1) exp(eta_0 + beta_k + c_k log(d + t + 1)); exits without a term for k keep their undisturbed rate; at GDD 0 the GDD x disturbance term is zero. d = 0: the stay begins with the disturbance; d = 10/25/40: the stay begins under an older, partly faded disturbance (e.g. after a regen period that followed a harvest). NOT implemented: a disturbance switched on part-way through the stay (that would vary both clocks at once). Compared with the undisturbed reference, also from entry; horizons 10/25/50 y from entry. Long run: recurring regimes (observed; no harvest; harvest only; fire and pest only; rates depending on climate) |
| Horizons | 10, 25, 50 y; steady state. 100 y dropped (extrapolation; the convergence time gives the timescale between 50 y and the steady state) |
| Convergence time | time for the distance between the composition and the steady state to halve |
| Resolution | compute per state (or per transition); report per state, thermal group, shade-tolerance group, type of move (type of move only at steps 1–2); chosen per row |
| Real plots vs scenario stand | Step 2: scenario stand only (one stay is a mechanism question). Steps 3–4: real plots and the observed mix of states only for statements about today's forest (see "Starting state") |
| Uncertainty | posterior draws, including between-imputation variance |
| Extrapolation | results beyond the record are reported as properties of the fitted process (comparisons between scenarios), not forecasts |
| Transition classes (added 18 Nov) | by events without harvest (`n_harv0` in `data/tables/final/transition_set.csv`): A = at least 15 (43 transitions); B = fewer than 15, harvest term in the model (31); C = fewer than 15, no harvest term (16). All transitions are kept and reported the same way. The class is marked only in Step 1 route-level results, with one caveat: for class B the rate without harvest is weakly identified (baselines, undisturbed effects and harvest hazard ratios indicate harvest dependence rather than a precise size); for class C the baseline includes harvest-driven events. Steps 2-4: no class marks and no splitting by class; one caveat sentence per section where undisturbed scenarios are first reported (see brief section 5) |

# Condensed list (frozen)

*Items added on 17 Nov after checking the sources are marked (new).*

| Section | Quantities |
|---|---|
| Data | record contents; observed change between visits; disturbance regime; raw rates over calendar time; climate trend over the record (new) |
| Model assumptions | fit validity; Weibull shape; proportional hazards; imputation; observed vs predicted; stated untestable assumptions; choice of clock (new) |
| Step 1: hazard | baseline rate; ratio of reciprocal baseline rates (new); α and test of α = 1; GDD, CMI, soil effects; do effects differ between transitions (new); disturbance effects and decay with TSD; GDD × disturbance; α vs TSD in regen exits; previous-state check (new) |
| Step 2: one stay | reference stand: persistence at 10/25/50 y; mean time in state; chance of leaving to each destination; destination shares; entropy of destinations. Then: each driver's effect on these; split of each effect into pace and direction; interaction on this scale |
| Step 3: several changes | composition at 10/25/50 y; composition after a disturbance event; first passage into a group; pathway probabilities (new); balance point along GDD; number of moves and returns; tolerance shift of moves |
| Step 4: long run (along the GDD gradient, per disturbance regime) | steady state; boreal–temperate boundary and its shift under disturbance (new); system turnover (new); system entropy (new); convergence time; steady state vs today's forest; analytic vs simulated steady state |
| Space-for-time | within-plot predicted vs observed change |
| Robustness (headline results only) | Markov refit (α = 1); TSD shape; exits without a disturbance term; CMI and soil at ±1 SD; one transition perturbed at a time; draws include imputation variance; state definition (already in the sensitivity plan) |
| Later | demographic decomposition (subset of transitions); warming over time |

# Full list: theory and question

## Data (no model)

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Plots, intervals, events per transition | interval-censored observation of a multistate process | What does the record contain? | both | done 17 Nov: `R/analysis/0_01_record_contents.R` -> `data-output/final/analysis/0_data/0_01_*` |
| Observed change between visits (thermal index, shade tolerance) | empirical counterpart of the occupancy P(t) over one interval | What did the forest actually do? | — | done 17 Nov: `R/analysis/0_02_observed_change.R` -> `data-output/final/analysis/0_data/0_02_*` |
| Disturbance frequency, co-occurrence, climate position | distribution of the time-varying covariates | What disturbance regime is behind the data? | Brice 2.3 | done 17 Nov: `R/analysis/0_03_disturbance_regime.R` -> `data-output/final/analysis/0_data/0_03_*` |
| Raw transition rates over calendar time | crude hazard estimate (events / time at risk; constant-hazard estimator) | Is the process time-homogeneous over the record? | — | done 17 Nov: `R/analysis/0_04_transition_rates.R` -> `data-output/final/analysis/0_data/0_04_*` |
| Climate trend in the plots over the record (new) | observed covariate path within plots | How much did climate change during the record? | Brice 2.3 | done 17 Nov: `R/analysis/0_05_climate_trend.R` -> `data-output/final/analysis/0_data/0_05_*` |

## Model assumptions

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Convergence, failed fits | estimation | Are the fits valid? | — | done 17 Nov: `R/analysis/1_01_convergence.R` -> `data-output/final/analysis/1_assumptions/1_01_*` |
| Fitted vs observed time in state | parametric family: Weibull | Does the Weibull shape fit? | — | skipped 17 Nov (user): too few exits and no standard interval-censored, left-truncated estimator; see log |
| Covariate effects over time in state | proportional hazards: a covariate multiplies h by a constant factor | Do effects stay constant over time in state? | Putter 4.4 | skipped 17 Nov (user): no straightforward test with the existing fits; stated as an assumption; see log |
| Imputation diagnostics | multiple imputation of interval-censored change times; Rubin pooling | Is imputing change times valid? | — | done 17 Nov (imputation itself; recovery of the truth waits for the re-run simulations): `R/analysis/1_04_imputation_diagnostics.R` -> `data-output/final/analysis/1_assumptions/1_04_*` |
| Observed vs predicted transitions | goodness of fit (Putter: model-predicted vs non-parametric cumulative incidence) | Does the model reproduce the data? | Putter 3.3 | done 17 Nov: `R/analysis/1_05_observed_vs_predicted.R` (+ engine `R/analysis/engine.R`) -> `data-output/final/analysis/1_assumptions/1_05_*`; caveat (finding: 13-16% fewer changes than observed; headline = draw median, Lukas 18 Nov) accounted for by two sources in T5, not explained further; diagnostics `R/analysis/1_05b_underprediction_diagnostics.R` -> `1_05b_*` (see log) |
| Choice of clock (new) | clock reset (time in state) vs clock forward (time since an origin); TSD is the model's second clock | Why time in state is the right clock | Putter 4.2, 4.4 | done 17 Nov: stated and justified in the log, no analysis |
| Stated, not testable | competing exits independent given covariates; censoring non-informative | — | Putter 2, 3.2 |done 18 Nov: stated in the log, no analysis, no code |

## Step 1: the hazard, h_ij(t | x) = α_ij t^(α_ij − 1) exp(η_ij(x))

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Baseline rate | intercept of η_ij: hazard at reference covariates | How fast does each transition run by itself? | Brice 3.1 | done 18 Nov: `R/analysis/2_01_baseline_rates.R` -> `data-output/final/analysis/2_hazard/2_01_*` Checker fix 18 Nov: transition class (A/B/C by events without harvest) as a column and mark; class composition per group. |
| Ratio of reciprocal baseline rates (new) | q_ij / q_ji at reference covariates | Which direction dominates between two states by itself? | Brice 3.1 | done 18 Nov: `R/analysis/2_02_baseline_ratio.R` -> `data-output/final/analysis/2_hazard/2_02_*` Checker fix 18 Nov: class column / marks, class composition per group. |
| α, test of α = 1 | h ∝ t^(α − 1); α = 1 gives a constant hazard (Markov), nested in the Weibull | Do rates depend on time in state (memory)? | new feature |  done 18 Nov: `R/analysis/2_03_alpha.R` -> `data-output/final/analysis/2_hazard/2_03_*`; normal-approximation check `R/analysis/2_03b_posterior_normal_check.py` -> `2_03b_*` |
| GDD, CMI, soil effects | hazard ratio exp(β) per SD | How do climate and site change the rates? | Brice 3.2 |  done 18 Nov: `R/analysis/2_04_climate_soil.R` -> `data-output/final/analysis/2_hazard/2_04_*` Checker fix 18 Nov: SE and df from pooled_final (counts updated); class column / marks, class composition per group. |
| Do effects differ between transitions (new) | heterogeneity of β across transitions (test of a common effect) | Is, e.g., the GDD effect the same for all moves, or does it differ by type of move? | Putter 3.3 |  done 18 Nov: `R/analysis/2_05_heterogeneity.R` -> `data-output/final/analysis/2_hazard/2_05_*` |
| Disturbance effects and decay with TSD | time-varying covariate: disturbance effect plus a function of time since disturbance | How does disturbance change the rates, and how fast does that fade? | Brice 3.2; new feature (decay) |  6a (raw beta_d and c_d) done 18 Nov: `R/analysis/2_06a_disturbance_raw.R` -> `data-output/final/analysis/2_hazard/2_06a_*`; 6b (combined effect at TSD 1 / 10 / 25 / 50 y, continuous decay plot) done 18 Nov: `R/analysis/2_06b_disturbance_effect.R` -> `data-output/final/analysis/2_hazard/2_06b_*` Checker fix 18 Nov: class column / marks, class composition; 6b now includes regen->sugar_maple (class B). |
| GDD × disturbance | β_GDD differs between disturbed and undisturbed stands | Do climate and disturbance interact? | new feature | 7a (raw interaction) done 18 Nov: `R/analysis/2_07a_gdd_interaction_raw.R` -> `data-output/final/analysis/2_hazard/2_07a_*`; 7b (combined effect at GDD z = -1 / 0 / +1, tau = 1/10/25/50 y) done 18 Nov: `R/analysis/2_07b_gdd_disturbance_effect.R` -> `data-output/final/analysis/2_hazard/2_07b_*` Checker fix 18 Nov: class column / marks, class composition per group. |
| α vs TSD in regen exits | where time in state = TSD, α and the TSD terms are functions of the same clock (identifiability) | Can memory and recovery be separated? | new feature | done 18 Nov (refit without TSD terms deferred): `R/analysis/2_08_alpha_vs_tsd.R` -> `data-output/final/analysis/2_hazard/2_08_*` |
| Previous-state check (new) | semi-Markov property: given the current state and time in it, the past does not matter. Check: predicted vs observed destinations split by the state before the current one (no refit); single-change intervals only; regen first. Refits with history (previous state as covariate, or split states) are out of scope for this chapter | Does history beyond the current state matter? Supports the memory claims on α | Putter 4.2 | done 18 Nov: `R/analysis/2_09_previous_state.R` -> `data-output/final/analysis/2_hazard/2_09_*` (outcomes_by_group, destinations_by_current_previous, regen_current_destinations, nonregen_thermal_pairs). Set: 7,012 intervals that start in a state entered by exactly one earlier change (806 observed returns). |

## Step 2: one stay in a state (competing risks; built from all h_ij out of state i)

Structure (redrawn 19 Nov): rows 1-5 describe each state at the reference stand (from entry, undisturbed, GDD/CMI/soil 0). Row 6 changes each driver one at a time from that reference and measures its effect on the row 1-5 quantities. Row 7 splits each driver's effect from row 6 into pace and direction. Row 8 is the interaction. All 13 states get the same scenarios (see Conventions, "Step 2 design" and "Disturbance").

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| 1. Chance of still being in the state at 10/25/50 y | S_i(t) = exp(−Σ_j H_ij(t)), from entry | How persistent is each state? | Putter 3.2 | done 19 Nov: `R/analysis/3_01_persistence.R` (+ `stay_curve` in `R/analysis/engine.R`) -> `data-output/final/analysis/3_one_stay/3_01_*`; reference stand from entry; the 18 Nov scenario-clock version is in `_to_delete/` |
| 2. Mean time in state | m_i = ∫ S_i(t) dt (Brice's turnover time −1/q_rr is the Markov case) | Pace | Brice 2.4.4 | done 19 Nov: `R/analysis/3_02_mean_time.R` (+ `mean_time_draws` in `R/analysis/engine.R`) -> `data-output/final/analysis/3_one_stay/3_02_*` |
| 3. Chance of leaving to each destination by 10/25/50 y | cumulative incidence CIF_ij(t) = ∫_0^t S_i(u) h_ij(u) du | Where do stands go, and when? | Putter 3.2 | done 19 Nov: `R/analysis/3_03_leaving.R` -> `data-output/final/analysis/3_one_stay/3_03_*` |
| 4. Destination shares | jump probabilities p_ij = CIF_ij(∞) (the embedded chain) | Direction | Brice 2.4.4 | done 19 Nov: `R/analysis/3_04_destination_shares.R` -> `data-output/final/analysis/3_one_stay/3_04_*`; reference stand from entry; integral to T with S(T) < 1e-8 (row 3 variable change, row 2 doubling rule) |
| 5. Entropy of destinations | −Σ_j p_ij log p_ij | How predictable is the next state? | Brice 2.4.4 | done 19 Nov: `R/analysis/3_05_entropy.R` (+ `share_one`, `share_draws` in `R/analysis/engine.R`, shared with row 4) -> `data-output/final/analysis/3_one_stay/3_05_*`; reference stand from entry; natural log, over the kept exits |
| 6. Each driver's effect on these quantities | change in the window measures (S at 10/25/50 y; CIF at 10/25/50 y; destination shares among stands that left within 50 y and their entropy) when one driver changes from the reference: GDD, CMI, soil (-1/+1 SD); memory (a stand already a = 10/25/40 y in state vs a = 0: conditional survival S(a+h)/S(a); mean residual life m(a) = ∫ S(a+u) du / S(a); conditional cumulative incidence [CIF_ij(a+h) − CIF_ij(a)] / S(a) and the destination shares from a onwards; under alpha = 1 (Markov) all of these would equal their a = 0 values: the memoryless property); each disturbance type with time since disturbance d = 0/10/25/40 at the start of the stay (from entry; TSD(t) = d + t; terms on from t = 0) vs the undisturbed reference. Climate, site and memory also on the full-stay mean time and destination shares; disturbance only within 50 y. Effects per draw as paired differences (percentage points; nats for entropy; ratio for mean time); non-linear in the hazards. Scripts 6a (GDD, CMI, soil), 6b (memory), 6c (disturbance) | Which drivers matter once exits compete, and how much? | Putter 3.3 | done, 19 Nov: 6a, 6b and 6c done (`R/analysis/3_06a_drivers.R`, `R/analysis/3_06b_memory.R`, `R/analysis/3_06c_disturbance.R`, `R/analysis/3_06_overview.R`, `R/analysis/scenario_figs.R`, helpers in `engine.R`) -> `data-output/final/analysis/3_one_stay/3_06_scenarios/{6a,6b,6c}/` and `3_06_overview_*`; 6c uses the exact within-step split (19 Nov, see log) |
| 7. Pace vs direction split | h_ij = (total exit hazard h_i·) × (share h_ij / h_i·); each driver's effect from row 6 split between the two factors. Decided 20 Nov (Lukas): (1) Scale: the split is made on the hazard scale, on logs: log HR_ij(t) = log(pace) + log(direction_ij), which is exact. S, CIF and destination shares are NOT split: the destination mix changes with time in state (alpha differs by transition), so on the outcome scale pace and direction interact and any split (sequential, averaged, ratio) would be a convention. (2) Time: time in state t = 10, 25 and 50 y. (3) Quantities, for every driver scenario of row 6 against the reference stand, per draw: pace factor = h_i·(driver, t) / h_i·(reference, t), one value per state; direction factor = m_ij(driver, t) / m_ij(reference, t) with m_ij = h_ij / h_i·, one value per destination; check: pace × direction_ij = HR_ij(t) = h_ij(driver, t) / h_ij(reference, t) (for GDD, CMI, soil this is exp(β_ij) from Step 1; for disturbance the Step 1 disturbance HR at TSD = d + t; for memory h_ij(a + t) / h_ij(t)); check: Σ_j m_ij(reference, t) × direction_ij = 1. The reference mix m_ij(reference, t) is reported next to each direction factor. (4) The outcome effects stay in row 6; one sentence states that the change in S is entirely pace, because S depends only on the total exit hazard. (5) Grouping as in row 6: per state, thermal group and tolerance group (group = median over its states per draw); type of move for the direction factor only | Does a driver act on how long a stand stays or on where it goes? | new feature | done, 20 Nov: `R/analysis/3_07_pace_direction.R` -> `data-output/final/analysis/3_one_stay/3_07_*.csv` and `3_07_scenarios/` (5 figures per scenario plus overviews, 25 scenarios) and the pace share per state and group `3_07_share_by_state.csv`, `3_07_share_by_group.csv` (pace size = abs(log pace), direction size = sum_j m_ij(reference) x abs(log direction_ij); replaced the per-transition share, 20 Nov); see log |
| 8. Interaction on this scale | the GDD effect of row 6 in disturbed vs undisturbed stands. Decided 20 Nov (Lukas): (1) Scenarios: GDD -1 and +1 SD, each disturbance type (fire, pest, light harvest, heavy harvest) at d = 0, 10, 25, 40 (as row 6, see "Disturbance"); CMI and soil at 0. (2) Outcomes: the window measures of row 6 (S at 10/25/50 y, CIF per destination at 10/25/50 y, destination shares among stands that left within 50 y and their entropy); units as row 6 (percentage points; nats for entropy). (3) Quantities, per draw, with Y one window measure: undisturbed GDD effect = Y(GDD g, undisturbed) - Y(GDD 0, undisturbed) (row 6a); disturbed GDD effect = Y(GDD g, k at d) - Y(GDD 0, k at d), each against GDD 0 in the same condition; interaction = disturbed GDD effect - undisturbed GDD effect (paired difference per draw; no ratio, unstable near 0); joint effect = Y(GDD g, k at d) - Y(GDD 0, undisturbed). Same fitted model throughout, no refit: in the disturbed stand the exits with a term for k have GDD slope beta_GDD + gamma_k (GDD x disturbance term), exits without it keep beta_GDD. (4) gamma = 0 version: the interaction recomputed with the GDD x disturbance terms set to 0 in the same model; the difference from (3) shows how much of the outcome interaction comes from gamma_k rather than from the non-linearity of S and CIF in the hazards. (5) Grouping as row 6 (state, thermal group, tolerance group; group = median over its states per draw); the answer reported as the number of states whose interaction interval excludes 0, per disturbance type, d and outcome | Does the interaction matter for outcomes? | new feature | done, 20 Nov: `R/analysis/3_08_gdd_interaction.R` (+ arguments `zg` and `gam` of `disturbed_outcomes` / `stay_curve` in `engine.R`) -> `data-output/final/analysis/3_one_stay/3_08_overview_{heatmap,forest}_{S10,S25,S50,H50}`, `3_08_overview_by_{state,group}.csv` and `3_08_scenarios/` (tables of the interaction, joint effect, gamma = 0 version and gamma part; counts `3_08_count_excluding_0.csv`; checks; 264 per-scenario figures); see log |

## Step 3: several changes (the process; semi-Markov kernel Q_ij(t) = CIF_ij(t))

**Step 3 design (decided 22 Nov, Lukas; options and examples in `docs/step3_open_choices.md`, IDs in brackets).** (1) Starting states: each of the 13 states as a scenario stand from entry (time in state 0), undisturbed, GDD/CMI/soil 0 = reference; no real plots in Step 3 (today's forest is Step 4) [R1.1]. (2) Clocks: time in state resets to 0 at every move; time since disturbance keeps running through moves (the next stay starts with TSD = TSD at the move); TSD is not capped; where d + t exceeds the observed TSD range, a caveat as in Step 2. (3) Disturbance: one event of one type, already happened at the start (terms on from t = 0, TSD = d + t), d = 0, 10, 25, 40 [R2.2, R2.3]; no new disturbances during the process; exits without a term keep their undisturbed rate; recurring regimes are Step 4. (4) Scenarios: reference and GDD -1/+1 SD in rows 1, 3, 4, 6, 7; the disturbance scenarios in row 2; the GDD gradient in row 5; CMI and soil at 0; GDD constant over the process [R1.4]. (5) Method: individual stands on a 0.1 y grid; in each step a stand leaves with probability 1 - exp(-dH), dH = the step's cumulative-hazard increment summed over its current state's exits (exact Weibull increments, TSD at the step midpoint, as Step 2), and goes to exit j with probability dH_j / dH; at most one move per stand per step; refinement check at 0.01 y on the point estimate; all path quantities of rows 1, 3, 4, 6, 7 from the same run [R1.5, R1.6]. (6) Uncertainty: the 2,000 joint draws of Steps 1-2 (seed 20261118, alpha <= 0 redrawn); point = pooled estimate; median and 2.5-97.5 percentiles over draws; number of stands per draw = 1,000 (set 23 Nov from the timing run on Lukas's computer, 2,000 draws x 1,000 stands, reference scenario: 5-6 min per scenario; largest per-draw Monte Carlo SE of an occupancy at 50 y 0.016 against an SD over draws of 0.077, so the 95% interval widens by 2%; larger relative widening only in cells with occupancy near 0.0005), with its Monte Carlo error reported [R1.7]; common random numbers across scenarios (same uniforms per draw and stand), effects as paired differences per draw in percentage points [R1.8]. (7) Groups: state, thermal group, tolerance group (`R/00_groups.R`); no type of move; start-state groups = median over the group's states per draw; destination groups = sum over the group's states per draw; other_temperate as its own column in the tolerance composition [R1.9]. Horizons 10/25/50 y from the start; in addition, for figures only, occupancy per state and first entry per group are saved every 5 y (5, 10, ..., 50 y) in all three scenario sets (Lukas, 23 Nov); every row's quantities stay at 10/25/50 y. (8) Running: full simulation runs are run by Lukas on his own computer (no 180 s limit); scripts run end to end without chunking; agents test them on small runs (few draws, few stands) and give the exact command. (9) Engine checks: first stay of the process equals Step 2 (S, CIF) within Monte Carlo error; occupancy sums to 1 in every draw; alpha = 1 case equals the Markov matrix exponential; undisturbed: renewal equation from `stay_curve` CIFs equals the simulation; step refinement; a two-state toy with a closed form.


| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Composition at 10/25/50 y | occupancy P_ij(t) from the Markov renewal equation P_ij(t) = δ_ij S_i(t) + Σ_k ∫_0^t dQ_ik(u) P_kj(t − u). With TSD the process has two clocks, so it is computed by simulation Decided 22 Nov: occupancy P_ij(t) at t = 10/25/50 y per start state and per group; reference and GDD -1/+1 SD. | Where is a stand after several moves? | Putter 4.5 | done 23 Nov: `R/analysis/4_01_composition.R` -> `data-output/final/analysis/4_process/4_01_*` (reads the `reference_gdd` simulation files; occupancy per start state and per start group, reference and GDD -1 / +1 SD, differences in pp, Monte Carlo error); see log (the simulation draws are not row-aligned with Steps 1-2) |
| Composition after a disturbance event | the same, disturbance at the start, TSD advancing Decided 22 Nov: event at the start only (see Step 3 design (3)); d = 0/10/25/40; outputs: occupancy, disturbed minus undisturbed (pp), plus the path split of P_ii(t) into never left (resistance), left and came back (recovery), and the occupancy elsewhere (reorganisation) [R2.4]; caveat: returns are under-predicted about 2x, so recovery is a lower bound and reorganisation an upper bound. | Resistance, recovery, reorganisation | new feature | |
| First passage into a group | renewal equation with the target states absorbing Decided 22 Nov: targets = thermal groups (boreal, pioneer, temperate, regen) and tolerance groups (intolerant, intermediate, tolerant), absorbing; F(10/25/50); starts already in the target group not defined [R3.1, R3.2]. | Whether and when, e.g., temperate is reached | — | |
| Pathway probabilities (new) | probability of passing through state k before reaching state j Decided 22 Nov: joint probability that a stand from start state i passes through k before its first entry into j and enters j by t, with F_j(t) next to it [R4.1]; j = each thermal group (temperate, boreal, pioneer); k = the other thermal groups and regen [R4.2]; k cannot be the start state [R4.3]. | Which route do stands take (e.g. through regen or pioneer before temperate)? | Putter 4.5 | |
| Balance point along GDD | GDD where first passage A → B equals B → A within a horizon Decided 22 Nov: pairs boreal-temperate, boreal-pioneer, temperate-pioneer [R5.1]; F_A->B(t) with the group = median over its states per draw [R5.2]; balance where F_A->B(t) = F_B->A(t), t = 10/25/50 [R5.3]; GDD over the observed plot GDD range in steps of 0.25 SD, undisturbed, CMI and soil 0 [R5.4]; reported as the curve F_A->B - F_B->A along GDD with its interval; the balance point is where it crosses 0, and where the interval includes 0 it is a balance zone [R5.5]. | Where does replacement between two groups balance? | — | |
| Number of moves, returns | expected number of jumps by t (Markov renewal function); return = first passage back to the start state Decided 22 Nov: E[N(t)], P(N >= 1), P(N >= 2) at 10/25/50 y [R6.1]; return = first return to the start state, any cycle, P(return by t) [R6.2, R6.3]; caveat on returns as row 2. | How dynamic and how cyclic are stands? | — | |
| Tolerance shift of moves | expected jump counts × difference in shade-tolerance score Decided 22 Nov: jump sum, sum over i -> j of E[N_ij(t)] x (s_j - s_i), at 10/25/50 y, with the route table; jumps involving regen or other_temperate (no score) excluded, with their share of the expected jumps per start state [R7.1, R7.2]. | Which way does succession run? | — | |

## Step 4: the long run (each quantity along the full GDD gradient, per disturbance regime)

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Steady state | undisturbed: π_i = ν_i m_i / Σ_k ν_k m_k, ν = stationary distribution of the embedded chain (ν = ν p); under a recurring regime: second clock, computed by simulation | Where do the rates lead? | Brice Fig. 5 | |
| Boreal–temperate boundary and its shift (new) | GDD where π_boreal = π_temperate, per regime | Where is the front, and does disturbance move it? | Brice Fig. 5 | |
| System turnover (new) | Σ_i π_i m_i | How fast are the dynamics along the gradient? | Brice Fig. 6a,b | |
| System entropy (new) | Σ_i π_i H_i | Where are the dynamics most uncertain? | Brice Fig. 6c,d | |
| Convergence time | time for the distance between P(t) and π to halve (Markov special case: log 2 / spectral gap, Brice's half-life) | How long does it take to get there (lag)? | Brice Fig. 6e,f | |
| Steady state vs today's forest | distance between π and the observed composition; flow balance Σ_i (π_i / m_i) p_ij = π_j / m_j | Is today's forest at the steady state of its rates? | Brice Fig. 5a | |
| Analytic vs simulated steady state | closed form above vs simulation (undisturbed) | Is the simulation right? | — | |

## Space-for-time

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Within-plot predicted vs observed change | β identified mostly between plots; reading it as a response over time assumes between-plot = within-plot effects | Can climate effects estimated across space be read as effects over time? | — | |

## Robustness (headline results only)

| Quantity | Theory | Question | Source | Status |
|---|---|---|---|---|
| Markov refit (α = 1) | nested model, all parameters re-estimated with α fixed at 1 | Does memory change the conclusions? | new feature | |
| TSD shape | alternative functional form for the TSD effect (log vs exponential) | Do conclusions depend on how disturbance effects fade? | new feature | |
| Exits without a disturbance term | bounds on the unestimated effects | Do conclusions depend on that assumption? | — | |
| CMI and soil at ±1 SD | step 2–4 outcomes are non-linear in the hazards, so the GDD contrast can depend on the reference values | Do GDD conclusions hold at other site conditions? | — | |
| One transition perturbed at a time | sensitivity (elasticity) of outcomes to each h_ij | Which transitions drive the results? | Putter 3.3 | |
| Draws include imputation variance | Rubin total variance T = W + (1 + 1/M) B | Is uncertainty fully propagated? | — | |
| State definition | results conditional on the state classification | Do conclusions depend on how states are defined? (already in the sensitivity plan) | Brice 2.2 | |

## Later

| Quantity | Theory | Question | Source |
|---|---|---|---|
| Demographic decomposition (subset of transitions) | basal-area change of each species split into growth, recruitment, mortality, harvest | How do transitions happen? | Brice 2.4.5, 3.5 |
| Warming over time | covariate path x(t) instead of fixed x; relies on space-for-time | Does a warming trajectory change the conclusions? | — |

# Excluded, with reason

| Item | Source | Reason |
|---|---|---|
| Shared or proportional baselines across transitions; reduced-rank models | Putter 3.3, 4.4 | modelling shortcuts for few events per transition; our transitions are fitted separately with their own baselines |
| Fine–Gray subdistribution model | Putter 3.3 | gives effects directly on cumulative incidence, which step 2 already derives from the cause-specific hazards |
| Previous state as covariate; states split by history | Putter 4.2 | require refits with a new state set; out of scope for this chapter (the predicted-vs-observed check stays) |
| Disturbance held permanently "on" as a scenario | Brice 2.4.4 | Markov-specific; we use recurring regimes with fading effects instead (state the difference in the methods: long-run numbers are not directly comparable) |
| 100-year horizon | — | extrapolation; adds nothing beyond the steady state and convergence time |
| Model comparison by covariate group (likelihood ratio / AIC; with INLA: WAIC or LOO) | Brice 2.4.2 | the covariate set was fixed a priori from ecological hypotheses; testing covariate groups afterwards would be data-driven selection, which was never intended. Driver importance is shown by effect sizes (step 1) and the driver comparison (step 2). State the difference from Brice in the methods (user, 17 Nov) |

# Next steps

1. Confirm this list; take it to the supervisor for sign-off.
2. Fill the Status column row by row against the existing outputs.
3. Per row: decide grouping, climate values (−1/0/+1 or gradient) and real plots vs scenario stand.
4. Run what is missing, in an agreed order.

# References

- Brice, M.-H., Vissault, S., Vieira, W., Gravel, D., Legendre, P. & Fortin, M.-J. (2020). Moderate disturbances accelerate forest transition dynamics under climate change in the temperate–boreal ecotone of eastern North America. *Global Change Biology*, 26, 4418–4435. https://doi.org/10.1111/gcb.15143
- Putter, H., Fiocco, M. & Geskus, R. B. (2007). Tutorial in biostatistics: competing risks and multi-state models. *Statistics in Medicine*, 26, 2389–2430. https://doi.org/10.1002/sim.2712
