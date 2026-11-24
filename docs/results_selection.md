---
title: "Chapter 2 -- results selection (Stage 3 of the results synthesis)"
date: "24 November 2026"
---

# Criteria (agreed with Lukas, 24 Nov)

- **Main**: the result that answers one of the four questions most directly (A interaction, B legacies, C memory, D the front) or the synthesis (disturbance sets when, climate sets what).
- **SI**: related to a main result but not the most direct answer: the same answer at another scale, the 13-state detail beneath a group result, robustness, checks and context needed to read the main results.
- **Drop**: not related to the four questions or the synthesis. Dropped results stay in the outputs and the log; they are not shown in the paper.
- **Methods**: statements and assumptions without a result to show.

Thread letters and row codes as in `docs/results_storylines.md` and `docs/results_register.md`. "CSV only" = no log Result line yet (Step 3 rows 1-2 updated numbers and interaction tables; Step 4).

# Main (12 results)

| Row | Result | Thread | Why main |
|---|---|---|---|
| 1.7a | GDD x disturbance on the hazard scale: mostly null, light harvest the exception | A | Most direct test of additivity |
| 2.8 | Interaction on outcomes: local (regen, heavy harvest at GDD -1), partly from competing exits, not from the interaction terms | A | Shows how apparent amplification arises without a rate interaction |
| 1.6b | Disturbance effect against time since disturbance per type | B | Most direct answer on legacy duration |
| 2.6c | One stay starting d = 0-40 y after a disturbance: heavy harvest still acts at d = 40 (9 of 13 states), fire fades | B | Severity sets legacy duration, on outcomes |
| 1.3 | alpha per route and group (> 1 in 85 of 90; temperate weakest) | C | Most direct answer on memory |
| 2.7 (memory part) | Memory acts on pace, not direction | C | The ecological reading of memory |
| 1.4 (GDD part) | GDD effect strongest on regen exits (x4.9) | Synthesis | Climate acts at the regeneration window |
| 3.3 | First passage, incl. timing: regen -> temperate +35 pp at GDD +1; first entries about 30 y | Synthesis | Climate decides what fills the window, and when |
| 4.1 | Steady-state composition along GDD per regime (CSV only) | D | The curves the boundary is read from |
| 4.2 | Boundary and its shift per regime: harvest boreal-ward, fire-pest and light harvest temperate-ward (CSV only) | D | The consequence of the timing structure; direct comparison with Brice et al. (2020) |
| 4.4 | System entropy along GDD per regime: undisturbed (analytic) peaks at +0.5 SD, at the front; disturbed regimes to be fixed (simulated entropy partial near the front; rerun planned 24 Nov evening) (CSV only) | D | The front as a zone of least predictable dynamics (Lukas, 24 Nov) |
| 3.5 | 50-y balance point (+0.49 SD) warmer than the long-run boundary (+0.19 SD) | D | The front is still moving (added finding 3) |

# SI

| Row | Result | Related main result | Reason |
|---|---|---|---|
| D1 | Record contents | all | Context (data table) |
| D2 | Observed change between visits | D | Context |
| D3 | Disturbance regime (frequency, legacy, TSD) | B, 4.2 | Context; event rates feed the regimes |
| D4 | Raw rates over calendar time | -- | Context (non-stationarity, discussion) |
| D5 | Within-plot climate trend | 4.2 | Converts the shift into decades of warming; space-for-time wording (number in main text) |
| M1 | Convergence, failed fits | all | Check |
| M4 | Imputation diagnostics | 1.3 | Check; memory into regen depends on the imputation |
| M5 (+ 1_05b) | Observed vs predicted, returns 2x | all | Check; returns for the discussion |
| 1.1 | Baseline rates | -- | Fitted-model table |
| 1.2 | Ratio of reciprocal rates (temperate -> boreal 6x faster at reference) | 4.2 | Supports the front position at reference |
| 1.3b | Normal approximation of the posterior | all | Check |
| 1.4 (CMI, soil) | CMI and soil effects | 1.4 | Same answer for other drivers (climate signal is temperature) |
| 1.5 | Heterogeneity between routes | 13-state justification | Justifies fitting 13 states |
| 1.6a | Raw beta and c | 1.6b | Parameters behind the main curve |
| 1.7b | Disturbance effect at GDD -1 / 0 / +1 | 1.7a | Same answer at given GDD |
| 1.8 | alpha vs TSD in regen exits | 1.3, 1.6b | Robustness: where memory and legacy are not separable |
| 1.9 | Previous-state check | discussion | Returns 2x; frontier of semi-Markov models |
| 2.1 | Persistence at 10 / 25 / 50 y | 2.6c, 2.6b | Reference values for the scenario effects |
| 2.2 | Mean time in state | 2.7 | Reference values; sugar maple vs other temperate (split example) |
| 2.3 | Chance of leaving to each destination | 2.4 | 13-state detail |
| 2.4 | Destination shares (hubs: regen -> black spruce, fir) | Synthesis | 13-state detail beneath the regen gate |
| 2.5 | Entropy of destinations per state | 4.4 | Building block of system entropy (Lukas, 24 Nov) |
| 2.6a | Climate and site drivers on one stay | 1.4 | Same answer on outcomes; white birch split example |
| 2.6b | Memory on outcomes (conditional survival, residual life) | 1.3 | Same answer on outcomes |
| 2.7 (other drivers) | Pace vs direction for climate, site, disturbance | 2.7 | Same method for the other drivers |
| 3.1 | Composition at 10 / 25 / 50 y (CSV only for the updated numbers) | 3.3 | Same answer as occupancy |
| 3.2 | Composition after a disturbance, path split, interaction over several moves (interaction CSV only) | 2.6c, 2.8 | Same answers over the process (added findings 1 and 2) |
| 3.4 | Pathways (through boreal / pioneer before temperate) | 3.3 | Route detail of the synthesis |
| 3.6 | Number of moves and returns | 1.9 | Model returns for the returns discussion |
| 4.5 | Convergence time (CSV only) | 3.5 | Transient dynamics |
| 4.6 | Today's forest vs steady state (CSV only) | 3.5, 4.2 | The front is not at equilibrium |
| 4.3 | System turnover: disturbance regimes roughly halve turnover (observed 47-59 y vs undisturbed 90-153 y), mostly pace; dip near GDD 0 not resolved (CSV only) | 4.2 | Completes the comparison with Brice et al. (2020) (Lukas, 24 Nov) |
| 4.7 | Analytic vs simulated steady state (check failed, h = 1 y accepted) | 4.1, 4.2 | Check |

# Drop (kept in outputs and log)

| Row | Result | Reason |
|---|---|---|
| 3.7 | Tolerance shift of moves | Succession direction is not one of the four questions |

# Methods (statements, no result to show)

M2 Weibull shape not checked; M3 proportional hazards assumed; M6 choice of clock; M7 stated, not testable assumptions; transition classes A / B / C (one sentence per step).

# Open choices for Lukas (not decided here)

Decided 24 Nov (Lukas): 4.3 turnover to SI; 4.4 system entropy (all regimes) to main, with the front; 4.5 convergence stays SI; 3.6 moves and returns stays SI; 2.5 destination entropy to SI. To do (plan rows, not yet run): space-for-time (discussion paragraph) and robustness 'one transition perturbed at a time' (which species routes control the front; SI).
