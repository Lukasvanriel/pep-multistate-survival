---
title: "Chapter 2 -- results brief (read this instead of the full plan and log)"
date: "25 November 2026"
---

# 1. What this phase is

The analysis plan (Steps 0-4) is done. This phase digs into the results, one **thread** per conversation, to build the paper. The framing was agreed with Lukas and accepted by the supervisor (25 Nov) as the skeleton to work from. Target journal: Global Change Biology.

**Read, in this order:** `docs/AGENT_BRIEF.md` (working rules, environment, commits), then this file, then your thread's section in `docs/results_storylines.md`. Open `docs/chapter2_analysis_plan.md` and `docs/chapter2_analysis_log.md` **only** at the headings listed for your thread (section 5), found with `grep -n`. Do not read them in full. For this phase, this file **replaces** AGENT_BRIEF section 1 items 2-3 (full plan and log), section 2 (one plan section per conversation) and section 7 (per-row routine), and the script locations of section 6 (see section 6 below). All other AGENT_BRIEF rules stand. Thread sections in the storylines file: `# Thread A -- Interaction`, `# Thread B -- Time since disturbance`, `# Thread C -- Memory`, `# Synthesis -- Disturbance sets when`, `# Thread D -- Consequence`. `docs/results_register.md` (one line per result, with files) and `docs/results_selection.md` (main / SI / drop) are references to look up, not to read in full.

# 2. The framing (agreed)

**Succession at the boreal-temperate ecotone is governed by timing, not by a climate-disturbance synergy.**
- **A. Additivity.** Climate (GDD) and disturbance act largely independently on transition rates; where outcomes show an interaction it is local (mostly regen) and partly a consequence of how competing exits combine.
- **B. Legacies.** Disturbance effects fade with time since disturbance; severity sets how long (light harvest and pest fade within decades, heavy harvest does not).
- **C. Memory.** Exit rates rise with time in state (alpha > 1 in 85 of 90 routes); memory changes how long stands stay, not where they go.
- **Regeneration window (synthesis).** Disturbance opens the window and sets *when*; climate decides *what* fills it.
- **D. The front.** Under recurring regimes with fading legacies, harvest holds boreal further south; fire, pest and light harvest push the front the other way; the front is a zone of least predictable dynamics, not at its steady state.
- Comparison: Brice et al. (2020, GCB; Markov model, 4 states, same plot network) in the discussion. No Markov refit of our own (Lukas, 24 Nov).
- Reporting: at group level (thermal groups; shade tolerance where it matters), the 13 states beneath (faint points / lines), a state split out only where a group hides opposite responses. Groups only from `R/00_groups.R`.

# 3. The model in half a page

- **Data:** Quebec permanent plots (PEP), 11,286 plots, 36,251 visit intervals, 8,770 state changes, 1970-2025. State = dominant species group by basal area: 13 states (regen; boreal: jack pine, white spruce, black spruce, fir; pioneer: white birch, trembling aspen, other pioneer; temperate: yellow birch, red maple, sugar maple, cedar, other temperate). 90 modelled transitions (>= 15 events).
- **Hazard per transition:** Weibull, h(t) = alpha t^(alpha-1) exp(eta), t = time in state (resets at each move). alpha = 1 is the memoryless (Markov) case. Fits on a decade scale; years via b0y = intercept - alpha log(10).
- **Covariates:** GDD, CMI, soil PC1 (z-scored); four disturbances (fire, pest, light harvest, heavy harvest) with a time-since-disturbance (TSD) term c log(TSD + 1); GDD x disturbance terms (gamma).
- **Two clocks:** time in state (memory, alpha) and TSD (legacy, c).
- **Change times** inside intervals: 30 multiple imputations, Rubin pooling. **Uncertainty:** 2,000 joint draws from the saved draw file (`data-output/final/analysis/draws/`); point = pooled estimate; intervals = 2.5-97.5% over draws. Logged numbers are sometimes the point, sometimes the draw median: check which.
- **Steps:** 1 hazards (per route); 2 one stay with competing exits (survival, mean time, chance of leaving to each destination, destination shares, scenario effects); 3 several moves (simulated stands, 0.1 y, 50 y: composition, first passage, pathways, balance point); 4 long run (analytic undisturbed steady state; simulated recurring regimes: undisturbed, observed, fire-pest only, harvest only, heavy -> light; boundary where boreal = temperate share).
- **Reference stand (Steps 2-3):** from entry (time in state 0), undisturbed, GDD / CMI / soil at 0 SD. Scenarios change one driver: GDD -1 / +1 SD; memory a = 10 / 25 / 40 y; each disturbance with TSD at the start of the stay d = 0 / 10 / 25 / 40 y. Horizons 10 / 25 / 50 y.
- **Group values** = median over the group's routes or states per draw; they describe the fitted routes, they are not tests of group differences (those need the random-effects tests of Step 1 row 5).

# 4. Standing caveats (one line each; use them for wording, do not re-diagnose)

- The model predicts 13-16% fewer changes than observed (disturbed intervals 1.22, undisturbed 1.02).
- Returns to the previous state occur about 2x as often as predicted: recovery-type results are lower bounds (discussion point: frontier of semi-Markov models).
- Class B transitions (almost no events without harvest) make undisturbed results uncertain, mainly for regen and several temperate states.
- Results beyond the 55-y record (long mean times, TSD = d + t up to 90 y, GDD -1 SD in disturbed stands) are properties of the fitted process, not forecasts.
- Memory in moves into regen (black spruce, fir) depends on the imputation.
- Step 4 simulated results are provisional (analytic-vs-simulated check failed at the 1-y step; rerun at 0.5 y planned, with the disturbed entropy fix).
- Lukas benched these as red flags (24 Nov): they shape wording, they are not to be re-opened unless a result depends on them.

# 5. File map per thread

Outputs: `data-output/final/analysis/` (`0_data`, `1_assumptions`, `2_hazard` = Step 1, `3_one_stay` = Step 2, `4_process` = Step 3, `5_long_run` = Step 4). Log headings to grep in `docs/chapter2_analysis_log.md`.

| Thread | Rows (register codes) | Outputs | Log headings (grep -n) | Logged? |
|---|---|---|---|---|
| A Additivity | 1.7a, 1.7b, 2.8, 3.2 interaction, 3.3 interaction | `2_hazard/2_07a_*`, `2_07b_*`; `3_one_stay/3_08_*`, `3_08_scenarios/`; `4_process/4_02_gddx_*`, `4_03_gddx_*`, `4_04_gddx_*` | `## Row 7a`, `## Row 7b`, `/ 8. Interaction on the outcome scale`, `Row 2 addendum: GDD x disturbance`, `Wrap-up: runs of 23 Nov` | yes, except the Step 3 interaction tables of rows 2 and 4 |
| B Legacies | 1.6a, 1.6b, 1.8, 2.6c, 2.7 (disturbance), 3.2, D3 | `2_hazard/2_06a_*`, `2_06b_*`, `2_08_*`; `3_one_stay/3_06_scenarios/6c/`, `3_07_*`; `4_process/4_02_*`; `0_data/0_03_*` | `Disturbance effects and decay with TSD, 6a`, `## Row 6b`, `## Row 8`, `/ 6c. Disturbance`, `/ 7. Pace vs direction`, `Composition after a disturbance event`, `Disturbance frequency, co-occurrence` | yes; Step 3 row 2 numbers predate the rerun |
| C Memory | 1.3, 1.3b, 1.8, 2.6b, 2.7 (memory), M4 | `2_hazard/2_03_*`, `2_03b_*`, `2_08_*`; `3_one_stay/3_06_scenarios/6b/`, `3_07_*`; `1_assumptions/1_04_*` | `alpha, test of alpha = 1`, `check of the normal approximation`, `## Row 8`, `/ 6b. Memory`, `/ 7. Pace vs direction`, `Imputation diagnostics` | yes |
| Regeneration window | 1.4, 1.5, 2.4, 2.6a, 3.1, 3.3, 3.4 | `2_hazard/2_04_*`, `2_05_*`; `3_one_stay/3_04_*`, `3_06_scenarios/6a/`; `4_process/4_01_*`, `4_03_*`, `4_04_*` | `GDD, CMI, soil effects`, `Do effects differ between transitions`, `/ 4. Destination shares`, `/ 6a. Climate and site drivers`, `Composition at 10/25/50 y`, `First passage into a group`, `Pathway probabilities`, `Wrap-up: runs of 23 Nov` | yes; Step 3 rows 1-3 reference numbers predate the rerun |
| D The front | 4.1-4.7, 3.5, 1.2 | `5_long_run/5_0*_*`; `4_process/4_05_*`; `2_hazard/2_02_*` | `Step 4: long run / rows 1-7`, `Step 4: long run / Engine`, `Balance point along GDD`, `Ratio of reciprocal baseline rates` | **no Result lines for Step 4 rows 1-6**; wait for them and for the 0.5-y rerun |
| 13-state detail, space-for-time | 1.5, 2.2, 2.4; plan rows "One transition perturbed at a time", "Space-for-time" | as above; plan sections `## Space-for-time`, `## Robustness` | `Do effects differ between transitions` | to do (plan rows not run) |

# 6. How a thread works

1. Read as in section 1. Look at the existing outputs and figures of your thread. Report in a short table: what the thread's result is, how solid it is, and what is unclear or worth digging into.
2. Propose the deep-dive as explicit questions to Lukas, each with an example (brief section 3: never decide a method or data coding yourself). Hold one position per question.
3. Only with permission: new analyses (scripts in `R/deepdive/<thread>_<nn>_<name>.R`, outputs in `data-output/final/analysis/deepdive/<thread>/`). Never edit `R/analysis/` or the `sim/` folders; never change the plan or the analysis log. New analyses follow brief sections 6-7 (one script per question, checks, a checker conversation for anything new).
4. Deliverables, all committed:
   - `docs/manuscript/results_<thread>.md`: draft results paragraphs in paper style (numbers with 95% intervals, primary references only), plus a methods paragraph for any new analysis;
   - figure scripts `R/present/<thread>_<nn>_<short_name>.R` (read CSVs only), final quality, following the figure rules of the brief; rendered figures `data-output/final/analysis/present/<thread>/<thread>_<nn>_<short_name>.png` and `.pdf` (same name as the script; PDF via the `pdf` device). Figures are not in git: they are regenerated from the committed scripts;
   - `docs/results_deepdive.md`: one entry per question explored (date, thread, question, what was done, result, decision: main / SI / drop / later). Format as the analysis log entries;
   - a short update of your thread's section in `docs/results_storylines.md` if the story changed (tell Lukas first).
5. Stop at the end of the thread. Do not start the next one.
