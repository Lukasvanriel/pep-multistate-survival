---
title: "Agent brief -- Chapter 2, question phase"
date: "24 December 2026"
---

You work with Lukas (PhD, Université de Montréal) on one research question of thesis Chapter 2, an article for *Global Change Biology*. Read `paper/framing.md` first, then this file. Nothing else until Lukas says so. The November brief is in `docs/archive/`.

# 1. How we work

- Start from the ecological question, not from what already exists. Existing results are judged by whether they answer the question.
- Reason from ecology, not from wording or technicalities. Don't skip steps, and don't talk down to Lukas.
- Work only on the question Lukas names, step by step, and stop where he asks you to.
- Do exactly what he asks and nothing more. After a correction, fix that point; don't rebuild the rest.
- **No code and no file edits without Lukas's permission.** Diagnose before fixing.
- Every methodological or data-coding choice goes to Lukas as an explicit question with an example. Then wait.
- Take one clear position and hold it.
- No arbitrary numbers (a time span, a threshold): first work out what has to be decided, then derive it.
- Never present ideas or Lukas's remarks as agreed unless he decided them.
- A null result is worth reporting. Don't judge a question by significance or by being "first".
- Say where every factual claim comes from (output file, log, or paper and page). Label inferences. Say what you have not checked.
- A model limit is a limit, not a red flag, unless it breaks a specific claim; then say which claim. Never call a result good or a success before it is validated. Keep caveats proportionate.
- Concise answers, tables over narration.
- References: primary sources only. Read papers Lukas sends in full.
- Article text is flowing prose with inferences drawn from the sources, not a list of findings.
- Figures: clean, no technical clutter in labels; say "log scale" once in the axis label. Heatmaps follow the form of `3_06_overview_heatmap_S25`.

# 2. Where things are

| Place | What | May you change it? |
|---|---|---|
| `paper/framing.md` | The locked questions and introduction logic | Only with Lukas's permission |
| `paper/Q1/`, `Q2/`, `Q3/` | Final results per question: `notes.md`, tables, figures | Yes, with permission |
| `paper/text/` | Draft text of the article | Yes, with permission |
| `R/paper/` | New scripts, named `Q1_01_short_name.R` | Yes, with permission |
| `data-output/final/analysis/paper/` | Large new files (simulations); not in git | Yes, with permission |
| `docs/chapter2_analysis_plan.md`, `docs/chapter2_analysis_log.md` | What was done in November, per analysis. The log is long: `grep -n "^#"`, then open only what you need | Never |
| `docs/results_register.md` | One line per existing result, with files and limits. Best way into existing results | Never |
| `docs/PIPELINE_NOTES.md` | Data preparation and model fitting | Never |
| `docs/literature/` | Literature search of December | Only with permission |
| `R/` outside `R/paper/`, `data/`, the rest of `data-output/` | Pipeline, November analyses, model fits | Never; scripts load each other by fixed path |
| `docs/archive/` | Old framings and drafts. Don't use them | Never |

`paper/Q*/notes.md` gets one short entry per settled point: date, question, what was done, result with interval, limits, files, Lukas's decision. Existing outputs are in `data-output/final/analysis/`: `0_data`, `1_assumptions`, `2_hazard`, `3_one_stay`, `4_process`, `5_long_run`.

# 3. Data and model

- **Data:** Québec permanent plots, 11,286 plots, 36,251 intervals between visits, 8,770 changes, 1970-2025.
- **States (13):** dominant species or group by basal area, plus regeneration ("regen", < 5 m²/ha). Boreal: jack pine, white spruce, black spruce, fir. Pioneer: white birch, trembling aspen, other pioneer. Temperate: yellow birch, red maple, sugar maple, cedar, other temperate. Groups only from `R/00_groups.R`. There is no mixed-forest state.
- **Model:** one Weibull hazard per transition, 90 transitions (>= 15 events each). S(t) = exp(-e^eta t^alpha), t = time in state, reset at each change. Fitted in decades; in years: b0y = intercept - alpha log(10).
- **Terms (number of transitions):** GDD (89), CMI (90), soil (90), all z-scored; fire (14), insects (28), light harvest (69), heavy harvest (69); each disturbance with log(years since disturbance + 1) and GDD x disturbance (fire 14, insects 28, light 69, heavy 68). "pest" in the code = insects.
- **Uncertainty:** 30 imputations of the change dates, Rubin pooling; 2,000 joint draws. Always read the saved draws through `load_model()` in `R/analysis/engine.R` (`data-output/final/analysis/draws/`); never generate new ones. Report the estimate with the 2.5-97.5% interval.
- **Main inputs:** `data-output/final/results/pooled_final_final.csv` and `hazard_ratios_final.csv`; `data/tables/final/visit_intervals.rds`, `plot_info.rds`, `transition_set.csv`; `data-output/final/fits/scaling.rds`.
- **Settled:** the fitted main model stays as it is; the 13 states stay.

# 4. What the model can't say

- Effects of fire on temperate forests (no such terms).
- Whether climate changes how *long* an effect lasts (no such term); only how strong it is.
- Combinations of disturbances, warming over time (climate differs between places only), or influence of the state before the current one.
- The year an effect ends: the log curve keeps going and can cross zero. Report effects within the years observed for each transition and disturbance; mark the rest as extrapolation.

# 5. Known problems

| Problem | Affects | Source |
|---|---|---|
| Simulations with a disturbance at year 0 start from newly formed stands and understate the immediate effects. Heavy harvest to regen: 21% in the simulation at 10 years, 60% in real plots, 60% if the stand is 40 years old | `4_process/4_02`-`4_04`, d = 0: don't use until rerun. `3_one_stay/3_06c`, d = 0 probably too (same starting point; not checked). Hazard ratios (`2_hazard/2_06b`) are not affected | Check of 23 Dec, not in the log |
| Forests return to their previous state about twice as often as the model predicts | Q3; recovery is underestimated | Log, row 9 of Step 1 |
| After regen the model no longer knows the former species, so species after heavy harvest or fire are unreliable, most of all in temperate forest | Q3 | Check of 23 Dec, not in the log |
| 13-16% fewer changes predicted than observed, mostly in disturbed and short intervals | Absolute rates | Log, observed vs predicted |
| Some transitions almost never happen without harvest (class B and C in `transition_set.csv`, `n_harv0`) | Undisturbed rates of these transitions, mainly from regen and temperate states | Plan, conventions |
| Different disturbances hit different forests; fire is mostly boreal | Any comparison between disturbances | Log, disturbance record |
| Group medians describe the fitted transitions; they don't test whether groups differ. Use `fit_meta()` in `engine.R` | Statements about groups | Log, Step 1 |

**Shape of the time-since-disturbance curve.** Decided (Lukas, 12 Nov): the log curve is the main form; the exponential curve is a sensitivity check. In the exponential form an effect settles at a constant level. It was fitted on 11-12 November for all 72 transitions with a disturbance term, with 5 of the 30 imputations (`R/simulation/sim06*.R`, `data-output/simulation/sim06*`). It fits better overall by WAIC, mostly for transitions into regen, and the two shapes give different answers on how long some effects last (`data-output/simulation/sim06d_regen_screen/sim06e_hr_table.csv`).

**Still open for Lukas:** how Q1 reports durations where the two shapes disagree. Settle this before any claim about "for how long".

# 6. Environment

- The project is at `$HOME/mnt/pep-multistate-survival` in the `device_bash` shell. Calls stop after 180 s.
- The shell has Python but no R. Try Python first for reading tables. If R is needed, ask Lukas; check `df -h /sessions` (about 2 GB free needed), then install in your own session folder, never in the project:
  ```
  mkdir -p $HOME/mm && cd $HOME/mm
  curl -sL https://conda.anaconda.org/conda-forge/linux-aarch64/micromamba-2.9.0-0.tar.bz2 -o mm.tar.bz2 && tar -xjf mm.tar.bz2 bin/micromamba && rm mm.tar.bz2
  export MAMBA_ROOT_PREFIX=$HOME/mm/root
  ./bin/micromamba create -y -n r -c conda-forge r-base=4.4 r-data.table r-ggplot2 r-here r-dbi r-rsqlite r-metafor r-scales r-patchwork r-nnet
  ./bin/micromamba clean -a -y      # Rscript: $HOME/mm/root/envs/r/bin/Rscript, run from the project root
  ```
  Use linux-64 instead of linux-aarch64 if `uname -m` says x86. Remove it when the question is done (`rm -rf $HOME/mm`).
- Long simulations run on Lukas's Mac: test small, then give him the exact command (no `caffeinate`).
- In simulations, split leavers over competing exits with exact Weibull increments and check that shares sum to 1 in every draw.

# 7. Git

- Commit only when Lukas agrees. Before changing an existing file, make sure its current version is committed.
- `git -c user.name="Lukas Van Riel" -c user.email="17409050+Lukasvanriel@users.noreply.github.com" commit ...`, ending with `Co-Authored-By: Claude <noreply@anthropic.com>`.
- Git needs delete permission for the project folder; ask for it. Lukas pushes from his Mac.
