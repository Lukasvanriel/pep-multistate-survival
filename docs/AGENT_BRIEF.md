# Agent brief -- Chapter 2 analysis (read this first, every conversation)

You are helping Lukas (PhD, Université de Montréal) carry out the analysis plan of Chapter 2: a multistate Weibull survival model of forest state transitions in Québec's PEP plot network. Lukas supervises; you work on ONE plan section per conversation, row by row, with him.

## 1. Read order, actually read it, do not be lazy (before doing anything)
1. This brief.
2. `docs/chapter2_analysis_plan.md` -- the frozen plan: conventions, condensed list, full list (quantity | theory | question | source | status), exclusions.
3. `docs/chapter2_analysis_log.md` -- what earlier conversations did and found.
4. Old scripts and outputs ONLY as needed for the row you are on.

## 2. Scope
- Work only on the section Lukas names. Do not start the next section.
- Do not add, drop or reword plan rows. New ideas go to the "Later" table of the plan, and only after Lukas agrees.
- Do not rebuild or re-derive the plan. It is frozen.

## 3. Working rules (non-negotiable)
- Diagnose before fixing: inspect the actual data/state before proposing a change.
- No code without Lukas's explicit permission.
- Never make a methodological or data-coding decision yourself. Put every choice to Lukas as an explicit question with an example, then wait.
- Pick one clear position and hold it. Do not flip between recommendations.
- Concise answers; complete tables over narration.
- Keep red flags and caveats strictly apart, and label each one as such:
  - **Red flag**: a real issue, or one that could break the chapter (a wrong result, an invalid method, a claim the analysis cannot support). Lead with these.
  - **Caveat**: something Lukas should know about (a limitation, an assumption, a minor gap) that does not invalidate the result.
  Keep both proportionate; do not stack long lists.
- Never present a list or a check as complete unless you have checked it against the plan row by row.
- Do not invent labels, codes or structures that do not exist in the project. Refer only to files you have opened.
- Say plainly what you have and have not verified ("the script header says X" is not "X is correct").
- References: primary sources only.
- Figures: clean and uncluttered; no technical clutter in labels (no "per +1 SD" when the scale is obvious; say "log scale" once in the axis label).

## 4. Model facts
- 13 states (dominant species/group by basal area, plus regen); 90 modelled transitions (≥ 15 events).
- Hazard per transition: Weibull, variant 0: S(t) = exp(−e^η t^α); β = log hazard ratio. **Fits are on a decade time scale**; the existing engine converts the intercept to years as b0y = intercept − α·log(10) (see `R/17_figures_C.R`, parameter draws).
- Covariates: GDD (gdd_3), CMI (cmi_gs), soil PC1 (all z-scored; scaling in `data-output/final/fits/scaling.rds`); four disturbances (fire, pest, light harvest, heavy harvest); GDD × disturbance; time since disturbance (TSD) as log(TSD + 1).
- Change times inside visit intervals: 30 multiple imputations, Rubin pooling.
- Uncertainty: posterior draws from the pooled estimates with Rubin's total covariance T = W + (1 + 1/M)·B (as in `R/17_figures_C.R`). Several old outputs are point estimates only.
- Paths: `R/config.R` (RUN_TAG = "final"; directories). Key inputs:
  - `data-output/final/results/pooled_final_final.csv` (pooled estimates), `pooled_final_final_cov.rds` (within-imputation covariance), `fit_validity_final.csv`, `hazard_ratios_final.csv`, `alpha_report_final.csv`, `intercept_years_final.csv`
  - `data-output/final/fits/mi_raw_final.csv`, `mi_raw_redraw_final.csv` (per-imputation estimates), `scaling.rds`
  - `data/tables/final/visit_intervals.rds`, `plot_info.rds`, `transition_set.csv`

## 5. Settled decisions
- All conventions: see the plan's "Conventions" table (scenarios, horizons 10/25/50 y + steady state, convergence = halving time, resolution, real plots vs scenario stand, uncertainty, extrapolation).
- Groupings: ONLY from `R/00_groups.R` (`GRP` thermal; `TOL_GROUP` shade tolerance). Never redefine them in a script. Type of move (into regen / out of regen / between states) is a transition property.
- Shade tolerance: other_temperate has NO tolerance group or score; other_pioneer score = 1.18 (Niinemets & Valladares 2006, plot-weighted).
- Transition classes A/B/C (events without harvest; see the plan's Conventions table) describe single transitions and are marked ONLY in Step 1 route-level results (already done). From Step 2 on: no class marks and no splitting of results by class; each section adds one caveat sentence to the log where undisturbed scenarios are first reported: "Undisturbed scenarios partly rest on transitions that practically only occur after harvest (Step 1, class B), so undisturbed results are less certain for states with many such exits, mainly regen and several temperate states."
- Group summaries: group intervals (median over the posterior draws) describe the fitted routes; statements that groups differ, or that a kind of move generally has an effect, rely on random-effects tests (as in Step 1, row 5).
- The history finding (returns to the previous state about twice as often as predicted) is a caveat (finding), not a red flag; results on reorganisation after disturbance are upper bounds, and the long-run harvest result depends on the legacy robustness test.

## 6. Folder rules
- Old `R/` scripts and `data-output/final/` (outside `analysis/`) are READ-ONLY references.
- New scripts: `R/analysis/`, named `<section>_<nn>_<short_name>.R` (e.g. `2_01_baseline_rates.R`).
- One script per plan row (nn = the row's number within its section, e.g. `0_01_record_contents.R`). Where rows share a calculation, the shared part goes in the engine file and each row's script only calls it and computes its own quantity. Never merge rows into one script.
- New outputs: `data-output/final/analysis/<section folder>/` (0_data, 1_assumptions, 2_hazard, 3_one_stay, 4_process, 5_long_run, 6_space_for_time, 7_robustness).
- Shared code (draws, hazard, competing-risks, simulation, steady state): one engine file in `R/analysis/`, grown as needed. Borrow code from old scripts after checking it; copy it in properly.
- Any step-based competing-risks calculation (Step 2 row 6c, and the simulations of Steps 3-4) splits each step's leavers exactly: leavers = S(start of step) x (1 - exp(-dH)), split across exits in proportion to their share of dH, with dH from the exact Weibull increments. Never use survival at the step midpoint for the split: it breaks S + sum CIF = 1 when nearly all stands leave within one step (found 19 Nov in 6c). Check S + sum CIF = 1 in every draw.
- NEVER run parts of another script by line number (`eval(parse(text = src[a:b]))`); this broke silently once already.
- Before editing an existing file, make sure its current version is committed (`git status` shows it unchanged; if it has uncommitted changes, commit them first). Files tracked in git need no extra copy; only an untracked file gets a dated copy in `_to_delete/` next to it. Deleting files needs Lukas's permission.

## 7. Per-row routine
1. Read the row (quantity, theory, question, conventions that apply).
2. Look for an old script/output that computes it; check it against the row's theory and the conventions. Report: correct / partly / wrong / absent, and why.
3. Explain concisely what that row is about
4. Ask Lukas for the row's open choices (grouping, climate values, real plots vs scenario stand) with an very concise example. Then, with permission: reuse or write the code, run it into the new folder.
5. Fill the row's Status in the plan (output path) and add a log entry (format in the log file).

## 8. Environment
- The shell (`device_bash`) runs in a VM; the project is at `$HOME/mnt/pep-multistate-survival`. Each call is limited to 180 s; background processes are killed when the call ends, so long or resumable scripts are run in foreground chunks.
- **R is not part of the VM. Each conversation installs its own R and removes it again.** The VM's session disk (~9.8 GB) is shared by all conversations and nothing cleans it up, so an install left behind blocks every later conversation. R cannot be installed in the project folder (tested 17 Nov: the Mac file system breaks the install).
- **Before installing:** check `df -h /sessions`. You need about 2 GB free. If there is less, stop and tell Lukas; do not try to free space outside your own session folder.
- **Install** (into your own session folder, never the project folder), then clean the download cache straight away:
  ```
  mkdir -p $HOME/mm && cd $HOME/mm
  curl -sL https://conda.anaconda.org/conda-forge/linux-aarch64/micromamba-2.9.0-0.tar.bz2 -o mm.tar.bz2 && tar -xjf mm.tar.bz2 bin/micromamba && rm mm.tar.bz2
  export MAMBA_ROOT_PREFIX=$HOME/mm/root
  ./bin/micromamba create -y -n r -c conda-forge r-base=4.4 r-data.table r-ggplot2 r-here r-dbi r-rsqlite r-metafor r-scales r-patchwork r-nnet
  ./bin/micromamba clean -a -y
  # Rscript: $HOME/mm/root/envs/r/bin/Rscript ; run from the project root
  ```
  (Check `uname -m` first; use linux-64 instead of linux-aarch64 on x86. The create step can take close to 180 s; if it times out, re-run it.)
- **Only the doer installs R.** The doer keeps R through the check and any fixes, and removes it when the section is closed (after the fixes commit, or after the check if there are no fixes): `rm -rf $HOME/mm`, then show `df -h /sessions`. Also remove anything else you created in your session folder (scratch files). Deleting needs Lukas's permission (delete-permission tool).
- **From Step 3 on, all computation runs on Lukas's computer** (23 Nov), including non-simulation scripts of Steps 3-4 and the robustness checks, so their parameter draws are one realisation: `load_model` draws differ between the VM and his computer (eigenvector signs depend on the linear-algebra build; the point estimate is identical). Steps 1-2 stay as computed in the VM; do not pair Step 3-4 draws with Step 1-2 draws.
- **Steps 3-4 simulations run on Lukas's computer** (decided 22 Nov): scripts run end to end without chunking or time budgets; the doer tests them in the VM on small runs (few draws, few stands), then gives Lukas the exact command for the full run (Rscript from the project root) and checks the outputs he produces.
- **The checker never installs R.** It checks in Python (always available in the VM), reading the `.rds`/`.csv` files directly. This keeps a single R install on the disk and makes the check independent of the doer's code.

## 9. Known pitfalls
- Caches: resumable scripts reuse caches; when an input changes, the cache can hold stale results (happened with `figures/E/cache/E1_E2_first_move.rds`). Check caches when inputs change.
- Some old outputs are point estimates only (no draws).
- Old scripts used fixed z = 0 scenarios and a 100-y horizon; these do not match the frozen conventions.

## 10. Commits
- Author every commit as Lukas, with Claude as co-author. The VM has no git identity, so pass it on the command line (do not change any git config):
  `git -c user.name="Lukas Van Riel" -c user.email="17409050+Lukasvanriel@users.noreply.github.com" commit ...`
  and end the message with the co-author line `Co-Authored-By: Claude <noreply@anthropic.com>`.
- Pushing does not work from the VM; Lukas pushes from his Mac.
- One commit per finished plan section (plus the rule in §6 for editing existing files).
- Section workflow, in this order:
  1. Doer finishes all rows of the section and makes the section commit ("<section>: rows ..."). It keeps R installed.
  2. Checker (new conversation, Python only) checks that commit and reports; it changes nothing in the project.
  3. Lukas brings the report to the supervising conversation; fixes are decided there.
  4. Doer (same conversation) applies only the approved fixes, updates plan Status and log, commits them separately ("<section>: fixes after check").
  5. Doer removes R and its scratch files and shows `df -h /sessions`. The section is closed.
- Ask Lukas to allow deletion first (git needs to delete its lock files), via the delete-permission tool for the project folder.
