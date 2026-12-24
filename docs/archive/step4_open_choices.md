# Step 4 (the long run): choices to settle before coding

Prepared 23 Nov 2026. Section folder `5_long_run` (brief §6): scripts `R/analysis/5_01_*.R` to `5_07_*.R` (one per row; shared long-run simulation script `5_00_*`, as `4_00_simulate.R`), outputs `data-output/final/analysis/5_long_run/`. **The plan wins where this file differs.** The five points of the plan's "Step 4 design (in progress)" block are treated as settled and are not asked again.

**Read:** brief; plan (Conventions, Step 2, Step 3 design and rows, Step 4 design block and rows, Space-for-time, Robustness, Excluded); log (Data 0_03; Step 2 rows 2, 4, 5; Step 3 engine, row 1, row 2, saved draw file); `R/analysis/engine.R` (function list; `load_model` header, `stay_curve`, the process section `proc_*` and `reduce_process` read in full; `mean_time_draws`, `share_one/share_draws`, `scenario_model` by header comments only); `4_00_simulate.R` (header and scenario sets); old `R/` scripts named in the table "Old work" below (headers and the parts quoted); `R/03a_disturbance_events.R` (header rules); `docs/step3_open_choices.md` (format).
**Not opened, so not verified:** the log entries of Step 3 rows 3-7 (from "First passage addendum" on); `plot_info.rds`, `visit_intervals.rds`, `disturbance_events.rds` (event counts per state and exposure are NOT recomputed here; the only rate numbers quoted are from the old `I13_rates.csv`); `R/analysis/4_01-4_07` scripts; Brice et al. 2020 (what exactly Figs 5-6 plot is not checked; the plan's formulas are taken as written). Run times use your figure of 0.02 s per million stand-steps (move steps only; the cost of drawing events and building a stand-specific hazard in each step is not measured).
**Checked here (Python, from `data/tables/final/transition_set.csv`, kept = TRUE, 90 routes):** every one of the 13 states reaches every other state along modelled routes (see R1.6).

**How to read.** *Open* = needs your answer. *Implied* = an earlier decision already fixes it (named, not asked again). IDs are R<row>.<n>; shared choices arise in row 1 (steady state), rows 2-7 refer back. Examples are from this model; numbers marked "old" come from old point-estimate scripts, "my arithmetic" are my own back-of-envelope calculations.

## Red flag

- **Recurring regimes need the disturbance terms far outside their fitted range, and the plan does not say what happens there.** In the data build a flag never expires: it stays on while TSD grows (`R/03a_disturbance_events.R`; Step 3 design (2): TSD not capped). The fitted effect is exp(beta + c log(TSD + 1)). The Conventions already say disturbance scenarios are not integrated beyond 50 y because this term "keeps growing outside the observed range and makes the disturbance effect overshoot below 1" (Step 1 row 6b: median hazard ratio of fire 1.44 / 1.27 / 1.21 / 1.02 at TSD 1 / 10 / 25 / 50 y, so for the median fire route it is already about 1 at 50 y and goes below 1 after). A long run puts every stand there: with a stationary Poisson regime the time since the last event of a stand that has had one is about exponential with mean 1/rate. With old rates of 0.003-0.009 per year (`I13_rates.csv`), 33-59% of flagged stand-years sit beyond the longest observed TSD (fire 174 y, pest 157, light harvest 81, heavy harvest 165 y; `0_03_tsd_flagged.csv`; my arithmetic, e.g. exp(-0.0064 x 174) = 33%, exp(-0.003 x 174) = 59%, exp(-0.0089 x 81) = 49%). Example: a stand burned 500 y ago has log(TSD + 1) = 6.2 against 3.9 at 50 y; where c < 0 it gets a lower exit hazard than a never-burned stand, so the regime's "recovery" is more than complete and part of the boundary shift (row 2) and of the turnover (row 3) would be this extrapolation. Rare types (fire in most states, about 0.0002-0.002 per year) make it worse. See R1.9.

## Caveats carried into every row (not red flags)

- **Caveat (finding, brief §5):** returns to the previous state occur about twice as often as predicted (806 observed vs 403); the model predicts 13-16% fewer changes than observed. Over centuries, steady-state composition, turnover and convergence time inherit this: turnover is likely understated, convergence time overstated.
- **Caveat (extrapolation):** everything beyond the 55-y record is a property of the fitted process, not a forecast (Conventions). Steady states along the gradient also leave the climate range in which each state's hazards were fitted (Step 3 row 5; old I14).
- **Caveat (class B):** the brief §5 sentence goes into the log where undisturbed scenarios are first reported (row 1; rows 2-7 are not the first).
- **Caveat (kept exits only):** the process leaves only by the 90 modelled routes; unmodelled exits are 4.2% of observed exits (cedar 28%, white_spruce 21%, other_pioneer 18%; Step 2 row 5), so entropies are understated for those states.
- **Caveat (regime):** the regimes are stationary Poisson-type regimes with rates taken from a 55-y record; fire is rare in the record (526 intervals with a new fire) and the old note says the fire rate counts only events inside the record. Not a forecast of the 2023 fire season or of climate-driven regime change (results plan).
- **Caveat (slow states):** black_spruce (mean stay 167 y) and sugar_maple (253 y, 95% 126-426, largest integration limit over draws 25,600 y; Step 2 row 2, row 4) are the states whose steady-state weight rests on the fitted Weibull tail.

## 0. Already settled (not asked again)

| Topic | Implied answer | From |
|---|---|---|
| Undisturbed steady state | analytic: pi_i proportional to nu_i m_i, nu the stationary distribution of the embedded chain, per GDD point and per draw; m_i from Step 2 row 2 (full-stay mean time), p_ij from Step 2 row 4 (full-stay destination shares); no simulation except row 7 | plan Step 4 design (1) |
| Recurring regimes | simulated, long runs, events arriving at the regime's rates; the simulation saves what the rows need; rows read the saved summaries (as Step 3) | design (2) |
| Time step | 1 y, at most one move per stand per step; accepted only if the row 7 check passes, otherwise 0.5 y | design (3) |
| Model | full fitted model, GDD x disturbance terms on wherever a disturbance is active | design (4) |
| Draws; where run | the 2,000 joint draws (+ point estimate, row 1) from the saved draw file `draws_2000_seed20261118.rds`; simulations on your computer | design (5), brief §8 |
| Events act only through hazards | a disturbance changes the exit hazards of the routes that have a term for it; exits without a term keep their undisturbed rate; no event moves a stand directly | Step 3 design (3) |
| Clocks | time in state resets at every move; TSD keeps running through moves (the next stay starts with TSD = TSD at the move) | Step 3 design (2) |
| Climate | GDD along the gradient; CMI and soil 0; their +-1 SD is a Robustness check | Conventions "Climate", "CMI, soil" |
| Resolution | state, thermal group, tolerance group (`R/00_groups.R`); group value = median over its states per draw for start-type quantities, sum over its states per draw for composition | Conventions "Resolution"; Step 3 R1.9 |
| Uncertainty | median and 2.5-97.5 percentiles over the 2,000 draws; effects between regimes as paired differences per draw | Conventions "Uncertainty"; Step 2 rows 6, 8 |
| Interpretation | properties of the fitted process, not forecasts | Conventions "Extrapolation" |
| Horizons | steady state and convergence time; no 100 y | Conventions "Horizons" |
| Row 6 whole-forest statements | observed mix of states at first visit; real plots only for statements about today's forest | Conventions "Starting state", "Real plots vs scenario stand" |
| Engine file | new code goes into `engine.R` (one engine file); `engine.R` and `4_00_simulate.R` are in use by running Step 3 simulations and are not touched until those runs are finished | brief §6; this task |

## Old work in `R/` and whether it can serve as a check

| Old work | What it is | Use now |
|---|---|---|
| `R/25_I8_equilibrium_gradient.R` -> `figures/I/I8_equilibrium_gradient.csv` | undisturbed composition after 1000 y from every start (17's 1-y engine, point estimates), five bins of plots by quintile of mean z-GDD (medians z-GDD -1.50 / -0.56 / 0.05 / 0.51 / 1.23, z-CMI 0.75 / 0.23 / 0.07 / -0.44 / -0.86, z-soil -0.28 except bin 5 -0.06), vs observed composition at interval end visits; total variation distance to observed 0.15 / 0.24 / 0.25 / 0.23 / 0.17; spread across the 13 starts after 1000 y up to 0.0 / 0.013 / 0.033 / 0.020 / 0.001 | Check for rows 1 and 7 at the five bin medians, if the analytic code accepts z-CMI and z-soil (`scenario_model` has `zc`, `zs`). Expected differences: 1000-y truncation (spread up to 3.3 pp in bin 3, so 1000 y is not fully converged for the slowest start) and 1-y step. Not a check of the step error: both old engines use the same 1-y, one-move-per-step discretisation. Also a first answer for row 6 (undisturbed vs observed). |
| `R/17_figures_C.R` (C5) | long-run composition, 1000 y, undisturbed, point, vs observed visits | same method as I8; superseded by I8 |
| `R/25_I13_disturbance_regime.R`, `25_I13b_summary.R` -> `I13_rates.csv`, `I13_equilibrium_disturbance.csv` | recurring regime: Poisson rates per kind (fire, heavy harvest, light harvest, pest) by state at interval start, version S (state only) and SC (state + z-GDD + z-CMI, evaluated at each bin's medians); versions none, S, SC, SC_noharv (fire and pest only), SC_harvonly, SC_lightonly, SC_heavyonly; 1-y microsimulation, point estimates, 1,500 stands per state, 1000 y, composition = mean over years 801-1000; overlap rules of the data build; check none vs I8 within total variation distance 0.004-0.008; distance to observed 0.11-0.20 (S), 0.12-0.21 (SC) vs 0.15-0.25 undisturbed | The best precedent for rows 1-4 regime machinery. Can serve as a check of (a) the new event rates (script stops unless the old S table is reproduced, as Step 2 did with old B), (b) the point-estimate composition of regimes S / SC / noharv / harvonly within Monte Carlo noise, if the new code uses the same rules and the same year order. Differences to Step 4 design: point estimate only, CMI and soil at bin medians, TSD uncapped, events then moves in one year with TSD + 0.5, no draws. |
| `R/25_I13c_tsd_shape.R`, `25_I13d`, `25_I13e_tsd_shape_B.R`, `25_I13f` | I13 re-run with an exponential TSD shape (tau per type or per type x class) | Precedent for R1.9 option C (effect fades to ratio 1). The results plan says the I13 equilibrium shifts change by at most 3 pp under the exponential shape. Compares two shapes, not capped vs uncapped; I did not open the outputs. |
| `R/23_extended_quantities.R` (E6) -> `figures/E/E6_summary.csv` | convergence: total variation distance from the observed first-visit composition to the 1000-y composition, point, undisturbed, z-GDD -1 / 0 / +1; distance at start 0.46 / 0.21 / 0.59; years to distance 0.10: 165 / 66 / 245; to 0.05: 243 / 116 / 357 | Check for row 5 (halving of the starting distance is about 66 y at GDD 0, read from E6: 0.209 -> 0.104; between 50 and 100 y at -1 and +1; my reading of `tvd_50`, `tvd_100`). Same start (observed mix) and distance as option A of R5.1 / R5.2. |
| `R/21_figures_D4_D7.R` (D5) | Shannon entropy of the expected composition over time | not row 4: a different quantity (entropy of the composition, not sum_i pi_i H_i) |
| `R/25_I14_first_passage_temperate.R` | first passage into temperate along z-GDD -2 to +2 (1-y engine, to 200 y) | gradient-engine precedent only |
| `R/25_I7_home_climate.R`, `R/16`, `R/17`, `R/18` | other 1-y propagation sets | not used |

## What the engine must add (for the rows below; nothing is edited now)

| Needed | What exists | Gap |
|---|---|---|
| Recurring events | `proc_scn` takes one disturbance (type, d) given at the start; `proc_tables` precomputes one hazard table per block of draws with TSD = d + t | per-stand state: flags (fire 0/1, pest 0/1, harvest 0/1/2), TSD per type; per step an event draw per stand and type from a rate table (13 states x 4 types); hazard of each exit built per stand and step from flags and TSD (a precomputed table per draw and step no longer fits) |
| TSD reset (and cap, if chosen) | TSD = d + t, never reset | reset of the type's TSD at an event; clearing and replacing rules (R1.8); cap or expiry rule (R1.9) |
| Several types at once | one type per scenario | up to four flags active together, one shared harvest flag with level (the model has `tsd_harv_light` / `tsd_harv_heavy` on one `tsd_harv_y`) |
| Long runs | `proc_tables` stops unless tmax = 50 y; recorders at 10 / 25 / 50 y and every 5 y to 50 y; first-entry times | tables of Weibull increments indexed by time in state up to run length / step; counts of stands per state at snapshot times; completed stays and moves i -> j per state (for m_i and H_i under regimes); no per-stand records that grow with run length |
| 1-y step | `h` argument exists (0.1 default) | tested only at 0.1 and 0.01 y; at 1 y the entry hazard of routes with alpha below 1 is cut (R7.3) |
| Analytic part | `scenario_model(m, zg, zc, zs)`, `share_draws`, `mean_time_draws` run unchanged on a GDD scenario | stationary distribution nu of p (solve nu P = nu per draw), pi, group sums; renormalisation of rows (R1.7); crossing finder, distance and halving functions are analysis code |
| Rate table and its uncertainty | none (old I13 estimated rates inside its script) | event-rate estimation, saved once (R1.2-R1.5) |

## Row 1. Steady state (undisturbed analytic; regimes simulated)

Implied: undisturbed = analytic (design (1)); all 13 states, thermal and tolerance groups; per GDD point and draw.

**R1.1 Which regimes are simulated?** (open; wording of the plan) The Conventions list: observed; no harvest; harvest only; fire and pest only; rates depending on climate. With four disturbance types, "no harvest" and "fire and pest only" are the same regime (harvest rates 0, fire and pest kept; old I13 `SC_noharv`).

| Option | Example | Effect |
|---|---|---|
| A. Same regime, four simulated: observed, fire and pest only, harvest only, rates depending on climate; the variants built on the observed (state-only) rates | harvest only: fire and pest rates set to 0, light and heavy harvest at the observed state rates, constant along GDD | cheapest (4 x 21 runs); variants do not change with climate, so differences along GDD come only from the model |
| B. Same regime; variants built on the climate-dependent rates (as old I13: `SC`, `SC_noharv`, `SC_harvonly`) | harvest-only rate rises with GDD as the fitted slope says (new light harvests sit at z-GDD +0.62, fires at -0.94; Data 0_03) | same cost as A; the variants then carry the climate dependence of the rates, so "observed" is the odd one out |
| C. "No harvest" means no events at all (the undisturbed process, also simulated), "fire and pest only" its own regime | undisturbed simulated on the full gradient | 5 simulated regimes; gives the analytic-vs-simulated check along the whole gradient for free (R7.1) and the undisturbed reference for paired differences |

**R1.2 Event rates: which data, per year, how counted.** (open)

| Option | Example | Effect |
|---|---|---|
| A. New events of the event table (not dropped, start visit = an interval's end visit) per plot-year of interval length, by state at the interval start, four kinds (fire; heavy harvest = stand-origin harvest; light harvest; pest, intensities merged as in the model); as old I13 | old S rates, bin-independent: fir pest 0.0142 per year, sugar_maple light harvest 0.0150, jack_pine fire 0.0064, sugar_maple fire 0.0000 | reproducible against `I13_rates.csv`; counts events outside the flag logic (events superseded in the same interval are in) |
| B. New events as in Data row 0_03 (an event that starts at the end visit and whose flag is active) | 526 / 1,835 / 2,318 / 2,027 intervals with a new fire / pest / light harvest / heavy harvest flag (0_03) | rates consistent with the 0_03 shares; differs from A by the 9 superseded events and the events at visits without a retained interval (135 never appear in any flag; `0_03_event_accounting.csv`) |
| C. Add legacy events (events before the first visit, 5,177 at first visits) with an assumed exposure | | not estimable: the number of years of exposure before the first visit is unknown (legacy TSD partly imputed, 0_03) |

Both A and B count at most one event per type per interval (rule A1 of the data build), which understates the rate where events are frequent (heavy harvest about 0.0065 per year x 10-y interval = 6% per interval; small). Time at risk = interval length (3-39 y, median 11).

**R1.3 Structure of the observed rates over states.** (open)

| Option | Example | Effect |
|---|---|---|
| A. By state at interval start (13 x 4; old S) | pest: fir 0.0142 vs sugar_maple 0.0002; fire: jack_pine 0.0064 vs sugar_maple 0.0000 and other_temperate 0.0000 (no fire seen) | state dependence is part of the regime (fir funnel, harvest of hardwoods); zero cells make fire in temperate states impossible, which is a data gap not a result |
| B. By thermal group at interval start (4 x 4) | one fire rate for all temperate states | fewer zeros; blurs fir vs the other boreal states |
| C. One rate per type for every state | | simplest; removes the part of the regime that depends on where stands are |

Which state is used in the simulation when a stand moves: the current state (old I13 and my reading); the rates were estimated by the state at the interval start.

**R1.4 Uncertainty of the rates.** (open; the draw file holds hazard parameters only)

| Option | Example | Effect |
|---|---|---|
| A. Rates fixed (point), draws vary the hazards only | "given the observed regime" | intervals show model uncertainty only; regime contrasts are cleaner; understates uncertainty of rare-event regimes (fire) |
| B. Rates drawn from the Poisson model's coefficients (normal on the log scale), one set per hazard draw, stored in a second saved file so every step is comparable | fire rate of a state with few events can vary by an order of magnitude | adds the rate uncertainty; needs a new saved draw file and a decision on pairing with the hazard draws (independent) |
| C. Rates by plot bootstrap (as 0_03, 200 replicates) | | 200 replicates against 2,000 draws: needs a mapping; heavier |

**R1.5 "Rates depending on climate": what has to be estimated; is it in scope.** Implied: in scope as a regime (named in the Conventions "Disturbance"); not a plan row and not part of the fitted multistate model, so it is a new event-rate model. (open: its form)

| Option | Example | Effect |
|---|---|---|
| A. As old SC: per kind a Poisson model, log rate = state + z-GDD + z-CMI (offset log interval length); evaluated at the GDD of each grid point with CMI at 0 (Conventions) | 4 models x (13 states + 2 slopes) | one GDD slope per kind shared by all states; CMI slope estimated but then set to 0 |
| B. As A without CMI (GDD only) | 4 models x (13 + 1) | same results at CMI 0 except that the GDD slope is estimated without adjusting for CMI |
| C. Not done: the regime is dropped from Step 4 and the Methods state that rates do not depend on climate | | fewer runs; the regime question "does a warmer climate change the regime" is not answered, while the data show that kinds sit at different climates (fire -0.94, light harvest +0.62 SD) |

Extrapolation: a log-linear slope fitted where fires occur at about -1 SD is carried to +2.5 SD; at that end the fire rate is a pure extrapolation (flag the range where the rate is outside the climate positions of the observed events, or leave it as fitted).

**R1.6 Irreducibility of the chain of modelled routes and what the analytic steady state needs.** Implied answer, not a choice: all 13 states reach all 13 along the 90 kept routes (checked here from `transition_set.csv`; every hazard is exp(eta) > 0 and alpha > 0 in every draw and at every GDD, so the same holds in every draw); regen is the hub (12 exits, 12 entries); jack_pine has one entry (from regen, 160 events) and two exits. So nu is unique. The plan's formula gives pi = nu m / sum(nu m). Step 2 gives p_ij and m_i per draw at any GDD through `scenario_model`. One open point:

**R1.7 Rows of p do not sum to 1 (they sum to 1 - S(T), below 1e-8): renormalise?** (open, small)

| Option | Example | Effect |
|---|---|---|
| A. Renormalise each row, then solve nu P = nu | | error below 1e-8 per row; exact stochastic matrix |
| B. Solve with the rows as they are (sub-stochastic, dominant left eigenvector) | | same to 1e-8; a failing integration limit would show as a deviation |

**R1.8 What an event does to the flags and TSD (and co-occurring types in the same year).** (open)

| Option | Example | Effect |
|---|---|---|
| A. Rules of the data build, as in old I13: fire and heavy harvest (stand-origin) end all older events (their flags go off); pest and light harvest are added; a new event of the same type restarts its TSD; light and heavy harvest share one harvest flag (a new harvest sets the level and restarts the harvest TSD; a light harvest after a heavy one sets level 1); flags carry over moves; same-year order pest, light harvest, fire, heavy harvest | a stand with a light harvest 15 y ago gets a fire: harvest flag off, fire on. In sugar_maple (no fire term on any exit) the fire changes nothing except clearing the harvest effect, so the event lowers the hazards back to undisturbed | consistent with how the covariates of the fit were built; an event without a term can act as a reset |
| B. Every type keeps its own flag, nothing is cleared; same-type event restarts TSD | heavy harvest 30 y ago stays on after a later fire | hazards of up to four types multiply (sum on the log scale); not how the fit's covariates were defined; more extreme exit hazards in frequent-event states |
| C. As A, with at most one event per stand per year (competing: total rate, then type by share) | | no same-year co-occurrence; data: 134 of 6,581 intervals with a new event have two or more types starting together (Data 0_03), so little is lost at a 1-y step |

Implied part: flags carry over moves (Step 3 design (2); data build). The clearing rules are not in an earlier decision; the data build is the only definition the fit rests on.

**R1.9 TSD and flag range in long runs (red flag above).** (open)

| Option | Example | Effect |
|---|---|---|
| A. Uncapped, flags never expire (Step 3 design (2); data build) | fire 500 y ago: log(TSD + 1) = 6.2 | the extrapolated term acts over a third to a half of flagged stand-years; hazard ratios below 1 for stands burned long ago in routes where c < 0 |
| B. TSD held at a cap for the effect, flag stays on: cap = longest observed TSD of the type (fire 174, pest 157, light harvest 81, heavy harvest 165 y), or its 95th percentile (105 / 63 / 46 / 77 y; all flagged) | effect frozen at its value at 81 y for light harvest | no value outside the range; the hazard ratio stays at the cap value forever (not 1) |
| C. Flag expires when TSD passes the cap (ratio 1 afterwards), or an exponential fade (old I13c / I13e, tau 15-160 y) | stand 100 y after a light harvest is undisturbed again | recovery is complete by construction; the exponential form is the Robustness row "TSD shape", not the fitted model |

**R1.10 Rate form over time (does an event change the rate of the next?).** (open)

| Option | Example | Effect |
|---|---|---|
| A. Constant rate per kind and state, independent of history (Poisson; old I13) | heavy harvest can recur 1 y after the last with the same probability | simplest; the data show repeats are not like that for fire and light harvest: median gap 34 y (11 gaps) and 26 y (107), heavy harvest 12 y (55), pest 35 y (4) (`0_03_return_intervals.csv`) |
| B. No event of a kind within x y of the last of the same kind (x set from the observed gaps, e.g. their 5th percentile 8 / 34 / 12.6 / 3 y) | | adds a rule with few gaps behind it (pest: 4) |
| C. Renewal process with an estimated gap distribution | | not estimable with 590 gaps in total and 4 for pest; outside this chapter |

**R1.11 Starting population of the regime runs and flags at the start.** (open)

| Option | Example | Effect |
|---|---|---|
| A. Analytic undisturbed pi at that GDD (per draw), time in state 0, no flags | the run starts near the undisturbed state mix | shortest burn-in for the states; flags and time in state must still build up (fire: mean waiting 1/0.003 = 330 y; cedar 1/0.0002 = 5,000 y, my arithmetic) |
| B. Equal numbers in every state, no flags (old I13: 1,500 per state) | | longer burn-in; same flag build-up |
| C. Observed first-visit mix with the plot flags and TSD | | for rows 5-6 (today's forest); carries imputed legacy TSD (fire 72% dated, pest 33%, 0_03) |

Several starts are also needed for the convergence time (R5.2); the steady state itself does not depend on the start.

**R1.12 Run length, burn-in and how the steady state is read.** (open)

| Option | Example | Effect |
|---|---|---|
| A. 1,000 y per stand, composition from the last 200 y (old I13 kept years 801-1000) | | old I8 spread across starts after 1000 y was up to 0.033 (bin 3, undisturbed): a 1000-y burn-in from a single start leaves up to 3 pp unsettled for the slowest bins; starting at pi (R1.11 A) reduces this |
| B. 2,000-3,000 y, last 500 y | | settles slow states; stays shorter than the run only if m is below the run length (black_spruce 167, sugar_maple 253 at GDD 0; larger at the ends) |
| C. Length set from the convergence curve (row 5): burn-in = a multiple of the convergence time | | adapts to GDD point; length varies by point and regime |

Reading: (a) snapshot at the end, composition = share of stands in each state (independent stands, binomial Monte Carlo error sqrt(p(1-p)/N), at most 0.016 for N = 1,000); (b) time average of each stand over the last W years (less noise per stand, but within-stand autocorrelation of the order of the stay lengths, so fewer effective samples for slow states); (c) several snapshots in the window, spaced by about the mean stay. Saved per draw: composition every 10 y (or 5 y as Step 3) for row 5, plus completed stays and moves i -> j counts per state for rows 3-4.

**R1.13 Stands per draw, number of draws, GDD grid.** (open) Step 3 used 1,000 stands and the 0.25 SD grid from -2.5 to +2.5 (21 points; observed plot GDD z -2.73 to +2.70; `4_00_simulate.R`). Run times at 0.02 s per million stand-steps, 1-y step, 2,001 parameter rows (draws + point), one start population (move steps only):

| Setting | Stand-steps | Time |
|---|---|---|
| 1 GDD point, 1 regime, 1,000 stands, 1,000 y | 2.0 x 10^9 | 40 s |
| 21 points, 4 regimes, 1,000 stands, 1,000 y | 1.7 x 10^11 | 56 min |
| same, 2,000 y | 3.4 x 10^11 | 1.9 h |
| same, 5,000 y | 8.4 x 10^11 | 4.7 h |
| same, 300 stands | | 17 min |
| same, 5,000 stands | | 4.7 h |
| 11 points (0.5 SD) / 41 points (0.125 SD) | | 29 min / 1.8 h |
| 6 regimes (R1.1 B, C or both) | | 1.4 h |
| step 0.5 y (R7.3) | | 1.9 h |
| 500 draws x 4,000 stands | | 56 min |

| Option | Example | Effect |
|---|---|---|
| A. 2,000 draws x 1,000 stands, 21 points, as Step 3 | binomial SE at most 0.016 against an SD over draws of 0.077 in the Step 3 timing cell | intervals about 2% wider than parameter uncertainty (Step 3); comparable draw by draw with rows 1-7 of Step 3 |
| B. 2,000 draws x 300 stands | SE at most 0.029 | cheaper; intervals about 7% wider than parameter uncertainty alone (my arithmetic: sqrt(1 + (0.029 / 0.077)^2)) |
| C. First 500 draws x 4,000 stands | SE at most 0.008 | the first 500 rows of the draw file are the same draws as the others (first n_draw rows), so still paired; fewer draws for the intervals |

The analytic undisturbed steady state is computed for every draw (2,001 rows) at every grid point whatever the option; it was not timed (the Step 2 share and mean-time integrals ran in the VM; where to run it is open: VM, as Steps 1-2, or your computer; results are identical because the draws come from the file).

**R1.14 Long mean times (extrapolation) in pi_i proportional to nu_i m_i.** (open) A state whose mean stay is 10^3-10^5 y takes almost all the steady state mass, and its m_i is the Weibull tail (sugar_maple at GDD 0: point integration limit 6,400 y, 25,600 y in the worst draw). Along the gradient this gets worse at the ends (not computed).

| Option | Example | Effect |
|---|---|---|
| A. Report as computed; mark GDD points where the interval of any state's m_i exceeds a stated length (e.g. 1,000 y) as tail-driven | sugar_maple at the cold end | no values altered; the figure shows where the steady state is a tail property |
| B. Cap each stay at a maximum length (e.g. 1,000 y) | stays truncated: a different process | steady state bounded; no longer the process fitted |
| C. Report group shares only where the result is unchanged under B | | two numbers per point; the difference is the tail effect |

The simulation cannot realise stays longer than its run length, so wherever m_i is of the order of the run length the simulated steady state differs from the analytic one; this is part of the row 7 comparison.

## Row 2. Boreal-temperate boundary and its shift

Implied: groups = boreal and temperate thermal groups, group share = sum over its states per draw; shift = regime boundary minus undisturbed boundary, paired per draw; per regime of row 1; GDD grid and draws as R1.13; reporting as Step 3 R5.5 (curve of the difference along GDD with its interval, boundary where it crosses 0, a zone where the interval includes 0).

**R2.1 What is equal at the boundary.** (open)

| Option | Example | Effect |
|---|---|---|
| A. pi_boreal = pi_temperate (shares of all stands, regen and pioneers in the denominator) | at a GDD where regen holds 20%, boreal 40% and temperate 40% | the plan's wording; the boundary moves when regen or pioneer mass changes, which it does under harvest |
| B. pi_temperate / (pi_boreal + pi_temperate) = 0.5 | | boundary between the two groups only; not affected by regen or pioneer mass |

**R2.2 More than one crossing, or none, in a draw.** (open)

| Option | Example | Effect |
|---|---|---|
| A. First crossing from the cold end; share of draws with a crossing in range reported next to the median over those draws | draw where the difference stays negative to +2.5 SD | intervals conditional on a crossing existing |
| B. Crossing outside the range recorded as "beyond -2.5" / "beyond +2.5" (censored) and kept in the percentiles | | one-sided intervals, honest about the range |
| C. Only the curve; no boundary number where the interval includes 0 for most of the range | | no single value; as the "balance zone" of Step 3 |

**R2.3 Unit and grid of the shift.** (open, small) Shift in SD of GDD (the grid unit), or also in degree-days using `scaling.rds`; crossing located by linear interpolation on the 0.25 SD grid (R1.13; the undisturbed analytic can be evaluated on a finer grid but the shift uses one grid for both). Effect: interpolation error on a steep curve is of the order of a few hundredths of an SD (not measured); unit only changes the reading.

**R2.4 Contrasts.** Implied: each regime minus undisturbed. Open: whether regimes are also contrasted with each other (observed vs harvest only vs fire and pest only). Effect: harvest-only minus fire-and-pest-only separates the two forces (old I13: both harvest kinds boreal-ward, heavy about twice as strongly; point estimates), at no extra simulation.

## Row 3. System turnover, sum_i pi_i m_i

Implied: the plan's formula; undisturbed analytic with m_i of Step 2 row 2 (from entry, reference stand at each GDD); years, log scale on the axis said once.

**R3.1 What m_i is under a regime.** (open)

| Option | Example | Effect |
|---|---|---|
| A. Mean length of completed stays recorded in the simulation (entry to next move) | regime stays in fir shorter than the undisturbed 49 y | the regime's own pace; stays still running at the end of a run are left out, so long stays are under-represented (bias toward short) |
| B. Undisturbed m_i (analytic) weighted by the regime's pi | | turnover change = composition effect only |
| C. Both; the difference is the pace effect of the regime | | decomposition at no extra simulation |

**R3.2 Which number is "turnover".** (open) Weighting by time (pi) gives the mean stay of the state a stand-year sits in; the long-run time between moves of one stand is sum_i nu_i m_i. Example, two states with nu = 0.5, 0.5 and m = 10, 250 y: pi = 0.04, 0.96; sum pi m = 241 y, time between moves 130 y (my arithmetic).

| Option | Example | Effect |
|---|---|---|
| A. The plan's sum_i pi_i m_i | 241 y in the example | follows the plan; larger than the stand-level pace because long stays dominate the time |
| B. Mean time between moves, sum_i nu_i m_i (moves per century as its inverse) | 130 y | the stand-level pace; in a regime counted as moves per stand-year in the simulation |
| C. Both | | two numbers per point |

**R3.3 Decomposition.** (open) Total only, or also the contribution of each thermal group (pi_i m_i summed over the group; additive). Effect: shows whether turnover is driven by pioneers/regen or by slow temperate and boreal states.

## Row 4. System entropy, sum_i pi_i H_i

Implied: plan formula; H_i = entropy of the destination shares p_ij of Step 2 row 5 (raw, natural log, over the kept exits, no renormalisation; K and H / log K as extra columns); old D5 is a different quantity.

**R4.1 H_i under a regime.** (open)

| Option | Example | Effect |
|---|---|---|
| A. From the simulated moves i -> j per state (p_ij of the regime) | fir under pest outbreaks: destinations shift toward regen | the regime's own unpredictability; plug-in entropy is biased low where a state has few moves (slow states) |
| B. Undisturbed H_i weighted by the regime's pi | | composition effect only |
| C. Both | | decomposition |

**R4.2 Few moves in a cell.** (open) For A: leave as is; or a bias correction (Miller-Madow); or mask H_i where the state has fewer than a stated number of moves in the window. Example: sugar_maple, K = 5, mean stay 253 y: in 1,000 stands x 200 y it makes at most about 800 moves per draw (my arithmetic, if every stand sat in sugar_maple; fewer in proportion to its share); black_spruce at the warm end may make far fewer. Effect: without a rule, H_i of slow states is understated.

## Row 5. Convergence time

Implied: time for the distance between P(t) and pi to halve (Conventions); distance to the steady state of the same regime and GDD; the spectral-gap version (log 2 / gap) exists only for a Markov refit, i.e. the Robustness row, not here.

**R5.1 Distance and resolution.** (open)

| Option | Example | Effect |
|---|---|---|
| A. Total variation distance over the 13 states (old E6, I8) | start 0.21, halving about 66 y at GDD 0 (E6) | comparable with old E6; reads as the share of stands in a different state |
| B. Total variation over the four thermal groups | | shorter: moves within a group count as converged |
| C. Hellinger or another distance | | no old comparison |

**R5.2 Start.** Implied: the observed first-visit mix for whole-forest statements and each of the 13 states are the allowed starts (Conventions). (open: which carries the map along GDD)

| Option | Example | Effect |
|---|---|---|
| A. Observed first-visit mix at every GDD point | same network mix at -2.5 and +2.5 SD | measures how far the network's forest is from each local steady state; old E6 did this |
| B. Mix of the plots near that GDD (as row 6 bins) | | the lag of today's forest at its own climate; answers the plan's "how long to get there" for the forest that exists |
| C. Each of the 13 states as start, group medians | | 13 curves per point; start-state dependent (a mature sugar_maple stand vs regen) |

Cost of several starts (R1.13 table): 13 starts x 500 y, 4 regimes, 21 points, 1,000 stands = 6.1 h; undisturbed only 1.5 h; 3 starts x 1,000 y, 4 regimes = 2.8 h. The burn-in of the steady-state run can serve as the convergence curve if its start is one of these (then no extra run).

**R5.3 What "halve" means.** (open)

| Option | Example | Effect |
|---|---|---|
| A. First time the distance falls to half of its value at t = 0 | 0.209 -> 0.104 (E6, GDD 0) | depends on the start; ill-defined if the distance rises first |
| B. Last time the distance is above half (it never comes back) | | robust to wiggles; later than A when noisy |
| C. Half-life from the late slope of log distance (fit window set by you) | | start-free like the Markov half-life; the window is a choice and the curve is not exponential with alpha != 1 |

**R5.4 Noise floor of a simulated distance.** (open) The distance between a simulated composition of N stands and a true composition has a positive floor; for 13 equal shares and N = 1,000 it is about 0.044 (my arithmetic: 0.5 x sum of sqrt(2 p(1-p) / (pi N))), 0.014 at 10,000; smaller where pi is concentrated. Halving needs the distance to fall from d(0) to d(0)/2, e.g. 0.21 to 0.10, so the floor is half of that target for the undisturbed GDD 0 case.

| Option | Example | Effect |
|---|---|---|
| A. Use the simulated distance as is | | halving looks early or the distance never reaches the target where d(0)/2 is near the floor |
| B. Subtract the expected floor (from the multinomial formula) before halving | | unbiased on average; adds a correction that depends on pi |
| C. More stands for the convergence runs (e.g. 10,000) and, for the undisturbed, the deterministic P(t) of the renewal equation (no noise) | | removes the floor; 10 x cost for the simulated part |

**R5.5 Length and time resolution of the curve.** (open) Followed for 500 / 1,000 / 2,000 y; snapshots every 5 or 10 y; where the distance has not halved by the end, the time is reported as "more than the run length" (censored). Slow states (sugar_maple) may do this at some GDD points. Effect: longer runs cost linearly (R1.13: 500 y = half of the 1,000-y rows); snapshot spacing sets the resolution of the halving time.

## Row 6. Steady state vs today's forest

Implied: whole-forest statements use the observed first-visit mix (Conventions); the same distance as R5.1; CMI and soil 0 for pi (Conventions), so site mismatch is part of the distance; all regimes (section title "per regime"); the plan's flow balance formula. First visits are 1970-2016, last visits 1978-2025 (Data 0_01), so "today" means the forest at first visit.

**R6.1 Is the first-visit mix what you mean by today's forest?** (open, small) A. First visit (implied); B. Last visit of each plot (closer to today; 11,286 plots, follow-up median 39 y); C. All visits (end state of every interval, as old I8). Effect: B and C include composition after the plots' own change and harvest; first-visit plots sit at the start of the record.

**R6.2 Comparison along GDD.** (open)

| Option | Example | Effect |
|---|---|---|
| A. Bins of plots by first-visit GDD (quintiles as I8, about 2,257 plots each, or 0.5 SD bins on the grid); pi at the bin's median GDD | I8 bins at -1.50 ... +1.23 | five or more distances; old I8 values (0.15-0.25 undisturbed) as a check |
| B. One network distance: the mean over plots of pi(own GDD) against the observed mix | | a single number per regime; hides where the mismatch is |
| C. Smooth observed share per state along GDD, compared with pi(GDD) at every grid point | | a curve of distance; needs a smoother (a choice) |

**R6.3 Sampling uncertainty of the observed composition.** (open) The observed mix is an estimate: with n = 2,257 plots and 13 equal shares the distance floor is about 0.029 (my arithmetic). A. Draws only (observed fixed); B. plus a plot bootstrap of the observed composition (as Data 0_02, 200 replicates; pairing with the 2,000 draws needs a rule); C. report the floor next to the distance. Effect: without B or C a distance of 0.03-0.05 cannot be told from sampling noise.

**R6.4 Flow balance.** Implied: the plan's formula, sum_i (pi_i / m_i) p_ij = pi_j / m_j; for the analytic pi it is an identity (a code check). (open: its use for today's forest) Replacing pi by the observed composition x gives a residual per state, net inflow minus outflow rate.

| Option | Example | Effect |
|---|---|---|
| A. Residual in share of stands per year, per state | fir: inflow from many states exceeds outflow x_fir / m_fir | direction of drift of today's forest; exact only if the time-in-state distribution is the stationary one (alpha != 1: x_i / m_i is then not the move rate); caveat |
| B. Residual relative to the state's outflow, plus the sum of positive residuals as a single number | | unitless, one number; same caveat |
| C. Also under the regimes, with m_i and p_ij from the simulation (R3.1 A, R4.1 A) | | regime flow balance; depends on the recorded stays |

## Row 7. Analytic vs simulated steady state

Implied: undisturbed; 1-y step accepted only if the simulated steady state equals the analytic one within Monte Carlo error at the checked GDD points, otherwise the whole Step 4 at 0.5 y (design (3)); the plan gives no rule if 0.5 y also fails (to be decided then). The old I13 check (none vs I8, total variation 0.004-0.008) is not this check: both used the same 1-y, one-move-per-step discretisation.

**R7.1 Which GDD points.** (open)

| Option | Example | Effect |
|---|---|---|
| A. -1, 0, +1 SD | the Step 3 reference levels | 2 min at 1,000 y (R1.13: 40 s per point); no information at the ends |
| B. Five points -2, -1, 0, +1, +2 | | 3.3 min at 1,000 y; 10 min at 3,000 y |
| C. All 21 points (the undisturbed process simulated on the whole gradient; same as R1.1 C) | | 14 min at 1,000 y; whole-curve check and the undisturbed reference for paired shifts |

**R7.2 What is compared and the pass rule.** (open) Compared per draw, per state: analytic pi_i (exact) against simulated shares (Monte Carlo SE at most 0.016 per state and draw at N = 1,000, so a single draw cannot reveal a bias below about 0.05). Decided 24 Nov: max |z| < 4. Changed 25 Nov (Lukas): max |mean bias of pi| < 0.5 percentage points over the 273 cells (z reported only; the z test flags any bias at 2,000 draws); set after seeing the results.

| Option | Example | Effect |
|---|---|---|
| A. Per cell |z| limit (as the engine checks: |z| > 5 fails) over draws x states x points | | catches gross errors only; many cells, noisy |
| B. Mean over the 2,000 draws of (simulated - analytic) per state and point against its Monte Carlo SE (about 0.016 / sqrt(2,000) = 0.0004, my arithmetic) | a 1-y step bias of 0.3 pp per state would show | detects small systematic step error; needs the run long enough for slow states (below) |
| C. Total variation distance per draw against its noise floor (R5.4) | | one number per draw; floor needs correcting |

Also compared in B: m_i (completed stays) and p_ij from the simulation against Step 2 values, so that a step error in the stay length shows separately from the composition. Group shares compared too.

**R7.3 Draws with a small alpha; what if the check fails.** (open) In a few draws alpha is 0.03-0.09 (4 of 2,000 in Step 2 row 3): the hazard behaves like 1/u at entry, which a 1-y step cuts hardest (which routes these are was not checked). A. Include all draws, report the few worst separately; B. exclude them from the pass rule only. If the check fails: whole Step 4 at 0.5 y (implied; cost x 2); or only the failing points and regimes (mixes steps across the gradient, a choice); or drop the failing draws (breaks pairing). Effect: A is the stricter test.

**R7.4 Run length of the check.** (open, depends on R1.12) The analytic pi is the infinite-time limit, so the simulated undisturbed run must be long enough for the slowest states (black_spruce 167 y, sugar_maple 253 y mean stay at GDD 0, 25,600 y integration limit in the worst draw). If the run is shorter than the stays, the difference is run length, not step. Options: the same run as row 1 (R1.12) or a longer run at the checked points only (3,000 y at 5 points = 10 min). Effect: a pass at a short run proves little for the slow states.

**R7.5 Other checks of the analytic part (no simulation).** (open) A. Identities only: sum pi = 1, nu P = nu, flow balance (row 6 formula holds for pi), pi >= 0. B. A plus a two-state toy with a closed form and the old I8 at its five bin medians (point; expected differences from 1000-y truncation and 1-y step, see the table above). C. B plus the deterministic renewal-equation limit at one GDD point (engine check 4 extended to long times; heavy). Effect: B and C test the code, not the step.

## Summary of what is open

| Row | Open IDs |
|---|---|
| 1 | R1.1 regimes; R1.2-R1.5 event rates (data, structure, uncertainty, climate dependence); R1.7 renormalisation; R1.8 flag rules; R1.9 TSD range (red flag); R1.10 rate form; R1.11 start; R1.12 length and reading; R1.13 stands, draws, grid, where the analytic part runs; R1.14 long mean times |
| 2 | R2.1-R2.4 |
| 3 | R3.1-R3.3 |
| 4 | R4.1-R4.2 |
| 5 | R5.1-R5.5 |
| 6 | R6.1-R6.4 |
| 7 | R7.1-R7.5 |
