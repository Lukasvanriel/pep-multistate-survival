# Step 3 (several changes, the process): choices to settle before coding

Prepared 20 Nov 2026. **Resolved 22 Nov: all choices are decided; the decisions are in the plan (Step 3 design and the Step 3 rows). The plan wins where this file differs.** Section folder `4_process` (brief §6): scripts `R/analysis/4_01_*.R` to `4_07_*.R`, outputs `data-output/final/analysis/4_process/`.

**Read:** the brief; the plan (Conventions, Step 2 rows 1-8 as decided, Step 3, Step 4); the log (all Step 2 entries; from Data/Step 1 only the disturbance regime, choice of clock, rows 6a, 6b, 8, 9); `R/analysis/engine.R` in full; `R/00_groups.R`; `R/covariate_spec.R` by grep (TSD lines only).
**Not opened, so not verified:** `plot_info.rds`, `visit_intervals.rds` (plot weights, observed GDD range, observed time in state at first visit are unchecked).

**How to read.** *Open* = needs your answer. *Implied* = an earlier decision already fixes it (named, not asked again). IDs are R<row>.<n>; shared choices arise in row 1 and rows 2-7 refer back to them.

## Red flag

- **Row 2 plan wording is internally inconsistent.** The plan says the disturbance comes "at the start (or after the mean time in state)". The Conventions ("Disturbance") say a disturbance switched on part-way is NOT implemented because it varies both clocks at once, and disturbance results are not taken beyond 50 y. Mean time in state (Step 2 row 2, point) is above 50 y for 9 of 13 states (black_spruce 167, sugar_maple 253, cedar 92, yellow_birch 79, other_pioneer 65, jack_pine 58, trembling_aspen 56, red_maple 51, white_birch 51) and only regen 37, white_spruce 48, other_temperate 48, fir 49 are below. "After the mean time" therefore puts the event outside the 10/25/50 y window for most states. See R2.2.

## Caveats carried into every row (not red flags)

- **Caveat (finding, brief §5):** returns to the previous state occur about twice as often as predicted (806 observed vs 403 predicted, Step 1 row 9). Step 3 uses the semi-Markov property over several moves, so this matters most for returns (row 6), pathways (row 4) and "recovery/reorganisation" (row 2: upper bounds for reorganisation, brief §5).
- **Caveat (finding):** the model predicts 13-16% fewer changes than observed (1.22 in disturbed intervals, 1.02 undisturbed); over several moves, move counts and passage probabilities are likely understated.
- **Caveat (kept exits only):** the process leaves only by the 90 modelled transitions; unmodelled exits are 4.2% of observed exits overall, cedar 28%, white_spruce 21%, other_pioneer 18% (Step 2 row 5).
- **Caveat (range):** TSD = d + elapsed time reaches beyond the record; the log(TSD + 1) term is extrapolated (Step 1 row 6b; Step 2 rows 6c, 7, 8).
- **Required sentence (brief §5):** the class-B caveat sentence goes into the log where undisturbed scenarios are first reported (row 1).

## 0. Already settled (not asked again)

| Topic | Implied answer | From |
|---|---|---|
| Horizons | 10, 25, 50 y from the start; no 100 y; steady state and convergence belong to Step 4 | Conventions "Horizons" |
| Uncertainty | 2,000 joint draws from Rubin's T (incl. between-imputation), alpha <= 0 redrawn; point = pooled estimate (draw row 1); central value = median over draws; interval = 2.5-97.5 percentiles over draws | Conventions "Uncertainty"; Step 2 rows 1-8 |
| Within-step split | leavers = S(start of step) x (1 - exp(-dH)), split across exits in proportion to dH_j (exact Weibull increments); never survival at the midpoint; S + sum CIF = 1 (here: occupancy sums to 1) checked in every draw | brief §6 |
| Starting states | each of the 13 states, as a scenario stand from entry (time in state 0), undisturbed, GDD/CMI/soil 0 = reference | Conventions "Starting state", "Real plots vs scenario stand", "Step 2 design" |
| Real plots | only for statements about today's forest (whether Step 3 has any: R1.1) | Conventions "Real plots vs scenario stand" |
| Climate | GDD -1 / 0 / +1 SD for comparisons; full gradient where we look for where something changes (row 5, Step 4); CMI and soil 0, their +-1 SD is a Robustness check; GDD constant over the process (warming over time is "Later") | Conventions "Climate", "CMI, soil"; plan "Later" |
| Disturbance in the process | one event of one type at a time, already happened (terms on, TSD running); recurring regimes are Step 4; exits without a term for the disturbance keep their undisturbed rate; no new disturbance during rows 1, 3-7 | Conventions "Disturbance"; Step 4 row 1 |
| Clock: time in state | resets to 0 at every move (the model is fitted per transition with clock reset; each stay from entry) | log "Choice of clock"; Step 2 design |
| Clock: time since disturbance | keeps running through moves: the next stay starts with TSD = TSD at the move (reading of the d = 10/25/40 rationale "a regen period that followed a harvest"). A stand arriving at absolute time tau after an event at 0 starts its stay with d = tau (`stay_curve(d = tau)` is that stay's kernel). TSD is not capped (A8) | Conventions "Disturbance"; `covariate_spec.R` |
| Groups | state, thermal group, shade-tolerance group from `R/00_groups.R` only; type of move NOT used in Step 3; group of start states = median over the group's states per draw; destination groups = sum over the group's states per draw, then summarised; other_temperate has no tolerance group or score | Conventions "Resolution"; brief §5; Step 2 rows 3-5 |
| Effects between scenarios | paired differences per draw, percentage points (probabilities), same draws in both scenarios | Step 2 rows 6, 8 |
| Interpretation | properties of the fitted process, not forecasts; kept exits only | Conventions "Extrapolation"; Step 2 rows 1-5 |

## Row 1. Composition at 10/25/50 y (occupancy P_ij(t))

**R1.1 Does Step 3 contain a statement about today's forest, and which rows?** (open)

| Option | Example | Effect on results |
|---|---|---|
| A. None; all rows from the 13 scenario stands; today's forest only in Step 4 ("steady state vs today's forest") | row 1 = 13 x 13 occupancy tables per scenario | pure mechanism; no answer to "what does today's forest look like in 50 y" |
| B. Row 1 (and optionally 7) also for the observed mix: weights w_i = share of plots in state i at first visit applied to the 13 scenario-stand results, P_mix(t) = sum_i w_i P_i(t) | needs the first-visit mix from `plot_info.rds` (not read) | today's mix responding as a reference stand; ignores each plot's own climate, soil and disturbance |
| C. Real plots: each plot simulated from its own state and covariates (R1.2, R1.3) | 11,286 plots in the record (row 0_01) x 2,000 draws | closest to today's forest; carries partly imputed legacy TSD and plot-level climate; costs far more than A or B |

B and C can both be run; their difference shows what site/climate/disturbance heterogeneity does.

**R1.2 If C: which covariates does a real plot keep over the process?** (open)

| Option | Example | Effect |
|---|---|---|
| A. Own z-GDD/CMI/soil at first visit, constant; disturbance flags off | a plot at GDD +1.3 SD uses +1.3 for all 50 y | comparable with the undisturbed scenarios; ignores that 73-89% of flags are legacy disturbance |
| B. A plus the plot's flags with TSD at first visit, advancing | legacy share of flags: fire 89%, pest 73%, light 73%, heavy 74% (row 0_03); dated TSD share of legacy flags: fire 72%, pest 33%, light 27%, heavy 58% | includes today's disturbance legacy; inherits imputed TSD |
| C. Own climate only for GDD; CMI and soil at 0 | as the Conventions' reference | isolates the GDD position; drops plot-level site differences |

**R1.3 Time in state at the start of a real plot** (scenario stand: implied 0, Step 2 design). (open, only if C)

| Option | Example | Effect |
|---|---|---|
| A. 0 for every plot | all stands "just arrived" | understates change for old stands: a stand 40 y in yellow_birch has S(50) 8.7 pp lower than at 0, in regen 20.6 pp lower (row 6b) |
| B. Observed/imputed time in state at first visit, one imputation | pre-history is imputed (log "Choice of clock", P1); row 9 used imputation 1 only | uses the memory (alpha) the plot has; imputation noise ignored |
| C. Per imputation (30), pooled across draws | each draw takes one imputation | carries pre-history uncertainty; costs a mapping of draws to imputations |

**R1.4 Which Step 2 scenario families are repeated in Step 3, per row?** (open; implied entries marked)

| Family | Content | Implied? |
|---|---|---|
| F0 reference | undisturbed, GDD/CMI/soil 0 | implied, all rows |
| F1 GDD -1 / +1 SD | | implied as the comparison levels (Conventions "Climate"); which rows get it is open |
| F2 GDD gradient | grid in R5.4 | implied for row 5 and Step 4 |
| F3 CMI, soil -1 / +1 SD as drivers | 4 scenarios as Step 2 row 6a | open (Conventions put +-1 SD of CMI/soil in Robustness for GDD conclusions; whether Step 3 repeats them as drivers is not stated) |
| F4 memory (start at a = 10/25/40 y in state) | only meaningful for real plots (R1.3) | open |
| F5 disturbance (4 types, d = 0/10/25/40) | | row 2 only is implied; for rows 3, 4, 6, 7 open |

Options: A = F0 + F1 in rows 1, 3, 4, 6, 7, F5 in row 2, F2 in row 5 (39 runs per draw for 13 starts x 3 GDD levels, plus row 2 and 5). B = A + F3 in row 1 (+4 scenarios, 91 runs per draw). C = A + F5 in rows 3, 4, 6, 7 (e.g. first passage into temperate after heavy harvest at d = 0). Effect: A answers the climate question; B adds the site comparison; C asks how disturbance changes passage, pathways and move counts.

**R1.5 Method: what "simulation" means** (open). The plan says the process "is computed by simulation"; brief §6 describes the exact step split for "simulations of Steps 3-4", which is a cohort (fractional) rule, while "number of simulated stands" is an individual-stand idea.

| Option | Example | Effect |
|---|---|---|
| A. Individual stands, step h: each stand leaves with probability 1 - exp(-dH), destination drawn with probability dH_j / sum dH; carries its own two clocks and path | regen start: leaves by 25 y with probability 0.32 (S(25) = 0.68) | Monte Carlo noise; paths available for rows 3, 4, 6, 7 from one run; any target set, pair or count is free |
| B. Individual stands, event-driven (no steps): draw the next move time by inverting the cumulative hazard | exact for undisturbed (closed form per exit); with TSD needs numerical inversion | no step error; harder with TSD; same noise as A |
| C. Cohort: propagate the mass over (state, time-in-state bins) deterministically, exact split per step | 13 states x 500 bins (0.1 y over 50 y) = 6,500 cells | no Monte Carlo noise; bins smear time in state (alpha < 1 has the largest hazard at 0); each absorbing target (row 3), pair (row 4) and count (row 6) needs its own run or extra accumulators |

**R1.6 Time step and moves per step** (open; only if A or C).

| Option | Example | Effect |
|---|---|---|
| A. 0.1 y as Step 2, at most one move per stand per step | alpha 0.03-0.09 in 4 of 2,000 draws (row 3): hazard ~ 1/u at entry | simplest; undercounts moves where a stand leaves again within a step (row 6, returns) |
| B. 0.1 y, a stand may move again inside the same step | repeated sub-steps until no further move | closer to continuous time; slower in draws with alpha near 0 |
| C. Finer step (0.05 or 0.01 y) for everything | Step 2 6c: 0.1 vs 0.01 y moved S(50) by up to 0.005 in the worst draw, pooled point 2e-5 | smaller step error; 2-10x cost |

The entry singularity repeats at every move, so the step error of Step 2 is incurred once per move. A refinement check at a finer step (as 6c) is the established way to size it.

**R1.7 Draws and stands per draw** (open; only if A or B in R1.5).

| Option | Example | Effect |
|---|---|---|
| A. 2,000 draws x 1,000 stands | Monte Carlo SD for a probability near 0.24 (regen S(50)) = 0.0135; Step 2 interval half-width about 0.055 (SD about 0.028) | interval about 11% wider than the parameter interval alone; 26 million paths per scenario for 13 starts |
| B. 2,000 draws x 10,000 stands | SD 0.0043 | interval about 1% wider; 10x cost |
| C. fewer draws (say 500) x 4,000 | | fewer paired draws than Step 2; draws no longer identical to Step 2 for the first-stay check |

The point estimate (draw row 1) is a simulation at the pooled parameters: same N as the draws, or larger (open, small).

**R1.8 Random numbers across scenarios** (open; only if A or B in R1.5).

| Option | Example | Effect |
|---|---|---|
| A. Common random numbers: the same uniforms per draw and stand in every scenario | paired differences like Step 2 | scenario effects have little Monte Carlo noise |
| B. Independent runs per scenario | fir, light harvest d = 0: Step 2 effect -2.7 pp; with N = 1,000 the noise of a difference of two runs is about 2.2 pp (single SD 1.6 pp at S(50) 0.43) | effects of that size cannot be separated from noise |

**R1.9 Tolerance groups and other_temperate in the composition** (open; the rest of the resolution is implied, section 0).

| Option | Example | Effect |
|---|---|---|
| A. other_temperate shown as its own column, so tolerance composition sums to 1 | sugar_maple sends 0.30 of its exits to other_temperate (row 4) | sums to 1; the extra column is not a tolerance group |
| B. left out; the remainder is "no tolerance group" | | tolerance composition below 1 by the mass in other_temperate |
| C. reported only by thermal group (tolerance in row 7 only) | | no gap, but no tolerance composition in row 1 |

## Row 2. Composition after a disturbance event

Implied (section 0): all 13 starts, including states with no term for the disturbance (fire: 7 of 13 origins unchanged in the first stay, pest: 4; the disturbance reaches them only through later states, e.g. yellow_birch under fire acts after a move to fir, p = 0.39); four disturbance types, one at a time; reference = the undisturbed stand from the same start, paired per draw; TSD keeps running after moves.

**R2.2 When does the event happen, and from when are 10/25/50 y counted?** (open; red flag)

| Option | Example | Effect |
|---|---|---|
| A. At the start (t = 0, d = 0), horizons from the start | black_spruce, heavy harvest, d = 0: first-stay S(50) 55.1 pp lower (row 6c) | Step 2 d = 0 scenario carried over many moves; time in state 0 and TSD 0 together, no new clock combination |
| B. After the state's mean time in state (plan wording) | regen 37 y; black_spruce 167 y; sugar_maple 253 y | both clocks are non-zero at the event (the case the Conventions leave out); for 9 of 13 states the event falls beyond 50 y |
| C. At a fixed time for all states (say 10 or 25 y), whatever state the stand is in then | disturbance hits the state the stand has reached by then | needs both clocks and a decision on horizon counting: from the event (10/25/50 y after) or from the start (50 y from start = 40 y after a 10-y event) |

**R2.3 Initial time since disturbance** (open): d = 0 only (event), or d = 0/10/25/40 as Step 2.

| Option | Example | Effect |
|---|---|---|
| A. d = 0 | fresh event | resistance and recovery of a fresh event |
| B. d = 0/10/25/40 | legacy TSD median: fire 64 y, pest 31, light harvest 22, heavy harvest 31 (row 0_03); new events 5-6 y | resembles most real disturbed plots (73-89% of flags are legacy); TSD up to 90 y is beyond the record |

**R2.4 What resistance, recovery and reorganisation are as numbers** (open).

| Option | Example | Effect |
|---|---|---|
| A. Occupancy only (row 1 tables): resistance = P_ii(t); reorganisation = occupancy of states/groups other than i; recovery = occupancy back at the undisturbed composition; each as disturbed minus undisturbed, pp | heavy harvest from sugar_maple: P_ii(50) below the undisturbed value | no path memory needed; recovery and "never left" not separable |
| B. Path-based split of P_ii(t): never left (resistance) vs left and back (recovery); in a state other than i (reorganisation) | | needs path memory; "back" is the quantity the model under-predicts by about 2x (caveat): recovery lower bound, reorganisation upper bound |
| C. One distance (e.g. 0.5 x sum_j abs(P_dist - P_undist)) per start and horizon, plus A | | one number per start; hides the direction |

## Row 3. First passage into a group

Implied: targets are the thermal groups (boreal, pioneer, temperate, regen) and tolerance groups (intolerant, intermediate, tolerant); the target is absorbing (stand followed until its first entry); horizons 10/25/50 y; start groups = median over the group's states per draw; a passage into other_temperate is not a passage into any tolerance group. Single-state targets belong to row 4.

**R3.1 Start already in the target group** (open).

| Option | Example | Effect |
|---|---|---|
| A. not defined (blank, as Step 2 "-") | yellow_birch into temperate | only starts outside the group; cleanest reading of "is temperate reached" |
| B. passage time 0, F = 1 | | trivial; breaks group medians |
| C. first re-entry after having left the group | yellow_birch -> fir -> red_maple | a resilience measure, a different question |

**R3.2 What is reported for "whether and when"** (open; F(10/25/50), the probability of having entered by t, is implied).

| Option | Example | Effect |
|---|---|---|
| A. F(t) only | regen into boreal: first move alone gives at least 0.50 by 50 y (CIF black_spruce 0.35 + fir 0.15, row 3) | no timing |
| B. A + median time among stands that entered within 50 y, with the share entering next to it | | a median over all stands exists only where F(50) >= 0.5; B conditions on entering |
| C. A + restricted mean time within 50 y (stands not entering count 50) | | one number everywhere; mixes "late" and "never" |

**R3.3 Scenarios:** as R1.4 (open).

## Row 4. Pathway probabilities

Implied: horizons 10/25/50 y; start groups as row 3; paths come from the same simulation (R1.5).

**R4.1 Definition of "through k before reaching j"** (open).

| Option | Example | Effect |
|---|---|---|
| A. Joint: probability that k is visited before the first entry into j and j is entered by t | | mixes how often j is reached with how |
| B. Conditional on reaching j by t: A divided by F_j(t) | | isolates the route; unstable where F_j(t) is small |
| C. Route shares: the stands entering j split by the sequence of states/groups before j | black_spruce sends 0.67 of its first exits to regen (row 4) | full routes; many sparse cells |

**R4.2 Which k and j** (open).

| Option | Example | Effect |
|---|---|---|
| A. j = temperate group; k in {regen, pioneer group, boreal group} (the plan's example) | from white_spruce: first exits fir 0.58, regen 0.16, white_birch 0.13 | answers the plan's question; small table |
| B. all 13 x 13 pairs (k, j) per start, at 3 horizons | 169 pairs x 13 starts = 2,197 cells per horizon | complete; large, mostly sparse |
| C. computed generally, pairs chosen when writing (as Step 2 design) | | same compute as B; no extra decision now |

**R4.3 Is the start state (or its group) allowed as k?** (open, small): A no, k must differ from the start state; B yes after a return (a cycle counts as passing through the start).

**R4.4 Scenarios:** as R1.4.

## Row 5. Balance point along GDD

Implied: the horizons 10/25/50 y, balance reported at each (the steady-state version is Step 4's boundary); undisturbed reference (shift under disturbance is Step 4 row 2); CMI and soil 0; GDD constant over the process.

**R5.1 Which pair(s) A-B** (open): A boreal-temperate (Brice's front, as Step 4 row 2); B all three non-regen thermal pairs (boreal-pioneer, pioneer-temperate, boreal-temperate); C also tolerance pairs (intolerant-tolerant). Effect: A one balance point per horizon; B three; C adds a second grouping with its other_temperate gap.

**R5.2 How the start states of a group combine** (open).

| Option | Example | Effect |
|---|---|---|
| A. Median over the group's states per draw (Step 2 group rule): F_A->B(z) = median over i in A of F_i->B(z) | boreal has 4 states (median = mean of the middle two), temperate 5 | a median of probabilities, not the probability for a mixed stand; consistent with Steps 1-2 |
| B. Mixture: equal weights, or first-visit mix within the group (today's forest, R1.1) | black_spruce mean time 167 y, fir 49 y: weights shift F strongly | a probability for a mixed stand; the weights are a choice |
| C. Balance point per start-state pair | 4 x 5 pairs for boreal-temperate | no group rule; 20 points per horizon |

From Step 2 row 4: sugar_maple's first exits go 0.88 to temperate states (yellow_birch 0.47, other_temperate 0.30, red_maple 0.11), so reaching boreal needs several moves; that is why A -> B needs the process.

**R5.3 What "equal" means** (open): A F_A->B(t) = F_B->A(t) (plan wording); B equal median time to passage (needs R3.2 B). A is a probability at a horizon; B can differ because it conditions on passage.

**R5.4 GDD range and grid** (open).

| Option | Example | Effect |
|---|---|---|
| A. Observed range of plot GDD z | value from `plot_info.rds` (not read) | no extrapolation in GDD |
| B. Fixed -2 to +2 SD, step 0.25 (17 points) | Step 2 used -1/+1 whether or not observed for a state's own plots | extrapolation at the ends; each point is a full set of runs |
| C. A for undisturbed; where disturbed stands exist for row 2 | GDD -1 SD lies outside the disturbed stands' range (row 7b: light harvest 68 of 68 routes) | only matters if row 5 includes disturbance |

**R5.5 No crossing, several crossings, draws that do not cross** (open).

| Option | Example | Effect |
|---|---|---|
| A. Report the share of draws with a crossing in range, interval among those draws | e.g. 1,200 of 2,000 draws cross | interval conditional on crossing, narrower than the real uncertainty |
| B. Censor at the grid ends ("beyond range") | | all draws used; balance partly undefined |
| C. Report the curve F_A->B(z) - F_B->A(z) with its interval; read the sign | | no balance number; answers where the sign changes |

## Row 6. Number of moves, returns

Implied: every change of the 13-state classification counts as a move (kept exits only); no split by type of move (Resolution); mean/probabilities at 10/25/50 y; return = first passage back to the start state (plan), so only the first return is counted; start groups as row 3.

**R6.1 Summary of the number of moves** (open).

| Option | Example | Effect |
|---|---|---|
| A. Expected number E[N(t)] (plan) | P(at least one move by 50 y) = 1 - S(50): regen 0.76, black_spruce 0.19, sugar_maple 0.17 | one number; dominated by the first move for slow states |
| B. A + P(N >= 1), P(N >= 2) | | separates "moves at all" from "moves repeatedly" |
| C. B + moves per decade | | comparable across horizons |

**R6.2 Returns split** (open).

| Option | Example | Effect |
|---|---|---|
| A. First return to the start state, any cycle length (plan) | A -> B -> C -> A and A -> B -> A both count | simplest |
| B. A plus immediate return (to the previous state) shown apart from longer cycles | observed 806 vs predicted 403 returns, Step 1 row 9 | isolates the part where the model is known to be off by about 2x |

**R6.3 Return time:** P(return by 10/25/50 y) is implied; a time summary as R3.2 (open).

**R6.4 Scenarios:** as R1.4. Step choice R1.6 matters most here (moves missed inside a step).

## Row 7. Tolerance shift of moves

Implied: scores = `TOL_SCORE` (Niinemets & Valladares 2006; other_pioneer 1.18, plot-weighted), fixed constants (intervals reflect model draws only; caveat); other_temperate and regen have no score (brief §5); start groups as in section 0.

**R7.1 Jumps involving regen or other_temperate** (open; caveat).

| Option | Example | Effect |
|---|---|---|
| A. Exclude them; report per start the share of expected jumps excluded | black_spruce -> regen is 0.67 of black_spruce's exits (row 4); sugar_maple -> other_temperate 0.30 | shift of scored jumps only; the disturbance route is missing |
| B. Net shift across an excursion: A -> regen -> B counts score(B) - score(A) once | black_spruce (4.08) -> regen -> white_birch (1.54): -2.54 | includes the regen route; needs path memory; ends in an unscored state need a rule |
| C. Composition-based: mean score of the occupancy over scored states at t, minus the start score | black_spruce -> fir (5.01): +0.93 | no counts needed; ignores mass in unscored states |

**R7.2 Quantity** (open). If every state were scored, the sum of (score_to - score_from) over a path's jumps equals score(end) - score(start), so the expected jump-sum and the occupancy-based change are the same number. They differ only through unscored states. The jump-sum adds a route decomposition (which moves carry the shift).

| Option | Effect |
|---|---|
| A. Jump-sum per start (plan): sum over i -> j of E[N_ij(t)] x (s_j - s_i), with the route table | needs expected jumps per route from the simulation |
| B. Occupancy-based change only | no route table |
| C. A, plus shift per move = A / E[N(t)] | direction per move, comparable across states |

**R7.3 Scenarios:** as R1.4; GDD -1/+1 is the central contrast for "which way does succession run under climate".

## Shared engine (R/analysis/engine.R, to be grown; commit it before editing, brief §6)

| Need | Exists? | To add |
|---|---|---|
| Draws, exits per origin, groups, tables of point/median/interval, group medians per draw | yes: `load_model`, `EX`, `tab_state`, `tab_dest` (draws x 13 and draws x 13 x 13 arrays), `group_defs`, `scenario_model` | use as is; new quantity types (occupancy by start x end, passage per group) fit the same array shapes |
| One stay with exits competing, TSD offset d, exact per-exit CIF split | yes: `stay_curve(d, cif)` | reuse as the first-stay check and (undisturbed) for the renewal-equation check |
| Process simulator: stands (or cohort) over several moves; time in state resets at a move; TSD keeps running from the event; hazard at (state, time in state, TSD) per exit; scenario covariates | no | new; `pred_end` is not usable (at most two moves per interval, covariates fixed per interval, end state only) |
| Exact step split (R1.5, brief §6) for the chosen method | only in `stay_curve` (first stay) | extend to every step of the process |
| Path records: occupancy at 10/25/50, visited set, first entry per target group, jumps per route, first return, time to each | no | new outputs of the simulator (rows 1, 3, 4, 6, 7 from one run if individual stands) |
| Draw loop: seed 20261118, reproducible streams per draw, common random numbers (R1.8), parallel, resumable cache outside the project (shell limit 180 s per call; background processes are killed) | partly: `share_draws` pattern (cache, budget, mclapply) | adapt per (scenario, start, draw chunk) |
| Real-plot start (R1.1 C): plot covariates, flags, TSD, time in state | no | only if C; needs `plot_info.rds` / `visit_intervals.rds` |
| Checks: (1) first stay of the process equals Step 2 (regen S(50) 0.24, CIF to black_spruce 0.35) within Monte Carlo error; (2) occupancy sums to 1 in every draw; (3) alpha = 1: occupancy equals the matrix exponential of the Markov generator; (4) undisturbed: renewal equation on the 0.1 y grid from `stay_curve` CIFs vs simulation; (5) step refinement as 6c; (6) a two-state toy with a closed form | no | to write with the engine |

## Coverage check (plan Step 3 rows against this file)

| Plan row | Section | Choices |
|---|---|---|
| Composition at 10/25/50 y | Row 1 | R1.1-R1.9 (shared choices included) |
| Composition after a disturbance event | Row 2 | R2.2-R2.4, implied block |
| First passage into a group | Row 3 | R3.1-R3.3, implied block |
| Pathway probabilities | Row 4 | R4.1-R4.4, implied block |
| Balance point along GDD | Row 5 | R5.1-R5.5, implied block |
| Number of moves, returns | Row 6 | R6.1-R6.4, implied block |
| Tolerance shift of moves | Row 7 | R7.1-R7.3, implied block |

Requested topics: starting states R1.1-R1.3 and section 0; two clocks section 0; disturbance during the process section 0 and R2.2; drivers and scenarios R1.4; simulation method, stands, step, uncertainty R1.5-R1.8; outcomes, horizons, grouping section 0, R1.9 and per-row blocks; engine last section.
