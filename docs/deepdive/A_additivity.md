# Thread A — Additivity: deep-dive findings

Status: exploratory deep-dive in progress, hazard scale only. Outcome-scale
reconciliation (one-stay, composition, pathway) not yet started in this
deep-dive — see Section 4. Nothing here is final manuscript text; it is a
verified record of what has been tested and found, for `results_A.md` to
draw on later.

All numbers below were re-pulled directly from the saved CSVs / re-run
scripts on 25 Nov 2026 (not quoted from memory). Script source and save
location are given for every result so each number can be reproduced.

---

## 1. Headline result: additivity holds for the large majority of the system

This is the primary finding and should not be read as a preamble to the
exceptions below — it is the main claim ("timing, not synergy").

**Hazard scale** (`2_07a_interaction_by_transition.csv`, 177 routes):
- Pooled overall: ratio 0.946 [0.80, 1.12], p = 0.52 — indistinguishable from 1.
- 151/177 routes (85%) show no flagged deviation.
- Type means: fire 1.13 [0.83, 1.55] p=0.43 (null); pest 1.21 p=0.12 (null);
  heavy harvest 1.07 p=0.56 (null on average, see heterogeneity below);
  **light harvest 0.74 [0.60, 0.92] p=0.006 — the one type with a real
  overall signal.**
- The four type means jointly differ from 0 (p=1e-4) and from each other
  (p=4e-5; I²=0.54) — heterogeneity is established, not homogeneity.

**One-stay (2.8, read from `chapter2_analysis_log.md`, pre-existing result,
not re-run in this deep-dive):** fire, pest, and light harvest are null
across all 13 states. Only heavy harvest at GDD −1 SD excludes 0 everywhere,
concentrated in regen/fir.

**Composition (3.2, `4_02_gddx_by_state.csv`, pre-existing, not re-run):**
5014/5408 cells (93%) null at 50y. By type: heavy harvest 12.5%, light 6.9%,
pest 6.7%, fire 3.1%.

**Pathway (3.3, `4_04_gddx_by_state.csv`, pre-existing, not re-run):**
1590/1728 joint cells (92%) null. By type: heavy harvest 17%, light 8%,
pest 5%, fire 2%. Share measure: 33/1068 reportable cells only (3%).

**Cross-scale tension, unresolved (see Section 4):** the hazard-scale
exception is **light harvest**; the outcome-scale exception is **heavy
harvest**. These are not the same disturbance type and this has not been
reconciled.

---

## 2. Established exceptions (robust findings, hazard scale)

### 2.1 regen_exit × harvest (both harvest types), fire/pest null

**Source:** `R/deepdive/A_04_regenexit_by_type.R` →
`data-output/final/analysis/deepdive/A/A_04_regenexit_by_type.csv`

| Disturbance type | k | ratio | 95% CI | p |
|---|---|---|---|---|
| fire | 4 | 0.923 | [0.618, 1.378] | 0.684 |
| heavy harvest | 11 | **0.474** | [0.343, 0.656] | 6.9e-05 |
| light harvest | 11 | **0.359** | [0.252, 0.512] | 2.9e-06 |
| pest | 4 | 0.911 | [0.612, 1.355] | 0.632 |

Type-differ test (regen_exit only), confirmed independently in
`A_06_type_by_movetype.R`: QM=14.90, df=3, **p<0.0001**.

**Robustness checks, all passed:**
- *Not a thin-data artifact* (`A_05_thin_undist.R`): pooled ratio stable
  regardless of n_undist threshold — all routes k=22: 0.431 [0.311,0.596]
  p<0.0001; dropping n_undist<3, k=18: 0.450 [0.310,0.654] p=0.0003;
  dropping n_undist<5, k=16: 0.445 [0.294,0.673] p=0.0008. By type at the
  strictest threshold (n_undist≥5): heavy 0.503 [0.306,0.828] p=0.014 (k=8);
  light 0.323 [0.238,0.438] p=0.0001 (k=8).
- *Not restricted to harvest-dependent (class B) routes*
  (`A_03_class_check.R` → `A_03_class_within_regen_exit.csv`): class A
  (well-identified, k≈?) ratio 0.605 [0.418,0.877] p=0.0098; class B ratio
  0.384 [0.221,0.667] p=0.0014. Both significant on their own; **no formal
  difference test between the two classes was run/saved** — do not claim
  they are statistically indistinguishable, only that the effect is present
  in both.
- *Specific to regen_exit, not a general move-type pattern*
  (`A_06_type_by_movetype.R`): `to_regen` is entirely null across all four
  disturbance types (fire 0.76 p=0.30; heavy 1.14 p=0.43; light 1.01
  p=0.96; pest 0.77 p=0.26). `between` shows only light harvest significant
  (0.746 [0.610,0.913] p=0.0048) — this partial "echo" in `between` was
  tested further and retracted (Section 3).

### 2.2 fir → temperate destinations, light harvest specifically

**Source:** `R/deepdive/A_12_fir_dest_group.R` (destination split, not yet
saved to CSV), `A_13_fir_temp_loo.R` (leave-one-out, not yet saved to CSV).
Builds on `A_08_boreal_origin.R` and `A_09_fir_vs_other_boreal_origin.R`.

Fir-origin routes split into `fir→temperate` (sugar_maple, red_maple,
white_birch, yellow_birch, trembling_aspen, other_temperate) vs
`fir→boreal/regen` (black_spruce, white_spruce, cedar, regen):

| Disturbance | fir→boreal/regen | fir→temperate | difference test |
|---|---|---|---|
| light harvest | 0.916 [0.543,1.543] p=0.707 (k=4) | **0.384 [0.266,0.557] p=0.0003 (k=6)** | **QM=9.79, p=0.014** |
| heavy harvest | 0.711 [0.557,0.909] p=0.013 (k=4) | 0.803 [0.589,1.096] p=0.143 (k=6) | QM=0.50, p=0.500 |

**This pattern is light-harvest-specific** — under heavy harvest it does not
replicate (if anything inverts which group is significant).

**Leave-one-out on the 6 fir→temperate/light-harvest routes**
(`A_13_fir_temp_loo.R`): pooled 0.389, p=0.0036. Dropping any single route
leaves the estimate at 0.34–0.44, p=0.003–0.016 throughout — no single
route drives this; all 6 individual ratios (0.24–0.73) sit below 1.

**Context — is this fir-specific or general boreal-origin?**
`A_09_fir_vs_other_boreal_origin.R`: pooled across all move/disturbance
types, fir_origin 0.800 [0.669,0.958] p=0.0164 (k=31) vs
other_boreal_origin 1.008 [0.783,1.297] p=0.952 (k=24); difference test
QM=2.217, p=0.1424 (not significant — fir is not formally distinguishable
from other_boreal_origin by this test). Applying the same temperate-vs-
boreal/regen destination split to other_boreal_origin
(`A_14_otherboreal_destgrp.R`, console only, not saved): under light
harvest, to_temperate 0.755 p=0.647 (k=2) vs to_boreal/regen 0.936 p=0.838
(k=6) — **not significant, but k=2 for the temperate group is too thin to
call this a real test either way.** Current honest status: the
destination-specific pattern is confirmed for fir; whether it is fir-unique
or a general-but-underpowered boreal-origin pattern is not resolved.

### 2.3 regen→jack_pine: a tentative, uncorrected reversal — weaker than stated earlier today

**Source:** `2_07a_interaction_by_transition.csv` (re-checked directly).

| Disturbance | ratio | 95% CI | flagged (raw) | BH-significant |
|---|---|---|---|---|
| fire | 1.98 | [1.04, 3.78] | yes | no |
| heavy harvest | 2.09 | [0.99, 4.39] | **no — CI includes 1** | no |
| light harvest | 0.88 | [0.32, 2.40] | no | no |

**Correction to earlier framing in this conversation:** this was described
multiple times today as "jack_pine's reversal under fire and heavy harvest,"
confirmed and robustness-checked. That overstates it. Only the fire estimate
excludes 1, and it does not survive BH correction; the heavy-harvest CI does
not exclude 1 at all and was never flagged. The honest statement: regen→
jack_pine shows a consistent positive-direction point estimate (~2×) under
both fire and heavy harvest — opposite in sign from the regen_exit×harvest
story generally — but this is a weak, largely uncorrected signal, not a
confirmed finding on the same footing as 2.1/2.2. Worth keeping in the
discussion as a noted oddity, not as an established result.

Not explained by thinness (`A_05_thin_undist.R` raw table: n_undist=9,
n_harv0=91 for this route — not among the thin routes). Cannot be tested
against the fir-style destination split: jack_pine has only two
destinations in the entire interaction dataset (black_spruce, regen) —
zero jack_pine→temperate routes exist, so the comparison is structurally
unavailable (`A_15_jackpine_dest.R`).

### 2.4 Why additive rates produce non-additive outcomes (key conceptual finding)

This is the mechanistic reconciliation for the whole thread, confirmed directly
via a targeted gamma=0 test, not just inferred by analogy to the one-stay result.

**Test:** `R/deepdive/A_17_gamma0_blackspruce_fire.R`. Targets the strongest of
black_spruce's pathway-scale (3.3) interaction-flagged cells (`4_04_gddx_by_state.csv`:
start=black_spruce, route=regen, target=temperate, type=fire, gdd=+1, d=0, h=50,
point=11.4pp). Replicates the original Step-3 interaction calculation directly
from `proc_run`/`reduce_process` (small-scale: 50 draws, 1000 stands) — the point
estimate reproduces the original table exactly (11.40 vs. 11.4), confirming the
replication is correct — then reruns the disturbed/GDD=+1 scenario with the
GDD x fire coefficient forced to 0 (`gam=0` in `proc_scn`).

| | point | median | 95% CI |
|---|---|---|---|
| gamma=1 (fitted) | 11.40 | 11.55 | [4.32, 20.25] |
| gamma=0 (GDDxfire term zeroed) | 9.50 | 11.30 | [7.32, 16.39] |

**83% of the interaction survives with the rate-level GDD x disturbance
coefficient set to zero.** Since fire's coefficient is genuinely null at the
hazard scale (Section 1), this confirms there is no real hidden gamma driving
this — the apparent pathway-level "interaction" is overwhelmingly a
mathematical consequence of chaining two non-linear, purely-additive-at-the-
rate-scale transitions (black_spruce->regen->temperate) and integrating over
50 years, not a genuine fire x climate rate interaction. This generalizes the
mechanism already established for the one-stay scale (regen at GDD+1, where
gamma=0 reproduced the result exactly, i.e. 100%) to a two-step pathway (here,
83% — this cell has a small genuine gamma contribution, ~17%, that the
one-stay case did not).

**Why this happens, mechanically:** survival/exit probability is a non-linear
transform of the hazard (`1 - exp(-integral of hazard)`, and for competing
exits, each exit's *share* of total hazard). Non-linear functions of
additively-combined inputs do not preserve additivity of those inputs. A
pathway compounds this twice: the joint probability of completing two chained
steps is approximately the *product* of two already-non-linear quantities,
each nudged by GDD and disturbance. A product of two things that respond
linearly/additively to a covariate is, overall, quadratic in that covariate —
curvature (an apparent "interaction") emerges purely from multiplying, even
with zero true interaction in either step. (Analogy: two biased coins whose
bias each shifts by a fixed additive amount with some covariate — the
probability of both landing heads is the product of the two biases, and the
product of two linear functions is quadratic. Neither coin "interacts" with
the covariate; the chaining does the work.)

**Ecological/manuscript framing:** at the level of a single transition
(does this stand change state this year, given current climate and recent
disturbance), climate and disturbance act independently — a real, substantive
mechanistic claim, and evidence against disturbance accelerating the climate
response at the moment-to-moment level. But succession toward a new biome
state is a multi-decade chain of such transitions, not a single event.
Compounding small additive nudges across that chain is sufficient, on its
own, to produce outcome-level amplification that looks like climate x
disturbance synergy when measured at the 50-year end state (occupancy,
pathway probability) — exactly the scale at which prior studies (Brice et al.
2019 GEB, 2020 GCB) measured amplification. **This reconciles rather than
contradicts the earlier literature:** a more parsimonious explanation for
outcome-level amplification than a true ecological synergy mechanism.
Lukas's assessment (25 Nov): this reconciliation is a genuinely novel point,
possibly worth framing as a standalone contribution rather than a secondary
note.

**Follow-on hypothesis, not yet tested:** this mechanism may also resolve the
Section 1 cross-scale tension (light harvest dominates the hazard-scale
interaction; heavy harvest dominates outcome-scale interaction) more simply
than the TSD-shape route tested in 2.5 (null). If heavy harvest simply has a
larger main-effect disturbance impact on hazards (independent of any GDD
interaction), chaining any sizable main effect through multiple steps over 50
years would produce outcome-level amplification regardless of which
disturbance type has the larger *interaction* coefficient at the rate scale.
Untested — would need comparing harv_light vs harv_heavy main-effect
(non-interaction) hazard ratios for the regen_exit/fir routes.

### 2.5 TSD-shape hypothesis for the cross-scale tension — tested, not confirmed

**Source:** `R/deepdive/A_16_tsd_shape_regenexit.R` (not saved to CSV).

Lukas's hypothesis: heavy harvest dominates outcome-scale interaction despite
a weaker hazard-scale interaction coefficient because its hazard elevation
persists/builds over time-since-disturbance (TSD) differently than light
harvest's, compounding more over the 50y integration window.

Per-route raw comparison (11 regen_exit routes) suggested support (6 of 11
routes showed heavy harvest's TSD coefficient clearly higher than light's),
but the **formal pooled test does not confirm it**: difference (heavy TSD
coef - light TSD coef) = 0.192 [-0.145, 0.528], p=0.234. Leave-one-out shows
it is not robust either — 3 of 11 routes (jack_pine, white_birch,
yellow_birch) run in the opposite direction as strongly as the others support
it; dropping the single largest supporting route (black_spruce) nearly halves
the pooled estimate. **Not a general regen_exit phenomenon.** Given this
overlaps with Thread B's planned scope (TSD/baseline dynamics) and the result
is null, deeper investigation deferred to Thread B rather than pursued here.

## 2.6 Systematic γ=0 decomposition across all 13 start states (2 Dec) —
no single mechanism; main-effect-size hypothesis refuted

Two follow-ons from 2.4 were tested at full scale, per Lukas's explicit
instruction not to generalize from the 5 hand-picked cells tested on 26 Nov
("I think we need all").

**Main-effect-size hypothesis (open item 2) — REFUTED.** Tested whether
heavy harvest simply has a bigger main (non-interaction) disturbance hazard
effect than light harvest for regen_exit and fir->temperate routes, which
would explain heavy's outcome-scale dominance independent of any interaction
mechanism. Pooled main hazard ratios (`2_06b_hr_by_transition.csv`, tau=1,
i.e. at the moment of disturbance, no TSD decay; `fit_meta`):

| route set | light harvest | heavy harvest |
|---|---|---|
| regen_exit (k=12) | 2.741 [1.204, 6.242], p=0.0208 | 1.080 [0.433, 2.691], p=0.8565 |
| fir->temperate (k=5) | 7.377 [1.693, 32.143], p=0.0196 | 1.873 [0.516, 6.795], p=0.2478 |

**Light harvest's main hazard effect is larger and significant; heavy
harvest's is smaller and null, for both route sets.** This is the opposite
of what the hypothesis needs. Main-effect size does not explain why heavy
harvest dominates the outcome-scale interaction despite a weaker (and, per
2.5, non-TSD-shape-driven) rate-scale interaction coefficient. The cause of
heavy harvest's outcome-scale dominance remains unexplained by either
candidate tested so far (TSD shape, 2.5; main effect size, here).

**Systematic γ=0 decomposition (open item 3) — no single mechanism.** Full
run: `4_00_simulate_gamma0.R` (32 `disturbance_gdd` scenarios, gam=0, same
seed/draws/stands as the real run) + `A_20_gddx_gamma0_comparison.R`
(real-vs-gamma0 interaction, all 13 starts, composition + pathway).
Flagged as "real" (not noise): \|median interaction\| / mc_bound_median >= 3
(the threshold already used informally for black_spruce/fire in 2.4).

Composition (occupancy), 1,037 / 16,224 cells flagged:

| pattern | % of flagged cells | meaning |
|---|---|---|
| shrinks toward 0 | 59.7% | real coefficient damps the chaining effect, same sign |
| sign reverses | 23.0% | chaining-only (γ=0) answer has the WRONG SIGN |
| amplifies | 17.3% | real coefficient adds to chaining, same sign, larger |

Pathway (joint probability, reportable cells only), 139 / 5,184 flagged:
48.2% shrink, 29.5% amplify, 22.3% reverse — an even more mixed picture.

By disturbance type, flagged-cell counts (composition): harv_heavy 447,
harv_light 331, pest 183, fire 76 — heavy harvest produces by far the most
flagged real interaction cells at the outcome scale, consistent with its
known outcome-scale dominance (1, cross-scale tension), despite the weaker/
null rate-scale coefficient. Where cells shrink (not reverse), the median
fraction of the real effect that survives under γ=0 (i.e. chaining's own
share) varies by type: harv_heavy 77% (composition) / 90% (pathway) — mostly
chaining; harv_light 54% (composition) / 7% (pathway) — mostly the real
coefficient, chaining contributes almost nothing; fire 64%/95%; pest 65%/97%.

**What this means:** there is no single governing rule. Lukas's two proposed
readings — "if interaction exists it carries over; if none exists, chaining
can still carry over" and its qualified form "...unless counteracting forces
exist in the chain" — both predicted a dominant single pattern. The full
census instead shows all three patterns (shrink/reverse/amplify) occurring
at double-digit-percent frequency in every disturbance type. The clean
black_spruce/fire story from 2.4 (83% chaining artifact) is a real,
individual finding but **not representative of the general pattern** — most
flagged cells partially overlap (shrink), nearly a quarter flip sign
entirely, and roughly a sixth are amplified beyond the real interaction
coefficient's own contribution. A chaining-only (γ=0) calculation cannot be
used as a stand-in for the fitted interaction at any individual cell without
checking that cell specifically; it is informative only as a population-
level statement (chaining is a real, non-negligible contributor to a sizeable
minority-to-near-majority of outcome-scale interactions, varying by
disturbance type) — not as a mechanism that explains or predicts any given
cell's direction or magnitude.

---

---

## 3. Ruled out / retracted during this deep-dive

Keep these out of the manuscript story; noted here so they are not
rediscovered and re-reported later.

- **"Fir/regen species grouping explains the raw flagged-route pattern."**
  Original observation: flagged rate 19.7% in fir/regen routes vs 5.0%
  elsewhere. Initial (flawed) reasoning compared raw \|log(mult)\| medians
  and concluded no true effect-size difference — this comparison is invalid
  because raw \|estimate\| is inflated by noise when SE is large,
  independent of any true difference. Formal precision-weighted test
  (`A_01_fir_regen_meta.R`): QM=1.99, df=1, **p=0.160 — no significant
  difference**. Superseded by the move-type finding (2.1), which is the
  real explanation for where the signal concentrates.
- **"Between-states, light-harvest echo" of the regen_exit story.**
  `A_06` found `between`+light-harvest significant jointly (0.746, p=0.0048)
  but `A_07_jackpine_and_between_echo.R` (`A_07_between_light_loo.csv`)
  found it collapses to non-significance when fit standalone rather than
  pooled within the full `between` model (p rises to ~0.08–0.14 across all
  leave-one-out variants). Model-specification-dependent — not robust.
- **"Entering fir strengthens the interaction."** Impression from a small,
  manually sorted sub-list of between-states routes. Fully tested on the
  complete 177-route dataset (`A_10_to_fir.R`): pooled, neither/from_fir/
  to_fir all null (ratios 0.92/0.80/1.08, p=0.43/0.37/0.56; omnibus
  QM=0.98, p=0.38). By type, nothing reaches significance anywhere (closest:
  from_fir under light harvest, 0.52, p=0.10, k=10). Does not generalize;
  the earlier impression was a small-slice artifact.

---

## 4. Open — closed out, 2 Dec (Thread A closing)

1. ~~GDD−1 extrapolation (original Q5)~~ — **resolved, 25 Nov.** The
   "40/67 heavy-harvest routes extrapolated" figure averages across all 13
   start states. Broken down (`2_07b_hr_by_transition.csv`, z=-1, heavy
   harvest): all 11 regen_exit routes and all 13 fir-origin routes are
   WITHIN the observed GDD range; the extrapolation problem sits entirely
   in the reverse direction (X->regen, X->fir, 17 routes, all outside
   range). Since regen's and fir's one-stay outcomes depend only on their
   own exits, and those are the two dominant interaction states (Stage 1:
   regen 26/32 scenarios, fir 17/32), the headline GDD-1 heavy-harvest
   result is NOT built on extrapolation. Only the two secondary states
   (other_temperate 10/32, red_maple 8/32) rely on extrapolated ground,
   because their exits go toward regen/fir. Decision (Lukas, 25 Nov): not a
   cornerstone caveat — flag narrowly on the other_temperate/red_maple
   lines specifically, not on the headline regen/fir result.
2. ~~Main-effect-size hypothesis for the cross-scale tension~~ —
   **resolved (refuted), 2 Dec, see 2.6.** Light harvest's main hazard
   effect is larger and significant; heavy harvest's is smaller and null,
   for both regen_exit and fir->temperate. Does not explain heavy harvest's
   outcome-scale dominance; the cause remains open (neither TSD shape, 2.5,
   nor main effect size, here, explains it).
3. ~~Mechanism generality beyond the one tested cell~~ — **resolved, 2 Dec,
   see 2.6.** Systematic check, all 13 starts, both composition and
   pathway scale: no single mechanism. All three patterns (shrink toward 0,
   sign-reverses, amplifies) occur at double-digit-percent frequency in
   every disturbance type; the black_spruce/fire 83%-chaining result (2.4)
   is real but not representative.
4. ~~Repo state~~ — **resolved, 2 Dec.** The `chapter2_analysis_plan.md` /
   `chapter2_analysis_log.md` edits (Step 4 row-7 pass-rule change, 25 Nov)
   are now committed as their own commit (`afe9844`, "Step 4 row 7: pass
   rule changed to max |bias of pi| < 0.5 pp (Lukas, 25 Nov; set after
   seeing the results)"), separate from Thread A. `git status` on both
   files is clean. This is a Step 4 matter, not Thread A's.
5. **Carried forward to Thread B (2 Dec): what explains heavy harvest's
   outcome-scale dominance?** Still unexplained — not just untested. Both
   candidates checked in Thread A are ruled out: TSD shape (2.5, null, not
   robust) and main-effect size (2.6, refuted — light harvest's main hazard
   effect is the larger one). Lukas's candidate hypothesis for Thread B
   (2 Dec): disturbance-effect **duration**, not magnitude — heavy harvest's
   hazard-ratio legacy barely fades (HR 1.80 at 1 y, 1.62 at 50 y per
   `2_06b_hr_by_transition.csv` decay curves) while light harvest's collapses
   fast (4.79 to 1.32), so heavy harvest's effect summed/integrated over the
   50-y window may be larger despite its smaller instantaneous main effect.
   Thread B will test this (TSD decay is Thread B's planned scope). Not a
   blocker for the Thread A manuscript text — stated as an open mechanism
   question there, not resolved.

**Resolved during this deep-dive:**
- Cross-scale tension (previously item 1): not reconciled via TSD-shape
  (tested, null — 2.5), but the broader question "why does an outcome-scale
  interaction exist at all despite null/weak rate-scale coefficients" is now
  understood mechanistically (2.4) — the chaining-of-additive-effects
  explanation. The specific question of which disturbance type dominates
  remains open as item 2 above, now a narrower, better-specified question.
- Black_spruce's pathway-only prominence (previously item 2): resolved for
  harv_heavy/harv_light (inherited from the regen_exit mechanism via
  black_spruce's dominant regen-routed pathway, 25/26 of its flagged cells
  go through regen); pest found negligible (effect sizes only 2-4x the MC
  noise bound); fire confirmed real (3-10x the MC bound) and now explained
  by the gamma=0 test in 2.4 as chaining artifact, not a true fire x climate
  interaction.
- Mechanism generality at the one-stay scale (previously item 3, partially):
  confirmed to generalize to the pathway scale for the one cell tested (2.4).
  Full generality: now resolved systematically (2.6, 2 Dec) — no single
  mechanism; all three patterns occur at meaningful frequency.
- Main-effect-size hypothesis (2 Dec, 2.6): refuted — light harvest, not
  heavy, has the larger main hazard effect; does not explain heavy's
  outcome-scale dominance.
- Repo state (2 Dec): committed (`afe9844`), a Step 4 matter, unrelated to
  Thread A.
- Heavy harvest's outcome-scale dominance (item 5): not resolved — carried
  forward to Thread B as a duration-vs-magnitude hypothesis (Lukas, 2 Dec).

---

## 5. Provenance — script → output

| Script | Saved output | Console-only? |
|---|---|---|
| A_01_fir_regen_meta.R | A_01_fir_regen_meta.csv, A_01_fir_regen_meta_summary.csv | no |
| A_02_other_splits.R | A_02_other_splits_summary.csv, A_02_other_splits_group_means.csv | no |
| A_03_class_check.R | A_03_class_all_routes.csv, A_03_class_within_regen_exit.csv | no |
| A_04_regenexit_by_type.R | A_04_regenexit_by_type.csv, A_04_regenexit_routes_raw.csv | no |
| A_05_thin_undist.R | — | **yes** (numbers reproduced above from fresh rerun, 25 Nov) |
| A_06_type_by_movetype.R | — | **yes** (reproduced above) |
| A_07_jackpine_and_between_echo.R | A_07_between_light_loo.csv | no |
| A_08_boreal_origin.R | — | **yes** (reproduced above) |
| A_09_fir_vs_other_boreal_origin.R | — | **yes** (numbers above from in-conversation rerun) |
| A_10_to_fir.R | — | **yes** (reproduced above) |
| A_12_fir_dest_group.R | — | **yes** (numbers above from in-conversation run) |
| A_13_fir_temp_loo.R | — | **yes** (numbers above) |
| A_14_otherboreal_destgrp.R | — | **yes** (numbers above) |
| A_15_jackpine_dest.R | — | n/a (no model, confirms zero temperate routes for jack_pine) |

| A_16_tsd_shape_regenexit.R | — | **yes** (numbers above, formal test) |
| A_17_gamma0_blackspruce_fire.R | — | **yes** (numbers above; small-scale test, 50 draws/1000 stands, one cell) |
| A_18_gamma0_regen_fir_heavyharv.R | — | **yes** (numbers above, 2 more hand-picked cells) |
| A_19_gamma0_more_chains.R | — | **yes** (numbers above, 3 more hand-picked cells) |
| R/deepdive/4_00_simulate_gamma0.R | `data-output/final/analysis/deepdive/A/sim/sim_disturbance_gdd_gamma0_*.rds` (32 files) + manifest | no (full scale, 2000 draws x 1000 stands x 13 starts, run by Lukas 26 Nov; moved from `R/analysis/` + `4_process/sim/` to `R/deepdive/` + `deepdive/A/sim/`, 2 Dec, Thread A closing) |
| R/deepdive/A_20_gddx_gamma0_comparison.R | `data-output/final/analysis/deepdive/A/{4_02,4_04}_gddx_by_state_gamma0.csv`, `A_20_gammacomparison_{composition,pathway}.csv` | no (moved from `4_process/`, 2 Dec; rerun from new location, numbers identical) |
| R/deepdive/A_21_main_effect_size.R | — (reads `2_06b_hr_by_transition.csv` only) | n/a (read-only hypothesis test; numbers above) |
| R/deepdive/A_22_gamma0_flagged_cells.R | `data-output/final/analysis/deepdive/A/A_22_flagged_{composition,pathway}.csv` | no (moved from `4_process/`, 2 Dec; rerun from new location, numbers identical) |

All console-only numbers above have now been verified against fresh script
output or source CSVs as of 2 Dec 2026 — nothing in this document rests
solely on conversation memory.
