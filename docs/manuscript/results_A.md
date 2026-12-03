---
title: "Thread A -- Additivity: does climate interact with disturbance?"
status: "draft, 2 Dec 2026 -- for Lukas's review; not yet checked against results_storylines.md or results_register.md"
---

## Results

Across the hazard scale, where each state-to-state transition rate is
estimated directly, GDD and disturbance acted close to additively for most
of the system: pooled across 177 fitted GDD x disturbance interaction terms,
the overall ratio was indistinguishable from one (0.95, 95% CI [0.80, 1.12],
p = 0.52), and 85% of routes (151/177) showed no individually flagged
deviation. Disaggregated by disturbance type, three of the four showed no
overall interaction (fire 1.13 [0.83, 1.55]; pest 1.21 [0.95, 1.54]; heavy
harvest 1.07 [0.86, 1.32]; all p > 0.1); light harvest was the exception,
with a significant overall attenuation of the GDD effect under disturbance
(0.74 [0.60, 0.92], p = 0.006). The four type means differed from zero
jointly (p < 0.0001) and from each other (p < 0.0001, I-squared = 0.54), so
this is genuine heterogeneity rather than overall homogeneity obscured by
averaging.

The interaction concentrated almost entirely in exits from the regeneration
state and in fir, under both disturbance types that showed any signal.
Pooling all regen-origin routes, both harvest types showed a substantial
attenuation of the climate effect (heavy harvest: ratio 0.47, [0.34, 0.66],
p < 0.0001, k = 11; light harvest: 0.36, [0.25, 0.51], p < 0.0001, k = 11),
while fire and pest were null (both p > 0.6, k = 4). This regen-specific
pattern was robust to the inclusion threshold used for undisturbed events
and present in both well- and poorly-identified (class A and B) transitions,
though no formal test of difference between those classes was performed.
The same attenuation, specific to light harvest, recurred for fir
transitions into temperate-group destinations (0.38, [0.27, 0.56],
p < 0.001, k = 6) but not for fir transitions into boreal/regen destinations
(0.92, [0.54, 1.54], p = 0.71, k = 4; difference test p = 0.014); under
heavy harvest neither fir destination group showed a significant
interaction. Leave-one-out analysis confirmed no single route drove the
fir -> temperate result.

At the outcome scale -- stand composition and pathway probabilities after
several simulated transitions over 50 years -- interactions were likewise
concentrated in a minority of cells (7-8% of composition cells, 8% of
pathway cells flagged), but the disturbance type responsible for most of
this outcome-scale signal was heavy harvest, not light harvest (heavy
harvest: 12.5% of composition cells and 17% of pathway cells flagged,
versus light harvest's 6.9% and 8%). This is the opposite ranking from the
hazard scale, where light harvest was the one type with a significant
rate-level interaction and heavy harvest's was null on average. We tested
two candidate explanations for this cross-scale reversal. First, that the
two disturbance types' time-since-disturbance decay shapes differ enough to
explain it: a formal pooled test across the 11 regen-exit routes found no
significant difference (pooled 0.19, 95% CI [-0.15, 0.53], p = 0.23), and
the result was not robust to leave-one-out (3 of 11 routes ran in the
opposite direction). Second, that heavy harvest simply has a larger main
(non-interaction) disturbance effect on the relevant hazards than light
harvest: pooled main hazard ratios at the onset of disturbance showed the
reverse -- light harvest's main effect was larger and statistically
significant for both regen-exit routes (2.74, [1.20, 6.24], p = 0.021) and
fir -> temperate routes (7.38, [1.69, 32.14], p = 0.020), while heavy
harvest's was smaller and non-significant for both (regen-exit: 1.08,
[0.43, 2.69], p = 0.86; fir -> temperate: 1.87, [0.52, 6.80], p = 0.25).
Neither candidate explains why heavy harvest dominates the outcome-scale
interaction; the cause remains open (carried to the time-since-disturbance
analysis).

Mechanistically, part of the outcome-scale interaction arises without any
true rate-level interaction coefficient at all. Probabilities of reaching a
destination after several transitions are a non-linear function of the
underlying hazards (because of competing exits at each step), so chaining
several additively-combined hazard effects across moves can itself generate
curvature that looks like an interaction at the outcome scale. We confirmed
this directly, rather than by analogy, with a targeted test: for the
single largest pathway-scale interaction cell (black spruce stands under
fire at GDD +1 SD, the route through the regeneration state before
temperate species, at 50 years), re-simulating the identical scenario with
the fitted GDD x fire rate coefficient forced to zero reproduced 83% of the
original interaction's magnitude (gamma = 0: 9.50 percentage points, 95% CI
[7.32, 16.39]; fitted, gamma = 1: 11.40 pp, [4.32, 20.25]) -- most of this
particular outcome-scale effect is a consequence of chaining additive rate
effects, not a genuine climate x disturbance interaction in the rates
themselves.

This decomposition does not generalize to a single rule, however. Extending
the same gamma = 0 test systematically to every flagged cell across all 13
start states (1,037 composition cells and 139 pathway cells identified as a
real effect rather than noise, i.e. a posterior median at least three times
its Monte Carlo bound) showed three distinct patterns occurring at
meaningful frequency in every disturbance type: the chaining-only
(gamma = 0) version of the interaction most often fell toward zero relative
to the fitted value (60% of flagged composition cells, 48% of pathway
cells) -- consistent with the fitted rate coefficient damping rather than
creating the outcome-scale effect -- but a substantial minority showed the
opposite sign entirely (23% composition, 30% pathway) or an amplified
effect beyond the fitted coefficient's own contribution (17% composition,
22% pathway). The chaining mechanism is therefore a real, non-negligible
population-level contributor to outcome-scale interaction, but it cannot be
used to predict the direction or magnitude of interaction at any individual
cell.

## Methods addendum

**Gamma = 0 decomposition.** For a given scenario (start state, disturbance
type, time since disturbance, GDD level), the fitted multistate simulation
(`proc_run` / `reduce_process`, Step 3) includes a GDD x disturbance rate
term, gamma, multiplying the GDD covariate in the relevant exit hazards
(`proc_scn`'s `gam` argument). Re-running the identical scenario and
random-number stream with gamma fixed at 0 -- holding every other fitted
parameter and the simulation's common random numbers unchanged -- isolates
the outcome-scale effect attributable purely to the fitted rate-level GDD x
disturbance coefficient from the residual effect of chaining
additively-combined, non-linear (competing-exits) hazard-to-probability
transforms across several simulated transitions. The difference between the
gamma = 1 (fitted) and gamma = 0 outcome-scale interaction estimates is
therefore interpretable as the contribution of the rate-level interaction
coefficient itself; what remains under gamma = 0 is attributable to
chaining alone. This was first validated on a single flagged cell by
reproducing the fitted interaction's point estimate exactly from a
from-scratch small-scale replication, then applied systematically to all
`disturbance_gdd` scenarios (32 scenarios: 4 disturbance types x 4
time-since-disturbance values x GDD +-1 SD) at full scale (2,000 posterior
draws, 1,000 simulated stands, all 13 start states). Cells were classified
as a real (non-noise) effect when the fitted interaction's posterior median
exceeded three times its Monte Carlo (binomial) bound; the gamma = 0 and
gamma = 1 interaction estimates for each such cell were then compared on
the posterior median and classified by whether the gamma = 0 version shrank
toward zero, reversed sign, or exceeded the fitted value in magnitude.

**Meta-regressions.** Pooled estimates across routes (e.g. "regen-exit",
"fir -> temperate") were obtained with multivariate random-effects
meta-regression (`metafor::rma.mv`, REML, t-tests), with crossed random
intercepts for origin state, destination state, and the individual route,
and an additional observation-level random intercept where a route
contributed more than one estimate (e.g. one per disturbance type) to
avoid treating correlated estimates as independent replicates. This follows
the same approach used for the cross-transition hazard-scale pooling
elsewhere in the analysis (Step 2 row 5). Inputs were each route's log
hazard ratio (or log interaction ratio) and its estimated sampling
variance from the corresponding fitted model; pooled ratios and 95% CIs are
reported on the original (exponentiated) scale.
