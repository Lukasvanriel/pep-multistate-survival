---
title: "Chapter 2 -- results storylines (Stage 2 of the results synthesis)"
date: "24 November 2026"
---

# Agreed frame (Lukas, 24 Nov)

- **Thesis: succession at the boreal-temperate ecotone is governed by timing, not by a climate-disturbance synergy.** Climate and disturbance act largely independently on transition rates; what decides outcomes is *when*: time in state (memory) and time since disturbance (fading legacies). Mechanism: **disturbance sets when, climate sets what** (the regeneration window). Consequence: where the front settles under recurring regimes whose legacies fade.
- Target: Global Change Biology. Framing: the ecotone, reported at group level (thermal, shade tolerance), with the 13 states beneath and split out where a group hides members that respond differently. Justification for 13 states: fit detailed, group later (not the reverse); between-route heterogeneity is large and only partly organised by groups (Step 1 row 5).
- Comparison: Brice et al. (2020, GCB; Markov, 4 states, same network) in the discussion; no Markov refit of our own. Space-for-time: written for carefully, as in Brice et al. (2020); within-plot warming (+0.178 SD per decade, D5) is small against the spatial gradient (+-2.5 SD).
- Red flags benched by Lukas (24 Nov): kept below only as a short robustness note per thread, to guide wording.
- Sources: every number is a log Result line or a CSV value (row codes as in `docs/results_register.md`; "CSV only" = no log Result line yet).

# Findings added to the storyline (Lukas, 24 Nov: show all three)

1. Severity sets legacy duration: light harvest and pest fade within decades, heavy harvest does not fade at group level (Thread B; 1.6b, 2.6c, 3.2).
2. Additivity holds over several moves: interaction in 7% of start x destination cells at 50 y, mostly regen and heavy harvest (Thread A; 3.2, CSV only).
3. The 50-y balance point (+0.49 SD) lies warmer than the long-run boundary (+0.19 SD): the front is still moving (Thread D; 3.5, 4.2, CSV only).

# Thread A -- Interaction: do climate and disturbance amplify each other?

**Ecological question.** Does disturbance change how stands respond to climate (synergy, as assumed when disturbance is said to "amplify" climate responses), or do the two act independently? Brice et al. (2020) assumed additivity (main effects only) and did not test it.

| Scale | Result | Row | Role |
|---|---|---|---|
| Hazard | Mean GDD x disturbance ratio per type: fire 1.13 (0.83-1.55), pest 1.21 (0.95-1.54), heavy harvest 1.07 (0.86-1.32), light harvest 0.74 (0.60-0.92); route intervals include 1 in 12 / 14 (fire), 25 / 28 (pest), 57 / 68 (light), 57 / 67 (heavy) | 1.7a | **Most direct answer: mostly additive; light harvest the one exception** |
| Hazard | Light-harvest effect falls with GDD at every TSD (tau 10: 2.78 / 2.20 / 1.80 at GDD -1 / 0 / +1); no consistent pattern for the other types | 1.7b | Repeats 1.7a |
| One stay | Interval over all 13 states excludes 0 only for heavy harvest at GDD -1 SD (S(50) +10 to +11 pp); concentrated in regen (26 of 32 scenarios), fir (17); never jack pine, white spruce, yellow birch | 2.8 | **Outcome-scale answer: interactions are local, not general** |
| One stay | Regen at GDD +1 SD: same interaction with the GDD x disturbance terms set to 0 (gamma part 0), i.e. it comes from the non-linearity of competing exits; at GDD -1, gamma carries 1/4 to 2/3 (pest, harvest), none for fire | 2.8 | **Key mechanism: apparent amplification arises without a rate interaction** |
| Several moves | Interaction interval excludes 0 in 394 of 5,408 start x destination cells at 50 y (7%); most in heavy harvest (169 of 1,352), fewest in fire (42); regen the most frequent start state (82 cells) | 3.2 (CSV only, `4_02_gddx_by_state.csv`) | Repeats 2.8 over the process |
| Several moves | Systematic gamma=0 check across all 13 starts (composition + pathway, 1,037 + 139 flagged cells): shrinks toward 0 in 60% / 48% of cells, reverses sign in 23% / 30%, amplifies beyond the fitted value in 17% / 22% | 2.6 (deep-dive) | **Mechanism generalizes only partly: competing-exits chaining explains part of the outcome interaction, not all of it** |

**Reading.** Rates combine almost additively (log scale); where outcomes show an interaction it is mostly regen, and the competing-exits mechanism (chaining additive rate effects through non-linear hazard-to-probability transforms) explains part of it, not all -- a systematic check across all 13 start states finds no single governing pattern, with shrink, reversal and amplification all occurring at double-digit frequencies in every disturbance type. This lets the paper put timing, not synergy, at the centre, without overstating how cleanly the outcome-scale exceptions are explained. Connects to Brice et al. (2019, GEB: disturbances modify community responses to climate): amplification on outcomes need not mean interaction in rates.

**Robustness (wording).** The strongest outcome interaction (heavy harvest, GDD -1 SD) lies outside the observed GDD range of disturbed stands (light 68 / 68 routes, heavy 40 / 67; 1.7b): say "within the observed range, additive". Regen exits 5 of 11 class B (harvest dependence). Disturbed intervals are under-predicted (1.22, M5), so all disturbance effects may be understated. Heavy harvest dominates the outcome-scale interaction (169/1,352 cells) despite a null hazard-scale interaction and a smaller, non-significant main disturbance effect (light harvest's main effect is larger and significant for both regen_exit and fir->temperate routes); neither TSD-decay-shape nor main-effect-size differences explain this reversal -- carried forward to Thread B.

# Thread B -- Time since disturbance: how long does a disturbance steer succession?

**Ecological question.** Disturbance legacies: how strong is the push right after a disturbance, how fast does it fade, and does that depend on type and severity? A Markov model with disturbance held on (Brice et al. 2020) cannot answer this.

| Scale | Result | Row | Role |
|---|---|---|---|
| Hazard | All-routes HR at TSD 1 / 10 / 25 / 50 y: light harvest 4.79 / 2.28 / 1.51 / 1.32; pest 2.68 / 1.79 / 1.40 / 1.37; fire 1.14 / 1.13 / 1.12 / 1.02; **heavy harvest 1.80 / 1.56 / 1.56 / 1.62 (no fading at group level)** | 1.6b | **Most direct answer: legacies fade for light harvest and pest, persist for heavy harvest** |
| Hazard | Push into regen: heavy x428 (213-688), fire x168 (85-312), light x50; fading fast (exp(c) into regen 0.24-0.51); out of regen exp(c) > 1 (pest 1.43, heavy 1.33): the effect on leaving regen grows with TSD | 1.6a | Splits the answer by type of move |
| One stay | Fire on black spruce: S(50) -39.3 pp at d = 0, -1.9 at d = 40; heavy harvest still lowers S(50) in 9 of 13 states at d = 40 (13 at d = 0); sugar maple under heavy harvest -62.3 (d 0) to -59.5 (d 40) | 2.6c | Repeats 1.6b on outcomes: fire fades, heavy harvest does not |
| One stay | Pace share of the disturbance effects: most group intervals include 0.5; regen under fire mostly direction (0.09-0.24), under heavy harvest at d 25-40 mostly pace (0.68-0.72) | 2.7 | Secondary |
| Several moves | Change in staying in the start state at 50 y: heavy harvest -29.5 / -25.8 / -25.2 / -25.3 pp (d 0 / 10 / 25 / 40), light -9 to -11, pest -5 to -8, fire -2 to +2 | 3.2 | Repeats: heavy-harvest legacy barely fades over the process |
| Long run | Recurring regimes with fading effects: front shift vs undisturbed harvest only +0.21 SD (0.05-0.32), fire and pest only -0.08 (-0.16 to -0.02), heavy -> light -0.20 (-0.38 to -0.07) | 4.2 (CSV only) | Consequence (see Thread D) |

**Reading.** Severity sets legacy duration: light harvest and pest push hard and fade within decades; heavy harvest pushes less on average but does not fade. This links directly to the front result (heavy harvest boreal-ward).

**Robustness (wording).** At TSD 1 y almost all routes, and light harvest at 50 y, are outside their observed TSD range (1.6b): report the curve inside the observed range, mark extrapolation. Legacy TSD partly imputed (dated share 27-72%, D3). In regen exits the two clocks coincide in 57-68% of intervals for fire and heavy harvest (1.8): legacy and memory are not fully separable there. Step 4 cap (50 / 90 y) is provisional.

# Thread C -- Memory: do transition rates depend on time in state?

**Ecological question.** Do stands become more resistant to change the longer they hold a state (inertia) or more ready to change (senescence, canopy break-up)? Under a Markov model the answer is fixed at "neither".

| Scale | Result | Row | Role |
|---|---|---|---|
| Hazard | alpha median 1.45 (1.35-1.48); > 1 in 85 of 90 routes, CI excludes 1 in 48 (all above); regen 1.73, boreal 1.51, pioneer 1.46, **temperate 1.19 (1.11-1.31)** | 1.3 | **Most direct answer: readiness, not inertia; weakest in temperate states** |
| One stay | Chance of staying 50 more years falls with age in 10 / 11 / 11 of 13 states (a = 10 / 25 / 40 y); regen a = 40 -20.6 pp (-24.4 to -16.4); mean remaining time ratio regen 0.47; sugar maple and cedar almost unchanged | 2.6b | Repeats 1.3 on outcomes |
| One stay | Memory is mostly pace: share 0.82-0.87 (regen, boreal, pioneer), temperate 0.58; entropy effects exclude 0 in 2-3 of 13 states only | 2.7, 2.6b | **Adds: memory changes how long, not where** |
| Several moves / long run | Memory enters through the simulations; no separate quantity (comparison with Brice et al. 2020 instead) | -- | -- |

**Reading.** Stands become more likely to change as they age, without a preferred destination; temperate states are closest to memoryless.

**Robustness (wording).** Memory in moves into regen depends on the imputation (black spruce / fir -> regen 0.76 / 0.77 midpoint vs 1.38 / 1.70 pooled; 1.3, M4); report memory excluding or flagging these routes. The Weibull shape is not checked against observed durations (M2). Regen-exit memory partly confounded with TSD (1.8).

# Synthesis -- Disturbance sets when, climate sets what (the regeneration window)

Because the two drivers act independently (Thread A), climate acts most where disturbance opens the window (Thread B), and regen is the gate.

| Result | Row |
|---|---|
| GDD effect strongest on regen exits: HR 4.89 (3.30-6.49) vs 1.42 (1.16-1.58) all routes | 1.4 |
| Disturbance push into regen x50-x428, fading fast | 1.6a |
| Regen persistence at 50 y: -23.4 pp at GDD +1 (-28.8 to -18.0), +39.7 at GDD -1 (34.4-45.0) | 2.6a |
| Destination out of regen at reference: black spruce 0.48 (0.39-0.55), fir 0.19, white birch 0.17 | 2.4 |
| Regen starts in temperate states at 50 y: +34.1 pp at GDD +1 (26.8-41.6); reaching temperate +35.2 (28.3-44.0) | 3.1, 3.3 |
| Interaction on outcomes concentrated in regen | 2.8, 3.2 |

Robustness: 6 of 12 regen exits class B; returns to regen over-predicted while other returns are under-predicted (T3).

# Thread D -- Consequence: where does the front settle?

| Result | Row |
|---|---|
| Long-run boundary (pi boreal = pi temperate), undisturbed: GDD +0.19 SD (0.05-0.33; 59 degree-days) | 4.2 (CSV only) |
| Shift: harvest only +0.21 SD (+64 DD; about 1.2 decades of the within-plot warming of D5), fire and pest only -0.08, heavy -> light -0.20, harvest minus fire-pest +0.29 (0.13-0.42), observed regime +0.18 (-0.04 to 0.24) | 4.2 |
| Process-scale balance point boreal-temperate: +0.49 SD at 50 y (+0.61 at 10 y), i.e. warmer than the long-run boundary | 3.5 (CSV only) |
| At reference, temperate -> boreal runs about 6x faster than the reverse (ratio 0.16, 0.10-0.26) | 1.2 |
| Today's forest not at its steady state: distance 0.12-0.27 (floor 0.016-0.028); closest under the observed regime; halving time 5-35 y | 4.6, 4.5 |

Comparison with Brice et al. (2020): same directions (major logging southward, moderate northward; disturbance > climate as driver); new: additivity tested, legacies fade, regimes recur, 13 states. Step 4 simulated results provisional (row 7 check).

# Other results: support, competition, discussion

| Result | Row | Use |
|---|---|---|
| Observed change per decade: shade tolerance +0.047, thermal index +0.008 | D2 | Data context: slow, tolerance-driven change |
| Within-plot GDD +0.178 SD per decade; CMI trend not established | D5 | Converts shifts into decades of warming; space-for-time wording |
| Effects differ strongly between routes (GDD tau^2 1.46, I^2 94%); thermal group pair explains part (tau^2 0.53); CMI unorganised | 1.5 | **Justifies 13 states**; climate signal is temperature, not moisture |
| White birch persistence falls under both warmer and colder GDD; temperate states from sugar maple (253 y) to other temperate (48 y) | 2.6a, 2.2 | Examples where splitting a group is needed |
| Hubs: regen -> black spruce 0.48; fir main destination of 4 states; black spruce -> regen 0.67 | 2.4, 2.3 | Species routes beneath the group story |
| Tolerance shift at 50 y: pioneer starts +1.05, temperate +0.32, boreal -0.01; GDD +1 lowers temperate to +0.08 | 3.7 (CSV only) | Succession direction; warming slows the tolerance gain of temperate stands |
| Returns to the previous state about 2x predicted, in 10 of 12 thermal pairs | 1.9, M5 | **Discussion: frontier of semi-Markov models (flicker or hysteresis near classification margins)** |
| Model predicts 13-16% fewer changes than observed (disturbed 1.22, undisturbed 1.02) | M5 | Discussion / methods; disturbance effects may be understated |
| Rates not constant over periods below network level (fir, white birch) | D4 | Discussion (non-stationarity) |

# Outputs without a log Result line (needed before writing)

Step 3 rows 4-7, the Step 3 interaction tables (`4_02_gddx_*`, `4_03_gddx_*`, `4_04_gddx_*`), Step 4 rows 1-7 (turnover, entropy and steady-state composition have no headline yet).
