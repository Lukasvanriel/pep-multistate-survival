# Q2: plan

Status: final (30 Dec 2026)

## Question
How do climate and disturbance combine to shape forest succession: do they amplify each other, dampen each other, or act independently?

As we answer it: do disturbances push each transition the way warmth would, and do they strengthen or weaken what warmth does?

## The logical chain
Each transition is taken on its own: how much more or less likely does it become?

Given by Q1, not planned again: what each disturbance does at average temperature.

1. **Temperature alone.** In undisturbed forest, what does a warmer or colder place do to each transition?
2. **Same direction?** Does each disturbance push the transition the same way warmth does, or the opposite way?
3. **Amplify or dampen?** Is warmth's effect stronger, weaker or the same after the disturbance? Temperature is the baseline. There is one shift per transition and disturbance, the same in all years since the disturbance.

No shift, or none that is clear, is reported as no clear interaction. A shift that turns warmth's effect around is a reversal.

### Step 1. What does warmth alone do to each transition?

**Each transition**
- **Test:** the rate ratio per +1 SD of GDD in undisturbed forest, exp(*b*), with its 95% interval, moisture and soil held constant. *b* is the model's GDD coefficient.
- **Verdict:** more likely where warmer, less likely, or no clear warmth effect (interval includes 1).
- **Overview first:** which transitions have an estimated warmth effect. A missing effect means "could not be estimated", not "no effect".

**Patterns**, separately for into regen, out of regen and between states
- **Group average and spread:** a random-effects meta-analysis of *b*, each transition weighted by 1 / (*SE*² + τ²), where τ is the spread between transitions beyond estimation error. Reported: the average ratio with its 95% interval, and the range exp(average ± 1.96 τ) where 95% of transitions are expected. No minimum number of transitions.
- **Trend with typical temperature:** the same model with the difference in typical temperature as predictor. Reported: the slope with its 95% interval; clear if it excludes 0. The difference is new minus old type between states, new type only out of regen, old type only into regen.
- **Check with shade tolerance:** the same trend, with tolerance defined the same way. "Other temperate" drops out, because it has no score.
- **Assumption:** transitions are treated as independent, although they can come from the same plots.

**Reading**
- The trends are exploratory: they show which way shifts go, not why. We never write that warmth "favours" a type. A warm-ward shift is partly expected, since typical temperature comes from where each type grows in these plots.
- Regen is every stand with a total basal area below 5 m²/ha, whatever grew there before. Differences out of regen may come from the earlier forest.

**In the paper:** group averages, spread and temperature trend in the main text. Every transition, with interval and verdict, in the supplement. Shade tolerance is always in the supplement; whether it also gets a main figure, as in Q1, is decided once it is seen.

### Step 2. Do disturbances push the same way as warmth?

**Each transition:** warmth's ratio (step 1) and the disturbance's ratio against undisturbed forest at average temperature (Q1), at the same fixed years as Q1, each with its 95% interval. No combined number. "Same direction" is not "amplify": two effects can point the same way without interacting.

**Overview first:** which transitions have both estimates. Missing means "could not be estimated", not "no effect".

**Patterns**, per disturbance, with the same groupings as step 1
- **Into regen, out of regen, between states:** group average and spread of the disturbance's effect (from Q1), beside warmth's from step 1.
- **Typical temperature and shade tolerance:** the disturbance's trends (from Q1), beside warmth's from step 1.
- **Do the two go together across transitions? (new here)** Correlation between warmth's and the disturbance's effects in each regen group, from a two-variable random-effects meta-analysis (van Houwelingen et al. 2002) that accounts for the uncertainty in both, and for how their errors are linked within each transition (taken from the joint model draws). Precedent for two drivers: Frishkoff et al. 2018.
- Where disturbances are compared with each other, the check on shared transitions as in Q1.

**Reading**
- First the averages: both clearly on the same side of 1 means same direction, on opposite sides means opposite.
- If an average is not clearly away from 1, the correlation: positive means the two raise and lower the same transitions relative to the group, negative means different ones.
- If neither is clear: no clear pattern.

### Step 3. Do disturbances amplify or dampen warmth's effect?

**Each transition:** the interaction ratio with its 95% interval, the same in all years since disturbance. Read against warmth in undisturbed forest: same direction amplifies, opposite dampens, enough to turn warmth's effect around reverses. Interval includes 1: no clear interaction. Warmth's direction unclear: the interaction is reported without an amplify or dampen verdict.

**Overview first:** which transitions have an estimated interaction.

**Patterns:** the same groupings as step 1, with the interaction: group average and spread, trends with typical temperature and shade tolerance, and in each regen group the correlation with warmth's effect (as in step 2).

**Reading**
- Averages of warmth and interaction clearly on the same side of 1: amplified; on opposite sides: dampened.
- If an average is not clearly away from 1, the correlation: positive points to amplification, negative to dampening.
- Otherwise: no clear pattern.

**In the paper (steps 2 and 3):** group averages, correlations and dot plots in the main text; every transition in the supplement; shade tolerance as in step 1. A correlation is never shown without its interval, which may be very wide in small groups.

## Sidebars
| Link | Sidebar | Label |
|---|---|---|
| 1 | Explain why temperature is the focus, with moisture and soil as background checks, their own effects in the supplement | necessary |

## Kept, changed or dropped, and why
- **Dropped:** whether temperature changes how long a disturbance's effect lasts. The model has no such interaction.
- **Dropped:** moisture and soil interactions with disturbance. The model has none.
- **Changed:** temperature, not disturbance, is the baseline for "amplify" and "dampen". All disturbances are then compared against the same reference.
- **Dropped:** one combined number per transition for warmth and disturbance. No precedent found.
- **Changed:** steps 2 and 3 use the same groupings as step 1 and Q1.

Planner remark: comparing colder and warmer places only speaks to climate change if a warming place comes to behave like today's warmer ones.

Planner remark: the two-variable meta-analysis has not been tried on these transitions, and the two references were checked only through search summaries.
