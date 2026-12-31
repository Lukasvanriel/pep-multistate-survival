# Q3: plan

Status: final (31 Dec 2026)

## Question
Which successional trajectories do different forests follow after disturbance, and do they differ from those of undisturbed forests?

## The logical chain
At every link, each starting forest type is followed after each disturbance and set beside the same type left undisturbed.

1. **The first outcome.** Does the forest stay or replace itself, and if it changes, into what? This shows where each path starts, and link 2 asks whether that start lasts.
2. **Where it stands after the set years.** Is it its original type (never left, or came back) or another one? This shows whether a first difference from undisturbed forest persists or disappears. A route can only be read between a start and a later state.
3. **The route.** Which stages lie between, and how long does it take? Two forests can stand alike after very different routes; without this link we would wrongly call those trajectories the same.

## Sidebars

| Link | Sidebar | Label (necessary / interesting) |
|---|---|---|
| 1 | Is an open, regenerating stand a real first change, or only a gap before the next forest? | necessary |
| 2 | Do outcomes differ between colder and warmer places? | interesting |
| 2 | Check against the real plots: how often does each type return there, compared with the simulation over the same length of time? It doesn't change the simulation. Reported in the supplement. | necessary |
| 1–3 | Do forest groups or shade tolerance explain which types return and which don't? | interesting |

## Steps (31 Dec 2026)

### Step 1. Overview and data checks
- **Coverage:** a disturbance is only simulated for starting types where the model has an estimated effect of it on at least one transition. The others are not simulated and get no verdict. They are described as "could not be estimated", never as "no difference".
- **Overview first:** which combinations of starting type and disturbance are in, and for how many transitions out of each type the effect was estimated.
- **To check (doer):**
  - Whether time in the current type can be known for the real plots.
  - Model estimates can be drawn with their uncertainty.
  - That the variables were standardised across all plots, so 0 is the overall average.

### Step 2. Choose the cap
- **Cap on the disturbance effect:** one main value, with two other values as robustness checks.
- **To check (doer):** per disturbance, how long after the disturbance stands are actually observed, and how many observations there are at each time since disturbance. Report coverage only, no effect estimates. We pick the cap and the two other values from this.
- **After the cap:** the disturbance effect goes to zero, so chances of change are those of undisturbed forest. The forest does not return to its earlier type. An effect that runs indefinitely is not plausible. Holding the effect indefinitely would be a strong assumption beyond what we observe. The sudden switch-off is a simplification.

### Step 3. Simulate
- **Method:** simulation of many stands.
- **Draws:** draw the model estimates many times from their uncertainty (Mandel 2013). For each draw, simulate disturbed and undisturbed forest.
- **After the disturbance:** nothing else disturbs the forest.
- **Types without an estimated effect:** if a stand later moves to a type without an estimated effect of the disturbance, its chances there are those of undisturbed forest.
- **Starting time:** time already spent in the current type (not stand age), drawn from the real forest plots separately for each type and disturbance, because it matters when the disturbance hits. Each undisturbed comparison uses the same starting times as its disturbed run.
- **Climate:** temperature at −1, 0 and +1 SD, as context.
- **Other conditions:** soil and moisture are held at average (standardised value 0). Temperature at −1, 0 and +1 SD is relative to the same overall average.
- **Years:** simulate to 100 years; show 10, 25, 50 and 100. Nothing later than 100. Beyond the length of the study record this is a scenario that assumes unchanged rates.
- **No endpoint:** we never claim one. Trajectories are followed for a set number of years, chosen in advance.
- **Saved:** for every simulated stand, its starting time and the year of every later change. This gives the mix of types in any year and allows paths to be sorted afterwards.

### Step 4. Compare disturbed with undisturbed

**Outputs**
- **Outcome:** the fraction of stands in each destination type, with its uncertainty from the simulations, compared with undisturbed forest as set out below.
- **First change:** a stand's first change to another type within 100 years. Stands with none are counted as no change.
- **Kinds of path:** at each shown year, stayed means it never left its starting type; returned means it left and is back; changed means it is in another type. Passing through regeneration and coming back counts as returned.
- **Route:** stages passed through by each shown year, compared with undisturbed forest and included in the family. Most common routes, as description only, without a verdict. Timing is read from the shares that stayed and returned at each shown year.
- **Shade tolerance:** mean shade tolerance of the stands over time (community-weighted mean, after Garnier et al. 2004, *Ecology* 85:2630), with the share without a score beside it. Its difference from undisturbed joins the family.
- **Typical temperature:** mean typical temperature of the stands over time, calculated like mean shade tolerance and defined as in Q1. Regen counts as having no score. Its difference from undisturbed joins the family.
- **Forest groups and shade tolerance:** we check whether they explain which types return and which don't.
- The value reported for a share or a difference is its average over all draws.

**Comparison**
1. For each draw, take the difference between disturbed and undisturbed.
2. A family is all differences for one starting type or group, disturbance and temperature: first change, share per type at 10, 25, 50 and 100 years, stayed, returned, changed, stages passed through, mean shade tolerance, mean typical temperature, and the share back among the stands that had left.
3. Each family gets 95% simultaneous intervals: the quantile-based sup-t band (Montiel Olea & Plagborg-Møller 2019, Algorithm 2). Quantities that never vary across draws are left out of a family.
4. Above zero: higher. Below zero: lower. Including zero: direction not determined (following Jones & Tukey 2000). A trajectory differs if at least one difference in its family excludes zero.
5. No significance tests on simulated stands; we report the size of each difference (White et al. 2014). Unlike their suggestion, we set no threshold for ecological importance in advance.

**Forest groups**
- Results are combined within each draw, for destinations and for starting types. Only the types that are in are combined. The undisturbed comparison combines the same types. Starting types are weighted by number of plots. Each group result is its own family. Stayed, returned and changed remain defined by forest type.

**Colder and warmer**
- Warm (+1 SD) minus cold (−1 SD), on the same outputs as disturbed against undisturbed, for the same starting type or group, separately for undisturbed forest and each disturbance. Same kind of simultaneous intervals, with one family per starting type or group and condition.

### Step 5. Figures
- **Supplement:** for each starting type, the share in each type at 10, 25, 50 and 100 years, with undisturbed and each disturbance side by side. More basic figures can be added.
- **Main text:** a summary showing whether trajectories differ from undisturbed forest and where they go. Trajectories that do not differ are results too and can be highlighted. What it emphasises and how it is drawn are decided once the results are seen.
- **Starting and later tolerance:** starting tolerance plotted against the mean after each shown year, disturbed and undisturbed, with the line of no change. Convergence towards the middle is partly built in, so we read disturbed against undisturbed.
- **Return and starting tolerance:** at each shown year, the share that is back among the stands that had left their starting type, with its interval, plotted against the type's starting tolerance, for each disturbance and undisturbed. Types without a score are left out. We read it as what goes with return, not what causes it. The model has no memory of the earlier forest, so this does not show that a forest recovered because of what it was.

## Kept, changed or dropped, and why

| What | Decision | Why |
|---|---|---|
| All disturbances for all starting types | Changed: only fitted combinations (31 Dec 2026) | Without an estimated effect, a comparison cannot say anything about the disturbance |

## Caveats
- The model has no memory of the earlier forest. After regeneration, all forests have the same chances under the same conditions. So "returned" does not show that a forest recovered because of what it was.
- Some types may hardly occur at one of the three temperatures.
- All forest types get the same average conditions, which for some types may be ground they rarely occupy.

## Still open
- How many stands per run, and how many draws keep the intervals stable.
- The cap values.

## References
- Garnier, E. et al. (2004). *Ecology* 85:2630.
- Jones, L.V. & Tukey, J.W. (2000). *Psychological Methods* 5:411–414. doi:10.1037/1082-989X.5.4.411
- Mandel, M. (2013). *The American Statistician* 67:76–81.
- Montiel Olea, J.L. & Plagborg-Møller, M. (2019). *Journal of Applied Econometrics* 34:1–17. doi:10.1002/jae.2656
- White, J.W. et al. (2014). *Oikos* 123:385–388. doi:10.1111/j.1600-0706.2013.01073.x
