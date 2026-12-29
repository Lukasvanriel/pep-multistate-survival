# Q1: plan

Status: final (29 Dec 2026)

## Question

How do different disturbances affect forest succession, and for how long?

Q1 is about individual transitions: what each disturbance acts on. What that means for the forest (first transitions, eventual transitions, paths) is Q3.

## The logical chain

### Step 1. What does each disturbance do to each transition, and for how long?

- **Test:** the hazard ratio of every transition, for each of the four disturbances against undisturbed, over the years since the disturbance, with its uncertainty, under average climate and soil.
- **Overview first:** which transitions have an estimated effect of which disturbance. A missing effect means "could not be estimated", not "no effect".
- **How strong:** the ratio at a few fixed years, the same for all disturbances, chosen from the amount of data before any curve is seen.
- **For how long:** the course of the effect: does it persist, weaken, strengthen or reverse? No cut-off. Where the estimate reaches 1 within the years observed, that year is given with its uncertainty.
- **Patterns:** a group average is always shown with the spread between its transitions, because an average can hide opposite effects. No minimum number of transitions: the uncertainty shows how much a group can say.
  - Regen groups: into regen, out of regen, between states.
  - Shade tolerance: the difference between the new and old type for between states, the new type only for out of regen. For into regen, the old type only. Transitions to or from "other temperate" drop out, because it has no score.
  - Typical temperature: the same, with the average growing degree days of the visits where a type was present. "Other temperate" is included.
  - Tolerance and temperature are exploratory: they show which way the shifts go, not why. We never write that a disturbance "favours" a type.
- **Caveat:** regen is every stand with a total basal area below 5 m²/ha, whatever grew there before. Differences out of regen may come from the earlier forest.

*Step 2 needs this: we can only compare disturbances once we know what each one does.*

### Step 2. Disturbances compared: how do they differ?

- **Test:** for the same transition, the difference between two disturbances in strength (at the fixed years) and in course, with the uncertainty of the difference itself. All six pairs, on the transitions both disturbances share.
- **Patterns:** is that difference the same across the regen groups, or does it depend on the transition? Do the shifts in tolerance and temperature go different ways after different disturbances?
- **Shared transitions:** direct ratios are only compared where both disturbances have an estimate. General trends may be compared with all transitions. One test of this goes in the supplement: the same trend on the shared transitions only.

*This answers Q1.*

### What Q1 can't say

How much a disturbance changes the forest. A tripled risk can still be tiny.

### In the paper

Lukas chooses what to show. Designs so far (see mockups/):

| Figure | Shows | Place |
|---|---|---|
| For how long | Average curve per disturbance, and every transition early against late | Main text |
| Tolerance and temperature | One plot per panel, a coloured fit per disturbance | Main text |
| Six comparisons | Per transition a dot per disturbance, and the difference per pair. Rows sorted by starting forest, so you can see which forests are affected | Main text |
| All curves | Every curve, per disturbance and regen group | Supplement |

### Groups

From `R/00_groups.R`; also in `paper/decisions.md`.

| Group | Forest types (shade tolerance score) |
|---|---|
| Boreal | black spruce (4.08), white spruce (4.15), balsam fir (5.01), jack pine (1.36) |
| Temperate | sugar maple (4.76), red maple (3.44), yellow birch (3.17), cedar (3.45), other temperate (no score) |
| Pioneer | white birch (1.54), trembling aspen (1.21), other pioneer (1.18) |
| Regen | its own group (no score) |

## Sidebars

| Link | Sidebar | Label (necessary / interesting) |
|---|---|---|
| Step 1 | Why the shifts in tolerance and temperature go the way they do | interesting |

## Kept, changed or dropped, and why

| What | Decision | Why |
|---|---|---|
| Two steps: describe, then compare | Kept | A comparison needs the description first |
| No cut-off for duration | Kept | The course answers "for how long" |
| "Sorted, not averaged" | Changed: averages allowed, always with the spread | The spread shows opposite effects |
| Forest groups (from which to which) | Changed: replaced by tolerance and temperature | The groups are a rough version of the same two things: temperature separates boreal from temperate, tolerance separates pioneers from later-successional types |
| A range for "no effect" | Dropped | The figures already show it |
| Pulling uncertain transitions towards the group | Check only | Not needed for the argument |
| Whether a type changes at all, or stays | Moved to Q3 | It is an outcome |
