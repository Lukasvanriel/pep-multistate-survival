# Decisions for more than one question

## Rules

- No analysis is chosen, dropped or ranked because of output values, including significance.
- Non-significance is never a reason to leave something out. Results are always shown with their uncertainty.

## Decisions

- **Division of the questions (29 Dec 2026).** Q1 and Q2 are about individual transitions. Q3 is about actual outcomes: first transitions, eventual transitions and paths.
- **Changing at all, or staying (29 Dec 2026).** Whether a disturbance makes a forest type more or less likely to change at all belongs to Q3, because it is an outcome. This covers self-replacement.
- **Groups of forest types (29 Dec 2026).** The existing groups and shade tolerance scores in `R/00_groups.R` are used. Scores: Niinemets & Valladares 2006.

  | Group | Forest types (shade tolerance score) |
  |---|---|
  | Boreal | black spruce (4.08), white spruce (4.15), balsam fir (5.01), jack pine (1.36) |
  | Temperate | sugar maple (4.76), red maple (3.44), yellow birch (3.17), cedar (3.45), other temperate (no score) |
  | Pioneer | white birch (1.54), trembling aspen (1.21), other pioneer (1.18) |
  | Regen | its own group (no score) |
- **Group averages (30 Dec 2026).** Q1 and Q2 calculate group averages the same way: a random-effects meta-analysis, each transition weighted by 1 / (*SE*² + τ²), where τ is the spread between transitions beyond estimation error.
