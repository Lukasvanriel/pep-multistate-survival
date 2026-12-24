---
title: "Chapter 2 -- framing and introduction logic"
date: "23 December 2026, updated 24 December 2026"
---

Target journal: Global Change Biology. This file holds the agreed framing. It is the only valid framing; earlier ones (front position, "timing, not synergy", threads A-D) are in `docs/archive/` and are not used. The analysis plan and log are unchanged.

# 1. Framing (locked, 23 Dec 2026)

**Overarching question.** How do disturbance and climate shape forest succession along the boreal–temperate ecotone?

- **Q1.** How do different disturbances affect forest succession, and for how long?
- **Q2.** How do climate and disturbance combine to shape forest succession: do they amplify each other, dampen each other, or act independently?
- **Q3.** Which successional trajectories do different forests follow after disturbance, and do they differ from those of undisturbed forests?

**How the questions are read (Lukas, 23 Dec)**

- **Succession** includes setbacks and self-replacement.
- **Q1, "for how long"**: how long a disturbance keeps influencing change. Whether forests recover belongs to Q3.
- **Q3, "different forests"**: the forest type before disturbance. "Undisturbed" means no recorded disturbance.
- **Q3 and climate**: climate is context, but trajectories may be shown for colder and warmer places.

# 2. The thread

Forests can't keep up with climate -> disturbance is where they can change -> what follows depends on the legacies left behind (Q1) and on climate (Q2) -> together these set a trajectory that the early stages may not reveal (Q3).

# 3. Introduction, paragraph by paragraph

Sources marked * have been read as abstract only.

| Paragraph | Logic | Sources |
|---|---|---|
| 1. Climate | The climate is changing and forests can't keep up. In Québec, tree species shift north at less than half the speed of climate, and thermophilisation is slow | Sittaro 2017*; Brice 2019* |
| 2. Disturbance | Near ecotones, disturbance can at times outweigh climate, so the two must be studied together. Thermophilisation was nearly three times stronger after moderate disturbance (Brice 2019*). Disturbance matters through the succession it starts | Brice 2019*, 2020; Danneyrolles 2019*; Boisvert-Marsh 2019* (the other way round: climate more important for sapling recruitment) |
| 3. Memory -> Q1 | What follows depends on the legacies a disturbance leaves, so it can differ between disturbances. Gap: fire, insects, light and heavy harvest compared on remeasured plots, with how long each effect lasts. Fire and clear-cutting have been compared before, about 50 years after disturbance | Johnstone 2016; Lecina-Diaz 2026 (p3-4, p8); Bouchard & Pothier 2011 (p814-817) |
| 4. Climate and disturbance -> Q2 | Both act on the same forests, so they are hard to separate (Bouchard & Pothier 2011, p818, call this a major research problem in boreal forests; a recent source is needed next to it). In some studies the effect of disturbance differs with climate. The evidence is mixed: they may amplify each other, dampen each other, or act independently | Danneyrolles 2019*; Brice 2019*, 2020 (p5, p15); Boisvert-Marsh 2019*; Taylor 2020 (p7); Barrette 2022*; Bouchard 2007* |
| 5. Trajectories -> Q3 | An effect can fade and still leave a lasting imprint. Some argue that the early stage locks in the outcome, but forests in Québec have been seen to change again later. Knowing where they go means following them over time and comparing them with undisturbed forest | Seidl & Turner 2022 (p1); Sánchez-Pinillos 2019 (p1894-1895, p1899); Barrette 2024 (p5-6); Bouchard & Pothier 2011 (p814-817); Leduc 2021* |
| 6. This study | The ecotone has temperate and boreal forests, several disturbances, a climate gradient and plots followed since 1970. Then the overarching question, Q1-Q3 and one sentence on the approach | Brice 2020; Sánchez-Pinillos 2023 |

# 4. Points for the writing

- **Succession** is used broadly, but it is not a catch-all term.
- Sánchez-Pinillos 2019 found both forests that stayed changed and forests that returned (p1894-1895). Cite both.
- **Thermophilisation** is the shift in communities towards warm-adapted species under climate change. Mention it where relevant (paragraphs 1 and 2) and use it only in that sense, not as another word for succession.
- Describe what we did as "under different climates", not "under climate change": we compare places, not warming over time.
- Changing disturbances are supporting context, not the main argument. The argument is what disturbances do.
- Do not write that additivity is "often assumed"; Brice 2020 is the only clear case found.
- We do not claim to explain why forests follow a trajectory.
- The gap for Q3: following forests through time after several disturbances, compared with undisturbed forest, from temperate to boreal. Trajectories themselves have been studied in Québec's plots, and fire and clear-cutting have been compared with undisturbed boreal forest at one moment, about 50 years on (Bouchard & Pothier 2011). No study combining these was found; that is not proof that none exists.

# 5. Q3: approach so far

| Leaning towards | Still open |
|---|---|
| Simulate from the fitted model; no new methodology, no refit | Time span |
| Same forest with and without disturbance | How old stands are when disturbed |
| Follow stands through snapshots, with the last as the outcome (route and outcome together) | Which forests to show, and the transitions figure |
| Real plots as a check only | How to handle the underestimated returns to the original species |

To rerun before use: the existing simulation results for disturbance at year 0 (d = 0; 4_02 to 4_04) start from newly formed stands and understate the move into regeneration.

Outside check: about 50 years on, boreal clear-cut stands were dominated by balsam fir and burned stands by black spruce, and undisturbed stands had both (Bouchard & Pothier 2011, p815-816).

# 6. For the discussion

- Compound disturbances.
- Returns to the original species that the model misses.

# 7. Still to read in full

1. Brice 2019 (doi 10.1111/geb.12971) and Boisvert-Marsh 2019 (doi 10.1111/1365-2745.13149): paragraphs 1, 2 and 4
2. Danneyrolles 2019 (Nature Communications 10:1265, open access): paragraphs 2 and 4
3. Sittaro 2017: opening claim
4. Leduc 2021: paragraph 5
5. Liang 2023 (doi 10.1111/gcb.16517), Barrette 2022 and Bouchard 2007: possible support for Q2
6. Fourrier, Pothier & Bouchard 2013 (doi 10.1016/j.foreco.2013.08.011): clear-cutting and fire over a longer term, for Q3
