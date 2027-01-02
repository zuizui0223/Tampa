# Reversal, interception and access to drift algae

## S37. Wave bursts and encounter model

![Figure S15](burst574.svg)

**Figure S15.** Share q of modeled surviving grazer exposure after separation from drift food. A, regional estimates at one second of directed search. B, pooled estimates for different search budgets. Cycle counts are discrete scenarios. The dashed line assumes equal per-time benefit and cost. Neither separation nor a net plant response was observed.

We retained S34 forcing, reference stiffness and four consumer taxa, integrating both flow directions at 2048 phases. Each exposure bin tests a burst of K identical waves starting at the origin. For forward and reverse travel F and R in shoot spacings, the unconstrained position after K cycles is K(F−R). We evaluate the first burst reaching either adjacent shoot, then stop. At each integer crossing, including return to the origin, a fraction p of the remaining drift mass is immobilized for the rest of that burst. Remaining mass ends at the free trajectory endpoint. We propagate mass exactly, with equal spacing and no finite meadow edge. The diagnostic count of transects reaching one spacing measures potential movement. For symmetric waves without current or interception all freely moving algae return. Interception at another shoot can instead prevent return.

We classified endpoint distance as separation only if it reached one spacing and exceeded a search budget (speed × seconds). We weighted subsequent exposure from S34 by the separated fraction. This assumes the endpoint classification persists, without further releases, and gives a directed search bound. It does not simulate sensory detection, swimming against flow or individual transfers between leaves. K is imposed, not inferred from the hourly records.

[Table 1 of the swimming study](https://www.researchgate.net/publication/226085495_Amphipods_and_isopods_in_the_rocky_intertidal_Dispersal_and_movements_during_high_tide) supplied [18 aquarium records](../results/swim572.csv) for six intertidal amphipod taxa (3.8–10.8 cm/s). Each taxon receives one sixth weight split equally among its rows. None is a focal feeder. We applied the same speed distribution to each feeder. Capture probabilities and search durations are scenarios.

## S38. How stable is the regional contrast?

At 1.5× wave amplitude, +0.04 m/s current, onset 0.10 m/s, p = 0.25 and one second of search, q rose from 26.5% at one wave to 66.7%, 77.0% and 78.0% at three, ten and thirty waves. In WA, 5/51 and 50/51 could reach another shoot at one and ten waves. A short excursion does not establish persistent isolation. Ten-wave q fell to 48.1% at three seconds of search. At that duration increasing p from 0 to 0.75 reduced q from 76.1% to 20.1%. In contrast, with symmetric amplified waves, no current and no search, ten-wave q rose from zero to 8.8% as p increased from 0 to 0.75.

At ten waves and one second the speed rule mattered. Using 0.585 times speed above onset gave 77.0%, scaling the square root of positive squared-speed excess gave 72.2%, and using only speed in excess of onset gave 46.7%. In WA, even the latter permitted 35/51 potential passages. The common numerical subset of 95 yielded 66.6%, 59.3% and 32.8% respectively across regions. A sign switch depends on unmeasured transport and feeding processes.

## S39. Transfer to scar change

We used the stricter S36 baseline including the original one-wave passage step. Replacing the old added exposure with the burst index reduced site-held-out error relative to baseline in 44/192 scenarios on all records and 72/192 on overlap. None of those reductions coincided with a positive median coefficient. These are correlated scenarios, not independent trials.

At baseline waves without current, ten cycles, p = 0.25 and one second of search, MSE fell from 0.11886 to 0.10525 across 44 lines and 0.21609 to 0.19746 on 19 BB overlap lines. Every fold coefficient was negative. Removing BB.C from overlap reversed the prediction gain (0.07469 to 0.07650) despite a negative median slope. The diagnostic-screened overlap gave the same pattern (15 lines, 0.40138 to 0.34752, then 0.23850 to 0.24214 without BB.C). Under strongest forcing only two overlap lines from one meadow passed that screen. These data do not show increased grazing following separation or establish facilitation.

### Output guide

[Run 571](https://github.com/zuizui0223/Tampa/actions/runs/52917464505) · [results](../results/burst571.json)  
[Run 572](https://github.com/zuizui0223/Tampa/actions/runs/52917574117) · [results](../results/burst572.json)  
[Run 573](https://github.com/zuizui0223/Tampa/actions/runs/52917611024) · [results](../results/burst573.json)  
[Run 574](https://github.com/zuizui0223/Tampa/actions/runs/52917723321) · [results](../results/burst574.json)

571 gives scenario, skew, K, p, group, sample size, possible passages, free returns, separated mass and q at 0, 38, 70 and 108 mm. 572 q rows give scenario, K, p, seconds, q for all, common, BB, OR, SD, WA, overlap count above half, overlap q and taxon shares. CV rows give the same parameters then n, baseline and old MSE, followed by two sets of MSE, improved folds, median slope and positive folds for replacement and incremental fits. 573 gives scenario, onset, speed rule, K, reverse-first flag, all and WA counts, then six q values as above. 574 CV gives scenario, subset, excluded meadow and S36 errors and fold diagnostics. Values below 1e−8 were set to zero for the influence check.
