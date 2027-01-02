# Speed, period and excursion after matching

**SD 65 loses the four-load tradeoff when either input is returned to its hourly proxy.** The opposing signs arise under matched forcing on San Diego blade geometries but have limited support in the sampled histories.

![SD 65 paired contrasts](drivers436.svg)

[Factorial and panel records](../results/wave436.json) · [Hourly records](../results/wave437.json)

## SD 65, fixed material row 37

|Input|U (m/s)|T (s)|Excursion/L|Blade drag %|Root moment %|Animal drag %|Animal torque %|
|---|---:|---:|---:|---:|---:|---:|---:|
|Matched|0.04479|10.238|0.647|−29.75|−52.93|+12.38|+117.80|
|Replace U|0.03805|10.238|0.550|−34.05|−52.26|−33.27|+0.75|
|Replace T|0.04479|8.710|0.551|−36.18|−54.61|−33.73|+4.04|
|Replace both|0.03805|8.710|0.468|−28.45|−50.84|−24.79|+2.71|
|Replace U and preserve UT|0.03805|12.052|0.647|−32.20|−52.43|−28.28|+14.73|

Restoring UT at lower U does not restore the result, even with the same blade and material. Holding UT at the shorter period instead produces contact and is excluded. The four-load response cannot be assigned to excursion alone. The 15 combinations give five confirmed cases at the target, three with speed replaced, four with period replaced and three when both are replaced. Hybrid combinations are not measured waves.

## Weekly checks

Using the common median material on 178 transects, 9 peak-speed and 7 peak-excursion cases retained the four signs at all three resolutions. None passed the additional checks. Only 100 and 104 respectively passed numerical screens independent of signs. All nine peak-speed candidates had contact and cycle mismatch. One or both diagnostics failed for all seven peak-excursion candidates. Failed screens are inconclusive.

With the selected material instead, BB 6 (row 62) passed in 2/168 hourly simulations (163 numerically clean). At zero-based hours 55 and 58 blade drag fell 31.28% and 29.80%, root moment fell 54.95% and 53.12%, animal drag rose 15.35% and 20.05%, and torque rose 55.99% and 69.28%. Four and six taxa respectively met both animal margins. Hour 58 was the maximum excursion hour, although the median material at that hour failed the numerical screen. SD 65 (row 37) passed in 0/168 hours, all numerically clean. Maximum excursion/L there was 0.486 versus the target 0.647. The materials were selected from an external set using proximity to the target wave pair, not measured locally. This comparison cannot establish site-specific trait values or event rates.

## Scope and checks

This follow-up uses the [178-transect similarity analysis](MATCHED_429_435.md) and its 86 paired thickness–EI values. The previous model confirmed four-load opposition under matched Ca and period ratio for 15/75 San Diego transects at Ca 426.36 and 27/75 at Ca 500.39, with R = 0.78491. The nearest hourly replay at SD 65 did not maintain it.

Workflow 436 includes every one of the 15 previously selected material and hourly combinations (eight transects, some repeated across targets). With the same material per combination, cross target and hourly U and T. Two additional diagnostics set one variable to the hourly proxy and the other so UT, and thus orbital excursion, is equal to the target. Altering one variable while holding the other fixed is a controlled sensitivity test. The environmental variables can covary in nature.

A separate comparison on all 178 uses the reference median thickness and EI, selecting the maximum U and maximum UT in each pre-survey week without looking at biological responses. The same hour can be selected twice. Workflow 437 repeats each valid-height hour for BB 6 and SD 65 at the fixed case-2 material selected earlier. Inputs are offshore buoy waves translated to estimated within-canopy U, with the prior interpolation for missing period. Each hour is a separate periodic simulation. The output is not a continuous simulation of animal loss, and hours are not independent replicates.

Peaks are averaged over the last three cycles within each run. In blade/animal order, the sign condition is two changes below −1% and two above +1% for soft versus stiff blades. All three resolutions must agree (7 modes/600 steps/12 cycles, 8/1200/24, 10/2400/36). Certification further requires no contact, cycle mismatch <0.01, normalized energy residual <1% and each load within 5% of the middle resolution. The animal means average over six taxa, orientations and support poses at body-fitting positions. A modeled load is not a direct observation of attachment or loss.


[Actions 436](https://github.com/zuizui0223/Tampa/actions/runs/52731398719) · [Actions 437](https://github.com/zuizui0223/Tampa/actions/runs/52731458846)
