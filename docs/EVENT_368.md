# 368 | Can sampling distinguish physical loss from recolonization?

**No event has paired early and later counts at the same meadow.** Four distinct buoy/end-time combinations underlie nine post-event visits. These do not provide four independent estimates of storm effects. Regional stations do not measure within-meadow forcing. Detections can change with movement, recruitment, mortality, growth or sampling.

## Panel construction

* The [367 field sources](FIELD_367.md) and quadrat filters were reused, with hourly histories downloaded from [NDBC](https://www.ndbc.noaa.gov/data/historical/stdmet/). Pacific local dates. Within hour, average significant height and take median dominant period for valid paired readings. Primary references as in 365, with regional alternatives BB 46026, OR 46050 and WA 46087 for missing primary histories (46087 missing in 2021). Primary selected where eligible. 33 primary, 21 alternative visits. Only the Northeast Pacific has linked field weather.
* For each nominal survey date, thresholds from days −74 to −15 (minimum 720 paired hours). Days −14 to −1 require 269/336 valid hours. Count hours at or above the 90th percentile and scale by 336/valid hours for duration. Peak index is maximum height divided by the 98th percentile. An event requires three consecutive hours at or above the 98th percentile. Test 95 and 99 as well. Missing hours interrupt runs. Age counts hourly bins from the end of the latest qualifying run to the start of the survey day. The post-survey window (+1 to +14) is a negative control for exposure, not a prospective recovery series. Rolling thresholds and censored windows can split events.
* 21 meadows, 54 meadow-dates, 306 transect visits × two quadrats, grouped by Bodega Bay (17 dates), Oregon (10), San Diego (13) and Washington (14). Visits to the same meadow are at least 336 days apart. 26 visits had strong waves. At the principal threshold nine visits follow a qualifying event. The earliest is 88 h, latest 317 h after the last run. At 95% only one visit is within 48 h. Seven visits are associated with two shared events. In Washington the Caprella anomalies relative to other years were negative on days 4–6 and positive on days 7–8, but each was a different meadow. Bodega Bay showed no monotone pattern. Do not infer recovery from this sequence.
* Responses are log(1 + summed count), detection and share among amphipods with assigned builder status (positive denominator only). Caprella, swimmers and 11 named taxa with at least 25 positive transects. Species selection uses the whole panel and comparisons are exploratory.

## Model

Use the undamped submerged hinge in [366](FLEX_366.md). Period T0 = 2π√(I/K), I = (ρsbd + ρπb²/4)L³/3, K = 4EI/L + (ρ−ρs)gbdL²/2. Use measured longest blade dimensions, 0.28 mm thickness and median of 86 independent-source EI keys. T is the median dominant period during strong hours or all valid hours when none are strong. The feature exp(−0.5(log2(T/T0)/0.5)²) peaks at one. This frequency proximity is not a resonance measurement. Neither damping nor plant motion was measured. The neutral density scenario gives 16/306 within half an octave, zero among the 145 strong-exposure transects. With blade density 950 instead of 1000 kg/m³ the latter becomes five. This makes the strong-wave matching hypothesis poorly identified.

Habitat controls include region, day of year, tidal level, shrimp indicator, log shoot density, length, width and transformed macroalgae and epiphytes. The wave baseline adds mean height and median dominant period. Sequentially add duration, peak, qualifying event and exponential recency with e-folding times 1, 3 and 7 days. A separate branch adds period proximity and its duration interaction to the exposure model. The full model combines both. Ridge penalty 5 with unpenalized intercept, standardized training predictors clipped at four SD and response predictions bounded. Average squared error equally by meadow. Hold out entire meadows or region-year combinations. A win requires MSE improvement >1e−10 to avoid floating-point ties.

| Added terms for Caprella log counts | Meadow holdout | Region-year holdout |
|---|---:|---:|
| Duration after mean waves | +1.4% | −19.9% |
| Peak after duration | −2.2% | −24.4% |
| Event after peak | −1.6% | −0.8% |
| Recency after event | −2.8% | −4.3% |
| Period proximity and interaction after peak | −2.1% | −4.5% |

Positive numbers indicate lower prediction error. For Ampithoe lacertosa the period terms gave +7.2% and +9.2%. Nearly all the site improvement came from proximity alone (+7.0%). The joint gain reversed under low EI (−1.4%) or positive buoyancy (−4.5%). Substrate motion cannot be established from these results.

## Independent checks on the sampling interval

* [Virnstein & Curran 1986](https://doi.org/10.3354/meps029279), Indian River Lagoon, Florida. Figure 3B, PDF page 5 at 144 dpi, filled symbols, y=613 at zero and 504 at 100. Five replicate artificial seagrass clumps per time. Approximate plotted means for Cymadusa compta peaked at day 8 and fell to about 30% of peak by day 16. This measures colonization of new habitat, not survival after waves.
* [Martin-Smith 1994](https://researchonline.jcu.edu.au/24116/2/02whole.pdf), Magnetic Island, Australia. Printed pages 110 and 116, figures 4.13B and 4.18A, 72 dpi. Experiment 2, nine plants per time. Read cleared-to-control mean ratios from y pixel differences. On day 2 caprellids reached about 2.6× control versus 0.58× for gammarids. Sargassum is a macroalga. No species-level or seagrass rate transfer. Digitized point estimates have plotting uncertainty. No replicate-level inference.
* If an initial deficit decays as 2^(−days/half-life), a hypothetical 1-day half-life leaves at most 7.9% of the initial signal at the nine surveys (median 1.4%). With 4 days it leaves at most 53% (median 35%). These are sensitivity scenarios. The controls show why monotonic recovery cannot be assumed.

[Wave extraction](https://github.com/zuizui0223/Tampa/actions/runs/52543091254) · [Verification](https://github.com/zuizui0223/Tampa/actions/runs/52544017445) · [Field results](../results/event368.json) · [Timing sensitivity](../results/recovery368.json)
