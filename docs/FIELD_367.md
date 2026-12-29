# 367 | Can wave history predict Caprella outside the fitted meadow?

Adding paired height and period in the preceding week improved predictions of relative abundance in held-out meadows. The modeled moving-blade drag ratio supplied no consistent additional accuracy. Wave history does not establish a causal effect of retention.

## Field join

[Historical NDBC](https://www.ndbc.noaa.gov/data/historical/stdmet/) records were grouped by Pacific local day using the v365 station assignments. Windows are the seven calendar days before the survey, survey day and seven days after. For finite valid WVHT and DPD use mean significant wave height and median dominant period. The latter is the period at peak spectral energy. APD is an alternative. Incomplete records remain partial. From 45 site-dates with observations, 39 matched the field panel and covariate requirements. Four NE Pacific regions, 2019–21, 21 meadows, 223 transect visits. Bodega Bay 69, Oregon 28, San Diego 75 and Washington 51. Oregon has only 2021 here. The 14 meadows surveyed in multiple years support 183 visits. No independent Atlantic replication.

Use the [transect metrics](https://github.com/lillian-aoki/EelgrassEpifaunaDisease/tree/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input) and [epifauna](https://github.com/kskoehler10/Epifauna-group/tree/feaa0d661a244987dc9a890685e6508856e17a7b) in the existing scripts. Caprella californica, laeviuscula and penantis occurred in 85, 65 and four visits. C. mutica was absent. Occurrence is detection of any included Caprella. Share is their summed count divided by counts of all amphipods assigned tube status, omitting zero denominators (209 visits, 178 repeated-meadow visits). This is relative abundance, not absolute density. Per-species fits include zeros outside occupied regions. Swimmers are a separate comparison.

## Blocked prediction

Penalized fractional logistic regression, slopes penalized by 5, predictor scaling learned within training folds. Mean squared error averaged first by meadow then equally across meadows. Positive values in the table are relative error reductions after adding both weekly wave variables to the habitat model. Controls include log shoot density, blade length and width, transformed macroalgae and epiphytes, shrimp detection, tidal level and region for new meadows or meadow for held-out years. Hold out complete calendar years across repeated meadows, not a prospective forecast. Calendar-adjusted models add a linear day of year.

| Test | Detection | Share |
|---|---:|---:|
| Unseen meadow | +4.6% | +12.4% |
| Unseen meadow with survey date | +3.7% | +13.1% |
| Held-out year | −2.2% | −3.1% |
| Held-out year with survey date | −3.6% | +6.5% |

In date-adjusted unseen-meadow tests, period alone improved share accuracy by 10.1%, height alone by 6.8%. Together 13/21 meadows improved. Each regional mean share error declined in the primary test. When an entire region was withheld only Oregon and Washington improved. Detection improvement was sensitive to San Diego. Species results differed, with new-meadow share performance declining for C. californica and improving for C. laeviuscula.

The primary 199 shuffles of paired heights and periods among site-dates within region-year gave one-sided empirical p = 0.020 and 0.010 for detection and share. These are exploratory, not multiplicity corrected. Nearby dates and overlapping windows may violate exchangeability. Same-day and subsequent-week waves changed date-adjusted unseen-meadow share accuracy by +0.8% and −2.9%. For held-out years the subsequent week improved share accuracy by 11.7%, exceeding the preceding week. Seasonal and spatial structure remain plausible.

## Mechanics check

Forcing amplitude is a scenario scaling of πH/T by 0.25 (also 0.1 and 0.5). Regional buoys are not local current meters. 30 of 39 weekly periods exceed 5 s, beyond the v366 flume range. The v366 rod uses local blade dimensions, a common 0.28 mm thickness and median EI from independent keys. No local EI or animal force. Only 144 of 223 visits passed motion checks in the main scenario. Include the same validity flag in both comparison models and set invalid log drag ratios to zero. Adding the tip ratio raised new-meadow detection and share errors by 0.7% and 0.8%, respectively. Restricting to valid rows did not rescue this comparison. Stronger assumed exposure can change the sign. This screen cannot discriminate substitution from complementarity.

[Wave archive](https://github.com/zuizui0223/Tampa/actions/runs/52541091944) · [Field verification](https://github.com/zuizui0223/Tampa/actions/runs/52541704925) · [Timing verification](https://github.com/zuizui0223/Tampa/actions/runs/52541871531) · [Primary results](../results/field367.json) · [Timing results](../results/timing367.json)
