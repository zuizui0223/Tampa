# 372 | Does within-meadow habitat variation buffer amphipod turnover?

**No consistent buffering across years.** Detecting conspecifics elsewhere in a meadow was informative in v371. The dispersion of the measured habitat variables does not explain that pattern convincingly. No animal movements or extinctions were observed directly.

## Observational contrasts

Reuse the v371 input panel and prior-year regional species eligibility. The two annual transitions are 2019→2020 and 2020→2021. “Gain” means positive following zero at a matched transect code. “Loss” means zero following positive. Both depend on detection. Habitat fields are v358 BladeAreaMean, DensityShootsMean, EpiphytePerAreaMean × 1,000 and average macroalgal wet mass in grams. Blade area is the reported mean blade measure, not total meadow leaf surface.

For each field take log(1+x) and compute the sample SD among at least three transects per meadow-year. This measures dispersion, without information about the spatial order of patches. Standardize SD across eligible rows per endpoint. Adjust jointly for all four SDs, focal levels, meadow means, tidal band, sampling effort, log prior focal count, and log abundance and presence elsewhere in the same meadow and in other surveyed regional meadows. The linear probability models include species × region × transition fixed effects and give each meadow-year equal total weight per endpoint.

Pooled across 25 meadows, 5 regions and 21 eligible species. Oregon lacks epiphyte data in 2020 and contributes only the first transition to this model. SD slopes below are percentage point differences per one SD of the dispersion measure. Brackets give the exploratory max-statistic reference probability across four habitat terms within each endpoint, using 9,999 meadow-level random signs on residualized contributions under the joint null. These are approximate with few independent meadows. They do not adjust across all sensitivity analyses.

| Dispersion | Gain (205/1,197) | Loss (225/616) |
|---|---:|---:|
| Blade area | +5.94 [.078] | −3.50 [.911] |
| Shoot density | −2.70 [.602] | −0.81 [.997] |
| Epiphytes | +5.33 [.381] | +15.78 [.006] |
| Macroalgae | +0.60 [1.000] | −0.82 [.986] |

Blade SD and gain have positive pooled slopes upon deleting any single region, species or site. The estimate changes from +8.80 to +1.34 points across transitions, and to −9.33 with meadow fixed effects. Epiphyte SD and loss change from +12.80 to −7.73 across transitions. Omitting the focal line from the SD gives +8.16 for the pooled epiphyte association (adjusted reference probability .274). Each refit standardizes within its own panel. These are stability checks rather than a formal interaction test.

## Predictions

Train ridge logistic models for each endpoint on the first transition. Remove the test meadow from training responses and training donor and eligibility calculations. Forecast the second transition using previous surveys at the test meadow. The reference includes species and region indicators, habitat levels and means, survey effort, tidal band and the prior conspecific predictors. Compare adding four dispersion terms jointly. Scores are mean squared probability errors averaged equally over meadows. Lower is better. Each constant uses the training prevalence.

| Panel | Endpoint | Constant | Reference | With dispersion |
|---|---|---:|---:|---:|
| Four variables, 19 test meadows across BB, BC, SD and WA | Gain | .1551 | .1532 | .1676 |
| Same panel, 18 with prior detections | Loss | .2346 | .2189 | .2504 |
| Three variables without epiphytes, five regions | Gain | .1711 | .1731 | .1749 |
| Same three variables | Loss | .2472 | .2873 | .2804 |
| Follow-up after v370 wave window, 8 BB/OR sites, three variables | Gain | .1960 | .2061 | .2260 |
| Same follow-up | Loss | .2544 | .3951 | .3514 |

The main test spans 102 transect codes and 17 eligible species. Of 107 positive→zero histories with a matched 2019 observation, 33 were positive in 2021. Adding dispersion increased their error from .2150 to .2412. Absolute improvements in the two main endpoints have meadow-bootstrap intervals spanning zero. The follow-up loss improvement over the covariate model still leaves more error than the constant. Wave windows come from regional buoy histories in v368 and do not identify the cause of annual turnover.

## Reproduction

Run analysis/372_patch.py using the workflow environment. The [GitHub Actions run](https://github.com/zuizui0223/Tampa/actions/runs/52555269182) compares results/patch372.json and uploads forecast372.csv and patch372.json. Effects arrays contain slope, raw and adjusted reference probabilities, minimum and maximum region-omission slopes. Single species and site omissions follow blade, density, epiphytes and macroalgae order. Model comparisons include alternate penalty, region exclusion, water-path supply and focal exclusion. Forecast rows overlap within meadows. The 4,999 bootstrap draws resample scored sites without refitting models.