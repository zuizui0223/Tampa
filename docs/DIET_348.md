# 348 | Does the association with macroalgal biomass track Ulva consumption specifically?

Ulva intake had the strongest single-food association with local responses and improved prediction for six of nine held-out species. A specific advantage beyond general consumption remains uncertain. The pattern weakened at transect scale and did not improve the prediction for Aoroides columbiae.

[Analysis](../analysis/348_diet.py) · [Data and results](../results/diet348.json) · [Actions](https://github.com/zuizui0223/Tampa/actions/runs/52453751412) · [Survey and species filters](FOOD_347.md)

## Measurements

[Best and Stachowicz 2013](https://doi.org/10.1371/journal.pone.0057550), [Figure S1](https://doi.org/10.1371/journal.pone.0057550.s001), CC BY. The rounded means were read from panels A, D–K. The supplement SHA256 is a37cb0dfdf56fbab1db1241607ecc9cb52c2adbfa8f13c630a00edf18b9258f7. The workflow uses the transcribed values. Non-significant assays are shown as zero in that figure. Rates for Ulva, eelgrass and eelgrass detritus are wet mg per individual per day. Epiphyte intake uses micrograms of chlorophyll a per individual per day. These separate no-choice trials cannot establish preference when foods co-occur. Seasonal carbon and nitrogen isotope values are in per mil. Tube status is from the published behavior data. The fixed nine-species panel excludes genus-only records.

For 481 quadrat pairs across six regions, estimate 28 species–region slopes of log2(count + 0.5) against log2(1 + macroalgal wet g), holding eelgrass wet mass and transect fixed. Fit regional intercepts and tube status, weighting species equally in total. Each feeding rate is log1p transformed and standardized across the nine species before comparison. U, E, D and P denote Ulva, eelgrass, detritus and epiphytes. Partial R² measures reduction in remaining weighted variation of slopes, conditional on the other predictors.

## Food comparisons

Permute whole profiles within tube classes (6! × 3! = 4,320), keeping observed ranges and cross-food covariance. For family-wise adjustment compare each observed partial R² with the largest of the four in each permutation. These are exploratory species-label tests assuming exchangeability within tube classes.

| Single food | Partial R² | Nominal p | Max-four p |
|---|---:|---:|---:|
| Ulva | 0.384 | 0.033 | 0.094 |
| Epiphytes | 0.344 | 0.074 | 0.151 |
| Detritus | 0.266 | 0.097 | 0.288 |
| Eelgrass | 0.122 | 0.322 | 0.609 |

In the joint model the mean of all four standardized rates has partial R² 0.323 and the Ulva versus other-three contrast has partial R² 0.128. The latter slope is +0.069 (meadow jackknife 95% interval −0.159 to +0.298), conditional on the species panel. Tube status accounts for 0.060 partial R². These values are not additive. The contrast is positive after each species, genus and region deletion but negative at transect scale (−0.046). It measures relative performance under a chosen standardization. No dietary proportion was inferred.

## Transfer and isotopes

Hold out all rows for one species and predict its observed regional slopes using remaining species. Average squared errors within each species, then average across species and take the square root. Region and tube status are always included. The fixed panel and standardization were retained. This checks internal transfer to other species using the same survey sites.

| Added traits | Paired RMSE | Transect RMSE |
|---|---:|---:|
| None | 0.1072 | 0.2340 |
| Ulva | 0.0828 | 0.2500 |
| Epiphytes | 0.0888 | 0.2559 |
| Four-food mean | 0.0937 | 0.2472 |
| Mean and Ulva contrast | 0.0997 | 0.3197 |

The Ulva model reduced paired RMSE by 22.8%. Ampithoe lacertosa supplied over half the net squared error reduction. Prediction worsened for A. valida, Grandidierella japonica and Aoroides columbiae. The latter has species-level observations only in Bodega Bay.

For Bodega Bay only, average the two seasonal isotope means (winter 2009 and summer 2010) and compare ranks with later local slopes across nine species. Spearman correlations were +0.30 for δ13C and +0.33 for δ15N. Source mixtures, trophic enrichment, timing and geographical variation preclude assigning these signatures to Ulva intake. The six-region survey did not measure local intake or tube composition.
