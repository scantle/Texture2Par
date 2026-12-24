# Migrating cokriging models from Texture2Par 2.0.x to 2.1

Texture2Par 2.1 uses the KrigeKit/libkriging engine for kriging and cokriging. This is a methodological and numerical update, not a bit-for-bit replacement of the 2.0.x interpolation implementation. Users should expect cokriging results to change, even when input datasets and variograms are unchanged.

## Summary

For new models, the 2.1 cokriging formulation is recommended. It does not apply the legacy negative-weight clipping and joint renormalization used by 2.0.x when `CORRECT_WEIGHTS` was enabled.

For an existing calibrated model:

1. Archive the 2.0.x executable, inputs, outputs, and log needed to reproduce the historical model.
2. Run 2.1 with both `CK_MEAN_MODE LIBKRIGING` (the default) and `CK_MEAN_MODE GLOBAL`.
3. Compare texture and derived hydraulic-property fields spatially, not only with domain-wide summary statistics.
4. Choose a mean mode using the comparison below. Neither is best for every dataset.
5. Revisit calibration if the 2.0.x texture or parameter fields were part of a calibrated groundwater model.

`GLOBAL` uses the 2.0.x mean treatment; it is not a complete 2.0.x numerical compatibility mode.

## Cokriging weight constraints

Traditional ordinary cokriging uses two unbiasedness constraints: the primary weights sum to one and the secondary weights sum to zero. Texture2Par, in both 2.0.x and 2.1, uses the single-constraint form instead, in which all primary and secondary weights together sum to one (Goovaerts, 1997, sections 6.2.3 and 6.2.4). That form is unbiased only when the primary and secondary means are equal, which is why a mean treatment is needed. Individual primary or secondary weights may legitimately be negative.

When `CORRECT_WEIGHTS` was enabled, the 2.0.x implementation could:

1. replace negative primary and secondary observation weights with zero; and
2. renormalize all remaining observation weights together to sum to one.

That operation can be useful as an empirical smoothing rule, but it no longer represents the cokriging solution: the weights still sum to one, but they are not the weights that minimize the estimation variance.

Texture2Par 2.1 therefore does not apply `CORRECT_WEIGHTS` to multivariable cokriging. The program writes a warning when `CORRECT_WEIGHTS` is requested for a cokriging model. The option remains available for univariate kriging, where clipping and renormalizing one set of weights has a different interpretation.

This change is commonly the largest reason that a 2.1 cokriging result differs from its 2.0.x counterpart. It is intentional and is considered the more rigorous default formulation.

## Cokriging mean modes

Texture2Par 2.1 recognizes the following main-input options:

```text
CK_MEAN_MODE LIBKRIGING
CK_MEAN_MODE GLOBAL
CK_MEAN_MODE NONE
```

`LIBKRIGING` and `GLOBAL` differ in what each secondary value is compared with:

| | `LIBKRIGING` (local means) | `GLOBAL` (overall means) |
|---|---|---|
| Compares each secondary value with | the average of the secondary points used at that location | the overall secondary mean |
| Larger trends in the secondary data | can be hidden, especially where data are dense | kept |
| Main risk | the secondary data have little effect | shifts unrelated to the primary variable, such as salinity or depth effects in AEM data, are read as real |
| Assumes | the average primary value nearby is well known | both datasets represent the same area, with the same relationship everywhere |

Try both. Compare the results as maps, and against held-out wells where possible. It also helps to run ordinary kriging without the secondary data: if the `LIBKRIGING` result looks the same, the local means are hiding most of the secondary information.

### `LIBKRIGING`

This is the default mode. It uses the KrigeKit/libkriging mean treatment: at each target, the secondary values are shifted by the difference between the averages of the primary and secondary points used there.

Where the secondary data are dense, the points used at a target can all be close together and nearly equal. The shift then removes most of their signal, and the result approaches ordinary kriging of the primary data alone.

The bundled libkriging does not apply the local mean correction when simulating, so with `SGSIM` this mode does no standardization and the results are biased when the primary and secondary means differ. Texture2Par writes a warning. Use `GLOBAL` for cokriged simulation.

### `GLOBAL`

This mode was first released as `LEGACY_STANDARDIZED`. Both names work and give the same result.

This mode shifts each secondary dataset so that its global mean is aligned with the primary dataset mean before interpolation, following the historical Texture2Par convention. This is the standardized ordinary cokriging estimator of Goovaerts (1997, Eq. 6.41), with the stationary means estimated from the data.

It is useful when the secondary data show trends across the model that the primary data are too sparse to resolve, and when comparing a migrated model with archived 2.0.x results.

It assumes that both datasets represent the same area. The difference between the global means may reflect real differences in location, depth, or support, and this mode removes it. If the secondary data cover only part of the model, or their level changes for reasons unrelated to the primary variable, consider correcting them first.

Because `GLOBAL` still uses the 2.1 constrained cokriging weights, it will not exactly reproduce a 2.0.x run that used legacy corrected weights.

### `NONE`

This mode uses secondary values as given, with no shift. It is the single-constraint estimator of Goovaerts (1997, Eq. 6.35 to 6.37), which is meant for primary and secondary data that measure the same attribute and have equal means. Use it only when the secondary data have already been converted to estimates of the primary variable, for example AEM resistivity converted to coarse fraction. The variograms must be fitted to the converted values.

Values in other units, such as raw resistivity, give strongly biased results in this mode. Texture2Par writes a warning when the secondary mean differs from the primary mean by more than one primary standard deviation, taken from the variogram sill.

## Data locations outside the model mesh

Version 2.1 uses a newer deterministic grid-search implementation. Observations inside the mesh retain a geometrically defined element or cell. An observation outside the mesh but permitted by `MAX_OUTSIDE_DIST` can be equidistant from multiple boundary elements, making its assignment geometrically ambiguous.

Models that use outside-mesh observations—particularly vertically averaged AEM data, for which the selected element supplies model-layer elevations—should review their locations and resulting layer averages during migration. Prefer observations inside the model domain or use a documented preprocessing rule rather than relying on search order to resolve an exact boundary tie.

## Missing well identifiers

Version 2.1 initializes output location identifiers for missing or discontinuous well numbers. This prevents an uninitialized element number from appearing in layer-averaged diagnostic output for a missing well. The correction affects diagnostic bookkeeping rather than the interpolation result for valid observations.

## Recommended interpretation of changed results

A difference from 2.0.x is not, by itself, evidence that the 2.1 result is incorrect. Evaluate the migrated model using:

- cross-validation or held-out observations;
- bias and error statistics appropriate to the modeled variables;
- maps and vertical sections of residuals and parameter changes;
- groundwater-model calibration and predictive behavior; and
- sensitivity to the available cokriging mean modes.

For final reporting, record the Texture2Par version, `CK_MEAN_MODE`, interpolation method, variogram file, and whether `CORRECT_WEIGHTS` was requested.

## References

- Goovaerts, P. (1997). *Geostatistics for Natural Resources Evaluation*. Oxford University Press.
- [Texture2Par method paper](https://doi.org/10.1016/j.envsoft.2025.106372)
- [DWR Basin Characterization Tools](https://data.ca.gov/@california-department-of-water-resources/dwrs-basin-characterization-tools-bctools)
- [KrigeKit repository](https://github.com/ougx/krigekit)
- [KrigeKit v0.3.2 preprint](https://doi.org/10.5194/egusphere-2026-5708)
- [Probabilistic multi-texture AEM application](https://doi.org/10.1029/2025WR042695)
