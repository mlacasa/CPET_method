# Regional comparison API

This optional layer follows independently constructed phase-specific trajectories.
The representation itself does not require a reference, a distance or a regional
analysis. All inputs to a comparison must share the exact grid and channel units.

```python
from cpet_skeleton import build_reference, compare_regions

# first and second are RecordRepresentation objects from transform_record.
paired = compare_regions(first.ramp["VCO2"], second.ramp["VCO2"],
                         tolerance=43.925, minimum_extent=5.0)
# cohort contains independently represented reference records.
reference = build_reference([r.ramp["VCO2"] for r in cohort],
                            minimum_contributors=24)
individual = compare_regions(reference, second.ramp["VCO2"],
                             tolerance=43.925, minimum_extent=5.0)
print(individual.regions, individual.coverage)
```

The numerical settings above illustrate the R2 VCO2 application; they are not
general clinical thresholds. For another channel, supply its own tolerance in
the channel units. Minimum extent uses coordinate units: percentage points of
attained Wpeak on ramp, seconds from the recorded anchor on recovery. The R2
recovery settings are 46.155 mL/min and 10 s. Comparing individual minus reference
does not measure a within-test rate of change or a derivative.

## Reference and support

`build_reference` requires an explicit integer minimum contributor count.
It returns the arithmetic mean, contributor counts, availability and the 25th/75th
percentiles of available member values. Member interpolation counts as available.
The mean and quartiles remain NaN below the required count; no interpolation is
added to fill missing reference values. Composition can vary across coordinates.
If constant membership is required, select a fixed eligible cohort before calling
the function. For internal comparisons, exclude the evaluated participant when
the study design requires an independent reference.

The IQR describes cohort dispersion; it is not a confidence interval, prediction
interval or normal range. The method does not establish clinical comparability
between the chosen individual and cohort.

`compare_regions` uses the intersection of finite, available values. Its
`supported_length` sums lengths of edges whose two endpoints are available.
`coverage` divides that sum by the full supplied grid extent. It differs from
node-count coverage and includes interpolated values already in the representation.
No additional interpolation or imputation takes place here.

## Regions

`find_regions(grid, difference, tolerance=..., minimum_extent=...)` is also
available for an existing difference array. It finds connected positive and
negative intervals strictly beyond the tolerance, using affine threshold
crossings between finite adjacent nodes. It keeps intervals of at least the
specified extent. A NaN or infinite value splits support; a sign reversal does
not form one signed region. Numerical merge conventions match the frozen R2
operator (documented in its source).

| Region field | Meaning |
|---|---|
| `sign` | +1 above reference/first test, -1 below |
| `start`, `end`, `length` | Interpolated boundaries and extent in coordinate units |
| `mean_difference` | Signed integral divided by retained extent, in channel units |
| `area` | Signed integral, in channel units times coordinate units |
| `left_censored`, `right_censored` | A boundary imposed by available support rather than an observed threshold crossing |

Zero regions with adequate support differs from zero regions with no support;
inspect `jointly_defined`, `supported_length` and `coverage`. Boundary decimals
are computational coordinates, not measurement precision. Region extent and
magnitude answer different questions: smoothing can attenuate a brief feature
even when part of its location remains identifiable. Parameters require
sensitivity analysis for a substantive application. Repeated selection under
synthetic perturbations is not clinical test-retest validation.
