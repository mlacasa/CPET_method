# Protocol-aware CPET functional representation

Transform irregular breath-by-breath **cardiopulmonary exercise testing (CPET)**
records of different durations into comparable ramp and recovery trajectories.
Ramp uses percentage of each record's attained peak workload (%Wpeak); recovery
uses seconds from its **recorded recovery anchor**. Channel amplitudes retain
their original units. Availability masks distinguish occupied bins from internal
interpolation.

**Minor revision requested** by the *Journal of Medical and Biological
Engineering* (JMBE) on 16 December 2026. A final decision is pending.

The manuscript uses [v0.3.0](https://github.com/mlacasa/CPET_method/releases/tag/v0.3.0)
for phase mapping and regional comparisons. This version also corrects a
rounding issue that could discard an exact native phase endpoint.
See [manuscript and software status](RELEASE.md) for the version, citation
and reuse terms.

## Install and run

Python >=3.10; NumPy >=1.24 and pandas >=2.0. Matplotlib is needed for examples.

```bash
git clone --branch v0.3.0 https://github.com/mlacasa/CPET_method.git
cd CPET_method
python -m venv .venv
```

Activate with `source .venv/bin/activate` on Linux/macOS or
`.\.venv\Scripts\Activate.ps1` in Windows PowerShell, then:

```bash
python -m pip install ".[tutorial]"
python -m unittest discover -s tests -v
python examples/unequal_duration_example.py --output-dir unequal_duration_output
python examples/regional_comparison.py --output-dir regional_output
```

Both examples generate invented data locally; no clinical records or credentials
are required. Reusing an output directory replaces its generated files.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mlacasa/CPET_method/blob/v0.3.0/notebooks/CPET_method_tutorial.ipynb)

The [representation tutorial](notebooks/CPET_method_tutorial.ipynb) installs the
tagged version, illustrates four/eight-minute ramps and recovery, and exports
matrices, masks and plots. Local execution is documented in
[verification](VERIFICATION.md); execution in an actual Colab runtime is pending.

## Inputs and representation

Supply one harmonised pandas `DataFrame` per record, with unique finite `time_s`,
finite `workload_w` and named numerical channels. Supply audited ramp onset,
peak time, positive peak workload and a recovery anchor or an explicit transition
rule. Perform device harmonisation and physiological quality control upstream;
retain missing channel values as NaNs at their native breath positions.

Processing is phase segmentation, phase coordinates, a centred five-position
mean, nearest-bin medians, then internal linear interpolation between at least
two occupied bins. There is no endpoint extrapolation or internal gap-length
limit. Default grids are **101 ramp positions** (0-100 %Wpeak, 1 percentage point)
and **37 recovery positions** (0-180 s, 5 s). A grid position is a candidate
coordinate, not a guarantee of measurement or availability.

| Output | Meaning |
|---|---|
| `values` | Values in original channel units; NaN when unavailable |
| `defined` | Available represented positions, including interpolation |
| `observed_bin` | Available positions supplied by occupied-bin summaries |
| `interpolated` | Available positions estimated between occupied bins |

An occupied bin already includes smoothing and aggregation; it is not a raw
measurement. Equal %Wpeak does not guarantee equal watts or physiological state.
Recovery anchors require comparable event definitions. See the
[method contract](docs/METHOD.md) for parameters, masking and marker rules.

## Regional comparisons

Use `compare_regions(first, second, tolerance=..., minimum_extent=...)` on two
represented trajectories. The difference is always **second minus first**:
CPET2 minus CPET1, or individual minus reference. `build_reference` constructs
a pointwise cohort mean, contributor counts and interquartile range (IQR).

The result locates signed regions beyond the supplied tolerance and minimum
extent, with start/end coordinates, extent, signed mean difference, signed area,
support-boundary flags and joint coverage. Region extraction adds no interpolation.
Unavailable adjacent edges split regions. Tolerances are analytical conventions,
not significance tests or diagnostic cutoffs. A cohort reference is not
automatically a healthy or normative reference.

The [regional example](examples/regional_comparison.py) exports two four-panel
figures, trajectories, region tables and support summaries. See the
[regional API and interpretation](docs/REGIONAL.md) and
[example guide](docs/EXAMPLES.md).

## Evidence and reproducibility

| Material | Scope |
|---|---|
| [Current verification](VERIFICATION.md) | Software tests, installed-package checks, examples and regression checks |
| [R2 analysis and aggregate evidence](validation/r2/README.md) | Frozen regional/repeatability sources, specifications, simulation metrics, selected cohort aggregates and SHA-256 provenance |
| [Earlier reconstruction study](validation/README.md) | Original definitions, frozen code and aggregate results; restricted inputs identified |
| [Changelog](CHANGELOG.md) | Versioned changes and historical verification |

For the frozen R2 analysis, NumPy >=2.0 is required (separate from the package's
NumPy >=1.24 minimum):

```bash
python -m pip install ".[analysis]"
python validation/r2/reproduce_aggregates.py --output-dir r2_reproduced
python validation/r2/reproduce_aggregates.py --output-dir r2_replayed --replay-cases 0 11 17 22 41
```

The first command regenerates summaries from archived simulation-level metrics.
The second also regenerates one fully synthetic repeatability cluster per listed
condition. Exact replay of the template-based regional experiment and clinical
figures requires restricted inputs; these are not included. Historical results
retain their original operators and are not silently recomputed with later fixes.
The teaching examples are separate from the manuscript's clinical illustrations.

## Citation and feedback

[CITATION.cff](CITATION.cff) identifies this software version. Report version and
Git commit. Report bugs with a minimal synthetic example, dependency versions,
and expected versus observed behaviour. Do not post clinical records or
participant identifiers.
