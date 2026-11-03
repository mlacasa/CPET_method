# R2 analysis sources and aggregate evidence

These materials connect the regional application and known-difference validation
to inspectable calculations. They preserve the analyses frozen in October and
November 2026. Neither this release nor its examples claim a new clinical study.

## What is included

| Material | Contents and use |
|---|---|
| `design/regional_specification.json` | Generators, seeds, scenarios, thresholds, support and uncertainty conventions |
| `design/repeatability_specification.json` | Six patterns, seven sampling profiles, repeated observations and decision rules |
| `source/core.py` | Frozen reconstruction, reference, region and regional-error operators |
| `source/regional_generator.py` | Exact extracted regional generators; template input dependency retained |
| `source/own_support.py` | Full-truth/own-support metric block used for the regional results |
| `source/bin_stability_engine.py` | Fully synthetic repeatability engine, including both evaluated procedures |
| `aggregates/own_support_replicates.csv` | 15,000 simulated JMBE response comparisons on their own available support |
| `aggregates/S_validation_all_metrics.csv` | 672 summaries of those metrics |
| `aggregates/regional_*` | Historical common-support comparison: metrics, 750 summaries and paired contrasts |
| `aggregates/repeatability/` | Synthetic latent-cluster metrics for all 42 conditions |
| Other aggregate tables | Cohort summaries, rule sensitivity, reference composition and figure summaries |
| `PROVENANCE.json` | Source run/file, transformations and SHA-256 of each selected evidence file |

Full-truth/own-support and common-support metrics have different denominators.
Do not substitute one for the other. The complete historical comparative outputs
are retained, including adverse and inconclusive conditions. Their inclusion
does not imply superiority or decide their placement in the manuscript.

## Run public calculations

From the repository root, install `python -m pip install ".[analysis]"`.
The frozen source uses NumPy's `trapezoid` (NumPy >=2.0); the reusable package
itself still supports NumPy >=1.24. Then run:

```bash
python validation/r2/reproduce_aggregates.py --output-dir r2_reproduced
python validation/r2/reproduce_aggregates.py --output-dir r2_replayed --replay-cases 0 11 17 22 41
```

The summary replay reads every archived simulation-level metric, recalculates
means, standard deviations, evaluable counts and Monte Carlo standard errors,
and checks the saved tables with absolute/relative tolerance 2e-9. It writes
new tables and a verification JSON without modifying archived evidence.

`--replay-cases` additionally regenerates synthetic observations from the frozen
seed and checks cluster-level outputs against the archive. Cases run at final
stage 1, with 12 observations per latent cluster. `--replay-units N` selects the
first N archived units per case (default 1); `--replay-units 0` runs all archived
units for the selected cases. Full replay takes longer. Case numbers are in the
design specification. This option can regenerate every synthetic cluster metric
without participant records; it does not rebuild every downstream presentation
table or the separate reference-bootstrap analysis.

## Restricted dependencies and provenance

Exact regeneration of the template-based regional simulation requires the
original record-level sampling coordinates, missingness and cohort labels.
`simulate_one(phase, scenario, rep, stage, ts)` retains this dependency explicitly:
`ts` maps record/phase keys to a dictionary with `diagnosis`, `x` and `y`; finite
positions of `y` define the native availability pattern. Invented templates can
exercise the generator but cannot reproduce the archived study estimates.

Clinical paired/reference figures, cohort summaries, composition sensitivity and
reference bootstrap require harmonised clinical records, audited markers and
the study's eligibility rules. Their selected aggregate tables are included for
inspection, not represented as independently reproducible from public data.
No individual trajectories, identifiers, physiological observations or native
sampling templates are published here. The synthetic illustration curves and
simulation metrics are generated responses, not patient trajectories.

The numerical function bodies are retained from their source snapshots. Imports
and explicit function inputs replace project-specific orchestration; these
changes are recorded in the provenance manifest. One internal illustrative
identifier was removed from the repeatability specification. Archived scientific
parameters and numeric result tables were not altered. Version 0.3.0's endpoint
fix is not backported into these historical operators or results.

The release assets provide separate analysis-source and aggregate-evidence ZIPs.
Extract both into the same directory to run `reproduce_aggregates.py`; the GitHub
repository already contains their combined structure at `validation/r2`.
