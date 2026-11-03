# Verification of version 0.3.0

Checked locally on **3 November 2026**, on Windows, before publication. This is
software verification, archived-result replay and an old/new regression check;
it is not new clinical validation. Machine-readable results and test logs are in
[verification/2026-11-03](verification/2026-11-03).

## Installation and software checks

A fresh isolated virtual environment installed the package as a regular wheel.
Imports resolved to its `site-packages`, and `pip check` passed.

| Environment | Python | NumPy | pandas | Matplotlib | Tests |
|---|---|---|---|---|---|
| Existing environment, source import | 3.14.6 | 2.5.1 | 2.3.3 | 3.11.1 | 37 passed |
| New environment, installed wheel | 3.14.6 | 2.5.4 | 3.1.0 | 3.11.2 | 37 passed |

The 24 existing tests are retained. Five new tests cover exact native ramp and
recovery endpoints, different absolute time origins and actual out-of-domain
observations. Eight cover regional crossings, sign, extent, gaps, censoring,
reference counts/masks, orientation, coverage and invalid inputs. The defect was
reproduced on 0.2.1 before correction: decimal workload or time arithmetic could
place an exact endpoint just above the grid, losing its support. The fix preserves
native equality without widening the accepted domain.

Declared Python >=3.10 and package NumPy >=1.24 support are compatibility targets;
this check does not certify every version or platform. Frozen analysis sources
use NumPy >=2.0. [constraints-verified.txt](constraints-verified.txt) records the
current installed example environment, not a universal lockfile.

## Restricted-input regression and regional operator

Old and new representation implementations were compared on the same harmonised
120 study records and 17 channels, using the archived markers and default grids.
All **4,080 phase/channel trajectories** had identical values and availability
masks: no changed ramp or recovery values. This checks the impact of the numeric
endpoint fix on those inputs; it does not revalidate the clinical interpretation
or rerun the historical simulations. Only aggregate concordance counts are
published; the clinical inputs remain restricted.

The new regional operator matched the frozen R2 operator on 100 synthetic
signals containing both signs and missing positions (absolute tolerance 1e-9,
relative tolerance 1e-12). These are operator checks, not independent analytical
ground truth. Contract tests separately check exact known crossings and integrals.

## Examples and notebook

All three scripts completed: the original seeded example, unequal-duration
example and new regional example. The original VCO2 RMS values remain
32.95382346049664 (91 ramp positions) and 33.627998383469894 (36 recovery positions).
The unequal-duration export ZIP passed integrity checks and contains 19 files.
The regional example generated paired/reference CSVs, JSON summaries and two
four-panel PDF/PNG figures; the paired figure was inspected visually.

All seven notebook code cells executed without errors in the isolated local
kernel, using the documented local-package override before tag publication.
Every exported CSV matched the standalone unequal-duration example. The published
notebook has cleared outputs and defaults to tag `v0.3.0`. **Execution in an
actual Google Colab runtime and its download branch remain untested.**

## R2 evidence replay

The public replay regenerated and checked all **672 own-support summaries** from
15,000 simulated response comparisons and all **750 historical common-support
summaries** from 31,250 method-level rows. Absolute and relative tolerance were
2e-9, allowing for archived CSV precision. This verifies aggregation of saved
metrics; it is not regeneration of the restricted-template experiment.

Five synthetic latent clusters were regenerated from their seeds: cases 0, 11,
17, 22 and 41, final-stage unit 0, with 12 repeated observations each. All
archived cluster metrics matched at the same tolerance. These cover a null
control, high noise, sparse brief features, near-tolerance changes and a sign
reversal with a plateau. Engine checks also passed for fast/standard bin medians
and perfect, empty, wrong-sign and null repeat selections. The full 42-condition
simulation was not rerun. Frozen core numerical checks and the own-support metric
wrapper were exercised successfully.

Run the checks from the repository root:

```bash
python -m pip install ".[tutorial,analysis]"
python -m pip check
python -m unittest discover -s tests -v
python examples/synthetic_example.py --output-dir example_output
python examples/unequal_duration_example.py --output-dir unequal_duration_output
python examples/regional_comparison.py --output-dir regional_output
python validation/r2/reproduce_aggregates.py --output-dir r2_replayed --replay-cases 0 11 17 22 41
```

## Historical records

The [0.2.1 verification](docs/VERIFICATION_0.2.1.md),
[0.2.0 verification](docs/VERIFICATION_0.2.0.md), and existing reconstruction
evidence retain their original scope and dates. R2 source/result hashes and any
publication transformations are in [its provenance](validation/r2/PROVENANCE.json).
No historical result table is replaced by the new package's output.
