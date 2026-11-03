# Changelog

## 0.3.0 - 2026-11-03

- Add cohort-reference construction and signed regional comparisons with explicit
  contributor counts, finite-edge support, affine boundaries, magnitude and censoring.
- Add a self-contained synthetic paired/reference example with CSV, JSON and PDF/PNG outputs.
- Preserve exact native endpoint equalities before coordinate-domain filtering.
  A 100% peak or recorded recovery horizon can otherwise round just above the
  grid. Actual out-of-domain coordinates remain excluded; no tolerance expands
  the accepted native domain.
- Add five endpoint regressions and eight regional contract tests.
- Publish frozen R2 generators, specifications, aggregate evidence and provenance,
  with public summary replay and synthetic repeatability replay. Keep original
  comparative results and restricted-template dependencies explicit.
- Update documentation, recorded-anchor terminology and the tagged notebook.
  Earlier software tags and historical result tables remain unchanged.


## 0.2.1 — 2026-10-03

- Assign bins by integer index and use validated grid centres, preventing a
  decimal endpoint such as 0.3 from being discarded through multiplication
  roundoff. Preserve native-domain exclusion, ties-to-even, medians, the
  two-occupied-bin rule, internal interpolation and support meanings.
- Add four decimal-grid regressions; retain the 20 existing tests and unchanged
  original seeded example. Record nominal-grid comparisons with 0.2.0.
- Add a self-contained, tagged-version notebook and an unequal-duration example
  with explicit ramp/recovery plots, masks, known differences, absent recovery
  and downloadable CSV/matrix exports.
- Publish selected historical reconstruction definitions, code and aggregate
  results with provenance and exact restricted-input limitations; no rerun of
  the manuscript experiment or clinical concordance is claimed.
- Shorten the README path to first execution; retain the detailed method
  contract and historical verification in secondary documentation. Keep
  under-review status, pending license and actual-Colab limitation explicit.


## 0.2.0 — manuscript revision

- Use a single centred arithmetic moving mean (five positions by default),
  restoring the original channel mask, instead of a rolling median.
- Infer recovery strictly after the audited peak. Return an unavailable phase
  when no transition exists; remove the peak fallback.
- Require two occupied bins and exclude out-of-domain native coordinates before
  rounding. Retain bin medians and bounded linear interpolation.
- Reject ambiguous duplicate times, invalid structural data and unsupported grid
  shapes. Provide explicit protocol anchors, threshold configuration and an
  option to retain declared recovery absence without inference.
- Preserve independent record processing and native channel units. Clarify
  optional full-grid paired summaries and their support requirements.
- Add contract tests, inspectable synthetic CSV/JSON outputs and installation,
  input/output, citation and release documentation.

This changes numerical behaviour relative to 0.1.0; it is not a cosmetic update.

## 0.1.0

Initial local methodological skeleton; not a published release.
