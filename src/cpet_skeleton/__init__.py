"""Public interface for the CPET functional-representation skeleton."""

from .paired import PairedDiscrepancy, compare_records, compare_trajectories
from .regional import CohortReference, RegionalComparison, build_reference, compare_regions, find_regions
from .representation import (
    PhaseMarkers,
    RecordRepresentation,
    SupportedTrajectory,
    infer_recovery_anchor,
    transform_record,
)

__all__ = [
    "CohortReference",
    "RegionalComparison",
    "build_reference",
    "compare_regions",
    "find_regions",
    "PairedDiscrepancy",
    "PhaseMarkers",
    "RecordRepresentation",
    "SupportedTrajectory",
    "compare_records",
    "compare_trajectories",
    "infer_recovery_anchor",
    "transform_record",
]
