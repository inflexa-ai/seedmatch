"""The two-sample tests of an ECDF comparison, the PR and ROC curves, and the benchmark."""

from seedmatch.stats.benchmark import Benchmark, benchmark_predictions
from seedmatch.stats.curves import PrCurve, RocCurve, pr_curve, roc_curve
from seedmatch.stats.dts import dts_test
from seedmatch.stats.ecdf import EcdfTest, EcdfTestResult, assign_groups, ecdf_test
from seedmatch.stats.ks import ks_test
from seedmatch.stats.types import Alternative, PValueMethod, TwoSampleResult
from seedmatch.stats.wasserstein import (
    NormalizedWasserstein,
    WassersteinAreas,
    normalized_wasserstein,
    wasserstein_areas,
    wasserstein_difference,
)
from seedmatch.stats.wilcoxon import wilcoxon_test

__all__ = [
    "Alternative",
    "Benchmark",
    "EcdfTest",
    "EcdfTestResult",
    "NormalizedWasserstein",
    "PValueMethod",
    "PrCurve",
    "RocCurve",
    "TwoSampleResult",
    "WassersteinAreas",
    "assign_groups",
    "benchmark_predictions",
    "dts_test",
    "ecdf_test",
    "ks_test",
    "normalized_wasserstein",
    "pr_curve",
    "roc_curve",
    "wasserstein_areas",
    "wasserstein_difference",
    "wilcoxon_test",
]
