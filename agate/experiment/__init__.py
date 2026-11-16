"""
Two-source experiment analysis.

This package adds a small, native agate facility for analysing experiments
whose data arrives from two sources: exposures (which arm a unit entered, and
when) and conversions (whether a unit converted, and when).

The entry point is :class:`.TwoSourceAnalysis`::

    import datetime
    from agate.experiment import TwoSourceAnalysis

    analysis = TwoSourceAnalysis(conversion_window=datetime.timedelta(days=7))

    analysis.add_exposures([
        {
            'record_id': 'e1',
            'unit_id': 1,
            'exposure_id': 'a',
            'exposed_at': '2026-01-01T00:00:00',
            'group': 'control'
        },
        {
            'record_id': 'e2',
            'unit_id': 2,
            'exposure_id': 'b',
            'exposed_at': '2026-01-01T00:00:00',
            'group': 'treatment'
        }
    ])

    analysis.add_conversions([
        {'record_id': 'c1', 'unit_id': 1, 'converted_at': '2026-01-02T00:00:00', 'success': True}
    ])

    result = analysis.analyze('2026-01-10T00:00:00')

    result.units          # a native agate Table, one row per unit
    result.sample_sizes   # (control_n, treatment_n)
    result.conversion_rates
    result.difference
    result.z
    result.p_value

The rules are:

* a unit's group comes from its first exposure (actual moment, then exposure
  id);
* a conversion counts only if it succeeded in the left-closed, right-open
  window ``[first_exposure, first_exposure + conversion_window)``;
* a unit is compared only if that whole window ended at or before ``as_of``;
  censored units are excluded, never counted as a zero;
* each unit contributes one sample and at most one conversion;
* records are keyed by ``record_id`` and may be backfilled, corrected and
  deleted; batches are atomic and ordinary corrections do not rescan unrelated
  units.
"""

from agate.experiment.analysis import TwoSourceAnalysis, TwoSourceAnalysisResult, TwoSourceSnapshot, UnitObservation
from agate.experiment.records import Conversion, Exposure
from agate.experiment.statistics import (STATUS_EMPTY_GROUP, STATUS_OK, STATUS_ZERO_VARIANCE, TEST_NAME,
                                         GroupStatistics, TwoSourceSummary)
from agate.experiment.types import Native

__all__ = [
    'TwoSourceAnalysis',
    'TwoSourceAnalysisResult',
    'TwoSourceSnapshot',
    'UnitObservation',
    'Exposure',
    'Conversion',
    'TwoSourceSummary',
    'GroupStatistics',
    'Native',
    'STATUS_OK',
    'STATUS_EMPTY_GROUP',
    'STATUS_ZERO_VARIANCE',
    'TEST_NAME'
]
