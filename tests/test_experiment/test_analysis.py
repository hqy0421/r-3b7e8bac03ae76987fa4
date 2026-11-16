import datetime
import math
import unittest
from decimal import Decimal

import agate
from agate.exceptions import (DuplicateRecordError, ExperimentError, GroupConfigurationError, MissingRecordError,
                              RecordValidationError)
from agate.experiment import STATUS_EMPTY_GROUP, STATUS_OK, STATUS_ZERO_VARIANCE, Native, TwoSourceAnalysis

BASE = datetime.datetime(2026, 1, 1)


def exposure(record_id, unit_id, exposure_id, group, days=0):
    return {
        'record_id': record_id,
        'unit_id': unit_id,
        'exposure_id': exposure_id,
        'exposed_at': BASE + datetime.timedelta(days=days),
        'group': group
    }


def conversion(record_id, unit_id, days=1, success=True):
    return {
        'record_id': record_id,
        'unit_id': unit_id,
        'converted_at': BASE + datetime.timedelta(days=days),
        'success': success
    }


class TwoSourceAnalysisTestCase(unittest.TestCase):
    def build(self, conversion_window=datetime.timedelta(days=7), exposures=(), conversions=(),
              control='control', treatment='treatment', **kwargs):
        analysis = TwoSourceAnalysis(
            conversion_window=conversion_window,
            control_group=control,
            treatment_group=treatment,
            **kwargs
        )
        if exposures:
            analysis.add_exposures(exposures)
        if conversions:
            analysis.add_conversions(conversions)

        return analysis


class TestFirstExposure(TwoSourceAnalysisTestCase):
    def test_first_exposure_by_actual_moment_not_insertion_order(self):
        analysis = self.build(exposures=[
            exposure('e2', 1, 'b', 'treatment', days=2),
            exposure('e1', 1, 'a', 'control', days=1),
            exposure('e3', 1, 'c', 'control', days=3)
        ])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))
        row = result.units.rows[0]

        self.assertEqual(row['group'], 'control')
        self.assertEqual(row['first_exposure_id'], 'a')
        self.assertEqual(row['first_exposed_at'], BASE + datetime.timedelta(days=1))

    def test_first_exposure_tie_broken_by_exposure_id(self):
        analysis = self.build(exposures=[
            exposure('e2', 1, 'b', 'treatment'),
            exposure('e1', 1, 'a', 'control')
        ])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.units.rows[0]['group'], 'control')

    def test_numeric_exposure_ids_sort_numerically(self):
        analysis = self.build(exposures=[
            exposure('e9', 1, 9, 'treatment'),
            exposure('e10', 1, 10, 'control')
        ])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.units.rows[0]['group'], 'treatment')
        self.assertEqual(result.units.rows[0]['first_exposure_id'], 9)

    def test_one_sample_per_unit(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 1, 'b', 'treatment', days=3)
            ],
            conversions=[
                conversion('c1', 1, days=2),
                conversion('c2', 1, days=4)
            ]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(len(result.units), 1)
        self.assertEqual(result.sample_sizes, (1, 0))
        self.assertEqual(result.units.rows[0]['converted'], True)


class TestWindow(TwoSourceAnalysisTestCase):
    def test_window_is_left_closed_right_open(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[
                conversion('at_start', 1, days=0),
                conversion('at_end', 1, days=7),
                conversion('just_inside', 1, days=0)
            ]
        )

        # The window is [day 0, day 7). Both "at_start" and "just_inside" are
        # at the left edge and count; "at_end" is the right edge and does not.
        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.units.rows[0]['in_window_conversions'], Decimal(2))
        self.assertTrue(result.units.rows[0]['converted'])

    def test_conversion_before_exposure_is_ignored(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control', days=2)],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertFalse(result.units.rows[0]['converted'])

    def test_unsuccessful_conversion_does_not_count(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[
                conversion('c1', 1, days=1, success=False),
                conversion('c2', 1, days=2, success=True)
            ]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertTrue(result.units.rows[0]['converted'])
        self.assertEqual(result.units.rows[0]['in_window_conversions'], Decimal(1))

    def test_only_successful_conversions_counts_once(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[
                conversion('c1', 1, days=1, success=True),
                conversion('c2', 1, days=2, success=True)
            ]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.units.rows[0]['in_window_conversions'], Decimal(2))
        self.assertTrue(result.units.rows[0]['converted'])
        self.assertEqual(result.summary.control.conversions, 1)


class TestObservationCompleteness(TwoSourceAnalysisTestCase):
    def test_window_end_exactly_at_cutoff_is_observed(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        result = analysis.analyze(BASE + datetime.timedelta(days=7))

        self.assertTrue(result.units.rows[0]['observed'])

    def test_window_end_after_cutoff_is_censored(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        result = analysis.analyze(BASE + datetime.timedelta(days=6, hours=23))

        self.assertFalse(result.units.rows[0]['observed'])
        self.assertIsNone(result.units.rows[0]['converted'])

    def test_censored_unit_is_excluded_not_zero(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'control', days=5),
                exposure('e3', 3, 'c', 'treatment')
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=10))

        # Unit 2's window ends on day 12 and is censored; it must not enlarge
        # the control sample as a non-conversion.
        self.assertEqual(result.sample_sizes, (1, 1))
        self.assertEqual(result.summary.control.conversions, 1)
        self.assertEqual(result.summary.control.n, 1)

    def test_fully_observed_at_cutoff_changes_sample(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'control', days=5),
                exposure('e3', 3, 'c', 'treatment')
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        early = analysis.analyze(BASE + datetime.timedelta(days=10))
        late = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(early.sample_sizes, (1, 1))
        self.assertEqual(late.sample_sizes, (2, 1))


class TestStatistics(TwoSourceAnalysisTestCase):
    def test_known_comparison(self):
        analysis = self.build(
            exposures=[
                exposure('e%d' % i, i, 'a', 'control') for i in range(10)
            ] + [
                exposure('t%d' % i, 't%d' % i, 'b', 'treatment') for i in range(10)
            ],
            conversions=[
                conversion('cc%d' % i, i, days=1) for i in range(3)
            ] + [
                conversion('tc%d' % i, 't%d' % i, days=1) for i in range(5)
            ]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.status, STATUS_OK)
        self.assertEqual(result.sample_sizes, (10, 10))
        self.assertEqual(result.conversion_rates, (Decimal('0.3000'), Decimal('0.5000')))
        self.assertEqual(result.difference, Decimal('0.2000'))
        self.assertEqual(result.z, Decimal('0.9129'))
        self.assertEqual(result.p_value, Decimal('0.361310'))

    def test_p_value_matches_erfc(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'treatment')
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))
        expected = Decimal(repr(math.erfc(abs(float(result.summary.z_exact)) / math.sqrt(2))))

        self.assertEqual(result.summary.p_value_exact, expected)

    def test_empty_group_status(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.status, STATUS_EMPTY_GROUP)
        self.assertFalse(result.summary.is_comparable)
        self.assertIsNone(result.z)
        self.assertIsNone(result.p_value)
        self.assertEqual(result.sample_sizes, (1, 0))

    def test_group_entirely_censored_is_empty(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'treatment', days=5)
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=10))

        self.assertEqual(result.status, STATUS_EMPTY_GROUP)
        self.assertEqual(result.sample_sizes, (1, 0))
        self.assertEqual(result.summary.control.rate, Decimal('1.0000'))
        self.assertIsNone(result.summary.treatment.rate)
        self.assertIsNone(result.difference)

    def test_zero_variance_status(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'treatment')
            ],
            conversions=[conversion('c1', 1, days=1), conversion('c2', 2, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.status, STATUS_ZERO_VARIANCE)
        self.assertEqual(result.conversion_rates, (Decimal('1.0000'), Decimal('1.0000')))
        self.assertEqual(result.difference, Decimal('0.0000'))
        self.assertIsNone(result.z)
        self.assertIsNone(result.p_value)

    def test_zero_variance_when_nobody_converts(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'treatment')
            ]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.status, STATUS_ZERO_VARIANCE)
        self.assertIsNone(result.z)


class TestOutputRounding(TwoSourceAnalysisTestCase):
    def test_rates_are_rounded_half_even_only_on_output(self):
        # 1/8 = 0.125 rounds to 0.12 at two places with half-to-even.
        analysis = self.build(
            conversion_window=datetime.timedelta(days=1),
            exposures=[exposure('e%d' % i, i, 'a', 'control') for i in range(8)],
            conversions=[conversion('c0', 0, days=0)],
            decimal_places=2
        )

        summary = analysis.summary(BASE + datetime.timedelta(days=2))

        self.assertEqual(summary.control.rate_exact, Decimal('0.125'))
        self.assertEqual(summary.control.rate, Decimal('0.12'))
        self.assertEqual(summary.control.rate_exact, Decimal('0.125'))

    def test_half_even_rounds_up_when_odd(self):
        analysis = self.build(
            conversion_window=datetime.timedelta(days=1),
            exposures=[exposure('e%d' % i, i, 'a', 'control') for i in range(8)],
            conversions=[conversion('c%d' % i, i, days=0) for i in range(3)],
            decimal_places=2
        )

        summary = analysis.summary(BASE + datetime.timedelta(days=2))

        self.assertEqual(summary.control.rate_exact, Decimal('0.375'))
        self.assertEqual(summary.control.rate, Decimal('0.38'))

    def test_zero_decimal_places(self):
        analysis = self.build(
            conversion_window=datetime.timedelta(days=1),
            exposures=[exposure('e%d' % i, i, 'a', 'control') for i in range(8)],
            conversions=[conversion('c0', 0, days=0)],
            decimal_places=0
        )

        summary = analysis.summary(BASE + datetime.timedelta(days=2))

        self.assertEqual(summary.control.rate, Decimal('0'))

    def test_invalid_decimal_places(self):
        with self.assertRaises(ValueError):
            TwoSourceAnalysis(conversion_window='7d', decimal_places=-1)

        with self.assertRaises(ValueError):
            TwoSourceAnalysis(conversion_window='7d', decimal_places=1.5)


class TestNativeTypes(TwoSourceAnalysisTestCase):
    def test_identifiers_and_groups_keep_their_types(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 's1', 1, 'control'),
                exposure('e2', 2, 'b', 'treatment'),
                exposure('e3', Decimal('3'), 'c', 'control')
            ],
            conversions=[conversion('c1', 's1', days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertIsInstance(result.units.column_types[0], Native)
        self.assertIsInstance(result.units.column_types[1], Native)

        unit_ids = set(result.units.columns['unit_id'].values())
        self.assertEqual(unit_ids, {'s1', 2, Decimal('3')})

        groups = set(result.units.columns['group'].values())
        self.assertEqual(groups, {'control', 'treatment'})

        self.assertIsInstance(result.units.rows[0]['first_exposed_at'], datetime.datetime)
        self.assertIsInstance(result.units.rows[0]['converted'], bool)
        self.assertIsInstance(result.z, Decimal)

    def test_output_tables_are_native_agate_tables(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertIsInstance(result.units, agate.Table)
        self.assertIsInstance(result.exposure_table, agate.Table)
        self.assertIsInstance(result.conversion_table, agate.Table)
        self.assertEqual(result.exposure_table.columns['record_id'].values(), ('e1',))
        self.assertEqual(result.conversion_table.columns['record_id'].values(), ('c1',))
        self.assertEqual(result.units.column_names[0], 'unit_id')


class TestBackfill(TwoSourceAnalysisTestCase):
    def test_exposures_can_arrive_after_conversions(self):
        analysis = TwoSourceAnalysis(conversion_window='7d', control_group='control', treatment_group='treatment')

        analysis.add_conversions([conversion('c1', 1, days=1)])
        analysis.add_exposures([
            exposure('e1', 1, 'a', 'control'),
            exposure('e2', 2, 'b', 'treatment')
        ])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.sample_sizes, (1, 1))
        self.assertEqual(result.units.rows[0]['unit_id'], 1)

    def test_backfill_duplicate_record_id_is_rejected(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        with self.assertRaises(DuplicateRecordError):
            analysis.add_exposures([exposure('e1', 2, 'b', 'treatment')])

        self.assertEqual(analysis.exposure_count, 1)

    def test_duplicate_within_batch_is_rejected(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')

        with self.assertRaises(DuplicateRecordError):
            analysis.add_exposures([
                exposure('e1', 1, 'a', 'control'),
                exposure('e1', 2, 'b', 'treatment')
            ])

        self.assertEqual(analysis.exposure_count, 0)


class TestCorrection(TwoSourceAnalysisTestCase):
    def test_correction_updates_by_record_id(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'treatment')
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        analysis.correct_conversions([{'record_id': 'c1', 'success': False}])
        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.summary.control.conversions, 0)

    def test_partial_correction_keeps_other_fields(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=2)]
        )

        analysis.correct_conversions([{'record_id': 'c1', 'converted_at': BASE + datetime.timedelta(days=3)}])

        table = analysis.conversion_table
        self.assertEqual(table.rows[0]['converted_at'], BASE + datetime.timedelta(days=3))
        self.assertEqual(table.rows[0]['unit_id'], 1)
        self.assertTrue(table.rows[0]['success'])

    def test_group_correction_changes_first_exposure_group(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=1)]
        )

        before = analysis.analyze(BASE + datetime.timedelta(days=20))
        self.assertEqual(before.units.rows[0]['group'], 'control')

        analysis.correct_exposures([{'record_id': 'e1', 'group': 'treatment'}])
        after = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(after.units.rows[0]['group'], 'treatment')

    def test_correction_unknown_record_id(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        with self.assertRaises(MissingRecordError):
            analysis.correct_exposures([{'record_id': 'nope', 'group': 'treatment'}])

    def test_correction_moves_record_between_units(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'control')
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        analysis.correct_conversions([{'record_id': 'c1', 'unit_id': 2}])
        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        units = {row['unit_id']: row for row in result.units.rows}
        self.assertFalse(units[1]['converted'])
        self.assertTrue(units[2]['converted'])

    def test_correction_only_recomputes_touched_units(self):
        analysis = self.build(
            conversion_window=datetime.timedelta(days=1),
            exposures=[
                exposure('e%d' % i, i, 'a', 'control') for i in range(5)
            ] + [
                exposure('t%d' % i, 't%d' % i, 'b', 'treatment') for i in range(5)
            ]
        )

        analysis.analyze(BASE + datetime.timedelta(days=2))
        self.assertEqual(len(analysis.recomputed_unit_ids), 10)

        analysis.add_conversions([conversion('c1', 1, days=0)])
        analysis.correct_conversions([{'record_id': 'c1', 'success': False}])
        analysis.analyze(BASE + datetime.timedelta(days=2))

        self.assertEqual(analysis.recomputed_unit_ids, (1,))

        analysis.analyze(BASE + datetime.timedelta(days=2))
        self.assertEqual(analysis.recomputed_unit_ids, ())

    def test_same_as_of_reuses_cache_and_different_as_of_recomputes(self):
        analysis = self.build(
            conversion_window=datetime.timedelta(days=1),
            exposures=[exposure('e1', 1, 'a', 'control')]
        )

        analysis.analyze(BASE + datetime.timedelta(days=2))
        analysis.analyze(BASE + datetime.timedelta(days=3))

        self.assertEqual(analysis.recomputed_unit_ids, (1,))


class TestDeletion(TwoSourceAnalysisTestCase):
    def test_remove_conversion(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=1)]
        )

        analysis.remove_conversions(['c1'])
        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(analysis.conversion_count, 0)
        self.assertFalse(result.units.rows[0]['converted'])

    def test_remove_exposure_drops_unit(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        analysis.remove_exposures('e1')

        self.assertEqual(analysis.unit_ids, ())
        self.assertEqual(len(analysis.analyze(BASE + datetime.timedelta(days=20)).units), 0)

    def test_remove_unknown_id_is_atomic(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control'), exposure('e2', 2, 'b', 'treatment')]
        )

        with self.assertRaises(MissingRecordError):
            analysis.remove_exposures(['e1', 'nope'])

        self.assertEqual(analysis.exposure_count, 2)

    def test_remove_first_exposure_falls_back_to_next(self):
        analysis = self.build(exposures=[
            exposure('e1', 1, 'a', 'control', days=1),
            exposure('e2', 1, 'b', 'treatment', days=2)
        ])

        analysis.remove_exposures(['e1'])
        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.units.rows[0]['group'], 'treatment')


class TestAtomicBatches(TwoSourceAnalysisTestCase):
    def test_invalid_record_leaves_no_partial_state(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        with self.assertRaises(RecordValidationError):
            analysis.add_exposures([
                exposure('e2', 2, 'b', 'control'),
                {'record_id': 'e3', 'unit_id': 3, 'exposure_id': 'c', 'exposed_at': 'not-a-date', 'group': 'control'}
            ])

        self.assertEqual(analysis.exposure_count, 1)
        self.assertEqual(analysis.unit_ids, (1,))

    def test_invalid_correction_leaves_no_partial_state(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control'), exposure('e2', 2, 'b', 'control')],
            conversions=[conversion('c1', 1, days=1), conversion('c2', 2, days=1)]
        )

        with self.assertRaises(MissingRecordError):
            analysis.correct_conversions([
                {'record_id': 'c1', 'success': False},
                {'record_id': 'nope', 'success': False}
            ])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))
        self.assertEqual(result.summary.control.conversions, 2)

    def test_missing_required_field(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')

        with self.assertRaises(RecordValidationError):
            analysis.add_exposures([{'record_id': 'e1', 'unit_id': 1, 'exposure_id': 'a'}])

    def test_null_identifier(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')

        with self.assertRaises(RecordValidationError):
            analysis.add_exposures([
                {'record_id': 'e1', 'unit_id': None, 'exposure_id': 'a', 'exposed_at': BASE, 'group': 'control'}
            ])

    def test_mixed_aware_and_naive_timestamps(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')
        aware = datetime.datetime(2026, 1, 1, tzinfo=datetime.timezone.utc)

        analysis.add_exposures([
            {'record_id': 'e1', 'unit_id': 1, 'exposure_id': 'a', 'exposed_at': aware, 'group': 'control'}
        ])

        with self.assertRaises(RecordValidationError):
            analysis.add_exposures([
                {'record_id': 'e2', 'unit_id': 2, 'exposure_id': 'b', 'exposed_at': BASE, 'group': 'control'}
            ])

        self.assertEqual(analysis.exposure_count, 1)


class TestSnapshot(TwoSourceAnalysisTestCase):
    def test_snapshot_is_not_changed_by_later_backfill(self):
        analysis = self.build(
            exposures=[
                exposure('e1', 1, 'a', 'control'),
                exposure('e2', 2, 'b', 'treatment')
            ],
            conversions=[conversion('c1', 1, days=1)]
        )

        snapshot = analysis.snapshot(BASE + datetime.timedelta(days=20))
        analysis.add_conversions([conversion('c2', 2, days=1)])

        self.assertEqual(snapshot.sample_sizes, (1, 1))
        self.assertEqual(snapshot.conversion_rates, (Decimal('1.0000'), Decimal('0.0000')))
        self.assertEqual(snapshot.conversion_count, 1)
        self.assertEqual(snapshot.exposure_count, 2)

        refreshed = analysis.analyze(BASE + datetime.timedelta(days=20))
        self.assertEqual(refreshed.conversion_rates, (Decimal('1.0000'), Decimal('1.0000')))

    def test_snapshot_is_not_changed_by_correction_or_deletion(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=1)]
        )

        snapshot = analysis.snapshot(BASE + datetime.timedelta(days=20))
        analysis.correct_conversions([{'record_id': 'c1', 'success': False}])
        analysis.remove_conversions(['c1'])

        self.assertEqual(snapshot.result.summary.control.conversions, 1)
        self.assertEqual(snapshot.conversion_table.rows[0]['success'], True)

    def test_snapshot_tables_are_native_tables(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        snapshot = analysis.snapshot(BASE + datetime.timedelta(days=20))

        self.assertIsInstance(snapshot.exposure_table, agate.Table)
        self.assertIsInstance(snapshot.units, agate.Table)


class TestGroupConfiguration(TwoSourceAnalysisTestCase):
    def test_specify_only_one_group(self):
        with self.assertRaises(GroupConfigurationError):
            TwoSourceAnalysis(conversion_window='7d', control_group='control')

    def test_same_group_for_both_arms(self):
        with self.assertRaises(GroupConfigurationError):
            TwoSourceAnalysis(conversion_window='7d', control_group='control', treatment_group='control')

    def test_inference_requires_two_groups(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')
        analysis.add_exposures([exposure('e1', 1, 'a', 'control')])

        with self.assertRaises(GroupConfigurationError):
            analysis.analyze(BASE + datetime.timedelta(days=20))

    def test_inference_is_deterministic_regardless_of_order(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')
        analysis.add_exposures([
            exposure('e1', 1, 'a', 'treatment'),
            exposure('e2', 2, 'b', 'control')
        ])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.control_group, 'control')
        self.assertEqual(result.treatment_group, 'treatment')

    def test_more_than_two_groups_cannot_be_inferred(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')
        analysis.add_exposures([
            exposure('e1', 1, 'a', 'a'),
            exposure('e2', 2, 'b', 'b'),
            exposure('e3', 3, 'c', 'c')
        ])

        with self.assertRaises(GroupConfigurationError):
            analysis.analyze(BASE + datetime.timedelta(days=20))

    def test_explicit_groups_allow_extra_groups(self):
        analysis = TwoSourceAnalysis(conversion_window='7d', control_group='control', treatment_group='treatment')
        analysis.add_exposures([
            exposure('e1', 1, 'a', 'control'),
            exposure('e2', 2, 'b', 'treatment'),
            exposure('e3', 3, 'c', 'other')
        ])
        analysis.add_conversions([conversion('c1', 1, days=1)])

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.sample_sizes, (1, 1))
        self.assertEqual(len(result.units), 3)


class TestWindowConfiguration(unittest.TestCase):
    def test_string_duration(self):
        analysis = TwoSourceAnalysis(conversion_window='7d')

        self.assertEqual(analysis.conversion_window, datetime.timedelta(days=7))

    def test_non_positive_window(self):
        with self.assertRaises(ExperimentError):
            TwoSourceAnalysis(conversion_window=datetime.timedelta(0))

        with self.assertRaises(ExperimentError):
            TwoSourceAnalysis(conversion_window='-1h')

    def test_invalid_window_type(self):
        with self.assertRaises(ExperimentError):
            TwoSourceAnalysis(conversion_window=7)

    def test_invalid_window_string(self):
        with self.assertRaises(ExperimentError):
            TwoSourceAnalysis(conversion_window='nonsense')

    def test_as_of_must_match_record_awareness(self):
        analysis = TwoSourceAnalysis(conversion_window='7d', control_group='control', treatment_group='treatment')
        analysis.add_exposures([{
            'record_id': 'e1',
            'unit_id': 1,
            'exposure_id': 'a',
            'exposed_at': datetime.datetime(2026, 1, 1, tzinfo=datetime.timezone.utc),
            'group': 'control'
        }])

        with self.assertRaises(RecordValidationError):
            analysis.analyze(BASE)

        self.assertEqual(len(analysis.analyze('2026-01-20T00:00:00+00:00').units), 1)


class TestTableInput(TwoSourceAnalysisTestCase):
    def test_exposure_and_conversion_tables(self):
        exposure_rows = [
            ('e1', 1, 'a', BASE, 'control'),
            ('e2', 2, 'b', BASE, 'treatment')
        ]
        conversion_rows = [
            ('c1', 1, BASE + datetime.timedelta(days=1), True)
        ]

        exposure_table = agate.Table(
            exposure_rows,
            ['record_id', 'unit_id', 'exposure_id', 'exposed_at', 'group'],
            [Native(), Native(), Native(), agate.DateTime(), Native()]
        )
        conversion_table = agate.Table(
            conversion_rows,
            ['record_id', 'unit_id', 'converted_at', 'success'],
            [Native(), Native(), agate.DateTime(), agate.Boolean()]
        )

        analysis = TwoSourceAnalysis(conversion_window='7d',
                                     control_group='control', treatment_group='treatment')
        analysis.add_exposures(exposure_table)
        analysis.add_conversions(conversion_table)

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.sample_sizes, (1, 1))
        self.assertEqual(result.summary.control.conversions, 1)

    def test_column_mapping(self):
        analysis = TwoSourceAnalysis(conversion_window='7d',
                                     control_group='control', treatment_group='treatment')
        analysis.add_exposures(
            [{'id': 'e1', 'user': 1, 'event': 'a', 'at': BASE, 'arm': 'control'},
             {'id': 'e2', 'user': 2, 'event': 'b', 'at': BASE, 'arm': 'treatment'}],
            mapping={
                'record_id': 'id',
                'unit_id': 'user',
                'exposure_id': 'event',
                'exposed_at': 'at',
                'group': 'arm'
            }
        )
        analysis.add_conversions(
            [{'id': 'c1', 'user': 1, 'at': BASE + datetime.timedelta(days=1), 'ok': True}],
            mapping={'record_id': 'id', 'unit_id': 'user', 'converted_at': 'at', 'success': 'ok'}
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))

        self.assertEqual(result.sample_sizes, (1, 1))
        self.assertEqual(result.summary.control.conversions, 1)

    def test_missing_table_column(self):
        table = agate.Table(
            [('e1', 1, BASE, 'control')],
            ['record_id', 'unit_id', 'exposed_at', 'group'],
            [Native(), Native(), agate.DateTime(), Native()]
        )
        analysis = TwoSourceAnalysis(conversion_window='7d')

        with self.assertRaises(RecordValidationError):
            analysis.add_exposures(table)

    def test_duplicate_ids_in_removal_batch(self):
        analysis = self.build(exposures=[exposure('e1', 1, 'a', 'control')])

        with self.assertRaises(DuplicateRecordError):
            analysis.remove_exposures(['e1', 'e1'])

        self.assertEqual(analysis.exposure_count, 1)


class TestResultStability(TwoSourceAnalysisTestCase):
    def test_result_record_tables_are_stable_after_later_changes(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[conversion('c1', 1, days=1)]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=20))
        records_before = result.exposure_table.columns['record_id'].values()

        analysis.add_exposures([exposure('e2', 2, 'b', 'treatment')])
        analysis.correct_conversions([{'record_id': 'c1', 'success': False}])

        self.assertEqual(result.exposure_table.columns['record_id'].values(), records_before)
        self.assertEqual(result.conversion_table.rows[0]['success'], True)

    def test_awareness_unlocks_after_store_is_emptied(self):
        aware = datetime.datetime(2026, 1, 1, tzinfo=datetime.timezone.utc)
        analysis = TwoSourceAnalysis(conversion_window='7d',
                                     control_group='control', treatment_group='treatment')
        analysis.add_exposures([{
            'record_id': 'e1',
            'unit_id': 1,
            'exposure_id': 'a',
            'exposed_at': aware,
            'group': 'control'
        }])

        analysis.remove_exposures(['e1'])
        analysis.add_exposures([exposure('e2', 2, 'b', 'control')])

        self.assertEqual(analysis.exposure_count, 1)
        self.assertEqual(len(analysis.analyze(BASE + datetime.timedelta(days=20)).units), 1)

    def test_censored_in_window_count_excludes_future_conversions(self):
        analysis = self.build(
            exposures=[exposure('e1', 1, 'a', 'control')],
            conversions=[
                conversion('past', 1, days=1),
                conversion('future', 1, days=6)
            ]
        )

        result = analysis.analyze(BASE + datetime.timedelta(days=2))
        row = result.units.rows[0]

        self.assertFalse(row['observed'])
        self.assertIsNone(row['converted'])
        self.assertEqual(row['in_window_conversions'], Decimal(1))

        later = analysis.analyze(BASE + datetime.timedelta(days=20))
        self.assertEqual(later.units.rows[0]['in_window_conversions'], Decimal(2))
        self.assertTrue(later.units.rows[0]['converted'])
