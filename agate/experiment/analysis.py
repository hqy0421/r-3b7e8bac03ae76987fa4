"""
The two-source experiment analysis.

An experiment combines two sources of records:

* **exposures** — when a unit actually entered an experiment arm;
* **conversions** — when a unit performed a (successful or not) conversion.

The analysis is *two-source* because each unit's sample is assembled from both
sources:

1. A unit's group is taken from its **first exposure**, ordered by the actual
   moment of exposure and then by the exposure id.
2. A conversion counts for that unit only if it succeeded inside the fixed
   window that starts at the first exposure. The window is left-closed and
   right-open: ``[first_exposure, first_exposure + conversion_window)``.
3. A unit is only compared if it was **fully observed** by the cutoff moment,
   i.e. the entire window ended at or before the cutoff. Units that are not yet
   fully observed are censored: they are excluded, never counted as a zero.
4. Each unit contributes exactly one sample, and at most one conversion.

Records are identified by ``record_id``, so either source can be backfilled,
corrected or deleted later. Batches are validated in full before any state is
changed, so an invalid batch leaves no partial result. Ordinary corrections
only recompute the units they touch.

All identifiers and group labels keep their native Python types. Proportions
are kept at full precision internally and rounded with round-half-to-even only
when read from the output summary.
"""

import datetime
from collections import OrderedDict, defaultdict
from collections.abc import Mapping

import pytimeparse

from agate.data_types import Boolean, DateTime, Number
from agate.exceptions import (DuplicateRecordError, ExperimentError, GroupConfigurationError, MissingRecordError,
                              RecordValidationError)
from agate.experiment.records import (CONVERSION_FIELDS, EXPOSURE_FIELDS, build_conversion, build_exposure,
                                      exposure_order_key, get_field, is_aware, merge_conversion, merge_exposure,
                                      parse_timestamp, table_records, validate_id)
from agate.experiment.statistics import compute_summary, validate_decimal_places
from agate.experiment.types import Native


class UnitObservation:
    """
    The analysis-ready sample for a single unit.

    :param unit_id:
        The unit's identifier.
    :param group:
        The group of the unit's first exposure.
    :param exposure:
        The unit's first :class:`.Exposure`.
    :param window_end:
        The exclusive end of the unit's conversion window.
    :param observed:
        :code:`True` if the whole window ended at or before the cutoff.
    :param in_window_conversions:
        The number of successful conversions inside the window that happened
        at or before the cutoff. For censored units this is a partial count
        and must not be treated as an outcome.
    :param converted:
        :code:`True` or :code:`False` for fully observed units, or
        :code:`None` for censored units.
    """
    __slots__ = (
        'unit_id',
        'group',
        'exposure',
        'window_end',
        'observed',
        'in_window_conversions',
        'converted'
    )

    def __init__(self, unit_id, group, exposure, window_end, observed, in_window_conversions, converted):
        self.unit_id = unit_id
        self.group = group
        self.exposure = exposure
        self.window_end = window_end
        self.observed = observed
        self.in_window_conversions = in_window_conversions
        self.converted = converted

    @property
    def first_exposed_at(self):
        return self.exposure.exposed_at

    @property
    def first_exposure_id(self):
        return self.exposure.exposure_id

    def __repr__(self):  # pragma: no cover
        return '<UnitObservation: %r group=%r observed=%r converted=%r>' % (
            self.unit_id, self.group, self.observed, self.converted
        )


class TwoSourceAnalysisResult:
    """
    The result of evaluating a :class:`.TwoSourceAnalysis` at a cutoff.

    :param as_of:
        The cutoff moment.
    :param units:
        A native :class:`.Table` with one row per exposed unit.
    :param summary:
        A :class:`.TwoSourceSummary` with the group statistics and z-test.
    :param exposure_table:
        The exposure records used, as a native :class:`.Table`.
    :param conversion_table:
        The conversion records used, as a native :class:`.Table`.
    """
    def __init__(self, as_of, units, summary, exposure_table, conversion_table):
        self.as_of = as_of
        self.units = units
        self.summary = summary
        self.exposure_table = exposure_table
        self.conversion_table = conversion_table

    @property
    def control_group(self):
        return self.summary.control.group

    @property
    def treatment_group(self):
        return self.summary.treatment.group

    @property
    def sample_sizes(self):
        """
        A ``(control, treatment)`` tuple of fully observed sample sizes.
        """
        return self.summary.sample_sizes

    @property
    def conversion_rates(self):
        """
        A ``(control, treatment)`` tuple of rounded conversion rates.
        """
        return self.summary.conversion_rates

    @property
    def difference(self):
        """
        The rounded ``treatment - control`` conversion-rate difference.
        """
        return self.summary.difference

    @property
    def z(self):
        """
        The rounded pooled-proportion z statistic.
        """
        return self.summary.z

    @property
    def p_value(self):
        """
        The rounded two-sided p-value.
        """
        return self.summary.p_value

    @property
    def status(self):
        """
        The comparison status: ``ok``, ``empty_group`` or ``zero_variance``.
        """
        return self.summary.status

    def to_dict(self):
        """
        Return the summary as a dictionary of native values.
        """
        return self.summary.as_dict()


class TwoSourceSnapshot:
    """
    An immutable snapshot of an analysis at one cutoff.

    The snapshot owns copies of the record indexes and the computed result, so
    later changes to the originating :class:`.TwoSourceAnalysis` never alter an
    existing snapshot.

    :param analysis:
        The analysis being snapshotted.
    :param result:
        The result computed for the snapshot.
    :param exposures:
        A copy of the exposure index at snapshot time.
    :param conversions:
        A copy of the conversion index at snapshot time.
    """
    def __init__(self, analysis, result, exposures, conversions):
        self._analysis = analysis
        self.result = result
        self._exposures = exposures
        self._conversions = conversions

    @property
    def as_of(self):
        return self.result.as_of

    @property
    def units(self):
        return self.result.units

    @property
    def summary(self):
        return self.result.summary

    @property
    def sample_sizes(self):
        return self.result.sample_sizes

    @property
    def conversion_rates(self):
        return self.result.conversion_rates

    @property
    def difference(self):
        return self.result.difference

    @property
    def z(self):
        return self.result.z

    @property
    def p_value(self):
        return self.result.p_value

    @property
    def status(self):
        return self.result.status

    @property
    def exposure_count(self):
        return len(self._exposures)

    @property
    def conversion_count(self):
        return len(self._conversions)

    @property
    def exposure_table(self):
        """
        The exposure records used, as a native :class:`.Table`.
        """
        return self.result.exposure_table

    @property
    def conversion_table(self):
        """
        The conversion records used, as a native :class:`.Table`.
        """
        return self.result.conversion_table

    def to_dict(self):
        return self.result.to_dict()


_EXPOSURE_TYPES = OrderedDict((
    ('record_id', Native()),
    ('unit_id', Native()),
    ('exposure_id', Native()),
    ('exposed_at', DateTime()),
    ('group', Native())
))

_CONVERSION_TYPES = OrderedDict((
    ('record_id', Native()),
    ('unit_id', Native()),
    ('converted_at', DateTime()),
    ('success', Boolean())
))


def _coerce_window(value):
    """
    Coerce a conversion window to a positive :class:`datetime.timedelta`.
    """
    if isinstance(value, datetime.timedelta):
        window = value
    elif isinstance(value, str):
        try:
            seconds = pytimeparse.parse(value)
        except AttributeError:  # pragma: no cover
            seconds = None

        if seconds is None:
            raise ExperimentError('conversion_window must be a duration, got %r.' % (value,))

        window = datetime.timedelta(seconds=seconds)
    else:
        raise ExperimentError('conversion_window must be a timedelta or a duration string.')

    if window <= datetime.timedelta(0):
        raise ExperimentError('conversion_window must be positive.')

    return window


def _records_to_table(exposures, fields, types):
    """
    Build a native :class:`.Table` from canonical record instances.
    """
    from agate.table import Table

    column_names = list(fields)
    column_types = [types[name] for name in column_names]
    rows = [
        [getattr(record, name) for name in column_names]
        for record in exposures.values()
    ]

    return Table(rows, column_names, column_types)


def _iter_source_records(records, fields, optional=(), mapping=None):
    """
    Normalise a sequence of mappings, :class:`.Row` instances or an agate
    :class:`.Table` into a sequence of mappings keyed for ``mapping``.
    """
    from agate.table import Table

    if isinstance(records, Table):
        if not mapping:
            canonical = set(fields) - set(optional)

            missing = [field for field in fields if field in canonical and field not in records.column_names]

            if missing:
                raise RecordValidationError(
                    'Table is missing required column(s): %s.' % ', '.join('"%s"' % field for field in missing)
                )

        return table_records(records, fields, optional=optional)

    if isinstance(records, TwoSourceAnalysis):
        raise TypeError('Pass records, not a TwoSourceAnalysis.')

    if isinstance(records, Mapping):
        raise TypeError('Expected a sequence of records, not a single mapping.')

    return records


class TwoSourceAnalysis:
    """
    A stateful, incremental two-source experiment analysis.

    :param conversion_window:
        The fixed conversion window, as a :class:`datetime.timedelta` or a
        duration string such as ``'7d'``. The window is applied as
        ``[first_exposure, first_exposure + conversion_window)``.
    :param control_group:
        The control group label. If both ``control_group`` and
        ``treatment_group`` are :code:`None`, they are inferred from the two
        distinct groups present.
    :param treatment_group:
        The treatment group label.
    :param decimal_places:
        Decimal places used when reading conversion rates and the difference.
        Rounding is round-half-to-even and only happens on output.
    :param statistic_decimal_places:
        Decimal places used when reading the z statistic.
    :param p_value_decimal_places:
        Decimal places used when reading the p-value.
    """
    def __init__(self, conversion_window, control_group=None, treatment_group=None,
                 decimal_places=4, statistic_decimal_places=4, p_value_decimal_places=6):
        self._window = _coerce_window(conversion_window)

        if (control_group is None) != (treatment_group is None):
            raise GroupConfigurationError('Specify both control_group and treatment_group, or neither.')

        if control_group is not None and control_group == treatment_group:
            raise GroupConfigurationError('control_group and treatment_group must differ.')

        self._control_group = control_group
        self._treatment_group = treatment_group

        self.decimal_places = validate_decimal_places(decimal_places)
        self.statistic_decimal_places = validate_decimal_places(statistic_decimal_places)
        self.p_value_decimal_places = validate_decimal_places(p_value_decimal_places)

        #: All loaded exposures, keyed by record id, in insertion order.
        self._exposures = OrderedDict()
        #: All loaded conversions, keyed by record id, in insertion order.
        self._conversions = OrderedDict()
        #: Index of exposures by unit id.
        self._unit_exposures = defaultdict(OrderedDict)
        #: Index of conversions by unit id.
        self._unit_conversions = defaultdict(OrderedDict)
        #: Per-unit observations cached for :attr:`_cache_as_of`.
        self._cache = {}
        self._cache_as_of = None
        #: Units recomputed during the most recent analysis.
        self._recomputed_unit_ids = ()
        #: Cached source tables, invalidated when records change.
        self._exposure_source_cache = None
        self._conversion_source_cache = None
        #: Whether timestamps in the store are timezone-aware (None if empty).
        self._aware = None

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------
    @property
    def conversion_window(self):
        """
        The fixed conversion window as a :class:`datetime.timedelta`.
        """
        return self._window

    @property
    def control_group(self):
        """
        The configured control group label, or :code:`None` until inferred.
        """
        return self._control_group

    @property
    def treatment_group(self):
        """
        The configured treatment group label, or :code:`None` until inferred.
        """
        return self._treatment_group

    @property
    def exposure_count(self):
        """
        The number of loaded exposure records.
        """
        return len(self._exposures)

    @property
    def conversion_count(self):
        """
        The number of loaded conversion records.
        """
        return len(self._conversions)

    @property
    def unit_ids(self):
        """
        The ids of all units with at least one exposure.
        """
        return tuple(self._unit_exposures.keys())

    @property
    def recomputed_unit_ids(self):
        """
        The units that were recomputed during the most recent :meth:`analyze`.

        Ordinary corrections only recompute the units they touch, so this
        reports the affected units rather than the whole store.
        """
        return self._recomputed_unit_ids

    @property
    def exposure_table(self):
        """
        The loaded exposure records as a native :class:`.Table`.
        """
        return _records_to_table(self._exposures, EXPOSURE_FIELDS, _EXPOSURE_TYPES)

    @property
    def conversion_table(self):
        """
        The loaded conversion records as a native :class:`.Table`.
        """
        return _records_to_table(self._conversions, CONVERSION_FIELDS, _CONVERSION_TYPES)

    def _exposure_source_table(self):
        # The record tables are rebuilt only when records change. The unit
        # observations are what an ordinary correction touches, so reusing the
        # sources keeps a correction from rescanning unrelated units.
        if self._exposure_source_cache is None:
            self._exposure_source_cache = _records_to_table(self._exposures, EXPOSURE_FIELDS, _EXPOSURE_TYPES)

        return self._exposure_source_cache

    def _conversion_source_table(self):
        if self._conversion_source_cache is None:
            self._conversion_source_cache = _records_to_table(
                self._conversions, CONVERSION_FIELDS, _CONVERSION_TYPES
            )

        return self._conversion_source_cache

    # ------------------------------------------------------------------
    # Source mutations
    # ------------------------------------------------------------------
    def add_exposures(self, records, mapping=None):
        """
        Backfill exposure records.

        Every record must have a new ``record_id``. The whole batch is
        validated before any record is stored, so an invalid batch leaves the
        analysis unchanged.

        :param records:
            A sequence of mappings or :class:`.Row` instances, or an agate
            :class:`.Table`.
        :param mapping:
            An optional dictionary mapping canonical field names to source
            column names.
        """
        mapping = mapping or {}
        parsed = self._parse_exposures(records, mapping, merge=False)
        self._commit_exposures(parsed)

    def add_conversions(self, records, mapping=None):
        """
        Backfill conversion records.

        Every record must have a new ``record_id``. The batch is atomic.

        :param records:
            A sequence of mappings or :class:`.Row` instances, or an agate
            :class:`.Table`.
        :param mapping:
            An optional dictionary mapping canonical field names to source
            column names.
        """
        mapping = mapping or {}
        parsed = self._parse_conversions(records, mapping, merge=False)
        self._commit_conversions(parsed)

    def correct_exposures(self, records, mapping=None):
        """
        Correct existing exposure records by ``record_id``.

        Fields not present in a correction keep their current value, so a
        correction may change only ``group``, for example. Only the units
        touched by the corrections are recomputed; all other cached units are
        reused.

        :param records:
            A sequence of mappings or :class:`.Row` instances, or an agate
            :class:`.Table`.
        :param mapping:
            An optional dictionary mapping canonical field names to source
            column names.
        """
        mapping = mapping or {}
        parsed = self._parse_exposures(records, mapping, merge=True)
        self._commit_exposures(parsed, merge=True)

    def correct_conversions(self, records, mapping=None):
        """
        Correct existing conversion records by ``record_id``.

        Fields not present in a correction keep their current value. Only the
        units touched by the corrections are recomputed.

        :param records:
            A sequence of mappings or :class:`.Row` instances, or an agate
            :class:`.Table`.
        :param mapping:
            An optional dictionary mapping canonical field names to source
            column names.
        """
        mapping = mapping or {}
        parsed = self._parse_conversions(records, mapping, merge=True)
        self._commit_conversions(parsed, merge=True)

    def remove_exposures(self, record_ids):
        """
        Delete existing exposure records by ``record_id``.

        The batch is atomic: if any id is missing, nothing is deleted.

        :param record_ids:
            A sequence of record ids, or a single record id.
        """
        ids = self._normalise_ids(record_ids)
        missing = [record_id for record_id in ids if record_id not in self._exposures]

        if missing:
            raise MissingRecordError('Unknown exposure record id(s): %s.' % self._format_ids(missing))

        touched = set()

        for record_id in ids:
            exposure = self._exposures[record_id]
            touched.add(exposure.unit_id)

        for record_id in ids:
            exposure = self._exposures.pop(record_id)
            self._unit_exposures[exposure.unit_id].pop(record_id, None)

            if not self._unit_exposures[exposure.unit_id]:
                del self._unit_exposures[exposure.unit_id]

        self._exposure_source_cache = None
        self._invalidate(touched)
        self._reset_awareness_if_empty()

    def remove_conversions(self, record_ids):
        """
        Delete existing conversion records by ``record_id``.

        The batch is atomic: if any id is missing, nothing is deleted.

        :param record_ids:
            A sequence of record ids, or a single record id.
        """
        ids = self._normalise_ids(record_ids)
        missing = [record_id for record_id in ids if record_id not in self._conversions]

        if missing:
            raise MissingRecordError('Unknown conversion record id(s): %s.' % self._format_ids(missing))

        touched = {self._conversions[record_id].unit_id for record_id in ids}

        for record_id in ids:
            conversion = self._conversions.pop(record_id)
            self._unit_conversions[conversion.unit_id].pop(record_id, None)

            if not self._unit_conversions[conversion.unit_id]:
                del self._unit_conversions[conversion.unit_id]

        self._conversion_source_cache = None
        self._invalidate(touched)
        self._reset_awareness_if_empty()

    def _reset_awareness_if_empty(self):
        # An empty store has no timestamps, so the next batch is free to pick
        # either awareness. Otherwise the first record ever loaded would lock
        # the analysis forever.
        if not self._exposures and not self._conversions:
            self._aware = None

    # ------------------------------------------------------------------
    # Analysis
    # ------------------------------------------------------------------
    def analyze(self, as_of):
        """
        Evaluate the experiment at the given cutoff moment.

        :param as_of:
            The cutoff moment. A unit is compared only if its whole conversion
            window ended at or before this moment.
        :returns:
            A :class:`.TwoSourceAnalysisResult`.
        """
        as_of = self._validate_as_of(as_of)
        observations = self._ensure_observations(as_of)
        control_group, treatment_group = self._resolve_groups(observations)

        summary = compute_summary(
            observations.values(),
            control_group,
            treatment_group,
            as_of,
            decimal_places=self.decimal_places,
            statistic_decimal_places=self.statistic_decimal_places,
            p_value_decimal_places=self.p_value_decimal_places
        )

        units = self._build_units_table(observations)

        return TwoSourceAnalysisResult(
            as_of,
            units,
            summary,
            self._exposure_source_table(),
            self._conversion_source_table()
        )

    def units_table(self, as_of):
        """
        Return the native per-unit analysis table at the cutoff.

        :param as_of:
            The cutoff moment.
        """
        as_of = self._validate_as_of(as_of)
        observations = self._ensure_observations(as_of)

        return self._build_units_table(observations)

    def summary(self, as_of):
        """
        Return only the :class:`.TwoSourceSummary` at the cutoff.

        :param as_of:
            The cutoff moment.
        """
        return self.analyze(as_of).summary

    def snapshot(self, as_of):
        """
        Capture an immutable snapshot at the cutoff.

        Later backfills, corrections and deletions do not change the snapshot.

        :param as_of:
            The cutoff moment.
        """
        result = self.analyze(as_of)
        exposures = OrderedDict(self._exposures)
        conversions = OrderedDict(self._conversions)

        # Rebuild the record tables from the copied indexes so that a snapshot
        # never observes later backfills, corrections or deletions.
        snapshot_result = TwoSourceAnalysisResult(
            result.as_of,
            result.units,
            result.summary,
            _records_to_table(exposures, EXPOSURE_FIELDS, _EXPOSURE_TYPES),
            _records_to_table(conversions, CONVERSION_FIELDS, _CONVERSION_TYPES)
        )

        return TwoSourceSnapshot(self, snapshot_result, exposures, conversions)

    # ------------------------------------------------------------------
    # Validation and parsing
    # ------------------------------------------------------------------
    def _parse_exposures(self, records, mapping, merge):
        parsed = []

        for record in _iter_source_records(records, EXPOSURE_FIELDS, mapping=mapping):
            if merge:
                record_id = self._require_record_id(record, mapping)

                if record_id not in self._exposures:
                    raise MissingRecordError('Unknown exposure record id: %r.' % (record_id,))

                parsed.append(merge_exposure(self._exposures[record_id], record, mapping))
            else:
                parsed.append(build_exposure(record, mapping))

        self._check_unique(parsed, None if merge else self._exposures, 'exposure')
        self._aware = self._check_awareness(parsed, exposure=True)

        return parsed

    def _parse_conversions(self, records, mapping, merge):
        parsed = []

        for record in _iter_source_records(records, CONVERSION_FIELDS, optional=('success',), mapping=mapping):
            if merge:
                record_id = self._require_record_id(record, mapping)

                if record_id not in self._conversions:
                    raise MissingRecordError('Unknown conversion record id: %r.' % (record_id,))

                parsed.append(merge_conversion(self._conversions[record_id], record, mapping))
            else:
                parsed.append(build_conversion(record, mapping))

        self._check_unique(parsed, None if merge else self._conversions, 'conversion')
        self._aware = self._check_awareness(parsed, exposure=False)

        return parsed

    def _require_record_id(self, record, mapping):
        return validate_id(get_field(record, 'record_id', mapping), 'record_id')

    def _check_unique(self, parsed, existing, label):
        seen = set()

        for record in parsed:
            record_id = record.record_id

            if record_id in seen:
                raise DuplicateRecordError('Duplicate %s record id in batch: %r.' % (label, record_id))

            if existing is not None and record_id in existing:
                raise DuplicateRecordError('Duplicate %s record id: %r.' % (label, record_id))

            seen.add(record_id)

    def _check_awareness(self, parsed, exposure):
        awarenesses = {is_aware(record.exposed_at if exposure else record.converted_at) for record in parsed}

        if len(awarenesses) > 1:
            raise RecordValidationError(
                'All timestamps must be either timezone-aware or naive; do not mix them.'
            )

        if awarenesses:
            awareness = awarenesses.pop()

            if self._aware is not None and self._aware != awareness:
                raise RecordValidationError(
                    'All timestamps must be either timezone-aware or naive; do not mix them.'
                )

            return awareness

        return self._aware

    def _commit_exposures(self, parsed, merge=False):
        touched = set()

        for exposure in parsed:
            if merge:
                previous = self._exposures[exposure.record_id]
                touched.add(previous.unit_id)

                if previous.unit_id != exposure.unit_id:
                    self._unit_exposures[previous.unit_id].pop(exposure.record_id, None)

                    if not self._unit_exposures[previous.unit_id]:
                        del self._unit_exposures[previous.unit_id]

            self._exposures[exposure.record_id] = exposure
            self._unit_exposures[exposure.unit_id][exposure.record_id] = exposure
            touched.add(exposure.unit_id)

        self._exposure_source_cache = None
        self._invalidate(touched)

    def _commit_conversions(self, parsed, merge=False):
        touched = set()

        for conversion in parsed:
            if merge:
                previous = self._conversions[conversion.record_id]
                touched.add(previous.unit_id)

                if previous.unit_id != conversion.unit_id:
                    self._unit_conversions[previous.unit_id].pop(conversion.record_id, None)

                    if not self._unit_conversions[previous.unit_id]:
                        del self._unit_conversions[previous.unit_id]

            self._conversions[conversion.record_id] = conversion
            self._unit_conversions[conversion.unit_id][conversion.record_id] = conversion
            touched.add(conversion.unit_id)

        self._conversion_source_cache = None
        self._invalidate(touched)

    def _invalidate(self, unit_ids):
        for unit_id in unit_ids:
            self._cache.pop(unit_id, None)

    def _normalise_ids(self, record_ids):
        if isinstance(record_ids, (str, bytes)) or not hasattr(record_ids, '__iter__'):
            record_ids = [record_ids]

        ids = []
        seen = set()

        for record_id in record_ids:
            validate_id(record_id, 'record_id')

            if record_id in seen:
                raise DuplicateRecordError('Duplicate record id in batch: %r.' % (record_id,))

            seen.add(record_id)
            ids.append(record_id)

        return ids

    def _format_ids(self, record_ids):
        return ', '.join(repr(record_id) for record_id in record_ids)

    def _validate_as_of(self, as_of):
        as_of = parse_timestamp(as_of, 'as_of')

        if self._aware is not None and is_aware(as_of) != self._aware:
            raise RecordValidationError(
                'as_of must be timezone-aware if and only if the records are.'
            )

        return as_of

    def _ensure_observations(self, as_of):
        if self._cache_as_of != as_of:
            self._cache = {}
            self._cache_as_of = as_of

        observations = OrderedDict()
        recomputed = []

        for unit_id in list(self._unit_exposures.keys()):
            if unit_id not in self._cache:
                self._cache[unit_id] = self._compute_observation(unit_id, as_of)
                recomputed.append(unit_id)

            observations[unit_id] = self._cache[unit_id]

        for unit_id in list(self._cache.keys()):
            if unit_id not in observations:
                del self._cache[unit_id]

        self._recomputed_unit_ids = tuple(recomputed)

        return observations

    def _compute_observation(self, unit_id, as_of):
        exposures = self._unit_exposures.get(unit_id)

        if not exposures:
            return None

        first = min(exposures.values(), key=exposure_order_key)
        window_end = first.exposed_at + self._window
        observed = window_end <= as_of

        in_window = 0

        for conversion in self._unit_conversions.get(unit_id, {}).values():
            if not conversion.success:
                continue

            if first.exposed_at <= conversion.converted_at < window_end and conversion.converted_at <= as_of:
                in_window += 1

        converted = in_window > 0 if observed else None

        return UnitObservation(
            unit_id,
            first.group,
            first,
            window_end,
            observed,
            in_window,
            converted
        )

    def _resolve_groups(self, observations):
        if self._control_group is not None and self._treatment_group is not None:
            return self._control_group, self._treatment_group

        groups = []

        for observation in observations.values():
            if observation.group not in groups:
                groups.append(observation.group)

        if len(groups) != 2:
            raise GroupConfigurationError(
                'Expected exactly two distinct groups to infer control and treatment, got %i. '
                'Specify control_group and treatment_group explicitly.' % len(groups)
            )

        # Deterministic regardless of ingestion order: sort by type name and
        # string form, so 'control' precedes 'treatment' and 0 precedes 1.
        groups.sort(key=lambda group: (type(group).__name__, str(group)))

        return groups[0], groups[1]

    def _build_units_table(self, observations):
        from agate.table import Table

        rows = []
        ordered = sorted(observations.values(), key=lambda observation: (
            observation.first_exposed_at,
            exposure_order_key(observation.exposure)
        ))

        for observation in ordered:
            rows.append([
                observation.unit_id,
                observation.group,
                observation.first_exposed_at,
                observation.first_exposure_id,
                observation.window_end,
                observation.observed,
                observation.converted,
                observation.in_window_conversions
            ])

        column_names = [
            'unit_id',
            'group',
            'first_exposed_at',
            'first_exposure_id',
            'window_end',
            'observed',
            'converted',
            'in_window_conversions'
        ]
        column_types = [
            Native(),
            Native(),
            DateTime(),
            Native(),
            DateTime(),
            Boolean(),
            Boolean(),
            Number()
        ]

        return Table(rows, column_names, column_types)
