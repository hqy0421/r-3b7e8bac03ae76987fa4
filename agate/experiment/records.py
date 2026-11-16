"""
Canonical record representations and parsing for two-source experiment
analysis.

An *exposure* is a record that a unit was exposed to an experiment arm. Its
group assignment is derived from the unit's first exposure, ordered by the
actual moment of exposure and then by the exposure id (see
:class:`.TwoSourceAnalysis`).

A *conversion* is a record that a unit performed some conversion event. Only
records with ``success=True`` inside the conversion window count towards a
conversion.

Records are exposed as immutable, hashable value objects so that they can be
freely shared between snapshots without risk of mutation.
"""

import datetime
from collections.abc import Mapping
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation

import isodate

from agate.data_types import Boolean
from agate.exceptions import CastError, RecordValidationError

#: Canonical fields of an exposure record.
EXPOSURE_FIELDS = ('record_id', 'unit_id', 'exposure_id', 'exposed_at', 'group')

#: Canonical fields of a conversion record.
CONVERSION_FIELDS = ('record_id', 'unit_id', 'converted_at', 'success')

#: Canonical fields shared by both record types.
RECORD_FIELDS = ('record_id', 'unit_id')


@dataclass(frozen=True)
class Exposure:
    """
    A single exposure record.

    :param record_id:
        A unique identifier for this record, used by backfill, correction and
        deletion.
    :param unit_id:
        The unit (for example, a user) this exposure belongs to.
    :param exposure_id:
        The identifier of the exposure event. Used, after the actual moment,
        to break ties when selecting a unit's first exposure.
    :param exposed_at:
        The actual moment of exposure, as a :class:`datetime.datetime`.
    :param group:
        The experiment arm this exposure belongs to.
    """
    record_id: object
    unit_id: object
    exposure_id: object
    exposed_at: datetime.datetime
    group: object


@dataclass(frozen=True)
class Conversion:
    """
    A single conversion record.

    :param record_id:
        A unique identifier for this record.
    :param unit_id:
        The unit this conversion belongs to.
    :param converted_at:
        The actual moment of the conversion, as a :class:`datetime.datetime`.
    :param success:
        If :code:`True`, this record counts as a successful conversion if it
        falls inside a conversion window. Records with :code:`False` are
        retained so that a conversion can be corrected without losing history.
    """
    record_id: object
    unit_id: object
    converted_at: datetime.datetime
    success: bool


def is_aware(value):
    """
    Return :code:`True` if a datetime carries a usable timezone.
    """
    return value.tzinfo is not None and value.utcoffset() is not None


def validate_id(value, field):
    """
    Validate that an identifier is present and hashable.
    """
    if value is None:
        raise RecordValidationError('"%s" must not be null.' % field)

    try:
        hash(value)
    except TypeError:
        raise RecordValidationError('"%s" must be hashable, got %r.' % (field, value))

    return value


def parse_timestamp(value, field):
    """
    Coerce a value to a :class:`datetime.datetime`.

    Accepts :class:`datetime.datetime`, :class:`datetime.date` (midnight) and
    ISO 8601 strings, including strings with a UTC offset.
    """
    if isinstance(value, datetime.datetime):
        return value

    if isinstance(value, datetime.date):
        return datetime.datetime.combine(value, datetime.time.min)

    if isinstance(value, str):
        text = value.strip()

        if text:
            try:
                return datetime.datetime.fromisoformat(text)
            except ValueError:
                pass

            try:
                return isodate.parse_datetime(text)
            except (isodate.ISO8601Error, ValueError):
                pass

    raise RecordValidationError('"%s" must be a datetime or an ISO 8601 string, got %r.' % (field, value))


def parse_success(value):
    """
    Coerce a conversion success flag to :class:`bool`.
    """
    if isinstance(value, bool):
        return value

    if isinstance(value, float):
        if value == 0.0:
            return False
        if value == 1.0:
            return True

    try:
        result = Boolean().cast(value)
    except CastError:
        raise RecordValidationError('"success" must be a boolean, got %r.' % (value,))

    if result is None:
        raise RecordValidationError('"success" must not be null.')

    return result


def has_field(record, key):
    """
    Return :code:`True` if a record provides a field named ``key``.
    """
    if isinstance(record, Mapping):
        return key in record

    keys = getattr(record, 'keys', None)

    if keys is None:  # pragma: no cover
        return False

    return key in keys()


def get_field(record, key, mapping):
    """
    Read a canonical field from a record, honouring a column mapping.

    :param record:
        A mapping or an agate :class:`.Row`.
    :param key:
        The canonical field name.
    :param mapping:
        A dictionary mapping canonical field names to the keys used by
        ``record``.
    """
    actual = mapping.get(key, key)

    if not has_field(record, actual):
        raise RecordValidationError('Missing required field "%s".' % actual)

    return record[actual]


def build_exposure(record, mapping):
    """
    Build an :class:`.Exposure` from a mapping or :class:`.Row`.
    """
    record_id = validate_id(get_field(record, 'record_id', mapping), 'record_id')
    unit_id = validate_id(get_field(record, 'unit_id', mapping), 'unit_id')
    exposure_id = validate_id(get_field(record, 'exposure_id', mapping), 'exposure_id')
    exposed_at = parse_timestamp(get_field(record, 'exposed_at', mapping), 'exposed_at')
    group = validate_id(get_field(record, 'group', mapping), 'group')

    return Exposure(record_id, unit_id, exposure_id, exposed_at, group)


def build_conversion(record, mapping):
    """
    Build a :class:`.Conversion` from a mapping or :class:`.Row`.
    """
    record_id = validate_id(get_field(record, 'record_id', mapping), 'record_id')
    unit_id = validate_id(get_field(record, 'unit_id', mapping), 'unit_id')
    converted_at = parse_timestamp(get_field(record, 'converted_at', mapping), 'converted_at')

    if has_field(record, mapping.get('success', 'success')):
        success = parse_success(get_field(record, 'success', mapping))
    else:
        success = True

    return Conversion(record_id, unit_id, converted_at, success)


def merge_exposure(existing, record, mapping):
    """
    Apply a partial correction to an existing :class:`.Exposure`.

    Fields not present in ``record`` retain their existing values.
    """
    record_id = validate_id(get_field(record, 'record_id', mapping), 'record_id')

    values = {
        'unit_id': existing.unit_id,
        'exposure_id': existing.exposure_id,
        'exposed_at': existing.exposed_at,
        'group': existing.group
    }

    for field in ('unit_id', 'exposure_id', 'exposed_at', 'group'):
        if not has_field(record, mapping.get(field, field)):
            continue

        value = get_field(record, field, mapping)

        if field == 'exposed_at':
            value = parse_timestamp(value, field)
        else:
            value = validate_id(value, field)

        values[field] = value

    return Exposure(record_id, values['unit_id'], values['exposure_id'], values['exposed_at'], values['group'])


def merge_conversion(existing, record, mapping):
    """
    Apply a partial correction to an existing :class:`.Conversion`.

    Fields not present in ``record`` retain their existing values.
    """
    record_id = validate_id(get_field(record, 'record_id', mapping), 'record_id')

    unit_id = existing.unit_id
    converted_at = existing.converted_at
    success = existing.success

    if has_field(record, mapping.get('unit_id', 'unit_id')):
        unit_id = validate_id(get_field(record, 'unit_id', mapping), 'unit_id')

    if has_field(record, mapping.get('converted_at', 'converted_at')):
        converted_at = parse_timestamp(get_field(record, 'converted_at', mapping), 'converted_at')

    if has_field(record, mapping.get('success', 'success')):
        success = parse_success(get_field(record, 'success', mapping))

    return Conversion(record_id, unit_id, converted_at, success)


def table_records(table, fields, optional=()):
    """
    Convert an agate :class:`.Table` into a sequence of records keyed by the
    table's own column names.

    Canonical field mapping is applied afterwards by :func:`.get_field`, so a
    table may use any column names as long as ``mapping`` translates them.
    """
    del fields, optional

    column_names = table.column_names

    return [
        dict(zip(column_names, row.values()))
        for row in table.rows
    ]


def exposure_order_key(exposure):
    """
    Key used to select a unit's first exposure.

    Exposures are ordered by their actual moment and then by their exposure id.
    Numeric exposure ids sort numerically and other ids sort by their string
    representation. The record id is a final tie-breaker so that the result is
    deterministic.
    """
    exposure_id = exposure.exposure_id

    if isinstance(exposure_id, bool):
        id_key = (1, str(exposure_id))
    elif isinstance(exposure_id, (int, float, Decimal)):
        try:
            id_key = (0, Decimal(str(exposure_id)))
        except InvalidOperation:  # pragma: no cover
            id_key = (1, str(exposure_id))
    else:
        id_key = (1, str(exposure_id))

    return (exposure.exposed_at, id_key, str(exposure.record_id))
