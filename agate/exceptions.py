"""
This module contains various exceptions raised by agate.
"""


class DataTypeError(TypeError):  # pragma: no cover
    """
    A calculation was attempted with an invalid :class:`.DataType`.
    """
    pass


class UnsupportedAggregationError(TypeError):  # pragma: no cover
    """
    An :class:`.Aggregation` was attempted which is not supported.

    For example, if a :class:`.Percentiles` is applied to a :class:`.TableSet`.
    """
    pass


class CastError(Exception):  # pragma: no cover
    """
    A column value can not be cast to the correct type.
    """
    pass


class FieldSizeLimitError(Exception):  # pragma: no cover
    """
    A field in a CSV file exceeds the maximum length.

    This length may be the default or one set by the user.
    """
    def __init__(self, limit, line_number):
        super().__init__(
            'CSV contains a field longer than the maximum length of %i characters on line %i. Try raising the maximum '
            'with the field_size_limit parameter, or try setting quoting=csv.QUOTE_NONE.' % (limit, line_number)
        )


class ExperimentError(ValueError):
    """
    Base class for errors raised during a two-source experiment analysis.

    Inherits from :class:`ValueError` so that callers can catch either this
    class or the usual builtin.
    """
    pass


class RecordValidationError(ExperimentError):
    """
    An exposure or conversion record is malformed or inconsistent with the
    records already loaded.
    """
    pass


class DuplicateRecordError(ExperimentError):
    """
    A record id was supplied more than once, either within a batch or in
    addition to a record that is already loaded.
    """
    pass


class MissingRecordError(ExperimentError):
    """
    A record id was referenced by a correction or deletion, but is not loaded.
    """
    pass


class GroupConfigurationError(ExperimentError):
    """
    The experiment's group labels can not be used for a two-group comparison.
    """
    pass
