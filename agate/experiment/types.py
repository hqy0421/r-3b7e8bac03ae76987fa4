"""
Native agate data types used by the two-source experiment analysis.
"""

from agate.data_types.base import DataType


class Native(DataType):
    """
    Data type that preserves the Python value exactly as it was supplied.

    This is used for identifiers and group labels, whose concrete type (for
    example :class:`int`, :class:`str` or :class:`decimal.Decimal`) is part of
    the caller's data model. No conversion or null-detection is performed.
    """
    def cast(self, d):
        return d

    def csvify(self, d):
        if d is None:
            return None

        return str(d)

    def jsonify(self, d):
        return d
