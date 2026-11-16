"""
Summary statistics for a two-source experiment analysis.

This module implements the output side of the analysis: rounding of
proportions, the two-sample pooled-proportion z-test and the explicit statuses
used when a comparison can not be computed.

Proportions are kept at full :class:`decimal.Decimal` precision while the
analysis runs. They are rounded with ``ROUND_HALF_EVEN`` only when they are
read from a :class:`.TwoSourceSummary` (i.e. "at the exit").
"""

import datetime
import math
from dataclasses import dataclass
from decimal import Decimal, localcontext

#: The comparison was computed successfully.
STATUS_OK = 'ok'

#: At least one of the two groups has no fully observed units.
STATUS_EMPTY_GROUP = 'empty_group'

#: The pooled proportion is 0 or 1, so the z statistic divides by zero.
STATUS_ZERO_VARIANCE = 'zero_variance'

#: Name of the hypothesis test reported by :class:`.TwoSourceSummary`.
TEST_NAME = 'two-sided pooled proportion z-test'


def validate_decimal_places(decimal_places):
    """
    Validate a count of decimal places.

    :code:`None` is permitted and means "do not round".
    """
    if decimal_places is None:
        return None

    if isinstance(decimal_places, bool) or not isinstance(decimal_places, int):
        raise ValueError('decimal_places must be an integer or None.')

    if decimal_places < 0:
        raise ValueError('decimal_places must not be negative.')

    return decimal_places


def quantize_half_even(value, decimal_places):
    """
    Quantize a :class:`decimal.Decimal` using round-half-to-even.

    :code:`None` is passed through unchanged, as is any value when
    ``decimal_places`` is :code:`None`.
    """
    if value is None or decimal_places is None:
        return value

    validate_decimal_places(decimal_places)

    with localcontext() as context:
        context.prec = 50
        quantum = Decimal(1).scaleb(-decimal_places)

        return value.quantize(quantum, rounding='ROUND_HALF_EVEN')


def two_sided_p_value(z):
    """
    Compute the two-sided p-value for a standard normal statistic.

    Uses :func:`math.erfc`, so no third-party statistics package is required.
    """
    if z is None:
        return None

    probability = math.erfc(abs(float(z)) / math.sqrt(2))

    if probability < 0.0:  # pragma: no cover
        probability = 0.0
    elif probability > 1.0:  # pragma: no cover
        probability = 1.0

    return Decimal(repr(probability))


@dataclass(frozen=True)
class GroupStatistics:
    """
    Statistics for one arm of the comparison.

    :param group:
        The group label.
    :param n:
        The number of fully observed units in this group.
    :param conversions:
        The number of those units that converted.
    :param rate_exact:
        The conversion rate at full precision, or :code:`None` when the group
        is empty.
    :param decimal_places:
        Decimal places used by :attr:`rate`.
    """
    group: object
    n: int
    conversions: int
    rate_exact: object
    decimal_places: object = 4

    @property
    def rate(self):
        """
        The conversion rate rounded with round-half-to-even, or :code:`None`.
        """
        return quantize_half_even(self.rate_exact, self.decimal_places)

    def as_dict(self):
        """
        Return this group's statistics as a dictionary of native values.
        """
        return {
            'group': self.group,
            'n': self.n,
            'conversions': self.conversions,
            'rate': self.rate
        }


@dataclass(frozen=True)
class TwoSourceSummary:
    """
    The group-level result of a two-source experiment analysis.

    The control group's rate is subtracted from the treatment group's rate, so
    a positive :attr:`difference` favours the treatment.

    :param control:
        Statistics for the control arm.
    :param treatment:
        Statistics for the treatment arm.
    :param difference_exact:
        ``treatment rate - control rate`` at full precision, or :code:`None`
        if either group is empty.
    :param z_exact:
        The pooled-proportion z statistic at full precision, or :code:`None`.
    :param p_value_exact:
        The two-sided p-value at full precision, or :code:`None`.
    :param status:
        One of :data:`.STATUS_OK`, :data:`.STATUS_EMPTY_GROUP` or
        :data:`.STATUS_ZERO_VARIANCE`.
    :param decimal_places:
        Decimal places used when reading conversion rates and the difference.
    :param statistic_decimal_places:
        Decimal places used when reading the z statistic.
    :param p_value_decimal_places:
        Decimal places used when reading the p-value.
    :param as_of:
        The cutoff moment the comparison was evaluated at.
    """
    control: GroupStatistics
    treatment: GroupStatistics
    difference_exact: object
    z_exact: object
    p_value_exact: object
    status: str
    decimal_places: object
    statistic_decimal_places: object
    p_value_decimal_places: object
    as_of: datetime.datetime

    #: The name of the test used to produce :attr:`z` and :attr:`p_value`.
    test_name = TEST_NAME

    @property
    def sample_sizes(self):
        """
        A ``(control, treatment)`` tuple of fully observed sample sizes.
        """
        return (self.control.n, self.treatment.n)

    @property
    def conversion_rates(self):
        """
        A ``(control, treatment)`` tuple of rounded conversion rates.
        """
        return (self.control.rate, self.treatment.rate)

    @property
    def difference(self):
        """
        The rounded difference between the treatment and control rates.
        """
        return quantize_half_even(self.difference_exact, self.decimal_places)

    @property
    def z(self):
        """
        The rounded pooled-proportion z statistic, or :code:`None`.
        """
        return quantize_half_even(self.z_exact, self.statistic_decimal_places)

    @property
    def p_value(self):
        """
        The rounded two-sided p-value, or :code:`None`.
        """
        return quantize_half_even(self.p_value_exact, self.p_value_decimal_places)

    @property
    def is_comparable(self):
        """
        :code:`True` if a z-test could be computed.
        """
        return self.status == STATUS_OK

    @property
    def status_message(self):
        """
        A human-readable explanation of :attr:`status`.
        """
        if self.status == STATUS_OK:
            return 'Both groups have fully observed units and non-zero pooled variance.'

        if self.status == STATUS_EMPTY_GROUP:
            return 'At least one group has no fully observed units.'

        return 'The pooled proportion is 0 or 1, so the z statistic is undefined.'

    def as_dict(self):
        """
        Return this summary as a dictionary of native values.
        """
        return {
            'as_of': self.as_of,
            'test': TEST_NAME,
            'status': self.status,
            'status_message': self.status_message,
            'control': self.control.as_dict(),
            'treatment': self.treatment.as_dict(),
            'difference': self.difference,
            'z': self.z,
            'p_value': self.p_value,
            'decimal_places': self.decimal_places
        }


def compute_summary(observations, control_group, treatment_group, as_of,
                    decimal_places=4, statistic_decimal_places=4,
                    p_value_decimal_places=6):
    """
    Compute a :class:`.TwoSourceSummary` from unit observations.

    Only fully observed units are considered. Censored units are ignored
    entirely, rather than being treated as non-conversions.

    :param observations:
        An iterable of :class:`.UnitObservation` instances.
    :param control_group:
        The label of the control arm.
    :param treatment_group:
        The label of the treatment arm.
    :param as_of:
        The cutoff moment the observations were evaluated at.
    :param decimal_places:
        Decimal places for rates and the difference.
    :param statistic_decimal_places:
        Decimal places for the z statistic.
    :param p_value_decimal_places:
        Decimal places for the p-value.
    """
    validate_decimal_places(decimal_places)
    validate_decimal_places(statistic_decimal_places)
    validate_decimal_places(p_value_decimal_places)

    observed = [observation for observation in observations if observation.observed]

    control = [observation for observation in observed if observation.group == control_group]
    treatment = [observation for observation in observed if observation.group == treatment_group]

    control_n = len(control)
    treatment_n = len(treatment)
    control_conversions = sum(1 for observation in control if observation.converted)
    treatment_conversions = sum(1 for observation in treatment if observation.converted)

    with localcontext() as context:
        context.prec = 50

        control_rate = Decimal(control_conversions) / Decimal(control_n) if control_n else None
        treatment_rate = Decimal(treatment_conversions) / Decimal(treatment_n) if treatment_n else None

        if control_rate is not None and treatment_rate is not None:
            difference = treatment_rate - control_rate
        else:
            difference = None

        z_value = None
        p_value = None

        if not control_n or not treatment_n:
            status = STATUS_EMPTY_GROUP
        else:
            pooled = Decimal(control_conversions + treatment_conversions) / Decimal(control_n + treatment_n)

            if pooled == 0 or pooled == 1:
                status = STATUS_ZERO_VARIANCE
            else:
                variance = pooled * (1 - pooled) * (
                    Decimal(1) / Decimal(control_n) + Decimal(1) / Decimal(treatment_n)
                )
                standard_error = variance.sqrt()

                z_value = difference / standard_error
                p_value = two_sided_p_value(z_value)
                status = STATUS_OK

    control_statistics = GroupStatistics(
        control_group, control_n, control_conversions, control_rate, decimal_places
    )
    treatment_statistics = GroupStatistics(
        treatment_group, treatment_n, treatment_conversions, treatment_rate, decimal_places
    )

    return TwoSourceSummary(
        control_statistics,
        treatment_statistics,
        difference,
        z_value,
        p_value,
        status,
        decimal_places,
        statistic_decimal_places,
        p_value_decimal_places,
        as_of
    )
