==============================
Two-source experiment analysis
==============================

An experiment's data usually arrives from two different sources: **exposures**
(when a unit actually entered an arm) and **conversions** (whether a unit
converted, and when). The :class:`.TwoSourceAnalysis` class joins those sources
into one analysis-ready sample per unit, then compares the two arms.

The analysis follows five rules:

1. **First exposure wins.** A unit's group is taken from its first exposure,
   ordered by the actual moment of exposure and then by the exposure id.
2. **Fixed window, left-closed and right-open.** A conversion counts only if it
   succeeded in ``[first_exposure, first_exposure + conversion_window)``.
3. **Only fully observed units are compared.** A unit enters the comparison
   only if its whole window ended at or before the cutoff moment (``as_of``).
   Units that are still inside their window are *censored*: they are excluded,
   never counted as a zero conversion.
4. **One sample per unit.** A unit contributes at most one sample and at most
   one conversion, however many exposure or conversion records it has.
5. **Records are keyed by ``record_id``.** Either source can be backfilled,
   corrected or deleted later, which re-runs the affected units.

Basic usage
-----------

.. code-block:: python

    import datetime
    import agate

    analysis = agate.TwoSourceAnalysis(conversion_window=datetime.timedelta(days=7))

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
        {
            'record_id': 'c1',
            'unit_id': 1,
            'converted_at': '2026-01-02T00:00:00',
            'success': True
        }
    ])

    result = analysis.analyze('2026-01-10T00:00:00')

``result.units`` is a native :class:`.Table` with one row per exposed unit:

+-----------------------------+-----------------------------------------------------+
| Column                      | Meaning                                             |
+=============================+=====================================================+
| ``unit_id``                 | The unit's identifier.                              |
+-----------------------------+-----------------------------------------------------+
| ``group``                   | The group of the unit's first exposure.             |
+-----------------------------+-----------------------------------------------------+
| ``first_exposed_at``        | The first exposure's actual moment.                 |
+-----------------------------+-----------------------------------------------------+
| ``first_exposure_id``       | The first exposure's exposure id.                   |
+-----------------------------+-----------------------------------------------------+
| ``window_end``              | ``first_exposed_at + conversion_window``.           |
+-----------------------------+-----------------------------------------------------+
| ``observed``                | ``True`` if the window ended at or before ``as_of``.|
+-----------------------------+-----------------------------------------------------+
| ``converted``               | Outcome for observed units, ``None`` if censored.   |
+-----------------------------+-----------------------------------------------------+
| ``in_window_conversions``   | Successful conversions inside the window.           |
+-----------------------------+-----------------------------------------------------+

Comparison
----------

.. code-block:: python

    result.sample_sizes        # (control_n, treatment_n)
    result.conversion_rates    # (control_rate, treatment_rate)
    result.difference          # treatment_rate - control_rate
    result.z                   # two-sided pooled-proportion z statistic
    result.p_value             # two-sided p-value
    result.status              # 'ok', 'empty_group' or 'zero_variance'

Only fully observed units contribute to the sample sizes and rates. If either
group has no fully observed units, :attr:`~.TwoSourceSummary.status` is
``empty_group``. If the pooled proportion is 0 or 1, the z statistic would
divide by zero, so ``status`` is ``zero_variance``. In both cases ``z`` and
``p_value`` are ``None`` rather than a misleading number.

Rounding
--------

Proportions are kept at full precision internally. They are rounded with
round-half-to-even only when read from the output, using
``decimal_places`` (rates and difference), ``statistic_decimal_places`` (the z
statistic) and ``p_value_decimal_places`` (the p-value). The exact values remain
available as ``rate_exact``, ``difference_exact``, ``z_exact`` and
``p_value_exact``.

Backfill, correction and deletion
---------------------------------

.. code-block:: python

    # Backfill more of either source. Duplicate record ids are rejected.
    analysis.add_conversions([...])

    # Correct by record id. Unspecified fields keep their current value.
    analysis.correct_conversions([{'record_id': 'c1', 'success': False}])

    # Delete by record id.
    analysis.remove_exposures(['e1'])

Every batch is validated in full before any state changes, so an invalid batch
leaves no partial result. An ordinary correction only recomputes the units it
touches; see :attr:`.TwoSourceAnalysis.recomputed_unit_ids`.

Snapshots
---------

A :class:`.TwoSourceSnapshot` captures the records and the result at one cutoff.
Later backfills, corrections and deletions never change an existing snapshot.

.. code-block:: python

    snapshot = analysis.snapshot('2026-01-10T00:00:00')
    analysis.add_conversions([...])
    snapshot.conversion_rates      # unchanged

Native types
------------

Identifiers and group labels keep their Python types: integer unit ids stay
integer, ``decimal.Decimal`` ids stay ``Decimal``, and group labels are compared
without coercion. The output tables use :class:`.Native` for those columns, so
no value is silently re-typed.
