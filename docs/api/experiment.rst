=============================
Experiment analysis
=============================

.. automodule:: agate.experiment
    :no-members:

.. autosummary::
    :nosignatures:

    agate.TwoSourceAnalysis

.. autosummary::
    :nosignatures:

    agate.TwoSourceAnalysis.analyze
    agate.TwoSourceAnalysis.units_table
    agate.TwoSourceAnalysis.summary
    agate.TwoSourceAnalysis.snapshot
    agate.TwoSourceAnalysis.add_exposures
    agate.TwoSourceAnalysis.add_conversions
    agate.TwoSourceAnalysis.correct_exposures
    agate.TwoSourceAnalysis.correct_conversions
    agate.TwoSourceAnalysis.remove_exposures
    agate.TwoSourceAnalysis.remove_conversions

Properties
----------

.. autosummary::
    :nosignatures:

    agate.TwoSourceAnalysis.conversion_window
    agate.TwoSourceAnalysis.control_group
    agate.TwoSourceAnalysis.treatment_group
    agate.TwoSourceAnalysis.exposure_count
    agate.TwoSourceAnalysis.conversion_count
    agate.TwoSourceAnalysis.unit_ids
    agate.TwoSourceAnalysis.recomputed_unit_ids
    agate.TwoSourceAnalysis.exposure_table
    agate.TwoSourceAnalysis.conversion_table

Results
-------

.. autosummary::
    :nosignatures:

    agate.TwoSourceAnalysisResult
    agate.TwoSourceSnapshot
    agate.TwoSourceSummary
    agate.GroupStatistics
    agate.UnitObservation

Records and types
-----------------

.. autosummary::
    :nosignatures:

    agate.Exposure
    agate.Conversion
    agate.Native

Constants
---------

.. autosummary::
    :nosignatures:

    agate.STATUS_OK
    agate.STATUS_EMPTY_GROUP
    agate.STATUS_ZERO_VARIANCE
    agate.TEST_NAME

Detailed list
-------------

.. autoclass:: agate.TwoSourceAnalysis
    :members:

.. autoclass:: agate.TwoSourceAnalysisResult
    :members:

.. autoclass:: agate.TwoSourceSnapshot
    :members:

.. autoclass:: agate.TwoSourceSummary
    :members:

.. autoclass:: agate.GroupStatistics
    :members:
    :inherited-members:

.. autoclass:: agate.UnitObservation
    :members:

.. autoclass:: agate.Exposure
    :members:

.. autoclass:: agate.Conversion
    :members:

.. autoclass:: agate.Native
    :members:
