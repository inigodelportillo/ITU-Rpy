Time-series synthesis (ITU-R P.1853)
====================================

Synthesizes 1-hour (1 Hz) time series of gaseous, cloud, rain, scintillation, and total attenuation for a Ka-band link in Boston using Recommendation ITU-R P.1853, and compares the empirical CCDF against ITU-R P.618.

.. literalinclude:: ../../examples/time_series_synthesis.py
   :language: python

.. figure:: ../images/time_series_synthesis.png
   :align: center
   :figclass: align-center
   :alt: ITU-R P.1853 time series synthesis

   Synthesized attenuation time series and CCDF comparison with ITU-R P.618.
