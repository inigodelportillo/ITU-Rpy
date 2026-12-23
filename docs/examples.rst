Examples
========

In addition to the :ref:`Quick Start` guide, the ``examples/`` directory in the repository contains standalone scripts covering advanced Earth-space, terrestrial, and time-series propagation workflows.

LEO satellite pass
------------------

Computes elevation angle, slant range, ground station altitude, and atmospheric attenuation contributions along a 1200 km Low Earth Orbit (LEO) pass over Madrid at 20 GHz.

.. literalinclude:: ../examples/leo_satellite_pass.py
   :language: python

.. figure:: images/leo_satellite_pass.png
   :scale: 80 %
   :align: center
   :figclass: align-center
   :alt: LEO satellite pass atmospheric attenuation

   Elevation angle, slant range, and atmospheric attenuation along a LEO-1200 pass.


Time-series synthesis (ITU-R P.1853)
------------------------------------

Synthesizes 1-hour (1 Hz) time series of gaseous, cloud, rain, scintillation, and total attenuation for a Ka-band link in Boston using Recommendation ITU-R P.1853, and compares the empirical CCDF against ITU-R P.618.

.. literalinclude:: ../examples/time_series_synthesis.py
   :language: python

.. figure:: images/time_series_synthesis.png
   :scale: 80 %
   :align: center
   :figclass: align-center
   :alt: ITU-R P.1853 time series synthesis

   Synthesized attenuation time series and CCDF comparison with ITU-R P.618.


Fade dynamics (ITU-R P.1623)
----------------------------

Computes fade duration exceedance probability, annual number of fades, and conditional fade slope distribution using Recommendation ITU-R P.1623.

.. literalinclude:: ../examples/fade_dynamics.py
   :language: python

.. figure:: images/fade_dynamics.png
   :scale: 85 %
   :align: center
   :figclass: align-center
   :alt: ITU-R P.1623 fade duration and fade slope

   Fade duration exceedance probability, annual fade count, and fade slope distribution.


Site diversity, XPD, and inter-annual risk
------------------------------------------

Evaluates two-site diversity rain outage probability (ITU-R P.618), rain cross-polarization discrimination (ITU-R P.618), and inter-annual risk of exceedance (ITU-R P.678).

.. literalinclude:: ../examples/site_diversity_and_xpd.py
   :language: python

.. figure:: images/site_diversity_and_xpd.png
   :scale: 85 %
   :align: center
   :figclass: align-center
   :alt: Site diversity, XPD, and inter-annual risk

   Two-site diversity gain, rain XPD, and ITU-R P.678 inter-annual risk of exceedance.


Terrestrial line-of-sight link (ITU-R P.530)
-------------------------------------------

Models a 15 km terrestrial LOS link at 18 GHz and 38 GHz, including first Fresnel zone radius, gaseous attenuation, rain attenuation, and multipath fading.

.. literalinclude:: ../examples/terrestrial_los_link.py
   :language: python

.. figure:: images/terrestrial_los_link.png
   :scale: 85 %
   :align: center
   :figclass: align-center
   :alt: Terrestrial LOS link propagation

   First Fresnel zone radius, terrestrial rain attenuation, and multipath fading exceedance.


Custom atmospheric parameters & model versions
----------------------------------------------

Demonstrates overriding ITU-R digital maps with local meteorological measurements, comparing ``mode='approx'`` vs. ``mode='exact'`` gaseous attenuation at high-altitude stations, and switching ITU-R model versions.

.. literalinclude:: ../examples/custom_atmospheric_parameters.py
   :language: python

.. figure:: images/custom_atmospheric_parameters.png
   :scale: 85 %
   :align: center
   :figclass: align-center
   :alt: Custom atmospheric parameters and model versions

   High-altitude gaseous attenuation (approx vs. exact) and ITU-R P.618-13 vs. P.618-14.


2D parameter sweep (elevation & unavailability)
---------------------------------------------

Shows the recommended pattern for sweeping over both elevation angle (``el``) and unavailability (``p``) simultaneously by vectorizing ``el`` inside a loop over ``p``.

.. literalinclude:: ../examples/vectorized_2d_sweep.py
   :language: python

.. figure:: images/vectorized_2d_sweep.png
   :scale: 80 %
   :align: center
   :figclass: align-center
   :alt: 2D atmospheric attenuation sweep

   Total atmospheric attenuation contour across elevation angle and unavailability.
