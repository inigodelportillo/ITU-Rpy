Single location attenuation vs. frequency & elevation
=====================================================

Computes atmospheric attenuation contributions at Boston as a function of link frequency (0.63 to 100 GHz) and elevation angle (5 to 90 deg) for 1 % unavailability.

.. literalinclude:: ../../examples/single_location_vs_freq_el.py
   :language: python

.. figure:: ../images/single_location_vs_freq.png
   :align: center
   :figclass: align-center
   :alt: Atmospheric attenuation vs frequency

   Atmospheric attenuation contributions vs. frequency at Boston (GEO 77 W, p = 1 %).

.. figure:: ../images/single_location_vs_el.png
   :align: center
   :figclass: align-center
   :alt: Atmospheric attenuation vs elevation angle

   Atmospheric attenuation contributions vs. elevation angle at Boston (22.5 GHz, p = 1 %).
