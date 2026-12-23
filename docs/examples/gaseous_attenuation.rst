Gaseous attenuation curves (ITU-R P.676)
========================================

Reproduces the reference figures from Recommendation ITU-R P.676: wet vs. dry specific attenuation (0–1000 GHz), altitude-dependent specific attenuation across the 50–70 GHz oxygen band, and exact line-by-line vs. Annex 2 approximate slant-path attenuation.

.. literalinclude:: ../../examples/gaseous_attenuation.py
   :language: python

.. figure:: ../images/gaseous_attenuation_wet_dry.png
   :align: center
   :figclass: align-center
   :alt: Wet vs dry atmospheric specific gaseous attenuation

   Specific attenuation due to atmospheric gases for wet and dry atmospheres (0–1000 GHz).

.. figure:: ../images/gaseous_attenuation_altitudes.png
   :align: center
   :figclass: align-center
   :alt: Specific gaseous attenuation at 50-70 GHz by altitude

   Specific attenuation in the 50–70 GHz oxygen band at altitudes from 0 to 20 km.

.. figure:: ../images/gaseous_attenuation_approx_vs_exact.png
   :align: center
   :figclass: align-center
   :alt: Exact vs approximate slant-path gaseous attenuation

   Comparison of exact line-by-line and Annex 2 approximate zenith gaseous attenuation.
