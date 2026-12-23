Custom atmospheric parameters & model versions
==============================================

Demonstrates overriding ITU-R digital maps with local meteorological measurements, comparing ``mode='approx'`` vs. ``mode='exact'`` gaseous attenuation at high-altitude stations, and switching ITU-R model versions.

.. literalinclude:: ../../examples/custom_atmospheric_parameters.py
   :language: python

.. figure:: ../images/custom_atmospheric_parameters.png
   :align: center
   :figclass: align-center
   :alt: Custom atmospheric parameters and model versions

   High-altitude gaseous attenuation (approx vs. exact) and ITU-R P.618-13 vs. P.618-14.
