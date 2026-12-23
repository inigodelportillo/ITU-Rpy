Satellite downlink budget (Ku, Ka, and Q bands)
===============================================

Combines free-space path loss, total atmospheric attenuation, and atmospheric sky noise temperature to compute downlink ``C/N0`` vs. unavailability.

.. literalinclude:: ../../examples/satellite_link_budget.py
   :language: python

.. figure:: ../images/satellite_link_budget.png
   :align: center
   :figclass: align-center
   :alt: Satellite downlink budget

   Atmospheric attenuation and resulting downlink C/N0 across Ku, Ka, and Q bands.
