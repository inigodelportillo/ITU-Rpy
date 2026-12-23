2D parameter sweep (elevation & unavailability)
===============================================

Shows the recommended pattern for sweeping over both elevation angle (``el``) and unavailability (``p``) simultaneously by vectorizing ``el`` inside a loop over ``p``.

.. literalinclude:: ../../examples/vectorized_2d_sweep.py
   :language: python

.. figure:: ../images/vectorized_2d_sweep.png
   :align: center
   :figclass: align-center
   :alt: 2D atmospheric attenuation sweep

   Total atmospheric attenuation contour across elevation angle and unavailability.
