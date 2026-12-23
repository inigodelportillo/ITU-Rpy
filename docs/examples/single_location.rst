Single location atmospheric parameters
======================================

Computes atmospheric, rain, cloud, and slant-path attenuation parameters exceeded for 0.1 % of an average year for a single ground station in Boston (42.3601 N, 71.0942 W) at 22.5 GHz and 60 deg elevation.

.. literalinclude:: ../../examples/single_location.py
   :language: python

Running the script prints:

.. code-block:: text

   The ITU recommendations predict the following values for the point located at coordinates (42.3601, -71.0942)
     - Height above sea level                      [ITU-R P.1511]  12.3 m
     - Surface mean temperature                    [ITU-R P.1510]  10.1 deg_C
     - Surface pressure                            [ITU-R P.835]   1011.4 hPa
     - Standard surface temperature                [ITU-R P.835]   21.8 deg_C
     - Standard water vapour density               [ITU-R P.835]   14.3 g / m3
     - Water vapour density (p=0.1%)               [ITU-R P.836]   19.7 g / m3
     - Total water vapour content (p=0.1%)         [ITU-R P.836]   52.5 kg / m2
     - Rain attenuation probability                [ITU-R P.618]   12.7 %
     - Rain percentage probability                 [ITU-R P.837]   10.4 %
     - Rainfall rate exceeded for p=0.1%           [ITU-R P.837]   12.2 mm / h
     - 0 degree C isotherm height                  [ITU-R P.839]   3.2 km
     - Rain height                                 [ITU-R P.839]   3.6 km
     - Columnar content of reduced liquid (p=0.1%) [ITU-R P.840]   1.2 kg / m2
     - Zenith water vapour attenuation (p=0.1%)    [ITU-R P.676]   1.7 dB


   Attenuation values exceeded for p=0.1% of the average year for a link with el=60 deg, f=22.5 GHz,
   D=1.0 m and receiver ground station located at coordinates (42.3601, -71.0942)
     - Rain attenuation                            [ITU-R P.618]   7.1 dB
     - Gaseous attenuation                         [ITU-R P.676]   1.6 dB
     - Cloud attenuation                           [ITU-R P.840]   0.6 dB
     - Scintillation attenuation                   [ITU-R P.618]   0.3 dB
     - Total atmospheric attenuation               [ITU-R P.618]   8.9 dB
