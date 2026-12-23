# -*- coding: utf-8 -*-
"""
This example builds an end-to-end Earth-space satellite downlink budget
(C/N0 vs. unavailability) across Ku-band (12 GHz), Ka-band (20 GHz), and
Q-band (40 GHz) for a GEO satellite at 77 W serving a ground station in Boston.

It combines:
  1. Free-space path loss (FSPL) from slant range.
  2. Total atmospheric attenuation (`itur.atmospheric_attenuation_slant_path`).
  3. Atmospheric sky noise temperature increase:
     T_sky = T_m * (1 - 10^(-A / 10)), with mean radiating temperature T_m = 275 K.
  4. Resulting carrier-to-noise-density ratio (C/N0) in dB-Hz.
"""
import itur
import numpy as np
import matplotlib.pyplot as plt

# Ground station (Boston) and GEO satellite (77 W)
lat_GS, lon_GS = 42.3601, -71.0942
lat_sat, lon_sat, h_sat = 0.0, -77.0, 35786.0 * itur.u.km
el = itur.utils.elevation_angle(h_sat, lat_sat, lon_sat, lat_GS, lon_GS)

# Approximate GEO slant range (km)
R_E = 6371.0
el_rad = np.deg2rad(el)
h_km = h_sat.to(itur.u.km).value
slant_m = (
    np.sqrt((R_E * np.sin(el_rad)) ** 2 + 2 * R_E * h_km + h_km ** 2)
    - R_E * np.sin(el_rad)
) * 1e3

# Link budget constants
EIRP_dBW = 55.0      # Satellite EIRP [dBW]
D = 1.2 * itur.u.m   # Ground station antenna diameter [m]
eta = 0.6            # Antenna aperture efficiency
T_rx = 150.0         # Receiver noise temperature [K]
T_m = 275.0          # Mean atmospheric radiating temperature [K]
k_B_dBW = -228.6     # Boltzmann constant [dBW / (K Hz)]
c_mps = 2.99792458e8

p_vals = np.logspace(-2, 1.5, 45)  # 0.01 % to ~31.6 %
bands = [(12.0, "Ku-band (12 GHz)"),
         (20.0, "Ka-band (20 GHz)"),
         (40.0, "Q-band (40 GHz)")]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))

for f_ghz, label in bands:
    f_hz = f_ghz * 1e9
    wavelength = c_mps / f_hz
    fspl_dB = 20.0 * np.log10(4.0 * np.pi * slant_m / wavelength)
    G_rx_dBi = 10.0 * np.log10(eta * (np.pi * D.value / wavelength) ** 2)

    A_atm = itur.atmospheric_attenuation_slant_path(
        lat_GS, lon_GS, f_ghz * itur.u.GHz, el, p_vals, D, eta=eta
    ).value

    T_sky = T_m * (1.0 - 10.0 ** (-A_atm / 10.0))
    T_sys_dBK = 10.0 * np.log10(T_rx + T_sky)
    C_N0 = EIRP_dBW - fspl_dB - A_atm + G_rx_dBi - T_sys_dBK - k_B_dBW

    ax1.semilogx(p_vals, A_atm, label=label)
    ax2.semilogx(p_vals, C_N0, label=label)

ax1.set_xlabel("Unavailability p [%]")
ax1.set_ylabel("Atmospheric attenuation [dB]")
ax1.set_title("Total Atmospheric Attenuation (Boston -> GEO 77W)")
ax1.grid(True, which="both", linestyle=":")
ax1.legend()

ax2.set_xlabel("Unavailability p [%]")
ax2.set_ylabel("C/N0 [dB-Hz]")
ax2.set_title("Downlink C/N0 vs. Unavailability (EIRP = 55 dBW, D = 1.2 m)")
ax2.grid(True, which="both", linestyle=":")
ax2.legend()

plt.tight_layout()
