# -*- coding: utf-8 -*-
"""
This example demonstrates Recommendation ITU-R P.838 (`itur.models.itu838`)
for computing specific attenuation due to rain (dB/km):
  1. Specific rain attenuation vs. frequency (1 to 1000 GHz) for rain rates
     from light rain (2.5 mm/h) to monsoon (150 mm/h).
  2. Comparison of horizontal (tau = 0 deg), circular (tau = 45 deg), and
     vertical (tau = 90 deg) polarization at 25 mm/h and 20 deg elevation.
"""
import itur
import itur.models.itu838 as itu838
import numpy as np
import matplotlib.pyplot as plt

fs = np.logspace(0, 3, 200) * itur.u.GHz  # 1 GHz to 1000 GHz
el = 20.0 * itur.u.deg

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))

# 1. Specific attenuation across rain intensities (circular polarization)
rain_rates = [2.5, 12.5, 25.0, 50.0, 100.0, 150.0]
for R in rain_rates:
    gamma_r = itu838.rain_specific_attenuation(
        R * itur.u.mm / itur.u.hr, fs, el, tau=45.0
    )
    ax1.loglog(fs.value, gamma_r.value, label=f"R = {R:g} mm/h")

ax1.set_xlabel("Frequency [GHz]")
ax1.set_ylabel("Specific attenuation [dB/km]")
ax1.set_title("ITU-R P.838 Rain Specific Attenuation (Circular Pol.)")
ax1.set_xlim(1, 1000)
ax1.grid(True, which="both", linestyle=":")
ax1.legend()

# 2. Polarization tilt angle comparison at R = 25 mm/h (1 - 100 GHz)
fs_sub = np.linspace(1, 100, 150) * itur.u.GHz
R_heavy = 25.0 * itur.u.mm / itur.u.hr
for tau, name in [(0.0, "Horizontal (tau=0 deg)"),
                  (45.0, "Circular (tau=45 deg)"),
                  (90.0, "Vertical (tau=90 deg)")]:
    gamma_pol = itu838.rain_specific_attenuation(R_heavy, fs_sub, el, tau=tau)
    ax2.plot(fs_sub.value, gamma_pol.value, label=name)

ax2.set_xlabel("Frequency [GHz]")
ax2.set_ylabel("Specific attenuation [dB/km]")
ax2.set_title("Polarization Dependence (R = 25 mm/h, el = 20 deg)")
ax2.grid(True, linestyle=":")
ax2.legend()

plt.tight_layout()
