# -*- coding: utf-8 -*-
"""
This example demonstrates gaseous attenuation on inclined paths between two
altitudes (within 0 to 10 km above mean sea level) using Recommendation
ITU-R P.676 (`itur.models.itu676.gaseous_attenuation_inclined_path`).

It compares three airborne/elevated link geometries across 1-100 GHz at
30 deg elevation:
  1. Sea-level ground station to mountain relay (0 km to 2 km)
  2. Sea-level ground station to medium-altitude UAV (0 km to 5 km)
  3. Sea-level ground station to commercial aircraft (0 km to 10 km)
"""
import itur
import itur.models.itu676 as itu676
import numpy as np
import matplotlib.pyplot as plt

# Standard atmospheric surface parameters
rho = 7.5 * itur.u.g / itur.u.m ** 3
P = 1013.25 * itur.u.hPa
T = 15.0 * itur.u.deg_C
el = 30.0 * itur.u.deg
fs = np.linspace(1.0, 100.0, 200) * itur.u.GHz

# Compute inclined-path gaseous attenuation (valid for h1, h2 <= 10 km)
A_0_2 = itu676.gaseous_attenuation_inclined_path(
    fs, el, rho, P, T, h1=0.0 * itur.u.km, h2=2.0 * itur.u.km, mode="approx"
)
A_0_5 = itu676.gaseous_attenuation_inclined_path(
    fs, el, rho, P, T, h1=0.0 * itur.u.km, h2=5.0 * itur.u.km, mode="approx"
)
A_0_10 = itu676.gaseous_attenuation_inclined_path(
    fs, el, rho, P, T, h1=0.0 * itur.u.km, h2=10.0 * itur.u.km, mode="approx"
)

print(f"At ~28 GHz (el=30 deg): 0-2 km = {A_0_2[54]:.2f}, "
      f"0-5 km = {A_0_5[54]:.2f}, 0-10 km = {A_0_10[54]:.2f}")

fig, ax = plt.subplots(figsize=(9, 5))
ax.semilogy(fs.value, A_0_2.value, label="Ground to Mountain Relay (0 - 2 km)")
ax.semilogy(fs.value, A_0_5.value, "--", label="Ground to UAV (0 - 5 km)")
ax.semilogy(fs.value, A_0_10.value, label="Ground to Aircraft (0 - 10 km)")
ax.set_xlabel("Frequency [GHz]")
ax.set_ylabel("Gaseous attenuation [dB]")
ax.set_title("ITU-R P.676 Inclined-Path Gaseous Attenuation (el = 30 deg)")
ax.set_xlim(1, 100)
ax.grid(True, which="both", linestyle=":")
ax.legend()

plt.tight_layout()
