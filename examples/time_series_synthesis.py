# -*- coding: utf-8 -*-
"""
This example demonstrates how to synthesize realistic atmospheric attenuation
time series using Recommendation ITU-R P.1853 (`itur.models.itu1853`).

The script synthesizes 1-hour (3600 s at 1 Hz) time series of:
  - Gaseous attenuation (oxygen and water vapour)
  - Cloud attenuation
  - Rain attenuation
  - Tropospheric scintillation attenuation
  - Total atmospheric attenuation

for a Ka-band (20 GHz) Earth-space link in Boston, and compares the empirical
complementary cumulative distribution function (CCDF) of the synthesized
time series against the long-term ITU-R P.618 prediction.
"""
import itur
import itur.models.itu1853 as itu1853
import numpy as np
import matplotlib.pyplot as plt

# Fix random seed for reproducibility
itu1853.set_seed(42)

# Ground station (Boston) and GEO satellite (77 W)
lat_GS = 42.3601
lon_GS = -71.0942
el = itur.utils.elevation_angle(35786 * itur.u.km, 0, -77, lat_GS, lon_GS)

# Link parameters
f = 20.0 * itur.u.GHz
D = 1.2 * itur.u.m
p_ref = 1.0  # Reference unavailability (%) for gaseous/cloud/scintillation scaling

# Synthesize 3600 samples at Ts = 1 s (1 hour)
Ns = 3600
Ts = 1.0
t = np.arange(Ns) * Ts

A_g, A_c, A_r, A_s, A_t = itu1853.total_attenuation_synthesis(
    lat_GS, lon_GS, f, el, p_ref, D, Ns=Ns, Ts=Ts, return_contributions=True
)

print(f"Synthesized {Ns} samples (Ts = {Ts} s) at f = {f}, el = {el:.2f}")
print(f"Mean total attenuation: {np.mean(A_t.value):.2f} dB, max: {np.max(A_t.value):.2f} dB")

# Plot the synthesized time series
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 7))

ax1.plot(t / 60.0, A_t.value, color="black", linewidth=1.0, label="Total")
ax1.plot(t / 60.0, A_r.value, alpha=0.8, label="Rain")
ax1.plot(t / 60.0, A_c.value, alpha=0.8, label="Cloud")
ax1.plot(t / 60.0, A_g.value, alpha=0.8, label="Gaseous")
ax1.plot(t / 60.0, A_s.value, alpha=0.6, label="Scintillation")
ax1.set_xlabel("Time [minutes]")
ax1.set_ylabel("Attenuation [dB]")
ax1.set_title("ITU-R P.1853 Synthesized Attenuation Time Series (Boston, 20 GHz)")
ax1.grid(True, linestyle=":")
ax1.legend(ncol=5, loc="upper right")

# Compare empirical CCDF from the 1-hour sample against ITU-R P.618 long-term CCDF
sorted_At = np.sort(A_t.value)[::-1]
p_empirical = 100.0 * np.arange(1, Ns + 1) / Ns
p_p618 = np.logspace(-1.5, 1.5, 40)
A_p618 = itur.atmospheric_attenuation_slant_path(lat_GS, lon_GS, f, el, p_p618, D)

ax2.semilogx(p_empirical, sorted_At, label="Synthesized 1-hour sample CCDF")
ax2.semilogx(p_p618, A_p618.value, "r--", linewidth=2, label="ITU-R P.618 long-term CCDF")
ax2.set_xlabel("Percentage of time attenuation is exceeded [%]")
ax2.set_ylabel("Total attenuation [dB]")
ax2.set_xlim(0.05, 100)
ax2.grid(True, which="both", linestyle=":")
ax2.legend()

plt.tight_layout()
