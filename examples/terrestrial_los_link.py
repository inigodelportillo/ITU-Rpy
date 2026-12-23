# -*- coding: utf-8 -*-
"""
This example demonstrates terrestrial Line-of-Sight (LOS) link propagation
modeling using Recommendation ITU-R P.530 (`itur.models.itu530`) and
Recommendation ITU-R P.676 (`gaseous_attenuation_terrestrial_path`).

For a 15 km terrestrial microwave/mmWave link at 18 GHz and 38 GHz, it computes:
  1. First Fresnel zone radius along the path (`fresnel_ellipse_radius`).
  2. Terrestrial gaseous attenuation (`gaseous_attenuation_terrestrial_path`).
  3. Rain attenuation vs. unavailability (`itu530.rain_attenuation`).
  4. Multipath fading exceedance probability vs. fade depth (`itu530.multipath_loss`).
"""
import itur
import itur.models.itu530 as itu530
import itur.models.itu676 as itu676
import numpy as np
import matplotlib.pyplot as plt

# Link endpoints (near Lisbon) and geometry
lat, lon = 38.7223, -9.1393
d_km = 15.0 * itur.u.km  # Total path length (km)
h_e = 50.0 * itur.u.m    # Transmitter antenna height (m)
h_r = 35.0 * itur.u.m    # Receiver antenna height (m)
el = np.rad2deg(np.arctan2((h_r - h_e).to(itur.u.km).value, d_km.value))

# 1. First Fresnel zone radius along the 15 km path at 18 GHz and 38 GHz
d1 = np.linspace(0.5, d_km.value - 0.5, 100)
d2 = d_km.value - d1
F1_18 = itu530.fresnel_ellipse_radius(d1, d2, 18.0)
F1_38 = itu530.fresnel_ellipse_radius(d1, d2, 38.0)

# 2. Terrestrial gaseous attenuation (standard surface conditions)
rho = 7.5 * itur.u.g / itur.u.m ** 3
P = 1013.25 * itur.u.hPa
T = 15.0 * itur.u.deg_C
Ag_18 = itu676.gaseous_attenuation_terrestrial_path(d_km, 18.0, el, rho, P, T)
Ag_38 = itu676.gaseous_attenuation_terrestrial_path(d_km, 38.0, el, rho, P, T)
print(f"Terrestrial gaseous attenuation (15 km): {Ag_18:.2f} at 18 GHz, {Ag_38:.2f} at 38 GHz")

# 3. Rain attenuation vs. unavailability p (%)
p_vals = np.logspace(-3, 0, 50)  # 0.001% to 1%
Ar_18 = np.array([itu530.rain_attenuation(lat, lon, d_km, 18.0, el, p).value for p in p_vals])
Ar_38 = np.array([itu530.rain_attenuation(lat, lon, d_km, 38.0, el, p).value for p in p_vals])

# 4. Multipath fading exceedance probability vs. fade depth A (dB)
fade_depths = np.linspace(5.0, 40.0, 50)
p_mp_18 = itu530.multipath_loss(lat, lon, h_e, h_r, d_km, 18.0, fade_depths)
p_mp_38 = itu530.multipath_loss(lat, lon, h_e, h_r, d_km, 38.0, fade_depths)

fig = plt.figure(figsize=(10, 7.8))
gs = fig.add_gridspec(2, 2)
ax1 = fig.add_subplot(gs[0, :])
ax2 = fig.add_subplot(gs[1, 0])
ax3 = fig.add_subplot(gs[1, 1])

ax1.plot(d1, F1_18.value, label="18 GHz")
ax1.plot(d1, F1_38.value, label="38 GHz")
ax1.set_xlabel("Distance from transmitter [km]")
ax1.set_ylabel("1st Fresnel radius [m]")
ax1.set_title("First Fresnel Zone Radius (15 km path)")
ax1.grid(True, linestyle=":")
ax1.legend()

ax2.semilogx(p_vals, Ar_18, label="18 GHz")
ax2.semilogx(p_vals, Ar_38, label="38 GHz")
ax2.set_xlabel("Percentage of time exceeded [%]")
ax2.set_ylabel("Rain attenuation [dB]")
ax2.set_title("Terrestrial Rain Attenuation (ITU-R P.530)")
ax2.grid(True, which="both", linestyle=":")
ax2.legend()

ax3.semilogy(fade_depths, p_mp_18.value, label="18 GHz")
ax3.semilogy(fade_depths, p_mp_38.value, label="38 GHz")
ax3.set_xlabel("Fade depth A [dB]")
ax3.set_ylabel("Percentage of time exceeded [%]")
ax3.set_title("Multipath Fading Exceedance (ITU-R P.530)")
ax3.grid(True, which="both", linestyle=":")
ax3.legend()

plt.tight_layout()
