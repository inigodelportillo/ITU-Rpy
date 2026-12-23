# -*- coding: utf-8 -*-
"""
This example shows how to compute atmospheric attenuation along a Low Earth
Orbit (LEO) satellite pass over a ground station.

A LEO satellite at 1200 km orbital altitude passes directly over a ground
station in Madrid (40.4168 N, -3.7038 E). The example computes:
  1. The elevation angle along the pass using `itur.utils.elevation_angle`.
  2. The slant range (distance) between the ground station and the satellite.
  3. The ground station topographic altitude (ITU-R P.1511).
  4. The rain, gaseous, cloud, scintillation, and total atmospheric attenuation
     exceeded for 0.1 % of the average year at Ka-band (20 GHz) along the pass.

Note: `itur` requires elevation angles >= 5 degrees for the ITU-R P.618 / P.676
approximated slant-path models. Here we filter the pass to elevation angles
above 5 degrees.
"""
import itur
import numpy as np
import matplotlib.pyplot as plt

# Ground station coordinates (Madrid)
lat_GS = 40.4168
lon_GS = -3.7038
hs = itur.topographic_altitude(lat_GS, lon_GS)

# Satellite orbital parameters (LEO-1200 overhead pass along the meridian)
h_sat = 1200 * itur.u.km
n_points = 101
# Ground-track latitudes sweeping across the ground station latitude
lat_sat = np.linspace(lat_GS - 25.0, lat_GS + 25.0, n_points)
lon_sat = np.full(n_points, lon_GS)

# Compute elevation angle from the ground station to the satellite
el = itur.utils.elevation_angle(h_sat, lat_sat, lon_sat, lat_GS, lon_GS)

# Filter to visible pass above 5 degrees minimum elevation
mask = el >= 5.0
lat_sat = lat_sat[mask]
el = el[mask]

# Compute approximate slant range d using Earth radius R_E = 6371 km
R_E = 6371.0
el_rad = np.deg2rad(el)
h_km = h_sat.to(itur.u.km).value
slant_range_km = (
    np.sqrt((R_E * np.sin(el_rad)) ** 2 + 2 * R_E * h_km + h_km ** 2)
    - R_E * np.sin(el_rad)
)

# Link parameters (Ka-band downlink)
f = 20.0 * itur.u.GHz
D = 1.0 * itur.u.m
p = 0.1  # Exceeded for 0.1 % of an average year

# Compute atmospheric attenuation along the visible pass (vectorized over el)
lat_vec = np.full_like(el, lat_GS)
lon_vec = np.full_like(el, lon_GS)
A_g, A_c, A_r, A_s, A_t = itur.atmospheric_attenuation_slant_path(
    lat_vec, lon_vec, f, el, p, D, hs=hs, return_contributions=True
)

print(f"Ground station: Madrid ({lat_GS} N, {lon_GS} E), altitude = {hs:.3f}")
print(f"Max elevation: {el.max():.2f} deg, min slant range: {slant_range_km.min():.1f} km")
print(f"Total attenuation at zenith: {A_t.value.min():.2f} dB; at 5 deg: {A_t.value.max():.2f} dB")

# Plot elevation angle and atmospheric attenuation along the pass
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 7), sharex=True)

pass_progress = np.linspace(-1, 1, len(el))
ax1.plot(pass_progress, el, color="tab:blue", linewidth=2, label="Elevation angle")
ax1.set_ylabel("Elevation angle [deg]")
ax1.set_title("LEO-1200 Satellite Pass over Madrid (f = 20 GHz, p = 0.1 %)")
ax1.grid(True, linestyle=":")
ax1_r = ax1.twinx()
ax1_r.plot(pass_progress, slant_range_km, color="tab:orange", linestyle="--", label="Slant range")
ax1_r.set_ylabel("Slant range [km]")

ax2.plot(pass_progress, A_g.value, label="Gaseous")
ax2.plot(pass_progress, A_c.value, label="Cloud")
ax2.plot(pass_progress, A_r.value, label="Rain")
ax2.plot(pass_progress, A_s.value, label="Scintillation")
ax2.plot(pass_progress, A_t.value, color="black", linewidth=2, label="Total")
ax2.set_xlabel("Normalized pass position (0 = closest approach)")
ax2.set_ylabel("Attenuation [dB]")
ax2.grid(True, linestyle=":")
ax2.legend(loc="upper center", ncol=3)

plt.tight_layout()
