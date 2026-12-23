# -*- coding: utf-8 -*-
"""
This example demonstrates Recommendation ITU-R P.453 (`itur.models.itu453`)
for computing and mapping tropospheric radio refractivity parameters:
  1. Wet term of radio refractivity exceeded for 50 % of the year
     (`map_wet_term_radio_refractivity`).
  2. Refractivity gradient in the lowest 65 m of the atmosphere (`DN65`)
     exceeded for 1 % of the year (relevant to ducting and multipath).
  3. Surface radio refractive index `n` from dry pressure, water vapour
     pressure, and temperature (`radio_refractive_index`).
"""
import itur
import itur.models.itu453 as itu453
import matplotlib.pyplot as plt

# Generate a global 2-degree lat/lon grid
lat, lon = itur.utils.regular_lat_lon_grid(resolution_lat=2.0, resolution_lon=2.0)

# 1. Wet term of radio refractivity (N_wet) at p = 50 %
N_wet = itu453.map_wet_term_radio_refractivity(lat, lon, p=50)

# 2. Refractivity gradient in lowest 65 m (DN65) exceeded for p = 1 %
dn65 = itu453.DN65(lat, lon, p=1)

# 3. Point calculation of refractive index n at standard sea-level conditions
Pd = 1000.0 * itur.u.hPa
e = 13.0 * itur.u.hPa
T = 15.0 * itur.u.deg_C
n_ref = itu453.radio_refractive_index(Pd, e, T)
print(f"Standard surface refractive index: n = {n_ref:.6f} (N = {(n_ref - 1) * 1e6:.1f} N-units)")

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 8.6))

im1 = ax1.pcolormesh(lon, lat, N_wet.value, shading="auto", cmap="YlGnBu")
fig.colorbar(im1, ax=ax1, label="N_wet [N-units]", fraction=0.025, pad=0.02)
ax1.set_aspect("equal")
ax1.set_title("Wet Term of Radio Refractivity (p = 50 %)")
ax1.set_xlabel("Longitude [deg]")
ax1.set_ylabel("Latitude [deg]")

im2 = ax2.pcolormesh(lon, lat, dn65.value, shading="auto", cmap="RdBu_r")
fig.colorbar(im2, ax=ax2, label="dN/dh [N-units/km]", fraction=0.025, pad=0.02)
ax2.set_aspect("equal")
ax2.set_title("Refractivity Gradient in Lowest 65 m (p = 1 %)")
ax2.set_xlabel("Longitude [deg]")
ax2.set_ylabel("Latitude [deg]")

plt.tight_layout()
