# -*- coding: utf-8 -*-
"""
This example demonstrates Recommendations ITU-R P.839 (`itur.models.itu839`)
and ITU-R P.840 (`itur.models.itu840`):
  1. Global map of mean annual rain height `h_R` (ITU-R P.839).
  2. Global map of total columnar content of reduced liquid water `L_red`
     exceeded for 1 % of the year (ITU-R P.840).
  3. Cloud attenuation vs. unavailability at Q/V-band (40 GHz and 50 GHz) in
     London using both standard `cloud_attenuation` and
     `cloud_attenuation_lognormal`.
"""
import itur
import itur.models.itu839 as itu839
import itur.models.itu840 as itu840
import numpy as np
import matplotlib.pyplot as plt

# Global 2-degree grid
lat, lon = itur.utils.regular_lat_lon_grid(resolution_lat=2.0, resolution_lon=2.0)

# 1. Rain height (ITU-R P.839) and reduced liquid water content (ITU-R P.840)
h_R = itu839.rain_height(lat, lon)
L_red = itu840.columnar_content_reduced_liquid(lat, lon, p=1.0)

# 2. Q/V-band cloud attenuation vs. unavailability in London
lat_lon, lon_lon = 51.5074, -0.1278
el = 30.0 * itur.u.deg
p_vals = np.logspace(-1, 1.8, 40)  # 0.1 % to ~63 %

Ac_40 = itu840.cloud_attenuation(lat_lon, lon_lon, el, 40.0 * itur.u.GHz, p_vals)
Ac_50 = itu840.cloud_attenuation(lat_lon, lon_lon, el, 50.0 * itur.u.GHz, p_vals)
Ac_50_ln = itu840.cloud_attenuation_lognormal(lat_lon, lon_lon, el, 50.0 * itur.u.GHz, p_vals)

fig, (ax1, ax2, ax3) = plt.subplots(
    3, 1, figsize=(9, 12.2), gridspec_kw={"height_ratios": [1, 1, 0.9]}
)

im1 = ax1.pcolormesh(lon, lat, h_R.value, shading="auto", cmap="plasma")
fig.colorbar(im1, ax=ax1, label="Rain height [km]", fraction=0.025, pad=0.02)
ax1.set_aspect("equal")
ax1.set_title("Mean Annual Rain Height (ITU-R P.839)")
ax1.set_xlabel("Longitude [deg]")
ax1.set_ylabel("Latitude [deg]")

im2 = ax2.pcolormesh(lon, lat, L_red.value, shading="auto", cmap="Blues")
fig.colorbar(im2, ax=ax2, label="L_red [kg/m^2]", fraction=0.025, pad=0.02)
ax2.set_aspect("equal")
ax2.set_title("Reduced Cloud Liquid Water (p = 1 %)")
ax2.set_xlabel("Longitude [deg]")
ax2.set_ylabel("Latitude [deg]")

ax3.semilogx(p_vals, Ac_40.value, label="40 GHz (map)")
ax3.semilogx(p_vals, Ac_50.value, label="50 GHz (map)")
ax3.semilogx(p_vals, Ac_50_ln.value, "--", label="50 GHz (lognormal)")
ax3.set_xlabel("Unavailability p [%]")
ax3.set_ylabel("Cloud attenuation [dB]")
ax3.set_title("Q/V-Band Cloud Attenuation (London, el = 30 deg)")
ax3.grid(True, which="both", linestyle=":")
ax3.legend()

plt.tight_layout()
