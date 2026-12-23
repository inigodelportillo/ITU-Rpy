# -*- coding: utf-8 -*-
"""
This example demonstrates Recommendation ITU-R P.1511 (`itur.models.itu1511`)
for terrain and geoid modeling over South America and the Andes:
  1. Topographic altitude above mean sea level (`topographic_altitude`).
  2. WGS84 geoid undulation (`wgs84_geoid_undulation`).
  3. Effect of terrain altitude on Ka-band (20 GHz) gaseous attenuation along
     an East-West transect across the Andes at 20 deg S latitude.
"""
import itur
import itur.models.itu1511 as itu1511
import itur.models.itu676 as itu676
import itur.models.itu835 as itu835
import numpy as np
import matplotlib.pyplot as plt

# Regional grid over South America (0.5 deg resolution)
lat, lon = itur.utils.regular_lat_lon_grid(
    lat_min=-55, lat_max=15, lon_min=-85, lon_max=-30,
    resolution_lat=0.5, resolution_lon=0.5
)

hs_map = itu1511.topographic_altitude(lat, lon)
geoid_map = itu1511.wgs84_geoid_undulation(lat, lon)

# East-West transect across the Andes at 20 deg S
lons_tr = np.linspace(-75.0, -55.0, 81)
lats_tr = np.full_like(lons_tr, -20.0)
hs_tr = itu1511.topographic_altitude(lats_tr, lons_tr)

# Compute 20 GHz gaseous attenuation along the transect using station altitude hs_tr
P_tr = itu835.standard_pressure(hs_tr)
T_tr = itu835.standard_temperature(hs_tr)
rho_tr = itu835.standard_water_vapour_density(hs_tr)
Ag_tr = itu676.gaseous_attenuation_slant_path(
    20.0 * itur.u.GHz, 45.0 * itur.u.deg, rho_tr, P_tr, T_tr, h=hs_tr, mode="approx"
)

fig = plt.figure(figsize=(10, 8.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1])
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[1, :])

im1 = ax1.pcolormesh(lon, lat, hs_map.value, shading="auto", cmap="terrain")
fig.colorbar(im1, ax=ax1, label="Altitude [km]")
ax1.set_aspect("equal")
ax1.axhline(-20.0, color="red", linestyle="--", linewidth=1, label="20 S transect")
ax1.set_title("Topographic Altitude (ITU-R P.1511)")
ax1.set_xlabel("Longitude [deg]")
ax1.set_ylabel("Latitude [deg]")
ax1.legend(loc="lower right")

im2 = ax2.pcolormesh(lon, lat, geoid_map.value, shading="auto", cmap="coolwarm")
fig.colorbar(im2, ax=ax2, label="Geoid undulation [km]")
ax2.set_aspect("equal")
ax2.set_title("WGS84 Geoid Undulation (ITU-R P.1511)")
ax2.set_xlabel("Longitude [deg]")
ax2.set_ylabel("Latitude [deg]")

ax3.plot(lons_tr, hs_tr.value, color="tab:brown", label="Altitude [km]")
ax3.set_xlabel("Longitude [deg]")
ax3.set_ylabel("Topographic altitude [km]", color="tab:brown")
ax3.set_title("20 S Andes Transect: Altitude vs. Gas Atten.")
ax3.grid(True, linestyle=":")
ax3_r = ax3.twinx()
ax3_r.plot(lons_tr, Ag_tr.value, color="tab:blue", linestyle="--", label="20 GHz gas atten.")
ax3_r.set_ylabel("Gaseous attenuation [dB]", color="tab:blue")

plt.tight_layout()
