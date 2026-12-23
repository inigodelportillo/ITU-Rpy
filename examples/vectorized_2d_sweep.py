# -*- coding: utf-8 -*-
"""
This example shows the recommended pattern in ITU-Rpy for computing a 2D
parameter sweep over BOTH elevation angle (`el`) and unavailability (`p`).

Because `itur.atmospheric_attenuation_slant_path` only supports vectorizing
`p` when all other inputs are scalars (or requires matching matrix shapes),
the cleanest and most reliable pattern for sweeping `(el, p)` simultaneously
is to vectorize `el` and loop over the scalar values of `p`.

The script computes total atmospheric attenuation at 20 GHz in Boston across
elevation angles from 5 to 90 degrees and unavailabilities from 0.01 % to 10 %,
and renders a 2D contour plot.
"""
import itur
import numpy as np
import matplotlib.pyplot as plt

# Ground station coordinates (Boston)
lat_GS = 42.3601
lon_GS = -71.0942
f = 20.0 * itur.u.GHz
D = 1.2 * itur.u.m

# Precompute station altitude once to avoid repeated map lookups in the loop
hs = itur.topographic_altitude(lat_GS, lon_GS)

# Define 1D axes for elevation angle and unavailability
els = np.linspace(5.0, 90.0, 35)
ps = np.logspace(-2, 1, 25)  # 0.01 % to 10 %

# Broadcast lat, lon, and hs to match `els` shape
lat_vec = np.full_like(els, lat_GS)
lon_vec = np.full_like(els, lon_GS)
hs_vec = np.full_like(els, hs.value) * hs.unit

# Loop over `p` while keeping `el` vectorized
A_grid = np.zeros((len(ps), len(els)))
for i, p in enumerate(ps):
    A_grid[i, :] = itur.atmospheric_attenuation_slant_path(
        lat_vec, lon_vec, f, els, p, D, hs=hs_vec
    ).value

print(f"Computed 2D attenuation grid of shape {A_grid.shape} (p x el)")
print(f"Min attenuation (p=10%, el=90 deg): {A_grid[-1, -1]:.2f} dB")
print(f"Max attenuation (p=0.01%, el=5 deg): {A_grid[0, 0]:.2f} dB")

# Plot 2D contour heatmap
fig, ax = plt.subplots(figsize=(9, 5.5))
EL, P = np.meshgrid(els, ps)
contour = ax.contourf(EL, P, A_grid, levels=20, cmap="viridis")
cbar = fig.colorbar(contour, ax=ax)
cbar.set_label("Total atmospheric attenuation [dB]")

ax.set_yscale("log")
ax.set_xlabel("Elevation angle [deg]")
ax.set_ylabel("Unavailability p [%]")
ax.set_title("Total Atmospheric Attenuation vs. Elevation & Unavailability (Boston, 20 GHz)")
ax.grid(True, which="both", linestyle=":", color="white", alpha=0.4)

plt.tight_layout()
