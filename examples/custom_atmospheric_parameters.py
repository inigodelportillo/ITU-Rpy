# -*- coding: utf-8 -*-
"""
This example shows how to override ITU-Rpy's built-in digital maps with custom
local meteorological / radiosonde parameters, compare gaseous attenuation modes
(`approx` vs. `exact`) at high-altitude stations, and switch ITU-R model
versions.

Specifically, it demonstrates:
  1. Using default ITU-R digital maps vs. passing local `hs`, `T`, `P`, `rho`,
     and `R001` to `itur.atmospheric_attenuation_slant_path`.
  2. Comparing `mode='approx'` (ITU-R P.676 Annex 2) vs. `mode='exact'`
     (ITU-R P.676 Section 1 line-by-line integration) for a high-altitude
     optical/RF ground station (e.g., Mauna Kea, hs = 4.2 km).
  3. Switching ITU-R recommendation versions (e.g., P.618-13 vs. P.618-14)
     to inspect differences across revisions.
"""
import itur
import itur.models.itu618 as itu618
import itur.models.itu676 as itu676
import itur.models.itu835 as itu835
import numpy as np
import matplotlib.pyplot as plt

# 1. Override ITU-R digital maps with local measurements (e.g., Denver, CO)
lat, lon = 39.7392, -104.9903
f = 28.0 * itur.u.GHz
el = 40.0 * itur.u.deg
p = 0.1
D = 1.2 * itur.u.m

# Default: all atmospheric parameters estimated from ITU-R digital maps
A_default = itur.atmospheric_attenuation_slant_path(lat, lon, f, el, p, D)

# Custom local measurements: station altitude, temperature, pressure, water vapour, R001
hs_local = 1.609 * itur.u.km
T_local = 20.0 * itur.u.deg_C
P_local = 835.0 * itur.u.hPa
rho_local = 5.0 * itur.u.g / itur.u.m ** 3
R001_local = 35.0 * itur.u.mm / itur.u.hr

A_custom = itur.atmospheric_attenuation_slant_path(
    lat, lon, f, el, p, D,
    hs=hs_local, T=T_local, P=P_local, rho=rho_local, R001=R001_local
)

print(f"Denver (28 GHz, p=0.1%): default maps = {A_default:.2f}, local data = {A_custom:.2f}")

# 2. High-altitude station: compare gaseous attenuation approx vs. exact
hs_high = 4.2 * itur.u.km  # e.g., Mauna Kea
P_high = itu835.standard_pressure(hs_high)
T_high = itu835.standard_temperature(hs_high)
rho_high = itu835.standard_water_vapour_density(hs_high)

fs = np.linspace(10, 100, 91)
Ag_approx = itu676.gaseous_attenuation_slant_path(
    fs, el, rho_high, P_high, T_high, h=hs_high, mode="approx"
)
Ag_exact = itu676.gaseous_attenuation_slant_path(
    fs, el, rho_high, P_high, T_high, h=hs_high, mode="exact"
)

# 3. Compare ITU-R P.618-13 vs. P.618-14 total attenuation vs. unavailability
p_vec = np.logspace(-2, 1.5, 40)
itu618.change_version(13)
A_v13 = itur.atmospheric_attenuation_slant_path(lat, lon, f, el, p_vec, D)
itu618.change_version(14)
A_v14 = itur.atmospheric_attenuation_slant_path(lat, lon, f, el, p_vec, D)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))

ax1.semilogy(fs, Ag_approx.value, "--", label="P.676 approx (Annex 2)")
ax1.semilogy(fs, Ag_exact.value, "-", label="P.676 exact (Section 1)")
ax1.set_xlabel("Frequency [GHz]")
ax1.set_ylabel("Gaseous attenuation [dB]")
ax1.set_title("High-Altitude Slant Path (h = 4.2 km, el = 40 deg)")
ax1.grid(True, which="both", linestyle=":")
ax1.legend()

ax2.semilogx(p_vec, A_v13.value, "--", label="ITU-R P.618-13 (1% cap)")
ax2.semilogx(p_vec, A_v14.value, "-", label="ITU-R P.618-14 (5% cap)")
ax2.set_xlabel("Percentage of time exceeded [%]")
ax2.set_ylabel("Total attenuation [dB]")
ax2.set_title("P.618-13 vs. P.618-14 (Denver, 28 GHz)")
ax2.grid(True, which="both", linestyle=":")
ax2.legend()

plt.tight_layout()
