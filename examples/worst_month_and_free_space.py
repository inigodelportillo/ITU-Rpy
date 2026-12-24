"""
This example demonstrates annual-to-worst-month statistics conversion using
Recommendation ITU-R P.841-7 (`itur.models.itu841`) and free-space propagation
calculations using Recommendation ITU-R P.525-5 (`itur.models.itu525`).

It illustrates:
  1. Converting annual exceedance probability to worst-month exceedance
     probability (`annual_to_worst_month`, `get_parameters`) across multiple
     ITU-R P.841 Table 1 climatic regions, and applying it to a Ka-band
     slant-path attenuation curve in Madrid.
  2. Free-space basic transmission loss (`free_space_basic_transmission_loss`),
     received isotropic power (`free_space_received_power`), and power flux
     density (`free_space_power_flux_density`) across LEO, MEO, and GEO orbits.
"""

import matplotlib.pyplot as plt
import numpy as np

import itur
from itur.models import itu525, itu841

# 1. Annual-to-worst-month conversion across ITU-R P.841-7 Table 1 regions
p_annual = np.logspace(-3, 0.5, 80)  # 0.001% to ~3.16%
regions = [
    ("Global (rain slant)", "global", "rain_slant"),
    ("NW Europe (rain slant)", "europe_north_west", "rain_slant"),
    ("Mediterranean (rain slant)", "europe_mediterranean", "rain_slant"),
    ("Dry / desert (rain rate)", "dry_temperate_polar_desert", "rain_rate"),
]
pw_curves = {}
for label, region, effect in regions:
    Q1, beta = itu841.get_parameters(region=region, effect=effect)
    pw_curves[label] = itu841.annual_to_worst_month(p_annual, Q_1=Q1, beta=beta)

# Apply to a 20 GHz GEO slant path in Madrid: compare annual vs worst-month attenuation
lat, lon = 40.4168, -3.7038
el = 38.0 * itur.u.deg
f_ka = 20.0 * itur.u.GHz
D = 1.2 * itur.u.m
p_target_wm = np.logspace(-2.0, 0.7, 35)  # Desired worst-month exceedance (%)
p_equiv_annual = itu841.worst_month_to_annual(p_target_wm)  # Equivalent annual p (%)

A_annual = itur.atmospheric_attenuation_slant_path(lat, lon, f_ka, el, p_target_wm, D)
A_worst_month = itur.atmospheric_attenuation_slant_path(lat, lon, f_ka, el, p_equiv_annual.value, D)
A_01_ann = itur.atmospheric_attenuation_slant_path(lat, lon, f_ka, el, 0.1, D)
A_01_wm = itur.atmospheric_attenuation_slant_path(lat, lon, f_ka, el, itu841.worst_month_to_annual(0.1).value, D)
print(f"Madrid 20 GHz slant path (p=0.1%): annual = {A_01_ann.value:.2f} dB, worst-month = {A_01_wm.value:.2f} dB")

# 2. Free-space propagation across LEO, MEO, and GEO slant ranges (ITU-R P.525-5)
freqs = np.logspace(0, 2, 120) * itur.u.GHz  # 1 to 100 GHz
orbits = [
    ("LEO (550 km)", 550.0 * itur.u.km),
    ("MEO (8,000 km)", 8000.0 * itur.u.km),
    ("GEO (35,786 km)", 35786.0 * itur.u.km),
]
eirp = 10.0 ** (55.0 / 10.0) * itur.u.W  # 55 dBW isotropic radiated power
for label, dist in orbits:
    fspl_20 = itu525.free_space_basic_transmission_loss(20.0 * itur.u.GHz, dist)
    p_rx = itu525.free_space_received_power(eirp, 20.0 * itur.u.GHz, dist)
    pfd = itu525.free_space_power_flux_density(eirp, dist)
    p_rx_dbw = 10.0 * np.log10(p_rx.to(itur.u.W).value)
    pfd_dbw = 10.0 * np.log10(pfd.to(itur.u.W / itur.u.m**2).value)
    print(
        f"{label:15s} @ 20 GHz: FSPL = {fspl_20.value:6.2f} dB, P_rx(iso) = {p_rx_dbw:7.2f} dBW, PFD = {pfd_dbw:7.2f} dBW/m^2"
    )

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.5, 4.4))

for label, pw in pw_curves.items():
    ax1.loglog(p_annual, pw.value, linewidth=2, label=label)
ax1.loglog(p_annual, p_annual, "k:", alpha=0.5, label="$p_w = p$")
ax1.set_xlabel("Annual exceedance $p$ [%]")
ax1.set_ylabel("Worst-month exceedance $p_w$ [%]")
ax1.set_title("Worst-Month Conversion (ITU-R P.841-7)")
ax1.grid(True, which="both", linestyle=":")
ax1.legend(fontsize=8)

ax2.semilogx(p_target_wm, A_annual.value, linewidth=2, label="Average year")
ax2.semilogx(p_target_wm, A_worst_month.value, linewidth=2, linestyle="--", label="Worst month (global)")
ax2.set_xlabel("Time percentage exceeded [%]")
ax2.set_ylabel("Total atmospheric attenuation [dB]")
ax2.set_title("Annual vs. Worst-Month (Madrid, 20 GHz)")
ax2.grid(True, which="both", linestyle=":")
ax2.legend(fontsize=8.5)

for label, dist in orbits:
    fspl = itu525.free_space_basic_transmission_loss(freqs, dist)
    ax3.semilogx(freqs.value, fspl.value, linewidth=2, label=label)
ax3.set_xlabel("Frequency [GHz]")
ax3.set_ylabel("Free-space path loss $L_{bf}$ [dB]")
ax3.set_title("Free-Space Path Loss (ITU-R P.525-5)")
ax3.grid(True, which="both", linestyle=":")
ax3.legend(fontsize=8.5)

plt.tight_layout()
