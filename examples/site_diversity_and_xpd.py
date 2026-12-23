# -*- coding: utf-8 -*-
"""
This example demonstrates advanced satellite link reliability calculations
using ITU-R P.618 and ITU-R P.678:
  1. Site diversity rain outage probability (`site_diversity_rain_outage_probability`)
     for two geographically separated ground stations, showing the joint outage
     reduction compared to a single ground station.
  2. Rain-induced Cross-Polarization Discrimination (XPD) statistics
     (`rain_cross_polarization_discrimination`).
  3. Inter-annual variability and risk of exceedance (`risk_of_exceedance`) from
     Recommendation ITU-R P.678.
"""
import itur
import itur.models.itu618 as itu618
import itur.models.itu678 as itu678
import numpy as np
import matplotlib.pyplot as plt

# Two ground stations separated by ~25 km (e.g., primary and backup gateway)
lat1, lon1 = 42.3601, -71.0942  # Boston
lat2, lon2 = 42.5500, -71.2500  # ~25 km NW of Boston

# GEO satellite at 77 W
lat_sat, lon_sat, h_sat = 0, -77, 35786 * itur.u.km
el1 = itur.utils.elevation_angle(h_sat, lat_sat, lon_sat, lat1, lon1)
el2 = itur.utils.elevation_angle(h_sat, lat_sat, lon_sat, lat2, lon2)

# Frequency must be < 20 GHz for ITU-R P.618 site diversity model
f = 14.0 * itur.u.GHz
tau = 45  # circular polarization

# 1. Compare single-site vs. two-site diversity outage probability vs. fade margin
margins_db = np.linspace(1.0, 15.0, 15)
p_single = np.logspace(-2.5, 0.5, 50)
A_single = itu618.rain_attenuation(lat1, lon1, f, el1, p=p_single, tau=tau)
# Interpolate single-site outage probability at each margin
P_out_single = np.interp(margins_db, A_single.value[::-1], p_single[::-1])

P_out_joint = np.array([
    itu618.site_diversity_rain_outage_probability(
        lat1, lon1, a, el1, lat2, lon2, a, el2, f, tau=tau
    ).value
    for a in margins_db
])

# 2. Rain Cross-Polarization Discrimination (XPD) vs. unavailability (0.001% to 5%)
p_vec = np.logspace(-2.5, np.log10(5.0), 40)
Ap = itu618.rain_attenuation(lat1, lon1, f, el1, p=p_vec, tau=tau)
xpd = itu618.rain_cross_polarization_discrimination(Ap, f, el1, p_vec, tau=tau)

# 3. Inter-annual risk of exceedance (ITU-R P.678):
# Note: P.678 uses probability fractions (0.001 = 0.1% exceedance).
# Given long-term p = 0.001 (0.1%), what is the risk that a single year exceeds pr?
p_lt = 0.001
pr_vals = np.linspace(0.0002, 0.0025, 50)
risk = itu678.risk_of_exceedance(p_lt, pr_vals, lat1, lon1)

fig = plt.figure(figsize=(10, 7.8))
gs = fig.add_gridspec(2, 2)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[1, :])

ax1.semilogy(margins_db, P_out_single, "o-", label="Single site")
ax1.semilogy(margins_db, P_out_joint, "s-", label="2-site diversity (~25 km)")
ax1.set_xlabel("Rain fade margin [dB]")
ax1.set_ylabel("Outage probability [%]")
ax1.set_title("Site Diversity Gain (14 GHz)")
ax1.grid(True, which="both", linestyle=":")
ax1.legend()

ax2.semilogx(p_vec, xpd.value, color="tab:green", linewidth=2)
ax2.set_xlabel("Percentage of time exceeded [%]")
ax2.set_ylabel("XPD [dB]")
ax2.set_title("Rain Cross-Polarization Discrimination")
ax2.grid(True, which="both", linestyle=":")

ax3.plot(pr_vals * 100.0, risk.value, color="tab:purple", linewidth=2)
ax3.axvline(p_lt * 100.0, color="gray", linestyle="--", label=f"Long-term p = {p_lt * 100:.1f} % (50% risk)")
ax3.set_xlabel("Single-year exceedance threshold pr [%]")
ax3.set_ylabel("Risk of exceedance [%]")
ax3.set_title("ITU-R P.678 Inter-Annual Risk")
ax3.grid(True, linestyle=":")
ax3.legend()

plt.tight_layout()
