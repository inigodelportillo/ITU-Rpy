# -*- coding: utf-8 -*-
"""
This example demonstrates additional terrestrial Line-of-Sight (LOS) link
functions from Recommendation ITU-R P.530 (`itur.models.itu530`):
  1. Knife-edge diffraction loss (`diffraction_loss`) vs. obstacle clearance
     ratio `h / F1` at 18 GHz.
  2. Inverse rain attenuation (`inverse_rain_attenuation`) to find the
     percentage of time a given fade margin `Ap` is exceeded.
  3. Cross-polarization discrimination (XPD) outage probabilities for clear-air
     multipath (`XPD_outage_clear_air`) and precipitation (`XPD_outage_precipitation`).
"""
import itur
import itur.models.itu530 as itu530
import numpy as np
import matplotlib.pyplot as plt

lat, lon = 38.7223, -9.1393  # Lisbon
d_km = 15.0 * itur.u.km
h_e = 50.0 * itur.u.m
h_r = 35.0 * itur.u.m
el = np.rad2deg(np.arctan2((h_r - h_e).to(itur.u.km).value, d_km.value))
f = 18.0 * itur.u.GHz

# 1. Knife-edge diffraction loss vs. obstacle height h relative to LOS ray
d1, d2 = 7.5 * itur.u.km, 7.5 * itur.u.km
F1 = itu530.fresnel_ellipse_radius(d1, d2, f.value)
# h > 0 means clearance below the LOS ray, h < 0 means ray is obstructed
h_vals = np.linspace(-1.5 * F1.value, 1.5 * F1.value, 100) * itur.u.m
L_diff = itu530.diffraction_loss(d1, d2, h_vals, f.value)

# 2. Inverse rain attenuation: exceedance probability p (%) for fade margins Ap
margins = np.linspace(2.0, 25.0, 24)
p_rain_outage = np.array([
    itu530.inverse_rain_attenuation(lat, lon, d_km, f.value, el, Ap).value
    for Ap in margins
])

# 3. XPD outage probability (clear-air vs. precipitation) for C0/I = 20 dB
XPD_g = 35.0  # Clear-air antenna XPD (dB)
C0_I = 20.0   # Co-channel interference threshold (dB)
p_xpd_clear = itu530.XPD_outage_clear_air(lat, lon, h_e, h_r, d_km, f.value, XPD_g, C0_I)
p_xpd_rain = itu530.XPD_outage_precipitation(lat, lon, d_km, f.value, el, C0_I)
print(f"XPD outage (C0/I={C0_I} dB): clear-air = {p_xpd_clear:.4e} %, rain = {p_xpd_rain:.4e} %")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))

ax1.plot(h_vals.value / F1.value, L_diff.value, linewidth=2)
ax1.axvline(0.0, color="gray", linestyle="--", label="LOS grazing (h = 0)")
ax1.axvline(-0.6, color="tab:orange", linestyle=":", label="0.6 F1 clearance")
ax1.set_xlabel("Normalized obstacle clearance h / F1")
ax1.set_ylabel("Diffraction loss [dB]")
ax1.set_title("ITU-R P.530 Knife-Edge Diffraction Loss (18 GHz)")
ax1.grid(True, linestyle=":")
ax1.legend()

ax2.semilogy(margins, p_rain_outage, "o-", label="Rain outage probability")
ax2.axhline(p_xpd_rain.value, color="tab:red", linestyle="--",
            label=f"Rain XPD outage (C0/I={C0_I} dB)")
ax2.axhline(p_xpd_clear.value, color="tab:green", linestyle=":",
            label=f"Clear-air XPD outage (C0/I={C0_I} dB)")
ax2.set_xlabel("Rain fade margin Ap [dB]")
ax2.set_ylabel("Exceedance probability [%]")
ax2.set_title("Terrestrial Outage vs. Fade Margin (15 km, 18 GHz)")
ax2.grid(True, which="both", linestyle=":")
ax2.legend()

plt.tight_layout()
