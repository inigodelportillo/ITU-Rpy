"""
This example demonstrates vegetation attenuation modeling using Recommendation
ITU-R P.833-10 (`itur.models.itu833`).

It illustrates three key ITU-R P.833-10 propagation models:
  1. Terrestrial woodland attenuation vs. foliage depth (`woodland_attenuation`
     and `maximum_woodland_attenuation`) at 2 GHz, 10 GHz, and 28 GHz.
  2. Seasonal slant-path woodland attenuation across the year for Japan cedar
     vs. Austria pine (`slant_woodland_attenuation_site_specific`).
  3. Radiative Energy Transfer (RET) scattered attenuation through single trees
     (`ret_vegetation_parameters` and `ret_scattered_attenuation`) comparing
     in-leaf and out-of-leaf London plane and Korean pine at 11.2 GHz.
"""

import matplotlib.pyplot as plt
import numpy as np

import itur
from itur.models import itu833

# 1. Terrestrial path with one terminal in woodland (Section 2.1, Eq. 1-2)
d_wood = np.linspace(0.0, 120.0, 150) * itur.u.m
freqs_ghz = [2.0, 10.0, 28.0]
gammas = [0.4, 1.2, 2.5]  # Representative specific attenuation (dB/m)

woodland_curves = {}
for f_ghz, gamma in zip(freqs_ghz, gammas, strict=True):
    A_m = itu833.maximum_woodland_attenuation(f_ghz * itur.u.GHz, environment="st_petersburg")
    A_ev = itu833.woodland_attenuation(d_wood, gamma, A_m)
    woodland_curves[f_ghz] = (A_m, A_ev)
    print(f"Woodland f = {f_ghz:4.1f} GHz: A_m = {A_m.value:5.2f} dB, A(50 m) = {A_ev[62].value:5.2f} dB")

# 2. Slant-path seasonal woodland attenuation (Section 2.2.1, Eqs. 3-5)
months = np.arange(1, 13)
f_slant = 20.0 * itur.u.GHz
d_slant = 15.0 * itur.u.m
el_slant = 35.0 * itur.u.deg

A_cedar = np.array(
    [
        itu833.slant_woodland_attenuation_site_specific(
            f_slant, d_slant, el_slant, tree_type="japan_cedar", month=int(m)
        ).value
        for m in months
    ]
)
A_pine = itu833.slant_woodland_attenuation_site_specific(f_slant, d_slant, el_slant, tree_type="austria_pine").value
print(
    f"Slant path (20 GHz, 15 m, 35 deg): Japan cedar {A_cedar.min():.2f}-{A_cedar.max():.2f} dB, Austria pine {A_pine:.2f} dB"
)

# 3. RET scattering attenuation above 1 GHz (Section 3.2.1, Eqs. 12-16)
d_ret = np.linspace(1.0, 35.0, 40) * itur.u.m
bw_3db = 10.0 * itur.u.deg
ret_cases = [
    ("London plane (in leaf)", "london_plane", True),
    ("London plane (out of leaf)", "london_plane", False),
    ("Korean pine (in leaf)", "korean_pine", True),
]
ret_curves = {}
for label, species, in_leaf in ret_cases:
    p = itu833.ret_vegetation_parameters(species, 11.2 * itur.u.GHz, in_leaf=in_leaf)
    L_ret = itu833.ret_scattered_attenuation(
        d_ret,
        alpha=p["alpha"],
        beta=p["beta"],
        albedo=p["albedo"],
        sigma_tau=p["sigma_tau"],
        bw_3db=bw_3db,
    )
    ret_curves[label] = L_ret

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.5, 4.4))

for f_ghz, (A_m, A_ev) in woodland_curves.items():
    ax1.plot(d_wood.value, A_ev.value, linewidth=2, label=f"{f_ghz:.0f} GHz ($A_m$={A_m.value:.1f} dB)")
ax1.set_xlabel("Foliage depth $d$ [m]")
ax1.set_ylabel("Excess attenuation [dB]")
ax1.set_title("Woodland Attenuation (Sec. 2.1)")
ax1.grid(True, linestyle=":")
ax1.legend(fontsize=8.5)

month_labels = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
ax2.plot(months, A_cedar, "o-", linewidth=2, label="Japan cedar (seasonal)")
ax2.axhline(A_pine, color="C1", linestyle="--", linewidth=2, label="Austria pine (constant)")
ax2.set_xticks(months)
ax2.set_xticklabels(month_labels)
ax2.set_xlabel("Month (Northern Hemisphere)")
ax2.set_ylabel("Slant-path attenuation [dB]")
ax2.set_title("Slant-Path Woodland (20 GHz, 35°)")
ax2.grid(True, linestyle=":")
ax2.legend(fontsize=8.5)

for label, L_ret in ret_curves.items():
    ax3.plot(d_ret.value, L_ret.value, linewidth=2, label=label)
ax3.set_xlabel("Foliage depth $d$ [m]")
ax3.set_ylabel("RET attenuation [dB]")
ax3.set_title("RET Single-Tree Scattering (11.2 GHz)")
ax3.grid(True, linestyle=":")
ax3.legend(fontsize=8.5)

plt.tight_layout()
