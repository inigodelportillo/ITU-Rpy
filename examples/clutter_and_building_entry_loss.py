"""
This example demonstrates clutter loss and building entry loss modeling using
Recommendation ITU-R P.2108-2 (`itur.models.itu2108`) and Recommendation
ITU-R P.2109-2 (`itur.models.itu2109`).

It computes:
  1. Terrestrial clutter loss (`clutter_loss_terrestrial`) vs. percentage of
     locations at 3.5 GHz, 10 GHz, and 28 GHz for a 1 km path.
  2. Earth-space clutter loss (`clutter_loss_earth_space`) and line-of-sight
     probability (`los_probability`) vs. elevation angle at 20 GHz across
     low-rise, mid-rise, and high-rise urban environments.
  3. Building entry loss (`building_entry_loss`) vs. frequency from 0.5 GHz to
     100 GHz for traditional and thermally-efficient buildings at 0 deg and
     30 deg elevation (median with 10%-90% spread).
"""

import matplotlib.pyplot as plt
import numpy as np

import itur
from itur.models import itu2108, itu2109

# 1. Terrestrial clutter loss vs. percentage of locations p (%)
p_loc = np.linspace(1.0, 99.0, 120)
d_path = 1.0 * itur.u.km
freqs_terr = [3.5, 10.0, 28.0]
L_ctt = {f: itu2108.clutter_loss_terrestrial(f * itur.u.GHz, d_path, p_loc) for f in freqs_terr}
print(
    "Median terrestrial clutter loss (d=1 km): "
    + ", ".join(f"{f} GHz = {L_ctt[f][len(p_loc) // 2].value:.1f} dB" for f in freqs_terr)
)

# 2. Earth-space clutter loss (50% locations) and LoS probability vs. elevation
el_deg = np.linspace(5.0, 85.0, 100)
f_es = 20.0 * itur.u.GHz
scenarios = ["low-rise", "mid-rise", "high-rise"]
L_ces = {s: itu2108.clutter_loss_earth_space(f_es, el_deg, 50.0, h=1.5, h_m=s) for s in scenarios}
P_los = {s: itu2108.los_probability(el_deg, h=1.5, h_m=s) for s in scenarios}

# 3. Building entry loss vs. frequency (0.5 to 100 GHz)
f_bel = np.logspace(np.log10(0.5), np.log10(100.0), 120) * itur.u.GHz
bel_trad_50 = itu2109.building_entry_loss(f_bel, el=0.0, p=50.0, building_type="traditional")
bel_trad_10 = itu2109.building_entry_loss(f_bel, el=0.0, p=10.0, building_type="traditional")
bel_trad_90 = itu2109.building_entry_loss(f_bel, el=0.0, p=90.0, building_type="traditional")
bel_te_50 = itu2109.building_entry_loss(f_bel, el=0.0, p=50.0, building_type="thermally-efficient")
bel_te_30 = itu2109.building_entry_loss(f_bel, el=30.0, p=50.0, building_type="thermally-efficient")
print(
    f"Building entry loss at 28 GHz (p=50%, el=0 deg): "
    f"traditional = {itu2109.building_entry_loss(28.0, 0.0, 50.0, 'traditional').value:.1f} dB, "
    f"thermally-efficient = {itu2109.building_entry_loss(28.0, 0.0, 50.0, 'thermally-efficient').value:.1f} dB"
)

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.5, 4.4))

for f_ghz, loss in L_ctt.items():
    ax1.plot(p_loc, loss.value, linewidth=2, label=f"{f_ghz:g} GHz")
ax1.set_xlabel("Percentage of locations $p$ [%]")
ax1.set_ylabel("Clutter loss $L_{ctt}$ [dB]")
ax1.set_title("Terrestrial Clutter Loss (P.2108-2, d=1 km)")
ax1.grid(True, linestyle=":")
ax1.legend()

ax2_r = ax2.twinx()
for idx, s in enumerate(scenarios):
    color = f"C{idx}"
    ax2.plot(el_deg, L_ces[s].value, color=color, linewidth=2, label=f"{s} ($L_{{ces}}$)")
    ax2_r.plot(el_deg, P_los[s].value, color=color, linestyle="--", alpha=0.65)
ax2.set_xlabel("Elevation angle [deg]")
ax2.set_ylabel("Median clutter loss $L_{ces}$ [dB]")
ax2_r.set_ylabel("LoS probability [%] (dashed)")
ax2_r.set_ylim(0, 105)
ax2.set_title("Earth-Space Clutter & LoS (P.2108-2, 20 GHz)")
ax2.grid(True, linestyle=":")
ax2.legend(loc="lower right", fontsize=8.5)

ax3.semilogx(f_bel.value, bel_trad_50.value, "C0-", linewidth=2, label="Traditional (0°, p=50%)")
ax3.fill_between(f_bel.value, bel_trad_10.value, bel_trad_90.value, color="C0", alpha=0.18, label="Traditional (10%-90%)")
ax3.semilogx(f_bel.value, bel_te_50.value, "C1-", linewidth=2, label="Thermally-eff. (0°, p=50%)")
ax3.semilogx(f_bel.value, bel_te_30.value, "C1--", linewidth=2, label="Thermally-eff. (30°, p=50%)")
ax3.set_xlabel("Frequency [GHz]")
ax3.set_ylabel("Building entry loss [dB]")
ax3.set_title("Building Entry Loss (ITU-R P.2109-2)")
ax3.grid(True, which="both", linestyle=":")
ax3.legend(fontsize=8)

plt.tight_layout()
