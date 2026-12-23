# -*- coding: utf-8 -*-
"""
This example demonstrates fade dynamics modeling using Recommendation
ITU-R P.1623 (`itur.models.itu1623`):
  1. Cumulative exceedance probability of fade duration P(d > D | a > A).
  2. Number of fades exceeding duration D in a reference period (1 average year).
  3. Conditional fade slope exceedance probability P(|zeta| > z | A).

These metrics are essential for designing Fade Mitigation Techniques (FMT)
such as Adaptive Coding and Modulation (ACM) and uplink power control.
"""
import itur
import itur.models.itu1623 as itu1623
import numpy as np
import matplotlib.pyplot as plt

# Link parameters (within ITU-R P.1623 valid range: 10-50 GHz, 5-60 deg)
f = 20.0 * itur.u.GHz
el = 35.0 * itur.u.deg
T_tot = 365.25 * 24 * 3600  # 1 average year in seconds

# 1. Fade duration statistics for several attenuation thresholds A [dB]
durations = np.logspace(0, 4, 100)  # 1 s to 10,000 s
thresholds = [3, 6, 10, 15]

fig = plt.figure(figsize=(10, 7.8))
gs = fig.add_gridspec(2, 2)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[1, :])

for A in thresholds:
    P_d = itu1623.fade_duration_cummulative_probability(durations, A, el, f)
    N_d = itu1623.fade_duration_number_fades(durations, A, el, f, T_tot)
    ax1.loglog(durations, P_d, label=f"A = {A} dB")
    ax2.loglog(durations, N_d, label=f"A = {A} dB")

ax1.set_xlabel("Fade duration D [s]")
ax1.set_ylabel("P(d > D | a > A)")
ax1.set_title("Fade Duration Exceedance Probability")
ax1.grid(True, which="both", linestyle=":")
ax1.legend()

ax2.set_xlabel("Fade duration D [s]")
ax2.set_ylabel("Number of fades per year")
ax2.set_title("Annual Number of Fades (d > D, a > A)")
ax2.grid(True, which="both", linestyle=":")
ax2.legend()

# 2. Fade slope distribution (valid for 10-30 GHz, 10-50 deg, delta_t in 2-200 s)
z = np.linspace(0.0, 0.5, 100)  # fade slope in dB/s
f_B = 0.02 * itur.u.Hz          # 3-dB cutoff frequency of low-pass filter
delta_t = 2.0 * itur.u.s        # integration time

for A in [3, 6, 10]:
    _, _, P_abs_slope, _ = itu1623.fade_slope(z, A, f_B, delta_t)
    ax3.semilogy(z, P_abs_slope, label=f"A = {A} dB")

ax3.set_xlabel("Fade slope |zeta| [dB/s]")
ax3.set_ylabel("P(|zeta| > z | A)")
ax3.set_title("Conditional Fade Slope Distribution")
ax3.grid(True, which="both", linestyle=":")
ax3.legend()

plt.tight_layout()
