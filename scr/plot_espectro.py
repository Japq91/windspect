#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import numpy as np
import matplotlib.pyplot as plt
from espectro_vento import analise_espectral, espectro_vento_empirico

file = "vento2.dat"

# ========================
# READ WIND DATA
# ========================
data_wind = np.loadtxt(f"../data/{file}")
print(f"Data read: {len(data_wind)} samples")

# Parameters
dt_real = 1.0          # sampling interval [s]
z_real = 10.0          # measurement height [m]
u_real = np.mean(data_wind)  # mean wind speed

# =========================
# SPECTRAL ANALYSIS
# =========================
freq_real, psd_real, amp_real, low_ci, up_ci = analise_espectral(
    data_wind, dt=dt_real, ndf=16
)

# Classical form: f·S(f)
fSf_real = freq_real * psd_real
low_ci_fSf = freq_real * low_ci
up_ci_fSf = freq_real * up_ci

# Filter frequency range
mask = (freq_real > 0.001) & (freq_real < 1)
freq_real = freq_real[mask]
fSf_real = fSf_real[mask]
low_ci_fSf = low_ci_fSf[mask]
up_ci_fSf = up_ci_fSf[mask]

# =========================
# THEORETICAL SPECTRA
# =========================
u_theoretical = u_real
z_theoretical = z_real
freq_theoretical = np.logspace(-3, 0, 100)  # 0.001 to 1 Hz

models = ["NPD", "ochi", "API", "Kaimal", "Harris", "Hrovat_Froya"][:4]
colors = ["b-", "r-", "g-", "m-", "k-", "y-"]
line_widths = [2, 1.5, 1.5, 2, 1.6, 2]
fSf_theoretical = {}

print("\nCalculating theoretical spectra...")
for i, model in enumerate(models):
    try:
        Sf_temp = espectro_vento_empirico(
            freq_theoretical, model, u_theoretical, z_theoretical
        )
        fSf_theoretical[model] = freq_theoretical * Sf_temp
        print(f"- Model {model}: OK")
    except Exception as e:
        print(f"- Model {model}: ERROR ({e})")
        fSf_theoretical[model] = None

# =========================
# PLOT
# =========================
plt.figure(figsize=(10, 5))
plt.gcf().set_facecolor("white")
plt.gca().set_facecolor("white")

# Experimental data with confidence interval band
plt.fill_between(
    freq_real, low_ci_fSf, up_ci_fSf,
    color="gray", alpha=0.3, label="95% CI"
)
plt.loglog(
    freq_real, fSf_real,
    "k-o",
    markersize=4,
    markerfacecolor="w",
    markeredgecolor="k",
    linewidth=1.2,
    label="Station"
)

# Theoretical models
for i, model in enumerate(models):
    if fSf_theoretical[model] is not None:
        plt.loglog(
            freq_theoretical, fSf_theoretical[model], colors[i],
            linewidth=line_widths[i], label=model
        )

# Plot styling
plt.grid(True, which="both", alpha=0.3)
plt.xlabel("Frequency, f (Hz)", fontsize=14, fontweight="bold")
plt.ylabel("f · S(f) ((m/s)²)", fontsize=14, fontweight="bold")
plt.title(
    f"Wind Spectrum - u = {u_real:.1f} m/s, z = {int(z_real)} m",
    fontsize=16,) #fontweight="bold"

plt.legend(loc="lower left", fontsize=12, frameon=False, ncol=4)

# Reference periods
periods = [1800, 600, 300, 60, 30, 10]   # skipping 1h for readability
labels = ["30min", "10min", "5min", "1min", "30s", "10s"]
ymin, ymax = plt.ylim()
for i, T in enumerate(periods):
    f_ref = 1.0 / T
    plt.axvline(f_ref, color="0.5", linestyle="--", linewidth=0.5)
    plt.text(
        f_ref * 1.1, ymin * 1.5, labels[i],
        fontsize=9, color="0.5", ha="left"
    )

plt.xlim([8e-4, 1.3])
plt.ylim([1e-3, 3.4])
plt.tick_params(axis="both", which="both", direction="out")
plt.gca().tick_params(labelsize=12)

# Extra info box
plt.text(
    0.505, 0.0015, f"z = {int(z_real)} m\nu = {u_real:.1f} m/s",
    fontsize=10, bbox=dict(facecolor="white", edgecolor="black")
)

# Save figure
plt.savefig(
    f"../outs/wind_spectrum_{file[:-4]}.png",
    dpi=100, bbox_inches="tight"
)
plt.show()
