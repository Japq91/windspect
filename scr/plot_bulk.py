#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from fluxes import bulk_fluxes
from read_file import read_epta_file
import matplotlib.pyplot as plt
import os
import numpy as np

# === INPUT CONFIGURATION ===
filename = '../data/432024-08-01-00-00.epta'

# === DATA READING ===
timestamps, wind_speed, _, df_extra = read_epta_file(filename)

# === DERIVED PARAMETERS ===
#ta = df_extra['temperature'].values   # Air temperature (°C)
#rh = df_extra['humidity'].values       # Relative humidity (%)
#pa = df_extra['pressure1'].values      # Pressure (hPa)
ta = df_extra['temperatura'].values       # Temperatura del aire (°C)
rh = df_extra['umidade'].values           # Humedad relativa (%)
pa  = df_extra['pressao1'].values          # Presión (hPa)
ts = 26.0                             # Sea surface temperature (°C)
z  = 93                               # Measurement height (m)
#'''
z_L = []
for u, t_air, h, pres in zip(wind_speed, ta, rh, pa):
    res = bulk_fluxes(
        ur=u, zr=z,
        Ta=t_air, zt=z,
        rh=h, zq=z,
        Pa=pres, Ts=ts
    )
    z_L.append(res[0, 8])  # Column 8 corresponds to z/L in output

# === HISTOGRAM ===
plt.figure(figsize=(6, 4))

z0 = np.array(z_L)
print("Python  →  mean: %.4f, median: %.4f, 10%%: %.4f, 90%%: %.4f" %
      (z0.mean(), np.median(z0), np.percentile(z0, 10), np.percentile(z0, 90)))

edges = np.linspace(z0.min(), z0.max(), 31)  # 30 bins → 31 edges
plt.hist(z0, bins=edges, edgecolor='black')

plt.xlabel('z/L')
plt.ylabel('Frequency')
plt.title('Distribution of the stability parameter (z/L)')
plt.grid(True)

# === SAVE FIGURE ===
basename = os.path.basename(filename).replace('.epta', '')
output_path = f"../outs/{basename}_zL_new.png"
plt.savefig(output_path, dpi=100, bbox_inches='tight')
print(f'Histogram of z/L saved at: {output_path}')
#'''