#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import os
import matplotlib.pyplot as plt
plt.rcParams.update({
    'font.size': 9,})
# === Read CSV ===
filename = '../data/serie_santos_2011_2016.csv'
df = pd.read_csv(filename, sep=r"\s+")
df['time'] = pd.to_datetime(df['DataD'] + ' ' + df['DataH'])
df = df.set_index('time')

# === Create figure and shared axes ===
fig, axes = plt.subplots(3, 1, figsize=(7, 5), sharex=True)
fig.suptitle('Oceanographic and Meteorological Analysis - Santos/SP', fontsize=14)

# --- Plot 1: Sea Surface Temperature (SST) ---
axes[0].plot(df.index, df['sst_modelado'], label='SST Modeled', lw=2, c='.2')
axes[0].plot(df.index, df['sst_composto'], label='SST Composite', lw=1, c='#1E90FF')
axes[0].plot(df.index, df['sst_medido'], label='SST Measured', lw=0.6, c='#2E8B57')

axes[0].set_title('Sea Surface Temperature (SST) - Santos Bay')
axes[0].set_ylabel('Temperature (°C)')
axes[0].legend(loc='upper right',ncols=3)
axes[0].grid(True, alpha=0.3)

# --- Plot 2: Meteorological Variables ---
if 'temp' in df.columns:
    axes[1].plot(df.index, df['temp'], label='Air Temperature (°C)', color='#FF0000', lw=1.2)
if 'umid' in df.columns:
    axes[1].plot(df.index, df['umid'], label='Relative Humidity (%)', color='#008000', lw=1.2)

axes[1].set_title('Meteorological Variables')
#axes[1].set_ylabel('Values')
axes[1].legend(loc='upper right',ncols=3)
axes[1].grid(True, alpha=0.3)

# --- Plot 3: Wind Data ---
if 'vvel' in df.columns:
    axes[2].plot(df.index, df['vvel'], label='Wind Speed (m/s)', color='#8A2BE2', lw=1.2)
if 'vdir' in df.columns:
    axes[2].scatter(df.index, df['vdir'], label='Wind Direction (°)',
                    marker='.', color='#000000', s=8, alpha=0.5)

axes[2].set_title('Wind Data')
#axes[2].set_ylabel('Values')
axes[2].legend(loc='upper right',ncols=3)
axes[2].grid(True, alpha=0.3)

# --- Formatting x-axis: show only on last row ---
for ax in axes[:-1]:
    plt.setp(ax.get_xticklabels(), visible=False)

plt.setp(axes[2].get_xticklabels(), rotation=45)

# === Save and show ===
plt.tight_layout()
basename = os.path.basename(filename).replace('.csv', '')
output_path = f"../outs/{basename}_test.png"
plt.savefig(output_path, dpi=100, bbox_inches='tight')
plt.show()
